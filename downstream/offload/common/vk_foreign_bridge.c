#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/vk_foreign_bridge.h"

#if defined(IHSNPEAKS_VK_FOREIGN_BRIDGE) && IHSNPEAKS_VK_FOREIGN_BRIDGE

#include <elf.h>
#include <errno.h>
#include <fcntl.h>
#include <sys/auxv.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>

#ifndef FUTEX_WAIT
#define FUTEX_WAIT 0
#endif
#ifndef FUTEX_WAKE
#define FUTEX_WAKE 1
#endif

/* Embedded blobs linked via .incbin assembly object */
extern const uint8_t ihs_vk_glibc_stub_start[];
extern const uint8_t ihs_vk_glibc_stub_end[];
extern const uint8_t ihs_vk_engine_so_start[];
extern const uint8_t ihs_vk_engine_so_end[];

extern char **environ;

static pthread_once_t g_bridge_once = PTHREAD_ONCE_INIT;
static ihs_vk_foreign_handoff_t g_handoff;
static uint8_t *g_slot_busy = NULL;
static pthread_mutex_t g_slot_mtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t g_slot_cv = PTHREAD_COND_INITIALIZER;
static bool g_bridge_ok = false;
static _Thread_local char g_tls_bridge_err[512] = "";

static void futex_wait_i32(int32_t *addr, int32_t expected) {
  syscall(SYS_futex, addr, FUTEX_WAIT, expected, NULL, NULL, 0);
}

static void futex_wake_i32(int32_t *addr, int32_t count) {
  syscall(SYS_futex, addr, FUTEX_WAKE, count, NULL, NULL, 0);
}

typedef struct {
  uintptr_t base;
  uintptr_t entry;
  uintptr_t phdr_addr;
  uint16_t phent;
  uint16_t phnum;
  char interp[256];
} mapped_elf_t;

static int prot_from_pflags(uint32_t f) {
  int p = 0;
  if (f & PF_R)
    p |= PROT_READ;
  if (f & PF_W)
    p |= PROT_WRITE;
  if (f & PF_X)
    p |= PROT_EXEC;
  return p;
}

static int map_elf_from_bytes(const uint8_t *data, size_t len,
                              mapped_elf_t *out) {
  if (len < sizeof(Elf64_Ehdr))
    return -1;
  const Elf64_Ehdr *eh = (const Elf64_Ehdr *)data;
  if (memcmp(eh->e_ident, ELFMAG, SELFMAG) != 0 ||
      eh->e_ident[EI_CLASS] != ELFCLASS64)
    return -1;
  if (eh->e_phentsize != sizeof(Elf64_Phdr) || eh->e_phnum == 0)
    return -1;
  if (eh->e_phoff > len ||
      (size_t)eh->e_phnum > (len - eh->e_phoff) / sizeof(Elf64_Phdr))
    return -1;

  const Elf64_Phdr *ph = (const Elf64_Phdr *)(data + eh->e_phoff);
  uintptr_t min_vaddr = UINTPTR_MAX;
  uintptr_t max_vaddr = 0;
  out->interp[0] = '\0';

  for (uint16_t i = 0; i < eh->e_phnum; ++i) {
    if (ph[i].p_type == PT_LOAD) {
      if (ph[i].p_filesz > ph[i].p_memsz)
        return -1;
      if (ph[i].p_offset > len || ph[i].p_filesz > len - ph[i].p_offset)
        return -1;
      if (ph[i].p_vaddr > UINTPTR_MAX - ph[i].p_memsz)
        return -1;
      if (ph[i].p_memsz == 0)
        continue;
      if (ph[i].p_vaddr < min_vaddr)
        min_vaddr = ph[i].p_vaddr;
      if (ph[i].p_vaddr + ph[i].p_memsz > max_vaddr)
        max_vaddr = ph[i].p_vaddr + ph[i].p_memsz;
    } else if (ph[i].p_type == PT_INTERP &&
               ph[i].p_filesz < sizeof(out->interp)) {
      if (ph[i].p_offset > len || ph[i].p_filesz > len - ph[i].p_offset)
        return -1;
      memcpy(out->interp, data + ph[i].p_offset, ph[i].p_filesz);
      out->interp[ph[i].p_filesz] = '\0';
    }
  }
  if (min_vaddr >= max_vaddr)
    return -1;

  long sc_page = sysconf(_SC_PAGESIZE);
  if (sc_page <= 0)
    return -1;
  size_t page = (size_t)sc_page;
  if ((page & (page - 1)) != 0)
    return -1;

  uintptr_t map_lo = min_vaddr & ~(page - 1);
  if (max_vaddr > UINTPTR_MAX - (page - 1))
    return -1;
  uintptr_t map_hi = (max_vaddr + page - 1) & ~(page - 1);
  if (map_hi <= map_lo)
    return -1;
  size_t span = (size_t)(map_hi - map_lo);
  size_t npages = span / page;

  enum { PAGE_PROT_MASK = 0x07, PAGE_TOUCHED = 0x80 };
  _Static_assert((PROT_READ | PROT_WRITE | PROT_EXEC) <= PAGE_PROT_MASK,
                 "PROT_* flags exceed PAGE_PROT_MASK");

  uint8_t *page_prot = (uint8_t *)calloc(npages, sizeof(uint8_t));
  if (!page_prot)
    return -1;

  void *region =
      mmap(NULL, span, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (region == MAP_FAILED) {
    free(page_prot);
    return -1;
  }

  uintptr_t load_bias = (uintptr_t)region - map_lo;
  out->phdr_addr = 0;

  /* Pass 1: map touched pages RW, copy all PT_LOAD payloads, and accumulate
   * bitwise-OR permissions per host page so adjacent segments sharing a page
   * (e.g. 16 KB / 64 KB aarch64 kernels or non-separate-code ELFs) never
   * clobber each other's permissions. */
  for (uint16_t i = 0; i < eh->e_phnum; ++i) {
    if (ph[i].p_type != PT_LOAD || ph[i].p_memsz == 0)
      continue;
    size_t first_p = (size_t)((ph[i].p_vaddr - map_lo) / page);
    size_t last_p =
        (size_t)(((ph[i].p_vaddr + ph[i].p_memsz - map_lo) + page - 1) / page);
    uintptr_t seg_lo = (uintptr_t)region + first_p * page;
    uintptr_t seg_hi = (uintptr_t)region + last_p * page;

    if (mprotect((void *)seg_lo, (size_t)(seg_hi - seg_lo),
                 PROT_READ | PROT_WRITE) != 0) {
      free(page_prot);
      munmap(region, span);
      return -1;
    }
    if (ph[i].p_filesz > 0) {
      memcpy((void *)(ph[i].p_vaddr + load_bias), data + ph[i].p_offset,
             ph[i].p_filesz);
    }
    if (ph[i].p_memsz > ph[i].p_filesz) {
      memset((void *)(ph[i].p_vaddr + load_bias + ph[i].p_filesz), 0,
             ph[i].p_memsz - ph[i].p_filesz);
    }
    if (eh->e_phoff >= ph[i].p_offset &&
        eh->e_phoff < ph[i].p_offset + ph[i].p_filesz) {
      out->phdr_addr =
          ph[i].p_vaddr + load_bias + (eh->e_phoff - ph[i].p_offset);
    }

    uint8_t pbits = (uint8_t)(PAGE_TOUCHED | (prot_from_pflags(ph[i].p_flags) &
                                              PAGE_PROT_MASK));
    for (size_t p = first_p; p < last_p; ++p) {
      page_prot[p] |= pbits;
    }
  }

  /* Pass 2: flush D-cache / invalidate I-cache on executable runs while pages
   * are still readable/writable, then apply final coalesced protections. */
  for (size_t p = 0; p < npages;) {
    if (!(page_prot[p] & PAGE_TOUCHED)) {
      ++p;
      continue;
    }
    uint8_t entry = page_prot[p];
    size_t run_end = p + 1;
    while (run_end < npages && page_prot[run_end] == entry)
      ++run_end;

    int final_prot = (int)(entry & PAGE_PROT_MASK);
    uintptr_t run_lo = (uintptr_t)region + p * page;
    uintptr_t run_hi = (uintptr_t)region + run_end * page;
    if ((final_prot & PROT_EXEC) != 0) {
      __builtin___clear_cache((char *)run_lo, (char *)run_hi);
    }
    if (mprotect((void *)run_lo, (size_t)(run_hi - run_lo), final_prot) != 0) {
      free(page_prot);
      munmap(region, span);
      return -1;
    }
    p = run_end;
  }
  free(page_prot);

  out->base = load_bias;
  out->entry = eh->e_entry + load_bias;
  out->phent = eh->e_phentsize;
  out->phnum = eh->e_phnum;
  return 0;
}

static int map_elf_from_file(const char *path, mapped_elf_t *out) {
  int fd = open(path, O_RDONLY);
  if (fd < 0)
    return -1;
  struct stat st;
  if (fstat(fd, &st) != 0 || st.st_size <= 0) {
    close(fd);
    return -1;
  }
  uint8_t *buf = (uint8_t *)malloc((size_t)st.st_size);
  if (!buf) {
    close(fd);
    return -1;
  }
  size_t got = 0;
  while (got < (size_t)st.st_size) {
    ssize_t n = read(fd, buf + got, (size_t)st.st_size - got);
    if (n < 0) {
      if (errno == EINTR)
        continue;
      break;
    }
    if (n == 0)
      break;
    got += (size_t)n;
  }
  close(fd);
  int rc = (got == (size_t)st.st_size) ? map_elf_from_bytes(buf, got, out) : -1;
  free(buf);
  return rc;
}

static const char *find_host_ld_linux(const char *preferred) {
  static const char *candidates[] = {
#if defined(__x86_64__)
      "/lib64/ld-linux-x86-64.so.2",
      "/lib/x86_64-linux-gnu/ld-linux-x86-64.so.2",
      "/usr/lib64/ld-linux-x86-64.so.2",
      "/usr/lib/x86_64-linux-gnu/ld-linux-x86-64.so.2",
#elif defined(__aarch64__)
      "/lib/ld-linux-aarch64.so.1",
      "/lib/aarch64-linux-gnu/ld-linux-aarch64.so.1",
      "/usr/lib/ld-linux-aarch64.so.1",
      "/usr/lib/aarch64-linux-gnu/ld-linux-aarch64.so.1",
#endif
      NULL,
  };
  const char *env_ld = getenv("IHSNPEAKS_LD_LINUX");
  if (env_ld && env_ld[0] != '\0' && access(env_ld, R_OK) == 0)
    return env_ld;
  if (preferred && preferred[0] != '\0' && access(preferred, R_OK) == 0)
    return preferred;
  for (int i = 0; candidates[i]; ++i) {
    if (access(candidates[i], R_OK) == 0)
      return candidates[i];
  }
  return NULL;
}

static void *boot_ld_linux_thread(void *arg) {
  ihs_vk_foreign_handoff_t *h = (ihs_vk_foreign_handoff_t *)arg;
  size_t stub_sz = (size_t)(ihs_vk_glibc_stub_end - ihs_vk_glibc_stub_start);

  mapped_elf_t stub_elf = {0};
  if (map_elf_from_bytes(ihs_vk_glibc_stub_start, stub_sz, &stub_elf) != 0) {
    snprintf(h->err_msg, sizeof(h->err_msg),
             "failed to map embedded glibc stub ELF");
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake_i32(&h->ready, 1);
    return NULL;
  }

  const char *ld_path = find_host_ld_linux(stub_elf.interp);
  if (!ld_path) {
    snprintf(h->err_msg, sizeof(h->err_msg),
             "host glibc dynamic linker (ld-linux) not found");
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake_i32(&h->ready, 1);
    return NULL;
  }

  mapped_elf_t ld_elf = {0};
  if (map_elf_from_file(ld_path, &ld_elf) != 0) {
    snprintf(h->err_msg, sizeof(h->err_msg), "failed to map %s", ld_path);
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake_i32(&h->ready, 1);
    return NULL;
  }

  size_t stack_sz = 2u * 1024u * 1024u;
  uint8_t *stack = (uint8_t *)mmap(NULL, stack_sz, PROT_READ | PROT_WRITE,
                                   MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (stack == MAP_FAILED) {
    snprintf(h->err_msg, sizeof(h->err_msg), "failed to mmap bootstrap stack");
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake_i32(&h->ready, 1);
    return NULL;
  }

  uintptr_t sp = (uintptr_t)(stack + stack_sz);
  sp -= 16;
  uint8_t *rand_bytes = (uint8_t *)sp;
  const uint8_t *host_rand = (const uint8_t *)(uintptr_t)getauxval(AT_RANDOM);
  for (int i = 0; i < 16; ++i) {
    uint8_t mix = (uint8_t)(0x5au ^ (i * 17));
    rand_bytes[i] = host_rand ? (uint8_t)(host_rand[i] ^ mix) : mix;
  }
#ifdef SYS_getrandom
  {
    size_t got = 0;
    while (got < 16) {
      ssize_t r = syscall(SYS_getrandom, rand_bytes + got, 16 - got, 0);
      if (r < 0) {
        if (errno == EINTR)
          continue;
        break;
      }
      if (r == 0)
        break;
      got += (size_t)r;
    }
  }
#endif

  char ptr_hex[32];
  snprintf(ptr_hex, sizeof(ptr_hex), "%lx", (unsigned long)(uintptr_t)h);
  size_t hex_len = strlen(ptr_hex) + 1;
  sp -= hex_len;
  char *argv1 = (char *)sp;
  memcpy(argv1, ptr_hex, hex_len);

  const char *prog = "ihsnpeaks-vk-stub";
  size_t prog_len = strlen(prog) + 1;
  sp -= prog_len;
  char *argv0 = (char *)sp;
  memcpy(argv0, prog, prog_len);

  /* Force glibc ptmalloc2 inside the foreign ld-linux stub to allocate via
   * mmap() instead of brk(), preventing heap collisions with the outer musl
   * static binary. Copy onto the writable bootstrap stack: glibc 2.25-2.33
   * __tunables_init() mutates GLIBC_TUNABLES in place (NUL-terminating tokens)
   * and SIGSEGVs on .rodata. */
  static const char env_mmap_thr_lit[] = "MALLOC_MMAP_THRESHOLD_=1";
  static const char env_tunables_lit[] =
      "GLIBC_TUNABLES=glibc.malloc.mmap_threshold=1";
  sp -= sizeof(env_mmap_thr_lit);
  char *env_mmap_thr = (char *)sp;
  memcpy(env_mmap_thr, env_mmap_thr_lit, sizeof(env_mmap_thr_lit));
  sp -= sizeof(env_tunables_lit);
  char *env_tunables = (char *)sp;
  memcpy(env_tunables, env_tunables_lit, sizeof(env_tunables_lit));

  int envc = 0;
  if (environ) {
    while (environ[envc])
      ++envc;
  }

  Elf64_auxv_t auxv[32];
  size_t auxv_n = 0;
#define PUSH_AUXV(k, v)                                                        \
  do {                                                                         \
    auxv[auxv_n].a_type = (uint64_t)(k);                                       \
    auxv[auxv_n].a_un.a_val = (uint64_t)(v);                                   \
    ++auxv_n;                                                                  \
  } while (0)

  PUSH_AUXV(AT_PHDR, stub_elf.phdr_addr);
  PUSH_AUXV(AT_PHENT, stub_elf.phent);
  PUSH_AUXV(AT_PHNUM, stub_elf.phnum);
  PUSH_AUXV(AT_PAGESZ, (uint64_t)sysconf(_SC_PAGESIZE));
  PUSH_AUXV(AT_BASE, ld_elf.base);
  PUSH_AUXV(AT_FLAGS, 0);
  PUSH_AUXV(AT_ENTRY, stub_elf.entry);
  PUSH_AUXV(AT_UID, (uint64_t)getuid());
  PUSH_AUXV(AT_EUID, (uint64_t)geteuid());
  PUSH_AUXV(AT_GID, (uint64_t)getgid());
  PUSH_AUXV(AT_EGID, (uint64_t)getegid());
  PUSH_AUXV(AT_SECURE, 0);
  PUSH_AUXV(AT_RANDOM, (uintptr_t)rand_bytes);
#ifdef AT_SYSINFO_EHDR
  {
    unsigned long vdso = getauxval(AT_SYSINFO_EHDR);
    if (vdso != 0)
      PUSH_AUXV(AT_SYSINFO_EHDR, vdso);
  }
#endif
#ifdef AT_HWCAP
  PUSH_AUXV(AT_HWCAP, getauxval(AT_HWCAP));
#endif
#ifdef AT_HWCAP2
  PUSH_AUXV(AT_HWCAP2, getauxval(AT_HWCAP2));
#endif
#ifdef AT_CLKTCK
  {
    unsigned long clktck = getauxval(AT_CLKTCK);
    if (clktck == 0) {
      long sc_clk = sysconf(_SC_CLK_TCK);
      if (sc_clk > 0)
        clktck = (unsigned long)sc_clk;
    }
    if (clktck != 0)
      PUSH_AUXV(AT_CLKTCK, clktck);
  }
#endif
#ifdef AT_PLATFORM
  {
    unsigned long plat = getauxval(AT_PLATFORM);
    if (plat != 0)
      PUSH_AUXV(AT_PLATFORM, plat);
  }
#endif
#ifdef AT_MINSIGSTKSZ
  {
    unsigned long minsig = getauxval(AT_MINSIGSTKSZ);
    if (minsig != 0)
      PUSH_AUXV(AT_MINSIGSTKSZ, minsig);
  }
#endif
  PUSH_AUXV(AT_NULL, 0);
#undef PUSH_AUXV

  size_t words = 1 + 2 + 1 + (size_t)envc + 2 + 1 + auxv_n * 2;
  sp &= ~15ULL;
  sp -= words * sizeof(uintptr_t);
  sp &= ~15ULL;

  uintptr_t *p = (uintptr_t *)sp;
  *p++ = 2;
  *p++ = (uintptr_t)argv0;
  *p++ = (uintptr_t)argv1;
  *p++ = 0;
  for (int i = 0; i < envc; ++i) {
    if (strncmp(environ[i], "MALLOC_MMAP_THRESHOLD_=", 23) == 0 ||
        strncmp(environ[i], "GLIBC_TUNABLES=", 15) == 0)
      continue;
    *p++ = (uintptr_t)environ[i];
  }
  *p++ = (uintptr_t)env_mmap_thr;
  *p++ = (uintptr_t)env_tunables;
  *p++ = 0;
  memcpy(p, auxv, auxv_n * sizeof(auxv[0]));

  /* Intentionally hijack this detached musl pthread into ld-linux (it exits via
   * SYS_exit inside vk_glibc_stub.c). Keeping musl's thread count >= 1 prevents
   * musl from eliding internal locks if the outer process goes single-threaded.
   */
#if defined(__x86_64__)
  __asm__ volatile("mov %0, %%rsp\n\t"
                   "xor %%rdx, %%rdx\n\t"
                   "jmp *%1\n\t"
                   :
                   : "r"(sp), "r"(ld_elf.entry)
                   : "memory");
#elif defined(__aarch64__)
  __asm__ volatile("mov sp, %0\n\t"
                   "mov x0, #0\n\t"
                   "br %1\n\t"
                   :
                   : "r"(sp), "r"(ld_elf.entry)
                   : "memory");
#endif
  __builtin_unreachable();
}

static void bridge_init_once(void) {
  memset(&g_handoff, 0, sizeof(g_handoff));
  long ncpus = sysconf(_SC_NPROCESSORS_ONLN);
  int32_t nslots = (ncpus > 0) ? (int32_t)ncpus : 2;
  if (nslots < 2)
    nslots = 2;
  g_handoff.num_slots = nslots;
  g_handoff.engine_so_bytes = ihs_vk_engine_so_start;
  g_handoff.engine_so_size =
      (size_t)(ihs_vk_engine_so_end - ihs_vk_engine_so_start);
  g_handoff.slots = (ihs_vk_bridge_slot_t *)calloc(
      (size_t)nslots, sizeof(ihs_vk_bridge_slot_t));
  g_slot_busy = (uint8_t *)calloc((size_t)nslots, sizeof(uint8_t));
  if (!g_handoff.slots || !g_slot_busy) {
    snprintf(g_handoff.err_msg, sizeof(g_handoff.err_msg),
             "failed to allocate bridge slot table");
    return;
  }

  pthread_t boot_tid;
  if (pthread_create(&boot_tid, NULL, boot_ld_linux_thread, &g_handoff) != 0) {
    snprintf(g_handoff.err_msg, sizeof(g_handoff.err_msg),
             "failed to spawn foreign ld-linux boot thread");
    return;
  }
  pthread_detach(boot_tid);

  while (__atomic_load_n(&g_handoff.ready, __ATOMIC_ACQUIRE) == 0) {
    futex_wait_i32(&g_handoff.ready, 0);
  }
  __atomic_store_n(&g_bridge_ok,
                   __atomic_load_n(&g_handoff.ready, __ATOMIC_ACQUIRE) > 0,
                   __ATOMIC_RELEASE);
}

static bool bridge_ensure(void) {
  pthread_once(&g_bridge_once, bridge_init_once);
  if (!__atomic_load_n(&g_bridge_ok, __ATOMIC_ACQUIRE)) {
    snprintf(g_tls_bridge_err, sizeof(g_tls_bridge_err), "%.511s",
             g_handoff.err_msg[0] ? g_handoff.err_msg
                                  : "Vulkan foreign bridge is shut down");
    return false;
  }
  return true;
}

static int acquire_slot(void) {
  pthread_mutex_lock(&g_slot_mtx);
  for (;;) {
    for (int32_t i = 0; i < g_handoff.num_slots; ++i) {
      if (!g_slot_busy[i]) {
        g_slot_busy[i] = 1;
        pthread_mutex_unlock(&g_slot_mtx);
        return (int)i;
      }
    }
    pthread_cond_wait(&g_slot_cv, &g_slot_mtx);
  }
}

static void release_slot(int idx) {
  pthread_mutex_lock(&g_slot_mtx);
  g_slot_busy[idx] = 0;
  pthread_cond_signal(&g_slot_cv);
  pthread_mutex_unlock(&g_slot_mtx);
}

static int dispatch_slot(int idx, int32_t op) {
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->op = op;
  __atomic_store_n(&s->state, IHS_VK_SLOT_READY, __ATOMIC_SEQ_CST);
  futex_wake_i32(&s->state, 1);
  if (!__atomic_load_n(&s->worker_spawned, __ATOMIC_ACQUIRE)) {
    __atomic_fetch_add(&g_handoff.notify, 1, __ATOMIC_SEQ_CST);
    futex_wake_i32(&g_handoff.notify, 1);
  }
  for (;;) {
    int32_t st = __atomic_load_n(&s->state, __ATOMIC_ACQUIRE);
    if (st == IHS_VK_SLOT_DONE)
      break;
    futex_wait_i32(&s->state, st);
  }
  int rc = s->status;
  if (rc < 0 && s->err_msg[0]) {
    snprintf(g_tls_bridge_err, sizeof(g_tls_bridge_err), "%.511s", s->err_msg);
  } else if (rc >= 0) {
    g_tls_bridge_err[0] = '\0';
  }
  __atomic_store_n(&s->state, IHS_VK_SLOT_IDLE, __ATOMIC_RELEASE);
  return rc;
}

bool ihs_vk_available(void) { return bridge_ensure(); }

int ihs_vk_device_count(void) {
  if (!bridge_ensure())
    return 0;
  int idx = acquire_slot();
  int rc = dispatch_slot(idx, IHS_VK_OP_DEVICE_COUNT);
  release_slot(idx);
  return rc > 0 ? rc : 0;
}

int ihs_vk_device_info(int device_id, VkCDeviceInfo *out) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->device_id = device_id;
  s->dev_info_out = out;
  int rc = dispatch_slot(idx, IHS_VK_OP_DEVICE_INFO);
  release_slot(idx);
  return rc;
}

const char *ihs_vk_last_error(void) { return g_tls_bridge_err; }

int ihs_vk_run_fastchi2(bool fp16, const double *t, const float *y,
                        const float *dy, int M, double f0, double df, int N,
                        int degree, int backend, int normalization,
                        int device_id, float *power, float *cond) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->t = t;
  s->y = y;
  s->dy = dy;
  s->M = M;
  s->f0 = f0;
  s->df = df;
  s->N = N;
  s->degree = degree;
  s->backend = backend;
  s->normalization = normalization;
  s->device_id = device_id;
  s->power_out = power;
  s->cond_out = cond;
  int rc = dispatch_slot(idx, fp16 ? IHS_VK_OP_FASTCHI2_F16
                                   : IHS_VK_OP_FASTCHI2_F32);
  release_slot(idx);
  return rc;
}

int ihs_vk_run_ihs(bool fp16, const double *t, const float *y, const float *dy,
                   int M, double f0, double df, int N, int degree, int backend,
                   int normalization, int device_id, float *power) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->t = t;
  s->y = y;
  s->dy = dy;
  s->M = M;
  s->f0 = f0;
  s->df = df;
  s->N = N;
  s->degree = degree;
  s->backend = backend;
  s->normalization = normalization;
  s->device_id = device_id;
  s->power_out = power;
  s->cond_out = NULL;
  int rc = dispatch_slot(idx, fp16 ? IHS_VK_OP_IHS_F16 : IHS_VK_OP_IHS_F32);
  release_slot(idx);
  return rc;
}

int ihs_vk_run_fastchi2_peaks(bool fp16, const double *t, const float *y,
                              const float *dy, int M, double f0, double df,
                              int N, int degree, int backend, int normalization,
                              int device_id, float threshold,
                              float oversampling, int max_peaks,
                              ihs_vk_peak_out_t *peaks_out, int *out_npeaks,
                              int *out_overflow) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->t = t;
  s->y = y;
  s->dy = dy;
  s->M = M;
  s->f0 = f0;
  s->df = df;
  s->N = N;
  s->degree = degree;
  s->backend = backend;
  s->normalization = normalization;
  s->device_id = device_id;
  s->threshold = threshold;
  s->oversampling = oversampling;
  s->max_peaks = max_peaks;
  s->peaks_out = peaks_out;
  s->out_npeaks = out_npeaks;
  s->out_overflow = out_overflow;
  int rc = dispatch_slot(idx, fp16 ? IHS_VK_OP_FASTCHI2_PEAKS_F16
                                   : IHS_VK_OP_FASTCHI2_PEAKS_F32);
  release_slot(idx);
  return rc;
}

int ihs_vk_run_ihs_peaks(bool fp16, const double *t, const float *y,
                         const float *dy, int M, double f0, double df, int N,
                         int degree, int backend, int normalization,
                         int device_id, float threshold, float oversampling,
                         int max_peaks, ihs_vk_peak_out_t *peaks_out,
                         int *out_npeaks, int *out_overflow) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->t = t;
  s->y = y;
  s->dy = dy;
  s->M = M;
  s->f0 = f0;
  s->df = df;
  s->N = N;
  s->degree = degree;
  s->backend = backend;
  s->normalization = normalization;
  s->device_id = device_id;
  s->threshold = threshold;
  s->oversampling = oversampling;
  s->max_peaks = max_peaks;
  s->peaks_out = peaks_out;
  s->out_npeaks = out_npeaks;
  s->out_overflow = out_overflow;
  int rc = dispatch_slot(idx, fp16 ? IHS_VK_OP_IHS_PEAKS_F16
                                   : IHS_VK_OP_IHS_PEAKS_F32);
  release_slot(idx);
  return rc;
}

int ihs_vk_generate_device_cache(int device_id, int level) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->device_id = device_id;
  s->degree = level;
  int rc = dispatch_slot(idx, IHS_VK_OP_GENERATE_CACHE);
  release_slot(idx);
  return rc;
}

int ihs_vk_finalize_device_caches(const int *enabled_ids, int n_enabled) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->enabled_ids = enabled_ids;
  s->n_enabled_ids = n_enabled;
  int rc = dispatch_slot(idx, IHS_VK_OP_FINALIZE_CACHES);
  release_slot(idx);
  return rc;
}

int ihs_vk_set_device_streams(int device_id, int n_streams) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->device_id = device_id;
  s->degree = n_streams;
  int rc = dispatch_slot(idx, IHS_VK_OP_SET_DEVICE_STREAMS);
  release_slot(idx);
  return rc;
}

int ihs_vk_run_eval_grid(const double *t, const float *y, int M, double f0,
                         double fstep, int N, const VkCEvalConfig *eval_cfg,
                         int device_id, float *power_out,
                         VkCEvalPeakOut *peaks_out, int *out_npeaks,
                         int *out_overflow) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->t = t;
  s->y = y;
  s->M = M;
  s->f0 = f0;
  s->df = fstep;
  s->N = N;
  s->eval_cfg = eval_cfg;
  s->device_id = device_id;
  s->power_out = power_out;
  s->eval_peaks_out = peaks_out;
  s->out_npeaks = out_npeaks;
  s->out_overflow = out_overflow;
  int rc = dispatch_slot(idx, IHS_VK_OP_EVAL_GRID);
  release_slot(idx);
  return rc;
}

int ihs_vk_run_nufft_eval_peaks(bool fp16, bool use_aov, const double *t,
                                const float *y, const float *dy, int M,
                                double f0, double df, int N, int degree,
                                int backend, int normalization,
                                const VkCEvalConfig *eval_cfg, int device_id,
                                float *power_out, VkCEvalPeakOut *peaks_out,
                                int *out_npeaks, int *out_overflow) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->eval_fp16 = fp16 ? 1 : 0;
  s->eval_use_aov = use_aov ? 1 : 0;
  s->t = t;
  s->y = y;
  s->dy = dy;
  s->M = M;
  s->f0 = f0;
  s->df = df;
  s->N = N;
  s->degree = degree;
  s->backend = backend;
  s->normalization = normalization;
  s->eval_cfg = eval_cfg;
  s->device_id = device_id;
  s->power_out = power_out;
  s->eval_peaks_out = peaks_out;
  s->out_npeaks = out_npeaks;
  s->out_overflow = out_overflow;
  int rc = dispatch_slot(idx, IHS_VK_OP_NUFFT_EVAL_PEAKS);
  release_slot(idx);
  return rc;
}

int ihs_vk_query_eval_fp64(int device_id) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->device_id = device_id;
  int rc = dispatch_slot(idx, IHS_VK_OP_QUERY_EVAL_FP64);
  release_slot(idx);
  return rc;
}

int ihs_vk_measure_device_latencies(int device_id, VkCDeviceLatencyInfo *out) {
  if (!bridge_ensure())
    return -7;
  int idx = acquire_slot();
  ihs_vk_bridge_slot_t *s = &g_handoff.slots[idx];
  s->device_id = device_id;
  s->latency_out = out;
  int rc = dispatch_slot(idx, IHS_VK_OP_MEASURE_LATENCIES);
  release_slot(idx);
  return rc;
}

void ihs_vk_shutdown(void) {
  if (!__atomic_load_n(&g_bridge_ok, __ATOMIC_ACQUIRE))
    return;
  if (__atomic_exchange_n(&g_handoff.shutdown, 1, __ATOMIC_SEQ_CST) == 0) {
    __atomic_fetch_add(&g_handoff.notify, 1, __ATOMIC_SEQ_CST);
    futex_wake_i32(&g_handoff.notify, 1);
  }
  /* Wait up to 10 s for the foreign stub to join workers, flush Vulkan pipeline
   * caches, and dlclose() libihsnpeaks_vk.so before exit_group() exits the
   * process. */
  struct timespec deadline;
  clock_gettime(CLOCK_MONOTONIC, &deadline);
  deadline.tv_sec += 10;
  while (__atomic_load_n(&g_handoff.shutdown_done, __ATOMIC_ACQUIRE) == 0) {
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    if (now.tv_sec > deadline.tv_sec ||
        (now.tv_sec == deadline.tv_sec && now.tv_nsec >= deadline.tv_nsec)) {
      break;
    }
    struct timespec rem;
    rem.tv_sec = deadline.tv_sec - now.tv_sec;
    rem.tv_nsec = deadline.tv_nsec - now.tv_nsec;
    if (rem.tv_nsec < 0) {
      rem.tv_sec -= 1;
      rem.tv_nsec += 1000000000L;
    }
    long r = syscall(SYS_futex, &g_handoff.shutdown_done, FUTEX_WAIT, 0, &rem,
                     NULL, 0);
    if (r < 0 && errno == ETIMEDOUT)
      break;
  }
  __atomic_store_n(&g_bridge_ok, false, __ATOMIC_RELEASE);
}

#else /* Direct in-process link (macOS / dynamic Linux) */

bool ihs_vk_available(void) { return vk_engine_device_count() > 0; }
int ihs_vk_device_count(void) { return vk_engine_device_count(); }
int ihs_vk_device_info(int device_id, VkCDeviceInfo *out) {
  return vk_engine_device_info(device_id, out);
}
const char *ihs_vk_last_error(void) { return vk_engine_last_error(); }

int ihs_vk_run_fastchi2(bool fp16, const double *t, const float *y,
                        const float *dy, int M, double f0, double df, int N,
                        int degree, int backend, int normalization,
                        int device_id, float *power, float *cond) {
  if (fp16)
    return vk_engine_run_fastchi2_half(t, y, NULL, dy, NULL, M, f0, df, N,
                                       degree, backend, normalization,
                                       device_id, power, cond);
  return vk_engine_run_fastchi2_float(t, y, dy, M, f0, df, N, degree, backend,
                                      normalization, device_id, power, cond);
}

int ihs_vk_run_ihs(bool fp16, const double *t, const float *y, const float *dy,
                   int M, double f0, double df, int N, int degree, int backend,
                   int normalization, int device_id, float *power) {
  if (fp16)
    return vk_engine_run_ihs_half(t, y, NULL, dy, NULL, M, f0, df, N, degree,
                                  backend, normalization, device_id, power);
  return vk_engine_run_ihs_float(t, y, dy, M, f0, df, N, degree, backend,
                                 normalization, device_id, power);
}

int ihs_vk_run_fastchi2_peaks(bool fp16, const double *t, const float *y,
                              const float *dy, int M, double f0, double df,
                              int N, int degree, int backend, int normalization,
                              int device_id, float threshold,
                              float oversampling, int max_peaks,
                              ihs_vk_peak_out_t *peaks_out, int *out_npeaks,
                              int *out_overflow) {
  if (fp16) {
    return vk_engine_run_fastchi2_peaks_half(
        t, y, dy, M, f0, df, N, degree, backend, normalization, device_id,
        threshold, oversampling, max_peaks, (VkPeakOut *)peaks_out, out_npeaks,
        out_overflow);
  }
  return vk_engine_run_fastchi2_peaks_float(
      t, y, dy, M, f0, df, N, degree, backend, normalization, device_id,
      threshold, oversampling, max_peaks, (VkPeakOut *)peaks_out, out_npeaks,
      out_overflow);
}

int ihs_vk_run_ihs_peaks(bool fp16, const double *t, const float *y,
                         const float *dy, int M, double f0, double df, int N,
                         int degree, int backend, int normalization,
                         int device_id, float threshold, float oversampling,
                         int max_peaks, ihs_vk_peak_out_t *peaks_out,
                         int *out_npeaks, int *out_overflow) {
  if (fp16) {
    return vk_engine_run_ihs_peaks_half(
        t, y, dy, M, f0, df, N, degree, backend, normalization, device_id,
        threshold, oversampling, max_peaks, (VkPeakOut *)peaks_out, out_npeaks,
        out_overflow);
  }
  return vk_engine_run_ihs_peaks_float(
      t, y, dy, M, f0, df, N, degree, backend, normalization, device_id,
      threshold, oversampling, max_peaks, (VkPeakOut *)peaks_out, out_npeaks,
      out_overflow);
}

int ihs_vk_generate_device_cache(int device_id, int level) {
  return vk_engine_generate_device_cache(device_id, level);
}

int ihs_vk_finalize_device_caches(const int *enabled_ids, int n_enabled) {
  return vk_engine_finalize_device_caches(enabled_ids, n_enabled);
}

int ihs_vk_set_device_streams(int device_id, int n_streams) {
  return vk_engine_set_device_streams(device_id, n_streams);
}

int ihs_vk_run_eval_grid(const double *t, const float *y, int M, double f0,
                         double fstep, int N, const VkCEvalConfig *eval_cfg,
                         int device_id, float *power_out,
                         VkCEvalPeakOut *peaks_out, int *out_npeaks,
                         int *out_overflow) {
  return vk_engine_run_eval_grid(t, y, M, f0, fstep, N, eval_cfg, device_id,
                                 power_out, peaks_out, out_npeaks,
                                 out_overflow);
}

int ihs_vk_run_nufft_eval_peaks(bool fp16, bool use_aov, const double *t,
                                const float *y, const float *dy, int M,
                                double f0, double df, int N, int degree,
                                int backend, int normalization,
                                const VkCEvalConfig *eval_cfg, int device_id,
                                float *power_out, VkCEvalPeakOut *peaks_out,
                                int *out_npeaks, int *out_overflow) {
  return vk_engine_run_nufft_eval_peaks(
      fp16, use_aov, t, y, dy, M, f0, df, N, degree, backend, normalization,
      eval_cfg, device_id, power_out, peaks_out, out_npeaks, out_overflow);
}

int ihs_vk_query_eval_fp64(int device_id) {
  return vk_engine_query_eval_fp64(device_id);
}

int ihs_vk_measure_device_latencies(int device_id, VkCDeviceLatencyInfo *out) {
  return vk_engine_measure_device_latencies(device_id, out);
}

void ihs_vk_shutdown(void) { vk_engine_shutdown(); }

#endif
