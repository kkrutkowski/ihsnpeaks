#ifndef TLS_VK_OS_H
#define TLS_VK_OS_H

/* Thin cross-platform OS shim for offload/vulkan (POSIX + Win32). */

#if !defined(_WIN32) && !defined(__APPLE__)
#    ifndef _GNU_SOURCE
#        define _GNU_SOURCE
#    endif
#endif

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)

#    ifndef WIN32_LEAN_AND_MEAN
#        define WIN32_LEAN_AND_MEAN
#    endif
#    include <direct.h>
#    include <process.h>
#    include <windows.h>

typedef SRWLOCK vk_mutex_t;
#    define VK_MUTEX_INITIALIZER SRWLOCK_INIT

static inline void vk_mutex_init(vk_mutex_t* m) { InitializeSRWLock(m); }
static inline void vk_mutex_lock(vk_mutex_t* m) { AcquireSRWLockExclusive(m); }
static inline void vk_mutex_unlock(vk_mutex_t* m) { ReleaseSRWLockExclusive(m); }
static inline void vk_mutex_destroy(vk_mutex_t* m) { (void)m; }

typedef SRWLOCK vk_rwlock_t;
static inline void vk_rwlock_init(vk_rwlock_t* l) { InitializeSRWLock(l); }
static inline void vk_rwlock_rdlock(vk_rwlock_t* l) { AcquireSRWLockShared(l); }
static inline void vk_rwlock_wrlock(vk_rwlock_t* l) { AcquireSRWLockExclusive(l); }
static inline void vk_rwlock_rdunlock(vk_rwlock_t* l) { ReleaseSRWLockShared(l); }
static inline void vk_rwlock_wrunlock(vk_rwlock_t* l) { ReleaseSRWLockExclusive(l); }
static inline void vk_rwlock_destroy(vk_rwlock_t* l) { (void)l; }

typedef CONDITION_VARIABLE vk_cond_t;
static inline void vk_cond_init(vk_cond_t* c) { InitializeConditionVariable(c); }
static inline void vk_cond_wait(vk_cond_t* c, vk_mutex_t* m) { SleepConditionVariableSRW(c, m, INFINITE, 0); }
static inline void vk_cond_signal(vk_cond_t* c) { WakeConditionVariable(c); }
static inline void vk_cond_destroy(vk_cond_t* c) { (void)c; }

typedef INIT_ONCE vk_once_t;
#    define VK_ONCE_INIT INIT_ONCE_STATIC_INIT

static inline BOOL CALLBACK vk_once_trampoline(PINIT_ONCE once, PVOID param, PVOID* ctx) {
    (void)once;
    (void)ctx;
    void (*fn)(void) = (void (*)(void))param;
    fn();
    return TRUE;
}

static inline void vk_call_once(vk_once_t* once, void (*fn)(void)) { InitOnceExecuteOnce(once, vk_once_trampoline, (PVOID)fn, nullptr); }

static inline double vk_os_now_ms(void) {
    LARGE_INTEGER freq, counter;
    QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&counter);
    return (double)counter.QuadPart * 1000.0 / (double)freq.QuadPart;
}

static inline long vk_os_getpid(void) { return (long)_getpid(); }

static inline long vk_os_cpu_count(void) {
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    return (long)(si.dwNumberOfProcessors > 0 ? si.dwNumberOfProcessors : 1);
}

static inline void vk_os_mkdir(const char* path) { (void)_mkdir(path); }

static inline bool vk_os_replace_file(const char* src, const char* dst) {
    if (MoveFileExA(src, dst, MOVEFILE_REPLACE_EXISTING)) return true;
    DeleteFileA(src);
    return false;
}

static inline void vk_os_mkdir_p_parent(const char* filepath) {
    char tmp[512];
    snprintf(tmp, sizeof(tmp), "%s", filepath);
    char* slash = nullptr;
    for (char* p = tmp; *p; ++p) {
        if (*p == '/' || *p == '\\') slash = p;
    }
    if (!slash || slash == tmp) return;
    *slash = '\0';
    for (char* p = tmp + 1; *p; ++p) {
        if (*p == '/' || *p == '\\') {
            if (p == tmp + 2 && tmp[1] == ':') continue;
            char saved = *p;
            *p = '\0';
            vk_os_mkdir(tmp);
            *p = saved;
        }
    }
    vk_os_mkdir(tmp);
}

static inline void vk_os_default_cache_dir(char* out, size_t out_cap) {
    const char* local = getenv("LOCALAPPDATA");
    if (local && local[0] != '\0') {
        snprintf(out, out_cap, "%s\\toeplitz_ls", local);
        return;
    }
    const char* temp = getenv("TEMP");
    if (temp && temp[0] != '\0') {
        snprintf(out, out_cap, "%s\\toeplitz_ls", temp);
        return;
    }
    snprintf(out, out_cap, ".\\toeplitz_ls_cache");
}

typedef HMODULE vk_os_lib_t;
static inline vk_os_lib_t vk_os_dlopen(const char* name) { return LoadLibraryA(name); }
static inline void* vk_os_dlsym(vk_os_lib_t lib, const char* sym) { return (void*)GetProcAddress(lib, sym); }
static inline void vk_os_dlclose(vk_os_lib_t lib) {
    if (lib) FreeLibrary(lib);
}

static inline bool vk_os_self_dir(const void* addr_in_module, char* out, size_t out_cap) {
    HMODULE hm = nullptr;
    if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT, (LPCSTR)addr_in_module, &hm)) {
        return false;
    }
    DWORD n = GetModuleFileNameA(hm, out, (DWORD)out_cap);
    if (n == 0 || n >= out_cap) return false;
    char* slash = nullptr;
    for (char* p = out; *p; ++p) {
        if (*p == '/' || *p == '\\') slash = p;
    }
    if (!slash) return false;
    *slash = '\0';
    return true;
}

static inline size_t vk_os_cpu_llc_bytes(void) {
    DWORD len = 0;
    if (GetLogicalProcessorInformation(nullptr, &len) || GetLastError() != ERROR_INSUFFICIENT_BUFFER || len == 0) return 0u;
    PSYSTEM_LOGICAL_PROCESSOR_INFORMATION buf = (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION)malloc(len);
    if (!buf) return 0u;
    size_t best_bytes = 0u;
    BYTE best_level = 0u;
    if (GetLogicalProcessorInformation(buf, &len)) {
        DWORD n = len / sizeof(*buf);
        for (DWORD i = 0; i < n; ++i) {
            if (buf[i].Relationship != RelationCache) continue;
            BYTE lvl = buf[i].Cache.Level;
            if (lvl < 2 || buf[i].Cache.Type == CacheInstruction) continue;
            size_t sz = (size_t)buf[i].Cache.Size;
            if (lvl > best_level || (lvl == best_level && sz > best_bytes)) {
                best_level = lvl;
                best_bytes = sz;
            }
        }
    }
    free(buf);
    return best_bytes;
}

static inline bool vk_os_amd_kfd_l2_bytes(uint32_t vendor_id, uint32_t device_id, bool has_pci, uint32_t pci_domain, uint32_t pci_bus, uint32_t pci_dev,
                                          uint32_t pci_fn, size_t* out_l2_bytes, size_t* out_line_bytes) {
    (void)vendor_id;
    (void)device_id;
    (void)has_pci;
    (void)pci_domain;
    (void)pci_bus;
    (void)pci_dev;
    (void)pci_fn;
    (void)out_l2_bytes;
    (void)out_line_bytes;
    return false;
}

#else /* POSIX (Linux / macOS) */

#    include <dlfcn.h>
#    include <pthread.h>
#    include <sys/stat.h>
#    if defined(__APPLE__)
#        include <sys/sysctl.h>
#    endif
#    include <time.h>
#    include <unistd.h>

typedef pthread_mutex_t vk_mutex_t;
#    define VK_MUTEX_INITIALIZER PTHREAD_MUTEX_INITIALIZER

static inline void vk_mutex_init(vk_mutex_t* m) { pthread_mutex_init(m, nullptr); }
static inline void vk_mutex_lock(vk_mutex_t* m) { pthread_mutex_lock(m); }
static inline void vk_mutex_unlock(vk_mutex_t* m) { pthread_mutex_unlock(m); }
static inline void vk_mutex_destroy(vk_mutex_t* m) { pthread_mutex_destroy(m); }

typedef pthread_rwlock_t vk_rwlock_t;
static inline void vk_rwlock_init(vk_rwlock_t* l) { pthread_rwlock_init(l, nullptr); }
static inline void vk_rwlock_rdlock(vk_rwlock_t* l) { pthread_rwlock_rdlock(l); }
static inline void vk_rwlock_wrlock(vk_rwlock_t* l) { pthread_rwlock_wrlock(l); }
static inline void vk_rwlock_rdunlock(vk_rwlock_t* l) { pthread_rwlock_unlock(l); }
static inline void vk_rwlock_wrunlock(vk_rwlock_t* l) { pthread_rwlock_unlock(l); }
static inline void vk_rwlock_destroy(vk_rwlock_t* l) { pthread_rwlock_destroy(l); }

typedef pthread_cond_t vk_cond_t;
static inline void vk_cond_init(vk_cond_t* c) { pthread_cond_init(c, nullptr); }
static inline void vk_cond_wait(vk_cond_t* c, vk_mutex_t* m) { pthread_cond_wait(c, m); }
static inline void vk_cond_signal(vk_cond_t* c) { pthread_cond_signal(c); }
static inline void vk_cond_destroy(vk_cond_t* c) { pthread_cond_destroy(c); }

typedef pthread_once_t vk_once_t;
#    define VK_ONCE_INIT PTHREAD_ONCE_INIT
static inline void vk_call_once(vk_once_t* once, void (*fn)(void)) { pthread_once(once, fn); }

static inline double vk_os_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static inline long vk_os_getpid(void) { return (long)getpid(); }

static inline long vk_os_cpu_count(void) {
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return (n > 0) ? n : 1;
}

static inline void vk_os_mkdir(const char* path) { (void)mkdir(path, 0755); }

static inline bool vk_os_replace_file(const char* src, const char* dst) {
    if (rename(src, dst) == 0) return true;
    (void)unlink(src);
    return false;
}

static inline void vk_os_mkdir_p_parent(const char* filepath) {
    char tmp[512];
    snprintf(tmp, sizeof(tmp), "%s", filepath);
    char* slash = strrchr(tmp, '/');
    if (!slash || slash == tmp) return;
    *slash = '\0';
    for (char* p = tmp + 1; *p; ++p) {
        if (*p == '/') {
            *p = '\0';
            vk_os_mkdir(tmp);
            *p = '/';
        }
    }
    vk_os_mkdir(tmp);
}

static inline void vk_os_default_cache_dir(char* out, size_t out_cap) {
    const char* home = getenv("HOME");
    if (home && home[0] != '\0') {
        snprintf(out, out_cap, "%s/.ihsnpeaks", home);
        return;
    }
    const char* xdg = getenv("XDG_CACHE_HOME");
    if (xdg && xdg[0] != '\0') {
        snprintf(out, out_cap, "%s/ihsnpeaks", xdg);
        return;
    }
    snprintf(out, out_cap, "/tmp/ihsnpeaks_vk_cache");
}

typedef void* vk_os_lib_t;
static inline vk_os_lib_t vk_os_dlopen(const char* name) { return dlopen(name, RTLD_LAZY | RTLD_LOCAL); }
static inline void* vk_os_dlsym(vk_os_lib_t lib, const char* sym) { return dlsym(lib, sym); }
static inline void vk_os_dlclose(vk_os_lib_t lib) {
    if (lib) dlclose(lib);
}

static inline bool vk_os_self_dir(const void* addr_in_module, char* out, size_t out_cap) {
    Dl_info info;
    if (!dladdr(addr_in_module, &info) || !info.dli_fname) return false;
    snprintf(out, out_cap, "%s", info.dli_fname);
    char* slash = strrchr(out, '/');
    if (!slash) return false;
    *slash = '\0';
    return true;
}

static inline size_t vk_os_cpu_llc_bytes(void) {
#    if defined(__APPLE__)
    uint64_t val = 0;
    size_t len = sizeof(val);
    if (sysctlbyname("hw.l3cachesize", &val, &len, nullptr, 0) == 0 && val >= 65536ULL) return (size_t)val;
    len = sizeof(val);
    if (sysctlbyname("hw.l2cachesize", &val, &len, nullptr, 0) == 0 && val >= 65536ULL) return (size_t)val;
    return 0u;
#    else
    int best_level = 0;
    size_t best_bytes = 0u;
    for (int idx = 0; idx < 8; ++idx) {
        char path[128], buf[64];
        snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu0/cache/index%d/type", idx);
        FILE* fp = fopen(path, "r");
        if (!fp) break;
        bool ok_type = false;
        if (fgets(buf, sizeof(buf), fp)) {
            ok_type = (strncmp(buf, "Unified", 7) == 0 || strncmp(buf, "Data", 4) == 0);
        }
        fclose(fp);
        if (!ok_type) continue;

        snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu0/cache/index%d/level", idx);
        fp = fopen(path, "r");
        int lvl = 0;
        if (fp) {
            if (fscanf(fp, "%d", &lvl) != 1) lvl = 0;
            fclose(fp);
        }
        if (lvl < 2) continue;

        snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu0/cache/index%d/size", idx);
        fp = fopen(path, "r");
        if (!fp) continue;
        unsigned long long sz = 0;
        char unit = '\0';
        int nread = fscanf(fp, "%llu%c", &sz, &unit);
        fclose(fp);
        if (nread < 1 || sz == 0) continue;
        size_t bytes = (unit == 'M' || unit == 'm') ? (size_t)(sz << 20) : ((unit == 'K' || unit == 'k') ? (size_t)(sz << 10) : (size_t)sz);
        if (lvl > best_level || (lvl == best_level && bytes > best_bytes)) {
            best_level = lvl;
            best_bytes = bytes;
        }
    }
    return best_bytes;
#    endif
}

static inline bool vk_os_amd_kfd_l2_bytes(uint32_t vendor_id, uint32_t device_id, bool has_pci, uint32_t pci_domain, uint32_t pci_bus, uint32_t pci_dev,
                                          uint32_t pci_fn, size_t* out_l2_bytes, size_t* out_line_bytes) {
#    if defined(__APPLE__)
    (void)vendor_id;
    (void)device_id;
    (void)has_pci;
    (void)pci_domain;
    (void)pci_bus;
    (void)pci_dev;
    (void)pci_fn;
    (void)out_l2_bytes;
    (void)out_line_bytes;
    return false;
#    else
    if (vendor_id != 0x1002u) return false;
    uint32_t want_loc = (pci_bus << 8) | ((pci_dev & 0x1fu) << 3) | (pci_fn & 0x7u);
    for (int node = 0; node < 32; ++node) {
        char path[192], line[256];
        snprintf(path, sizeof(path), "/sys/class/kfd/kfd/topology/nodes/%d/properties", node);
        FILE* fp = fopen(path, "r");
        if (!fp) continue;
        uint32_t vid = 0, did = 0, dom = 0, loc = 0;
        while (fgets(line, sizeof(line), fp)) {
            unsigned long long v = 0;
            if (sscanf(line, "vendor_id %llu", &v) == 1)
                vid = (uint32_t)v;
            else if (sscanf(line, "device_id %llu", &v) == 1)
                did = (uint32_t)v;
            else if (sscanf(line, "domain %llu", &v) == 1)
                dom = (uint32_t)v;
            else if (sscanf(line, "location_id %llu", &v) == 1)
                loc = (uint32_t)v;
        }
        fclose(fp);
        if (vid != vendor_id || did != device_id) continue;
        if (has_pci && (dom != pci_domain || loc != want_loc)) continue;

        /* Collect unique (level, sibling_map) cache slices for level 2 & 3 (shared L2 + Infinity Cache) */
        struct {
            int level;
            size_t bytes;
            char sib[128];
        } seen[32];
        size_t nseen = 0;
        size_t best_line = 0u;
        for (int c = 0; c < 128; ++c) {
            snprintf(path, sizeof(path), "/sys/class/kfd/kfd/topology/nodes/%d/caches/%d/properties", node, c);
            FILE* cf = fopen(path, "r");
            if (!cf) break;
            int lvl = 0;
            unsigned long long sz_kb = 0, ctype = 0, cline = 0;
            char sib[128] = {0};
            while (fgets(line, sizeof(line), cf)) {
                unsigned long long v = 0;
                if (sscanf(line, "level %d", &lvl) == 1) {
                } else if (sscanf(line, "size %llu", &v) == 1) {
                    sz_kb = v;
                } else if (sscanf(line, "cache_line_size %llu", &v) == 1) {
                    cline = v;
                } else if (sscanf(line, "type %llu", &v) == 1) {
                    ctype = v;
                } else if (strncmp(line, "sibling_map ", 12) == 0) {
                    snprintf(sib, sizeof(sib), "%.127s", line + 12);
                }
            }
            fclose(cf);
            /* Skip instruction-only caches (bit 1 without data/unified bits 0|2) */
            if (lvl < 2 || lvl > 3 || sz_kb == 0 || ((ctype & 2ull) != 0 && (ctype & 5ull) == 0)) continue;
            if (lvl == 2 && cline >= 32 && cline <= 256 && cline > best_line) best_line = (size_t)cline;
            size_t bytes = (size_t)(sz_kb << 10);
            bool dup = false;
            for (size_t k = 0; k < nseen; ++k) {
                if (seen[k].level == lvl && strcmp(seen[k].sib, sib) == 0) {
                    if (bytes > seen[k].bytes) seen[k].bytes = bytes;
                    dup = true;
                    break;
                }
            }
            if (!dup && nseen < 32u) {
                seen[nseen].level = lvl;
                seen[nseen].bytes = bytes;
                snprintf(seen[nseen].sib, sizeof(seen[nseen].sib), "%s", sib);
                ++nseen;
            }
        }
        size_t total = 0u;
        for (size_t k = 0; k < nseen; ++k) total += seen[k].bytes;
        if (total >= 65536u) {
            if (out_l2_bytes) *out_l2_bytes = total;
            if (out_line_bytes && best_line > 0u) *out_line_bytes = best_line;
            return true;
        }
    }
    return false;
#    endif
}

#endif /* _WIN32 */

#endif /* TLS_VK_OS_H */
