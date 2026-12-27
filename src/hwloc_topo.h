#ifndef HWLOC_TOPO_H
#define HWLOC_TOPO_H

#include <errno.h>
#include <hwloc.h>
#include <limits.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#ifndef PATH_MAX
#    define PATH_MAX 4096
#endif

#ifndef MAX_L3_POOLS
#    define MAX_L3_POOLS 16
#endif
#ifndef MAX_NUMA_NODES
#    define MAX_NUMA_NODES 16
#endif
#define MAX_CORES_PER_POOL 128
#define MAX_SMT_PER_CORE 8

typedef struct {
    int pool_idx;
    int worker_idx;
    int core_idx;
    int pu_idx;
    int os_pu_index;
} pu_binding_t;

typedef struct {
    int domain_idx;
    int numa_node_idx;
    int numa_os_index;
    int num_cores;
    int num_pus;
    int smt_per_core;
    size_t l3_cache_bytes;
    size_t l2_cache_bytes_total;
    pu_binding_t phase1[MAX_CORES_PER_POOL];
    int phase1_count;
    pu_binding_t phase2[MAX_CORES_PER_POOL * (MAX_SMT_PER_CORE - 1)];
    int phase2_count;
} l3_domain_t;

typedef struct topo_config {
    int num_pools;
    int threads_per_pool[MAX_L3_POOLS];
    int total_workers;
    bool smt_available;
    int smt_per_core;
    l3_domain_t domains[MAX_L3_POOLS];
    pu_binding_t* all_bindings[MAX_L3_POOLS];
    int all_bindings_count[MAX_L3_POOLS];
    int total_cores;
    int total_physical_pus;
    int num_numa_nodes;
    int numa_os_indices[MAX_NUMA_NODES];
    int l3_depth;
    int chunk_size;
    hwloc_topology_t topo;
} topo_config_t;

static size_t hwloc_sum_cache_bytes_covering(hwloc_topology_t topo, hwloc_obj_type_t type, hwloc_const_cpuset_t active_set);

static void topo_build_domains(hwloc_topology_t topology, topo_config_t* cfg) {
    int l3_depth = hwloc_get_type_depth(topology, HWLOC_OBJ_L3CACHE);
    int num_l3 = (l3_depth >= 0) ? hwloc_get_nbobjs_by_depth(topology, l3_depth) : 0;
    bool synthetic_single = (num_l3 <= 0);
    if (synthetic_single) num_l3 = 1;

    cfg->num_pools = num_l3 > MAX_L3_POOLS ? MAX_L3_POOLS : num_l3;
    cfg->total_cores = 0;
    cfg->total_physical_pus = 0;
    cfg->smt_per_core = 0;
    cfg->l3_depth = l3_depth;

    int numa_depth = hwloc_get_type_depth(topology, HWLOC_OBJ_NUMANODE);
    int raw_numa = (numa_depth >= 0) ? hwloc_get_nbobjs_by_depth(topology, numa_depth) : 0;
    cfg->num_numa_nodes = raw_numa > 0 ? (raw_numa > MAX_NUMA_NODES ? MAX_NUMA_NODES : raw_numa) : 1;
    for (int n = 0; n < cfg->num_numa_nodes; n++) {
        if (raw_numa > 0 && numa_depth >= 0) {
            hwloc_obj_t nobj = hwloc_get_obj_by_depth(topology, numa_depth, (unsigned)n);
            cfg->numa_os_indices[n] = nobj ? (int)nobj->os_index : n;
        } else {
            cfg->numa_os_indices[n] = 0;
        }
    }

    for (int d = 0; d < cfg->num_pools; d++) {
        l3_domain_t* dom = &cfg->domains[d];
        dom->domain_idx = d;
        dom->numa_node_idx = 0;
        dom->numa_os_index = cfg->numa_os_indices[0];
        dom->l3_cache_bytes = 0;
        dom->l2_cache_bytes_total = 0;

        hwloc_cpuset_t search_set = NULL;
        hwloc_obj_t l3_obj = NULL;
        if (!synthetic_single) {
            l3_obj = hwloc_get_obj_by_depth(topology, l3_depth, (unsigned)d);
            if (l3_obj) {
                search_set = l3_obj->cpuset;
                dom->l3_cache_bytes = (size_t)l3_obj->attr->cache.size;
            }
        } else {
            hwloc_obj_t machine = hwloc_get_obj_by_type(topology, HWLOC_OBJ_MACHINE, 0);
            if (machine) search_set = machine->cpuset;
        }
        if (!search_set) {
            dom->num_cores = 0;
            dom->num_pus = 0;
            dom->smt_per_core = 1;
            dom->phase1_count = 0;
            dom->phase2_count = 0;
            continue;
        }

        dom->l2_cache_bytes_total = hwloc_sum_cache_bytes_covering(topology, HWLOC_OBJ_L2CACHE, search_set);
        if (dom->l3_cache_bytes == 0) {
            dom->l3_cache_bytes = hwloc_sum_cache_bytes_covering(topology, HWLOC_OBJ_L3CACHE, search_set);
        }

        if (raw_numa > 0 && numa_depth >= 0) {
            for (int n = 0; n < cfg->num_numa_nodes; n++) {
                hwloc_obj_t nobj = hwloc_get_obj_by_depth(topology, numa_depth, (unsigned)n);
                if (nobj && nobj->cpuset && hwloc_bitmap_intersects(nobj->cpuset, search_set)) {
                    dom->numa_node_idx = n;
                    dom->numa_os_index = (int)nobj->os_index;
                    break;
                }
            }
        }

        dom->num_cores = hwloc_get_nbobjs_inside_cpuset_by_type(topology, search_set, HWLOC_OBJ_CORE);
        dom->num_pus = hwloc_get_nbobjs_inside_cpuset_by_type(topology, search_set, HWLOC_OBJ_PU);
        if (dom->num_cores < 0) dom->num_cores = 0;
        if (dom->num_pus < 0) dom->num_pus = 0;
        dom->smt_per_core = (dom->num_cores > 0) ? (dom->num_pus / dom->num_cores) : 1;
        if (dom->smt_per_core < 1) dom->smt_per_core = 1;
        if (dom->smt_per_core > cfg->smt_per_core) cfg->smt_per_core = dom->smt_per_core;
        cfg->total_cores += dom->num_cores;
        cfg->total_physical_pus += dom->num_pus;

        // Phase 1: one thread per core (first PU of each core)
        dom->phase1_count = 0;
        hwloc_obj_t core = NULL;
        int core_idx = 0;
        while ((core = hwloc_get_next_obj_inside_cpuset_by_type(topology, search_set, HWLOC_OBJ_CORE, core)) != NULL) {
            hwloc_obj_t pu = hwloc_get_next_obj_inside_cpuset_by_type(topology, core->cpuset, HWLOC_OBJ_PU, NULL);
            if (pu && dom->phase1_count < MAX_CORES_PER_POOL) {
                pu_binding_t* b = &dom->phase1[dom->phase1_count];
                b->pool_idx = d;
                b->worker_idx = dom->phase1_count;
                b->core_idx = core_idx;
                b->pu_idx = 0;
                b->os_pu_index = (int)pu->os_index;
                dom->phase1_count++;
            }
            core_idx++;
        }

        // Phase 2: additional SMT siblings (PU1, PU2, ... per core)
        dom->phase2_count = 0;
        core = NULL;
        core_idx = 0;
        while ((core = hwloc_get_next_obj_inside_cpuset_by_type(topology, search_set, HWLOC_OBJ_CORE, core)) != NULL) {
            hwloc_obj_t pu = NULL;
            int pu_rank = 0;
            while ((pu = hwloc_get_next_obj_inside_cpuset_by_type(topology, core->cpuset, HWLOC_OBJ_PU, pu)) != NULL) {
                if (pu_rank > 0 && dom->phase2_count < MAX_CORES_PER_POOL * (MAX_SMT_PER_CORE - 1)) {
                    pu_binding_t* b = &dom->phase2[dom->phase2_count];
                    b->pool_idx = d;
                    b->core_idx = core_idx;
                    b->pu_idx = pu_rank;
                    b->os_pu_index = (int)pu->os_index;
                    dom->phase2_count++;
                }
                pu_rank++;
            }
            core_idx++;
        }

        // Fallback for VMs/containers where hwloc exposes PUs without CORE objects
        if (dom->phase1_count == 0 && dom->num_pus > 0) {
            hwloc_obj_t pu = NULL;
            while ((pu = hwloc_get_next_obj_inside_cpuset_by_type(topology, search_set, HWLOC_OBJ_PU, pu)) != NULL) {
                if (dom->phase1_count < MAX_CORES_PER_POOL) {
                    pu_binding_t* b = &dom->phase1[dom->phase1_count];
                    b->pool_idx = d;
                    b->worker_idx = dom->phase1_count;
                    b->core_idx = dom->phase1_count;
                    b->pu_idx = 0;
                    b->os_pu_index = (int)pu->os_index;
                    dom->phase1_count++;
                }
            }
        }
    }

    cfg->smt_available = (cfg->smt_per_core > 1);
}

static void topo_assign_workers(topo_config_t* cfg, int max_total_threads) {
    int budget = max_total_threads;
    if (budget < 1) budget = cfg->total_physical_pus;

    // Determine cores_per_pool (max physical cores available in any single domain)
    int cores_per_pool = 0;
    for (int d = 0; d < cfg->num_pools; d++) {
        if (cfg->domains[d].phase1_count > cores_per_pool) cores_per_pool = cfg->domains[d].phase1_count;
    }
    if (cores_per_pool < 1) cores_per_pool = 1;

    // Determine how many pools to activate.
    // If budget >= total_physical_pus (or default), use all pools.
    // Otherwise create just enough pools to hold the threads.
    int required_pools;
    if (budget >= cfg->total_physical_pus) {
        required_pools = cfg->num_pools;
    } else {
        required_pools = (budget + cores_per_pool - 1) / cores_per_pool;
        if (required_pools > cfg->num_pools) required_pools = cfg->num_pools;
    }
    if (required_pools < 1) required_pools = 1;

    // Distribute threads evenly across required pools.
    // First 'remainder' pools get base+1 threads, the rest get base.
    int base = budget / required_pools;
    int remainder = budget % required_pools;

    for (int d = 0; d < cfg->num_pools; d++) {
        if (d < required_pools) {
            cfg->threads_per_pool[d] = base + (d < remainder ? 1 : 0);
        } else {
            cfg->threads_per_pool[d] = 0;
        }
    }

    // Build per-pool flat binding arrays: phase1 entries first, then phase2 (SMT siblings)
    int min_threads = INT32_MAX;
    cfg->total_workers = 0;
    for (int d = 0; d < cfg->num_pools; d++) {
        l3_domain_t* dom = &cfg->domains[d];
        int avail = dom->phase1_count + dom->phase2_count;
        int n = cfg->threads_per_pool[d];
        if (n > avail) n = avail;
        cfg->all_bindings[d] = (pu_binding_t*)calloc(n > 0 ? (size_t)n : 1U, sizeof(pu_binding_t));
        if (!cfg->all_bindings[d]) {
            cfg->threads_per_pool[d] = 0;
            cfg->all_bindings_count[d] = 0;
            continue;
        }

        int filled = 0;
        for (int i = 0; i < dom->phase1_count && filled < n; i++) {
            cfg->all_bindings[d][filled] = dom->phase1[i];
            cfg->all_bindings[d][filled].worker_idx = filled;
            filled++;
        }
        for (int i = 0; i < dom->phase2_count && filled < n; i++) {
            cfg->all_bindings[d][filled] = dom->phase2[i];
            cfg->all_bindings[d][filled].worker_idx = filled;
            filled++;
        }
        cfg->threads_per_pool[d] = filled;
        cfg->all_bindings_count[d] = filled;
        cfg->total_workers += filled;
        if (filled > 0 && filled < min_threads) min_threads = filled;
    }

    // chunk_size: smallest multiple of min_threads_per_pool that is strictly greater than the number of active pools
    int active_pools = required_pools;
    if (min_threads > 0 && min_threads < INT32_MAX) {
        int k = (active_pools / min_threads) + 1;
        cfg->chunk_size = k * min_threads;
    } else {
        cfg->chunk_size = 1;
    }
}

static topo_config_t* probe_topology(int max_total_threads) {
    hwloc_topology_t topology;
    if (hwloc_topology_init(&topology) != 0) {
        fprintf(stderr, "hwloc_topology_init failed\n");
        return NULL;
    }
    if (hwloc_topology_load(topology) != 0) {
        fprintf(stderr, "hwloc_topology_load failed\n");
        hwloc_topology_destroy(topology);
        return NULL;
    }

    topo_config_t* cfg = (topo_config_t*)calloc(1, sizeof(topo_config_t));
    if (!cfg) {
        hwloc_topology_destroy(topology);
        return NULL;
    }
    cfg->topo = topology;
    topo_build_domains(topology, cfg);
    topo_assign_workers(cfg, max_total_threads);
    return cfg;
}

static void print_topology_summary(const topo_config_t* cfg) {
    printf("Hardware topology:\n");
    printf("  NUMA nodes:                     %d\n", cfg->num_numa_nodes);
    printf("  L3 cache domains (threadpools): %d\n", cfg->num_pools);
    printf("  Total physical cores:           %d\n", cfg->total_cores);
    printf("  Total PUs (incl. SMT):          %d\n", cfg->total_physical_pus);
    printf("  SMT per core:                   %d (%s)\n", cfg->smt_per_core, cfg->smt_available ? "enabled" : "disabled");
    printf("  Total workers allocated:        %d\n", cfg->total_workers);
    printf("  Dispatch chunk size:            %d\n", cfg->chunk_size);

    for (int d = 0; d < cfg->num_pools; d++) {
        const l3_domain_t* dom = &cfg->domains[d];
        size_t l2_l3_mib = (dom->l3_cache_bytes + dom->l2_cache_bytes_total) >> 20;
        if (cfg->num_numa_nodes > 1) {
            printf("  Pool %d (L3#%d, NUMA#%d): %d cores, %d PUs, %zu MiB L2+L3, %d workers\n", d, dom->domain_idx, dom->numa_node_idx, dom->num_cores,
                   dom->num_pus, l2_l3_mib, cfg->threads_per_pool[d]);
        } else {
            printf("  Pool %d (L3#%d): %d cores, %d PUs, %zu MiB L2+L3, %d workers\n", d, dom->domain_idx, dom->num_cores, dom->num_pus, l2_l3_mib,
                   cfg->threads_per_pool[d]);
        }
        if (cfg->threads_per_pool[d] > 0 && cfg->all_bindings[d]) {
            int show = cfg->threads_per_pool[d] < 8 ? cfg->threads_per_pool[d] : 8;
            printf("    PUs: ");
            for (int w = 0; w < show; w++) {
                printf("%d%s", cfg->all_bindings[d][w].os_pu_index, w < show - 1 ? "," : "");
            }
            if (cfg->threads_per_pool[d] > 8) printf(",...");
            printf("\n");
        }
    }
}

static int save_topology_config(const topo_config_t* cfg, bool verbose) {
    const char* home = getenv("HOME");
    if (!home || home[0] == '\0') {
        if (verbose) fprintf(stderr, "HOME is unset; skipping hwloc topology export\n");
        return -1;
    }

    char dirpath[PATH_MAX];
    int n = snprintf(dirpath, sizeof(dirpath), "%s/.ihsnpeaks", home);
    if (n < 0 || (size_t)n >= sizeof(dirpath)) {
        if (verbose) fprintf(stderr, "Topology config directory path is too long\n");
        return -1;
    }
    if (mkdir(dirpath, 0755) != 0 && errno != EEXIST) {
        if (verbose) fprintf(stderr, "Failed to create %s: %s\n", dirpath, strerror(errno));
        return -1;
    }

    char xmlpath[PATH_MAX];
    n = snprintf(xmlpath, sizeof(xmlpath), "%s/hwloc_config", dirpath);
    if (n < 0 || (size_t)n >= sizeof(xmlpath)) {
        if (verbose) fprintf(stderr, "Topology config file path is too long\n");
        return -1;
    }

    char tmppath[PATH_MAX];
    n = snprintf(tmppath, sizeof(tmppath), "%s/hwloc_config.tmp.%ld", dirpath, (long)getpid());
    if (n < 0 || (size_t)n >= sizeof(tmppath)) {
        if (verbose) fprintf(stderr, "Topology temp path is too long\n");
        return -1;
    }

    if (hwloc_topology_export_xml(cfg->topo, tmppath, 0) != 0) {
        int saved_errno = errno;
        unlink(tmppath);
        if (verbose) {
            fprintf(stderr, "Failed to export hwloc topology to %s (%s)\n", xmlpath, saved_errno ? strerror(saved_errno) : "export error");
        }
        return -1;
    }
    if (rename(tmppath, xmlpath) != 0) {
        int saved_errno = errno;
        unlink(tmppath);
        if (verbose) {
            fprintf(stderr, "Failed to install hwloc topology at %s (%s)\n", xmlpath, strerror(saved_errno));
        }
        return -1;
    }
    if (verbose) {
        printf("Hardware topology saved to %s\n", xmlpath);
        print_topology_summary(cfg);
    }
    return 0;
}

static topo_config_t* load_or_probe_topology(bool do_generate, int max_total_threads) {
    topo_config_t* cfg = probe_topology(max_total_threads);
    if (!cfg) return NULL;

    if (do_generate) {
        (void)save_topology_config(cfg, true);
        return cfg;
    }

    // Best-effort silent auto-save when no cached config exists yet.
    const char* home = getenv("HOME");
    if (home && home[0] != '\0') {
        char xmlpath[PATH_MAX];
        int n = snprintf(xmlpath, sizeof(xmlpath), "%s/.ihsnpeaks/hwloc_config", home);
        struct stat st;
        if (n >= 0 && (size_t)n < sizeof(xmlpath) && stat(xmlpath, &st) != 0) {
            (void)save_topology_config(cfg, false);
        }
    }
    return cfg;
}

static void bind_thread_os_pu(const topo_config_t* cfg, int os_pu_index) {
    if (!cfg || !cfg->topo || os_pu_index < 0) return;
    hwloc_cpuset_t cpuset = hwloc_bitmap_alloc();
    if (!cpuset) return;
    hwloc_bitmap_only(cpuset, (unsigned)os_pu_index);

    if (hwloc_set_cpubind(cfg->topo, cpuset, HWLOC_CPUBIND_THREAD) != 0) {
        fprintf(stderr, "Warning: cpubind failed for PU %d\n", os_pu_index);
    }
    hwloc_bitmap_free(cpuset);
}

static void bind_thread_pu(const topo_config_t* cfg, int pool_idx, int worker_idx) {
    if (!cfg || pool_idx < 0 || pool_idx >= cfg->num_pools) return;
    if (worker_idx < 0 || worker_idx >= cfg->all_bindings_count[pool_idx] || !cfg->all_bindings[pool_idx]) return;
    bind_thread_os_pu(cfg, cfg->all_bindings[pool_idx][worker_idx].os_pu_index);
}

static void bind_thread_l3_domain(const topo_config_t* cfg, int pool_idx) {
    if (!cfg || !cfg->topo || pool_idx < 0 || pool_idx >= cfg->num_pools) return;

    hwloc_cpuset_t cpuset = NULL;
    if (cfg->l3_depth >= 0) {
        hwloc_obj_t l3_obj = hwloc_get_obj_by_depth(cfg->topo, cfg->l3_depth, (unsigned)pool_idx);
        if (l3_obj) cpuset = l3_obj->cpuset;
    }
    if (!cpuset) {
        hwloc_obj_t machine = hwloc_get_obj_by_type(cfg->topo, HWLOC_OBJ_MACHINE, 0);
        if (machine) cpuset = machine->cpuset;
    }
    if (!cpuset) return;

    if (hwloc_set_cpubind(cfg->topo, cpuset, HWLOC_CPUBIND_THREAD) != 0) {
        fprintf(stderr, "Warning: L3-domain cpubind failed for pool %d\n", pool_idx);
    }
}

static void bind_thread_numa_domain(const topo_config_t* cfg, int numa_node_idx) {
    if (!cfg || !cfg->topo || numa_node_idx < 0 || numa_node_idx >= cfg->num_numa_nodes) return;
    hwloc_cpuset_t cpuset = NULL;
    int numa_depth = hwloc_get_type_depth(cfg->topo, HWLOC_OBJ_NUMANODE);
    if (numa_depth >= 0) {
        hwloc_obj_t nobj = hwloc_get_obj_by_depth(cfg->topo, numa_depth, (unsigned)numa_node_idx);
        if (nobj) cpuset = nobj->cpuset;
    }
    if (!cpuset) {
        hwloc_obj_t machine = hwloc_get_obj_by_type(cfg->topo, HWLOC_OBJ_MACHINE, 0);
        if (machine) cpuset = machine->cpuset;
    }
    if (!cpuset) return;

    if (hwloc_set_cpubind(cfg->topo, cpuset, HWLOC_CPUBIND_THREAD) != 0) {
        fprintf(stderr, "Warning: NUMA-domain cpubind failed for node %d\n", numa_node_idx);
    }
}

static int topo_find_numa_by_os_index(const topo_config_t* cfg, int os_numa_idx) {
    if (!cfg || cfg->num_numa_nodes <= 1 || os_numa_idx < 0) return 0;
    for (int n = 0; n < cfg->num_numa_nodes; n++) {
        if (cfg->numa_os_indices[n] == os_numa_idx) return n;
    }
    return 0;
}

/* Query Linux sysfs for the OS NUMA node of a PCIe device (works even when static
 * hwloc is compiled with --disable-pci). Returns -1 if unavailable. */
static int topo_pci_numa_node(uint32_t domain, uint32_t bus, uint32_t dev, uint32_t func) {
#if defined(__linux__)
    char path[128];
    snprintf(path, sizeof(path), "/sys/bus/pci/devices/%04x:%02x:%02x.%u/numa_node", domain, bus, dev, func);
    FILE* fp = fopen(path, "r");
    if (!fp) return -1;
    int node = -1;
    if (fscanf(fp, "%d", &node) != 1) node = -1;
    fclose(fp);
    return node;
#else
    (void)domain;
    (void)bus;
    (void)dev;
    (void)func;
    return -1;
#endif
}

static size_t topo_domain_cache_bytes(const topo_config_t* cfg, int pool_idx) {
    if (!cfg || pool_idx < 0 || pool_idx >= cfg->num_pools) return 0U;
    return cfg->domains[pool_idx].l3_cache_bytes + cfg->domains[pool_idx].l2_cache_bytes_total;
}

static size_t hwloc_sum_cache_bytes_covering(hwloc_topology_t topo, hwloc_obj_type_t type, hwloc_const_cpuset_t active_set) {
    int depth = hwloc_get_type_depth(topo, type);
    if (depth < 0) return 0;
    int count = hwloc_get_nbobjs_by_depth(topo, depth);
    size_t total = 0;
    for (int i = 0; i < count; i++) {
        hwloc_obj_t obj = hwloc_get_obj_by_depth(topo, depth, (unsigned)i);
        if (!obj || obj->attr->cache.size == 0) continue;
        if (!active_set || hwloc_bitmap_intersects(obj->cpuset, active_set)) {
            total += (size_t)obj->attr->cache.size;
        }
    }
    return total;
}

static size_t topo_l2_l3_bytes_per_thread(const topo_config_t* cfg, int active_threads, bool use_hwloc_bind) {
    if (active_threads <= 1) return 0;

    hwloc_topology_t topo = cfg ? cfg->topo : NULL;
    bool owned_topo = false;
    if (!topo) {
        if (hwloc_topology_init(&topo) != 0) return 0;
        if (hwloc_topology_load(topo) != 0) {
            hwloc_topology_destroy(topo);
            return 0;
        }
        owned_topo = true;
    }

    size_t total_bytes = 0;
    if (cfg && use_hwloc_bind && cfg->total_workers > 0) {
        hwloc_cpuset_t active_set = hwloc_bitmap_alloc();
        if (active_set) {
            int remaining = active_threads;
            for (int d = 0; d < cfg->num_pools && remaining > 0; d++) {
                int n = cfg->all_bindings_count[d];
                for (int w = 0; w < n && remaining > 0; w++) {
                    hwloc_bitmap_set(active_set, (unsigned)cfg->all_bindings[d][w].os_pu_index);
                    remaining--;
                }
            }
            if (!hwloc_bitmap_iszero(active_set)) {
                total_bytes =
                    hwloc_sum_cache_bytes_covering(topo, HWLOC_OBJ_L2CACHE, active_set) + hwloc_sum_cache_bytes_covering(topo, HWLOC_OBJ_L3CACHE, active_set);
            }
            hwloc_bitmap_free(active_set);
        }
    } else {
        int l2_depth = hwloc_get_type_depth(topo, HWLOC_OBJ_L2CACHE);
        int nl2 = (l2_depth >= 0) ? hwloc_get_nbobjs_by_depth(topo, l2_depth) : 0;
        size_t l2_sum = hwloc_sum_cache_bytes_covering(topo, HWLOC_OBJ_L2CACHE, NULL);
        size_t l2_active = l2_sum;
        if (nl2 > 0 && active_threads < nl2) {
            l2_active = (l2_sum / (size_t)nl2) * (size_t)active_threads;
        }
        size_t l3_sum = hwloc_sum_cache_bytes_covering(topo, HWLOC_OBJ_L3CACHE, NULL);
        total_bytes = l2_active + l3_sum;
    }

    if (owned_topo) hwloc_topology_destroy(topo);
    return total_bytes / (size_t)active_threads;
}

static void free_topology(topo_config_t* cfg) {
    if (!cfg) return;
    for (int d = 0; d < cfg->num_pools; d++) {
        free(cfg->all_bindings[d]);
        cfg->all_bindings[d] = NULL;
    }
    if (cfg->topo) hwloc_topology_destroy(cfg->topo);
    free(cfg);
}

#endif  // HWLOC_TOPO_H
