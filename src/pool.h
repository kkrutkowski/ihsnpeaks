#ifndef POOL_H
#define POOL_H

#include <klib/kthread.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hwloc_topo.h"

// Forward declarations resolved by inclusion order in main.c / tests:
//   process_target(), process_target_offload(), offload_backend_ops_t are
//   declared before pool.h (via process.h).

typedef enum { WORKER_ROLE_COMPUTE = 0, WORKER_ROLE_OFFLOAD = 1, WORKER_ROLE_COMPUTE_SPARE = 2, WORKER_ROLE_COMPUTE_SPARE_GROUP = 3 } worker_role_t;

typedef struct {
    int device_id;
    int numa_node_idx;
    int recommended_streams;
    int optimal_streams; /* >0: probed optimal GPU stream count (falls back to recommended_streams) */
    bool is_discrete;
    bool has_fp16;
    bool supports_gpu_peak_scan;
    int spares_beneficial;          /* 0 = heuristic, 1 = empirically enabled (conditional), -1 = disabled */
    uint64_t min_spares_work_aov;   /* 0 = default (350000); UINT64_MAX = never use spares for AoV */
    uint64_t min_spares_work_ihs;   /* 0 = default (1000000); UINT64_MAX = never use spares for IHS */
    uint32_t max_spares_M;          /* 0 = default (20000); upper avgLen bound for same-NUMA spares */
    double gpu_vs_cpu_ratio;        /* >0: measured GPU/CPU throughput ratio for tail-guard */
    double gpu_spares_vs_cpu_ratio; /* >0: measured max(GPU, GPU+spares)/CPU ratio */
    /* GB/BLS calibration fields (modes m3-m6, populated by --generate) */
    int eval_calibrated;
    double bls_gpu_vs_cpu_ratio;
    double gb_gpu_vs_cpu_ratio;
    int bls_spares_beneficial; /* 1 = enabled, -1 = disabled, 0 = uncalibrated */
    int gb_spares_beneficial;  /* 1 = enabled, -1 = disabled, 0 = uncalibrated */
    unsigned bls_refine_mask;  /* bit0=m2, bit1=m3, bit2=m4, bit3=m6: 1=GPU refine, 0=CPU refine */
    unsigned gb_refine_mask;   /* bit0=m2, bit1=m3, bit2=m4, bit3=m6: 1=GPU refine, 0=CPU refine */
} offload_device_desc_t;

typedef struct {
    worker_role_t role;
    kt_thread_sched_t sched;
    int pool_idx;
    int numa_node_idx;
    int core_idx;
    int os_pu_index;
    int bind_mode;
    int offload_device_id;
    int group_threads;    /* >0 for WORKER_ROLE_COMPUTE_SPARE_GROUP: directPool worker count */
    int* group_os_pus;    /* optional [group_threads] strict PU bindings for group workers */
    int* group_pool_idxs; /* optional [group_threads] L3 pool bindings for group workers */
} worker_plan_t;

typedef struct {
    worker_plan_t* workers;
    int n_workers;
    int n_compute;
    int n_offload;
    int n_spare;
    bool cache_capped;
} batch_role_plan_t;

static inline const char* worker_role_name(worker_role_t role) {
    switch (role) {
        case WORKER_ROLE_COMPUTE:
            return "COMPUTE";
        case WORKER_ROLE_OFFLOAD:
            return "OFFLOAD";
        case WORKER_ROLE_COMPUTE_SPARE:
            return "COMPUTE_SPARE";
        case WORKER_ROLE_COMPUTE_SPARE_GROUP:
            return "COMPUTE_SPARE_GROUP";
    }
    return "UNKNOWN";
}

static inline void batch_role_plan_free(batch_role_plan_t* plan) {
    if (!plan) return;
    if (plan->workers) {
        for (int i = 0; i < plan->n_workers; i++) {
            free(plan->workers[i].group_os_pus);
            free(plan->workers[i].group_pool_idxs);
        }
        free(plan->workers);
    }
    plan->workers = NULL;
    plan->n_workers = 0;
    plan->n_compute = 0;
    plan->n_offload = 0;
    plan->n_spare = 0;
    plan->cache_capped = false;
}

/* Estimate L2+L3 cache-safe worker cap for a single L3 domain.
 * Only applied in auto-jobs mode (params->jobs == 0); explicit -j always wins. */
static inline int batch_domain_cache_worker_cap(const topo_config_t* topo, int pool_idx, const parameters* params) {
    if (!topo || !params || pool_idx < 0 || pool_idx >= topo->num_pools) return 1;
    const l3_domain_t* dom = &topo->domains[pool_idx];
    int max_pus = dom->num_pus > 0 ? dom->num_pus : 1;
    if (params->jobs > 0 || mode_uses_direct_eval_grid(params->mode)) return max_pus;

    size_t dom_cache = topo_domain_cache_bytes(topo, pool_idx);
    if (dom_cache == 0U || dom->num_cores <= 0 || params->avgLen == 0U) return max_pus;

    size_t bytes_per_pt = (params->mode > 0) ? 60U : 20U;
    size_t ws = (size_t)params->avgLen * bytes_per_pt;
    if (ws == 0U || ws * (size_t)max_pus <= dom_cache) return max_pus;

    int fit = (int)(dom_cache / ws);
    int floor_cap = dom->num_cores / 2;
    if (floor_cap < 1) floor_cap = 1;
    if (fit < floor_cap) fit = floor_cap;
    if (ws * (size_t)dom->num_cores >= dom_cache && fit > dom->num_cores) {
        fit = dom->num_cores;
    }
    if (fit > max_pus) fit = max_pus;
    return fit;
}

/* Composite workload score f(M, N, d) used to gate same-NUMA CPU spares in -m0.
 * Scales linearly with N * d and accounts for measurement count M. */
static inline uint64_t batch_spares_work_score(const parameters* params) {
    if (!params) return 0ULL;
    uint64_t nfreq = (uint64_t)params->maxFreqCount;
    uint64_t terms = (params->nterms > 0) ? (uint64_t)params->nterms : 1ULL;
    uint64_t m_factor_x1000 = 1000ULL + (uint64_t)params->avgLen;
    return (nfreq * terms / 1000ULL) * m_factor_x1000 + ((nfreq * terms % 1000ULL) * m_factor_x1000) / 1000ULL;
}

/* Workload-adaptive decision for enabling spare CPU workers
 * alongside GPU offload workers on the same NUMA node.
 * In -m1/-m2, all local cores act as offload+reevaluation workers instead of spares. */
static inline bool batch_workload_wants_spares(const parameters* params, const offload_device_desc_t* dev) {
    if (!params || !dev) return false;
    const char* no_sp = getenv("IHSNPEAKS_NO_SPARES");
    if (no_sp && no_sp[0] != '\0' && strcmp(no_sp, "0") != 0) return false;
    if (params->mode >= 3) {
        /* m5/m6: multi-threaded CPU directPool co-worker runs on remaining disjoint cores
         * alongside GPU feeders with zero tail-stall unless calibration explicitly disabled it. */
        if (mode_uses_direct_eval_grid(params->mode)) {
            if (!dev->eval_calibrated) return true;
            int flag = (params->gbEvalMode == GB_EVAL_BLS) ? dev->bls_spares_beneficial : dev->gb_spares_beneficial;
            return flag != -1;
        }
        /* m3/m4: 1-thread CPU spares on disjoint cores only when --generate proved benefit. */
        if (!dev->eval_calibrated) return false;
        int flag = (params->gbEvalMode == GB_EVAL_BLS) ? dev->bls_spares_beneficial : dev->gb_spares_beneficial;
        return flag > 0;
    }
    if (params->mode >= 1) return false; /* -m1/-m2 use all local PUs for parallel GBLS reevaluation */
    if (dev->spares_beneficial < 0) return false;
    uint32_t m_cap = (dev->max_spares_M > 0U) ? dev->max_spares_M : 20000U;
    if (params->avgLen >= m_cap) return false;
    if (dev->spares_beneficial == 0 && !dev->is_discrete) return false;

    const bool is_aov = params_may_use_aov(params);
    uint64_t threshold =
        is_aov ? (dev->min_spares_work_aov ? dev->min_spares_work_aov : 350000ULL) : (dev->min_spares_work_ihs ? dev->min_spares_work_ihs : 1000000ULL);
    if (threshold == UINT64_MAX) return false;
    return batch_spares_work_score(params) >= threshold;
}

static inline kt_thread_sched_t batch_default_compute_sched(const parameters* params) {
    return (params && params->idle) ? kt_sched_idle() : kt_sched_batch(KT_NICE_19);
}

static inline kt_thread_sched_t batch_spare_sched(const parameters* params) {
    if (params && params->idle) return kt_sched_idle();
    const char* ov = getenv("IHSNPEAKS_SPARE_SCHED");
    if (ov && ov[0] != '\0') {
        if (strcmp(ov, "batch") == 0) return kt_sched_batch(KT_NICE_19);
        if (strcmp(ov, "idle") == 0) return kt_sched_idle();
    }
    /* Default non-idle spares to SCHED_BATCH nice 19 (outperforms SCHED_IDLE nice 19 on hybrid
     * AoV/IHS batches while still yielding to SCHED_OTHER nice 0 GPU offload feeders). */
    return kt_sched_batch(KT_NICE_19);
}

static inline kt_thread_sched_t batch_offload_sched(const parameters* params, int local_ndevs, int local_spares) {
    (void)local_ndevs;
    (void)local_spares;
    if (params && params->idle) return kt_sched_idle();
    const char* ov = getenv("IHSNPEAKS_OFFLOAD_SCHED");
    if (ov && ov[0] != '\0') {
        if (strcmp(ov, "other:0") == 0) return kt_sched_other(KT_NICE_DEFAULT);
        if (strcmp(ov, "other:14") == 0) return kt_sched_other(KT_NICE_14);
        if (strcmp(ov, "other:19") == 0) return kt_sched_other(KT_NICE_19);
        if (strcmp(ov, "batch:14") == 0) return kt_sched_batch(KT_NICE_14);
        if (strcmp(ov, "batch:19") == 0) return kt_sched_batch(KT_NICE_19);
    }
    if (params && (params->mode == 1 || params->mode == 2)) {
        /* -m1/-m2 spawn local_budget workers performing heavy CPU GBLS reevaluation
         * alongside GPU sweeps; keep them at SCHED_BATCH nice 14 instead of nice 0. */
        return kt_sched_batch(KT_NICE_14);
    }
    /* Dedicated GPU offload feeders (-m0, -m3..-m6): SCHED_OTHER nice 0 for minimal wakeup latency. */
    return kt_sched_other(KT_NICE_DEFAULT);
}

static bool batch_plan_append(batch_role_plan_t* plan, int* cap, const worker_plan_t* wp) {
    if (plan->n_workers >= *cap) {
        int new_cap = (*cap > 0) ? (*cap * 2) : 16;
        worker_plan_t* next = (worker_plan_t*)realloc(plan->workers, (size_t)new_cap * sizeof(worker_plan_t));
        if (!next) return false;
        plan->workers = next;
        *cap = new_cap;
    }
    plan->workers[plan->n_workers++] = *wp;
    if (wp->role == WORKER_ROLE_COMPUTE) {
        plan->n_compute++;
    } else if (wp->role == WORKER_ROLE_OFFLOAD) {
        plan->n_offload++;
    } else if (wp->role == WORKER_ROLE_COMPUTE_SPARE || wp->role == WORKER_ROLE_COMPUTE_SPARE_GROUP) {
        plan->n_spare++;
    }
    return true;
}

static inline double batch_sum_gpu_cpu_ratio(const parameters* params, const offload_device_desc_t* devs, int ndevs) {
    double sum_ratio = 0.0;
    bool has_ratio = false;
    if (devs && ndevs > 0 && params) {
        for (int g = 0; g < ndevs; g++) {
            double r = 0.0;
            if (params->mode >= 3) {
                r = (params->gbEvalMode == GB_EVAL_BLS) ? devs[g].bls_gpu_vs_cpu_ratio : devs[g].gb_gpu_vs_cpu_ratio;
            } else {
                r = devs[g].gpu_vs_cpu_ratio;
            }
            if (r > 0.0) {
                has_ratio = true;
                sum_ratio += r;
            }
        }
    }
    if (!has_ratio) sum_ratio = (params && params->mode >= 3) ? 1.5 : 4.0;
    return sum_ratio;
}

static inline long batch_indep_spare_tail_guard(double sum_ratio, int n_cpu_scale) {
    if (!(sum_ratio > 0.05) || n_cpu_scale <= 0) return 0L;
    long guard = (long)ceil(sum_ratio * (double)n_cpu_scale);
    if (guard < 2L) guard = 2L;
    return guard;
}

static inline bool batch_direct_eval_use_indep_spares(long total_files, double sum_ratio, int n_cpu_scale, int avail_pus) {
    if (avail_pus < 1 || total_files <= 1L) return false;
    long guard = batch_indep_spare_tail_guard(sum_ratio, n_cpu_scale);
    return total_files >= (guard + 3L * (long)avail_pus);
}

static batch_role_plan_t batch_plan_roles(const topo_config_t* topo, const parameters* params, const offload_device_desc_t* devs, int ndevs, int effective_jobs,
                                          int bind_mode) {
    batch_role_plan_t plan;
    memset(&plan, 0, sizeof(plan));
    if (!params) return plan;

    // Offload enabled across modes m0-m6 (m3/m4/m6 with --norm l1 GBLS already filtered in offload_vk_resolve_devices).
    bool offload_allowed = (devs != NULL && ndevs > 0 && params->mode >= 0 && params->mode <= 6);
    if (!offload_allowed) {
        devs = NULL;
        ndevs = 0;
    }

    int cap = 0;

    // Case 1: No hwloc topology (e.g. -b false).
    if (!topo || topo->num_pools <= 0) {
        int total = (effective_jobs > 0) ? effective_jobs : 1;
        if (ndevs == 0) {
            kt_thread_sched_t sched = batch_default_compute_sched(params);
            for (int i = 0; i < total; i++) {
                worker_plan_t wp = {
                    .role = WORKER_ROLE_COMPUTE,
                    .sched = sched,
                    .pool_idx = 0,
                    .numa_node_idx = 0,
                    .core_idx = -1,
                    .os_pu_index = -1,
                    .bind_mode = BIND_FALSE,
                    .offload_device_id = -1,
                };
                if (!batch_plan_append(&plan, &cap, &wp)) {
                    batch_role_plan_free(&plan);
                    return plan;
                }
            }
            return plan;
        }

        int total_streams = 0;
        for (int g = 0; g < ndevs; g++) {
            int s = (devs[g].optimal_streams > 0) ? devs[g].optimal_streams : devs[g].recommended_streams;
            total_streams += (s > 0) ? s : 8;
        }
        int k_offload = (params->mode >= 3) ? (2 * ndevs) : ((params->mode >= 1) ? total : total_streams);
        if (k_offload > total) k_offload = total;
        if (k_offload < 1) k_offload = 1;
        bool want_group_spare = false;
        if (mode_uses_direct_eval_grid(params->mode) && total - k_offload >= 2) {
            for (int g = 0; g < ndevs; g++) {
                if (batch_workload_wants_spares(params, &devs[g])) {
                    want_group_spare = true;
                    break;
                }
            }
        }
        kt_thread_sched_t off_sched = batch_offload_sched(params, ndevs, want_group_spare ? 1 : 0);
        for (int i = 0; i < k_offload; i++) {
            const offload_device_desc_t* dev = &devs[i % ndevs];
            worker_plan_t wp = {
                .role = WORKER_ROLE_OFFLOAD,
                .sched = off_sched,
                .pool_idx = 0,
                .numa_node_idx = dev->numa_node_idx >= 0 ? dev->numa_node_idx : 0,
                .core_idx = -1,
                .os_pu_index = -1,
                .bind_mode = BIND_FALSE,
                .offload_device_id = dev->device_id,
                .group_threads = 0,
            };
            if (!batch_plan_append(&plan, &cap, &wp)) {
                batch_role_plan_free(&plan);
                return plan;
            }
        }
        if (want_group_spare) {
            int spare_pus = total - k_offload;
            double sum_ratio = batch_sum_gpu_cpu_ratio(params, devs, ndevs);
            long total_files = (long)kv_size(params->targets);
            if (batch_direct_eval_use_indep_spares(total_files, sum_ratio, total, spare_pus)) {
                kt_thread_sched_t sp_sched = batch_spare_sched(params);
                for (int s = 0; s < spare_pus; s++) {
                    worker_plan_t wp = {
                        .role = WORKER_ROLE_COMPUTE_SPARE,
                        .sched = sp_sched,
                        .pool_idx = 0,
                        .numa_node_idx = 0,
                        .core_idx = -1,
                        .os_pu_index = -1,
                        .bind_mode = BIND_FALSE,
                        .offload_device_id = -1,
                        .group_threads = 0,
                    };
                    if (!batch_plan_append(&plan, &cap, &wp)) {
                        batch_role_plan_free(&plan);
                        return plan;
                    }
                }
            } else {
                worker_plan_t wp = {
                    .role = WORKER_ROLE_COMPUTE_SPARE_GROUP,
                    .sched = batch_spare_sched(params),
                    .pool_idx = 0,
                    .numa_node_idx = 0,
                    .core_idx = -1,
                    .os_pu_index = -1,
                    .bind_mode = BIND_FALSE,
                    .offload_device_id = -1,
                    .group_threads = spare_pus,
                };
                if (!batch_plan_append(&plan, &cap, &wp)) {
                    batch_role_plan_free(&plan);
                    return plan;
                }
            }
        }
        return plan;
    }

    // Case 2: Topology-aware planning (NUMA + L3 + L2 cache cap + SMT isolation).
    int dom_cap[MAX_L3_POOLS];
    int total_cap = 0;
    for (int p = 0; p < topo->num_pools; p++) {
        int base = topo->threads_per_pool[p];
        if (base <= 0) base = topo->domains[p].num_pus;
        if (topo->all_bindings_count[p] > 0 && base > topo->all_bindings_count[p]) {
            base = topo->all_bindings_count[p];
        }
        int ccap = batch_domain_cache_worker_cap(topo, p, params);
        if (ccap < base) {
            base = ccap;
            plan.cache_capped = true;
        }
        dom_cap[p] = base > 0 ? base : 0;
        total_cap += dom_cap[p];
    }

    // Apply effective_jobs upper bound (e.g. -j or small targetCount).
    if (effective_jobs > 0 && total_cap > effective_jobs) {
        while (total_cap > effective_jobs) {
            int max_p = -1;
            int max_v = 0;
            for (int p = 0; p < topo->num_pools; p++) {
                if (dom_cap[p] > max_v) {
                    max_v = dom_cap[p];
                    max_p = p;
                }
            }
            if (max_p < 0 || max_v <= 0) break;
            dom_cap[max_p]--;
            total_cap--;
        }
    }

    if (total_cap <= 0) {
        // Fallback: at least 1 worker on domain 0.
        dom_cap[0] = 1;
        total_cap = 1;
    }

    // Pure CPU mode (ndevs == 0 or mode >= 3).
    if (ndevs == 0) {
        kt_thread_sched_t sched = batch_default_compute_sched(params);
        for (int p = 0; p < topo->num_pools; p++) {
            const l3_domain_t* dom = &topo->domains[p];
            for (int w = 0; w < dom_cap[p]; w++) {
                int os_pu = -1;
                int core_idx = -1;
                if (topo->all_bindings[p] && w < topo->all_bindings_count[p]) {
                    os_pu = topo->all_bindings[p][w].os_pu_index;
                    core_idx = topo->all_bindings[p][w].core_idx;
                } else if (w < dom->phase1_count) {
                    os_pu = dom->phase1[w].os_pu_index;
                    core_idx = dom->phase1[w].core_idx;
                }
                worker_plan_t wp = {
                    .role = WORKER_ROLE_COMPUTE,
                    .sched = sched,
                    .pool_idx = p,
                    .numa_node_idx = dom->numa_node_idx,
                    .core_idx = core_idx,
                    .os_pu_index = os_pu,
                    .bind_mode = bind_mode,
                    .offload_device_id = -1,
                };
                if (!batch_plan_append(&plan, &cap, &wp)) {
                    batch_role_plan_free(&plan);
                    return plan;
                }
            }
        }
        return plan;
    }

    // Offload-enabled mode (m0-m2): plan per NUMA node.
    int n_numa = topo->num_numa_nodes > 0 ? topo->num_numa_nodes : 1;
    if (n_numa > MAX_NUMA_NODES) n_numa = MAX_NUMA_NODES;

    for (int n = 0; n < n_numa; n++) {
        // Collect local devices on NUMA node n.
        const offload_device_desc_t* local_devs[32];
        int local_ndevs = 0;
        for (int g = 0; g < ndevs && local_ndevs < 32; g++) {
            int dev_numa = devs[g].numa_node_idx;
            if (dev_numa < 0 || dev_numa >= n_numa) dev_numa = 0;
            if (dev_numa == n) {
                local_devs[local_ndevs++] = &devs[g];
            }
        }

        // Collect local L3 domains on NUMA node n.
        int local_doms[MAX_L3_POOLS];
        int n_local_doms = 0;
        int local_budget = 0;
        int local_phys_budget = 0;
        for (int p = 0; p < topo->num_pools; p++) {
            int d_numa = topo->domains[p].numa_node_idx;
            if (d_numa < 0 || d_numa >= n_numa) d_numa = 0;
            if (d_numa == n && dom_cap[p] > 0) {
                local_doms[n_local_doms++] = p;
                local_budget += dom_cap[p];
                int p1 = topo->domains[p].phase1_count;
                local_phys_budget += (dom_cap[p] < p1) ? dom_cap[p] : p1;
            }
        }
        if (n_local_doms == 0 || local_budget <= 0) continue;

        // Remote NUMA node (no local GPU): full CPU compute pool.
        if (local_ndevs == 0) {
            kt_thread_sched_t sched = batch_default_compute_sched(params);
            for (int di = 0; di < n_local_doms; di++) {
                int p = local_doms[di];
                const l3_domain_t* dom = &topo->domains[p];
                for (int w = 0; w < dom_cap[p]; w++) {
                    int os_pu = -1;
                    int core_idx = -1;
                    if (topo->all_bindings[p] && w < topo->all_bindings_count[p]) {
                        os_pu = topo->all_bindings[p][w].os_pu_index;
                        core_idx = topo->all_bindings[p][w].core_idx;
                    } else if (w < dom->phase1_count) {
                        os_pu = dom->phase1[w].os_pu_index;
                        core_idx = dom->phase1[w].core_idx;
                    }
                    worker_plan_t wp = {
                        .role = WORKER_ROLE_COMPUTE,
                        .sched = sched,
                        .pool_idx = p,
                        .numa_node_idx = n,
                        .core_idx = core_idx,
                        .os_pu_index = os_pu,
                        .bind_mode = bind_mode,
                        .offload_device_id = -1,
                    };
                    if (!batch_plan_append(&plan, &cap, &wp)) {
                        batch_role_plan_free(&plan);
                        return plan;
                    }
                }
            }
            continue;
        }

        // Local NUMA node with 1+ GPUs.
        bool all_discrete = true;
        bool any_explicit_no = false;
        bool wants_spares = false;
        bool all_weak = (local_ndevs > 0);
        int total_streams = 0;
        int total_rec_streams = 0;
        for (int g = 0; g < local_ndevs; g++) {
            if (!local_devs[g]->is_discrete) all_discrete = false;
            if (local_devs[g]->spares_beneficial < 0) any_explicit_no = true;
            if (batch_workload_wants_spares(params, local_devs[g])) wants_spares = true;
            if (!(local_devs[g]->gpu_vs_cpu_ratio > 0.0 && local_devs[g]->gpu_vs_cpu_ratio < 0.5)) all_weak = false;
            int rec_s = (local_devs[g]->recommended_streams > 0) ? local_devs[g]->recommended_streams : 8;
            int opt_s = (local_devs[g]->optimal_streams > 0) ? local_devs[g]->optimal_streams : rec_s;
            total_rec_streams += rec_s;
            total_streams += opt_s;
        }
        int k_offload = 0;
        if (params->mode >= 3) {
            /* m3-m6: 2 feeder threads per GPU double-buffer I/O & detrend without VRAM bloat;
             * remaining disjoint cores can run CPU spares when --generate proved beneficial. */
            if (!wants_spares) {
                k_offload = 2 * local_ndevs;
                if (k_offload > local_budget) k_offload = local_budget;
            } else {
                k_offload = 2 * local_ndevs;
                if (k_offload > local_budget) k_offload = local_budget;
                if (k_offload > local_phys_budget && local_phys_budget > 0) k_offload = local_phys_budget;
            }
        } else {
            if (any_explicit_no || params->mode >= 1) {
                wants_spares = false;
            } else if (!all_discrete && !(local_ndevs == 1 && local_devs[0]->spares_beneficial > 0)) {
                wants_spares = false;
            }

            if (params->mode >= 1) {
                /* -m1/-m2: use all local_budget workers for parallel GBLS reevaluation;
                 * GPU submission concurrency stays bounded by VkDeviceRuntime::num_slots. */
                k_offload = local_budget;
            } else if (wants_spares) {
                /* Heavy -m0 grids: cap offload workers to recommended_streams (e.g. 8 on dGPU),
                 * or 2 per weak iGPU (gpu_vs_cpu_ratio < 0.5) so CPU spares keep most cores. */
                k_offload = (total_rec_streams < total_streams) ? total_rec_streams : total_streams;
                if (all_weak && k_offload > 2 * local_ndevs) k_offload = 2 * local_ndevs;
                if (k_offload > local_budget) k_offload = local_budget;
                if (k_offload > local_phys_budget && local_phys_budget > 0) k_offload = local_phys_budget;
            } else {
                k_offload = total_streams;
                if (k_offload > local_budget) k_offload = local_budget;
            }
        }
        if (k_offload < 1) k_offload = 1;

        // Track phase1 physical core usage per domain to guarantee zero SMT
        // sibling overlap between WORKER_ROLE_OFFLOAD and WORKER_ROLE_COMPUTE_SPARE.
        bool core_used_by_offload[MAX_L3_POOLS][MAX_CORES_PER_POOL];
        memset(core_used_by_offload, 0, sizeof(core_used_by_offload));
        int dom_used[MAX_L3_POOLS];
        memset(dom_used, 0, sizeof(dom_used));

        // First determine how many disjoint physical cores remain for spares.
        // Assign offload workers round-robin across local domains' phase1 cores first.
        int off_start_idx = plan.n_workers;
        int placed_offload = 0;
        int p1_cursor[MAX_L3_POOLS];
        int p2_cursor[MAX_L3_POOLS];
        memset(p1_cursor, 0, sizeof(p1_cursor));
        memset(p2_cursor, 0, sizeof(p2_cursor));

        // Pass 1: place offload workers on phase1 physical cores.
        // For m3-m6, co-locate each GPU's 2 low-CPU feeder threads onto ONE physical core
        // (phase1 + its matching phase2 SMT sibling when present) so spares retain +1 full
        // physical core (+2 PUs) per GPU while remaining strictly disjoint from feeders.
        bool progress = true;
        if (params->mode >= 3) {
            int g_placed = 0;
            while (placed_offload < k_offload && progress) {
                progress = false;
                for (int di = 0; di < n_local_doms && placed_offload < k_offload; di++) {
                    int p = local_doms[di];
                    const l3_domain_t* dom = &topo->domains[p];
                    if (dom_used[p] >= dom_cap[p]) continue;
                    if (p1_cursor[p] < dom->phase1_count) {
                        const pu_binding_t* b = &dom->phase1[p1_cursor[p]++];
                        const offload_device_desc_t* dev = local_devs[g_placed % local_ndevs];
                        g_placed++;
                        worker_plan_t wp = {
                            .role = WORKER_ROLE_OFFLOAD,
                            .sched = kt_sched_other(KT_NICE_14),
                            .pool_idx = p,
                            .numa_node_idx = n,
                            .core_idx = b->core_idx,
                            .os_pu_index = b->os_pu_index,
                            .bind_mode = bind_mode,
                            .offload_device_id = dev->device_id,
                        };
                        if (!batch_plan_append(&plan, &cap, &wp)) {
                            batch_role_plan_free(&plan);
                            return plan;
                        }
                        if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL) {
                            core_used_by_offload[p][b->core_idx] = true;
                        }
                        dom_used[p]++;
                        placed_offload++;
                        progress = true;

                        if (placed_offload < k_offload) {
                            int sib_os_pu = b->os_pu_index;
                            bool used_sib = false;
                            if (b->core_idx >= 0 && dom_used[p] < dom_cap[p]) {
                                for (int s = 0; s < dom->phase2_count; s++) {
                                    if (dom->phase2[s].core_idx == b->core_idx) {
                                        sib_os_pu = dom->phase2[s].os_pu_index;
                                        used_sib = true;
                                        break;
                                    }
                                }
                            }
                            worker_plan_t wp2 = {
                                .role = WORKER_ROLE_OFFLOAD,
                                .sched = kt_sched_other(KT_NICE_14),
                                .pool_idx = p,
                                .numa_node_idx = n,
                                .core_idx = b->core_idx,
                                .os_pu_index = sib_os_pu,
                                .bind_mode = bind_mode,
                                .offload_device_id = dev->device_id,
                            };
                            if (!batch_plan_append(&plan, &cap, &wp2)) {
                                batch_role_plan_free(&plan);
                                return plan;
                            }
                            if (used_sib) dom_used[p]++;
                            placed_offload++;
                        }
                    }
                }
            }
        } else {
            while (placed_offload < k_offload && progress) {
                progress = false;
                for (int di = 0; di < n_local_doms && placed_offload < k_offload; di++) {
                    int p = local_doms[di];
                    const l3_domain_t* dom = &topo->domains[p];
                    if (dom_used[p] >= dom_cap[p]) continue;
                    if (p1_cursor[p] < dom->phase1_count) {
                        const pu_binding_t* b = &dom->phase1[p1_cursor[p]++];
                        const offload_device_desc_t* dev = local_devs[placed_offload % local_ndevs];
                        worker_plan_t wp = {
                            .role = WORKER_ROLE_OFFLOAD,
                            .sched = kt_sched_other(KT_NICE_14),  // finalized below once local_spares is known
                            .pool_idx = p,
                            .numa_node_idx = n,
                            .core_idx = b->core_idx,
                            .os_pu_index = b->os_pu_index,
                            .bind_mode = bind_mode,
                            .offload_device_id = dev->device_id,
                        };
                        if (!batch_plan_append(&plan, &cap, &wp)) {
                            batch_role_plan_free(&plan);
                            return plan;
                        }
                        if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL) {
                            core_used_by_offload[p][b->core_idx] = true;
                        }
                        dom_used[p]++;
                        placed_offload++;
                        progress = true;
                    }
                }
            }
        }

        // Pass 2: if !wants_spares and offload still needs more slots, spill into phase2.
        progress = true;
        while (!wants_spares && placed_offload < k_offload && progress) {
            progress = false;
            for (int di = 0; di < n_local_doms && placed_offload < k_offload; di++) {
                int p = local_doms[di];
                const l3_domain_t* dom = &topo->domains[p];
                if (dom_used[p] >= dom_cap[p]) continue;
                if (p2_cursor[p] < dom->phase2_count) {
                    const pu_binding_t* b = &dom->phase2[p2_cursor[p]++];
                    const offload_device_desc_t* dev = local_devs[placed_offload % local_ndevs];
                    worker_plan_t wp = {
                        .role = WORKER_ROLE_OFFLOAD,
                        .sched = kt_sched_other(KT_NICE_14),
                        .pool_idx = p,
                        .numa_node_idx = n,
                        .core_idx = b->core_idx,
                        .os_pu_index = b->os_pu_index,
                        .bind_mode = bind_mode,
                        .offload_device_id = dev->device_id,
                    };
                    if (!batch_plan_append(&plan, &cap, &wp)) {
                        batch_role_plan_free(&plan);
                        return plan;
                    }
                    if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL) {
                        core_used_by_offload[p][b->core_idx] = true;
                    }
                    dom_used[p]++;
                    placed_offload++;
                    progress = true;
                }
            }
        }

        // Pass 3: place spare CPU compute strictly on disjoint physical cores.
        // For m5/m6 (direct evaluation grids):
        //  - Large batches (total_files >= indep_guard + 3 * avail_pus): spawn individual
        //    core-pinned WORKER_ROLE_COMPUTE_SPARE threads (zero fork-join barriers, zero
        //    per-star heap churn, strict L3/PU affinity, exact tail guard).
        //  - Small/medium batches: coalesce disjoint PUs into ONE pinned persistent-scratch
        //    WORKER_ROLE_COMPUTE_SPARE_GROUP so CPU finishes 1 file at full multi-core speed.
        // For m0/m3/m4, spawn individual 1-thread SCHED_IDLE spares on disjoint physical cores.
        int local_spares = 0;
        if (wants_spares) {
            if (mode_uses_direct_eval_grid(params->mode)) {
                int max_avail = 0;
                for (int di = 0; di < n_local_doms; di++) {
                    int p = local_doms[di];
                    int rem = dom_cap[p] - dom_used[p];
                    if (rem > 0) max_avail += rem;
                }
                int* sp_os_pus = (max_avail > 0) ? (int*)malloc((size_t)max_avail * sizeof(int)) : NULL;
                int* sp_pools = (max_avail > 0) ? (int*)malloc((size_t)max_avail * sizeof(int)) : NULL;
                int* sp_cores = (max_avail > 0) ? (int*)malloc((size_t)max_avail * sizeof(int)) : NULL;
                int avail_pus = 0;
                int first_pool = (n_local_doms > 0) ? local_doms[0] : 0;
                if (sp_os_pus && sp_pools && sp_cores) {
                    for (int di = 0; di < n_local_doms; di++) {
                        int p = local_doms[di];
                        const l3_domain_t* dom = &topo->domains[p];
                        int rem_cap = dom_cap[p] - dom_used[p];
                        int count_here = 0;
                        for (int k = p1_cursor[p]; k < dom->phase1_count && count_here < rem_cap && avail_pus < max_avail; k++) {
                            const pu_binding_t* b = &dom->phase1[k];
                            if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL && core_used_by_offload[p][b->core_idx]) continue;
                            sp_os_pus[avail_pus] = b->os_pu_index;
                            sp_pools[avail_pus] = p;
                            sp_cores[avail_pus] = b->core_idx;
                            avail_pus++;
                            count_here++;
                        }
                        for (int k = p2_cursor[p]; k < dom->phase2_count && count_here < rem_cap && avail_pus < max_avail; k++) {
                            const pu_binding_t* b = &dom->phase2[k];
                            if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL && core_used_by_offload[p][b->core_idx]) continue;
                            sp_os_pus[avail_pus] = b->os_pu_index;
                            sp_pools[avail_pus] = p;
                            sp_cores[avail_pus] = b->core_idx;
                            avail_pus++;
                            count_here++;
                        }
                    }
                }
                double sum_ratio = batch_sum_gpu_cpu_ratio(params, devs, ndevs);
                int n_cpu_scale = (topo->total_workers > 0) ? topo->total_workers : avail_pus;
                long total_files = (long)kv_size(params->targets);
                kt_thread_sched_t sp_sched = batch_spare_sched(params);
                if (avail_pus >= 1 && batch_direct_eval_use_indep_spares(total_files, sum_ratio, n_cpu_scale, avail_pus)) {
                    for (int k = 0; k < avail_pus; k++) {
                        worker_plan_t wp = {
                            .role = WORKER_ROLE_COMPUTE_SPARE,
                            .sched = sp_sched,
                            .pool_idx = sp_pools[k],
                            .numa_node_idx = n,
                            .core_idx = sp_cores[k],
                            .os_pu_index = sp_os_pus[k],
                            .bind_mode = bind_mode,
                            .offload_device_id = -1,
                            .group_threads = 0,
                        };
                        if (!batch_plan_append(&plan, &cap, &wp)) {
                            free(sp_os_pus);
                            free(sp_pools);
                            free(sp_cores);
                            batch_role_plan_free(&plan);
                            return plan;
                        }
                    }
                    free(sp_os_pus);
                    free(sp_pools);
                    free(sp_cores);
                    local_spares = avail_pus;
                } else if (avail_pus >= 2) {
                    worker_plan_t wp = {
                        .role = WORKER_ROLE_COMPUTE_SPARE_GROUP,
                        .sched = sp_sched,
                        .pool_idx = first_pool,
                        .numa_node_idx = n,
                        .core_idx = -1,
                        .os_pu_index = -1,
                        .bind_mode = bind_mode,
                        .offload_device_id = -1,
                        .group_threads = avail_pus,
                        .group_os_pus = sp_os_pus,
                        .group_pool_idxs = sp_pools,
                    };
                    free(sp_cores);
                    if (!batch_plan_append(&plan, &cap, &wp)) {
                        free(sp_os_pus);
                        free(sp_pools);
                        batch_role_plan_free(&plan);
                        return plan;
                    }
                    local_spares = avail_pus;
                } else {
                    free(sp_os_pus);
                    free(sp_pools);
                    free(sp_cores);
                }
            } else {
                kt_thread_sched_t sp_sched = batch_spare_sched(params);
                for (int di = 0; di < n_local_doms; di++) {
                    int p = local_doms[di];
                    const l3_domain_t* dom = &topo->domains[p];
                    while (p1_cursor[p] < dom->phase1_count && dom_used[p] < dom_cap[p]) {
                        const pu_binding_t* b = &dom->phase1[p1_cursor[p]++];
                        if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL && core_used_by_offload[p][b->core_idx]) {
                            continue;
                        }
                        worker_plan_t wp = {
                            .role = WORKER_ROLE_COMPUTE_SPARE,
                            .sched = sp_sched,
                            .pool_idx = p,
                            .numa_node_idx = n,
                            .core_idx = b->core_idx,
                            .os_pu_index = b->os_pu_index,
                            .bind_mode = bind_mode,
                            .offload_device_id = -1,
                            .group_threads = 0,
                        };
                        if (!batch_plan_append(&plan, &cap, &wp)) {
                            batch_role_plan_free(&plan);
                            return plan;
                        }
                        dom_used[p]++;
                        local_spares++;
                    }
                    while (p2_cursor[p] < dom->phase2_count && dom_used[p] < dom_cap[p]) {
                        const pu_binding_t* b = &dom->phase2[p2_cursor[p]++];
                        if (b->core_idx >= 0 && b->core_idx < MAX_CORES_PER_POOL && core_used_by_offload[p][b->core_idx]) {
                            continue;
                        }
                        worker_plan_t wp = {
                            .role = WORKER_ROLE_COMPUTE_SPARE,
                            .sched = sp_sched,
                            .pool_idx = p,
                            .numa_node_idx = n,
                            .core_idx = b->core_idx,
                            .os_pu_index = b->os_pu_index,
                            .bind_mode = bind_mode,
                            .offload_device_id = -1,
                            .group_threads = 0,
                        };
                        if (!batch_plan_append(&plan, &cap, &wp)) {
                            batch_role_plan_free(&plan);
                            return plan;
                        }
                        dom_used[p]++;
                        local_spares++;
                    }
                }
            }
        }

        // Finalize offload scheduling policy now that local_spares is known.
        kt_thread_sched_t final_off_sched = batch_offload_sched(params, local_ndevs, local_spares);
        for (int i = off_start_idx; i < off_start_idx + placed_offload; i++) {
            plan.workers[i].sched = final_off_sched;
        }
    }

    return plan;
}

/* ============================================================================
 * Barrier-free persistent worker dispatcher
 * ============================================================================ */

typedef struct l3_dispatcher l3_dispatcher_t;

typedef struct {
    int worker_idx;
    worker_plan_t plan;
    pthread_t thread;
    buffer_t* buffer;
    l3_dispatcher_t* disp;
} l3_worker_t;

struct l3_dispatcher {
    batch_role_plan_t plan;
    l3_worker_t* workers;
    int n_workers;
    long total_files;
    long next_target;
    long spare_tail_guard;
    long spare_group_tail_guard;
    parameters* params;
    const topo_config_t* topo;
    const offload_backend_ops_t* offload_ops;
    int failed;
    bool silent_progress;
    bool lower_main_sched;
};

static void l3_dispatcher_destroy(l3_dispatcher_t* d);

static void l3_group_worker_pin(void* ctx, int tid) {
    const l3_worker_t* w = (const l3_worker_t*)ctx;
    if (!w || !w->disp || !w->disp->topo) return;
    const topo_config_t* topo = w->disp->topo;
    if (w->plan.bind_mode == BIND_STRICT && w->plan.group_os_pus && tid >= 0 && tid < w->plan.group_threads && w->plan.group_os_pus[tid] >= 0) {
        bind_thread_os_pu(topo, w->plan.group_os_pus[tid]);
    } else if (w->plan.bind_mode == BIND_CACHE && w->plan.group_pool_idxs && tid >= 0 && tid < w->plan.group_threads && w->plan.group_pool_idxs[tid] >= 0) {
        bind_thread_l3_domain(topo, w->plan.group_pool_idxs[tid]);
    } else if (topo->num_numa_nodes > 1 && w->plan.numa_node_idx >= 0) {
        bind_thread_numa_domain(topo, w->plan.numa_node_idx);
    }
}

static void* l3_worker_main(void* arg) {
    l3_worker_t* w = (l3_worker_t*)arg;
    l3_dispatcher_t* d = w->disp;

    // 1. Apply per-thread scheduling policy and nice level.
    kt_apply_thread_sched(w->plan.sched);

    // 2. Apply CPU/L3/NUMA affinity before first-touch allocation.
    if (d->topo != NULL) {
        if (w->plan.role == WORKER_ROLE_COMPUTE_SPARE_GROUP) {
            if (w->plan.bind_mode == BIND_STRICT && w->plan.group_os_pus && w->plan.group_threads > 0 && w->plan.group_os_pus[0] >= 0) {
                bind_thread_os_pu(d->topo, w->plan.group_os_pus[0]);
            } else if (w->plan.bind_mode == BIND_CACHE && w->plan.group_pool_idxs && w->plan.group_threads > 0 && w->plan.group_pool_idxs[0] >= 0) {
                bind_thread_l3_domain(d->topo, w->plan.group_pool_idxs[0]);
            } else if (d->topo->num_numa_nodes > 1 && w->plan.numa_node_idx >= 0) {
                bind_thread_numa_domain(d->topo, w->plan.numa_node_idx);
            }
        } else if (w->plan.bind_mode == BIND_STRICT && w->plan.os_pu_index >= 0) {
            bind_thread_os_pu(d->topo, w->plan.os_pu_index);
        } else if (w->plan.bind_mode == BIND_CACHE && w->plan.pool_idx >= 0) {
            bind_thread_l3_domain(d->topo, w->plan.pool_idx);
        } else if (w->plan.role == WORKER_ROLE_OFFLOAD && d->topo->num_numa_nodes > 1 && w->plan.numa_node_idx >= 0) {
            bind_thread_numa_domain(d->topo, w->plan.numa_node_idx);
        }
    }

    // 3. First-touch per-worker buffer allocation on local NUMA node.
    if (!w->buffer->allocated) {
        if (alloc_buffer(w->buffer, d->params) != 0) {
            fprintf(stderr, "Failed to allocate worker buffer for worker %d (pool %d)\n", w->worker_idx, w->plan.pool_idx);
            __atomic_store_n(&d->failed, 1, __ATOMIC_RELAXED);
            return NULL;
        }
    }

    kt_forpool_t* group_pool = NULL;
    if (w->plan.role == WORKER_ROLE_COMPUTE_SPARE_GROUP && w->plan.group_threads > 1) {
        group_pool = kt_forpool_init_ex2(w->plan.group_threads, w->plan.sched, l3_group_worker_pin, w);
    }

    // 4. Barrier-free atomic work pull loop.
    for (;;) {
        if (__atomic_load_n(&d->failed, __ATOMIC_RELAXED)) break;
        if (w->plan.role == WORKER_ROLE_COMPUTE_SPARE && d->spare_tail_guard > 0) {
            long cur = __atomic_load_n(&d->next_target, __ATOMIC_RELAXED);
            if (cur + d->spare_tail_guard >= d->total_files) break;
        } else if (w->plan.role == WORKER_ROLE_COMPUTE_SPARE_GROUP && d->spare_group_tail_guard > 0) {
            long cur = __atomic_load_n(&d->next_target, __ATOMIC_RELAXED);
            if (cur + d->spare_group_tail_guard >= d->total_files) break;
        }
        long idx = __atomic_fetch_add(&d->next_target, 1L, __ATOMIC_RELAXED);
        if (idx >= d->total_files) break;

        const char* path = kv_A(d->params->targets, idx).path;
        const char* label = kv_A(d->params->targets, idx).label;
        if (w->plan.role == WORKER_ROLE_OFFLOAD && d->offload_ops != NULL) {
            process_target_offload(path, label, w->buffer, d->params, true, d->offload_ops, w->plan.offload_device_id);
        } else if (w->plan.role == WORKER_ROLE_COMPUTE_SPARE_GROUP) {
            process_target(path, label, w->buffer, d->params, true, group_pool);
        } else {
            process_target(path, label, w->buffer, d->params, true, NULL);
        }

        if (!d->silent_progress) {
            int total = (int)d->total_files;
            int permile = total / 1000;
            if (permile == 0) permile = 1;
            int current = __atomic_add_fetch(&d->params->iter_count, 1, __ATOMIC_RELAXED);
            if (current % permile == 0 || current >= total) {
                float progress = (float)current * 100.0f / (float)total;
                double elapsed = elapsed_seconds_since(&d->params->batch_start_time);
                char time_buf[64];
                if (elapsed > 0.001 && current > 0) {
                    double remaining_sec = (double)(total - current) * elapsed / (double)current;
                    format_time_remaining(remaining_sec, time_buf, sizeof(time_buf));
                } else {
                    snprintf(time_buf, sizeof(time_buf), "calculating...");
                }
                printf("\rComputation in progress: %.1f%% complete | %s%s", progress, time_buf, current >= total ? "\n" : "");
                fflush(stdout);
            }
        }
    }
    if (group_pool) kt_forpool_destroy(group_pool);
    return NULL;
}

static l3_dispatcher_t* l3_dispatcher_create_ex(parameters* params, const topo_config_t* topo, int bind_mode, int effective_jobs,
                                                const offload_device_desc_t* devs, int ndevs, const offload_backend_ops_t* offload_ops) {
    if (!params) return NULL;
    l3_dispatcher_t* d = (l3_dispatcher_t*)calloc(1, sizeof(l3_dispatcher_t));
    if (!d) return NULL;

    d->total_files = (long)kv_size(params->targets);
    d->next_target = 0;
    d->params = params;
    d->topo = topo;
    d->offload_ops = offload_ops;
    d->failed = 0;
    d->silent_progress = false;

    int job_cap = effective_jobs;
    const bool keep_full_cpu_for_group = (ndevs > 0 && mode_uses_direct_eval_grid(params->mode));
    if (!keep_full_cpu_for_group && d->total_files > 0 && (job_cap <= 0 || (long)job_cap > d->total_files)) {
        job_cap = (d->total_files > INT32_MAX) ? INT32_MAX : (int)d->total_files;
    }
    if (job_cap < 1) job_cap = 1;

    d->plan = batch_plan_roles(topo, params, devs, ndevs, job_cap, bind_mode);
    if (d->plan.n_workers <= 0 || !d->plan.workers) {
        l3_dispatcher_destroy(d);
        return NULL;
    }

    if (d->plan.n_spare > 0 && d->plan.n_offload > 0) {
        double sum_ratio = batch_sum_gpu_cpu_ratio(params, devs, ndevs);
        /* For 1-thread spares (m0/m3/m4 and large-batch m5/m6), 1 spare thread finishes 1 file
         * in n_cpu_scale * T_cpu_all while the GPU(s) finish sum_ratio * n_cpu_scale files,
         * so stopping spares with that many files left drains all spares in lockstep with GPU. */
        int n_cpu_scale = (topo && topo->total_workers > 0) ? topo->total_workers : d->plan.n_spare;
        if (mode_uses_direct_eval_grid(params->mode) || sum_ratio >= 1.5) {
            d->spare_tail_guard = batch_indep_spare_tail_guard(sum_ratio, n_cpu_scale);
        }
        /* For the multi-threaded m5/m6 CPU co-worker group, 1 file completes in ~T_cpu_all
         * while GPU(s) finish sum_ratio files, so ceil(sum_ratio) eliminates tail stalls. */
        if (sum_ratio >= 0.5) {
            long gguard = (long)ceil(sum_ratio);
            if (gguard < 1L) gguard = 1L;
            d->spare_group_tail_guard = gguard;
        }
    }

    d->n_workers = d->plan.n_workers;
    d->workers = (l3_worker_t*)calloc((size_t)d->n_workers, sizeof(l3_worker_t));
    if (!d->workers) {
        l3_dispatcher_destroy(d);
        return NULL;
    }

    // Allocate a flat buffer array covering all persistent workers.
    // params->buffers is populated so the existing fprint_buffer loop works unchanged.
    params->nbuffers = d->n_workers;
    params->buffers = (buffer_t**)calloc((size_t)d->n_workers, sizeof(buffer_t*));
    if (!params->buffers) {
        l3_dispatcher_destroy(d);
        return NULL;
    }
    for (int i = 0; i < d->n_workers; i++) {
        params->buffers[i] = (buffer_t*)calloc(1, sizeof(buffer_t));
        if (!params->buffers[i]) {
            l3_dispatcher_destroy(d);
            return NULL;
        }
        d->workers[i].worker_idx = i;
        d->workers[i].plan = d->plan.workers[i];
        d->workers[i].buffer = params->buffers[i];
        d->workers[i].disp = d;
    }

    return d;
}

static l3_dispatcher_t* l3_dispatcher_create(parameters* params, const topo_config_t* topo) {
    int eff_jobs = (topo && topo->total_workers > 0) ? topo->total_workers : 1;
    return l3_dispatcher_create_ex(params, topo, params ? params->bind_mode : BIND_FALSE, eff_jobs, NULL, 0, NULL);
}

static bool l3_dispatcher_run(l3_dispatcher_t* d) {
    if (!d) return false;
    int created = 0;
    for (int i = 0; i < d->n_workers; i++) {
        int rc = pthread_create(&d->workers[i].thread, NULL, l3_worker_main, &d->workers[i]);
        if (rc != 0) {
            fprintf(stderr, "pthread_create (worker %d): %s\n", i, strerror(rc));
            __atomic_store_n(&d->failed, 1, __ATOMIC_RELAXED);
            break;
        }
        created++;
    }
    if (d->lower_main_sched && d->params) {
        (void)kt_apply_thread_sched(batch_default_compute_sched(d->params));
    }
    for (int i = 0; i < created; i++) {
        pthread_join(d->workers[i].thread, NULL);
    }
    return __atomic_load_n(&d->failed, __ATOMIC_RELAXED) == 0;
}

static void l3_dispatcher_destroy(l3_dispatcher_t* d) {
    if (!d) return;
    free(d->workers);
    d->workers = NULL;
    batch_role_plan_free(&d->plan);
    free(d);
}

#endif  // POOL_H
