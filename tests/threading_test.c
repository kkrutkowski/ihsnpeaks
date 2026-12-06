#define DEFAULT_MEASUREMENT_SIZE 24
#define IHSNPEAKS_VERSION "test"

#if __STDC_VERSION__ < 202311L
#    define constexpr const
#endif

#include <assert.h>
#include <klib/kthread.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#if defined(__linux__)
#    include <errno.h>
#    include <sched.h>
#    include <sys/resource.h>
#endif

#include "utils/compat.h"

#include "metadata.h"
#include "params.h"
#include "process.h"
#include "utils/readout.h"

#include "hwloc_topo.h"
#include "pool.h"

static int g_failures = 0;

#define CHECK(cond, msg, ...)                                                                        \
    do {                                                                                             \
        if (!(cond)) {                                                                               \
            fprintf(stderr, "FAIL [%s:%d]: " msg "\n", __FILE__, __LINE__, ##__VA_ARGS__);           \
            g_failures++;                                                                            \
        }                                                                                            \
    } while (0)

/* ============================================================================
 * 1. Per-thread scheduling policy & nice verification
 * ============================================================================ */

#if defined(__linux__)
typedef struct {
    kt_thread_sched_t req;
    int got_policy;
    int got_nice;
    int apply_rc;
} sched_probe_t;

static void* sched_probe_thread(void* arg) {
    sched_probe_t* p = (sched_probe_t*)arg;
    p->apply_rc = kt_apply_thread_sched(p->req);
    p->got_policy = sched_getscheduler(0);
    errno = 0;
    p->got_nice = getpriority(PRIO_PROCESS, 0);
    return NULL;
}

static int expected_linux_policy(kt_sched_policy_t pol) {
    switch (pol) {
        case KT_POLICY_OTHER:
            return SCHED_OTHER;
        case KT_POLICY_BATCH:
            return SCHED_BATCH;
        case KT_POLICY_IDLE:
            return SCHED_IDLE;
    }
    return SCHED_OTHER;
}

static void test_per_thread_sched(void) {
    int main_pol_before = sched_getscheduler(0);
    errno = 0;
    int main_nice_before = getpriority(PRIO_PROCESS, 0);

    const kt_thread_sched_t cases[] = {
        kt_sched_other(KT_NICE_DEFAULT), kt_sched_other(KT_NICE_4),  kt_sched_other(KT_NICE_9),
        kt_sched_other(KT_NICE_14),      kt_sched_batch(KT_NICE_4),  kt_sched_batch(KT_NICE_9),
        kt_sched_batch(KT_NICE_14),      kt_sched_batch(KT_NICE_19), kt_sched_idle(),
    };
    const size_t ncases = sizeof(cases) / sizeof(cases[0]);

    for (size_t i = 0; i < ncases; i++) {
        sched_probe_t probe;
        memset(&probe, 0, sizeof(probe));
        probe.req = cases[i];

        pthread_t tid;
        int rc = pthread_create(&tid, NULL, sched_probe_thread, &probe);
        CHECK(rc == 0, "pthread_create failed for case %zu", i);
        if (rc == 0) pthread_join(tid, NULL);

        CHECK(probe.apply_rc == 0, "kt_apply_thread_sched failed for policy=%s nice=%d", kt_sched_policy_name(cases[i].policy), (int)cases[i].nice_val);
        int exp_pol = expected_linux_policy(cases[i].policy);
        CHECK(probe.got_policy == exp_pol, "case %zu: expected linux policy %d, got %d", i, exp_pol, probe.got_policy);
        if (cases[i].policy != KT_POLICY_IDLE) {
            CHECK(probe.got_nice == (int)cases[i].nice_val, "case %zu (%s): expected nice %d, got %d", i, kt_sched_policy_name(cases[i].policy),
                  (int)cases[i].nice_val, probe.got_nice);
        }
    }

    int main_pol_after = sched_getscheduler(0);
    errno = 0;
    int main_nice_after = getpriority(PRIO_PROCESS, 0);
    CHECK(main_pol_after == main_pol_before, "main() policy changed from %d to %d", main_pol_before, main_pol_after);
    CHECK(main_nice_after == main_nice_before, "main() nice changed from %d to %d", main_nice_before, main_nice_after);
    printf("PASS: per-thread kt_apply_thread_sched across SCHED_OTHER/SCHED_BATCH/SCHED_IDLE (main untouched)\n");
}

typedef struct {
    int policies[8];
    int nices[8];
    int seen[8];
} forpool_probe_t;

static void forpool_probe_fn(void* data, long i, int tid) {
    (void)i;
    forpool_probe_t* p = (forpool_probe_t*)data;
    if (tid >= 0 && tid < 8) {
        p->policies[tid] = sched_getscheduler(0);
        errno = 0;
        p->nices[tid] = getpriority(PRIO_PROCESS, 0);
        __atomic_store_n(&p->seen[tid], 1, __ATOMIC_RELAXED);
    }
}

static void test_forpool_sched(void) {
    // 1. Default kt_forpool_init(4, false) -> SCHED_BATCH nice 19
    {
        forpool_probe_t p;
        memset(&p, 0, sizeof(p));
        kt_forpool_t* fp = kt_forpool_init(4, false);
        CHECK(fp != NULL, "kt_forpool_init(4, false) returned NULL");
        if (fp) {
            kt_forpool(fp, forpool_probe_fn, &p, 64);
            kt_forpool_destroy(fp);
            int checked = 0;
            for (int t = 0; t < 4; t++) {
                if (p.seen[t]) {
                    CHECK(p.policies[t] == SCHED_BATCH, "forpool default worker %d policy %d != SCHED_BATCH", t, p.policies[t]);
                    CHECK(p.nices[t] == 19, "forpool default worker %d nice %d != 19", t, p.nices[t]);
                    checked++;
                }
            }
            CHECK(checked > 0, "no forpool workers ran");
        }
    }
    // 2. Idle kt_forpool_init(4, true) -> SCHED_IDLE
    {
        forpool_probe_t p;
        memset(&p, 0, sizeof(p));
        kt_forpool_t* fp = kt_forpool_init(4, true);
        CHECK(fp != NULL, "kt_forpool_init(4, true) returned NULL");
        if (fp) {
            kt_forpool(fp, forpool_probe_fn, &p, 64);
            kt_forpool_destroy(fp);
            for (int t = 0; t < 4; t++) {
                if (p.seen[t]) {
                    CHECK(p.policies[t] == SCHED_IDLE, "forpool idle worker %d policy %d != SCHED_IDLE", t, p.policies[t]);
                }
            }
        }
    }
    // 3. Explicit kt_forpool_init_ex(4, SCHED_OTHER nice 14)
    {
        forpool_probe_t p;
        memset(&p, 0, sizeof(p));
        kt_forpool_t* fp = kt_forpool_init_ex(4, kt_sched_other(KT_NICE_14));
        CHECK(fp != NULL, "kt_forpool_init_ex returned NULL");
        if (fp) {
            kt_forpool(fp, forpool_probe_fn, &p, 64);
            kt_forpool_destroy(fp);
            for (int t = 0; t < 4; t++) {
                if (p.seen[t]) {
                    CHECK(p.policies[t] == SCHED_OTHER, "forpool_ex worker %d policy %d != SCHED_OTHER", t, p.policies[t]);
                    CHECK(p.nices[t] == 14, "forpool_ex worker %d nice %d != 14", t, p.nices[t]);
                }
            }
        }
    }
    printf("PASS: kt_forpool_init / kt_forpool_init_ex worker scheduling\n");
}
#endif

/* ============================================================================
 * 2. Synthetic topology builder & batch_plan_roles() matrix tests
 * ============================================================================ */

static topo_config_t* make_synth_topo(int num_numa, int doms_per_numa, int cores_per_dom, int smt_per_core, size_t l3_bytes, size_t l2_per_core) {
    topo_config_t* cfg = (topo_config_t*)calloc(1, sizeof(topo_config_t));
    assert(cfg != NULL);
    cfg->num_numa_nodes = num_numa;
    for (int n = 0; n < num_numa; n++) cfg->numa_os_indices[n] = n;
    cfg->num_pools = num_numa * doms_per_numa;
    cfg->smt_per_core = smt_per_core;
    cfg->smt_available = (smt_per_core > 1);
    cfg->l3_depth = -1;
    cfg->topo = NULL;

    int pu_id = 0;
    for (int p = 0; p < cfg->num_pools; p++) {
        l3_domain_t* dom = &cfg->domains[p];
        dom->domain_idx = p;
        dom->numa_node_idx = p / doms_per_numa;
        dom->numa_os_index = dom->numa_node_idx;
        dom->num_cores = cores_per_dom;
        dom->num_pus = cores_per_dom * smt_per_core;
        dom->smt_per_core = smt_per_core;
        dom->l3_cache_bytes = l3_bytes;
        dom->l2_cache_bytes_total = l2_per_core * (size_t)cores_per_dom;

        dom->phase1_count = 0;
        dom->phase2_count = 0;
        for (int c = 0; c < cores_per_dom; c++) {
            dom->phase1[dom->phase1_count++] = (pu_binding_t){
                .pool_idx = p,
                .worker_idx = c,
                .core_idx = c,
                .pu_idx = 0,
                .os_pu_index = pu_id++,
            };
        }
        for (int s = 1; s < smt_per_core; s++) {
            for (int c = 0; c < cores_per_dom; c++) {
                dom->phase2[dom->phase2_count++] = (pu_binding_t){
                    .pool_idx = p,
                    .worker_idx = dom->phase1_count + dom->phase2_count,
                    .core_idx = c,
                    .pu_idx = s,
                    .os_pu_index = pu_id++,
                };
            }
        }

        int n_all = dom->phase1_count + dom->phase2_count;
        cfg->all_bindings[p] = (pu_binding_t*)calloc((size_t)n_all, sizeof(pu_binding_t));
        assert(cfg->all_bindings[p] != NULL);
        for (int i = 0; i < dom->phase1_count; i++) cfg->all_bindings[p][i] = dom->phase1[i];
        for (int i = 0; i < dom->phase2_count; i++) cfg->all_bindings[p][dom->phase1_count + i] = dom->phase2[i];
        cfg->all_bindings_count[p] = n_all;
        cfg->threads_per_pool[p] = n_all;
        cfg->total_cores += cores_per_dom;
        cfg->total_physical_pus += n_all;
        cfg->total_workers += n_all;
    }
    return cfg;
}

static parameters make_dummy_params(int mode, uint32_t avgLen, uint32_t maxFreqCount, int nterms, bool idle, int jobs, periodogram_method method) {
    parameters p;
    memset(&p, 0, sizeof(p));
    p.mode = mode;
    p.avgLen = avgLen;
    p.maxLen = avgLen;
    p.maxFreqCount = maxFreqCount;
    p.nterms = nterms;
    p.idle = idle;
    p.jobs = jobs;
    p.periodogramMethod = method;
    return p;
}

static void assert_no_smt_overlap(const batch_role_plan_t* plan, const char* label) {
    for (int i = 0; i < plan->n_workers; i++) {
        if (plan->workers[i].role != WORKER_ROLE_OFFLOAD) continue;
        for (int j = 0; j < plan->n_workers; j++) {
            if (plan->workers[j].role != WORKER_ROLE_COMPUTE_SPARE) continue;
            bool same_core = (plan->workers[i].pool_idx == plan->workers[j].pool_idx && plan->workers[i].core_idx == plan->workers[j].core_idx &&
                              plan->workers[i].core_idx >= 0);
            CHECK(!same_core, "%s: SMT overlap between offload worker %d and spare worker %d on pool=%d core=%d", label, i, j, plan->workers[i].pool_idx,
                  plan->workers[i].core_idx);
        }
    }
}

static void test_planner_matrix(void) {
    // 7945HX-like: 1 NUMA, 2 L3 domains, 8 cores/domain, 2 SMT/core (32 PUs), 32 MiB L3 + 1 MiB L2/core
    topo_config_t* topo1 = make_synth_topo(1, 2, 8, 2, 32U * 1024U * 1024U, 1024U * 1024U);
    offload_device_desc_t dgpu0 = {
        .device_id = 0,
        .numa_node_idx = 0,
        .recommended_streams = 8,
        .is_discrete = true,
        .has_fp16 = true,
        .supports_gpu_peak_scan = true,
    };
    offload_device_desc_t igpu0 = {
        .device_id = 0,
        .numa_node_idx = 0,
        .recommended_streams = 4,
        .is_discrete = false,
        .has_fp16 = false,
        .supports_gpu_peak_scan = false,
    };

    // 3a. Hard mode gate: m3-m6 never enable offloading
    for (int mode = 3; mode <= 6; mode++) {
        parameters p = make_dummy_params(mode, 500, 500000, 8, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan = batch_plan_roles(topo1, &p, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan.n_offload == 0, "mode %d must not enable offload (got %d)", mode, plan.n_offload);
        CHECK(plan.n_spare == 0, "mode %d must not emit spares (got %d)", mode, plan.n_spare);
        CHECK(plan.n_compute == 32, "mode %d expected 32 compute workers, got %d", mode, plan.n_compute);
        batch_role_plan_free(&plan);
    }

    // 3b. -i (idle=true) invariant: never emit SCHED_BATCH or SCHED_OTHER
    {
        parameters p_cpu = make_dummy_params(2, 500, 500000, 8, true, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_cpu = batch_plan_roles(topo1, &p_cpu, NULL, 0, 32, BIND_STRICT);
        for (int i = 0; i < plan_cpu.n_workers; i++) {
            CHECK(plan_cpu.workers[i].sched.policy == KT_POLICY_IDLE, "idle CPU worker %d not KT_POLICY_IDLE", i);
        }
        batch_role_plan_free(&plan_cpu);

        batch_role_plan_t plan_gpu = batch_plan_roles(topo1, &p_cpu, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_gpu.n_offload > 0, "idle GPU plan should still have offload workers");
        CHECK(plan_gpu.n_spare == 0, "idle GPU plan should not emit spares");
        for (int i = 0; i < plan_gpu.n_workers; i++) {
            CHECK(plan_gpu.workers[i].sched.policy == KT_POLICY_IDLE, "idle GPU worker %d not KT_POLICY_IDLE", i);
        }
        batch_role_plan_free(&plan_gpu);
    }

    // 3c. Large-M L2+L3 cache-aware worker cap vs explicit -j override
    {
        parameters p_small = make_dummy_params(2, 500, 50000, 3, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_small = batch_plan_roles(topo1, &p_small, NULL, 0, 32, BIND_STRICT);
        CHECK(!plan_small.cache_capped, "M=500 should not be cache-capped");
        CHECK(plan_small.n_workers == 32, "M=500 expected 32 workers, got %d", plan_small.n_workers);
        batch_role_plan_free(&plan_small);

        parameters p_large = make_dummy_params(2, 100000, 50000, 3, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_large = batch_plan_roles(topo1, &p_large, NULL, 0, 32, BIND_STRICT);
        CHECK(plan_large.cache_capped, "M=100000 auto-jobs should be cache-capped");
        CHECK(plan_large.n_workers >= 8 && plan_large.n_workers <= 16, "M=100000 expected 8..16 cache-capped workers, got %d", plan_large.n_workers);
        batch_role_plan_free(&plan_large);

        parameters p_override = make_dummy_params(2, 100000, 50000, 3, false, 24, PERIODOGRAM_AOV);
        batch_role_plan_t plan_override = batch_plan_roles(topo1, &p_override, NULL, 0, 24, BIND_STRICT);
        CHECK(!plan_override.cache_capped, "explicit -j 24 should override cache cap");
        CHECK(plan_override.n_workers == 24, "explicit -j 24 expected 24 workers, got %d", plan_override.n_workers);
        batch_role_plan_free(&plan_override);
    }

    // 3d. Light vs heavy GPU regime (-m0 spares, -m1/-m2 full-core reevaluation, SMT non-overlap, large-M offload)
    {
        /* -m0 light grid: 0 spares, optimal_streams offload workers at SCHED_OTHER nice 14 */
        parameters p_light0 = make_dummy_params(0, 500, 2500, 3, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_light0 = batch_plan_roles(topo1, &p_light0, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_light0.n_offload == 8, "light m0 expected 8 offload workers, got %d", plan_light0.n_offload);
        CHECK(plan_light0.n_spare == 0, "light m0 expected 0 spares, got %d", plan_light0.n_spare);
        for (int i = 0; i < plan_light0.n_workers; i++) {
            CHECK(plan_light0.workers[i].sched.policy == KT_POLICY_OTHER && plan_light0.workers[i].sched.nice_val == KT_NICE_14,
                  "light m0 offload worker %d expected SCHED_OTHER nice 14", i);
        }
        batch_role_plan_free(&plan_light0);

        /* -m0 heavy grid: 8 offload (SCHED_OTHER nice 9) + 16 disjoint spares (8 cores x 2 SMT, SCHED_IDLE) */
        parameters p_heavy0 = make_dummy_params(0, 500, 500000, 8, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_heavy0 = batch_plan_roles(topo1, &p_heavy0, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_heavy0.n_offload == 8, "heavy m0 expected 8 offload workers, got %d", plan_heavy0.n_offload);
        CHECK(plan_heavy0.n_spare == 16, "heavy m0 expected 16 spare workers, got %d", plan_heavy0.n_spare);
        assert_no_smt_overlap(&plan_heavy0, "heavy-1numa-m0");
        for (int i = 0; i < plan_heavy0.n_workers; i++) {
            if (plan_heavy0.workers[i].role == WORKER_ROLE_OFFLOAD) {
                CHECK(plan_heavy0.workers[i].sched.policy == KT_POLICY_OTHER && plan_heavy0.workers[i].sched.nice_val == KT_NICE_9,
                      "heavy m0 offload worker %d with spares expected SCHED_OTHER nice 9", i);
            } else if (plan_heavy0.workers[i].role == WORKER_ROLE_COMPUTE_SPARE) {
                CHECK(plan_heavy0.workers[i].sched.policy == KT_POLICY_IDLE, "spare worker %d expected SCHED_IDLE", i);
            }
        }
        batch_role_plan_free(&plan_heavy0);

        /* -m2 full-core offload+reeval: all 32 logical PUs as OFFLOAD, 0 spares, SCHED_BATCH nice 19 */
        parameters p_m2 = make_dummy_params(2, 500, 64000, 1, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_m2 = batch_plan_roles(topo1, &p_m2, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_m2.n_offload == 32, "m2 expected 32 full-core offload+reeval workers, got %d", plan_m2.n_offload);
        CHECK(plan_m2.n_spare == 0, "m2 expected 0 spares, got %d", plan_m2.n_spare);
        CHECK(plan_m2.workers[0].sched.policy == KT_POLICY_BATCH && plan_m2.workers[0].sched.nice_val == KT_NICE_14,
              "m2 offload+reeval expected SCHED_BATCH nice 14");
        batch_role_plan_free(&plan_m2);

        /* -m1 switches SCHED_OTHER (M<2000) vs SCHED_BATCH (M>=2000) */
        parameters p_m1_small = make_dummy_params(1, 500, 64000, 1, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_m1s = batch_plan_roles(topo1, &p_m1_small, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_m1s.n_offload == 32 && plan_m1s.workers[0].sched.policy == KT_POLICY_OTHER, "m1 small-M expected SCHED_OTHER");
        batch_role_plan_free(&plan_m1s);

        parameters p_m1_large = make_dummy_params(1, 3000, 64000, 1, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_m1l = batch_plan_roles(topo1, &p_m1_large, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_m1l.n_offload == 32 && plan_m1l.workers[0].sched.policy == KT_POLICY_BATCH, "m1 large-M expected SCHED_BATCH");
        batch_role_plan_free(&plan_m1l);

        parameters p_bigm_gpu = make_dummy_params(2, 100000, 500000, 8, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_bigm = batch_plan_roles(topo1, &p_bigm_gpu, &dgpu0, 1, 32, BIND_STRICT);
        CHECK(plan_bigm.cache_capped, "M=100k GPU plan should be cache-capped");
        CHECK(plan_bigm.n_spare == 0, "M=100k m2 GPU plan should disable spares");
        CHECK(plan_bigm.n_offload >= 8 && plan_bigm.n_offload <= 16, "M=100k GPU offload expected 8..16, got %d", plan_bigm.n_offload);
        batch_role_plan_free(&plan_bigm);
    }

    // 3e. iGPU/UMA & low-j spare disable
    {
        parameters p_heavy = make_dummy_params(0, 500, 500000, 8, false, 0, PERIODOGRAM_AOV);
        batch_role_plan_t plan_igpu = batch_plan_roles(topo1, &p_heavy, &igpu0, 1, 32, BIND_STRICT);
        CHECK(plan_igpu.n_spare == 0, "iGPU/UMA must disable spares (got %d)", plan_igpu.n_spare);
        batch_role_plan_free(&plan_igpu);

        parameters p_lowj = make_dummy_params(0, 500, 500000, 8, false, 6, PERIODOGRAM_AOV);
        batch_role_plan_t plan_lowj = batch_plan_roles(topo1, &p_lowj, &dgpu0, 1, 6, BIND_STRICT);
        CHECK(plan_lowj.n_spare == 0, "low -j 6 must disable spares (got %d)", plan_lowj.n_spare);
        CHECK(plan_lowj.n_offload == 6, "low -j 6 expected 6 offload workers, got %d", plan_lowj.n_offload);
        batch_role_plan_free(&plan_lowj);
    }

    // 3f. 2-NUMA + 1-GPU and 2-NUMA + 2-GPU placement, plus 1-NUMA + 2-GPU critical priority
    {
        topo_config_t* topo2 = make_synth_topo(2, 1, 8, 2, 32U * 1024U * 1024U, 1024U * 1024U);
        parameters p_heavy = make_dummy_params(0, 500, 500000, 8, false, 0, PERIODOGRAM_AOV);

        // 2-NUMA + 1-GPU (on NUMA 0)
        batch_role_plan_t p2n1g = batch_plan_roles(topo2, &p_heavy, &dgpu0, 1, 32, BIND_STRICT);
        int numa0_off = 0, numa1_comp = 0;
        for (int i = 0; i < p2n1g.n_workers; i++) {
            const worker_plan_t* w = &p2n1g.workers[i];
            if (w->numa_node_idx == 0 && w->role == WORKER_ROLE_OFFLOAD) numa0_off++;
            if (w->numa_node_idx == 1) {
                CHECK(w->role == WORKER_ROLE_COMPUTE, "remote NUMA 1 worker %d must be COMPUTE", i);
                CHECK(w->sched.policy == KT_POLICY_BATCH && w->sched.nice_val == KT_NICE_19, "remote NUMA 1 worker %d must be SCHED_BATCH nice 19", i);
                numa1_comp++;
            }
        }
        CHECK(numa0_off == 8, "2-NUMA+1-GPU expected 8 offload on NUMA 0, got %d", numa0_off);
        CHECK(numa1_comp == 16, "2-NUMA+1-GPU expected 16 compute on remote NUMA 1, got %d", numa1_comp);
        assert_no_smt_overlap(&p2n1g, "2numa-1gpu");
        batch_role_plan_free(&p2n1g);

        // 2-NUMA + 2-GPU (dev 0 on NUMA 0, dev 1 on NUMA 1)
        offload_device_desc_t two_devs[2] = {dgpu0, dgpu0};
        two_devs[1].device_id = 1;
        two_devs[1].numa_node_idx = 1;
        batch_role_plan_t p2n2g = batch_plan_roles(topo2, &p_heavy, two_devs, 2, 32, BIND_STRICT);
        int n0_dev0 = 0, n1_dev1 = 0;
        for (int i = 0; i < p2n2g.n_workers; i++) {
            const worker_plan_t* w = &p2n2g.workers[i];
            if (w->role == WORKER_ROLE_OFFLOAD) {
                CHECK(w->offload_device_id == w->numa_node_idx, "2-NUMA+2-GPU worker %d cross-NUMA device %d on NUMA %d", i, w->offload_device_id,
                      w->numa_node_idx);
                if (w->numa_node_idx == 0) n0_dev0++;
                if (w->numa_node_idx == 1) n1_dev1++;
            }
        }
        CHECK(n0_dev0 == 8 && n1_dev1 == 8, "2-NUMA+2-GPU expected 8+8 local offload workers, got %d+%d", n0_dev0, n1_dev1);
        batch_role_plan_free(&p2n2g);

        // 1-NUMA + 2-GPU -> multi-GPU critical priority (SCHED_OTHER nice 4)
        offload_device_desc_t same_numa_devs[2] = {dgpu0, dgpu0};
        same_numa_devs[1].device_id = 1;
        same_numa_devs[1].numa_node_idx = 0;
        batch_role_plan_t p1n2g = batch_plan_roles(topo1, &p_heavy, same_numa_devs, 2, 32, BIND_STRICT);
        CHECK(p1n2g.n_offload == 16, "1-NUMA+2-GPU expected 16 offload workers, got %d", p1n2g.n_offload);
        for (int i = 0; i < p1n2g.n_workers; i++) {
            if (p1n2g.workers[i].role == WORKER_ROLE_OFFLOAD) {
                CHECK(p1n2g.workers[i].sched.policy == KT_POLICY_OTHER && p1n2g.workers[i].sched.nice_val == KT_NICE_4,
                      "multi-GPU same-NUMA offload worker %d expected SCHED_OTHER nice 4", i);
            }
        }
        batch_role_plan_free(&p1n2g);
        free_topology(topo2);
    }

    free_topology(topo1);
    printf("PASS: batch_plan_roles() matrix (mode gate, idle invariant, cache cap, spares, SMT, multi-NUMA/multi-GPU)\n");
}

/* ============================================================================
 * 3. End-to-end dispatcher + process_target_offload mock parity tests
 * ============================================================================ */

typedef struct {
    bool scan_on_device;
    int calls;
} mock_offload_ctx_t;

static int mock_run_sweep(void* user_ctx, int device_id, buffer_t* buf, const parameters* params, double fmin, double fstep, uint32_t nfreq, double df,
                          float threshold, bool use_aov, bool want_grid) {
    mock_offload_ctx_t* m = (mock_offload_ctx_t*)user_ctx;
    (void)device_id;
    __atomic_fetch_add(&m->calls, 1, __ATOMIC_RELAXED);

    if (!buffer_ensure_power(buf, nfreq)) return -1;
    if (use_aov) {
        if (execute_aov_sweep(buf, (parameters*)params, fmin, fstep, nfreq, threshold, df, false, true, false, 1, NULL, NULL) != 0) return -1;
    } else {
        if (!execute_nufft_sweep(buf, (parameters*)params, fmin, fstep, nfreq)) return -1;
    }

    if (m->scan_on_device && !want_grid) {
        target_grid_info_t grid = {0};
        grid.fmin = fmin;
        grid.fstep = fstep;
        grid.df = df;
        grid.nfreq = nfreq;
        grid.threshold = threshold;
        grid.use_aov = use_aov;
        grid.direct_eval_grid = false;
        grid.aov_valid = true;
        grid.threshold_valid = true;
        target_scan_power_peaks(buf, params, &grid);
        // Poison buf->power to prove host does NOT re-scan buf->power when returns_peaks==true.
        memset(buf->power, 0, (size_t)nfreq * sizeof(float));
    }
    return 0;
}

static char* slurp_file(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    fseek(f, 0, SEEK_SET);
    char* data = (char*)malloc((size_t)sz + 1U);
    if (!data) {
        fclose(f);
        return NULL;
    }
    size_t n = fread(data, 1, (size_t)sz, f);
    data[n] = '\0';
    fclose(f);
    return data;
}

static int cmp_str_ptr(const void* a, const void* b) {
    const char* sa = *(const char* const*)a;
    const char* sb = *(const char* const*)b;
    return strcmp(sa, sb);
}

static char* sort_lines_copy(const char* text) {
    size_t len = strlen(text);
    char* copy = strdup(text);
    if (!copy) return NULL;
    char* lines[128];
    int nlines = 0;
    char* p = copy;
    while (*p && nlines < 128) {
        lines[nlines++] = p;
        char* nl = strchr(p, '\n');
        if (!nl) break;
        *nl = '\0';
        p = nl + 1;
    }
    qsort(lines, (size_t)nlines, sizeof(char*), cmp_str_ptr);
    char* out = (char*)malloc(len + 2U);
    out[0] = '\0';
    for (int i = 0; i < nlines; i++) {
        strcat(out, lines[i]);
        strcat(out, "\n");
    }
    free(copy);
    return out;
}

static int run_batch_case(const char* workdir, const char* dat_path, int mode, bool prewhiten, const offload_backend_ops_t* ops, const char* tag,
                          char* out_path, size_t out_path_sz) {
    snprintf(out_path, out_path_sz, "%s/out_%s.tsv", workdir, tag);
    FILE* f = fopen(out_path, "w");
    if (!f) return -1;
    fclose(f);

    char mode_str[8];
    snprintf(mode_str, sizeof(mode_str), "%d", mode);
    char* argv_buf[16];
    int argc = 0;
    argv_buf[argc++] = (char*)"ihsnpeaks";
    argv_buf[argc++] = (char*)dat_path;
    argv_buf[argc++] = (char*)"100";
    argv_buf[argc++] = (char*)"-m";
    argv_buf[argc++] = mode_str;
    argv_buf[argc++] = (char*)"-d";
    argv_buf[argc++] = (char*)"3";
    argv_buf[argc++] = (char*)"-g";
    argv_buf[argc++] = (char*)"aov";
    argv_buf[argc++] = (char*)"-b";
    argv_buf[argc++] = (char*)"0";
    argv_buf[argc++] = (char*)"-j";
    argv_buf[argc++] = (char*)"4";
    if (prewhiten) argv_buf[argc++] = (char*)"-p";

    parameters params = read_parameters(argc, argv_buf);
    pthread_mutex_init(&params.mutex, NULL);
    params.mutex_initialized = true;
    params.outFile = strdup(out_path);

    // Duplicate target 4 times with distinct labels so all 4 workers exercise the dispatcher.
    target_t orig = kv_A(params.targets, 0);
    kv_size(params.targets) = 0;
    char lbl[4][32];
    for (int k = 0; k < 4; k++) {
        snprintf(lbl[k], sizeof(lbl[k]), "curve_%d.dat", k);
        target_t t;
        t.path = strdup(orig.path);
        t.label = strdup(lbl[k]);
        kv_push(target_t, params.targets, t);
    }
    free(orig.path);
    free(orig.label);

    initialize_nufft_plan(&params, 0U);
    clock_gettime(CLOCK_MONOTONIC, &params.batch_start_time);

    offload_device_desc_t dev = {
        .device_id = 0,
        .numa_node_idx = 0,
        .recommended_streams = 4,
        .is_discrete = true,
        .has_fp16 = true,
        .supports_gpu_peak_scan = ops ? ops->returns_peaks : false,
    };

    l3_dispatcher_t* disp = l3_dispatcher_create_ex(&params, NULL, BIND_FALSE, 4, ops ? &dev : NULL, ops ? 1 : 0, ops);
    if (!disp) {
        free_parameters(&params);
        return -1;
    }
    disp->silent_progress = true;
    bool ok = l3_dispatcher_run(disp);
    for (int i = 0; i < params.nbuffers; i++) {
        fprint_buffer(params.buffers[i], &params);
    }
    l3_dispatcher_destroy(disp);
    free_parameters(&params);
    return ok ? 0 : -1;
}

static void test_offload_parity(const char* workdir, const char* dat_path) {
    struct {
        int mode;
        bool prewhiten;
        const char* name;
    } cases[] = {
        {0, false, "m0"},
        {1, false, "m1"},
        {2, false, "m2"},
        {2, true, "m2_prewhiten"},
    };
    const size_t ncases = sizeof(cases) / sizeof(cases[0]);

    for (size_t i = 0; i < ncases; i++) {
        char cpu_path[512], grid_path[512], peaks_path[512];
        char tag_cpu[64], tag_grid[64], tag_peaks[64];
        snprintf(tag_cpu, sizeof(tag_cpu), "%s_cpu", cases[i].name);
        snprintf(tag_grid, sizeof(tag_grid), "%s_grid", cases[i].name);
        snprintf(tag_peaks, sizeof(tag_peaks), "%s_peaks", cases[i].name);

        CHECK(run_batch_case(workdir, dat_path, cases[i].mode, cases[i].prewhiten, NULL, tag_cpu, cpu_path, sizeof(cpu_path)) == 0,
              "CPU batch failed for %s", cases[i].name);

        mock_offload_ctx_t ctx_grid = {.scan_on_device = false, .calls = 0};
        offload_backend_ops_t ops_grid = {.user_ctx = &ctx_grid, .returns_peaks = false, .run_sweep = mock_run_sweep};
        CHECK(run_batch_case(workdir, dat_path, cases[i].mode, cases[i].prewhiten, &ops_grid, tag_grid, grid_path, sizeof(grid_path)) == 0,
              "Mock grid offload failed for %s", cases[i].name);
        CHECK(ctx_grid.calls >= 4, "Mock grid offload not invoked enough times (%d) for %s", ctx_grid.calls, cases[i].name);

        mock_offload_ctx_t ctx_peaks = {.scan_on_device = true, .calls = 0};
        offload_backend_ops_t ops_peaks = {.user_ctx = &ctx_peaks, .returns_peaks = true, .run_sweep = mock_run_sweep};
        CHECK(run_batch_case(workdir, dat_path, cases[i].mode, cases[i].prewhiten, &ops_peaks, tag_peaks, peaks_path, sizeof(peaks_path)) == 0,
              "Mock peaks offload failed for %s", cases[i].name);
        CHECK(ctx_peaks.calls >= 4, "Mock peaks offload not invoked enough times (%d) for %s", ctx_peaks.calls, cases[i].name);

        char* raw_cpu = slurp_file(cpu_path);
        char* raw_grid = slurp_file(grid_path);
        char* raw_peaks = slurp_file(peaks_path);
        CHECK(raw_cpu && raw_grid && raw_peaks && strlen(raw_cpu) > 0, "empty output for %s", cases[i].name);
        if (raw_cpu && raw_grid && raw_peaks) {
            char* s_cpu = sort_lines_copy(raw_cpu);
            char* s_grid = sort_lines_copy(raw_grid);
            char* s_peaks = sort_lines_copy(raw_peaks);
            CHECK(strcmp(s_cpu, s_grid) == 0, "CPU vs mock-grid offload mismatch in %s", cases[i].name);
            CHECK(strcmp(s_cpu, s_peaks) == 0, "CPU vs mock-peaks offload mismatch in %s", cases[i].name);
            free(s_cpu);
            free(s_grid);
            free(s_peaks);
        }
        free(raw_cpu);
        free(raw_grid);
        free(raw_peaks);
    }
    printf("PASS: l3_dispatcher + process_target_offload mock parity (m0, m1, m2, m2+prewhiten; grid & returns_peaks)\n");
}

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <workdir> <sample.dat>\n", argv[0]);
        return 2;
    }
#if defined(__linux__)
    test_per_thread_sched();
    test_forpool_sched();
#endif
    test_planner_matrix();
    test_offload_parity(argv[1], argv[2]);

    if (g_failures > 0) {
        fprintf(stderr, "FAILED: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("ALL THREADING & PLANNER TESTS PASSED\n");
    return 0;
}
