#define DEFAULT_MEASUREMENT_SIZE 24
#define IHSNPEAKS_VERSION "v1.2.0-preview"

#if __STDC_VERSION__ < 202311L  // If C23 is not available
#    define constexpr const
#endif

#include <klib/kthread.h>
#include <libgen.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <unistd.h>

#include "utils/compat.h"

#ifndef HAS_MIMALLOC
#    define HAS_MIMALLOC 0
#endif

#if HAS_MIMALLOC
#    include <mimalloc/mimalloc.h>
#endif

#include "metadata.h"
#include "params.h"
#include "process.h"
#include "utils/readout.h"

#include "hwloc_topo.h"
#include "pool.h"

/* Returns false when the derived output path does not fit; callers must abort
 * instead of silently writing somewhere else. List targets get ".out.tsv" so the
 * input list is never overwritten. */
static bool build_batch_output_path(const char *target, bool is_list, char *out_file, size_t out_file_size) {
    char target_path[PATH_MAX];
    int written = snprintf(target_path, sizeof(target_path), "%s", target);
    if (written < 0 || (size_t)written >= sizeof(target_path)) return false;

    size_t len = strlen(target_path);
    while (len > 1U && target_path[len - 1U] == '/') {
        target_path[--len] = '\0';
    }

    char *slash = strrchr(target_path, '/');
    char *dot = strrchr(target_path, '.');
    if (dot && (!slash || dot > slash)) {
        *dot = '\0';
    }

    const char *suffix = is_list ? ".out.tsv" : ".tsv";
    written = snprintf(out_file, out_file_size, "%s%s", target_path, suffix);
    return written >= 0 && (size_t)written < out_file_size;
}

int main(int argc, char *argv[]) {
    if (argc > 1) {
        if (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "h") == 0) {
            print_help(argv);
            return 0;
        } else if (strcmp(argv[1], "generate") == 0 || strcmp(argv[1], "--generate") == 0) {
            // Early-exit topology generation (no target/fmax required)
            int nThreads = sysconf(_SC_NPROCESSORS_ONLN);
            if (nThreads < 1) nThreads = 1;
            topo_config_t *topo = probe_topology(nThreads);
            if (topo) {
                int saved = save_topology_config(topo);  // prints summary internally
                free_topology(topo);
                return saved == 0 ? 0 : 1;
            } else {
                fprintf(stderr, "Failed to probe hardware topology\n");
                return 1;
            }
        }
    }
    if (argc < 3) {
        print_help(argv);
        return 1;
    }
    parameters params = read_parameters(argc, argv);
    int mutex_rc = pthread_mutex_init(&params.mutex, NULL);
    if (mutex_rc != 0) {
        fprintf(stderr, "Failed to initialize output mutex: %s\n", strerror(mutex_rc));
        free_parameters(&params);
        return 1;
    }
    params.mutex_initialized = true;
    // A list target is always batch, even when it holds a single file: its
    // results must go to <list>.out.tsv rather than the terminal.
    const bool single_target = (kv_size(params.targets) == 1U && !params.isList);
    int nThreads = sysconf(_SC_NPROCESSORS_ONLN);
    if (nThreads < 1) nThreads = 1;
    if (params.jobs < nThreads && params.jobs > 0) {
        nThreads = params.jobs;
    }

    // Probe hardware topology (L3 domains, cores, SMT).
    // Auto-saves ~/.ihsnpeaks/hwloc_config on first run.
    topo_config_t *topo = NULL;
    bool topology_probed = false;
    if (params.bind_mode == BIND_FALSE) {
        // bind=false: skip hwloc probe entirely (OS handles scheduling).
        topology_probed = false;
    } else {
        topo = load_or_probe_topology(params.generate, nThreads);
        if (!topo) {
            fprintf(stderr, "Failed to probe hardware topology via hwloc\n");
            free_parameters(&params);
            return 1;
        }
        topology_probed = true;
    }

    if (params.generate) {
        if (topo) free_topology(topo);
        free_parameters(&params);
        return 0;
    }

    // Resolve effective bind mode for batch dispatch.
    bool use_hwloc_bind = true;
    if (params.bind_mode == BIND_FALSE) {
        use_hwloc_bind = false;
    } else if (params.bind_mode == BIND_AUTO) {
        if (!topology_probed) {
            topo = load_or_probe_topology(false, nThreads);
            if (!topo) {
                fprintf(stderr, "Failed to probe hardware topology via hwloc\n");
                free_parameters(&params);
                return 1;
            }
            topology_probed = true;
        }
        if (topo->num_numa_nodes > 1) {
            use_hwloc_bind = true;
            params.bind_mode = BIND_STRICT;  // Multi-NUMA: default to strict PU pinning
        } else {
            use_hwloc_bind = false;
        }
    }

    if (topology_probed) {
        if (single_target && topo->total_cores >= 1) {
            // Single target: m5+ direct GB-grid modes can use all logical PUs;
            // m0-m4 NuFFT/AoV sweeps stay capped at one worker per physical core.
            nThreads = mode_uses_direct_gb_grid(params.mode) ? topo->total_workers : topo->total_cores;
        } else {
            nThreads = topo->total_workers;  // batch: use all logical PUs
        }
        if (nThreads < 1) nThreads = 1;
        if (params.jobs > 0 && nThreads > params.jobs) nThreads = params.jobs;  // keep explicit -j cap
    }

    int effective_bind_mode = use_hwloc_bind ? params.bind_mode : BIND_FALSE;
    int planned_workers = nThreads;
    bool cache_capped = false;
    if (!single_target && topology_probed && topo) {
        size_t targetCount = kv_size(params.targets);
        int cap_jobs = nThreads;
        if (targetCount > 0U && (size_t)cap_jobs > targetCount) {
            cap_jobs = (targetCount > INT32_MAX) ? INT32_MAX : (int)targetCount;
        }
        batch_role_plan_t preview = batch_plan_roles(topo, &params, NULL, 0, cap_jobs, effective_bind_mode);
        if (preview.n_workers > 0) {
            planned_workers = preview.n_workers;
            cache_capped = preview.cache_capped;
        }
        batch_role_plan_free(&preview);
    }

    size_t cache_bytes_per_thread = (planned_workers > 1) ? topo_l2_l3_bytes_per_thread(topo, planned_workers, use_hwloc_bind) : 0U;
    initialize_nufft_plan(&params, cache_bytes_per_thread);

    if (params.debug) {
        if (topology_probed) print_topology_summary(topo);
        print_parameters(&params);
        const char *bind_label = "false (OS scheduling)";
        if (effective_bind_mode == BIND_STRICT) {
            bind_label = "strict (hwloc PU pinning)";
        } else if (effective_bind_mode == BIND_CACHE) {
            bind_label = "cache (L3 die affinity)";
        }
        printf("\tEffective bind: %s\n", bind_label);
        kt_thread_sched_t worker_sched = batch_default_compute_sched(&params);
        if (worker_sched.policy == KT_POLICY_IDLE) {
            printf("\tWorker scheduling: SCHED_IDLE\n");
        } else {
            printf("\tWorker scheduling: %s (nice %d)\n", kt_sched_policy_name(worker_sched.policy), (int)worker_sched.nice_val);
        }
        if (!single_target) {
            printf("\tBatch workers: %d%s\n", planned_workers, cache_capped ? " (L2+L3 cache-capped)" : "");
        }
    }
    // Output results
    // for (size_t i = 0; i < kv_size(params.targets); i++) {printf("File: %s\n", kv_A(params.targets, i).path);}
    // printf("File: %s\n", kv_A(params.targets, kv_size(params.targets)-1).path);

    if (single_target) {
        // printf("Single file mode\n");
        buffer_t buffer = {0};  // initalize the pointers to NULL to avoid segfaults
        if (alloc_buffer(&buffer, &params) != 0) {
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        kt_forpool_t *directPool = NULL;
        kt_thread_sched_t direct_sched = batch_default_compute_sched(&params);
        if (nThreads > 1) {
            if (mode_uses_direct_eval_grid(params.mode)) {
                directPool = kt_forpool_init_ex(nThreads, direct_sched);
            } else if (!mode_uses_direct_gb_grid(params.mode)) {
                // m0-m4: allocate per-worker buffers for parallel NuFFT/AoV sweep.
                // Workers only need their frequency slice of the power grid, which is
                // grown lazily at sweep time, so allocate them without the spectrum-sized
                // power array (aggressive memory reduction).
                params.nbuffers = nThreads;
                if (alloc_buffers(&params) != 0) {
                    free_buffer(&buffer);
                    if (topo) free_topology(topo);
                    free_parameters(&params);
                    return 1;
                }
                bool saved_spectrum = params.spectrum;
                params.spectrum = false;
                for (int i = 0; i < params.nbuffers; i++) {
                    if (alloc_buffer(params.buffers[i], &params) != 0) {
                        params.spectrum = saved_spectrum;
                        free_buffer(&buffer);
                        if (topo) free_topology(topo);
                        free_parameters(&params);
                        return 1;
                    }
                }
                params.spectrum = saved_spectrum;
                directPool = kt_forpool_init_ex(nThreads, direct_sched);
            }
        }
        process_target(kv_A(params.targets, 0).path, kv_A(params.targets, 0).label, &buffer, &params, false, directPool);
        // print_buffer(&buffer);
        // process the data here
        if (directPool) kt_forpool_destroy(directPool);
        free_buffer(&buffer);
        if (topo) free_topology(topo);
        free_parameters(&params);
        return 0;
    }  // end the program's execution here if only one target is provided'

    // to avoid asigning more, than 1 thread per target
    else {
        char outputFilePath[PATH_MAX];
        if (!build_batch_output_path(params.target, params.isList, outputFilePath, sizeof(outputFilePath))) {
            fprintf(stderr, "Output path for target '%s' is too long (max %d bytes)\n", params.target, PATH_MAX - 1);
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }

        // Create the output file
        FILE *outputFile = fopen(outputFilePath, "w");
        if (outputFile == NULL) {
            perror("Failed to create the output file");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        const char *coordinateLabel = params.outputPeriod ? "period" : "freq";
        const char *bestFitLabel = params.outputPeriod ? "best_fit_period" : "best_fit_frequency";
        const eval_method_t *evalMethod = eval_method_for_params(&params);
        const char *powerLabel = evalMethod->peak_power_label;
        int hdr_rc = 0;
        if (params_may_use_aov(&params) && params.mode < 1) {
            hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, %s, R2]\n", bestFitLabel, powerLabel, coordinateLabel, powerLabel);
        } else if (params.mode < 1) {
            hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, %s]\n", bestFitLabel, powerLabel, coordinateLabel, powerLabel);
        } else {
            if (evalMethod->width_label) {
                hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, amp, %s, %s]\n", bestFitLabel, powerLabel, coordinateLabel, evalMethod->stat_label,
                                 evalMethod->width_label);
            } else {
                hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, amp, %s]\n", bestFitLabel, powerLabel, coordinateLabel, evalMethod->stat_label);
            }
        }
        if (hdr_rc < 0 || ferror(outputFile) || fclose(outputFile) != 0) {
            perror("Failed to write header to output file");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }

        // Set the params.outFile pointer to the full path
        params.outFile = strdup(outputFilePath);
        if (!params.outFile) {
            fprintf(stderr, "Failed to allocate output file path\n");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        printf("Output file's path: %s\n", outputFilePath);
        fflush(stdout);

        size_t targetCount = kv_size(params.targets);
        clock_gettime(CLOCK_MONOTONIC, &params.batch_start_time);
        params.iter_count = 0;

        bool splitDirectBatch = false;
        if (mode_uses_direct_eval_grid(params.mode) && nThreads > 0) {
            size_t filesPerWorker = (targetCount + (size_t)nThreads - 1U) / (size_t)nThreads;
            splitDirectBatch = filesPerWorker < 5U;
        }

        if (splitDirectBatch) {
            params.nbuffers = 1;
            if (alloc_buffers(&params) != 0) {
                if (topo) free_topology(topo);
                free_parameters(&params);
                return 1;
            }
            kt_forpool_t *directPool = NULL;
            if (nThreads > 1) {
                directPool = kt_forpool_init_ex(nThreads, batch_default_compute_sched(&params));
            }
            int permile = (int)targetCount / 1000;
            if (permile == 0) permile = 1;
            if (!params.buffers[0]->allocated) {
                if (alloc_buffer(params.buffers[0], &params) != 0) {
                    if (directPool) kt_forpool_destroy(directPool);
                    if (topo) free_topology(topo);
                    free_parameters(&params);
                    return 1;
                }
            }
            for (size_t i = 0; i < targetCount; ++i) {
                process_target(kv_A(params.targets, i).path, kv_A(params.targets, i).label, params.buffers[0], &params, true, directPool);
                fprint_buffer(params.buffers[0], &params);
                int current = (int)i + 1;
                if (current % permile == 0 || (size_t)current == targetCount) {
                    float progress = (float)current * 100.0f / (float)targetCount;
                    double elapsed = elapsed_seconds_since(&params.batch_start_time);
                    char time_buf[64];
                    if (elapsed > 0.001 && current > 0) {
                        double remaining_sec = (double)(targetCount - (size_t)current) * elapsed / (double)current;
                        format_time_remaining(remaining_sec, time_buf, sizeof(time_buf));
                    } else {
                        snprintf(time_buf, sizeof(time_buf), "calculating...");
                    }
                    printf("\rComputation in progress: %.1f%% complete | %s%s", progress, time_buf, (size_t)current == targetCount ? "\n" : "");
                    fflush(stdout);
                }
            }
            int io_failed = __atomic_load_n(&params.io_error, __ATOMIC_RELAXED);
            if (directPool) kt_forpool_destroy(directPool);
            if (topo) free_topology(topo);
            free_parameters(&params);
            return io_failed ? 1 : 0;
        }

        // Unified barrier-free persistent worker dispatch (handles both bound and unbound modes)
        clock_gettime(CLOCK_MONOTONIC, &params.batch_start_time);
        params.iter_count = 0;
        l3_dispatcher_t *disp = l3_dispatcher_create_ex(&params, topo, effective_bind_mode, nThreads, NULL, 0, NULL);
        if (!disp) {
            fprintf(stderr, "Failed to create batch dispatcher\n");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }

        bool dispatch_ok = l3_dispatcher_run(disp);

        for (int i = 0; i < params.nbuffers; i++) {
            fprint_buffer(params.buffers[i], &params);
        }

        int io_failed = __atomic_load_n(&params.io_error, __ATOMIC_RELAXED);
        l3_dispatcher_destroy(disp);
        if (topo) free_topology(topo);
        free_parameters(&params);

        return (!dispatch_ok || io_failed) ? 1 : 0;
    }
}
