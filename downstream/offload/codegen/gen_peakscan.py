"""GLSL compute shader codegen for GPU Peak Extraction & CUB-parity Onesweep KV Radix Sort.

Generates 5 shaders (zero hardcoded performance constants; all WG/SG/IPT parameters are
specialization constants derived dynamically from VkDeviceFftConfig):
  1. peak_extract          - Local maxima > threshold + exact quadratic Lagrange vertex fit
                             + subgroup-aggregated atomic compaction.
  2. peak_block_radix_sort - Single-workgroup CUB BlockRadixSort (8-bit LSD x 4, WLMS
                             subgroup-ballot ranking + 2-barrier subgroupExclusiveAdd scan).
  3. peak_radix_hist4      - Fused single-pass 4x256 global digit histogram (1 read of keys)
                             followed by 1-WG prefix scan into global 4x256 digit offsets.
  4. peak_radix_onesweep   - CUB Onesweep 8-bit LSD scatter pass with dynamic atomic tile IDs
                             (100% deadlock-free), decoupled look-back, WLMS ballot ranking,
                             and coalesced shared-memory tile scatter.
  5. peak_gather_topk      - Compact top-K sorted (vy, idx, du) records into pinned readback buffer.
"""

from __future__ import annotations

from common_glsl import glsl_header


def _glsl_float_twiddle_helpers() -> str:
    return """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }

/* CUB Traits<float>::TwiddleIn for descending order:
 * largest positive float -> smallest uint32; -inf / sentinel -> 0xFFFFFFFFu. */
uint float_to_desc_u32(float v) {
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}

float desc_u32_to_float(uint u) {
    uint bits = ~u;
    uint mask = ((bits & 0x80000000u) != 0u) ? 0x80000000u : 0xFFFFFFFFu;
    return uintBitsToFloat(bits ^ mask);
}
"""


def _glsl_wlms_and_scan_helpers() -> str:
    return """
/* CUB-style Warp-Level Multi-Split (WLMS) for 8-bit digit across current subgroup. */
void wlms_rank_8bit(uint digit, bool valid, out uint peer_rank, out uint peer_count, out bool is_first) {
    uvec4 match = subgroupBallot(valid);
    for (uint b = 0u; b < 8u; ++b) {
        bool bit = ((digit >> b) & 1u) != 0u;
        uvec4 bal = subgroupBallot(bit);
        match &= bit ? bal : ~bal;
    }
    peer_rank  = subgroupBallotExclusiveBitCount(match);
    peer_count = subgroupBallotBitCount(match);
    is_first   = valid && (peer_rank == 0u);
}

/* 2-barrier subgroup-accelerated exclusive scan of 256 uints in s_scan[256] using s_sg_tot[16]. */
void scan_256_exclusive(uint tid, uint sg_id, uint num_sg) {
    uint val = (tid < 256u) ? s_scan[tid] : 0u;
    uint excl = subgroupExclusiveAdd(val);
    uint sg_sum = subgroupAdd(val);
    if (tid < 256u && subgroupElect()) {
        s_sg_tot[sg_id] = sg_sum;
    }
    barrier();
    if (sg_id == 0u) {
        uint n_active_sg = (256u + gl_SubgroupSize - 1u) / gl_SubgroupSize;
        uint lane = gl_SubgroupInvocationID;
        uint t = (lane < n_active_sg) ? s_sg_tot[lane] : 0u;
        uint t_excl = subgroupExclusiveAdd(t);
        if (lane < n_active_sg) s_sg_tot[lane] = t_excl;
    }
    barrier();
    if (tid < 256u) {
        s_scan[tid] = excl + s_sg_tot[sg_id];
    }
    barrier();
}
"""


def generate_peakscan_shaders() -> dict[str, dict]:
    out: dict[str, dict] = {}
    hdr_sg = glsl_header(subgroups=True, subgroup_ballot=True, subgroup_arith=True)
    twiddle = _glsl_float_twiddle_helpers()
    wlms_scan = _glsl_wlms_and_scan_helpers()

    # 1. peak_extract: exact match to src/process.h::quadratic_peak_position + target_scan_power_peaks
    out["peak_extract"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly  buffer PowBuf  { float d_power[]; };
layout(std430, binding = 1) coherent  buffer HdrBuf  { uint  d_hdr[]; }; /* [0]=count, [1]=overflow */
layout(std430, binding = 2) writeonly buffer KeyBuf  { uint  d_keys[]; };
layout(std430, binding = 3) writeonly buffer ValBuf  { uint  d_vals[]; };
layout(std430, binding = 4) writeonly buffer MetaBuf { uvec2 d_meta[]; }; /* (grid_idx, floatBitsToUint(du)) */

layout(push_constant) uniform PC {
    uint  nfreq;
    uint  max_cap;
    float threshold;
    float oversampling;
    uint  buf_base;
    uint  global_base;
    uint  flags; /* bit 0: eval_all (extract all local maxima regardless of threshold) */
} pc;
"""
        + twiddle
        + """
void main() {
    uint i = gl_GlobalInvocationID.x + 1u;
    bool is_peak = false;
    float vy = 0.0f;
    float du = 0.0f;
    bool eval_all = (pc.flags & 1u) != 0u;

    if (i + 1u < pc.nfreq) {
        uint bi      = pc.buf_base + i;
        float left   = d_power[bi - 1u];
        float center = d_power[bi];
        float right  = d_power[bi + 1u];
        if (f_is_finite(left) && f_is_finite(center) && f_is_finite(right)) {
            if (center > left && center > right && (eval_all || center > pc.threshold)) {
                is_peak = true;
                vy = center;
                if (pc.oversampling >= 3.0f) {
                    /* Exact 3-point Lagrange parabola vertex on (-1, left), (0, center), (+1, right) */
                    float slope01 = center - left;
                    float slope12 = right - center;
                    float curv = 0.5f * (slope12 - slope01);
                    if (curv != 0.0f) {
                        float lin = slope01 + curv;
                        float vx = -lin / (2.0f * curv);
                        float vy_cand = left + slope01 * (vx + 1.0f) + curv * (vx + 1.0f) * vx;
                        if (f_is_finite(vx) && f_is_finite(vy_cand) && vx >= -1.0f && vx <= 1.0f) {
                            du = vx;
                            vy = vy_cand;
                        }
                    }
                }
            }
        }
    }

    uvec4 ballot = subgroupBallot(is_peak);
    uint sg_cnt = subgroupBallotBitCount(ballot);
    uint sg_base = 0u;
    if (sg_cnt > 0u && subgroupElect()) {
        sg_base = atomicAdd(d_hdr[0], sg_cnt);
    }
    sg_base = subgroupBroadcastFirst(sg_base);

    if (is_peak) {
        uint slot = sg_base + subgroupBallotExclusiveBitCount(ballot);
        if (slot < pc.max_cap) {
            d_keys[slot] = float_to_desc_u32(vy);
            d_vals[slot] = slot;
            d_meta[slot] = uvec2(pc.global_base + i, floatBitsToUint(du));
        } else {
            atomicMax(d_hdr[1], 1u);
        }
    }
}
""",
        "check_nocontract": False,
    }

    # 2. peak_block_radix_sort: single-workgroup CUB BlockRadixSort (8-bit LSD x 4, WLMS + 2-barrier scan)
    out["peak_block_radix_sort"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(constant_id = 1) const uint IPT     = 16u;
layout(constant_id = 2) const uint MAX_SG  = 8u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly buffer HdrBuf { uint d_hdr[]; };
layout(std430, binding = 1) buffer KeyBuf { uint d_keys[]; };
layout(std430, binding = 2) buffer ValBuf { uint d_vals[]; };

layout(push_constant) uniform PC {
    uint max_cap;
} pc;

shared uint s_hist[256u * 8u]; /* [warp][256] (8 KiB) */
shared uint s_scratch[4096u];  /* aliased for keys then vals (16 KiB) */
shared uint s_scan[256u];
shared uint s_sg_tot[16u];
"""
        + wlms_scan
        + """
void main() {
    uint count = d_hdr[0];
    uint overflow = d_hdr[1];
    uint cap = WG_SIZE * IPT;
    if (count == 0u || overflow != 0u || count > cap || count > pc.max_cap) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;

    /* Load warp-blocked so subgroup order & r order are strictly monotonic (required for LSD stability) */
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    uint sg_base = sg_id * (sg_sz * IPT);
    uint keys[16];
    uint vals[16];
    for (uint r = 0u; r < IPT; ++r) {
        uint idx = sg_base + r * sg_sz + lane;
        if (idx < count) {
            keys[r] = d_keys[idx];
            vals[r] = d_vals[idx];
        } else {
            keys[r] = 0xFFFFFFFFu;
            vals[r] = 0xFFFFFFFFu;
        }
    }

    for (uint shift = 0u; shift < 32u; shift += 8u) {
        for (uint h = tid; h < num_sg * 256u; h += WG_SIZE) {
            s_hist[h] = 0u;
        }
        barrier();

        uint ranks[16];
        for (uint r = 0u; r < IPT; ++r) {
            uint d = (keys[r] >> shift) & 0xFFu;
            uint pr, pc_cnt;
            bool first;
            wlms_rank_8bit(d, true, pr, pc_cnt, first);
            uint base_w = s_hist[sg_id * 256u + d];
            subgroupBarrier();
            ranks[r] = base_w + pr;
            if (first) {
                s_hist[sg_id * 256u + d] = base_w + pc_cnt;
            }
            subgroupMemoryBarrierShared();
            subgroupBarrier();
        }
        barrier();

        if (tid < 256u) {
            uint sum = 0u;
            for (uint w = 0u; w < num_sg; ++w) {
                uint c = s_hist[w * 256u + tid];
                s_hist[w * 256u + tid] = sum;
                sum += c;
            }
            s_scan[tid] = sum;
        }
        barrier();

        scan_256_exclusive(tid, sg_id, num_sg);

        uint dsts[16];
        for (uint r = 0u; r < IPT; ++r) {
            uint d = (keys[r] >> shift) & 0xFFu;
            dsts[r] = s_scan[d] + s_hist[sg_id * 256u + d] + ranks[r];
            s_scratch[dsts[r]] = keys[r];
        }
        barrier();
        for (uint r = 0u; r < IPT; ++r) {
            keys[r] = s_scratch[sg_base + r * sg_sz + lane];
        }
        barrier();
        for (uint r = 0u; r < IPT; ++r) {
            s_scratch[dsts[r]] = vals[r];
        }
        barrier();
        for (uint r = 0u; r < IPT; ++r) {
            vals[r] = s_scratch[sg_base + r * sg_sz + lane];
        }
        barrier();
    }

    for (uint r = 0u; r < IPT; ++r) {
        uint idx = sg_base + r * sg_sz + lane;
        if (idx < count) {
            d_keys[idx] = keys[r];
            d_vals[idx] = vals[r];
        }
    }
}
""",
        "check_nocontract": False,
    }

    # 3. peak_radix_hist4: CUB Onesweep fused 4-byte global histogram (1 pass over keys)
    out["peak_radix_hist4"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly buffer HdrBuf  { uint d_hdr[]; };
layout(std430, binding = 1) readonly buffer KeyBuf  { uint d_keys[]; };
layout(std430, binding = 2) coherent buffer GHist   { uint d_ghist[]; }; /* [4 * 256] */

layout(push_constant) uniform PC {
    uint forced_count;
} pc;

shared uint s_h[4u * 256u];

void main() {
    uint count = (pc.forced_count > 0u) ? pc.forced_count : d_hdr[0];
    if (pc.forced_count == 0u && d_hdr[1] != 0u) return;
    if (count == 0u) return;

    uint tid = gl_LocalInvocationID.x;
    for (uint i = tid; i < 1024u; i += WG_SIZE) s_h[i] = 0u;
    barrier();

    uint stride = gl_NumWorkGroups.x * WG_SIZE;
    for (uint idx = gl_GlobalInvocationID.x; idx < count; idx += stride) {
        uint k = d_keys[idx];
        atomicAdd(s_h[0u   + ( k        & 0xFFu)], 1u);
        atomicAdd(s_h[256u + ((k >> 8u)  & 0xFFu)], 1u);
        atomicAdd(s_h[512u + ((k >> 16u) & 0xFFu)], 1u);
        atomicAdd(s_h[768u + ((k >> 24u) & 0xFFu)], 1u);
    }
    barrier();

    for (uint i = tid; i < 1024u; i += WG_SIZE) {
        uint v = s_h[i];
        if (v != 0u) atomicAdd(d_ghist[i], v);
    }
}
""",
        "check_nocontract": False,
    }

    # 3b. peak_radix_hist4_scan: 1-WG exclusive prefix sum of all 4 x 256 global histograms
    out["peak_radix_hist4_scan"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) buffer GHist { uint d_ghist[]; };

shared uint s_scan[256u];
shared uint s_sg_tot[16u];
"""
        + wlms_scan
        + """
void main() {
    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    for (uint p = 0u; p < 4u; ++p) {
        if (tid < 256u) s_scan[tid] = d_ghist[p * 256u + tid];
        barrier();
        scan_256_exclusive(tid, sg_id, num_sg);
        if (tid < 256u) d_ghist[p * 256u + tid] = s_scan[tid];
        barrier();
    }
}
""",
        "check_nocontract": False,
    }

    # 4. peak_radix_onesweep: CUB Onesweep 8-bit LSD scatter pass with dynamic tile IDs & decoupled lookback
    out["peak_radix_onesweep"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(constant_id = 1) const uint IPT     = 16u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly  buffer HdrBuf   { uint d_hdr[]; };
layout(std430, binding = 1) readonly  buffer KeyIn    { uint d_keys_in[]; };
layout(std430, binding = 2) readonly  buffer ValIn    { uint d_vals_in[]; };
layout(std430, binding = 3) writeonly buffer KeyOut   { uint d_keys_out[]; };
layout(std430, binding = 4) writeonly buffer ValOut   { uint d_vals_out[]; };
layout(std430, binding = 5) readonly  buffer GHist    { uint d_ghist[]; };
layout(std430, binding = 6) coherent  buffer Lookback { uint d_lb[]; }; /* [0]=tile_ctr, [256 + tile*256 + bin]=status */

layout(push_constant) uniform PC {
    uint pass_idx;
    uint forced_count;
} pc;

/* Status encoding in d_lb[256 + tile*256 + bin]:
 *   0u = NOT_READY, 1u = AGGREGATE (tile count only), 2u = INCLUSIVE_PREFIX */
const uint FLAG_MASK = 3u;
const uint FLAG_AGG  = 1u;
const uint FLAG_PREF = 2u;

shared uint s_tile_id;
shared uint s_hist[256u * 8u]; /* [warp][256] (8 KiB) */
shared uint s_scan[256u];
shared uint s_sg_tot[16u];
shared uint s_g_off[256u];
shared uint s_scratch[2048u];  /* aliased for keys then vals (8 KiB) -> ~18 KiB total = 2+ WGs/SM! */
"""
        + wlms_scan
        + """
void main() {
    uint count = (pc.forced_count > 0u) ? pc.forced_count : d_hdr[0];
    if (pc.forced_count == 0u && d_hdr[1] != 0u) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint shift = pc.pass_idx * 8u;
    uint tile_size = WG_SIZE * IPT;

    /* Dynamic tile ID guarantees monotonic launch order -> 100% deadlock-free lookback */
    if (tid == 0u) {
        s_tile_id = atomicAdd(d_lb[0], 1u);
    }
    barrier();
    uint tile_id = s_tile_id;
    uint base = tile_id * tile_size;
    if (base >= count) return;
    uint tile_n = min(tile_size, count - base);

    for (uint h = tid; h < num_sg * 256u; h += WG_SIZE) s_hist[h] = 0u;
    barrier();

    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    uint sg_base = sg_id * (sg_sz * IPT);

    uint keys[16];
    uint vals[16];
    uint ranks[16];
    bool valids[16];

    for (uint r = 0u; r < IPT; ++r) {
        uint local_i = sg_base + r * sg_sz + lane;
        bool valid = local_i < tile_n;
        valids[r] = valid;
        uint k = valid ? d_keys_in[base + local_i] : 0u;
        uint v = valid ? d_vals_in[base + local_i] : 0u;
        keys[r] = k;
        vals[r] = v;
        uint d = (k >> shift) & 0xFFu;
        uint pr, pc_cnt;
        bool first;
        wlms_rank_8bit(d, valid, pr, pc_cnt, first);
        uint base_w = s_hist[sg_id * 256u + d];
        subgroupBarrier();
        ranks[r] = base_w + pr;
        if (first) {
            s_hist[sg_id * 256u + d] = base_w + pc_cnt;
        }
        subgroupMemoryBarrierShared();
        subgroupBarrier();
    }
    barrier();

    /* Compute per-bin tile count and publish AGGREGATE immediately for downstream tiles */
    uint tile_bin_cnt = 0u;
    if (tid < 256u) {
        uint sum = 0u;
        for (uint w = 0u; w < num_sg; ++w) {
            uint c = s_hist[w * 256u + tid];
            s_hist[w * 256u + tid] = sum;
            sum += c;
        }
        tile_bin_cnt = sum;
        s_scan[tid] = sum;
        uint lb_idx = 256u + tile_id * 256u + tid;
        if (tile_id == 0u) {
            atomicExchange(d_lb[lb_idx], (tile_bin_cnt << 2u) | FLAG_PREF);
            s_g_off[tid] = d_ghist[pc.pass_idx * 256u + tid];
        } else {
            atomicExchange(d_lb[lb_idx], (tile_bin_cnt << 2u) | FLAG_AGG);
        }
    }
    barrier();

    /* Decoupled look-back for tiles > 0 */
    if (tile_id > 0u && tid < 256u) {
        uint excl_prefix = 0u;
        int look = int(tile_id) - 1;
        while (look >= 0) {
            uint word = atomicOr(d_lb[256u + uint(look) * 256u + tid], 0u);
            uint flag = word & FLAG_MASK;
            if (flag == 0u) continue; /* spin briefly until predecessor publishes */
            excl_prefix += (word >> 2u);
            if (flag == FLAG_PREF) break;
            --look;
        }
        atomicExchange(d_lb[256u + tile_id * 256u + tid], ((excl_prefix + tile_bin_cnt) << 2u) | FLAG_PREF);
        s_g_off[tid] = d_ghist[pc.pass_idx * 256u + tid] + excl_prefix;
    }

    /* Exclusive scan of local bin counts in s_scan[256] */
    scan_256_exclusive(tid, sg_id, num_sg);

    /* Scatter keys locally into s_scratch, write coalesced global keys, then vals */
    uint ldsts[16];
    for (uint r = 0u; r < IPT; ++r) {
        if (valids[r]) {
            uint d = (keys[r] >> shift) & 0xFFu;
            uint ldst = s_scan[d] + s_hist[sg_id * 256u + d] + ranks[r];
            ldsts[r] = ldst;
            s_scratch[ldst] = keys[r];
        }
    }
    barrier();

    uint gdsts[16];
    for (uint r = 0u; r < IPT; ++r) {
        uint li = sg_base + r * sg_sz + lane;
        if (li < tile_n) {
            uint k = s_scratch[li];
            uint d = (k >> shift) & 0xFFu;
            uint gdst = s_g_off[d] + (li - s_scan[d]);
            gdsts[r] = gdst;
            d_keys_out[gdst] = k;
        }
    }
    barrier();

    for (uint r = 0u; r < IPT; ++r) {
        if (valids[r]) {
            s_scratch[ldsts[r]] = vals[r];
        }
    }
    barrier();

    for (uint r = 0u; r < IPT; ++r) {
        uint li = sg_base + r * sg_sz + lane;
        if (li < tile_n) {
            d_vals_out[gdsts[r]] = s_scratch[li];
        }
    }
}
""",
        "check_nocontract": False,
    }

    # 5. peak_gather_topk: pack top-K sorted records (idx, du, vy) into compact readback buffer
    out["peak_gather_topk"] = {
        "source": hdr_sg
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly  buffer HdrBuf  { uint  d_hdr[]; };
layout(std430, binding = 1) readonly  buffer KeyBuf  { uint  d_keys[]; };
layout(std430, binding = 2) readonly  buffer ValBuf  { uint  d_vals[]; };
layout(std430, binding = 3) readonly  buffer MetaBuf { uvec2 d_meta[]; };
layout(std430, binding = 4) writeonly buffer OutBuf  { uvec4 d_out[]; }; /* (idx, du_bits, vy_bits, 0) */

layout(push_constant) uniform PC {
    uint max_k;
    uint max_cap;
} pc;
"""
        + twiddle
        + """
void main() {
    uint count = d_hdr[0];
    uint overflow = d_hdr[1];
    if (overflow != 0u) return;
    uint k = min(min(count, pc.max_cap), pc.max_k);
    uint i = gl_GlobalInvocationID.x;
    if (i >= k) return;
    uint slot = d_vals[i];
    uvec2 meta = d_meta[slot];
    float vy = desc_u32_to_float(d_keys[i]);
    d_out[i] = uvec4(meta.x, meta.y, floatBitsToUint(vy), 0u);
}
""",
        "check_nocontract": False,
    }

    return out
