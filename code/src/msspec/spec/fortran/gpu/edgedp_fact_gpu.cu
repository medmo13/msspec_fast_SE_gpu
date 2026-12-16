#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <queue>
#include <utility>
#include <vector>

#include <cuComplex.h>
#include <cuda_runtime.h>

namespace {

constexpr int kRowTile = 6;
constexpr int kTileI = 8;
constexpr int kOutWarps = 8;
constexpr int kOutThreads = kOutWarps * 32;
constexpr int kTileL = 32;

// Bond-grouped outgoing GEMM tuning constants (exact arithmetic equivalence)
constexpr int kGroupThreads = 128; // 4 warps
constexpr int kGroupTileP = 32;    // max outgoing pairs per tile
constexpr int kGroupTileK = 16;    // K-tile loaded coalesced into sh_W
constexpr int kGroupLamBatch = 12; // 4 warps * 3 lambdas/thread

// J-block bond-shared incoming contraction tuning constants
constexpr int kJB = 16;
constexpr int kJGroups = 4;
constexpr int kJPerGroup = 4;
constexpr int kJBatchEntries = 32;
constexpr int kLamTileMax = 16;

// Angular detector projection tuning constants
constexpr int kProjThreads = 128;  // 4 warps per angle

constexpr int kInfBfsDist = 1000000;

int prefix_count(const std::vector<int>& p, int d, int fallback) {
    if (p.empty()) return fallback;
    if (d < 0) return 0;
    return (d < (int)p.size()) ? p[d] : p.back();
}

void compute_bfs_distances_sparse(
    int nl, int n_edges, int iatl_c,
    const int* h_in_off, const int* h_edge_src,
    std::vector<int>& dist) {
    dist.assign(nl, kInfBfsDist);
    if (nl <= 0 || n_edges <= 0 || iatl_c < 0 || iatl_c >= nl) return;

    std::vector<int> out_deg(nl, 0);
    for (int e = 0; e < n_edges; ++e) {
        const int s = h_edge_src[e];
        if (s >= 0 && s < nl) out_deg[s]++;
    }
    std::vector<int> out_off(nl + 1, 0);
    for (int i = 0; i < nl; ++i) {
        out_off[i + 1] = out_off[i] + out_deg[i];
    }
    std::vector<int> out_dst(out_off[nl]);
    std::vector<int> cursor = out_off;
    for (int j = 0; j < nl; ++j) {
        const int e_beg = h_in_off[j];
        const int e_end = h_in_off[j + 1];
        for (int e = e_beg; e < e_end; ++e) {
            const int s = h_edge_src[e];
            if (s >= 0 && s < nl) {
                out_dst[cursor[s]++] = j;
            }
        }
    }

    std::vector<int> q;
    q.reserve(nl);
    dist[iatl_c] = 0;
    q.push_back(iatl_c);
    for (size_t qh = 0; qh < q.size(); ++qh) {
        const int u = q[qh];
        const int nd = dist[u] + 1;
        for (int idx = out_off[u]; idx < out_off[u + 1]; ++idx) {
            const int v = out_dst[idx];
            if (dist[v] > nd) {
                dist[v] = nd;
                q.push_back(v);
            }
        }
    }
}

void compute_dijkstra_sparse(
    int nl, int n_edges, int iatl_c,
    const int* h_in_off, const int* h_edge_src, const int* h_edge_uout,
    const float* h_out_rr, const float* h_out_rho, int use_opt_depth,
    std::vector<float>& dist) {
    constexpr float kInfDist = 1.0e30f;
    dist.assign(nl, kInfDist);
    if (nl <= 0 || n_edges <= 0 || iatl_c < 0 || iatl_c >= nl) return;

    std::vector<int> out_deg(nl, 0);
    for (int e = 0; e < n_edges; ++e) {
        const int s = h_edge_src[e];
        if (s >= 0 && s < nl) out_deg[s]++;
    }
    std::vector<int> out_off(nl + 1, 0);
    for (int i = 0; i < nl; ++i) {
        out_off[i + 1] = out_off[i] + out_deg[i];
    }
    std::vector<int> out_dst(out_off[nl]);
    std::vector<float> out_w(out_off[nl]);
    std::vector<int> cursor = out_off;
    for (int j = 0; j < nl; ++j) {
        const int e_beg = h_in_off[j];
        const int e_end = h_in_off[j + 1];
        for (int e = e_beg; e < e_end; ++e) {
            const int s = h_edge_src[e];
            if (s >= 0 && s < nl) {
                const int uo = h_edge_uout[e];
                const float w = use_opt_depth
                    ? std::fmax(0.0f, h_out_rho[2 * (size_t)uo + 1])
                    : std::fmax(0.0f, h_out_rr[uo]);
                const int pos = cursor[s]++;
                out_dst[pos] = j;
                out_w[pos] = w;
            }
        }
    }

    using NodeDist = std::pair<float, int>;
    std::priority_queue<NodeDist, std::vector<NodeDist>, std::greater<NodeDist>> pq;
    dist[iatl_c] = 0.0f;
    pq.push({0.0f, iatl_c});
    while (!pq.empty()) {
        const float d = pq.top().first;
        const int u = pq.top().second;
        pq.pop();
        if (d > dist[u]) continue;
        for (int idx = out_off[u]; idx < out_off[u + 1]; ++idx) {
            const int v = out_dst[idx];
            const float nd = d + out_w[idx];
            if (nd < dist[v]) {
                dist[v] = nd;
                pq.push({nd, v});
            }
        }
    }
}

struct OutTile {
    int u;
    int start;
    int count;
};

struct JBlockDev {
    int enabled = 0;
    int num_blocks = 0;
    int num_entries = 0;
    int* d_jb_j = nullptr;         // [num_blocks * kJB]
    int* d_jb_in_off = nullptr;    // [num_blocks * kJB] (sparse CSR only)
    int2* d_jb_range = nullptr;    // [num_blocks]
    int* d_entry_u = nullptr;      // [num_entries]
    int16_t* d_entry_src = nullptr; // [num_entries * kJB]
};

struct GpuProjPool {
    char* d_arena = nullptr;
    size_t capacity = 0;
};

struct EdgeAtomTile {
    int j0 = 0;
    int j1 = 0;
    int e0 = 0;
    int e1 = 0;
};

struct GpuEdgeState {
    int active = 0;
    int is_sparse = 0;
    int stream_bonds = 0;
    int nr = 0;
    int nlam = 0;
    int km = 0;
    int lmxa = 0;
    int nl = 0;
    int nl_orig = 0;
    int n_edges = 0;
    int nui = 0;
    int nuo = 0;
    int nprot = 0;
    int iatl_c = -1;
    int ispher = 1;
    int pf_no = 1;
    int pf_ord_on = 0;
    int nl_m = 0;
    int no_st_m = 0;
    int n_mu_m = 0;
    int n_nu_m = 0;
    int use_grouped = 0;
    int low_vram_2buf = 0;
    int has_stepped = 0;
    int bfs_prune = 0;
    int max_kord = 0;
    int num_tiles = 0;
    int npairs = 0;
    int bond_tile_cap = 0;
    int n_emit_act = 0;
    float thr = 0.0f;
    float phr = 0.0f;

    std::vector<int> out_tile_prefix;
    std::vector<int> in_jb_prefix;
    std::vector<int> out_jb_prefix;
    std::vector<int> new_to_old;
    std::vector<EdgeAtomTile> stream_atom_tiles;

    char* d_arena = nullptr;
    size_t arena_bytes = 0;

    cuFloatComplex* d_finu = nullptr;
    cuFloatComplex* d_foutu = nullptr;
    cuFloatComplex* d_mflush = nullptr;
    cuFloatComplex* d_bond_tile = nullptr;
    int* d_tile_u = nullptr;
    int* d_emit_tile_pos = nullptr;
    cuFloatComplex* d_dk = nullptr;
    cuFloatComplex* d_tlk = nullptr;
    cuFloatComplex* d_s1 = nullptr;
    cuFloatComplex* d_sold = nullptr;
    cuFloatComplex* d_snew = nullptr;
    cuFloatComplex* d_q = nullptr;
    cuFloatComplex* d_tau_acc = nullptr;
    cuFloatComplex* d_w = nullptr;
    int* d_idi = nullptr;
    int* d_ido = nullptr;
    int* d_ido_T = nullptr;
    int* d_aty = nullptr;

    // Sparse CSR graph descriptors
    int* d_in_off = nullptr;
    int* d_edge_src = nullptr;
    int* d_edge_uin = nullptr;
    int* d_edge_uout = nullptr;
    int* d_emit_uin = nullptr;

    // Compact build-on-GPU descriptors & shared tables
    float* d_in_th = nullptr;
    float* d_in_ph = nullptr;
    cuFloatComplex* d_in_rho = nullptr;
    float* d_in_rr = nullptr;
    int* d_in_lmj = nullptr;
    int* d_in_nob = nullptr;

    float* d_out_th = nullptr;
    float* d_out_ph = nullptr;
    cuFloatComplex* d_out_rho = nullptr;
    float* d_out_rr = nullptr;
    int* d_out_lmj = nullptr;
    int* d_out_nob = nullptr;

    float* d_cf = nullptr;
    float* d_expr = nullptr;
    float* d_expf = nullptr;
    int* d_lbd = nullptr;

    // Bond-grouped outgoing tiling metadata
    int2* d_pair_jl = nullptr;
    OutTile* d_out_tiles = nullptr;

    // J-block incoming / flush schedules
    JBlockDev in_jb;
    JBlockDev out_jb;
};

GpuEdgeState g_st;
GpuProjPool g_proj_pool;

size_t align256(size_t n) {
    return (n + 255ULL) & ~255ULL;
}

void cleanup_proj_pool() {
    if (g_proj_pool.d_arena != nullptr) {
        cudaFree(g_proj_pool.d_arena);
        g_proj_pool.d_arena = nullptr;
    }
    g_proj_pool.capacity = 0;
}

void cleanup_device() {
    if (g_st.d_arena != nullptr) {
        cudaFree(g_st.d_arena);
        g_st.d_arena = nullptr;
    }
    g_st.arena_bytes = 0;

    g_st.d_finu = nullptr;
    g_st.d_foutu = nullptr;
    g_st.d_mflush = nullptr;
    g_st.d_bond_tile = nullptr;
    g_st.d_tile_u = nullptr;
    g_st.d_emit_tile_pos = nullptr;
    g_st.d_dk = nullptr;
    g_st.d_tlk = nullptr;
    g_st.d_s1 = nullptr;
    g_st.d_sold = nullptr;
    g_st.d_snew = nullptr;
    g_st.d_q = nullptr;
    g_st.d_tau_acc = nullptr;
    g_st.d_w = nullptr;
    g_st.d_idi = nullptr;
    g_st.d_ido = nullptr;
    g_st.d_ido_T = nullptr;
    g_st.d_aty = nullptr;
    g_st.d_in_off = nullptr;
    g_st.d_edge_src = nullptr;
    g_st.d_edge_uin = nullptr;
    g_st.d_edge_uout = nullptr;
    g_st.d_emit_uin = nullptr;

    g_st.d_in_th = nullptr;
    g_st.d_in_ph = nullptr;
    g_st.d_in_rho = nullptr;
    g_st.d_in_rr = nullptr;
    g_st.d_in_lmj = nullptr;
    g_st.d_in_nob = nullptr;

    g_st.d_out_th = nullptr;
    g_st.d_out_ph = nullptr;
    g_st.d_out_rho = nullptr;
    g_st.d_out_rr = nullptr;
    g_st.d_out_lmj = nullptr;
    g_st.d_out_nob = nullptr;

    g_st.d_cf = nullptr;
    g_st.d_expr = nullptr;
    g_st.d_expf = nullptr;
    g_st.d_lbd = nullptr;

    g_st.d_pair_jl = nullptr;
    g_st.d_out_tiles = nullptr;

    g_st.in_jb = JBlockDev{};
    g_st.out_jb = JBlockDev{};

    g_st.active = 0;
    g_st.is_sparse = 0;
    g_st.stream_bonds = 0;
    g_st.nl_orig = 0;
    g_st.n_edges = 0;
    g_st.use_grouped = 0;
    g_st.low_vram_2buf = 0;
    g_st.has_stepped = 0;
    g_st.bfs_prune = 0;
    g_st.max_kord = 0;
    g_st.num_tiles = 0;
    g_st.npairs = 0;
    g_st.bond_tile_cap = 0;
    g_st.n_emit_act = 0;
    g_st.out_tile_prefix.clear();
    g_st.in_jb_prefix.clear();
    g_st.out_jb_prefix.clear();
    g_st.new_to_old.clear();
    g_st.stream_atom_tiles.clear();
}

bool check_cuda(cudaError_t err, const char* what) {
    if (err == cudaSuccess) return true;
    std::fprintf(stderr, "EDGEDP GPU error (%s): %s\n", what, cudaGetErrorString(err));
    return false;
}

static int copy_w_to_host_uncompact(const cuFloatComplex* d_buf, float* h_out, const char* tag) {
    const size_t atom_elems = (size_t)g_st.nr * g_st.km;
    const size_t atom_bytes = atom_elems * sizeof(cuFloatComplex);
    if (!g_st.is_sparse || g_st.nl == g_st.nl_orig || g_st.new_to_old.empty()) {
        return check_cuda(cudaMemcpy(h_out, d_buf, (size_t)g_st.nl * atom_bytes, cudaMemcpyDeviceToHost), tag);
    }
    const size_t compact_elems = (size_t)g_st.nl * atom_elems;
    std::vector<cuFloatComplex> tmp(compact_elems);
    if (compact_elems > 0 &&
        !check_cuda(cudaMemcpy(tmp.data(), d_buf, compact_elems * sizeof(cuFloatComplex), cudaMemcpyDeviceToHost), tag)) {
        return 0;
    }
    std::memset(h_out, 0, (size_t)g_st.nl_orig * atom_bytes);
    for (int a = 0; a < g_st.nl; ++a) {
        const int orig_u = g_st.new_to_old[a];
        std::memcpy(
            h_out + (size_t)orig_u * atom_elems * 2,
            tmp.data() + (size_t)a * atom_elems,
            atom_bytes);
    }
    return 1;
}

__device__ __forceinline__ cuFloatComplex fmul(cuFloatComplex a, cuFloatComplex b) {
    return make_cuFloatComplex(fmaf(a.x, b.x, -a.y * b.y), fmaf(a.x, b.y, a.y * b.x));
}
__device__ __forceinline__ cuFloatComplex fadd(cuFloatComplex a, cuFloatComplex b) {
    return make_cuFloatComplex(a.x + b.x, a.y + b.y);
}
__device__ __forceinline__ cuFloatComplex fscale(cuFloatComplex a, float s) {
    return make_cuFloatComplex(a.x * s, a.y * s);
}
__device__ __forceinline__ cuFloatComplex fexp_i_rho(float rx, float ry) {
    const float amp = expf(-ry);
    float s, c;
    sincosf(rx, &s, &c);
    return make_cuFloatComplex(amp * c, amp * s);
}
__device__ __forceinline__ cuFloatComplex fexp_i_real(float phi) {
    float s, c;
    sincosf(phi, &s, &c);
    return make_cuFloatComplex(c, s);
}

__device__ __forceinline__ cuDoubleComplex dscale(cuDoubleComplex a, double s) {
    return make_cuDoubleComplex(a.x * s, a.y * s);
}

__device__ __forceinline__ double dev_arcsin_d(cuDoubleComplex u, double cst) {
    const double mag = hypot(u.x, u.y);
    if (mag < 0.0001) {
        if (cst > 0.0) return 0.0;
        if (cst < 0.0) return (double)3.141593f;
        return 0.0;
    }
    return atan2(u.y, u.x);
}

// Exact port of common_sub/euler.f with IROT = 1 (EPS = +1) in FP64
__device__ __forceinline__ void dev_euler_irot1_d(
    double th1, double ph1, double th2, double ph2,
    double& ralpha, double& rbeta, double& rgamma) {
    const double dphi = ph2 - ph1;
    double s1, c1, s2, c2, sd, cd;
    sincos(th1, &s1, &c1);
    sincos(th2, &s2, &c2);
    sincos(dphi, &sd, &cd);

    const double a1 = s1 * c2;
    const double a2 = c1 * s2;
    const double a3 = c1 * c2;
    const double a4 = s1 * s2;

    cuDoubleComplex u1 = make_cuDoubleComplex(a1 - a2 * cd, -s2 * sd);
    cuDoubleComplex u2 = make_cuDoubleComplex(a1 * cd - a2, s1 * sd);
    double u3 = a3 + a4 * cd;
    if (u3 > 1.0) u3 = 1.0;
    if (u3 < -1.0) u3 = -1.0;
    rbeta = acos(u3);
    const double sb = sin(rbeta);
    if (fabs(sb) > 0.0001) {
        const double inv_sb = 1.0 / sb;
        u1 = dscale(u1, inv_sb);
        u2 = dscale(u2, inv_sb);
        ralpha = dev_arcsin_d(u1, u3);
        rgamma = dev_arcsin_d(u2, u3);
    } else {
        ralpha = 0.0;
        if (fabs(u3 - 1.0) < 0.0001) {
            rgamma = 0.0;
        } else {
            rgamma = (double)3.141593f;
        }
    }
}

__device__ __forceinline__ float cf_at(
    const float* __restrict__ d_cf, int cfd, int l, int m, int m2) {
    return d_cf[((size_t)m2 * cfd + m) * cfd + l];
}

__device__ __forceinline__ float expr_at(
    const float* __restrict__ d_expr, int cfd, int m, int l) {
    return d_expr[(size_t)l * cfd + m];
}

__device__ __forceinline__ float expf_at(
    const float* __restrict__ d_expf, int cfd, int am, int l) {
    return d_expf[(size_t)l * cfd + am];
}

__device__ __forceinline__ float expf2_at(
    const float* __restrict__ d_expf2, int cfd, int l_idx, int m_idx) {
    return d_expf2[(size_t)m_idx * cfd + l_idx];
}

__device__ __forceinline__ int lbd_at(
    const int* __restrict__ d_lbd, int n_mu_m, int w_mu, int mu, int nu) {
    return d_lbd[(size_t)nu * w_mu + (mu + n_mu_m)] - 1;
}

// Warp-collaborative Hankel polynomial recurrence (common_sub/polhan.f) in FP32
__device__ void dev_polhan_warp_f(
    int ispher, int nh, int nc, float rx, float ry,
    cuFloatComplex* sh_H, int h_stride) {
    const int lane = threadIdx.x & 31;
    if (lane == 0) {
        const cuFloatComplex onec = make_cuFloatComplex(1.0f, 0.0f);
        if (ispher >= 1) {
            const float denom = rx * rx + ry * ry;
            const cuFloatComplex z = make_cuFloatComplex(-ry / denom, -rx / denom);
            sh_H[0] = onec;
            if (nc >= 1) {
                sh_H[1] = make_cuFloatComplex(1.0f - z.x, -z.y);
            }
            for (int L = 2; L <= nc; ++L) {
                const float f = float(2 * L - 1);
                const cuFloatComplex zh = fmul(z, sh_H[L - 1]);
                sh_H[L] = make_cuFloatComplex(fmaf(-f, zh.x, sh_H[L - 2].x),
                                              fmaf(-f, zh.y, sh_H[L - 2].y));
            }
            if (nh >= 1) {
                const int mmax = (nh < nc) ? nh : nc;
                for (int M = 1; M <= mmax; ++M) {
                    const float fm = float(2 * M - 1);
                    const cuFloatComplex prev_mm = sh_H[(M - 1) * h_stride + (M - 1)];
                    const cuFloatComplex zp = fmul(z, prev_mm);
                    const cuFloatComplex hmm = make_cuFloatComplex(-fm * zp.x, -fm * zp.y);
                    sh_H[M * h_stride + M] = hmm;
                    if (M + 1 <= nc) {
                        const cuFloatComplex fac = make_cuFloatComplex(
                            1.0f - float(M + 1) * z.x, -float(M + 1) * z.y);
                        sh_H[M * h_stride + (M + 1)] = fscale(fmul(hmm, fac), float(2 * M + 1));
                    }
                    for (int L = M + 2; L <= nc; ++L) {
                        const float f = float(2 * L - 1);
                        const cuFloatComplex sum_hl = fadd(
                            sh_H[M * h_stride + (L - 1)],
                            sh_H[(M - 1) * h_stride + (L - 1)]);
                        const cuFloatComplex zsum = fmul(z, sum_hl);
                        const cuFloatComplex hm2 = sh_H[M * h_stride + (L - 2)];
                        sh_H[M * h_stride + L] = make_cuFloatComplex(
                            fmaf(-f, zsum.x, hm2.x), fmaf(-f, zsum.y, hm2.y));
                    }
                }
            }
        } else {
            for (int M = 0; M <= nh; ++M) {
                for (int L = M; L <= nc; ++L) {
                    sh_H[M * h_stride + L] = onec;
                }
            }
        }
    }
    __syncwarp();
}

// Advance rolling 3-plane DJMN matrix (common_sub/djmn.f) in FP32
__device__ void dev_djmn_step_warp_f(
    int L, float c, float s, float cc, float prodl, float coef, float c1,
    int dim_m, int plane_sz, int lmxa, int cfd,
    const float* __restrict__ d_cf,
    const float* __restrict__ d_expr,
    float* sh_R, float* sh_prodm) {
    const int lane = threadIdx.x & 31;
    const int r_off_cur = (L % 3) * plane_sz;
    const int r_off_l1 = ((L + 2) % 3) * plane_sz;
    const int r_off_l2 = ((L + 1) % 3) * plane_sz;
    float* R_cur = sh_R + r_off_cur;
    const float* R_l1 = sh_R + r_off_l1;
    const float* R_l2 = sh_R + r_off_l2;

    auto r_idx = [dim_m, lmxa](int m2, int m1) -> int {
        return (m2 + lmxa) * dim_m + (m1 + lmxa);
    };

    if (fabsf(s) < 0.001f) {
        const int eps0 = (c >= 0.0f) ? 1 : -1;
        const int w = 2 * L + 1;
        const int tot = w * w;
        for (int idx = lane; idx < tot; idx += 32) {
            const int m1 = (idx / w) - L;
            const int m2 = (idx % w) - L;
            float val = 0.0f;
            if (m1 == m2 * eps0) {
                if (eps0 == 1) {
                    val = 1.0f;
                } else {
                    val = (((L + m1) & 1) == 0) ? 1.0f : -1.0f;
                }
            }
            R_cur[r_idx(m2, m1)] = val;
        }
        __syncwarp();
        return;
    }

    if (L == 0) {
        if (lane == 0) R_cur[r_idx(0, 0)] = 1.0f;
        __syncwarp();
        return;
    }

    if (L == 1) {
        if (lane == 0) {
            const float s1 = s * 1.4142136f;
            R_cur[r_idx(-1, -1)] = c1;
            R_cur[r_idx( 0, -1)] = s1;
            R_cur[r_idx( 1, -1)] = 1.0f - c1;
            R_cur[r_idx(-1,  0)] = -s1;
            R_cur[r_idx( 0,  0)] = cc;
            R_cur[r_idx( 1,  0)] = s1;
            R_cur[r_idx(-1,  1)] = 1.0f - c1;
            R_cur[r_idx( 0,  1)] = -s1;
            R_cur[r_idx( 1,  1)] = c1;
        }
        __syncwarp();
        return;
    }

    const int L1 = L - 1;
    const float cl = (L & 1) ? -1.0f : 1.0f;
    const float cc_safe = (fabsf(cc) < 1.0e-6f) ? ((cc >= 0.0f) ? 1.0e-6f : -1.0e-6f) : cc;
    const float fll1 = cc_safe * float(L + L1);
    const float fll2 = 1.0f / (float(L * L1) * cc_safe);

    if (lane == 0) {
        sh_prodm[0] = 1.0f;
        for (int m = 1; m <= L; ++m) {
            sh_prodm[m] = sh_prodm[m - 1] * coef;
        }

        const float r1_0 = expr_at(d_expr, cfd, 0, L) * prodl;
        R_cur[r_idx(-L, 0)] = r1_0;
        R_cur[r_idx( L, 0)] = r1_0 * cl;
        R_cur[r_idx( 0,-L)] = r1_0 * cl;
        R_cur[r_idx( 0, L)] = r1_0;

        float cm2 = cl;
        for (int m2 = -L1; m2 <= -1; ++m2) {
            cm2 = -cm2;
            const float cf1 = cf_at(d_cf, cfd, L1, 0, -m2) / fll1;
            const float cf2 = fll1 / cf_at(d_cf, cfd, L, 0, -m2);
            float ra;
            if (-m2 < L1) {
                ra = cf2 * (R_l1[r_idx(m2, 0)] - R_l2[r_idx(m2, 0)] * cf1);
            } else {
                ra = cf2 * R_l1[r_idx(m2, 0)];
            }
            R_cur[r_idx( m2, 0)] = ra;
            R_cur[r_idx(-m2, 0)] = ra * cm2;
            R_cur[r_idx( 0, m2)] = ra * cm2;
            R_cur[r_idx( 0,-m2)] = ra;
        }
        R_cur[r_idx(0, 0)] =
            fll1 * R_l1[r_idx(0, 0)] / cf_at(d_cf, cfd, L, 0, 0) -
            R_l2[r_idx(0, 0)] * cf_at(d_cf, cfd, L1, 0, 0) / cf_at(d_cf, cfd, L, 0, 0);

        const float prodmL = sh_prodm[L];
        const float r1L = prodl * prodmL;
        const float r2L = prodl / prodmL;
        R_cur[r_idx(-L,  L)] = r1L;
        R_cur[r_idx( L, -L)] = r1L;
        R_cur[r_idx( L,  L)] = r2L;
        R_cur[r_idx(-L, -L)] = r2L;
    }
    __syncwarp();

    for (int M = 1 + lane; M <= L1; M += 32) {
        const float cm = ((L + M) & 1) ? -1.0f : 1.0f;
        const float prodm = sh_prodm[M];
        const float fllm = float(M) * fll2;

        const float r1_base = expr_at(d_expr, cfd, M, L) * prodl;
        const float r1 = r1_base * prodm;
        const float r2 = r1_base / prodm;

        R_cur[r_idx(-L,  M)] = r1;
        R_cur[r_idx(-L, -M)] = r2;
        R_cur[r_idx( L, -M)] = r1 * cm;
        R_cur[r_idx( M, -L)] = r1 * cm;
        R_cur[r_idx( L,  M)] = r2 * cm;
        R_cur[r_idx(-M, -L)] = r2 * cm;
        R_cur[r_idx(-M,  L)] = r1;
        R_cur[r_idx( M,  L)] = r2;

        float cm2 = cm;
        for (int m2 = -L1; m2 <= -M; ++m2) {
            cm2 = -cm2;
            const float d0 = float(m2) * fllm;
            const float cf1 = cf_at(d_cf, cfd, L1, M, -m2) / fll1;
            const float cf2 = fll1 / cf_at(d_cf, cfd, L, M, -m2);
            float ra, rb;
            if ((M < L1) && (-m2 < L1)) {
                ra = cf2 * ((1.0f - d0) * R_l1[r_idx(m2, M)] - R_l2[r_idx(m2, M)] * cf1);
                rb = cf2 * ((1.0f + d0) * R_l1[r_idx(m2, -M)] - R_l2[r_idx(m2, -M)] * cf1);
            } else {
                ra = cf2 * (1.0f - d0) * R_l1[r_idx(m2, M)];
                rb = cf2 * (1.0f + d0) * R_l1[r_idx(m2, -M)];
            }
            R_cur[r_idx( m2,  M)] = ra;
            R_cur[r_idx( m2, -M)] = rb;
            R_cur[r_idx(-m2, -M)] = ra * cm2;
            R_cur[r_idx(  M, m2)] = ra * cm2;
            R_cur[r_idx( -M, m2)] = rb * cm2;
            R_cur[r_idx(-m2,  M)] = rb * cm2;
            R_cur[r_idx( -M,-m2)] = ra;
            R_cur[r_idx(  M,-m2)] = rb;
        }
    }
    __syncwarp();
}

__device__ __forceinline__ cuFloatComplex dev_grot_elem_f(
    int p, int q, const float* R_cur, int dim_m, int lmxa,
    const cuFloatComplex* sh_ea, const cuFloatComplex* sh_ec) {
    const int ap = abs(p);
    const int aq = abs(q);
    const float sp = (ap & 1) ? -1.0f : 1.0f;
    const float sq = (aq & 1) ? -1.0f : 1.0f;
    auto at = [R_cur, dim_m, lmxa](int m2, int m1) -> float {
        return R_cur[(m2 + lmxa) * dim_m + (m1 + lmxa)];
    };
    float r;
    if (p >= 0 && q >= 0) {
        r = at(ap, aq) * sq;
    } else if (p < 0 && q < 0) {
        r = at(ap, aq) * sp;
    } else if (p < 0) {
        r = at(ap, -aq) * sp;
    } else if (p == 0) {
        r = at(0, aq);
    } else {
        r = at(ap, -aq) * sq;
    }
    return fscale(fmul(sh_ea[p + lmxa], sh_ec[q + lmxa]), r);
}

// Kernel 0a: Build FINU (mode=1) or FOUTU (mode=2) directly on GPU (1 warp per bond, FP32).
// When d_tile_u != nullptr, blockIdx.x indexes the tile and reads u = d_tile_u[blockIdx.x], writing slot blockIdx.x.
__global__ void kernel_build_bonds(
    int mode, int nu, int nlam, int km, int lmxa, int no_st_m, int ispher,
    float thr, float phr, int cfd, int n_mu_m, int w_mu,
    const float* __restrict__ d_th,
    const float* __restrict__ d_ph,
    const cuFloatComplex* __restrict__ d_rho,
    const float* __restrict__ d_rr,
    const int* __restrict__ d_lmj,
    const int* __restrict__ d_nob,
    const float* __restrict__ d_cf,
    const float* __restrict__ d_expr,
    const float* __restrict__ d_expf,
    const int* __restrict__ d_lbd,
    const int* __restrict__ d_tile_u,
    cuFloatComplex* __restrict__ d_fb) {
    const int out_slot = blockIdx.x;
    if (out_slot >= nu) return;
    const int u = (d_tile_u != nullptr) ? d_tile_u[out_slot] : out_slot;
    const int lane = threadIdx.x & 31;

    const int lmj = d_lmj[u];
    const int nob = d_nob[u];
    const float th = d_th[u];
    const float ph = d_ph[u];
    const cuFloatComplex rho_f = d_rho[u];
    const float rx = rho_f.x;
    const float ry = rho_f.y;
    const float rr = d_rr[u];

    const int dim_m = 2 * lmxa + 1;
    const int plane_sz = dim_m * dim_m;
    const int h_stride = lmxa + 1;
    const int nh = min(min(nob, no_st_m), lmj);

    extern __shared__ float smem_f[];
    float* sh_R = smem_f;                                     // [3 * plane_sz]
    float* sh_prodm = sh_R + 3 * plane_sz;                    // [lmxa + 1]
    const int n_floats = ((3 * plane_sz + (lmxa + 1)) + 1) & ~1;
    cuFloatComplex* sh_ea = reinterpret_cast<cuFloatComplex*>(smem_f + n_floats); // [dim_m]
    cuFloatComplex* sh_ec = sh_ea + dim_m;                    // [dim_m]
    cuFloatComplex* sh_H = sh_ec + dim_m;                     // [(no_st_m + 1) * h_stride]

    double A_d = 0.0, B_d = 0.0, C_d = 0.0;
    if (mode == 1) {
        dev_euler_irot1_d((double)thr, (double)phr, (double)th, (double)ph, A_d, B_d, C_d);
    } else {
        dev_euler_irot1_d((double)th, (double)ph, (double)thr, (double)phr, A_d, B_d, C_d);
    }
    const float A = (float)A_d, B = (float)B_d, C = (float)C_d;

    for (int p = -lmj + lane; p <= lmj; p += 32) {
        sh_ea[p + lmxa] = fexp_i_real(-float(p) * A);
        sh_ec[p + lmxa] = fexp_i_real(-float(p) * C);
    }
    __syncwarp();

    dev_polhan_warp_f(ispher, nh, lmj, rx, ry, sh_H, h_stride);

    cuFloatComplex fsc = make_cuFloatComplex(1.0f, 0.0f);
    if (mode == 2) {
        fsc = fscale(fexp_i_rho(rx, ry), 1.0f / rr);
    }

    float c, s;
    sincosf(B, &s, &c);
    c *= 0.5f;
    s *= 0.5f;
    const float cc = c + c;
    const float c1 = 0.5f + c;
    const float coef = (fabsf(c1) > 1.0e-7f) ? (-s / c1) : 0.0f;
    float prodl = -s;

    cuFloatComplex* fb_u = d_fb + ((size_t)out_slot * nlam) * km;

    for (int L = 0; L <= lmj; ++L) {
        if (L >= 2) prodl = -prodl * s;
        dev_djmn_step_warp_f(L, c, s, cc, prodl, coef, c1, dim_m, plane_sz, lmxa, cfd,
                             d_cf, d_expr, sh_R, sh_prodm);
        const float* R_cur = sh_R + (L % 3) * plane_sz;

        for (int nu_i = 0; nu_i <= nob / 2; ++nu_i) {
            const int max_mu = nob - 2 * nu_i;
            for (int mu_i = -max_mu; mu_i <= max_mu; ++mu_i) {
                const int lmin = (mode == 1) ? max(nu_i, abs(mu_i)) : (abs(mu_i) + nu_i);
                if (L < lmin) continue;
                const int lam = lbd_at(d_lbd, n_mu_m, w_mu, mu_i, nu_i);
                const float exp_f = expf_at(d_expf, cfd, abs(mu_i), L);

                if (mode == 1) {
                    const cuFloatComplex h_scale = fscale(sh_H[nu_i * h_stride + L], exp_f);
                    for (int m = -L + lane; m <= L; m += 32) {
                        const int k = L * L + L + m;
                        const cuFloatComplex g = dev_grot_elem_f(m, mu_i, R_cur, dim_m, lmxa, sh_ea, sh_ec);
                        fb_u[(size_t)lam * km + k] = fmul(h_scale, g);
                    }
                } else {
                    const int h_row = abs(mu_i) + nu_i;
                    const cuFloatComplex h_scale = fmul(fscale(sh_H[h_row * h_stride + L], 1.0f / exp_f), fsc);
                    for (int m = -L + lane; m <= L; m += 32) {
                        const int k = L * L + L + m;
                        const float wm = (abs(m) & 1) ? -1.0f : 1.0f;
                        const cuFloatComplex g = dev_grot_elem_f(mu_i, m, R_cur, dim_m, lmxa, sh_ea, sh_ec);
                        fb_u[(size_t)lam * km + k] = fscale(fmul(h_scale, g), wm);
                    }
                }
            }
        }
    }
}

// Kernel 0b: Build universal detector flush table d_mflush[slot][lam][k] up to global lmxa (FP32)
__global__ void kernel_build_mflush(
    int nuo, int nlam, int km, int lmxa, int no_st_m, int ispher, int pf_no,
    int cfd, int n_mu_m, int w_mu,
    const float* __restrict__ d_th,
    const float* __restrict__ d_ph,
    const cuFloatComplex* __restrict__ d_rho,
    const float* __restrict__ d_cf,
    const float* __restrict__ d_expr,
    const float* __restrict__ d_expf,
    const int* __restrict__ d_lbd,
    const int* __restrict__ d_tile_u,
    cuFloatComplex* __restrict__ d_mflush) {
    const int out_slot = blockIdx.x;
    if (out_slot >= nuo) return;
    const int u = (d_tile_u != nullptr) ? d_tile_u[out_slot] : out_slot;
    const int lane = threadIdx.x & 31;

    constexpr float kPi = 3.141593f;
    const float th = d_th[u];
    const float ph = d_ph[u];
    const cuFloatComplex rho_f = d_rho[u];

    const int dim_m = 2 * lmxa + 1;
    const int plane_sz = dim_m * dim_m;
    const int h_stride = lmxa + 1;
    const int nh = min(min(pf_no, no_st_m), lmxa);

    extern __shared__ float smem_f[];
    float* sh_R = smem_f;
    float* sh_prodm = sh_R + 3 * plane_sz;
    const int n_floats = ((3 * plane_sz + (lmxa + 1)) + 1) & ~1;
    cuFloatComplex* sh_ej = reinterpret_cast<cuFloatComplex*>(smem_f + n_floats);
    cuFloatComplex* sh_H = sh_ej + dim_m;

    for (int mjs = -lmxa + lane; mjs <= lmxa; mjs += 32) {
        sh_ej[mjs + lmxa] = fexp_i_real(-float(mjs) * (ph - kPi));
    }
    __syncwarp();

    dev_polhan_warp_f(ispher, nh, lmxa, rho_f.x, rho_f.y, sh_H, h_stride);

    float c, s;
    sincosf(-th, &s, &c);
    c *= 0.5f;
    s *= 0.5f;
    const float cc = c + c;
    const float c1 = 0.5f + c;
    const float coef = (fabsf(c1) > 1.0e-7f) ? (-s / c1) : 0.0f;
    float prodl = -s;

    cuFloatComplex* mf_u = d_mflush + ((size_t)out_slot * nlam) * km;

    for (int L = 0; L <= lmxa; ++L) {
        if (L >= 2) prodl = -prodl * s;
        dev_djmn_step_warp_f(L, c, s, cc, prodl, coef, c1, dim_m, plane_sz, lmxa, cfd,
                             d_cf, d_expr, sh_R, sh_prodm);
        const float* R_cur = sh_R + (L % 3) * plane_sz;
        const float sq2l1 = sqrtf(float(2 * L + 1));

        for (int nuj = 0; nuj <= min(L, pf_no / 2); ++nuj) {
            const int max_mu = min(L, pf_no - 2 * nuj);
            for (int muj = -max_mu; muj <= max_mu; ++muj) {
                const int lam = lbd_at(d_lbd, n_mu_m, w_mu, muj, nuj);
                const float r_pref = sq2l1 * expf_at(d_expf, cfd, abs(muj), L);
                const cuFloatComplex h_val = sh_H[nuj * h_stride + L];
                for (int mjs = -L + lane; mjs <= L; mjs += 32) {
                    const int k = L * L + L + mjs;
                    const float rlmij = r_pref * R_cur[(muj + lmxa) * dim_m + (mjs + lmxa)];
                    mf_u[(size_t)lam * km + k] = fscale(fmul(sh_ej[mjs + lmxa], h_val), rlmij);
                }
            }
        }
    }
}

__global__ void kernel_transpose_int(int n, const int* __restrict__ d_in, int* __restrict__ d_out) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int total = n * n;
    if (idx < total) {
        const int r = idx / n;
        const int c = idx - r * n;
        d_out[(size_t)c * n + r] = d_in[idx];
    }
}

// Kernel 1a (kord == 2): only i == iatl_c is nonzero in S_old, read from compact d_s1.
__global__ void kernel_incoming_order2(
    int nr, int nlam, int km, int nl, int iatl_c,
    const cuFloatComplex* __restrict__ d_s1,
    const cuFloatComplex* __restrict__ d_finu,
    const cuFloatComplex* __restrict__ d_dk,
    const int* __restrict__ d_idi,
    const int* __restrict__ d_aty,
    cuFloatComplex* __restrict__ d_w) {
    extern __shared__ cuFloatComplex sh_s1[];

    const int j = blockIdx.x;
    const int k = blockIdx.y * blockDim.x + threadIdx.x;
    const int r0 = blockIdx.z * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;
    const int bdim = blockDim.x;

    const int u = (iatl_c >= 0 && j != iatl_c) ? __ldg(&d_idi[(size_t)j * nl + iatl_c]) : -1;

    if (u >= 0) {
        const size_t base_s1 = ((size_t)j * nlam) * nr + r0;
        const int total = nlam * kRowTile;
        for (int idx = tid; idx < total; idx += bdim) {
            const int lam = idx / kRowTile;
            const int rl = idx - lam * kRowTile;
            cuFloatComplex val = make_cuFloatComplex(0.0f, 0.0f);
            if (rl < r_len) {
                val = __ldg(&d_s1[base_s1 + (size_t)lam * nr + rl]);
            }
            sh_s1[idx] = val;
        }
    }
    __syncthreads();

    if (k >= km) return;

    if (u < 0) {
        const cuFloatComplex zero = make_cuFloatComplex(0.0f, 0.0f);
        for (int rl = 0; rl < r_len; ++rl) {
            d_w[((size_t)j * nr + (r0 + rl)) * km + k] = zero;
        }
        return;
    }

    float acc_re[kRowTile] = {0.0f};
    float acc_im[kRowTile] = {0.0f};
    const cuFloatComplex* fptr = d_finu + ((size_t)u * nlam) * km + k;

    for (int lam = 0; lam < nlam; ++lam) {
        const cuFloatComplex f = __ldg(&fptr[(size_t)lam * km]);
        const cuFloatComplex* srow = sh_s1 + lam * kRowTile;
#pragma unroll
        for (int rl = 0; rl < kRowTile; ++rl) {
            const cuFloatComplex s = srow[rl];
            acc_re[rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[rl]));
            acc_im[rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[rl]));
        }
    }

    const int jt = __ldg(&d_aty[j]);
    const cuFloatComplex d = __ldg(&d_dk[(size_t)jt * km + k]);
    for (int rl = 0; rl < r_len; ++rl) {
        const float wr = fmaf(acc_re[rl], d.x, -acc_im[rl] * d.y);
        const float wi = fmaf(acc_re[rl], d.y,  acc_im[rl] * d.x);
        d_w[((size_t)j * nr + (r0 + rl)) * km + k] = make_cuFloatComplex(wr, wi);
    }
}

// Kernel 1b (general kord >= 3 & flush): tiles kTileI incoming atoms i in shared memory.
// d_sold layout: [j][i][lam][r]. Single block along k for km <= 384 -> reads d_sold once!
__global__ void kernel_incoming_scale(
    int nr, int nlam, int km, int nl,
    const cuFloatComplex* __restrict__ d_sold,
    const cuFloatComplex* __restrict__ d_finu,
    const cuFloatComplex* __restrict__ d_dk,
    const int* __restrict__ d_idi,
    const int* __restrict__ d_aty,
    cuFloatComplex* __restrict__ d_w) {
    extern __shared__ cuFloatComplex sh_mem[];
    cuFloatComplex* sh_S = sh_mem; // [kTileI * nlam * kRowTile]

    const int j = blockIdx.x;
    const int k = blockIdx.y * blockDim.x + threadIdx.x;
    const int r0 = blockIdx.z * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;
    const int bdim = blockDim.x;

    float acc_re[kRowTile] = {0.0f};
    float acc_im[kRowTile] = {0.0f};
    const int tile_elems = kTileI * nlam * kRowTile;
    const int per_i_elems = nlam * kRowTile;

    __shared__ int sh_u[kTileI];

    for (int i0 = 0; i0 < nl; i0 += kTileI) {
        if (tid < kTileI) {
            const int i = i0 + tid;
            sh_u[tid] = (i < nl && i != j) ? d_idi[(size_t)j * nl + i] : -1;
        }
        __syncthreads();

        for (int idx = tid; idx < tile_elems; idx += bdim) {
            const int t = idx / per_i_elems;
            const int rem = idx - t * per_i_elems;
            const int lam = rem / kRowTile;
            const int rl = rem - lam * kRowTile;
            cuFloatComplex val = make_cuFloatComplex(0.0f, 0.0f);
            if (sh_u[t] >= 0 && rl < r_len) {
                const int i = i0 + t;
                const size_t off = ((((size_t)j * nl + i) * nlam + lam) * nr) + (r0 + rl);
                val = d_sold[off];
            }
            sh_S[idx] = val;
        }
        __syncthreads();

        if (k < km) {
            for (int t = 0; t < kTileI; ++t) {
                const int u = sh_u[t];
                if (u < 0) continue;
                const cuFloatComplex* fptr = d_finu + ((size_t)u * nlam) * km + k;
                const cuFloatComplex* s_t = sh_S + t * per_i_elems;
                for (int lam = 0; lam < nlam; ++lam) {
                    const cuFloatComplex f = __ldg(&fptr[(size_t)lam * km]);
                    const cuFloatComplex* srow = s_t + lam * kRowTile;
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        const cuFloatComplex s = srow[rl];
                        acc_re[rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[rl]));
                        acc_im[rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[rl]));
                    }
                }
            }
        }
        __syncthreads();
    }

    if (k >= km) return;

    const int jt = d_aty[j];
    const cuFloatComplex d = d_dk[(size_t)jt * km + k];
    for (int rl = 0; rl < r_len; ++rl) {
        const float wr = fmaf(acc_re[rl], d.x, -acc_im[rl] * d.y);
        const float wi = fmaf(acc_re[rl], d.y,  acc_im[rl] * d.x);
        d_w[((size_t)j * nr + (r0 + rl)) * km + k] = make_cuFloatComplex(wr, wi);
    }
}

// Kernel 1c (crystal/slab J-block bond-shared incoming contraction for kord >= 3 & flush).
// Each thread block exclusively owns a disjoint block of <= kJB target atoms (zero atomics).
// Loads d_factor[u] into shared memory once per (j_block, u) across all target atoms in the block.
template <int kTileK, int kInRowTile>
__global__ __launch_bounds__(kJGroups * kTileK, 1)
void kernel_incoming_jblock(
    int nr, int nlam, int km, int nl, int lam_tile,
    const cuFloatComplex* __restrict__ d_src,
    const cuFloatComplex* __restrict__ d_factor,
    const cuFloatComplex* __restrict__ d_scale,
    const int* __restrict__ d_aty,
    const int* __restrict__ d_jb_j,
    const int2* __restrict__ d_jb_range,
    const int* __restrict__ d_entry_u,
    const int16_t* __restrict__ d_entry_src,
    cuFloatComplex* __restrict__ d_dst) {
    extern __shared__ cuFloatComplex smem_jb[];
    cuFloatComplex* sh_F = smem_jb; // [lam_tile * kTileK]
    cuFloatComplex* sh_S = sh_F + lam_tile * kTileK; // [kJB * lam_tile * kInRowTile]
    int* sh_int = reinterpret_cast<int*>(sh_S + kJB * lam_tile * kInRowTile);
    int* sh_j = sh_int;                               // [kJB]
    int* sh_u_batch = sh_j + kJB;                     // [kJBatchEntries]
    int16_t* sh_src_batch = reinterpret_cast<int16_t*>(sh_u_batch + kJBatchEntries); // [kJBatchEntries * kJB]

    constexpr int n_threads = kJGroups * kTileK;
    const int tid = threadIdx.x;
    const int jb = blockIdx.x;

    if (tid < kJB) {
        sh_j[tid] = __ldg(&d_jb_j[jb * kJB + tid]);
    }
    const int e_start = __ldg(&d_jb_range[jb].x);
    const int e_end = __ldg(&d_jb_range[jb].y);
    __syncthreads();

    float acc_re[kJPerGroup][kInRowTile];
    float acc_im[kJPerGroup][kInRowTile];
#pragma unroll
    for (int pg = 0; pg < kJPerGroup; ++pg) {
#pragma unroll
        for (int rl = 0; rl < kInRowTile; ++rl) {
            acc_re[pg][rl] = 0.0f;
            acc_im[pg][rl] = 0.0f;
        }
    }

    const int j_group = tid / kTileK;
    const int k_local = tid - j_group * kTileK;
    const int r0 = blockIdx.z * kInRowTile;
    const int r_len = min(kInRowTile, nr - r0);
    const int k = blockIdx.y * kTileK + k_local;

    for (int e = e_start; e < e_end; ++e) {
        const int eb = (e - e_start) & (kJBatchEntries - 1);
        if (eb == 0) {
            const int batch_cnt = min(kJBatchEntries, e_end - e);
            if (tid < batch_cnt) {
                sh_u_batch[tid] = __ldg(&d_entry_u[e + tid]);
            }
            const int src_elems = batch_cnt * kJB;
            for (int idx = tid; idx < src_elems; idx += n_threads) {
                sh_src_batch[idx] = __ldg(&d_entry_src[(size_t)e * kJB + idx]);
            }
            __syncthreads();
        }

        const int u = sh_u_batch[eb];
        const int p_base = j_group * kJPerGroup;
        const int16_t* src_row = sh_src_batch + eb * kJB;

        for (int lam0 = 0; lam0 < nlam; lam0 += lam_tile) {
            const int lam_cnt = min(lam_tile, nlam - lam0);

            if (k < km) {
                const cuFloatComplex* f_u = d_factor + ((size_t)u * nlam + lam0) * km + k;
                for (int ll = j_group; ll < lam_cnt; ll += kJGroups) {
                    sh_F[ll * kTileK + k_local] = __ldg(&f_u[(size_t)ll * km]);
                }
            }

            const int warp_id = tid >> 5;
            if (warp_id < kJB) {
                const int jp = sh_j[warp_id];
                const int si = (int)src_row[warp_id];
                if (jp >= 0 && si >= 0) {
                    const cuFloatComplex* s_ptr =
                        d_src + ((((size_t)jp * nl + si) * nlam + lam0) * nr + r0);
                    const int s_total = lam_cnt * kInRowTile;
                    const int lane = tid & 31;
                    for (int idx = lane; idx < s_total; idx += 32) {
                        const int ll = idx / kInRowTile;
                        const int rl = idx - ll * kInRowTile;
                        cuFloatComplex sv = make_cuFloatComplex(0.0f, 0.0f);
                        if (rl < r_len) {
                            sv = __ldg(&s_ptr[(size_t)ll * nr + rl]);
                        }
                        sh_S[(warp_id * lam_tile + ll) * kInRowTile + rl] = sv;
                    }
                }
            }
            __syncthreads();

            if (k < km) {
                const int s0 = (int)src_row[p_base + 0];
                const int s1 = (int)src_row[p_base + 1];
                const int s2 = (int)src_row[p_base + 2];
                const int s3 = (int)src_row[p_base + 3];
                if (s0 >= 0 || s1 >= 0 || s2 >= 0 || s3 >= 0) {
                    const int grp_s_off = p_base * lam_tile * kInRowTile;
                    for (int ll = 0; ll < lam_cnt; ++ll) {
                        const cuFloatComplex f = sh_F[ll * kTileK + k_local];
                        const int loff = grp_s_off + ll * kInRowTile;
                        if (s0 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[0][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[0][rl]));
                                acc_im[0][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[0][rl]));
                            }
                        }
                        if (s1 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 1 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[1][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[1][rl]));
                                acc_im[1][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[1][rl]));
                            }
                        }
                        if (s2 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 2 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[2][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[2][rl]));
                                acc_im[2][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[2][rl]));
                            }
                        }
                        if (s3 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 3 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[3][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[3][rl]));
                                acc_im[3][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[3][rl]));
                            }
                        }
                    }
                }
            }
            __syncthreads();
        }
    }

    if (k < km) {
        const int p_base = j_group * kJPerGroup;
#pragma unroll
        for (int pg = 0; pg < kJPerGroup; ++pg) {
            const int jp = sh_j[p_base + pg];
            if (jp >= 0) {
                const int jt = __ldg(&d_aty[jp]);
                const cuFloatComplex d = __ldg(&d_scale[(size_t)jt * km + k]);
                cuFloatComplex* dst_base = d_dst + ((size_t)jp * nr + r0) * km + k;
#pragma unroll
                for (int rl = 0; rl < kInRowTile; ++rl) {
                    if (rl < r_len) {
                        const float wr = fmaf(acc_re[pg][rl], d.x, -acc_im[pg][rl] * d.y);
                        const float wi = fmaf(acc_re[pg][rl], d.y,  acc_im[pg][rl] * d.x);
                        dst_base[(size_t)rl * km] = make_cuFloatComplex(wr, wi);
                    }
                }
            }
        }
    }
}

__global__ void kernel_accum_tau(
    size_t n_elems, int init_acc, float wren_re, float wren_im,
    const cuFloatComplex* __restrict__ d_src,
    cuFloatComplex* __restrict__ d_acc) {
    const size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < n_elems) {
        const cuFloatComplex v = d_src[idx];
        if (init_acc) {
            d_acc[idx] = make_cuFloatComplex(
                fmaf(wren_re, v.x, -wren_im * v.y),
                fmaf(wren_re, v.y,  wren_im * v.x));
        } else {
            cuFloatComplex a = d_acc[idx];
            a.x = fmaf(wren_re, v.x, fmaf(-wren_im, v.y, a.x));
            a.y = fmaf(wren_re, v.y, fmaf( wren_im, v.x, a.y));
            d_acc[idx] = a;
        }
    }
}

// Kernel 2a: Unique-bond-grouped shared-memory GEMM outgoing kernel (crystal/slab path).
// Pairs (j, l) sharing unique bond u are grouped into tiles of <= 32 pairs.
// All writes (l, j, lam, r) are disjoint -> zero atomics.
__global__ __launch_bounds__(128) void kernel_outgoing_bond_grouped(
    int nr, int nlam, int km, int nl, int num_tiles, int init_q,
    float wren_re, float wren_im,
    const cuFloatComplex* __restrict__ d_w,
    const cuFloatComplex* __restrict__ d_foutu,
    const int2* __restrict__ d_pair_jl,
    const OutTile* __restrict__ d_out_tiles,
    cuFloatComplex* __restrict__ d_snew,
    cuFloatComplex* __restrict__ d_q) {
    const int tile_idx = blockIdx.x;
    if (tile_idx >= num_tiles) return;
    const OutTile tile = d_out_tiles[tile_idx];

    const int r0 = blockIdx.y * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;

    __shared__ int sh_j[kGroupTileP];
    __shared__ int sh_l[kGroupTileP];
    __shared__ float sh_W_re[kRowTile][kGroupTileK][kGroupTileP + 1];
    __shared__ float sh_W_im[kRowTile][kGroupTileK][kGroupTileP + 1];
    __shared__ cuFloatComplex sh_B[kGroupTileK][kGroupLamBatch];

    if (tid < tile.count) {
        const int2 jl = __ldg(&d_pair_jl[tile.start + tid]);
        sh_j[tid] = jl.x;
        sh_l[tid] = jl.y;
    }
    __syncthreads();

    const int p = tid & 31;           // pair within tile (0..31)
    const int g = tid >> 5;           // lambda sub-group (0..3), 3 lambdas per thread
    const int sub_id = tid >> 4;      // 0..7 (8 rows loaded in parallel)
    const int kk_load = tid & 15;     // 0..15 (coalesced K load)

    for (int lam0 = 0; lam0 < nlam; lam0 += kGroupLamBatch) {
        float acc_re[3][kRowTile];
        float acc_im[3][kRowTile];
#pragma unroll
        for (int q = 0; q < 3; ++q) {
#pragma unroll
            for (int rl = 0; rl < kRowTile; ++rl) {
                acc_re[q][rl] = 0.0f;
                acc_im[q][rl] = 0.0f;
            }
        }

        for (int k0 = 0; k0 < km; k0 += kGroupTileK) {
            const int k_chunk = min(kGroupTileK, km - k0);

            // Coalesced load of d_w[sh_j[p], r0 + rl, k0 + kk_load] -> transposed into sh_W[rl][kk][p]
            const int total_pr = tile.count * r_len;
            for (int idx_pr = sub_id; idx_pr < total_pr; idx_pr += 8) {
                const int pp = idx_pr / r_len;
                const int rl = idx_pr - pp * r_len;
                cuFloatComplex wv = make_cuFloatComplex(0.0f, 0.0f);
                if (kk_load < k_chunk) {
                    const int j = sh_j[pp];
                    wv = __ldg(&d_w[((size_t)j * nr + (r0 + rl)) * km + (k0 + kk_load)]);
                }
                sh_W_re[rl][kk_load][pp] = wv.x;
                sh_W_im[rl][kk_load][pp] = wv.y;
            }

            // Load FOUTU[tile.u, lam0 + q, k0 + kk] into sh_B[kk][q]
            for (int idx = tid; idx < kGroupTileK * kGroupLamBatch; idx += kGroupThreads) {
                const int lb = idx / kGroupTileK;
                const int kk = idx - lb * kGroupTileK;
                const int lam = lam0 + lb;
                cuFloatComplex bv = make_cuFloatComplex(0.0f, 0.0f);
                if (lam < nlam && kk < k_chunk) {
                    bv = __ldg(&d_foutu[(((size_t)tile.u * nlam) + lam) * km + (k0 + kk)]);
                }
                sh_B[kk][lb] = bv;
            }
            __syncthreads();

            if (p < tile.count) {
                for (int kk = 0; kk < k_chunk; ++kk) {
                    const cuFloatComplex b0 = sh_B[kk][g * 3 + 0];
                    const cuFloatComplex b1 = sh_B[kk][g * 3 + 1];
                    const cuFloatComplex b2 = sh_B[kk][g * 3 + 2];
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        if (rl < r_len) {
                            const float wr = sh_W_re[rl][kk][p];
                            const float wi = sh_W_im[rl][kk][p];
                            acc_re[0][rl] = fmaf(wr, b0.x, fmaf(-wi, b0.y, acc_re[0][rl]));
                            acc_im[0][rl] = fmaf(wr, b0.y, fmaf( wi, b0.x, acc_im[0][rl]));
                            acc_re[1][rl] = fmaf(wr, b1.x, fmaf(-wi, b1.y, acc_re[1][rl]));
                            acc_im[1][rl] = fmaf(wr, b1.y, fmaf( wi, b1.x, acc_im[1][rl]));
                            acc_re[2][rl] = fmaf(wr, b2.x, fmaf(-wi, b2.y, acc_re[2][rl]));
                            acc_im[2][rl] = fmaf(wr, b2.y, fmaf( wi, b2.x, acc_im[2][rl]));
                        }
                    }
                }
            }
            __syncthreads();
        }

        if (p < tile.count) {
            const int j = sh_j[p];
            const int l = sh_l[p];
            cuFloatComplex* s_base = d_snew + (((size_t)l * nl + j) * nlam) * nr + r0;
            cuFloatComplex* q_base = (d_q != nullptr) ? (d_q + (((size_t)l * nl + j) * nlam) * nr + r0) : nullptr;
#pragma unroll
            for (int q = 0; q < 3; ++q) {
                const int lam = lam0 + g * 3 + q;
                if (lam < nlam) {
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        if (rl < r_len) {
                            const size_t off = (size_t)lam * nr + rl;
                            const cuFloatComplex val = make_cuFloatComplex(acc_re[q][rl], acc_im[q][rl]);
                            s_base[off] = val;
                            if (q_base != nullptr) {
                                if (init_q) {
                                    q_base[off] = make_cuFloatComplex(
                                        fmaf(wren_re, val.x, -wren_im * val.y),
                                        fmaf(wren_re, val.y,  wren_im * val.x));
                                } else {
                                    cuFloatComplex qv = q_base[off];
                                    qv.x = fmaf(wren_re, val.x, fmaf(-wren_im, val.y, qv.x));
                                    qv.y = fmaf(wren_re, val.y, fmaf( wren_im, val.x, qv.y));
                                    q_base[off] = qv;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// Kernel 2b: W-cached warp-per-l outgoing contraction + PF_Q accumulation (disordered fallback).
__global__ void kernel_outgoing_accum(
    int nr, int nlam, int km, int nl, int tile_k, int init_q,
    float wren_re, float wren_im,
    const cuFloatComplex* __restrict__ d_w,
    const cuFloatComplex* __restrict__ d_foutu,
    const int* __restrict__ d_ido,
    cuFloatComplex* __restrict__ d_snew,
    cuFloatComplex* __restrict__ d_q) {
    extern __shared__ cuFloatComplex sh_W[]; // [kRowTile * tile_k]

    const int j = blockIdx.x;
    const int l0 = blockIdx.y * kTileL;
    const int l_len = min(kTileL, nl - l0);
    const int r0 = blockIdx.z * kRowTile;
    const int r_len = min(kRowTile, nr - r0);

    const int tid = threadIdx.x;
    const int warp_id = tid >> 5;
    const int lane = tid & 31;

    for (int k0 = 0; k0 < km; k0 += tile_k) {
        const int k_chunk = min(tile_k, km - k0);
        const bool is_first = (k0 == 0);
        const bool is_last = (k0 + tile_k >= km);

        const int w_elems = r_len * k_chunk;
        for (int idx = tid; idx < w_elems; idx += kOutThreads) {
            const int rl = idx / k_chunk;
            const int kk = idx - rl * k_chunk;
            sh_W[rl * tile_k + kk] = __ldg(&d_w[((size_t)j * nr + (r0 + rl)) * km + (k0 + kk)]);
        }
        __syncthreads();

        for (int ll = warp_id; ll < l_len; ll += kOutWarps) {
            const int l = l0 + ll;
            const int u = __ldg(&d_ido[(size_t)j * nl + l]);
            cuFloatComplex* s_edge = d_snew + (((size_t)l * nl + j) * nlam) * nr + r0;
            cuFloatComplex* q_edge = (d_q != nullptr) ? (d_q + (((size_t)l * nl + j) * nlam) * nr + r0) : nullptr;

            if (u < 0) {
                if (is_first) {
                    const int nzero = nlam * r_len;
                    const cuFloatComplex zero = make_cuFloatComplex(0.0f, 0.0f);
                    for (int idx = lane; idx < nzero; idx += 32) {
                        const int lam = idx / r_len;
                        const int rl = idx - lam * r_len;
                        const size_t off = (size_t)lam * nr + rl;
                        s_edge[off] = zero;
                        if (q_edge != nullptr && init_q) {
                            q_edge[off] = zero;
                        }
                    }
                }
                continue;
            }

            const cuFloatComplex* f_u = d_foutu + ((size_t)u * nlam) * km + k0;

            for (int lam = 0; lam < nlam; ++lam) {
                const cuFloatComplex* f_lam = f_u + (size_t)lam * km;
                float sum_re[kRowTile] = {0.0f};
                float sum_im[kRowTile] = {0.0f};

                for (int kk = lane; kk < k_chunk; kk += 32) {
                    const cuFloatComplex f = __ldg(&f_lam[kk]);
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        if (rl < r_len) {
                            const cuFloatComplex w = sh_W[rl * tile_k + kk];
                            sum_re[rl] = fmaf(w.x, f.x, fmaf(-w.y, f.y, sum_re[rl]));
                            sum_im[rl] = fmaf(w.x, f.y, fmaf( w.y, f.x, sum_im[rl]));
                        }
                    }
                }

#pragma unroll
                for (int rl = 0; rl < kRowTile; ++rl) {
                    if (rl < r_len) {
                        float rval = sum_re[rl];
                        float ival = sum_im[rl];
                        for (int offset = 16; offset > 0; offset >>= 1) {
                            rval += __shfl_down_sync(0xffffffffu, rval, offset);
                            ival += __shfl_down_sync(0xffffffffu, ival, offset);
                        }
                        if (lane == 0) {
                            cuFloatComplex val = make_cuFloatComplex(rval, ival);
                            const size_t off = (size_t)lam * nr + rl;
                            if (!is_first) {
                                const cuFloatComplex prev = s_edge[off];
                                val.x += prev.x;
                                val.y += prev.y;
                            }
                            s_edge[off] = val;
                            if (is_last && q_edge != nullptr) {
                                if (init_q) {
                                    q_edge[off] = make_cuFloatComplex(
                                        fmaf(wren_re, val.x, -wren_im * val.y),
                                        fmaf(wren_re, val.y,  wren_im * val.x));
                                } else {
                                    cuFloatComplex qv = q_edge[off];
                                    qv.x = fmaf(wren_re, val.x, fmaf(-wren_im, val.y, qv.x));
                                    qv.y = fmaf(wren_re, val.y, fmaf( wren_im, val.x, qv.y));
                                    q_edge[off] = qv;
                                }
                            }
                        }
                    }
                }
            }
        }
        __syncthreads();
    }
}

// Sparse CSR incoming order-2 kernel: uses d_emit_uin[j] instead of d_idi[j * nl + iatl_c].
__global__ void kernel_incoming_order2_sparse(
    int nr, int nlam, int km,
    const cuFloatComplex* __restrict__ d_s1,
    const cuFloatComplex* __restrict__ d_finu,
    const cuFloatComplex* __restrict__ d_dk,
    const int* __restrict__ d_emit_uin,
    const int* __restrict__ d_aty,
    cuFloatComplex* __restrict__ d_w) {
    extern __shared__ cuFloatComplex sh_s1[];

    const int j = blockIdx.x;
    const int k = blockIdx.y * blockDim.x + threadIdx.x;
    const int r0 = blockIdx.z * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;
    const int bdim = blockDim.x;

    const int u = __ldg(&d_emit_uin[j]);

    if (u >= 0) {
        const size_t base_s1 = ((size_t)j * nlam) * nr + r0;
        const int total = nlam * kRowTile;
        for (int idx = tid; idx < total; idx += bdim) {
            const int lam = idx / kRowTile;
            const int rl = idx - lam * kRowTile;
            cuFloatComplex val = make_cuFloatComplex(0.0f, 0.0f);
            if (rl < r_len) {
                val = __ldg(&d_s1[base_s1 + (size_t)lam * nr + rl]);
            }
            sh_s1[idx] = val;
        }
    }
    __syncthreads();

    if (k >= km) return;

    if (u < 0) {
        const cuFloatComplex zero = make_cuFloatComplex(0.0f, 0.0f);
        for (int rl = 0; rl < r_len; ++rl) {
            d_w[((size_t)j * nr + (r0 + rl)) * km + k] = zero;
        }
        return;
    }

    float acc_re[kRowTile] = {0.0f};
    float acc_im[kRowTile] = {0.0f};
    const cuFloatComplex* fptr = d_finu + ((size_t)u * nlam) * km + k;

    for (int lam = 0; lam < nlam; ++lam) {
        const cuFloatComplex f = __ldg(&fptr[(size_t)lam * km]);
        const cuFloatComplex* srow = sh_s1 + lam * kRowTile;
#pragma unroll
        for (int rl = 0; rl < kRowTile; ++rl) {
            const cuFloatComplex s = srow[rl];
            acc_re[rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[rl]));
            acc_im[rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[rl]));
        }
    }

    const int jt = __ldg(&d_aty[j]);
    const cuFloatComplex d = __ldg(&d_dk[(size_t)jt * km + k]);
    for (int rl = 0; rl < r_len; ++rl) {
        const float wr = fmaf(acc_re[rl], d.x, -acc_im[rl] * d.y);
        const float wi = fmaf(acc_re[rl], d.y,  acc_im[rl] * d.x);
        d_w[((size_t)j * nr + (r0 + rl)) * km + k] = make_cuFloatComplex(wr, wi);
    }
}

// Sparse CSR direct incoming / flush contraction (supports full-table or tiled edge-local bond buffer).
__global__ void kernel_incoming_sparse(
    int nr, int nlam, int km, int j_base, int f_edge_base,
    const cuFloatComplex* __restrict__ d_src,
    const cuFloatComplex* __restrict__ d_factor,
    const cuFloatComplex* __restrict__ d_scale,
    const int* __restrict__ d_in_off,
    const int* __restrict__ d_edge_u,
    const int* __restrict__ d_aty,
    cuFloatComplex* __restrict__ d_dst) {
    extern __shared__ cuFloatComplex sh_mem[];
    cuFloatComplex* sh_S = sh_mem; // [kTileI * nlam * kRowTile]

    const int j = j_base + blockIdx.x;
    const int k = blockIdx.y * blockDim.x + threadIdx.x;
    const int r0 = blockIdx.z * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;
    const int bdim = blockDim.x;

    const int e_beg = __ldg(&d_in_off[j]);
    const int e_end = __ldg(&d_in_off[j + 1]);

    float acc_re[kRowTile] = {0.0f};
    float acc_im[kRowTile] = {0.0f};
    const int tile_elems = kTileI * nlam * kRowTile;
    const int per_i_elems = nlam * kRowTile;

    __shared__ int sh_u[kTileI];

    for (int e0 = e_beg; e0 < e_end; e0 += kTileI) {
        if (tid < kTileI) {
            const int e = e0 + tid;
            if (e < e_end) {
                sh_u[tid] = (f_edge_base >= 0) ? (e - f_edge_base) : __ldg(&d_edge_u[e]);
            } else {
                sh_u[tid] = -1;
            }
        }
        __syncthreads();

        for (int idx = tid; idx < tile_elems; idx += bdim) {
            const int t = idx / per_i_elems;
            const int rem = idx - t * per_i_elems;
            const int lam = rem / kRowTile;
            const int rl = rem - lam * kRowTile;
            cuFloatComplex val = make_cuFloatComplex(0.0f, 0.0f);
            if (sh_u[t] >= 0 && rl < r_len) {
                const int e = e0 + t;
                const size_t off = (((size_t)e * nlam) + lam) * nr + (r0 + rl);
                val = __ldg(&d_src[off]);
            }
            sh_S[idx] = val;
        }
        __syncthreads();

        if (k < km) {
            for (int t = 0; t < kTileI; ++t) {
                const int u = sh_u[t];
                if (u < 0) continue;
                const cuFloatComplex* fptr = d_factor + ((size_t)u * nlam) * km + k;
                const cuFloatComplex* s_t = sh_S + t * per_i_elems;
                for (int lam = 0; lam < nlam; ++lam) {
                    const cuFloatComplex f = __ldg(&fptr[(size_t)lam * km]);
                    const cuFloatComplex* srow = s_t + lam * kRowTile;
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        const cuFloatComplex s = srow[rl];
                        acc_re[rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[rl]));
                        acc_im[rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[rl]));
                    }
                }
            }
        }
        __syncthreads();
    }

    if (k >= km) return;

    const int jt = __ldg(&d_aty[j]);
    const cuFloatComplex d = __ldg(&d_scale[(size_t)jt * km + k]);
    for (int rl = 0; rl < r_len; ++rl) {
        const float wr = fmaf(acc_re[rl], d.x, -acc_im[rl] * d.y);
        const float wi = fmaf(acc_re[rl], d.y,  acc_im[rl] * d.x);
        d_dst[((size_t)j * nr + (r0 + rl)) * km + k] = make_cuFloatComplex(wr, wi);
    }
}

// Sparse CSR J-block bond-shared incoming / flush contraction kernel.
template <int kTileK, int kInRowTile>
__global__ __launch_bounds__(kJGroups * kTileK, 1)
void kernel_incoming_jblock_sparse(
    int nr, int nlam, int km, int lam_tile,
    const cuFloatComplex* __restrict__ d_src,
    const cuFloatComplex* __restrict__ d_factor,
    const cuFloatComplex* __restrict__ d_scale,
    const int* __restrict__ d_aty,
    const int* __restrict__ d_jb_j,
    const int* __restrict__ d_jb_in_off,
    const int2* __restrict__ d_jb_range,
    const int* __restrict__ d_entry_u,
    const int16_t* __restrict__ d_entry_src,
    cuFloatComplex* __restrict__ d_dst) {
    extern __shared__ cuFloatComplex smem_jb[];
    cuFloatComplex* sh_F = smem_jb; // [lam_tile * kTileK]
    cuFloatComplex* sh_S = sh_F + lam_tile * kTileK; // [kJB * lam_tile * kInRowTile]
    int* sh_int = reinterpret_cast<int*>(sh_S + kJB * lam_tile * kInRowTile);
    int* sh_j = sh_int;                               // [kJB]
    int* sh_in_off = sh_j + kJB;                      // [kJB]
    int* sh_u_batch = sh_in_off + kJB;                // [kJBatchEntries]
    int16_t* sh_src_batch = reinterpret_cast<int16_t*>(sh_u_batch + kJBatchEntries); // [kJBatchEntries * kJB]

    constexpr int n_threads = kJGroups * kTileK;
    const int tid = threadIdx.x;
    const int jb = blockIdx.x;

    if (tid < kJB) {
        sh_j[tid] = __ldg(&d_jb_j[jb * kJB + tid]);
        sh_in_off[tid] = __ldg(&d_jb_in_off[jb * kJB + tid]);
    }
    const int e_start = __ldg(&d_jb_range[jb].x);
    const int e_end = __ldg(&d_jb_range[jb].y);
    __syncthreads();

    float acc_re[kJPerGroup][kInRowTile];
    float acc_im[kJPerGroup][kInRowTile];
#pragma unroll
    for (int pg = 0; pg < kJPerGroup; ++pg) {
#pragma unroll
        for (int rl = 0; rl < kInRowTile; ++rl) {
            acc_re[pg][rl] = 0.0f;
            acc_im[pg][rl] = 0.0f;
        }
    }

    const int j_group = tid / kTileK;
    const int k_local = tid - j_group * kTileK;
    const int r0 = blockIdx.z * kInRowTile;
    const int r_len = min(kInRowTile, nr - r0);
    const int k = blockIdx.y * kTileK + k_local;

    for (int e = e_start; e < e_end; ++e) {
        const int eb = (e - e_start) & (kJBatchEntries - 1);
        if (eb == 0) {
            const int batch_cnt = min(kJBatchEntries, e_end - e);
            if (tid < batch_cnt) {
                sh_u_batch[tid] = __ldg(&d_entry_u[e + tid]);
            }
            const int src_elems = batch_cnt * kJB;
            for (int idx = tid; idx < src_elems; idx += n_threads) {
                sh_src_batch[idx] = __ldg(&d_entry_src[(size_t)e * kJB + idx]);
            }
            __syncthreads();
        }

        const int u = sh_u_batch[eb];
        const int p_base = j_group * kJPerGroup;
        const int16_t* src_row = sh_src_batch + eb * kJB;

        for (int lam0 = 0; lam0 < nlam; lam0 += lam_tile) {
            const int lam_cnt = min(lam_tile, nlam - lam0);

            if (k < km) {
                const cuFloatComplex* f_u = d_factor + ((size_t)u * nlam + lam0) * km + k;
                for (int ll = j_group; ll < lam_cnt; ll += kJGroups) {
                    sh_F[ll * kTileK + k_local] = __ldg(&f_u[(size_t)ll * km]);
                }
            }

            const int warp_id = tid >> 5;
            if (warp_id < kJB) {
                const int jp = sh_j[warp_id];
                const int si = (int)src_row[warp_id];
                if (jp >= 0 && si >= 0) {
                    const size_t edge_idx = (size_t)sh_in_off[warp_id] + (size_t)si;
                    const cuFloatComplex* s_ptr =
                        d_src + ((edge_idx * nlam + lam0) * nr + r0);
                    const int s_total = lam_cnt * kInRowTile;
                    const int lane = tid & 31;
                    for (int idx = lane; idx < s_total; idx += 32) {
                        const int ll = idx / kInRowTile;
                        const int rl = idx - ll * kInRowTile;
                        cuFloatComplex sv = make_cuFloatComplex(0.0f, 0.0f);
                        if (rl < r_len) {
                            sv = __ldg(&s_ptr[(size_t)ll * nr + rl]);
                        }
                        sh_S[(warp_id * lam_tile + ll) * kInRowTile + rl] = sv;
                    }
                }
            }
            __syncthreads();

            if (k < km) {
                const int s0 = (int)src_row[p_base + 0];
                const int s1 = (int)src_row[p_base + 1];
                const int s2 = (int)src_row[p_base + 2];
                const int s3 = (int)src_row[p_base + 3];
                if (s0 >= 0 || s1 >= 0 || s2 >= 0 || s3 >= 0) {
                    const int grp_s_off = p_base * lam_tile * kInRowTile;
                    for (int ll = 0; ll < lam_cnt; ++ll) {
                        const cuFloatComplex f = sh_F[ll * kTileK + k_local];
                        const int loff = grp_s_off + ll * kInRowTile;
                        if (s0 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[0][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[0][rl]));
                                acc_im[0][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[0][rl]));
                            }
                        }
                        if (s1 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 1 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[1][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[1][rl]));
                                acc_im[1][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[1][rl]));
                            }
                        }
                        if (s2 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 2 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[2][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[2][rl]));
                                acc_im[2][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[2][rl]));
                            }
                        }
                        if (s3 >= 0) {
                            const cuFloatComplex* sp = sh_S + loff + 3 * lam_tile * kInRowTile;
#pragma unroll
                            for (int rl = 0; rl < kInRowTile; ++rl) {
                                const cuFloatComplex s = sp[rl];
                                acc_re[3][rl] = fmaf(s.x, f.x, fmaf(-s.y, f.y, acc_re[3][rl]));
                                acc_im[3][rl] = fmaf(s.x, f.y, fmaf( s.y, f.x, acc_im[3][rl]));
                            }
                        }
                    }
                }
            }
            __syncthreads();
        }
    }

    if (k < km) {
        const int p_base = j_group * kJPerGroup;
#pragma unroll
        for (int pg = 0; pg < kJPerGroup; ++pg) {
            const int jp = sh_j[p_base + pg];
            if (jp >= 0) {
                const int jt = __ldg(&d_aty[jp]);
                const cuFloatComplex d = __ldg(&d_scale[(size_t)jt * km + k]);
                cuFloatComplex* dst_base = d_dst + ((size_t)jp * nr + r0) * km + k;
#pragma unroll
                for (int rl = 0; rl < kInRowTile; ++rl) {
                    if (rl < r_len) {
                        const float wr = fmaf(acc_re[pg][rl], d.x, -acc_im[pg][rl] * d.y);
                        const float wi = fmaf(acc_re[pg][rl], d.y,  acc_im[pg][rl] * d.x);
                        dst_base[(size_t)rl * km] = make_cuFloatComplex(wr, wi);
                    }
                }
            }
        }
    }
}

// Sparse CSR bond-grouped outgoing GEMM kernel: pair_je = (j, edge_idx).
__global__ __launch_bounds__(128) void kernel_outgoing_bond_grouped_sparse(
    int nr, int nlam, int km, int num_tiles, int init_q,
    float wren_re, float wren_im,
    const cuFloatComplex* __restrict__ d_w,
    const cuFloatComplex* __restrict__ d_foutu,
    const int2* __restrict__ d_pair_je,
    const OutTile* __restrict__ d_out_tiles,
    cuFloatComplex* __restrict__ d_snew,
    cuFloatComplex* __restrict__ d_q) {
    const int tile_idx = blockIdx.x;
    if (tile_idx >= num_tiles) return;
    const OutTile tile = d_out_tiles[tile_idx];

    const int r0 = blockIdx.y * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int tid = threadIdx.x;

    __shared__ int sh_j[kGroupTileP];
    __shared__ int sh_e[kGroupTileP];
    __shared__ float sh_W_re[kRowTile][kGroupTileK][kGroupTileP + 1];
    __shared__ float sh_W_im[kRowTile][kGroupTileK][kGroupTileP + 1];
    __shared__ cuFloatComplex sh_B[kGroupTileK][kGroupLamBatch];

    if (tid < tile.count) {
        const int2 je = __ldg(&d_pair_je[tile.start + tid]);
        sh_j[tid] = je.x;
        sh_e[tid] = je.y;
    }
    __syncthreads();

    const int p = tid & 31;
    const int g = tid >> 5;
    const int sub_id = tid >> 4;
    const int kk_load = tid & 15;

    for (int lam0 = 0; lam0 < nlam; lam0 += kGroupLamBatch) {
        float acc_re[3][kRowTile];
        float acc_im[3][kRowTile];
#pragma unroll
        for (int q = 0; q < 3; ++q) {
#pragma unroll
            for (int rl = 0; rl < kRowTile; ++rl) {
                acc_re[q][rl] = 0.0f;
                acc_im[q][rl] = 0.0f;
            }
        }

        for (int k0 = 0; k0 < km; k0 += kGroupTileK) {
            const int k_chunk = min(kGroupTileK, km - k0);

            const int total_pr = tile.count * r_len;
            for (int idx_pr = sub_id; idx_pr < total_pr; idx_pr += 8) {
                const int pp = idx_pr / r_len;
                const int rl = idx_pr - pp * r_len;
                cuFloatComplex wv = make_cuFloatComplex(0.0f, 0.0f);
                if (kk_load < k_chunk) {
                    const int j = sh_j[pp];
                    wv = __ldg(&d_w[((size_t)j * nr + (r0 + rl)) * km + (k0 + kk_load)]);
                }
                sh_W_re[rl][kk_load][pp] = wv.x;
                sh_W_im[rl][kk_load][pp] = wv.y;
            }

            for (int idx = tid; idx < kGroupTileK * kGroupLamBatch; idx += kGroupThreads) {
                const int lb = idx / kGroupTileK;
                const int kk = idx - lb * kGroupTileK;
                const int lam = lam0 + lb;
                cuFloatComplex bv = make_cuFloatComplex(0.0f, 0.0f);
                if (lam < nlam && kk < k_chunk) {
                    bv = __ldg(&d_foutu[(((size_t)tile.u * nlam) + lam) * km + (k0 + kk)]);
                }
                sh_B[kk][lb] = bv;
            }
            __syncthreads();

            if (p < tile.count) {
                for (int kk = 0; kk < k_chunk; ++kk) {
                    const cuFloatComplex b0 = sh_B[kk][g * 3 + 0];
                    const cuFloatComplex b1 = sh_B[kk][g * 3 + 1];
                    const cuFloatComplex b2 = sh_B[kk][g * 3 + 2];
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        if (rl < r_len) {
                            const float wr = sh_W_re[rl][kk][p];
                            const float wi = sh_W_im[rl][kk][p];
                            acc_re[0][rl] = fmaf(wr, b0.x, fmaf(-wi, b0.y, acc_re[0][rl]));
                            acc_im[0][rl] = fmaf(wr, b0.y, fmaf( wi, b0.x, acc_im[0][rl]));
                            acc_re[1][rl] = fmaf(wr, b1.x, fmaf(-wi, b1.y, acc_re[1][rl]));
                            acc_im[1][rl] = fmaf(wr, b1.y, fmaf( wi, b1.x, acc_im[1][rl]));
                            acc_re[2][rl] = fmaf(wr, b2.x, fmaf(-wi, b2.y, acc_re[2][rl]));
                            acc_im[2][rl] = fmaf(wr, b2.y, fmaf( wi, b2.x, acc_im[2][rl]));
                        }
                    }
                }
            }
            __syncthreads();
        }

        if (p < tile.count) {
            const int e = sh_e[p];
            cuFloatComplex* s_base = d_snew + ((size_t)e * nlam) * nr + r0;
            cuFloatComplex* q_base = (d_q != nullptr) ? (d_q + ((size_t)e * nlam) * nr + r0) : nullptr;
#pragma unroll
            for (int q = 0; q < 3; ++q) {
                const int lam = lam0 + g * 3 + q;
                if (lam < nlam) {
#pragma unroll
                    for (int rl = 0; rl < kRowTile; ++rl) {
                        if (rl < r_len) {
                            const size_t off = (size_t)lam * nr + rl;
                            const cuFloatComplex val = make_cuFloatComplex(acc_re[q][rl], acc_im[q][rl]);
                            s_base[off] = val;
                            if (q_base != nullptr) {
                                if (init_q) {
                                    q_base[off] = make_cuFloatComplex(
                                        fmaf(wren_re, val.x, -wren_im * val.y),
                                        fmaf(wren_re, val.y,  wren_im * val.x));
                                } else {
                                    cuFloatComplex qv = q_base[off];
                                    qv.x = fmaf(wren_re, val.x, fmaf(-wren_im, val.y, qv.x));
                                    qv.y = fmaf(wren_re, val.y, fmaf( wren_im, val.x, qv.y));
                                    q_base[off] = qv;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// Sparse CSR direct outgoing (supports full n_edges or tiled edge chunk [e_start, e_end)).
__global__ void kernel_outgoing_sparse_direct(
    int nr, int nlam, int km, int e_start, int e_end, int factor_is_edge_local, int init_q,
    float wren_re, float wren_im,
    const cuFloatComplex* __restrict__ d_w,
    const cuFloatComplex* __restrict__ d_foutu,
    const int* __restrict__ d_edge_src,
    const int* __restrict__ d_edge_uout,
    cuFloatComplex* __restrict__ d_snew,
    cuFloatComplex* __restrict__ d_q) {
    const int warp_id = threadIdx.x >> 5;
    const int lane = threadIdx.x & 31;
    const int e = e_start + blockIdx.x * 4 + warp_id;
    if (e >= e_end) return;

    const int r0 = blockIdx.y * kRowTile;
    const int r_len = min(kRowTile, nr - r0);
    const int j = __ldg(&d_edge_src[e]);
    const int f_idx = factor_is_edge_local ? (e - e_start) : __ldg(&d_edge_uout[e]);

    const cuFloatComplex* w_base = d_w + ((size_t)j * nr + r0) * km;
    const cuFloatComplex* f_base = d_foutu + ((size_t)f_idx * nlam) * km;
    cuFloatComplex* s_edge = d_snew + ((size_t)e * nlam) * nr + r0;
    cuFloatComplex* q_edge = (d_q != nullptr) ? (d_q + ((size_t)e * nlam) * nr + r0) : nullptr;

    for (int lam = 0; lam < nlam; ++lam) {
        const cuFloatComplex* f_lam = f_base + (size_t)lam * km;
        float acc_re[kRowTile] = {0.0f};
        float acc_im[kRowTile] = {0.0f};
        for (int k = lane; k < km; k += 32) {
            const cuFloatComplex f = __ldg(&f_lam[k]);
#pragma unroll
            for (int rl = 0; rl < kRowTile; ++rl) {
                if (rl < r_len) {
                    const cuFloatComplex w = __ldg(&w_base[(size_t)rl * km + k]);
                    acc_re[rl] = fmaf(w.x, f.x, fmaf(-w.y, f.y, acc_re[rl]));
                    acc_im[rl] = fmaf(w.x, f.y, fmaf( w.y, f.x, acc_im[rl]));
                }
            }
        }
#pragma unroll
        for (int rl = 0; rl < kRowTile; ++rl) {
            if (rl < r_len) {
                float rval = acc_re[rl];
                float ival = acc_im[rl];
                for (int off = 16; off > 0; off >>= 1) {
                    rval += __shfl_down_sync(0xffffffffu, rval, off);
                    ival += __shfl_down_sync(0xffffffffu, ival, off);
                }
                if (lane == 0) {
                    const size_t soff = (size_t)lam * nr + rl;
                    const cuFloatComplex val = make_cuFloatComplex(rval, ival);
                    s_edge[soff] = val;
                    if (q_edge != nullptr) {
                        if (init_q) {
                            q_edge[soff] = make_cuFloatComplex(
                                fmaf(wren_re, val.x, -wren_im * val.y),
                                fmaf(wren_re, val.y,  wren_im * val.x));
                        } else {
                            cuFloatComplex qv = q_edge[soff];
                            qv.x = fmaf(wren_re, val.x, fmaf(-wren_im, val.y, qv.x));
                            qv.y = fmaf(wren_re, val.y, fmaf( wren_im, val.x, qv.y));
                            q_edge[soff] = qv;
                        }
                    }
                }
            }
        }
    }
}

// Kernel 3a: Batched complex spherical harmonics HARSPH evaluation (common_sub/harsph.f)
// Upward recurrence computed in FP64 rolling registers (0 spill) matching Fortran HARSPH.
__global__ void kernel_eval_harsph(
    int n_ang, int lme, int lmx_all, int cfd,
    const float* __restrict__ d_thetar,
    const float* __restrict__ d_phir,
    const float* __restrict__ d_expf2,
    const float* __restrict__ d_fsq,
    cuFloatComplex* __restrict__ d_ylm,
    cuFloatComplex* __restrict__ d_ylme_out) {
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= n_ang) return;

    constexpr float SMALL = 0.0001f;
    const double sq4pi_inv = (double)0.282095f;
    const double sqr3_inv = (double)0.488602f;

    const float theta = d_thetar[a];
    const float phi = d_phir[a];
    const int nc = lmx_all;
    const int km_all = (nc + 1) * (nc + 1);
    const int kme = (lme + 1) * (lme + 1);
    cuFloatComplex* ylm = d_ylm + (size_t)a * km_all;

    auto y_idx = [](int l, int m) -> int { return l * l + l + m; };

    float xf = cosf(theta);
    if (fabsf(xf) < SMALL) xf = 0.0f;
    if (fabsf(xf + 1.0f) < SMALL) xf = -1.0f;
    if (fabsf(xf - 1.0f) < SMALL) xf = 1.0f;
    const double x = (double)xf;

    double ym2 = sq4pi_inv;
    double ym1 = x * sqr3_inv;
    ylm[0] = make_cuFloatComplex((float)ym2, 0.0f);
    if (nc >= 1) {
        ylm[y_idx(1, 0)] = make_cuFloatComplex((float)ym1, 0.0f);
    }
    for (int L = 2; L <= nc; ++L) {
        const double y = 1.0 / double(L);
        const double a1 = x * sqrt(4.0 - y * y);
        const double a2 = (1.0 - y) * sqrt(1.0 + 2.0 / (double(L) - 1.5));
        const double ym0 = a1 * ym1 - a2 * ym2;
        ylm[y_idx(L, 0)] = make_cuFloatComplex((float)ym0, 0.0f);
        ym2 = ym1;
        ym1 = ym0;
    }

    const double s_term = 0.5 * sqrt(fmax(0.0, 1.0 - x * x));
    const double c_sgn = (theta >= 0.0f && theta <= 3.141593f) ? -1.0 : 1.0;
    double sphi, cphi;
    sincos((double)phi, &sphi, &cphi);
    const double C_re = c_sgn * s_term * cphi;
    const double C_im = c_sgn * s_term * sphi;

    double C1 = 1.0;
    double coef_re = 1.0;
    double coef_im = 0.0;
    for (int M = 1; M <= nc; ++M) {
        C1 = -C1;
        const double nr_re = coef_re * C_re - coef_im * C_im;
        const double nr_im = coef_re * C_im + coef_im * C_re;
        coef_re = nr_re;
        coef_im = nr_im;
        const double scale_m = sq4pi_inv * (double)d_fsq[M];
        const double ymm_re = coef_re * scale_m;
        const double ymm_im = coef_im * scale_m;
        ylm[y_idx(M,  M)] = make_cuFloatComplex((float)ymm_re, (float)ymm_im);
        ylm[y_idx(M, -M)] = make_cuFloatComplex((float)(C1 * ymm_re), (float)(-C1 * ymm_im));
        if (M + 1 <= nc) {
            const double xm = x * sqrt(double(2 * M + 3));
            const double ymmp_re = ymm_re * xm;
            const double ymmp_im = ymm_im * xm;
            ylm[y_idx(M + 1,  M)] = make_cuFloatComplex((float)ymmp_re, (float)ymmp_im);
            ylm[y_idx(M + 1, -M)] = make_cuFloatComplex((float)(C1 * ymmp_re), (float)(-C1 * ymmp_im));
            if (M < nc - 1) {
                double yl2_re = ymm_re, yl2_im = ymm_im;
                double yl1_re = ymmp_re, yl1_im = ymmp_im;
                for (int L = M + 2; L <= nc; ++L) {
                    const double f1 = x * double(2 * L - 1) * (double)expf2_at(d_expf2, cfd, L - 1, M);
                    const double f2 = double(L + M - 1) * (double)expf2_at(d_expf2, cfd, L - 2, M);
                    const double denom = 1.0 / ((double)expf2_at(d_expf2, cfd, L, M) * double(L - M));
                    const double y_re = (f1 * yl1_re - f2 * yl2_re) * denom;
                    const double y_im = (f1 * yl1_im - f2 * yl2_im) * denom;
                    ylm[y_idx(L,  M)] = make_cuFloatComplex((float)y_re, (float)y_im);
                    ylm[y_idx(L, -M)] = make_cuFloatComplex((float)(C1 * y_re), (float)(-C1 * y_im));
                    yl2_re = yl1_re;
                    yl2_im = yl1_im;
                    yl1_re = y_re;
                    yl1_im = y_im;
                }
            }
        }
    }

    cuFloatComplex* ylme_dst = d_ylme_out + (size_t)a * kme;
    for (int k = 0; k < kme; ++k) {
        ylme_dst[k] = ylm[k];
    }
}

// Kernel 3b: Batched detector projection over N_SCAT scatterers for n_ang scan points
__global__ void kernel_project_angles(
    int n_ang, int n_scat, int n_indf, int kme, int km_all,
    int iatts, int idwsph, float zsurfe, float gamma_att, float rsj,
    float vk_re, float vk_im, float vk2,
    const cuFloatComplex* __restrict__ d_ylm,
    const float* __restrict__ d_dirana,
    const float* __restrict__ d_sc_geom, // [n_scat * 6]: xoj, yoj, zoj, roj, zsurfj, ujj_base
    const int* __restrict__ d_sc_lmj,
    const int* __restrict__ d_sc_is_emit,
    const cuFloatComplex* __restrict__ d_tau0, // [n_indf * km_all]
    const cuFloatComplex* __restrict__ d_taus, // [n_scat * n_indf * km_all]
    cuFloatComplex* __restrict__ d_sl0_out,
    cuFloatComplex* __restrict__ d_slj_out) {
    const int a = blockIdx.x;
    if (a >= n_ang) return;

    const int tid = threadIdx.x;
    const int warp_id = tid >> 5;
    const int lane = tid & 31;

    extern __shared__ double2 smem_p_d[];
    double2* sh_warp = smem_p_d;                                          // [4 * n_indf], 8B aligned
    cuFloatComplex* sh_Y = reinterpret_cast<cuFloatComplex*>(sh_warp + 4 * n_indf); // [km_all]

    const cuFloatComplex* ylm_a = d_ylm + (size_t)a * km_all;
    for (int k = tid; k < km_all; k += kProjThreads) {
        sh_Y[k] = ylm_a[k];
    }
    for (int idx = tid; idx < 4 * n_indf; idx += kProjThreads) {
        sh_warp[idx] = make_double2(0.0, 0.0);
    }
    __syncthreads();

    const float dir1 = d_dirana[a * 3 + 0];
    const float dir2 = d_dirana[a * 3 + 1];
    const float dir3 = d_dirana[a * 3 + 2];
    const float attse = (iatts == 1) ? expf(-zsurfe * gamma_att / dir3) : 1.0f;

    // Warp 0 computes SL0(c) = sum_k Y(k) * tau0(k, c)
    if (warp_id == 0) {
        for (int c = 0; c < n_indf; ++c) {
            const cuFloatComplex* t0 = d_tau0 + (size_t)c * km_all;
            float re = 0.0f, im = 0.0f;
            for (int k = lane; k < kme; k += 32) {
                const cuFloatComplex y = sh_Y[k];
                const cuFloatComplex t = t0[k];
                re = fmaf(y.x, t.x, fmaf(-y.y, t.y, re));
                im = fmaf(y.x, t.y, fmaf( y.y, t.x, im));
            }
            for (int off = 16; off > 0; off >>= 1) {
                re += __shfl_down_sync(0xffffffffu, re, off);
                im += __shfl_down_sync(0xffffffffu, im, off);
            }
            if (lane == 0) {
                d_sl0_out[(size_t)a * n_indf + c] = make_cuFloatComplex(re, im);
            }
        }
    }

    // All 4 warps reduce over scatterers s directly into FP64 per-warp shared accumulators
    for (int s = warp_id; s < n_scat; s += 4) {
        const float xoj = d_sc_geom[s * 6 + 0];
        const float yoj = d_sc_geom[s * 6 + 1];
        const float zoj = d_sc_geom[s * 6 + 2];
        const float roj = d_sc_geom[s * 6 + 3];
        const float zsurfj = d_sc_geom[s * 6 + 4];
        const float ujj_base = d_sc_geom[s * 6 + 5];

        const float attsj = (iatts == 1) ? expf(-zsurfj * gamma_att / dir3) : 1.0f;
        const float csthjr = (xoj * dir1 + yoj * dir2 + zoj * dir3) / roj;
        float dwter = 1.0f;
        if (idwsph != 1) {
            constexpr float SMALL = 0.0001f;
            float ctrois1 = zoj / roj;
            if (ctrois1 > 1.0f) ctrois1 = 1.0f;
            else if (ctrois1 < -1.0f) ctrois1 = -1.0f;
            float ujj = ujj_base;
            if (fabsf(zsurfj) <= SMALL) {
                float cskz2j = 1.0f;
                if (fabsf(csthjr - 1.0f) > SMALL) {
                    const float dz = dir3 - ctrois1;
                    cskz2j = (dz * dz) / (2.0f - 2.0f * csthjr);
                }
                ujj = ujj_base * (1.0f + cskz2j * (rsj - 1.0f));
            }
            dwter = expf(-vk2 * ujj * (1.0f - csthjr));
        }

        double att_re, att_im;
        if (d_sc_is_emit[s]) {
            att_re = (double)(attse * dwter);
            att_im = 0.0;
        } else {
            const float phase_re = (vk_re * roj) * csthjr;
            const float phase_im = (vk_im * roj) * csthjr;
            const double amp = (double)(attsj * dwter) * exp((double)phase_im);
            double sa_d, ca_d;
            sincos((double)phase_re, &sa_d, &ca_d);
            att_re = amp * ca_d;
            att_im = -amp * sa_d;
        }

        const int lmj = d_sc_lmj[s];
        const int kmj = (lmj + 1) * (lmj + 1);
        const cuFloatComplex* ts_base = d_taus + ((size_t)s * n_indf) * km_all;

        for (int c = 0; c < n_indf; ++c) {
            const cuFloatComplex* tc = ts_base + (size_t)c * km_all;
            float re = 0.0f, im = 0.0f;
            for (int k = lane; k < kmj; k += 32) {
                const cuFloatComplex y = sh_Y[k];
                const cuFloatComplex t = tc[k];
                re = fmaf(y.x, t.x, fmaf(-y.y, t.y, re));
                im = fmaf(y.x, t.y, fmaf( y.y, t.x, im));
            }
            for (int off = 16; off > 0; off >>= 1) {
                re += __shfl_down_sync(0xffffffffu, re, off);
                im += __shfl_down_sync(0xffffffffu, im, off);
            }
            if (lane == 0) {
                const double cre = att_re * (double)re - att_im * (double)im;
                const double cim = att_re * (double)im + att_im * (double)re;
                double2 cur = sh_warp[warp_id * n_indf + c];
                sh_warp[warp_id * n_indf + c] = make_double2(cur.x + cre, cur.y + cim);
            }
        }
    }
    __syncthreads();

    for (int c = tid; c < n_indf; c += kProjThreads) {
        double sr = 0.0, si = 0.0;
        for (int w = 0; w < 4; ++w) {
            const double2 v = sh_warp[w * n_indf + c];
            sr += v.x;
            si += v.y;
        }
        d_slj_out[(size_t)a * n_indf + c] = make_cuFloatComplex((float)sr, (float)si);
    }
}

struct JBlockScheduleHost {
    int num_blocks = 0;
    std::vector<int> jb_j;          // [num_blocks * kJB], -1 for padding
    std::vector<int> jb_in_off;     // [num_blocks * kJB] (sparse CSR only)
    std::vector<int2> jb_range;     // [num_blocks]
    std::vector<int> entry_u;       // [total_entries]
    std::vector<int16_t> entry_src; // [total_entries * kJB]
};

void build_out_tiles_host(
    int nl, int nuo, const int* h_ido,
    std::vector<int2>& pair_jl, std::vector<OutTile>& tiles,
    bool& has_missing_offdiag) {
    has_missing_offdiag = false;
    std::vector<int> counts(nuo, 0);
    for (int j = 0; j < nl; ++j) {
        for (int l = 0; l < nl; ++l) {
            const int u = h_ido[(size_t)j * nl + l];
            if (u >= 0 && u < nuo) {
                counts[u]++;
            } else if (j != l) {
                has_missing_offdiag = true;
            }
        }
    }

    std::vector<int> offsets(nuo + 1, 0);
    for (int u = 0; u < nuo; ++u) {
        offsets[u + 1] = offsets[u] + counts[u];
    }

    const int total_pairs = offsets[nuo];
    pair_jl.resize(total_pairs);
    std::vector<int> cursor = offsets;
    for (int j = 0; j < nl; ++j) {
        for (int l = 0; l < nl; ++l) {
            const int u = h_ido[(size_t)j * nl + l];
            if (u >= 0 && u < nuo) {
                pair_jl[cursor[u]++] = make_int2(j, l);
            }
        }
    }

    tiles.clear();
    tiles.reserve(nuo + total_pairs / kGroupTileP + 16);
    for (int u = 0; u < nuo; ++u) {
        const int start = offsets[u];
        const int cnt = counts[u];
        for (int off = 0; off < cnt; off += kGroupTileP) {
            const int chunk = (cnt - off < kGroupTileP) ? (cnt - off) : kGroupTileP;
            tiles.push_back(OutTile{u, start + off, chunk});
        }
    }
}

void build_jblock_schedule_host(
    int nl, int nu, const int* h_map, bool transpose, JBlockScheduleHost& out) {
    out = JBlockScheduleHost{};
    if (nl <= 0 || nu <= 0) return;

    uint32_t sample_mask = 0;
    if (nu > 64) {
        if (nl <= 200) sample_mask = 0;
        else if (nl <= 450) sample_mask = 1;
        else if (nl <= 700) sample_mask = 3;
        else if (nl <= 1050) sample_mask = 7;
        else sample_mask = 15;
    }

    // Pass 1: collect sampled unique bonds per j and count u degrees
    std::vector<int> last_j(nu, -1);
    std::vector<int> u_cnt(nu, 0);
    std::vector<int> j_offsets(nl + 1, 0);
    std::vector<int> j_u;
    j_u.reserve((size_t)nl * ((nl > 0) ? (nl / (int)(sample_mask + 1) + 4) : 1));

    for (int j = 0; j < nl; ++j) {
        j_offsets[j] = (int)j_u.size();
        for (int i = 0; i < nl; ++i) {
            const int u = transpose ? h_map[(size_t)i * nl + j] : h_map[(size_t)j * nl + i];
            if (u < 0 || u >= nu) continue;
            if (sample_mask != 0) {
                uint32_t hu = (uint32_t)u * 2654435761u;
                hu ^= hu >> 16;
                if ((hu & sample_mask) != 0) continue;
            }
            if (last_j[u] != j) {
                last_j[u] = j;
                u_cnt[u]++;
                j_u.push_back(u);
            }
        }
    }
    j_offsets[nl] = (int)j_u.size();

    // Build CSR u -> list of j
    std::vector<int> u_offsets(nu + 1, 0);
    for (int u = 0; u < nu; ++u) {
        u_offsets[u + 1] = u_offsets[u] + u_cnt[u];
    }
    std::vector<int> u_j(u_offsets[nu]);
    std::vector<int> u_cursor = u_offsets;
    for (int j = 0; j < nl; ++j) {
        for (int idx = j_offsets[j]; idx < j_offsets[j + 1]; ++idx) {
            const int u = j_u[idx];
            u_j[u_cursor[u]++] = j;
        }
    }

    // Greedy partitioning into blocks of <= kJB by highest sampled overlap
    const int num_blocks = (nl + kJB - 1) / kJB;
    const int max_u_deg = (nl * 85) / 100 + 1;
    out.num_blocks = num_blocks;
    out.jb_j.assign((size_t)num_blocks * kJB, -1);
    out.jb_range.resize(num_blocks);

    std::vector<uint8_t> used(nl, 0);
    std::vector<int> score(nl, 0);
    int b_idx = 0;
    for (int seed = 0; seed < nl; ++seed) {
        if (used[seed]) continue;
        used[seed] = 1;
        out.jb_j[(size_t)b_idx * kJB + 0] = seed;

        std::fill(score.begin(), score.end(), 0);
        for (int idx = j_offsets[seed]; idx < j_offsets[seed + 1]; ++idx) {
            const int u = j_u[idx];
            const int ub = u_offsets[u];
            const int ue = u_offsets[u + 1];
            if (ue - ub > max_u_deg) continue;
            for (int k = ub; k < ue; ++k) {
                score[u_j[k]]++;
            }
        }

        int top_cnt = 0;
        int top_j[kJB - 1];
        int top_s[kJB - 1];
        int min_idx = 0;
        for (int j2 = 0; j2 < nl; ++j2) {
            if (used[j2]) continue;
            const int sc = score[j2];
            if (top_cnt < kJB - 1) {
                top_j[top_cnt] = j2;
                top_s[top_cnt] = sc;
                if (top_cnt == 0 || sc < top_s[min_idx]) min_idx = top_cnt;
                top_cnt++;
            } else if (sc > top_s[min_idx]) {
                top_j[min_idx] = j2;
                top_s[min_idx] = sc;
                min_idx = 0;
                for (int t = 1; t < kJB - 1; ++t) {
                    if (top_s[t] < top_s[min_idx]) min_idx = t;
                }
            }
        }
        for (int t = 0; t < top_cnt; ++t) {
            const int j2 = top_j[t];
            used[j2] = 1;
            out.jb_j[(size_t)b_idx * kJB + 1 + t] = j2;
        }
        b_idx++;
    }

    // Phase 2: build compact (u, src_i[0..kJB-1]) list per j_block, handling any duplicate u
    std::vector<int> u_head(nu, -1);
    std::vector<int> next_same_u;
    std::vector<int> touched_u;
    std::vector<int> blk_u;
    std::vector<int16_t> blk_src;
    std::vector<int> perm;

    out.entry_u.reserve((size_t)num_blocks * (nu / 4 + 16));
    out.entry_src.reserve((size_t)num_blocks * (nu / 4 + 16) * kJB);

    for (int b = 0; b < num_blocks; ++b) {
        blk_u.clear();
        blk_src.clear();
        next_same_u.clear();
        touched_u.clear();

        for (int p = 0; p < kJB; ++p) {
            const int j = out.jb_j[(size_t)b * kJB + p];
            if (j < 0) break;
            for (int i = 0; i < nl; ++i) {
                const int u = transpose ? h_map[(size_t)i * nl + j] : h_map[(size_t)j * nl + i];
                if (u < 0 || u >= nu) continue;
                int e = u_head[u];
                int prev = -1;
                while (e >= 0 && blk_src[(size_t)e * kJB + p] >= 0) {
                    prev = e;
                    e = next_same_u[e];
                }
                if (e < 0) {
                    e = (int)blk_u.size();
                    blk_u.push_back(u);
                    blk_src.resize((size_t)(e + 1) * kJB, (int16_t)-1);
                    next_same_u.push_back(-1);
                    if (prev >= 0) {
                        next_same_u[prev] = e;
                    } else {
                        u_head[u] = e;
                        touched_u.push_back(u);
                    }
                }
                blk_src[(size_t)e * kJB + p] = (int16_t)i;
            }
        }
        for (int u : touched_u) {
            u_head[u] = -1;
        }

        const int n_ent = (int)blk_u.size();
        perm.resize(n_ent);
        for (int e = 0; e < n_ent; ++e) perm[e] = e;
        std::sort(perm.begin(), perm.end(), [&](int a, int c) {
            return blk_u[a] < blk_u[c];
        });

        const int start_idx = (int)out.entry_u.size();
        out.entry_u.resize((size_t)start_idx + n_ent);
        out.entry_src.resize(((size_t)start_idx + n_ent) * kJB);
        for (int idx = 0; idx < n_ent; ++idx) {
            const int src_e = perm[idx];
            out.entry_u[start_idx + idx] = blk_u[src_e];
            std::memcpy(&out.entry_src[((size_t)start_idx + idx) * kJB],
                        &blk_src[(size_t)src_e * kJB],
                        (size_t)kJB * sizeof(int16_t));
        }
        out.jb_range[b] = make_int2(start_idx, start_idx + n_ent);
    }
}

void build_out_tiles_sparse_host(
    int n_edges, int nuo, const int* h_edge_src, const int* h_edge_uout,
    const std::vector<int>* bfs_dist,
    std::vector<int2>& pair_je, std::vector<OutTile>& tiles,
    std::vector<int>* tile_prefix) {
    pair_je.clear();
    tiles.clear();
    if (tile_prefix != nullptr) tile_prefix->clear();
    if (n_edges <= 0 || nuo <= 0) return;

    std::vector<int> counts(nuo, 0);
    for (int e = 0; e < n_edges; ++e) {
        const int u = h_edge_uout[e];
        if (u >= 0 && u < nuo) counts[u]++;
    }

    std::vector<int> offsets(nuo + 1, 0);
    for (int u = 0; u < nuo; ++u) {
        offsets[u + 1] = offsets[u] + counts[u];
    }

    pair_je.resize(offsets[nuo]);
    std::vector<int> cursor = offsets;
    for (int e = 0; e < n_edges; ++e) {
        const int u = h_edge_uout[e];
        if (u >= 0 && u < nuo) {
            pair_je[cursor[u]++] = make_int2(h_edge_src[e], e);
        }
    }

    if (bfs_dist != nullptr) {
        for (int u = 0; u < nuo; ++u) {
            if (counts[u] > 1) {
                std::sort(pair_je.begin() + offsets[u], pair_je.begin() + offsets[u + 1],
                          [&](const int2& a, const int2& b) {
                              return (*bfs_dist)[a.x] < (*bfs_dist)[b.x];
                          });
            }
        }
    }

    std::vector<int> tile_min_d;
    tiles.reserve((size_t)nuo + (size_t)offsets[nuo] / kGroupTileP + 16);
    if (bfs_dist != nullptr) tile_min_d.reserve((size_t)nuo + (size_t)offsets[nuo] / kGroupTileP + 16);

    for (int u = 0; u < nuo; ++u) {
        const int start = offsets[u];
        const int cnt = counts[u];
        for (int off = 0; off < cnt; off += kGroupTileP) {
            if (bfs_dist != nullptr) {
                const int md = (*bfs_dist)[pair_je[start + off].x];
                if (md >= kInfBfsDist) break; // sorted ascending; remaining chunks are unreachable
                tile_min_d.push_back(md);
            }
            const int chunk = (cnt - off < kGroupTileP) ? (cnt - off) : kGroupTileP;
            tiles.push_back(OutTile{u, start + off, chunk});
        }
    }

    if (bfs_dist != nullptr && !tiles.empty()) {
        std::vector<int> perm(tiles.size());
        for (size_t i = 0; i < tiles.size(); ++i) perm[i] = (int)i;
        std::sort(perm.begin(), perm.end(), [&](int a, int b) {
            if (tile_min_d[a] != tile_min_d[b]) return tile_min_d[a] < tile_min_d[b];
            return tiles[a].u < tiles[b].u;
        });
        std::vector<OutTile> sorted_tiles(tiles.size());
        int max_d = 0;
        for (size_t i = 0; i < perm.size(); ++i) {
            sorted_tiles[i] = tiles[perm[i]];
            if (tile_min_d[perm[i]] > max_d) max_d = tile_min_d[perm[i]];
        }
        tiles.swap(sorted_tiles);
        if (tile_prefix != nullptr) {
            tile_prefix->assign(max_d + 1, 0);
            for (int p : perm) {
                (*tile_prefix)[tile_min_d[p]]++;
            }
            for (int d = 1; d <= max_d; ++d) {
                (*tile_prefix)[d] += (*tile_prefix)[d - 1];
            }
        }
    }
}

void build_jblock_schedule_sparse_host(
    int nl, int nu, int n_edges, const int* h_in_off, const int* h_edge_u,
    const std::vector<int>* bfs_dist,
    JBlockScheduleHost& out, std::vector<int>* jb_prefix) {
    out = JBlockScheduleHost{};
    if (jb_prefix != nullptr) jb_prefix->clear();
    if (nl <= 0 || nu <= 0 || n_edges <= 0) return;

    uint32_t sample_mask = 0;
    if (nu > 64) {
        if (nl <= 200) sample_mask = 0;
        else if (nl <= 450) sample_mask = 1;
        else if (nl <= 700) sample_mask = 3;
        else if (nl <= 1050) sample_mask = 7;
        else sample_mask = 15;
    }

    // Pass 1: O(M) collection of sampled unique bonds per target atom j
    std::vector<int> last_j(nu, -1);
    std::vector<int> u_cnt(nu, 0);
    std::vector<int> j_offsets(nl + 1, 0);
    std::vector<int> j_u;
    j_u.reserve((size_t)n_edges / (size_t)(sample_mask + 1) + (size_t)nl * 2);

    for (int j = 0; j < nl; ++j) {
        j_offsets[j] = (int)j_u.size();
        const int e_beg = h_in_off[j];
        const int e_end = h_in_off[j + 1];
        for (int e = e_beg; e < e_end; ++e) {
            const int u = h_edge_u[e];
            if (u < 0 || u >= nu) continue;
            if (sample_mask != 0) {
                uint32_t hu = (uint32_t)u * 2654435761u;
                hu ^= hu >> 16;
                if ((hu & sample_mask) != 0) continue;
            }
            if (last_j[u] != j) {
                last_j[u] = j;
                u_cnt[u]++;
                j_u.push_back(u);
            }
        }
    }
    j_offsets[nl] = (int)j_u.size();

    // CSR u -> list of j
    std::vector<int> u_offsets(nu + 1, 0);
    for (int u = 0; u < nu; ++u) {
        u_offsets[u + 1] = u_offsets[u] + u_cnt[u];
    }
    std::vector<int> u_j(u_offsets[nu]);
    std::vector<int> u_cursor = u_offsets;
    for (int j = 0; j < nl; ++j) {
        for (int idx = j_offsets[j]; idx < j_offsets[j + 1]; ++idx) {
            const int u = j_u[idx];
            u_j[u_cursor[u]++] = j;
        }
    }

    // Greedy partitioning into blocks of <= kJB using touched_j to stay O(N + M)
    const int max_u_deg = (nl * 85) / 100 + 1;
    std::vector<uint8_t> used(nl, 0);
    std::vector<int> score(nl, 0);
    std::vector<int> touched_j;
    touched_j.reserve(nl);

    if (bfs_dist != nullptr) {
        std::vector<int> order_j;
        order_j.reserve(nl);
        int max_d = 0;
        for (int j = 0; j < nl; ++j) {
            const int d = (*bfs_dist)[j];
            if (d < kInfBfsDist) {
                order_j.push_back(j);
                if (d > max_d) max_d = d;
            }
        }
        std::sort(order_j.begin(), order_j.end(), [&](int a, int b) {
            if ((*bfs_dist)[a] != (*bfs_dist)[b]) return (*bfs_dist)[a] < (*bfs_dist)[b];
            return a < b;
        });

        out.jb_j.reserve((size_t)((order_j.size() / kJB) + max_d + 2) * kJB);
        out.jb_in_off.reserve((size_t)((order_j.size() / kJB) + max_d + 2) * kJB);
        std::vector<int> block_d;
        block_d.reserve(order_j.size() / kJB + max_d + 2);

        size_t next_pos = 0;
        for (size_t si = 0; si < order_j.size(); ++si) {
            const int seed = order_j[si];
            if (used[seed]) continue;
            const int d_seed = (*bfs_dist)[seed];
            used[seed] = 1;
            const int b_idx = (int)block_d.size();
            block_d.push_back(d_seed);
            out.jb_j.resize((size_t)(b_idx + 1) * kJB, -1);
            out.jb_in_off.resize((size_t)(b_idx + 1) * kJB, -1);
            out.jb_j[(size_t)b_idx * kJB + 0] = seed;
            out.jb_in_off[(size_t)b_idx * kJB + 0] = h_in_off[seed];

            touched_j.clear();
            for (int idx = j_offsets[seed]; idx < j_offsets[seed + 1]; ++idx) {
                const int u = j_u[idx];
                const int ub = u_offsets[u];
                const int ue = u_offsets[u + 1];
                if (ue - ub > max_u_deg) continue;
                for (int k = ub; k < ue; ++k) {
                    const int j2 = u_j[k];
                    if (!used[j2] && (*bfs_dist)[j2] == d_seed) {
                        if (score[j2] == 0) touched_j.push_back(j2);
                        score[j2]++;
                    }
                }
            }

            int top_cnt = 0;
            int top_j[kJB - 1];
            int top_s[kJB - 1];
            int min_idx = 0;
            for (int j2 : touched_j) {
                const int sc = score[j2];
                score[j2] = 0;
                if (top_cnt < kJB - 1) {
                    top_j[top_cnt] = j2;
                    top_s[top_cnt] = sc;
                    if (top_cnt == 0 || sc < top_s[min_idx]) min_idx = top_cnt;
                    top_cnt++;
                } else if (sc > top_s[min_idx]) {
                    top_j[min_idx] = j2;
                    top_s[min_idx] = sc;
                    min_idx = 0;
                    for (int t = 1; t < kJB - 1; ++t) {
                        if (top_s[t] < top_s[min_idx]) min_idx = t;
                    }
                }
            }
            for (int t = 0; t < top_cnt; ++t) {
                const int j2 = top_j[t];
                used[j2] = 1;
                out.jb_j[(size_t)b_idx * kJB + 1 + t] = j2;
                out.jb_in_off[(size_t)b_idx * kJB + 1 + t] = h_in_off[j2];
            }
            if (next_pos <= si) next_pos = si + 1;
            while (top_cnt < kJB - 1 && next_pos < order_j.size()) {
                const int j2 = order_j[next_pos];
                if ((*bfs_dist)[j2] != d_seed) break;
                next_pos++;
                if (used[j2]) continue;
                used[j2] = 1;
                out.jb_j[(size_t)b_idx * kJB + 1 + top_cnt] = j2;
                out.jb_in_off[(size_t)b_idx * kJB + 1 + top_cnt] = h_in_off[j2];
                top_cnt++;
            }
        }
        out.num_blocks = (int)block_d.size();
        out.jb_range.resize(out.num_blocks);
        if (jb_prefix != nullptr) {
            jb_prefix->assign(max_d + 1, 0);
            for (int d : block_d) (*jb_prefix)[d]++;
            for (int d = 1; d <= max_d; ++d) (*jb_prefix)[d] += (*jb_prefix)[d - 1];
        }
    } else {
        const int num_blocks = (nl + kJB - 1) / kJB;
        out.num_blocks = num_blocks;
        out.jb_j.assign((size_t)num_blocks * kJB, -1);
        out.jb_in_off.assign((size_t)num_blocks * kJB, -1);
        out.jb_range.resize(num_blocks);

        int b_idx = 0;
        int next_unused = 0;
        for (int seed = 0; seed < nl; ++seed) {
            if (used[seed]) continue;
            used[seed] = 1;
            out.jb_j[(size_t)b_idx * kJB + 0] = seed;
            out.jb_in_off[(size_t)b_idx * kJB + 0] = h_in_off[seed];

            touched_j.clear();
            for (int idx = j_offsets[seed]; idx < j_offsets[seed + 1]; ++idx) {
                const int u = j_u[idx];
                const int ub = u_offsets[u];
                const int ue = u_offsets[u + 1];
                if (ue - ub > max_u_deg) continue;
                for (int k = ub; k < ue; ++k) {
                    const int j2 = u_j[k];
                    if (!used[j2]) {
                        if (score[j2] == 0) touched_j.push_back(j2);
                        score[j2]++;
                    }
                }
            }

            int top_cnt = 0;
            int top_j[kJB - 1];
            int top_s[kJB - 1];
            int min_idx = 0;
            for (int j2 : touched_j) {
                const int sc = score[j2];
                score[j2] = 0;
                if (top_cnt < kJB - 1) {
                    top_j[top_cnt] = j2;
                    top_s[top_cnt] = sc;
                    if (top_cnt == 0 || sc < top_s[min_idx]) min_idx = top_cnt;
                    top_cnt++;
                } else if (sc > top_s[min_idx]) {
                    top_j[min_idx] = j2;
                    top_s[min_idx] = sc;
                    min_idx = 0;
                    for (int t = 1; t < kJB - 1; ++t) {
                        if (top_s[t] < top_s[min_idx]) min_idx = t;
                    }
                }
            }
            for (int t = 0; t < top_cnt; ++t) {
                const int j2 = top_j[t];
                used[j2] = 1;
                out.jb_j[(size_t)b_idx * kJB + 1 + t] = j2;
                out.jb_in_off[(size_t)b_idx * kJB + 1 + t] = h_in_off[j2];
            }
            while (top_cnt < kJB - 1 && next_unused < nl) {
                while (next_unused < nl && used[next_unused]) next_unused++;
                if (next_unused < nl) {
                    const int j2 = next_unused++;
                    used[j2] = 1;
                    out.jb_j[(size_t)b_idx * kJB + 1 + top_cnt] = j2;
                    out.jb_in_off[(size_t)b_idx * kJB + 1 + top_cnt] = h_in_off[j2];
                    top_cnt++;
                }
            }
            b_idx++;
        }
    }
    const int num_blocks = out.num_blocks;

    // Pass 2: build compact (u, local_edge_offset[0..kJB-1]) list per j_block
    std::vector<int> u_head(nu, -1);
    std::vector<int> next_same_u;
    std::vector<int> touched_u;
    std::vector<int> blk_u;
    std::vector<int16_t> blk_src;
    std::vector<int> perm;

    const size_t est_per_blk = (size_t)(n_edges / (num_blocks > 0 ? num_blocks : 1) + 16);
    out.entry_u.reserve((size_t)num_blocks * est_per_blk);
    out.entry_src.reserve((size_t)num_blocks * est_per_blk * kJB);

    for (int b = 0; b < num_blocks; ++b) {
        blk_u.clear();
        blk_src.clear();
        next_same_u.clear();
        touched_u.clear();

        for (int p = 0; p < kJB; ++p) {
            const int jp = out.jb_j[(size_t)b * kJB + p];
            if (jp < 0) break;
            const int e_beg = h_in_off[jp];
            const int e_end = h_in_off[jp + 1];
            for (int e = e_beg; e < e_end; ++e) {
                const int u = h_edge_u[e];
                if (u < 0 || u >= nu) continue;
                int ent = u_head[u];
                int prev = -1;
                while (ent >= 0 && blk_src[(size_t)ent * kJB + p] >= 0) {
                    prev = ent;
                    ent = next_same_u[ent];
                }
                if (ent < 0) {
                    ent = (int)blk_u.size();
                    blk_u.push_back(u);
                    blk_src.resize((size_t)(ent + 1) * kJB, (int16_t)-1);
                    next_same_u.push_back(-1);
                    if (prev >= 0) {
                        next_same_u[prev] = ent;
                    } else {
                        u_head[u] = ent;
                        touched_u.push_back(u);
                    }
                }
                blk_src[(size_t)ent * kJB + p] = (int16_t)(e - e_beg);
            }
        }
        for (int u : touched_u) {
            u_head[u] = -1;
        }

        const int n_ent = (int)blk_u.size();
        perm.resize(n_ent);
        for (int e = 0; e < n_ent; ++e) perm[e] = e;
        std::sort(perm.begin(), perm.end(), [&](int a, int c) {
            return blk_u[a] < blk_u[c];
        });

        const int start_idx = (int)out.entry_u.size();
        out.entry_u.resize((size_t)start_idx + n_ent);
        out.entry_src.resize(((size_t)start_idx + n_ent) * kJB);
        for (int idx = 0; idx < n_ent; ++idx) {
            const int src_e = perm[idx];
            out.entry_u[start_idx + idx] = blk_u[src_e];
            std::memcpy(&out.entry_src[((size_t)start_idx + idx) * kJB],
                        &blk_src[(size_t)src_e * kJB],
                        (size_t)kJB * sizeof(int16_t));
        }
        out.jb_range[b] = make_int2(start_idx, start_idx + n_ent);
    }
}

size_t compute_bond_smem_bytes(int lmxa, int no_st_m) {
    const int dim_m = 2 * lmxa + 1;
    const int plane_sz = dim_m * dim_m;
    const int h_stride = lmxa + 1;
    const size_t floats_part = (size_t)(((3 * plane_sz + (lmxa + 1)) + 1) & ~1);
    const size_t cplx_part = (size_t)2 * dim_m + (size_t)(no_st_m + 1) * h_stride;
    return floats_part * sizeof(float) + cplx_part * sizeof(cuFloatComplex);
}

int launch_incoming_step(
    int nr, int nlam, int km, int nl,
    const cuFloatComplex* d_src, const cuFloatComplex* d_factor,
    const cuFloatComplex* d_scale, const int* d_id_map,
    cuFloatComplex* d_dst) {
    const int in_threads = (km <= 192) ? 192 : ((km <= 256) ? 256 : ((km <= 384) ? 384 : 256));
    const int grid_r = (nr + kRowTile - 1) / kRowTile;
    const dim3 grid_in(nl, (km + in_threads - 1) / in_threads, grid_r);
    const size_t sh_bytes = (size_t)kTileI * nlam * kRowTile * sizeof(cuFloatComplex);
    kernel_incoming_scale<<<grid_in, in_threads, sh_bytes>>>(
        nr, nlam, km, nl, d_src, d_factor, d_scale, d_id_map, g_st.d_aty, d_dst);
    return check_cuda(cudaGetLastError(), "kernel_incoming_scale") ? 1 : 0;
}

int launch_incoming_jblock(
    int nr, int nlam, int km, int nl,
    const cuFloatComplex* d_src, const cuFloatComplex* d_factor,
    const cuFloatComplex* d_scale, const JBlockDev& jb,
    cuFloatComplex* d_dst) {
    const int lam_tile = (nlam <= 1) ? 1 : ((nlam < kLamTileMax) ? nlam : kLamTileMax);
    const int tile_k = (km <= 128) ? 128 : 192;
    const int row_tile = (nr <= 3) ? 3 : 6;
    const int grid_k = (km + tile_k - 1) / tile_k;
    const int grid_r = (nr + row_tile - 1) / row_tile;
    const dim3 grid(jb.num_blocks, grid_k, grid_r);
    const int threads = kJGroups * tile_k;
    const size_t sh_cplx = (size_t)lam_tile * tile_k + (size_t)kJB * lam_tile * row_tile;
    const size_t sh_meta = (size_t)(kJB + kJBatchEntries) * sizeof(int) +
                           (size_t)kJBatchEntries * kJB * sizeof(int16_t);
    const size_t sh_bytes = sh_cplx * sizeof(cuFloatComplex) + sh_meta;

    if (tile_k == 128 && row_tile == 3) {
        kernel_incoming_jblock<128, 3><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, nl, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else if (tile_k == 128 && row_tile == 6) {
        kernel_incoming_jblock<128, 6><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, nl, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else if (tile_k == 192 && row_tile == 3) {
        kernel_incoming_jblock<192, 3><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, nl, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else {
        kernel_incoming_jblock<192, 6><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, nl, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    }
    return check_cuda(cudaGetLastError(), "kernel_incoming_jblock") ? 1 : 0;
}

int launch_incoming_sparse(
    int nr, int nlam, int km, int nl,
    const cuFloatComplex* d_src, const cuFloatComplex* d_factor,
    const cuFloatComplex* d_scale, const int* d_in_off, const int* d_edge_u,
    cuFloatComplex* d_dst,
    int j_base = 0, int n_atoms = -1, int f_edge_base = -1) {
    const int n_blk = (n_atoms > 0) ? n_atoms : nl;
    if (n_blk <= 0) return 1;
    const int in_threads = (km <= 192) ? 192 : ((km <= 256) ? 256 : ((km <= 384) ? 384 : 256));
    const int grid_r = (nr + kRowTile - 1) / kRowTile;
    const dim3 grid_in(n_blk, (km + in_threads - 1) / in_threads, grid_r);
    const size_t sh_bytes = (size_t)kTileI * nlam * kRowTile * sizeof(cuFloatComplex);
    kernel_incoming_sparse<<<grid_in, in_threads, sh_bytes>>>(
        nr, nlam, km, j_base, f_edge_base, d_src, d_factor, d_scale, d_in_off, d_edge_u, g_st.d_aty, d_dst);
    return check_cuda(cudaGetLastError(), "kernel_incoming_sparse") ? 1 : 0;
}

int launch_incoming_jblock_sparse(
    int nr, int nlam, int km,
    const cuFloatComplex* d_src, const cuFloatComplex* d_factor,
    const cuFloatComplex* d_scale, const JBlockDev& jb,
    cuFloatComplex* d_dst, int active_blocks = -1) {
    const int nb = (active_blocks >= 0 && active_blocks < jb.num_blocks)
                       ? active_blocks
                       : jb.num_blocks;
    if (nb <= 0) return 1;
    const int lam_tile = (nlam <= 1) ? 1 : ((nlam < kLamTileMax) ? nlam : kLamTileMax);
    const int tile_k = (km <= 128) ? 128 : 192;
    const int row_tile = (nr <= 3) ? 3 : 6;
    const int grid_k = (km + tile_k - 1) / tile_k;
    const int grid_r = (nr + row_tile - 1) / row_tile;
    const dim3 grid(nb, grid_k, grid_r);
    const int threads = kJGroups * tile_k;
    const size_t sh_cplx = (size_t)lam_tile * tile_k + (size_t)kJB * lam_tile * row_tile;
    const size_t sh_meta = (size_t)(2 * kJB + kJBatchEntries) * sizeof(int) +
                           (size_t)kJBatchEntries * kJB * sizeof(int16_t);
    const size_t sh_bytes = sh_cplx * sizeof(cuFloatComplex) + sh_meta;

    if (tile_k == 128 && row_tile == 3) {
        kernel_incoming_jblock_sparse<128, 3><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_in_off, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else if (tile_k == 128 && row_tile == 6) {
        kernel_incoming_jblock_sparse<128, 6><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_in_off, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else if (tile_k == 192 && row_tile == 3) {
        kernel_incoming_jblock_sparse<192, 3><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_in_off, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    } else {
        kernel_incoming_jblock_sparse<192, 6><<<grid, threads, sh_bytes>>>(
            nr, nlam, km, lam_tile, d_src, d_factor, d_scale, g_st.d_aty,
            jb.d_jb_j, jb.d_jb_in_off, jb.d_jb_range, jb.d_entry_u, jb.d_entry_src, d_dst);
    }
    return check_cuda(cudaGetLastError(), "kernel_incoming_jblock_sparse") ? 1 : 0;
}

template <typename T>
void place_ptr(char* base, size_t& cursor, T*& ptr, size_t bytes) {
    if (base != nullptr) {
        ptr = reinterpret_cast<T*>(base + cursor);
    }
    cursor += align256(bytes > 0 ? bytes : 8);
}

size_t layout_state_arena(
    char* base, int low_vram_2buf, int pf_ord_on, int use_grouped,
    int nr, int nlam, int km, int nl, int nui, int nuo, int nprot,
    int cfd, int w_mu, int h_nu, size_t npairs, size_t ntiles,
    const JBlockScheduleHost& in_jb_h, int use_jb_in,
    const JBlockScheduleHost& out_jb_h, int use_jb_out,
    GpuEdgeState& st) {
    size_t cur = 0;
    const size_t sz_finu = (size_t)nui * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_foutu = (size_t)nuo * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_dk = (size_t)nprot * km * sizeof(cuFloatComplex);
    const size_t sz_s1 = (size_t)nl * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_state = (size_t)nl * nl * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_w = (size_t)nl * nr * km * sizeof(cuFloatComplex);
    const size_t sz_idx = (size_t)nl * nl * sizeof(int);
    const size_t sz_aty = (size_t)nl * sizeof(int);
    const size_t sz_cf = (size_t)cfd * cfd * cfd * sizeof(float);
    const size_t sz_exp2d = (size_t)cfd * cfd * sizeof(float);
    const size_t sz_lbd = (size_t)w_mu * h_nu * sizeof(int);
    const size_t nui_alloc = (size_t)(nui > 0 ? nui : 1);
    const size_t nuo_alloc = (size_t)(nuo > 0 ? nuo : 1);

    place_ptr(base, cur, st.d_finu, sz_finu);
    place_ptr(base, cur, st.d_foutu, sz_foutu);
    place_ptr(base, cur, st.d_dk, sz_dk);
    place_ptr(base, cur, st.d_tlk, sz_dk);
    place_ptr(base, cur, st.d_s1, sz_s1);
    place_ptr(base, cur, st.d_sold, sz_state);
    place_ptr(base, cur, st.d_snew, sz_state);
    if (!low_vram_2buf) {
        place_ptr(base, cur, st.d_q, sz_state);
        if (base != nullptr) st.d_tau_acc = nullptr;
    } else {
        if (base != nullptr) st.d_q = nullptr;
        place_ptr(base, cur, st.d_tau_acc, sz_w);
    }
    place_ptr(base, cur, st.d_w, sz_w);
    place_ptr(base, cur, st.d_idi, sz_idx);
    place_ptr(base, cur, st.d_ido, sz_idx);
    if (pf_ord_on || low_vram_2buf) {
        place_ptr(base, cur, st.d_mflush, sz_foutu);
        place_ptr(base, cur, st.d_ido_T, sz_idx);
    } else if (base != nullptr) {
        st.d_mflush = nullptr;
        st.d_ido_T = nullptr;
    }
    place_ptr(base, cur, st.d_aty, sz_aty);
    place_ptr(base, cur, st.d_cf, sz_cf);
    place_ptr(base, cur, st.d_expr, sz_exp2d);
    place_ptr(base, cur, st.d_expf, sz_exp2d);
    place_ptr(base, cur, st.d_lbd, sz_lbd);

    place_ptr(base, cur, st.d_in_th, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_ph, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_rho, nui_alloc * sizeof(cuFloatComplex));
    place_ptr(base, cur, st.d_in_rr, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_lmj, nui_alloc * sizeof(int));
    place_ptr(base, cur, st.d_in_nob, nui_alloc * sizeof(int));

    place_ptr(base, cur, st.d_out_th, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_ph, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_rho, nuo_alloc * sizeof(cuFloatComplex));
    place_ptr(base, cur, st.d_out_rr, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_lmj, nuo_alloc * sizeof(int));
    place_ptr(base, cur, st.d_out_nob, nuo_alloc * sizeof(int));

    if (use_grouped && ntiles > 0) {
        place_ptr(base, cur, st.d_pair_jl, npairs * sizeof(int2));
        place_ptr(base, cur, st.d_out_tiles, ntiles * sizeof(OutTile));
    }
    if (use_jb_in && in_jb_h.num_blocks > 0) {
        place_ptr(base, cur, st.in_jb.d_jb_j, in_jb_h.jb_j.size() * sizeof(int));
        place_ptr(base, cur, st.in_jb.d_jb_range, in_jb_h.jb_range.size() * sizeof(int2));
        place_ptr(base, cur, st.in_jb.d_entry_u, in_jb_h.entry_u.size() * sizeof(int));
        place_ptr(base, cur, st.in_jb.d_entry_src, in_jb_h.entry_src.size() * sizeof(int16_t));
    }
    if (use_jb_out && out_jb_h.num_blocks > 0) {
        place_ptr(base, cur, st.out_jb.d_jb_j, out_jb_h.jb_j.size() * sizeof(int));
        place_ptr(base, cur, st.out_jb.d_jb_range, out_jb_h.jb_range.size() * sizeof(int2));
        place_ptr(base, cur, st.out_jb.d_entry_u, out_jb_h.entry_u.size() * sizeof(int));
        place_ptr(base, cur, st.out_jb.d_entry_src, out_jb_h.entry_src.size() * sizeof(int16_t));
    }
    return cur;
}

size_t layout_sparse_arena(
    char* base, int low_vram_2buf, int pf_ord_on, int use_grouped, int stream_bonds, int bond_tile_cap, int n_emit_act,
    int nr, int nlam, int km, int nl, int n_edges, int nui, int nuo, int nprot,
    int cfd, int w_mu, int h_nu, size_t npairs, size_t ntiles,
    const JBlockScheduleHost& in_jb_h, int use_jb_in,
    const JBlockScheduleHost& out_jb_h, int use_jb_out,
    GpuEdgeState& st) {
    size_t cur = 0;
    const size_t sz_finu = stream_bonds ? 0ULL : ((size_t)nui * nlam * km * sizeof(cuFloatComplex));
    const size_t sz_foutu = stream_bonds ? 0ULL : ((size_t)nuo * nlam * km * sizeof(cuFloatComplex));
    const size_t sz_dk = (size_t)nprot * km * sizeof(cuFloatComplex);
    const size_t sz_s1 = (size_t)nl * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_state = (size_t)n_edges * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_w = (size_t)nl * nr * km * sizeof(cuFloatComplex);
    const size_t sz_aty = (size_t)nl * sizeof(int);
    const size_t sz_cf = (size_t)cfd * cfd * cfd * sizeof(float);
    const size_t sz_exp2d = (size_t)cfd * cfd * sizeof(float);
    const size_t sz_lbd = (size_t)w_mu * h_nu * sizeof(int);
    const size_t nui_alloc = (size_t)(nui > 0 ? nui : 1);
    const size_t nuo_alloc = (size_t)(nuo > 0 ? nuo : 1);

    if (!stream_bonds) {
        place_ptr(base, cur, st.d_finu, sz_finu);
        place_ptr(base, cur, st.d_foutu, sz_foutu);
        if (base != nullptr) {
            st.d_bond_tile = nullptr;
            st.d_tile_u = nullptr;
            st.d_emit_tile_pos = nullptr;
        }
    } else {
        if (base != nullptr) {
            st.d_finu = nullptr;
            st.d_foutu = nullptr;
        }
        const size_t sz_btile = (size_t)std::max(1, bond_tile_cap) * nlam * km * sizeof(cuFloatComplex);
        place_ptr(base, cur, st.d_bond_tile, sz_btile);
        place_ptr(base, cur, st.d_tile_u, (size_t)std::max(1, n_emit_act) * sizeof(int));
        place_ptr(base, cur, st.d_emit_tile_pos, (size_t)nl * sizeof(int));
    }
    place_ptr(base, cur, st.d_dk, sz_dk);
    place_ptr(base, cur, st.d_tlk, sz_dk);
    place_ptr(base, cur, st.d_s1, sz_s1);
    place_ptr(base, cur, st.d_sold, sz_state);
    place_ptr(base, cur, st.d_snew, sz_state);
    if (!low_vram_2buf) {
        place_ptr(base, cur, st.d_q, sz_state);
        if (base != nullptr) st.d_tau_acc = nullptr;
    } else {
        if (base != nullptr) st.d_q = nullptr;
        place_ptr(base, cur, st.d_tau_acc, sz_w);
    }
    place_ptr(base, cur, st.d_w, sz_w);
    if (!stream_bonds && (pf_ord_on || low_vram_2buf)) {
        place_ptr(base, cur, st.d_mflush, sz_foutu);
    } else if (base != nullptr) {
        st.d_mflush = nullptr;
    }
    if (base != nullptr) {
        st.d_idi = nullptr;
        st.d_ido = nullptr;
        st.d_ido_T = nullptr;
    }
    place_ptr(base, cur, st.d_aty, sz_aty);
    place_ptr(base, cur, st.d_in_off, (size_t)(nl + 1) * sizeof(int));
    place_ptr(base, cur, st.d_edge_src, (size_t)n_edges * sizeof(int));
    place_ptr(base, cur, st.d_edge_uin, (size_t)n_edges * sizeof(int));
    place_ptr(base, cur, st.d_edge_uout, (size_t)n_edges * sizeof(int));
    place_ptr(base, cur, st.d_emit_uin, (size_t)nl * sizeof(int));

    place_ptr(base, cur, st.d_cf, sz_cf);
    place_ptr(base, cur, st.d_expr, sz_exp2d);
    place_ptr(base, cur, st.d_expf, sz_exp2d);
    place_ptr(base, cur, st.d_lbd, sz_lbd);

    place_ptr(base, cur, st.d_in_th, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_ph, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_rho, nui_alloc * sizeof(cuFloatComplex));
    place_ptr(base, cur, st.d_in_rr, nui_alloc * sizeof(float));
    place_ptr(base, cur, st.d_in_lmj, nui_alloc * sizeof(int));
    place_ptr(base, cur, st.d_in_nob, nui_alloc * sizeof(int));

    place_ptr(base, cur, st.d_out_th, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_ph, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_rho, nuo_alloc * sizeof(cuFloatComplex));
    place_ptr(base, cur, st.d_out_rr, nuo_alloc * sizeof(float));
    place_ptr(base, cur, st.d_out_lmj, nuo_alloc * sizeof(int));
    place_ptr(base, cur, st.d_out_nob, nuo_alloc * sizeof(int));

    if (use_grouped && ntiles > 0) {
        place_ptr(base, cur, st.d_pair_jl, npairs * sizeof(int2));
        place_ptr(base, cur, st.d_out_tiles, ntiles * sizeof(OutTile));
    }
    if (use_jb_in && in_jb_h.num_blocks > 0) {
        place_ptr(base, cur, st.in_jb.d_jb_j, in_jb_h.jb_j.size() * sizeof(int));
        place_ptr(base, cur, st.in_jb.d_jb_in_off, in_jb_h.jb_in_off.size() * sizeof(int));
        place_ptr(base, cur, st.in_jb.d_jb_range, in_jb_h.jb_range.size() * sizeof(int2));
        place_ptr(base, cur, st.in_jb.d_entry_u, in_jb_h.entry_u.size() * sizeof(int));
        place_ptr(base, cur, st.in_jb.d_entry_src, in_jb_h.entry_src.size() * sizeof(int16_t));
    }
    if (use_jb_out && out_jb_h.num_blocks > 0) {
        place_ptr(base, cur, st.out_jb.d_jb_j, out_jb_h.jb_j.size() * sizeof(int));
        place_ptr(base, cur, st.out_jb.d_jb_in_off, out_jb_h.jb_in_off.size() * sizeof(int));
        place_ptr(base, cur, st.out_jb.d_jb_range, out_jb_h.jb_range.size() * sizeof(int2));
        place_ptr(base, cur, st.out_jb.d_entry_u, out_jb_h.entry_u.size() * sizeof(int));
        place_ptr(base, cur, st.out_jb.d_entry_src, out_jb_h.entry_src.size() * sizeof(int16_t));
    }
    return cur;
}

} // namespace

extern "C" {

int edgedp_gpu_is_built() {
    return 1;
}

void edgedp_gpu_free() {
    cleanup_device();
    cleanup_proj_pool();
}

void edgedp_gpu_sync() {
    cudaDeviceSynchronize();
}

int edgedp_gpu_init_v2(
    int nr, int nlam, int km, int lmxa, int nl, int nui, int nuo,
    int nprot, int iatl_c, int ispher, int pf_no, int pf_ord_on,
    int nl_m, int no_st_m, int n_mu_m, int n_nu_m,
    float thr, float phr,
    const float* h_in_th, const float* h_in_ph, const float* h_in_rho,
    const float* h_in_rr, const int* h_in_lmj, const int* h_in_nob,
    const float* h_out_th, const float* h_out_ph, const float* h_out_rho,
    const float* h_out_rr, const int* h_out_lmj, const int* h_out_nob,
    const float* h_cf, const float* h_expr, const float* h_expf, const int* h_lbd,
    const float* h_dk, const float* h_tlk,
    const int* h_idi, const int* h_ido, const int* h_aty,
    const float* h_s1, double max_gb) {
    cleanup_device();

    int dev_count = 0;
    cudaError_t err = cudaGetDeviceCount(&dev_count);
    if (err != cudaSuccess || dev_count <= 0) {
        std::printf("EDGEDP GPU: no CUDA device available (%s); falling back to CPU\n",
                    cudaGetErrorString(err));
        return 0;
    }

    size_t free_b = 0, total_b = 0;
    if (!check_cuda(cudaMemGetInfo(&free_b, &total_b), "cudaMemGetInfo")) {
        return 0;
    }

    const int cfd = 2 * nl_m - 1;
    const int w_mu = 2 * n_mu_m + 1;
    const int h_nu = n_nu_m + 1;

    const double avg_out_reuse = (double)nl * (double)(nl - 1) / (double)(nuo > 0 ? nuo : 1);
    const double avg_in_reuse = (double)nl * (double)(nl - 1) / (double)(nui > 0 ? nui : 1);
    int use_grouped = (avg_out_reuse >= 4.0 && nuo > 0) ? 1 : 0;
    const int use_jb_in = (avg_in_reuse >= 4.0 && nui > 0 && nl > 0 && nl <= 32767) ? 1 : 0;
    const int use_jb_out = (avg_out_reuse >= 4.0 && nuo > 0 && nl > 0 && nl <= 32767) ? 1 : 0;

    std::vector<int2> pair_jl;
    std::vector<OutTile> tiles;
    bool has_missing_offdiag = false;
    if (use_grouped) {
        build_out_tiles_host(nl, nuo, h_ido, pair_jl, tiles, has_missing_offdiag);
        if (tiles.empty()) use_grouped = 0;
    }

    JBlockScheduleHost in_jb_h;
    if (use_jb_in) {
        build_jblock_schedule_host(nl, nui, h_idi, false, in_jb_h);
    }
    JBlockScheduleHost out_jb_h;
    if (use_jb_out) {
        build_jblock_schedule_host(nl, nuo, h_ido, true, out_jb_h);
    }

    GpuEdgeState tmp_st{};
    const size_t arena_3buf = layout_state_arena(
        nullptr, 0, pf_ord_on, use_grouped, nr, nlam, km, nl, nui, nuo, nprot,
        cfd, w_mu, h_nu, pair_jl.size(), tiles.size(),
        in_jb_h, use_jb_in, out_jb_h, use_jb_out, tmp_st);
    const size_t arena_2buf = layout_state_arena(
        nullptr, 1, pf_ord_on, use_grouped, nr, nlam, km, nl, nui, nuo, nprot,
        cfd, w_mu, h_nu, pair_jl.size(), tiles.size(),
        in_jb_h, use_jb_in, out_jb_h, use_jb_out, tmp_st);
    const size_t reserve_b = 128ULL * 1024ULL * 1024ULL;

    int low_vram_2buf = (pf_ord_on != 0) ? 1 : 0;
    size_t arena_bytes = (pf_ord_on != 0) ? arena_2buf : arena_3buf;

    if (max_gb > 0.0 && (double)arena_bytes > max_gb * 1e9) {
        std::printf("EDGEDP GPU: needs %.1f MB, exceeds MSSPEC_EDGEDP_GPU_MAXGB=%.3f GB; falling back to CPU\n",
                    arena_bytes / 1e6, max_gb);
        return 0;
    }

    if (arena_bytes + reserve_b > free_b && g_proj_pool.d_arena != nullptr) {
        cleanup_proj_pool();
        if (!check_cuda(cudaMemGetInfo(&free_b, &total_b), "cudaMemGetInfo_retry")) {
            return 0;
        }
    }

    if (arena_bytes + reserve_b > free_b) {
        if (pf_ord_on == 0 && max_gb <= 0.0 && (arena_2buf + reserve_b <= free_b)) {
            low_vram_2buf = 1;
            arena_bytes = arena_2buf;
        } else {
            std::printf("EDGEDP GPU: needs %.1f MB (+128 MB reserve), free VRAM %.1f MB; falling back to CPU\n",
                        arena_bytes / 1e6, free_b / 1e6);
            return 0;
        }
    }

    if (!check_cuda(cudaMalloc(&g_st.d_arena, arena_bytes), "malloc d_arena")) {
        cleanup_device();
        return 0;
    }
    g_st.arena_bytes = arena_bytes;
    layout_state_arena(
        g_st.d_arena, low_vram_2buf, pf_ord_on, use_grouped, nr, nlam, km, nl, nui, nuo, nprot,
        cfd, w_mu, h_nu, pair_jl.size(), tiles.size(),
        in_jb_h, use_jb_in, out_jb_h, use_jb_out, g_st);

    g_st.nr = nr;
    g_st.nlam = nlam;
    g_st.km = km;
    g_st.lmxa = lmxa;
    g_st.nl = nl;
    g_st.nui = nui;
    g_st.nuo = nuo;
    g_st.nprot = nprot;
    g_st.iatl_c = iatl_c;
    g_st.ispher = ispher;
    g_st.pf_no = pf_no;
    g_st.pf_ord_on = pf_ord_on;
    g_st.nl_m = nl_m;
    g_st.no_st_m = no_st_m;
    g_st.n_mu_m = n_mu_m;
    g_st.n_nu_m = n_nu_m;
    g_st.use_grouped = use_grouped;
    g_st.low_vram_2buf = low_vram_2buf;
    g_st.has_stepped = 0;
    g_st.num_tiles = (int)tiles.size();
    g_st.npairs = (int)pair_jl.size();
    g_st.thr = thr;
    g_st.phr = phr;

    g_st.in_jb.enabled = (use_jb_in && in_jb_h.num_blocks > 0) ? 1 : 0;
    g_st.in_jb.num_blocks = in_jb_h.num_blocks;
    g_st.in_jb.num_entries = (int)in_jb_h.entry_u.size();

    g_st.out_jb.enabled = (use_jb_out && out_jb_h.num_blocks > 0) ? 1 : 0;
    g_st.out_jb.num_blocks = out_jb_h.num_blocks;
    g_st.out_jb.num_entries = (int)out_jb_h.entry_u.size();

    const size_t sz_finu = (size_t)nui * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_foutu = (size_t)nuo * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_dk = (size_t)nprot * km * sizeof(cuFloatComplex);
    const size_t sz_s1 = (size_t)nl * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_state = (size_t)nl * nl * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_idx = (size_t)nl * nl * sizeof(int);
    const size_t sz_aty = (size_t)nl * sizeof(int);
    const size_t sz_cf = (size_t)cfd * cfd * cfd * sizeof(float);
    const size_t sz_exp2d = (size_t)cfd * cfd * sizeof(float);
    const size_t sz_lbd = (size_t)w_mu * h_nu * sizeof(int);

    if (use_grouped && has_missing_offdiag) {
        if (!check_cuda(cudaMemset(g_st.d_sold, 0, sz_state), "memset d_sold_offdiag") ||
            !check_cuda(cudaMemset(g_st.d_snew, 0, sz_state), "memset d_snew_offdiag") ||
            (g_st.d_q != nullptr && !check_cuda(cudaMemset(g_st.d_q, 0, sz_state), "memset d_q_offdiag"))) {
            cleanup_device();
            return 0;
        }
    }

    if ((sz_finu > 0 && !check_cuda(cudaMemset(g_st.d_finu, 0, sz_finu), "memset d_finu")) ||
        (sz_foutu > 0 && !check_cuda(cudaMemset(g_st.d_foutu, 0, sz_foutu), "memset d_foutu")) ||
        !check_cuda(cudaMemcpy(g_st.d_dk, h_dk, sz_dk, cudaMemcpyHostToDevice), "cpy dk") ||
        !check_cuda(cudaMemcpy(g_st.d_tlk, h_tlk, sz_dk, cudaMemcpyHostToDevice), "cpy tlk") ||
        !check_cuda(cudaMemcpy(g_st.d_s1, h_s1, sz_s1, cudaMemcpyHostToDevice), "cpy s1") ||
        !check_cuda(cudaMemcpy(g_st.d_idi, h_idi, sz_idx, cudaMemcpyHostToDevice), "cpy idi") ||
        !check_cuda(cudaMemcpy(g_st.d_ido, h_ido, sz_idx, cudaMemcpyHostToDevice), "cpy ido") ||
        !check_cuda(cudaMemcpy(g_st.d_aty, h_aty, sz_aty, cudaMemcpyHostToDevice), "cpy aty") ||
        !check_cuda(cudaMemcpy(g_st.d_cf, h_cf, sz_cf, cudaMemcpyHostToDevice), "cpy cf") ||
        !check_cuda(cudaMemcpy(g_st.d_expr, h_expr, sz_exp2d, cudaMemcpyHostToDevice), "cpy expr") ||
        !check_cuda(cudaMemcpy(g_st.d_expf, h_expf, sz_exp2d, cudaMemcpyHostToDevice), "cpy expf") ||
        !check_cuda(cudaMemcpy(g_st.d_lbd, h_lbd, sz_lbd, cudaMemcpyHostToDevice), "cpy lbd")) {
        cleanup_device();
        return 0;
    }

    if (use_grouped && !tiles.empty()) {
        if (!check_cuda(cudaMemcpy(g_st.d_pair_jl, pair_jl.data(), pair_jl.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy pair_jl") ||
            !check_cuda(cudaMemcpy(g_st.d_out_tiles, tiles.data(), tiles.size() * sizeof(OutTile), cudaMemcpyHostToDevice), "cpy out_tiles")) {
            cleanup_device();
            return 0;
        }
    }

    if (g_st.in_jb.enabled) {
        if (!check_cuda(cudaMemcpy(g_st.in_jb.d_jb_j, in_jb_h.jb_j.data(), in_jb_h.jb_j.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy in_jb_j") ||
            !check_cuda(cudaMemcpy(g_st.in_jb.d_jb_range, in_jb_h.jb_range.data(), in_jb_h.jb_range.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy in_jb_range") ||
            (!in_jb_h.entry_u.empty() &&
             (!check_cuda(cudaMemcpy(g_st.in_jb.d_entry_u, in_jb_h.entry_u.data(), in_jb_h.entry_u.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy in_jb_u") ||
              !check_cuda(cudaMemcpy(g_st.in_jb.d_entry_src, in_jb_h.entry_src.data(), in_jb_h.entry_src.size() * sizeof(int16_t), cudaMemcpyHostToDevice), "cpy in_jb_src")))) {
            cleanup_device();
            return 0;
        }
    }

    if (g_st.out_jb.enabled) {
        if (!check_cuda(cudaMemcpy(g_st.out_jb.d_jb_j, out_jb_h.jb_j.data(), out_jb_h.jb_j.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy out_jb_j") ||
            !check_cuda(cudaMemcpy(g_st.out_jb.d_jb_range, out_jb_h.jb_range.data(), out_jb_h.jb_range.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy out_jb_range") ||
            (!out_jb_h.entry_u.empty() &&
             (!check_cuda(cudaMemcpy(g_st.out_jb.d_entry_u, out_jb_h.entry_u.data(), out_jb_h.entry_u.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy out_jb_u") ||
              !check_cuda(cudaMemcpy(g_st.out_jb.d_entry_src, out_jb_h.entry_src.data(), out_jb_h.entry_src.size() * sizeof(int16_t), cudaMemcpyHostToDevice), "cpy out_jb_src")))) {
            cleanup_device();
            return 0;
        }
    }

    if (nui > 0) {
        if (!check_cuda(cudaMemcpy(g_st.d_in_th, h_in_th, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_th") ||
            !check_cuda(cudaMemcpy(g_st.d_in_ph, h_in_ph, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_ph") ||
            !check_cuda(cudaMemcpy(g_st.d_in_rho, h_in_rho, (size_t)nui * sizeof(cuFloatComplex), cudaMemcpyHostToDevice), "cpy in_rho") ||
            !check_cuda(cudaMemcpy(g_st.d_in_rr, h_in_rr, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_rr") ||
            !check_cuda(cudaMemcpy(g_st.d_in_lmj, h_in_lmj, (size_t)nui * sizeof(int), cudaMemcpyHostToDevice), "cpy in_lmj") ||
            !check_cuda(cudaMemcpy(g_st.d_in_nob, h_in_nob, (size_t)nui * sizeof(int), cudaMemcpyHostToDevice), "cpy in_nob")) {
            cleanup_device();
            return 0;
        }
    }

    if (nuo > 0) {
        if (!check_cuda(cudaMemcpy(g_st.d_out_th, h_out_th, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_th") ||
            !check_cuda(cudaMemcpy(g_st.d_out_ph, h_out_ph, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_ph") ||
            !check_cuda(cudaMemcpy(g_st.d_out_rho, h_out_rho, (size_t)nuo * sizeof(cuFloatComplex), cudaMemcpyHostToDevice), "cpy out_rho") ||
            !check_cuda(cudaMemcpy(g_st.d_out_rr, h_out_rr, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_rr") ||
            !check_cuda(cudaMemcpy(g_st.d_out_lmj, h_out_lmj, (size_t)nuo * sizeof(int), cudaMemcpyHostToDevice), "cpy out_lmj") ||
            !check_cuda(cudaMemcpy(g_st.d_out_nob, h_out_nob, (size_t)nuo * sizeof(int), cudaMemcpyHostToDevice), "cpy out_nob")) {
            cleanup_device();
            return 0;
        }
    }

    const size_t bond_smem = compute_bond_smem_bytes(lmxa, no_st_m);
    if (bond_smem > 48000) {
        if (!check_cuda(cudaFuncSetAttribute(kernel_build_bonds, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)bond_smem), "smem_attr_bonds") ||
            !check_cuda(cudaFuncSetAttribute(kernel_build_mflush, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)bond_smem), "smem_attr_mflush")) {
            cleanup_device();
            return 0;
        }
    }

    cudaEvent_t ev0{}, ev1{};
    cudaEventCreate(&ev0);
    cudaEventCreate(&ev1);
    cudaEventRecord(ev0);

    if (nui > 0) {
        kernel_build_bonds<<<nui, 32, bond_smem>>>(
            1, nui, nlam, km, lmxa, no_st_m, ispher, thr, phr, cfd, n_mu_m, w_mu,
            g_st.d_in_th, g_st.d_in_ph, g_st.d_in_rho, g_st.d_in_rr,
            g_st.d_in_lmj, g_st.d_in_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
            nullptr, g_st.d_finu);
        if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_in")) {
            cleanup_device();
            return 0;
        }
    }

    if (nuo > 0) {
        kernel_build_bonds<<<nuo, 32, bond_smem>>>(
            2, nuo, nlam, km, lmxa, no_st_m, ispher, thr, phr, cfd, n_mu_m, w_mu,
            g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho, g_st.d_out_rr,
            g_st.d_out_lmj, g_st.d_out_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
            nullptr, g_st.d_foutu);
        if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_out")) {
            cleanup_device();
            return 0;
        }
    }

    if (pf_ord_on || low_vram_2buf) {
        if (sz_foutu > 0 && !check_cuda(cudaMemset(g_st.d_mflush, 0, sz_foutu), "memset d_mflush")) {
            cleanup_device();
            return 0;
        }
        if (nuo > 0) {
            kernel_build_mflush<<<nuo, 32, bond_smem>>>(
                nuo, nlam, km, lmxa, no_st_m, ispher, pf_no, cfd, n_mu_m, w_mu,
                g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho,
                g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                nullptr, g_st.d_mflush);
            if (!check_cuda(cudaGetLastError(), "kernel_build_mflush_init")) {
                cleanup_device();
                return 0;
            }
        }
        const int tot_idx = nl * nl;
        kernel_transpose_int<<<(tot_idx + 255) / 256, 256>>>(nl, g_st.d_ido, g_st.d_ido_T);
        if (!check_cuda(cudaGetLastError(), "kernel_transpose_int_init")) {
            cleanup_device();
            return 0;
        }
    }

    cudaEventRecord(ev1);
    if (!check_cuda(cudaEventSynchronize(ev1), "sync init_v2")) {
        cudaEventDestroy(ev0);
        cudaEventDestroy(ev1);
        cleanup_device();
        return 0;
    }
    float ms_bonds = 0.0f;
    cudaEventElapsedTime(&ms_bonds, ev0, ev1);
    cudaEventDestroy(ev0);
    cudaEventDestroy(ev1);

    cudaDeviceProp prop{};
    cudaGetDeviceProperties(&prop, 0);
    std::printf(
        "EDGEDP GPU: %s (%.1f MB VRAM of %.1f MB free, %s outgoing%s + %s incoming%s, gpu_bonds %.2f ms)\n",
        prop.name, arena_bytes / 1e6, free_b / 1e6,
        g_st.use_grouped ? "bond-grouped" : "W-cached",
        g_st.use_grouped ? "" : " fallback",
        g_st.in_jb.enabled ? "jblock" : "direct",
        g_st.low_vram_2buf ? " [2-buf low-VRAM]" : "",
        ms_bonds);

    g_st.active = 1;
    return 1;
}

int edgedp_gpu_init_sparse(
    int nr, int nlam, int km, int lmxa, int nl, int n_edges, int max_deg_in,
    int nui, int nuo, int nprot, int iatl_c, int ispher, int pf_no, int pf_ord_on,
    int nl_m, int no_st_m, int n_mu_m, int n_nu_m,
    float thr, float phr,
    const float* h_in_th, const float* h_in_ph, const float* h_in_rho,
    const float* h_in_rr, const int* h_in_lmj, const int* h_in_nob,
    const float* h_out_th, const float* h_out_ph, const float* h_out_rho,
    const float* h_out_rr, const int* h_out_lmj, const int* h_out_nob,
    const float* h_cf, const float* h_expr, const float* h_expf, const int* h_lbd,
    const float* h_dk, const float* h_tlk,
    const int* h_in_off, const int* h_edge_src, const int* h_edge_uin,
    const int* h_edge_uout, const int* h_emit_uin, const int* h_aty,
    const float* h_s1, double max_gb, int ndif) {
    cleanup_device();
    if (nl <= 0 || n_edges <= 0) return 0;

    int dev_count = 0;
    cudaError_t err = cudaGetDeviceCount(&dev_count);
    if (err != cudaSuccess || dev_count <= 0) {
        std::printf("EDGEDP GPU: no CUDA device available (%s); falling back to CPU\n",
                    cudaGetErrorString(err));
        return 0;
    }

    size_t free_b = 0, total_b = 0;
    if (!check_cuda(cudaMemGetInfo(&free_b, &total_b), "cudaMemGetInfo_sp")) {
        return 0;
    }

    const int cfd = 2 * nl_m - 1;
    const int w_mu = 2 * n_mu_m + 1;
    const int h_nu = n_nu_m + 1;

    int bfs_prune = 1;
    if (const char* env_bfs = std::getenv("MSSPEC_EDGEDP_BFS_PRUNE")) {
        if (env_bfs[0] == '0') bfs_prune = 0;
    }
    if (iatl_c < 0 || iatl_c >= nl) bfs_prune = 0;

    std::vector<int> bfs_dist;
    if (bfs_prune) {
        compute_bfs_distances_sparse(nl, n_edges, iatl_c, h_in_off, h_edge_src, bfs_dist);
    }

    float opt_tau = 0.0f;
    if (const char* env_tau = std::getenv("MSSPEC_EDGEDP_OPT_TAU")) {
        const float v = std::strtof(env_tau, nullptr);
        if (v > 0.0f) opt_tau = v;
    }
    float lmax_cut = 0.0f;
    if (const char* env_lmax = std::getenv("MSSPEC_EDGEDP_LMAX")) {
        const float v = std::strtof(env_lmax, nullptr);
        if (v > 0.0f) lmax_cut = v;
    }

    std::vector<float> opt_dist, phys_dist;
    if (bfs_prune && ndif >= 2 && opt_tau > 0.0f) {
        compute_dijkstra_sparse(nl, n_edges, iatl_c, h_in_off, h_edge_src, h_edge_uout,
                                h_out_rr, h_out_rho, 1, opt_dist);
    }
    if (bfs_prune && ndif >= 2 && lmax_cut > 0.0f) {
        compute_dijkstra_sparse(nl, n_edges, iatl_c, h_in_off, h_edge_src, h_edge_uout,
                                h_out_rr, h_out_rho, 0, phys_dist);
    }

    int nl_w = nl;
    int n_edges_w = n_edges;
    int max_deg_in_w = max_deg_in;
    int iatl_w = iatl_c;
    const int* w_in_off = h_in_off;
    const int* w_edge_src = h_edge_src;
    const int* w_edge_uin = h_edge_uin;
    const int* w_edge_uout = h_edge_uout;
    const int* w_emit_uin = h_emit_uin;
    const int* w_aty = h_aty;
    const float* w_s1 = h_s1;
    const std::vector<int>* w_bfs = bfs_prune ? &bfs_dist : nullptr;

    std::vector<int> old_to_new, new_to_old;
    std::vector<int> in_off_act, edge_src_act, edge_uin_act, edge_uout_act;
    std::vector<int> emit_uin_act, aty_act, bfs_dist_act;
    std::vector<float> s1_act;

    if (bfs_prune && ndif >= 2) {
        old_to_new.assign(nl, -1);
        new_to_old.reserve(nl);
        for (int u = 0; u < nl; ++u) {
            const bool ok_bfs = (bfs_dist[u] <= ndif);
            const bool ok_opt = (opt_tau <= 0.0f) || (opt_dist[u] <= opt_tau);
            const bool ok_lmax = (lmax_cut <= 0.0f) || (phys_dist[u] <= lmax_cut);
            if (ok_bfs && ok_opt && ok_lmax) {
                old_to_new[u] = (int)new_to_old.size();
                new_to_old.push_back(u);
            }
        }
        const int nl_act = (int)new_to_old.size();
        auto keep_edge = [&](int e) -> bool {
            const int src = h_edge_src[e];
            if (src < 0 || src >= nl) return false;
            if (bfs_dist[src] >= ndif || old_to_new[src] < 0) return false;
            const int uo = h_edge_uout[e];
            if (opt_tau > 0.0f) {
                const float w_opt = std::fmax(0.0f, h_out_rho[2 * (size_t)uo + 1]);
                if (opt_dist[src] + w_opt > opt_tau) return false;
            }
            if (lmax_cut > 0.0f) {
                const float w_rr = std::fmax(0.0f, h_out_rr[uo]);
                if (phys_dist[src] + w_rr > lmax_cut) return false;
            }
            return true;
        };
        int n_edges_act = 0;
        if (nl_act > 0) {
            for (int a = 0; a < nl_act; ++a) {
                const int old_u = new_to_old[a];
                for (int e = h_in_off[old_u]; e < h_in_off[old_u + 1]; ++e) {
                    if (keep_edge(e)) ++n_edges_act;
                }
            }
        }
        if (nl_act > 0 && n_edges_act > 0 && (nl_act < nl || n_edges_act < n_edges)) {
            in_off_act.assign(nl_act + 1, 0);
            edge_src_act.reserve(n_edges_act);
            edge_uin_act.reserve(n_edges_act);
            edge_uout_act.reserve(n_edges_act);
            emit_uin_act.resize(nl_act);
            aty_act.resize(nl_act);
            bfs_dist_act.resize(nl_act);
            const size_t s1_atom_floats = (size_t)nlam * nr * 2;
            s1_act.resize((size_t)nl_act * s1_atom_floats);
            max_deg_in_w = 0;
            for (int a = 0; a < nl_act; ++a) {
                const int old_u = new_to_old[a];
                in_off_act[a] = (int)edge_src_act.size();
                for (int e = h_in_off[old_u]; e < h_in_off[old_u + 1]; ++e) {
                    if (keep_edge(e)) {
                        edge_src_act.push_back(old_to_new[h_edge_src[e]]);
                        edge_uin_act.push_back(h_edge_uin[e]);
                        edge_uout_act.push_back(h_edge_uout[e]);
                    }
                }
                const int cur_deg = (int)edge_src_act.size() - in_off_act[a];
                if (cur_deg > max_deg_in_w) max_deg_in_w = cur_deg;
                emit_uin_act[a] = h_emit_uin[old_u];
                aty_act[a] = h_aty[old_u];
                bfs_dist_act[a] = bfs_dist[old_u];
                std::memcpy(
                    s1_act.data() + (size_t)a * s1_atom_floats,
                    h_s1 + (size_t)old_u * s1_atom_floats,
                    s1_atom_floats * sizeof(float));
            }
            in_off_act[nl_act] = (int)edge_src_act.size();

            nl_w = nl_act;
            n_edges_w = n_edges_act;
            iatl_w = old_to_new[iatl_c];
            w_in_off = in_off_act.data();
            w_edge_src = edge_src_act.data();
            w_edge_uin = edge_uin_act.data();
            w_edge_uout = edge_uout_act.data();
            w_emit_uin = emit_uin_act.data();
            w_aty = aty_act.data();
            w_s1 = s1_act.data();
            w_bfs = &bfs_dist_act;
        } else {
            new_to_old.clear();
        }
    }

    int force_stream = 0;
    if (const char* env_st = std::getenv("MSSPEC_EDGEDP_STREAM")) {
        if (env_st[0] == '1') force_stream = 1;
    }

    const size_t reserve_b = 128ULL * 1024ULL * 1024ULL;
    const size_t stored_bond_bytes = (size_t)(nui + nuo) * nlam * km * sizeof(cuFloatComplex);
    const bool stored_bond_too_big = force_stream ||
        (stored_bond_bytes + reserve_b > free_b) ||
        (max_gb > 0.0 && (double)stored_bond_bytes > max_gb * 1e9);

    int use_grouped = 0;
    int use_jb_in = 0;
    int use_jb_out = 0;
    std::vector<int2> pair_je;
    std::vector<OutTile> tiles;
    std::vector<int> out_tile_prefix;
    JBlockScheduleHost in_jb_h;
    std::vector<int> in_jb_prefix;
    JBlockScheduleHost out_jb_h;
    std::vector<int> out_jb_prefix;

    if (!stored_bond_too_big) {
        const double avg_out_reuse = (nuo > 0) ? (double)n_edges_w / (double)nuo : 0.0;
        const double avg_in_reuse = (nui > 0) ? (double)n_edges_w / (double)nui : 0.0;
        use_grouped = (avg_out_reuse >= 4.0 && nuo > 0) ? 1 : 0;
        use_jb_in = (avg_in_reuse >= 4.0 && nui > 0 && max_deg_in_w <= 32767) ? 1 : 0;
        use_jb_out = (avg_out_reuse >= 4.0 && nuo > 0 && max_deg_in_w <= 32767) ? 1 : 0;

        if (use_grouped) {
            build_out_tiles_sparse_host(
                n_edges_w, nuo, w_edge_src, w_edge_uout,
                w_bfs,
                pair_je, tiles,
                bfs_prune ? &out_tile_prefix : nullptr);
            if (tiles.empty() && !bfs_prune) use_grouped = 0;
        }
        if (use_jb_in) {
            build_jblock_schedule_sparse_host(
                nl_w, nui, n_edges_w, w_in_off, w_edge_uin,
                w_bfs,
                in_jb_h,
                bfs_prune ? &in_jb_prefix : nullptr);
        }
        if (use_jb_out) {
            build_jblock_schedule_sparse_host(
                nl_w, nuo, n_edges_w, w_in_off, w_edge_uout,
                w_bfs,
                out_jb_h,
                bfs_prune ? &out_jb_prefix : nullptr);
        }
    }

    GpuEdgeState tmp_st{};
    int stream_bonds = 0;
    int bond_tile_cap = 0;
    std::vector<int> emit_u_list;
    std::vector<int> emit_tile_pos;
    std::vector<EdgeAtomTile> stream_atom_tiles;

    int low_vram_2buf = (pf_ord_on != 0) ? 1 : 0;
    size_t arena_bytes = 0;
    size_t arena_3buf = 0;
    size_t arena_2buf = 0;

    if (!stored_bond_too_big) {
        arena_3buf = layout_sparse_arena(
            nullptr, 0, pf_ord_on, use_grouped, 0, 0, 0, nr, nlam, km, nl_w, n_edges_w, nui, nuo, nprot,
            cfd, w_mu, h_nu, pair_je.size(), tiles.size(),
            in_jb_h, use_jb_in, out_jb_h, use_jb_out, tmp_st);
        arena_2buf = layout_sparse_arena(
            nullptr, 1, pf_ord_on, use_grouped, 0, 0, 0, nr, nlam, km, nl_w, n_edges_w, nui, nuo, nprot,
            cfd, w_mu, h_nu, pair_je.size(), tiles.size(),
            in_jb_h, use_jb_in, out_jb_h, use_jb_out, tmp_st);
        arena_bytes = (pf_ord_on != 0) ? arena_2buf : arena_3buf;
    }

    if ((arena_bytes + reserve_b > free_b || stored_bond_too_big) && g_proj_pool.d_arena != nullptr) {
        cleanup_proj_pool();
        if (!check_cuda(cudaMemGetInfo(&free_b, &total_b), "cudaMemGetInfo_sp_retry")) {
            return 0;
        }
    }

    const bool over_cap_stored = !stored_bond_too_big && (max_gb > 0.0 && (double)arena_bytes > max_gb * 1e9);
    const bool over_vram_stored = !stored_bond_too_big && (arena_bytes + reserve_b > free_b);
    if (!stored_bond_too_big && (over_cap_stored || over_vram_stored)) {
        const bool ok_cap2 = (max_gb <= 0.0 || (double)arena_2buf <= max_gb * 1e9);
        const bool ok_vram2 = (arena_2buf + reserve_b <= free_b);
        if (pf_ord_on == 0 && ok_cap2 && ok_vram2) {
            low_vram_2buf = 1;
            arena_bytes = arena_2buf;
        } else {
            stream_bonds = 1;
        }
    } else if (stored_bond_too_big) {
        stream_bonds = 1;
    }

    if (stream_bonds) {
        use_grouped = 0;
        use_jb_in = 0;
        use_jb_out = 0;
        pair_je.clear();
        tiles.clear();
        out_tile_prefix.clear();
        in_jb_h = JBlockScheduleHost{};
        in_jb_prefix.clear();
        out_jb_h = JBlockScheduleHost{};
        out_jb_prefix.clear();

        emit_tile_pos.assign(nl_w, -1);
        emit_u_list.reserve(nl_w);
        for (int a = 0; a < nl_w; ++a) {
            if (w_emit_uin[a] >= 0) {
                emit_tile_pos[a] = (int)emit_u_list.size();
                emit_u_list.push_back(w_emit_uin[a]);
            }
        }
        const int n_emit_act = (int)emit_u_list.size();
        const int min_tile = std::max(max_deg_in_w, std::max(1, n_emit_act));
        bool found_stream = false;
        const int cands[] = {32768, 16384, 8192, 4096, min_tile};
        for (int buf_try = (pf_ord_on != 0) ? 1 : 0; buf_try <= 1 && !found_stream; ++buf_try) {
            for (int c : cands) {
                const int cap = std::max(c, min_tile);
                const size_t cand_bytes = layout_sparse_arena(
                    nullptr, buf_try, pf_ord_on, 0, 1, cap, n_emit_act,
                    nr, nlam, km, nl_w, n_edges_w, nui, nuo, nprot,
                    cfd, w_mu, h_nu, 0, 0, in_jb_h, 0, out_jb_h, 0, tmp_st);
                const bool ok_c = (max_gb <= 0.0 || (double)cand_bytes <= max_gb * 1e9);
                const bool ok_v = (cand_bytes + reserve_b <= free_b);
                if (ok_c && ok_v) {
                    low_vram_2buf = buf_try;
                    bond_tile_cap = cap;
                    arena_bytes = cand_bytes;
                    found_stream = true;
                    break;
                }
            }
        }
        if (!found_stream) {
            std::printf("EDGEDP GPU: sparse-stream needs too much VRAM (free %.1f MB); falling back to CPU\n",
                        free_b / 1e6);
            return 0;
        }

        // Partition atoms [0..nl_w) into contiguous incoming-edge batches <= bond_tile_cap
        int j0 = 0;
        while (j0 < nl_w) {
            int j1 = j0 + 1;
            const int e0 = w_in_off[j0];
            while (j1 < nl_w && (w_in_off[j1 + 1] - e0) <= bond_tile_cap) {
                ++j1;
            }
            stream_atom_tiles.push_back(EdgeAtomTile{j0, j1, e0, w_in_off[j1]});
            j0 = j1;
        }
    }

    if (!check_cuda(cudaMalloc(&g_st.d_arena, arena_bytes), "malloc d_arena_sp")) {
        cleanup_device();
        return 0;
    }
    g_st.arena_bytes = arena_bytes;
    layout_sparse_arena(
        g_st.d_arena, low_vram_2buf, pf_ord_on, use_grouped, stream_bonds, bond_tile_cap, (int)emit_u_list.size(),
        nr, nlam, km, nl_w, n_edges_w, nui, nuo, nprot,
        cfd, w_mu, h_nu, pair_je.size(), tiles.size(),
        in_jb_h, use_jb_in, out_jb_h, use_jb_out, g_st);

    g_st.is_sparse = 1;
    g_st.stream_bonds = stream_bonds;
    g_st.bond_tile_cap = bond_tile_cap;
    g_st.n_emit_act = (int)emit_u_list.size();
    g_st.stream_atom_tiles.swap(stream_atom_tiles);
    g_st.nr = nr;
    g_st.nlam = nlam;
    g_st.km = km;
    g_st.lmxa = lmxa;
    g_st.nl = nl_w;
    g_st.nl_orig = nl;
    g_st.n_edges = n_edges_w;
    g_st.nui = nui;
    g_st.nuo = nuo;
    g_st.nprot = nprot;
    g_st.iatl_c = iatl_w;
    g_st.ispher = ispher;
    g_st.pf_no = pf_no;
    g_st.pf_ord_on = pf_ord_on;
    g_st.nl_m = nl_m;
    g_st.no_st_m = no_st_m;
    g_st.n_mu_m = n_mu_m;
    g_st.n_nu_m = n_nu_m;
    g_st.use_grouped = use_grouped;
    g_st.low_vram_2buf = low_vram_2buf;
    g_st.has_stepped = 0;
    g_st.bfs_prune = bfs_prune;
    g_st.max_kord = 0;
    g_st.num_tiles = (int)tiles.size();
    g_st.npairs = (int)pair_je.size();
    g_st.thr = thr;
    g_st.phr = phr;
    g_st.out_tile_prefix.swap(out_tile_prefix);
    g_st.in_jb_prefix.swap(in_jb_prefix);
    g_st.out_jb_prefix.swap(out_jb_prefix);
    g_st.new_to_old.swap(new_to_old);

    g_st.in_jb.enabled = (use_jb_in && in_jb_h.num_blocks > 0) ? 1 : 0;
    g_st.in_jb.num_blocks = in_jb_h.num_blocks;
    g_st.in_jb.num_entries = (int)in_jb_h.entry_u.size();

    g_st.out_jb.enabled = (use_jb_out && out_jb_h.num_blocks > 0) ? 1 : 0;
    g_st.out_jb.num_blocks = out_jb_h.num_blocks;
    g_st.out_jb.num_entries = (int)out_jb_h.entry_u.size();

    const size_t sz_finu = (size_t)nui * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_foutu = (size_t)nuo * nlam * km * sizeof(cuFloatComplex);
    const size_t sz_dk = (size_t)nprot * km * sizeof(cuFloatComplex);
    const size_t sz_s1 = (size_t)nl_w * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_aty = (size_t)nl_w * sizeof(int);
    const size_t sz_cf = (size_t)cfd * cfd * cfd * sizeof(float);
    const size_t sz_exp2d = (size_t)cfd * cfd * sizeof(float);
    const size_t sz_lbd = (size_t)w_mu * h_nu * sizeof(int);
    const size_t sz_state = (size_t)n_edges_w * nlam * nr * sizeof(cuFloatComplex);
    const size_t sz_w = (size_t)nl_w * nr * km * sizeof(cuFloatComplex);

    if (bfs_prune) {
        if ((sz_state > 0 && !check_cuda(cudaMemset(g_st.d_sold, 0, sz_state), "memset d_sold_sp")) ||
            (sz_state > 0 && !check_cuda(cudaMemset(g_st.d_snew, 0, sz_state), "memset d_snew_sp")) ||
            (sz_w > 0 && !check_cuda(cudaMemset(g_st.d_w, 0, sz_w), "memset d_w_sp")) ||
            (!low_vram_2buf && sz_state > 0 && !check_cuda(cudaMemset(g_st.d_q, 0, sz_state), "memset d_q_sp")) ||
            (low_vram_2buf && sz_w > 0 && !check_cuda(cudaMemset(g_st.d_tau_acc, 0, sz_w), "memset d_tau_acc_sp"))) {
            cleanup_device();
            return 0;
        }
    }

    if ((!stream_bonds && sz_finu > 0 && !check_cuda(cudaMemset(g_st.d_finu, 0, sz_finu), "memset d_finu_sp")) ||
        (!stream_bonds && sz_foutu > 0 && !check_cuda(cudaMemset(g_st.d_foutu, 0, sz_foutu), "memset d_foutu_sp")) ||
        !check_cuda(cudaMemcpy(g_st.d_dk, h_dk, sz_dk, cudaMemcpyHostToDevice), "cpy dk_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_tlk, h_tlk, sz_dk, cudaMemcpyHostToDevice), "cpy tlk_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_s1, w_s1, sz_s1, cudaMemcpyHostToDevice), "cpy s1_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_aty, w_aty, sz_aty, cudaMemcpyHostToDevice), "cpy aty_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_in_off, w_in_off, (size_t)(nl_w + 1) * sizeof(int), cudaMemcpyHostToDevice), "cpy in_off") ||
        !check_cuda(cudaMemcpy(g_st.d_edge_src, w_edge_src, (size_t)n_edges_w * sizeof(int), cudaMemcpyHostToDevice), "cpy edge_src") ||
        !check_cuda(cudaMemcpy(g_st.d_edge_uin, w_edge_uin, (size_t)n_edges_w * sizeof(int), cudaMemcpyHostToDevice), "cpy edge_uin") ||
        !check_cuda(cudaMemcpy(g_st.d_edge_uout, w_edge_uout, (size_t)n_edges_w * sizeof(int), cudaMemcpyHostToDevice), "cpy edge_uout") ||
        !check_cuda(cudaMemcpy(g_st.d_emit_uin, w_emit_uin, (size_t)nl_w * sizeof(int), cudaMemcpyHostToDevice), "cpy emit_uin") ||
        !check_cuda(cudaMemcpy(g_st.d_cf, h_cf, sz_cf, cudaMemcpyHostToDevice), "cpy cf_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_expr, h_expr, sz_exp2d, cudaMemcpyHostToDevice), "cpy expr_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_expf, h_expf, sz_exp2d, cudaMemcpyHostToDevice), "cpy expf_sp") ||
        !check_cuda(cudaMemcpy(g_st.d_lbd, h_lbd, sz_lbd, cudaMemcpyHostToDevice), "cpy lbd_sp")) {
        cleanup_device();
        return 0;
    }

    if (stream_bonds) {
        if ((!emit_u_list.empty() &&
             !check_cuda(cudaMemcpy(g_st.d_tile_u, emit_u_list.data(), emit_u_list.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy tile_u_sp")) ||
            !check_cuda(cudaMemcpy(g_st.d_emit_tile_pos, emit_tile_pos.data(), (size_t)nl_w * sizeof(int), cudaMemcpyHostToDevice), "cpy emit_pos_sp")) {
            cleanup_device();
            return 0;
        }
    }

    if (use_grouped && !tiles.empty()) {
        if (!check_cuda(cudaMemcpy(g_st.d_pair_jl, pair_je.data(), pair_je.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy pair_je") ||
            !check_cuda(cudaMemcpy(g_st.d_out_tiles, tiles.data(), tiles.size() * sizeof(OutTile), cudaMemcpyHostToDevice), "cpy out_tiles_sp")) {
            cleanup_device();
            return 0;
        }
    }

    if (g_st.in_jb.enabled) {
        if (!check_cuda(cudaMemcpy(g_st.in_jb.d_jb_j, in_jb_h.jb_j.data(), in_jb_h.jb_j.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy in_jb_j_sp") ||
            !check_cuda(cudaMemcpy(g_st.in_jb.d_jb_in_off, in_jb_h.jb_in_off.data(), in_jb_h.jb_in_off.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy in_jb_off_sp") ||
            !check_cuda(cudaMemcpy(g_st.in_jb.d_jb_range, in_jb_h.jb_range.data(), in_jb_h.jb_range.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy in_jb_range_sp") ||
            (!in_jb_h.entry_u.empty() &&
             (!check_cuda(cudaMemcpy(g_st.in_jb.d_entry_u, in_jb_h.entry_u.data(), in_jb_h.entry_u.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy in_jb_u_sp") ||
              !check_cuda(cudaMemcpy(g_st.in_jb.d_entry_src, in_jb_h.entry_src.data(), in_jb_h.entry_src.size() * sizeof(int16_t), cudaMemcpyHostToDevice), "cpy in_jb_src_sp")))) {
            cleanup_device();
            return 0;
        }
    }

    if (g_st.out_jb.enabled) {
        if (!check_cuda(cudaMemcpy(g_st.out_jb.d_jb_j, out_jb_h.jb_j.data(), out_jb_h.jb_j.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy out_jb_j_sp") ||
            !check_cuda(cudaMemcpy(g_st.out_jb.d_jb_in_off, out_jb_h.jb_in_off.data(), out_jb_h.jb_in_off.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy out_jb_off_sp") ||
            !check_cuda(cudaMemcpy(g_st.out_jb.d_jb_range, out_jb_h.jb_range.data(), out_jb_h.jb_range.size() * sizeof(int2), cudaMemcpyHostToDevice), "cpy out_jb_range_sp") ||
            (!out_jb_h.entry_u.empty() &&
             (!check_cuda(cudaMemcpy(g_st.out_jb.d_entry_u, out_jb_h.entry_u.data(), out_jb_h.entry_u.size() * sizeof(int), cudaMemcpyHostToDevice), "cpy out_jb_u_sp") ||
              !check_cuda(cudaMemcpy(g_st.out_jb.d_entry_src, out_jb_h.entry_src.data(), out_jb_h.entry_src.size() * sizeof(int16_t), cudaMemcpyHostToDevice), "cpy out_jb_src_sp")))) {
            cleanup_device();
            return 0;
        }
    }

    if (nui > 0) {
        if (!check_cuda(cudaMemcpy(g_st.d_in_th, h_in_th, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_th_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_in_ph, h_in_ph, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_ph_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_in_rho, h_in_rho, (size_t)nui * sizeof(cuFloatComplex), cudaMemcpyHostToDevice), "cpy in_rho_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_in_rr, h_in_rr, (size_t)nui * sizeof(float), cudaMemcpyHostToDevice), "cpy in_rr_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_in_lmj, h_in_lmj, (size_t)nui * sizeof(int), cudaMemcpyHostToDevice), "cpy in_lmj_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_in_nob, h_in_nob, (size_t)nui * sizeof(int), cudaMemcpyHostToDevice), "cpy in_nob_sp")) {
            cleanup_device();
            return 0;
        }
    }

    if (nuo > 0) {
        if (!check_cuda(cudaMemcpy(g_st.d_out_th, h_out_th, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_th_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_out_ph, h_out_ph, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_ph_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_out_rho, h_out_rho, (size_t)nuo * sizeof(cuFloatComplex), cudaMemcpyHostToDevice), "cpy out_rho_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_out_rr, h_out_rr, (size_t)nuo * sizeof(float), cudaMemcpyHostToDevice), "cpy out_rr_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_out_lmj, h_out_lmj, (size_t)nuo * sizeof(int), cudaMemcpyHostToDevice), "cpy out_lmj_sp") ||
            !check_cuda(cudaMemcpy(g_st.d_out_nob, h_out_nob, (size_t)nuo * sizeof(int), cudaMemcpyHostToDevice), "cpy out_nob_sp")) {
            cleanup_device();
            return 0;
        }
    }

    const size_t bond_smem = compute_bond_smem_bytes(lmxa, no_st_m);
    if (bond_smem > 48000) {
        if (!check_cuda(cudaFuncSetAttribute(kernel_build_bonds, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)bond_smem), "smem_attr_bonds_sp") ||
            !check_cuda(cudaFuncSetAttribute(kernel_build_mflush, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)bond_smem), "smem_attr_mflush_sp")) {
            cleanup_device();
            return 0;
        }
    }

    cudaEvent_t ev0{}, ev1{};
    cudaEventCreate(&ev0);
    cudaEventCreate(&ev1);
    cudaEventRecord(ev0);

    if (!stream_bonds && nui > 0) {
        kernel_build_bonds<<<nui, 32, bond_smem>>>(
            1, nui, nlam, km, lmxa, no_st_m, ispher, thr, phr, cfd, n_mu_m, w_mu,
            g_st.d_in_th, g_st.d_in_ph, g_st.d_in_rho, g_st.d_in_rr,
            g_st.d_in_lmj, g_st.d_in_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
            nullptr, g_st.d_finu);
        if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_in_sp")) {
            cleanup_device();
            return 0;
        }
    }

    if (!stream_bonds && nuo > 0) {
        kernel_build_bonds<<<nuo, 32, bond_smem>>>(
            2, nuo, nlam, km, lmxa, no_st_m, ispher, thr, phr, cfd, n_mu_m, w_mu,
            g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho, g_st.d_out_rr,
            g_st.d_out_lmj, g_st.d_out_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
            nullptr, g_st.d_foutu);
        if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_out_sp")) {
            cleanup_device();
            return 0;
        }
    }

    if (!stream_bonds && (pf_ord_on || low_vram_2buf)) {
        if (sz_foutu > 0 && !check_cuda(cudaMemset(g_st.d_mflush, 0, sz_foutu), "memset d_mflush_sp")) {
            cleanup_device();
            return 0;
        }
        if (nuo > 0) {
            kernel_build_mflush<<<nuo, 32, bond_smem>>>(
                nuo, nlam, km, lmxa, no_st_m, ispher, pf_no, cfd, n_mu_m, w_mu,
                g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho,
                g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                nullptr, g_st.d_mflush);
            if (!check_cuda(cudaGetLastError(), "kernel_build_mflush_init_sp")) {
                cleanup_device();
                return 0;
            }
        }
    }

    cudaEventRecord(ev1);
    if (!check_cuda(cudaEventSynchronize(ev1), "sync init_sparse")) {
        cudaEventDestroy(ev0);
        cudaEventDestroy(ev1);
        cleanup_device();
        return 0;
    }
    float ms_bonds = 0.0f;
    cudaEventElapsedTime(&ms_bonds, ev0, ev1);
    cudaEventDestroy(ev0);
    cudaEventDestroy(ev1);

    cudaDeviceProp prop{};
    cudaGetDeviceProperties(&prop, 0);
    char bfs_tag[160] = "";
    if (g_st.bfs_prune) {
        char opt_sub[64] = "";
        if (opt_tau > 0.0f && lmax_cut > 0.0f) {
            std::snprintf(opt_sub, sizeof(opt_sub), " opt-tau=%.2f lmax=%.1fA", opt_tau, lmax_cut);
        } else if (opt_tau > 0.0f) {
            std::snprintf(opt_sub, sizeof(opt_sub), " opt-tau=%.2f", opt_tau);
        } else if (lmax_cut > 0.0f) {
            std::snprintf(opt_sub, sizeof(opt_sub), " lmax=%.1fA", lmax_cut);
        }
        if (!g_st.new_to_old.empty()) {
            std::snprintf(bfs_tag, sizeof(bfs_tag), " [bfs-prune %d/%d atoms, %d/%d edges%s]",
                          g_st.nl, g_st.nl_orig, g_st.n_edges, n_edges, opt_sub);
        } else {
            std::snprintf(bfs_tag, sizeof(bfs_tag), " [bfs-prune%s]", opt_sub);
        }
    }
    std::printf(
        "EDGEDP GPU: %s (%.1f MB VRAM of %.1f MB free, %s outgoing%s + %s incoming%s%s%s, gpu_bonds %.2f ms)\n",
        prop.name, arena_bytes / 1e6, free_b / 1e6,
        stream_bonds ? "tiled-stream" : (g_st.use_grouped ? "bond-grouped" : "W-cached"),
        stream_bonds ? "" : (g_st.use_grouped ? "" : " fallback"),
        stream_bonds ? "tiled-stream" : (g_st.in_jb.enabled ? "jblock" : "direct"),
        g_st.low_vram_2buf ? " [2-buf low-VRAM]" : "",
        stream_bonds ? " [sparse-stream]" : " [sparse]",
        bfs_tag,
        ms_bonds);

    g_st.active = 1;
    return 1;
}

static int stream_build_and_incoming(
    int is_in_bonds, const cuFloatComplex* d_src, const cuFloatComplex* d_scale, cuFloatComplex* d_dst) {
    const int nr = g_st.nr;
    const int nlam = g_st.nlam;
    const int km = g_st.km;
    const int lmxa = g_st.lmxa;
    const int nl = g_st.nl;
    const int cfd = 2 * g_st.nl_m - 1;
    const int w_mu = 2 * g_st.n_mu_m + 1;
    const size_t bond_smem = compute_bond_smem_bytes(lmxa, g_st.no_st_m);

    for (const EdgeAtomTile& tile : g_st.stream_atom_tiles) {
        const int n_atoms_tile = tile.j1 - tile.j0;
        const int n_tile = tile.e1 - tile.e0;
        if (n_atoms_tile <= 0) continue;
        if (n_tile > 0) {
            const size_t zero_bytes = (size_t)n_tile * nlam * km * sizeof(cuFloatComplex);
            if (!check_cuda(cudaMemset(g_st.d_bond_tile, 0, zero_bytes), "memset d_bond_tile_in")) {
                return 0;
            }
            if (is_in_bonds) {
                kernel_build_bonds<<<n_tile, 32, bond_smem>>>(
                    1, n_tile, nlam, km, lmxa, g_st.no_st_m, g_st.ispher, g_st.thr, g_st.phr,
                    cfd, g_st.n_mu_m, w_mu,
                    g_st.d_in_th, g_st.d_in_ph, g_st.d_in_rho, g_st.d_in_rr,
                    g_st.d_in_lmj, g_st.d_in_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                    g_st.d_edge_uin + tile.e0, g_st.d_bond_tile);
                if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_stream_in")) return 0;
            } else {
                kernel_build_mflush<<<n_tile, 32, bond_smem>>>(
                    n_tile, nlam, km, lmxa, g_st.no_st_m, g_st.ispher, g_st.pf_no,
                    cfd, g_st.n_mu_m, w_mu,
                    g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho,
                    g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                    g_st.d_edge_uout + tile.e0, g_st.d_bond_tile);
                if (!check_cuda(cudaGetLastError(), "kernel_build_mflush_stream")) return 0;
            }
        }
        if (!launch_incoming_sparse(nr, nlam, km, nl, d_src, g_st.d_bond_tile, d_scale,
                                    g_st.d_in_off, is_in_bonds ? g_st.d_edge_uin : g_st.d_edge_uout,
                                    d_dst, tile.j0, n_atoms_tile, tile.e0)) {
            return 0;
        }
    }
    return 1;
}

int edgedp_gpu_step_v2(
    int kord, float wren_re, float wren_im, int flush_ord, float* h_tau_ord) {
    if (!g_st.active) return 0;

    const int nr = g_st.nr;
    const int nlam = g_st.nlam;
    const int km = g_st.km;
    const int nl = g_st.nl;
    const int grid_r = (nr + kRowTile - 1) / kRowTile;
    const int in_threads = (km <= 192) ? 192 : ((km <= 256) ? 256 : ((km <= 384) ? 384 : 256));
    const dim3 grid_in(nl, (km + in_threads - 1) / in_threads, grid_r);
    const int init_q = (kord == 2) ? 1 : 0;
    g_st.has_stepped = 1;

    if (g_st.is_sparse) {
        if (kord > g_st.max_kord) g_st.max_kord = kord;
        if (g_st.stream_bonds) {
            const int cfd = 2 * g_st.nl_m - 1;
            const int w_mu = 2 * g_st.n_mu_m + 1;
            const size_t bond_smem = compute_bond_smem_bytes(g_st.lmxa, g_st.no_st_m);
            if (kord == 2) {
                if (g_st.n_emit_act > 0) {
                    const size_t zb = (size_t)g_st.n_emit_act * nlam * km * sizeof(cuFloatComplex);
                    if (!check_cuda(cudaMemset(g_st.d_bond_tile, 0, zb), "memset d_bond_tile_o2")) {
                        cleanup_device();
                        return 0;
                    }
                    kernel_build_bonds<<<g_st.n_emit_act, 32, bond_smem>>>(
                        1, g_st.n_emit_act, nlam, km, g_st.lmxa, g_st.no_st_m, g_st.ispher, g_st.thr, g_st.phr,
                        cfd, g_st.n_mu_m, w_mu,
                        g_st.d_in_th, g_st.d_in_ph, g_st.d_in_rho, g_st.d_in_rr,
                        g_st.d_in_lmj, g_st.d_in_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                        g_st.d_tile_u, g_st.d_bond_tile);
                    if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_stream_o2")) {
                        cleanup_device();
                        return 0;
                    }
                }
                const size_t sh_bytes = (size_t)nlam * kRowTile * sizeof(cuFloatComplex);
                kernel_incoming_order2_sparse<<<grid_in, in_threads, sh_bytes>>>(
                    nr, nlam, km, g_st.d_s1, g_st.d_bond_tile, g_st.d_dk,
                    g_st.d_emit_tile_pos, g_st.d_aty, g_st.d_w);
                if (!check_cuda(cudaGetLastError(), "kernel_incoming_order2_sparse_stream")) {
                    cleanup_device();
                    return 0;
                }
            } else {
                if (!stream_build_and_incoming(1, g_st.d_sold, g_st.d_dk, g_st.d_w)) {
                    cleanup_device();
                    return 0;
                }
            }

            for (int e0 = 0; e0 < g_st.n_edges; e0 += g_st.bond_tile_cap) {
                const int e1 = std::min(g_st.n_edges, e0 + g_st.bond_tile_cap);
                const int n_tile = e1 - e0;
                const size_t zb = (size_t)n_tile * nlam * km * sizeof(cuFloatComplex);
                if (!check_cuda(cudaMemset(g_st.d_bond_tile, 0, zb), "memset d_bond_tile_out")) {
                    cleanup_device();
                    return 0;
                }
                kernel_build_bonds<<<n_tile, 32, bond_smem>>>(
                    2, n_tile, nlam, km, g_st.lmxa, g_st.no_st_m, g_st.ispher, g_st.thr, g_st.phr,
                    cfd, g_st.n_mu_m, w_mu,
                    g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho, g_st.d_out_rr,
                    g_st.d_out_lmj, g_st.d_out_nob, g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                    g_st.d_edge_uout + e0, g_st.d_bond_tile);
                if (!check_cuda(cudaGetLastError(), "kernel_build_bonds_stream_out")) {
                    cleanup_device();
                    return 0;
                }
                const dim3 grid_out((n_tile + 3) / 4, grid_r);
                kernel_outgoing_sparse_direct<<<grid_out, 128>>>(
                    nr, nlam, km, e0, e1, 1, init_q, wren_re, wren_im,
                    g_st.d_w, g_st.d_bond_tile, g_st.d_edge_src, g_st.d_edge_uout,
                    g_st.d_snew, g_st.d_q);
                if (!check_cuda(cudaGetLastError(), "kernel_outgoing_sparse_direct_stream")) {
                    cleanup_device();
                    return 0;
                }
            }

            if ((flush_ord && h_tau_ord != nullptr) || g_st.low_vram_2buf) {
                if (!stream_build_and_incoming(0, g_st.d_snew, g_st.d_tlk, g_st.d_w)) {
                    cleanup_device();
                    return 0;
                }
                if (flush_ord && h_tau_ord != nullptr) {
                    if (!copy_w_to_host_uncompact(g_st.d_w, h_tau_ord, "cpy tau_ord_sp_st")) {
                        cleanup_device();
                        return 0;
                    }
                }
                if (g_st.low_vram_2buf) {
                    const size_t n_w_elems = (size_t)nl * nr * km;
                    const int acc_blocks = (int)((n_w_elems + 255) / 256);
                    kernel_accum_tau<<<acc_blocks, 256>>>(
                        n_w_elems, init_q, wren_re, wren_im, g_st.d_w, g_st.d_tau_acc);
                    if (!check_cuda(cudaGetLastError(), "kernel_accum_tau_sp_st")) {
                        cleanup_device();
                        return 0;
                    }
                }
            }

            std::swap(g_st.d_sold, g_st.d_snew);
            return 1;
        }

        if (kord == 2) {
            const size_t sh_bytes = (size_t)nlam * kRowTile * sizeof(cuFloatComplex);
            kernel_incoming_order2_sparse<<<grid_in, in_threads, sh_bytes>>>(
                nr, nlam, km, g_st.d_s1, g_st.d_finu, g_st.d_dk,
                g_st.d_emit_uin, g_st.d_aty, g_st.d_w);
            if (!check_cuda(cudaGetLastError(), "kernel_incoming_order2_sparse")) {
                cleanup_device();
                return 0;
            }
        } else if (g_st.in_jb.enabled) {
            const int active_in = g_st.bfs_prune
                ? prefix_count(g_st.in_jb_prefix, kord - 1, g_st.in_jb.num_blocks)
                : g_st.in_jb.num_blocks;
            if (!launch_incoming_jblock_sparse(nr, nlam, km, g_st.d_sold, g_st.d_finu,
                                               g_st.d_dk, g_st.in_jb, g_st.d_w, active_in)) {
                cleanup_device();
                return 0;
            }
        } else {
            if (!launch_incoming_sparse(nr, nlam, km, nl, g_st.d_sold, g_st.d_finu,
                                        g_st.d_dk, g_st.d_in_off, g_st.d_edge_uin, g_st.d_w)) {
                cleanup_device();
                return 0;
            }
        }

        if (g_st.use_grouped) {
            const int active_tiles = g_st.bfs_prune
                ? prefix_count(g_st.out_tile_prefix, kord - 1, g_st.num_tiles)
                : g_st.num_tiles;
            if (active_tiles > 0) {
                const dim3 grid_out(active_tiles, grid_r);
                kernel_outgoing_bond_grouped_sparse<<<grid_out, kGroupThreads>>>(
                    nr, nlam, km, active_tiles, init_q, wren_re, wren_im,
                    g_st.d_w, g_st.d_foutu, g_st.d_pair_jl, g_st.d_out_tiles,
                    g_st.d_snew, g_st.d_q);
                if (!check_cuda(cudaGetLastError(), "kernel_outgoing_bond_grouped_sparse")) {
                    cleanup_device();
                    return 0;
                }
            }
        } else {
            const dim3 grid_out((g_st.n_edges + 3) / 4, grid_r);
            kernel_outgoing_sparse_direct<<<grid_out, 128>>>(
                nr, nlam, km, 0, g_st.n_edges, 0, init_q, wren_re, wren_im,
                g_st.d_w, g_st.d_foutu, g_st.d_edge_src, g_st.d_edge_uout,
                g_st.d_snew, g_st.d_q);
            if (!check_cuda(cudaGetLastError(), "kernel_outgoing_sparse_direct")) {
                cleanup_device();
                return 0;
            }
        }

        if ((flush_ord && g_st.d_mflush != nullptr && h_tau_ord != nullptr) || g_st.low_vram_2buf) {
            const int active_out = g_st.bfs_prune
                ? prefix_count(g_st.out_jb_prefix, kord, g_st.out_jb.num_blocks)
                : g_st.out_jb.num_blocks;
            const int ok_fl = g_st.out_jb.enabled
                ? launch_incoming_jblock_sparse(nr, nlam, km, g_st.d_snew, g_st.d_mflush,
                                                g_st.d_tlk, g_st.out_jb, g_st.d_w, active_out)
                : launch_incoming_sparse(nr, nlam, km, nl, g_st.d_snew, g_st.d_mflush,
                                         g_st.d_tlk, g_st.d_in_off, g_st.d_edge_uout, g_st.d_w);
            if (!ok_fl) {
                cleanup_device();
                return 0;
            }
            if (flush_ord && h_tau_ord != nullptr) {
                if (!copy_w_to_host_uncompact(g_st.d_w, h_tau_ord, "cpy tau_ord_sp")) {
                    cleanup_device();
                    return 0;
                }
            }
            if (g_st.low_vram_2buf) {
                const size_t n_w_elems = (size_t)nl * nr * km;
                const int acc_blocks = (int)((n_w_elems + 255) / 256);
                kernel_accum_tau<<<acc_blocks, 256>>>(
                    n_w_elems, init_q, wren_re, wren_im, g_st.d_w, g_st.d_tau_acc);
                if (!check_cuda(cudaGetLastError(), "kernel_accum_tau_sp")) {
                    cleanup_device();
                    return 0;
                }
            }
        }

        std::swap(g_st.d_sold, g_st.d_snew);
        return 1;
    }

    if (kord == 2) {
        const size_t sh_bytes = (size_t)nlam * kRowTile * sizeof(cuFloatComplex);
        kernel_incoming_order2<<<grid_in, in_threads, sh_bytes>>>(
            nr, nlam, km, nl, g_st.iatl_c,
            g_st.d_s1, g_st.d_finu, g_st.d_dk, g_st.d_idi, g_st.d_aty, g_st.d_w);
        if (!check_cuda(cudaGetLastError(), "kernel_incoming_order2")) {
            cleanup_device();
            return 0;
        }
    } else if (g_st.in_jb.enabled) {
        if (!launch_incoming_jblock(nr, nlam, km, nl, g_st.d_sold, g_st.d_finu,
                                    g_st.d_dk, g_st.in_jb, g_st.d_w)) {
            cleanup_device();
            return 0;
        }
    } else {
        if (!launch_incoming_step(nr, nlam, km, nl, g_st.d_sold, g_st.d_finu,
                                  g_st.d_dk, g_st.d_idi, g_st.d_w)) {
            cleanup_device();
            return 0;
        }
    }

    if (g_st.use_grouped) {
        const dim3 grid_out(g_st.num_tiles, grid_r);
        kernel_outgoing_bond_grouped<<<grid_out, kGroupThreads>>>(
            nr, nlam, km, nl, g_st.num_tiles, init_q, wren_re, wren_im,
            g_st.d_w, g_st.d_foutu, g_st.d_pair_jl, g_st.d_out_tiles,
            g_st.d_snew, g_st.d_q);
        if (!check_cuda(cudaGetLastError(), "kernel_outgoing_bond_grouped")) {
            cleanup_device();
            return 0;
        }
    } else {
        const int tile_k = min(km, 64);
        const dim3 grid_out(nl, (nl + kTileL - 1) / kTileL, grid_r);
        const size_t sh_out = (size_t)kRowTile * tile_k * sizeof(cuFloatComplex);
        kernel_outgoing_accum<<<grid_out, kOutThreads, sh_out>>>(
            nr, nlam, km, nl, tile_k, init_q, wren_re, wren_im,
            g_st.d_w, g_st.d_foutu, g_st.d_ido, g_st.d_snew, g_st.d_q);
        if (!check_cuda(cudaGetLastError(), "kernel_outgoing_accum")) {
            cleanup_device();
            return 0;
        }
    }

    if ((flush_ord && g_st.d_mflush != nullptr && g_st.d_ido_T != nullptr && h_tau_ord != nullptr) || g_st.low_vram_2buf) {
        const int ok_fl = g_st.out_jb.enabled
            ? launch_incoming_jblock(nr, nlam, km, nl, g_st.d_snew, g_st.d_mflush,
                                     g_st.d_tlk, g_st.out_jb, g_st.d_w)
            : launch_incoming_step(nr, nlam, km, nl, g_st.d_snew, g_st.d_mflush,
                                   g_st.d_tlk, g_st.d_ido_T, g_st.d_w);
        if (!ok_fl) {
            cleanup_device();
            return 0;
        }
        if (flush_ord && h_tau_ord != nullptr) {
            const size_t sz_w = (size_t)nl * nr * km * sizeof(cuFloatComplex);
            if (!check_cuda(cudaMemcpy(h_tau_ord, g_st.d_w, sz_w, cudaMemcpyDeviceToHost), "cpy tau_ord")) {
                cleanup_device();
                return 0;
            }
        }
        if (g_st.low_vram_2buf) {
            const size_t n_w_elems = (size_t)nl * nr * km;
            const int acc_blocks = (int)((n_w_elems + 255) / 256);
            kernel_accum_tau<<<acc_blocks, 256>>>(
                n_w_elems, init_q, wren_re, wren_im, g_st.d_w, g_st.d_tau_acc);
            if (!check_cuda(cudaGetLastError(), "kernel_accum_tau")) {
                cleanup_device();
                return 0;
            }
        }
    }

    std::swap(g_st.d_sold, g_st.d_snew);
    return 1;
}

int edgedp_gpu_flush_tau(float* h_tau_add) {
    if (!g_st.active || h_tau_add == nullptr) return 0;

    const int nr = g_st.nr;
    const int nlam = g_st.nlam;
    const int km = g_st.km;
    const int lmxa = g_st.lmxa;
    const int nl = g_st.nl;
    const int nuo = g_st.nuo;
    const int cfd = 2 * g_st.nl_m - 1;
    const int w_mu = 2 * g_st.n_mu_m + 1;
    const int nl_host = (g_st.is_sparse && g_st.nl_orig > 0) ? g_st.nl_orig : nl;
    const size_t sz_w_host = (size_t)nl_host * nr * km * sizeof(cuFloatComplex);

    if (!g_st.has_stepped) {
        std::memset(h_tau_add, 0, sz_w_host);
        cleanup_device();
        return 1;
    }

    if (g_st.low_vram_2buf) {
        if (!copy_w_to_host_uncompact(g_st.d_tau_acc, h_tau_add, "cpy tau_acc")) {
            cleanup_device();
            return 0;
        }
        cleanup_device();
        return 1;
    }

    if (g_st.is_sparse && g_st.stream_bonds) {
        if (!stream_build_and_incoming(0, g_st.d_q, g_st.d_tlk, g_st.d_w) ||
            !copy_w_to_host_uncompact(g_st.d_w, h_tau_add, "cpy tau_sp_stream")) {
            cleanup_device();
            return 0;
        }
        cleanup_device();
        return 1;
    }

    cuFloatComplex* d_mf_ptr = g_st.d_mflush;
    int* d_ido_t_ptr = g_st.d_ido_T;

    if (d_mf_ptr == nullptr) {
        // Reuse d_foutu buffer for d_mflush and (dense) d_idi buffer for d_ido_T
        d_mf_ptr = g_st.d_foutu;
        d_ido_t_ptr = g_st.d_idi;
        const size_t sz_foutu = (size_t)nuo * nlam * km * sizeof(cuFloatComplex);
        if (sz_foutu > 0 && !check_cuda(cudaMemset(d_mf_ptr, 0, sz_foutu), "memset d_foutu->mflush")) {
            cleanup_device();
            return 0;
        }
        if (nuo > 0) {
            const size_t bond_smem = compute_bond_smem_bytes(lmxa, g_st.no_st_m);
            kernel_build_mflush<<<nuo, 32, bond_smem>>>(
                nuo, nlam, km, lmxa, g_st.no_st_m, g_st.ispher, g_st.pf_no,
                cfd, g_st.n_mu_m, w_mu,
                g_st.d_out_th, g_st.d_out_ph, g_st.d_out_rho,
                g_st.d_cf, g_st.d_expr, g_st.d_expf, g_st.d_lbd,
                nullptr, d_mf_ptr);
            if (!check_cuda(cudaGetLastError(), "kernel_build_mflush_reuse")) {
                cleanup_device();
                return 0;
            }
        }
        if (!g_st.is_sparse && !g_st.out_jb.enabled) {
            const int tot_idx = nl * nl;
            kernel_transpose_int<<<(tot_idx + 255) / 256, 256>>>(nl, g_st.d_ido, d_ido_t_ptr);
            if (!check_cuda(cudaGetLastError(), "kernel_transpose_int_reuse")) {
                cleanup_device();
                return 0;
            }
        }
    }

    const int active_flush_out = (g_st.is_sparse && g_st.bfs_prune)
        ? prefix_count(g_st.out_jb_prefix, g_st.max_kord, g_st.out_jb.num_blocks)
        : -1;
    const int ok_fl = g_st.is_sparse
        ? (g_st.out_jb.enabled
            ? launch_incoming_jblock_sparse(nr, nlam, km, g_st.d_q, d_mf_ptr,
                                            g_st.d_tlk, g_st.out_jb, g_st.d_w, active_flush_out)
            : launch_incoming_sparse(nr, nlam, km, nl, g_st.d_q, d_mf_ptr,
                                     g_st.d_tlk, g_st.d_in_off, g_st.d_edge_uout, g_st.d_w))
        : (g_st.out_jb.enabled
            ? launch_incoming_jblock(nr, nlam, km, nl, g_st.d_q, d_mf_ptr,
                                     g_st.d_tlk, g_st.out_jb, g_st.d_w)
            : launch_incoming_step(nr, nlam, km, nl, g_st.d_q, d_mf_ptr,
                                   g_st.d_tlk, d_ido_t_ptr, g_st.d_w));
    if (!ok_fl) {
        cleanup_device();
        return 0;
    }

    if (!copy_w_to_host_uncompact(g_st.d_w, h_tau_add, "cpy tau_add")) {
        cleanup_device();
        return 0;
    }

    cleanup_device();
    return 1;
}

int edgedp_gpu_project_angles(
    int n_ang, int n_scat, int n_indf, int lme, int lmx_all, int nl_m,
    int iatts, int idwsph, float zsurfe, float gamma_att, float rsj,
    float vk_re, float vk_im, float vk2,
    const float* h_expf2, const float* h_fsq,
    const float* h_thetar, const float* h_phir, const float* h_dirana,
    const float* h_sc_geom, const int* h_sc_lmj, const int* h_sc_is_emit,
    const float* h_tau0, const float* h_taus,
    float* h_ylme_out, float* h_sl0_out, float* h_slj_out) {
    if (n_ang <= 0 || n_indf <= 0) return 0;

    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) {
        return 0;
    }

    const int km_all = (lmx_all + 1) * (lmx_all + 1);
    const int kme = (lme + 1) * (lme + 1);
    const int cfd = 2 * nl_m - 1;
    const size_t sc_alloc = (size_t)(n_scat > 0 ? n_scat : 1);

    const size_t sz_expf2 = (size_t)cfd * cfd * sizeof(float);
    const size_t sz_fsq = (size_t)cfd * sizeof(float);
    const size_t sz_th = (size_t)n_ang * sizeof(float);
    const size_t sz_dir = (size_t)n_ang * 3 * sizeof(float);
    const size_t sz_geom = sc_alloc * 6 * sizeof(float);
    const size_t sz_sc_int = sc_alloc * sizeof(int);
    const size_t sz_tau0 = (size_t)n_indf * km_all * sizeof(cuFloatComplex);
    const size_t sz_taus = (size_t)(n_scat > 0 ? (size_t)n_scat * n_indf * km_all : 1) * sizeof(cuFloatComplex);
    const size_t sz_ylm = (size_t)n_ang * km_all * sizeof(cuFloatComplex);
    const size_t sz_ylme = (size_t)n_ang * kme * sizeof(cuFloatComplex);
    const size_t sz_sl = (size_t)n_ang * n_indf * sizeof(cuFloatComplex);

    const size_t arena_bytes =
        align256(sz_expf2) + align256(sz_fsq) + 2ULL * align256(sz_th) +
        align256(sz_dir) + align256(sz_geom) + 2ULL * align256(sz_sc_int) +
        align256(sz_tau0) + align256(sz_taus) + align256(sz_ylm) +
        align256(sz_ylme) + 2ULL * align256(sz_sl);

    if (arena_bytes > g_proj_pool.capacity) {
        cleanup_proj_pool();
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess ||
            arena_bytes + 64ULL * 1024ULL * 1024ULL > free_b) {
            return 0;
        }
        if (!check_cuda(cudaMalloc(&g_proj_pool.d_arena, arena_bytes), "proj malloc arena")) {
            cleanup_proj_pool();
            return 0;
        }
        g_proj_pool.capacity = arena_bytes;
    }

    size_t cur = 0;
    float *d_expf2 = nullptr, *d_fsq = nullptr, *d_thetar = nullptr, *d_phir = nullptr;
    float *d_dirana = nullptr, *d_sc_geom = nullptr;
    int *d_sc_lmj = nullptr, *d_sc_is_emit = nullptr;
    cuFloatComplex *d_tau0 = nullptr, *d_taus = nullptr;
    cuFloatComplex *d_ylm = nullptr, *d_ylme_out = nullptr, *d_sl0_out = nullptr, *d_slj_out = nullptr;

    place_ptr(g_proj_pool.d_arena, cur, d_expf2, sz_expf2);
    place_ptr(g_proj_pool.d_arena, cur, d_fsq, sz_fsq);
    place_ptr(g_proj_pool.d_arena, cur, d_thetar, sz_th);
    place_ptr(g_proj_pool.d_arena, cur, d_phir, sz_th);
    place_ptr(g_proj_pool.d_arena, cur, d_dirana, sz_dir);
    place_ptr(g_proj_pool.d_arena, cur, d_sc_geom, sz_geom);
    place_ptr(g_proj_pool.d_arena, cur, d_sc_lmj, sz_sc_int);
    place_ptr(g_proj_pool.d_arena, cur, d_sc_is_emit, sz_sc_int);
    place_ptr(g_proj_pool.d_arena, cur, d_tau0, sz_tau0);
    place_ptr(g_proj_pool.d_arena, cur, d_taus, sz_taus);
    place_ptr(g_proj_pool.d_arena, cur, d_ylm, sz_ylm);
    place_ptr(g_proj_pool.d_arena, cur, d_ylme_out, sz_ylme);
    place_ptr(g_proj_pool.d_arena, cur, d_sl0_out, sz_sl);
    place_ptr(g_proj_pool.d_arena, cur, d_slj_out, sz_sl);

    if (!check_cuda(cudaMemcpy(d_expf2, h_expf2, sz_expf2, cudaMemcpyHostToDevice), "proj cpy expf2") ||
        !check_cuda(cudaMemcpy(d_fsq, h_fsq, sz_fsq, cudaMemcpyHostToDevice), "proj cpy fsq") ||
        !check_cuda(cudaMemcpy(d_thetar, h_thetar, sz_th, cudaMemcpyHostToDevice), "proj cpy th") ||
        !check_cuda(cudaMemcpy(d_phir, h_phir, sz_th, cudaMemcpyHostToDevice), "proj cpy ph") ||
        !check_cuda(cudaMemcpy(d_dirana, h_dirana, sz_dir, cudaMemcpyHostToDevice), "proj cpy dir") ||
        !check_cuda(cudaMemcpy(d_tau0, h_tau0, sz_tau0, cudaMemcpyHostToDevice), "proj cpy tau0")) {
        return 0;
    }

    if (n_scat > 0) {
        if (!check_cuda(cudaMemcpy(d_sc_geom, h_sc_geom, sz_geom, cudaMemcpyHostToDevice), "proj cpy geom") ||
            !check_cuda(cudaMemcpy(d_sc_lmj, h_sc_lmj, sz_sc_int, cudaMemcpyHostToDevice), "proj cpy lmj") ||
            !check_cuda(cudaMemcpy(d_sc_is_emit, h_sc_is_emit, sz_sc_int, cudaMemcpyHostToDevice), "proj cpy emit") ||
            !check_cuda(cudaMemcpy(d_taus, h_taus, sz_taus, cudaMemcpyHostToDevice), "proj cpy taus")) {
            return 0;
        }
    }

    kernel_eval_harsph<<<(n_ang + 127) / 128, 128>>>(
        n_ang, lme, lmx_all, cfd, d_thetar, d_phir, d_expf2, d_fsq, d_ylm, d_ylme_out);
    if (!check_cuda(cudaGetLastError(), "kernel_eval_harsph")) {
        return 0;
    }

    const size_t sh_proj = 4ULL * (size_t)n_indf * sizeof(double2) + (size_t)km_all * sizeof(cuFloatComplex);
    kernel_project_angles<<<n_ang, kProjThreads, sh_proj>>>(
        n_ang, n_scat, n_indf, kme, km_all, iatts, idwsph, zsurfe, gamma_att, rsj,
        vk_re, vk_im, vk2, d_ylm, d_dirana, d_sc_geom, d_sc_lmj, d_sc_is_emit,
        d_tau0, d_taus, d_sl0_out, d_slj_out);
    if (!check_cuda(cudaGetLastError(), "kernel_project_angles")) {
        return 0;
    }

    if (!check_cuda(cudaMemcpy(h_ylme_out, d_ylme_out, sz_ylme, cudaMemcpyDeviceToHost), "proj cpy ylme out") ||
        !check_cuda(cudaMemcpy(h_sl0_out, d_sl0_out, sz_sl, cudaMemcpyDeviceToHost), "proj cpy sl0 out") ||
        !check_cuda(cudaMemcpy(h_slj_out, d_slj_out, sz_sl, cudaMemcpyDeviceToHost), "proj cpy slj out")) {
        return 0;
    }

    return 1;
}

} // extern "C"
