#pragma once

#include <vector>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <tuple>
#include <algorithm>
#include <map>
#include <random>
#include "vole/vole.h"
#include "wasp/ntt_opera.h"

struct SparseEntry {
    uint64_t col;
    uint64_t val;
};

using SparseMat = std::vector<SparseEntry>;

struct SparseEntry4D {
    uint64_t ROW;
    uint64_t COL;
    uint64_t row;
    uint64_t col;
    uint64_t val;
};

using SparseMat4D = std::vector<SparseEntry4D>;

uint64_t eval_vanishing(size_t n, uint64_t x);

inline uint64_t domain_element_from_index(const NTTContext& ctx, uint64_t index)
{
    if (index >= ctx.n) {
        throw std::out_of_range("domain index out of range");
    }
    return pow_mod(ctx.root, index);
}

inline std::vector<uint64_t> domain_elements(const NTTContext& ctx)
{
    std::vector<uint64_t> elems(ctx.n, 1);
    for (size_t i = 1; i < ctx.n; ++i) {
        elems[i] = mult_mod(elems[i - 1], ctx.root);
    }
    return elems;
}

inline uint64_t diagonal_u_on_domain(const NTTContext& ctx, uint64_t point)
{
    return mult_mod(mod(ctx.n), inv_mod(point));
}

inline void bit_reverse_permute(std::vector<uint64_t>& a)
{
    const size_t n = a.size();
    if (n == 0 || (n & (n - 1))) {
        throw std::invalid_argument("bit_reverse_permute: size must be a power of two");
    }

    size_t j = 0;
    for (size_t i = 1; i < n; ++i) {
        size_t bit = n >> 1;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) {
            std::swap(a[i], a[j]);
        }
    }
}

SparseMat4D SplitTo4D(const SparseMat& mat, uint64_t N, uint64_t B)
{
    if (B == 0) {
        throw std::invalid_argument("B must be > 0");
    }
    if (mat.size() != N) {
        throw std::invalid_argument("mat.size() must equal N");
    }

    SparseMat4D out;
    out.reserve(N);

    for (uint64_t i = 0; i < N; ++i) {
        const auto& e = mat[i];

        if (e.col >= N) {
            throw std::out_of_range("SparseMat contains column >= N");
        }

        out.push_back(SparseEntry4D{
            .ROW = i / B,
            .COL = e.col / B,
            .row = i % B,
            .col = e.col % B,
            .val = e.val
        });
    }

    return out;
}

struct MatEvalCoset {
    vector<uint64_t> row;
    vector<uint64_t> col;
    vector<uint64_t> mat;
    vector<uint64_t> val;
    vector<uint64_t> val_star;
};

struct MatPoly {
    /// Evaluations of the matrix-index polynomials on the interpolation domain K.
    MatEvalCoset evals_on_K;
    /// Coefficients of the same matrix-index polynomials.
    MatEvalCoset coeffs;
};

struct WitnessPolys {
    /// Witness polynomials evaluated on H.
    std::vector<std::vector<uint64_t>> evals_on_H;
    /// Witness polynomial coefficients, used by PCS and out-of-domain evaluations.
    std::vector<std::vector<uint64_t>> coeffs;
    /// Optional 2B-point NTTs of witness coefficients, used by first_round.
    std::vector<std::vector<uint64_t>> coeffs_ntt_2b;
};

struct ProtocolChallenges {
    uint64_t alpha_1 = 0;
    uint64_t alpha_2 = 0;
    uint64_t beta_1 = 0;
    std::vector<uint64_t> rhos;
    std::vector<uint64_t> opt_gammas;
    std::vector<uint64_t> simd_gammas;
    std::vector<uint64_t> z_vec;
};

inline uint64_t sample_field_element(std::mt19937_64& eng)
{
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    return mod(uniform_num(eng));
}

inline uint64_t sample_outside_domain(std::mt19937_64& eng, size_t domain_size)
{
    uint64_t x = sample_field_element(eng);
    while (x == 0 || eval_vanishing(domain_size, x) == 0) {
        x = sample_field_element(eng);
    }
    return x;
}

inline uint64_t sample_outside_two_domains(
    std::mt19937_64& eng,
    size_t first_domain_size,
    size_t second_domain_size
) {
    uint64_t x = sample_field_element(eng);
    while (x == 0 ||
           eval_vanishing(first_domain_size, x) == 0 ||
           eval_vanishing(second_domain_size, x) == 0) {
        x = sample_field_element(eng);
    }
    return x;
}

inline std::vector<uint64_t> sample_unique_points(std::mt19937_64& eng, size_t count)
{
    std::vector<uint64_t> points(count, 0);
    for (size_t i = 0; i < count; ++i) {
        bool duplicated = true;
        while (duplicated) {
            points[i] = sample_field_element(eng);
            duplicated = false;
            for (size_t k = 0; k < i; ++k) {
                if (points[i] == points[k]) {
                    duplicated = true;
                    break;
                }
            }
        }
    }
    return points;
}

inline ProtocolChallenges sample_protocol_challenges(
    std::mt19937_64& eng,
    size_t B,
    size_t num_w3,
    size_t opt_poly_count,
    size_t simd_poly_count
) {
    ProtocolChallenges out;
    out.alpha_1 = sample_outside_domain(eng, B);
    out.alpha_2 = sample_outside_two_domains(eng, B, num_w3);
    out.beta_1 = sample_outside_domain(eng, B);

    out.rhos.resize(num_w3, 0);
    for (size_t j = 0; j < num_w3; ++j) {
        out.rhos[j] = sample_field_element(eng);
    }

    out.opt_gammas.resize(opt_poly_count, 0);
    for (size_t i = 0; i < opt_poly_count; ++i) {
        out.opt_gammas[i] = sample_field_element(eng);
    }

    out.simd_gammas.resize(simd_poly_count, 0);
    for (size_t i = 0; i < simd_poly_count; ++i) {
        out.simd_gammas[i] = sample_field_element(eng);
    }

    out.z_vec = {out.beta_1};
    while (out.z_vec.size() < 3) {
        uint64_t point = sample_field_element(eng);
        if (std::find(out.z_vec.begin(), out.z_vec.end(), point) == out.z_vec.end()) {
            out.z_vec.push_back(point);
        }
    }
    return out;
}

inline std::vector<std::vector<uint64_t>> flatten_matrix_coeffs(
    const std::vector<MatPoly>& mat_polys
) {
    std::vector<std::vector<uint64_t>> matrix_Fx;
    matrix_Fx.reserve(mat_polys.size() * 4);
    for (const auto& poly : mat_polys) {
        matrix_Fx.push_back(poly.coeffs.row);
        matrix_Fx.push_back(poly.coeffs.col);
        matrix_Fx.push_back(poly.coeffs.mat);
        matrix_Fx.push_back(poly.coeffs.val_star);
    }
    return matrix_Fx;
}


WitnessPolys build_witness_polys(
    const std::vector<std::vector<uint64_t>>& evals_on_H,
    const NTTContext& ctx_n,
    const NTTContext* ctx_2b = nullptr
) {
    if (evals_on_H.empty()) {
        throw std::invalid_argument("empty witness evaluations");
    }

    const size_t N = ctx_n.n;
    WitnessPolys out;
    out.evals_on_H = evals_on_H;
    out.coeffs.resize(evals_on_H.size());
    if (ctx_2b != nullptr) {
        if (ctx_2b->n < 2 * N) {
            throw std::invalid_argument("ctx_2b is too small for witness precompute");
        }
        out.coeffs_ntt_2b.resize(evals_on_H.size());
    }

    for (size_t j = 0; j < evals_on_H.size(); ++j) {
        if (evals_on_H[j].size() != N) {
            throw std::invalid_argument("witness evaluation size must equal ctx_n.n");
        }

        out.coeffs[j] = evals_on_H[j];
        bit_reverse_permute(out.coeffs[j]);
        intt(out.coeffs[j].data(), ctx_n);

        if (ctx_2b != nullptr) {
            out.coeffs_ntt_2b[j].assign(ctx_2b->n, 0);
            std::copy(
                out.coeffs[j].begin(),
                out.coeffs[j].end(),
                out.coeffs_ntt_2b[j].begin()
            );
            ntt(out.coeffs_ntt_2b[j].data(), *ctx_2b);
        }
    }

    return out;
}


std::vector<MatPoly> generate_mat_polys(
    const SparseMat4D& sparse_entries, 
    uint64_t total_ROWs,
    const NTTContext& ctx_n
) {
    std::map<uint64_t, std::vector<SparseEntry4D>> grouped_entries;
    for (const auto& entry : sparse_entries) {
        grouped_entries[entry.COL].push_back(entry);
    }

    std::vector<MatPoly> result(total_ROWs);

    const size_t N = ctx_n.n; 
    const uint64_t inv_n = inv_mod(mod(ctx_n.n));
    NTTContext ctx_rows;
    uint64_t root_rows = get_ntt_root(PR, total_ROWs);
    init_ntt_context(ctx_rows, total_ROWs, root_rows);

    for (uint64_t c = 0; c < total_ROWs; ++c) {
        auto it = grouped_entries.find(c);
        const std::vector<SparseEntry4D>* entries_ptr =
            (it == grouped_entries.end()) ? nullptr : &it->second;

        MatPoly& poly = result[c];

        MatEvalCoset on_K;
        on_K.row.assign(N, 0);
        on_K.col.assign(N, 0);
        on_K.mat.assign(N, 0);
        on_K.val.assign(N, 0);
        on_K.val_star.assign(N, 0);

        if (entries_ptr) {
            const auto& entries = *entries_ptr;
            if (entries.size() > N) {
                throw std::runtime_error("entries.size() exceeds NTT size");
            }

            for (size_t i = 0; i < entries.size(); ++i) {
                uint64_t row = domain_element_from_index(ctx_n, entries[i].row);
                uint64_t col = domain_element_from_index(ctx_n, entries[i].col);
                uint64_t mat = domain_element_from_index(ctx_rows, entries[i].ROW);

                uint64_t row_u = diagonal_u_on_domain(ctx_n, row);
                uint64_t col_u = diagonal_u_on_domain(ctx_n, col);
                uint64_t mat_u = diagonal_u_on_domain(ctx_rows, mat);
                uint64_t normalizer = mult_mod(mult_mod(row_u, col_u), mat_u);

                on_K.row[i] = row;
                on_K.col[i] = col;
                on_K.mat[i] = mat;
                on_K.val[i] = mult_mod(entries[i].val, inv_mod(normalizer));
                on_K.val_star[i] = mult_mod(entries[i].val, mult_mod(col, inv_n));
            }
        }

        poly.evals_on_K = on_K;

        MatEvalCoset coeffs = on_K;
        bit_reverse_permute(coeffs.row);
        bit_reverse_permute(coeffs.col);
        bit_reverse_permute(coeffs.mat);
        bit_reverse_permute(coeffs.val);
        bit_reverse_permute(coeffs.val_star);
        intt(coeffs.row.data(), ctx_n);
        intt(coeffs.col.data(), ctx_n);
        intt(coeffs.mat.data(), ctx_n);
        intt(coeffs.val.data(), ctx_n);
        intt(coeffs.val_star.data(), ctx_n);

        poly.coeffs = coeffs;
    }

    return result;
}


uint64_t eval_vanishing(size_t n, uint64_t x) {
    return add_mod(pow_mod(x, n), PR - 1);
}

// uint64_t eval_poly(const std::vector<uint64_t>& coeffs, uint64_t z) {
//     if (coeffs.empty()) return mod(0);
//     uint64_t result = coeffs.back(); 
//     for (int i = coeffs.size() - 2; i >= 0; --i) {
//         result = add_mod(mult_mod(result, z), coeffs[i]);
//     }
//     return result;
// }

std::vector<uint64_t> eval_r_x(
    const std::vector<uint64_t>& elems,
    uint64_t x
) {
    uint64_t vanish_x = eval_vanishing(elems.size(), x);

    std::vector<uint64_t> result;
    result.reserve(elems.size());

    for (uint64_t y : elems) {
        result.push_back(sub_mod(x, y));
    }

    result = batch_inverse(result);

    for (auto& v : result) {
        v = mult_mod(v, vanish_x);
    }

    return result;
}



uint64_t eval_r_xy(
    const std::vector<uint64_t>& elems,
    uint64_t x,
    uint64_t y
) {
    if (x != y) {
        uint64_t zx = eval_vanishing(elems.size(), x);
        uint64_t zy = eval_vanishing(elems.size(), y);

        uint64_t numerator = add_mod(zx, PR - zy);
        uint64_t denominator = add_mod(x, PR - y);

        return mult_mod(numerator, inv_mod(denominator));
    } else {
        if (elems.empty()) return 0;
        return mult_mod(mod(elems.size()), inv_mod(x)); // n * X^(n-1) = n * X^(-1).
    }
}
