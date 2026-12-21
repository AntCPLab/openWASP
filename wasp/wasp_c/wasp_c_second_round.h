#pragma once

#include <vector>
#include <cstdint>
#include "wasp/wasp_c/wasp_c_helpers.h"

// Implements the second round in scripts/test_mini_wasp_c.py:
//   a_j(T) = Z_H(beta1) Z_H(alpha1) Z_H(alpha2) w_j(beta1) val*_j(T)
//   b_j(T) = (beta1 - col_j(T)) (alpha1 - row_j(T)) (alpha2 - mat_j(T))
//   f_j(k) = a_j(k) / b_j(k) for k in K
//   a_j(T) - b_j(T) f_j(T) = q_j(T) Z_H(T)
// The verifier opens the batched Q2(T) = sum_j rho_j q_j(T), plus the
// matrix-index polynomials and g_j where f_j(T) = f_j(0) + T g_j(T).

inline std::vector<uint64_t> trim_poly_vec(std::vector<uint64_t> poly)
{
    while (poly.size() > 1 && poly.back() == 0) {
        poly.pop_back();
    }
    return poly;
}

inline void prepare_constant_minus_poly(
    std::vector<uint64_t>& out,
    uint64_t constant,
    const std::vector<uint64_t>& poly,
    size_t padded_size
) {
    if (poly.size() > padded_size) {
        throw std::invalid_argument("polynomial exceeds padded size");
    }
    out.assign(padded_size, 0);
    out[0] = poly.empty() ? constant : sub_mod(constant, poly[0]);
    for (size_t i = 1; i < poly.size(); ++i) {
        out[i] = poly[i] == 0 ? 0 : PR - poly[i];
    }
}

using SparsePolyTerms = std::vector<std::pair<size_t, uint64_t>>;

inline bool constant_minus_sparse_terms(
    uint64_t constant,
    const std::vector<uint64_t>& poly,
    size_t max_terms,
    SparsePolyTerms& out
) {
    out.clear();
    uint64_t c0 = poly.empty() ? constant : sub_mod(constant, poly[0]);
    if (c0 != 0) {
        out.emplace_back(0, c0);
    }
    for (size_t i = 1; i < poly.size(); ++i) {
        if (poly[i] == 0) {
            continue;
        }
        out.emplace_back(i, PR - poly[i]);
        if (out.size() > max_terms) {
            return false;
        }
    }
    return true;
}

inline bool multiply_sparse_terms(
    const SparsePolyTerms& a,
    const SparsePolyTerms& b,
    size_t max_terms,
    SparsePolyTerms& out
) {
    out.clear();
    for (const auto& [da, ca] : a) {
        for (const auto& [db, cb] : b) {
            const size_t degree = da + db;
            const uint64_t coeff = mult_mod(ca, cb);
            bool merged = false;
            for (auto& [existing_degree, existing_coeff] : out) {
                if (existing_degree == degree) {
                    existing_coeff = add_mod(existing_coeff, coeff);
                    merged = true;
                    break;
                }
            }
            if (!merged && coeff != 0) {
                out.emplace_back(degree, coeff);
                if (out.size() > max_terms) {
                    return false;
                }
            }
        }
    }
    out.erase(
        std::remove_if(
            out.begin(),
            out.end(),
            [](const auto& term) { return term.second == 0; }),
        out.end());
    return out.size() <= max_terms;
}

inline bool build_sparse_b_terms(
    uint64_t beta_1,
    uint64_t alpha_1,
    uint64_t alpha_2,
    const MatEvalCoset& coeffs,
    size_t max_terms,
    SparsePolyTerms& b_terms
) {
    SparsePolyTerms col_terms;
    SparsePolyTerms row_terms;
    SparsePolyTerms mat_terms;
    SparsePolyTerms tmp_terms;
    if (!constant_minus_sparse_terms(beta_1, coeffs.col, max_terms, col_terms) ||
        !constant_minus_sparse_terms(alpha_1, coeffs.row, max_terms, row_terms) ||
        !constant_minus_sparse_terms(alpha_2, coeffs.mat, max_terms, mat_terms)) {
        return false;
    }
    return multiply_sparse_terms(col_terms, row_terms, max_terms, tmp_terms) &&
           multiply_sparse_terms(tmp_terms, mat_terms, max_terms, b_terms);
}

inline void evaluate_constant_minus_poly_on_ntt_domain(
    std::vector<uint64_t>& out,
    uint64_t constant,
    const std::vector<uint64_t>& poly,
    const NTTContext& ctx
) {
    if (poly.size() > ctx.n) {
        throw std::invalid_argument("polynomial exceeds evaluation domain");
    }

    constexpr size_t sparse_threshold = 4;
    std::vector<std::pair<size_t, uint64_t>> terms;
    terms.reserve(sparse_threshold + 1);
    for (size_t i = 0; i < poly.size(); ++i) {
        if (poly[i] != 0) {
            terms.emplace_back(i, poly[i]);
            if (terms.size() > sparse_threshold) {
                break;
            }
        }
    }

    if (terms.size() > sparse_threshold) {
        prepare_constant_minus_poly(out, constant, poly, ctx.n);
        ntt(out.data(), ctx);
        return;
    }

    out.assign(ctx.n, constant);
    for (const auto& [degree, coefficient] : terms) {
        const uint64_t step = pow_mod(ctx.root, degree);
        uint64_t value = coefficient;
        for (size_t i = 0; i < ctx.n; ++i) {
            out[i] = sub_mod(out[i], value);
            value = mult_mod(value, step);
        }
    }
    bit_reverse_permute(out);
}

inline std::vector<uint64_t> div_by_vanishing_xn_minus_one(
    const std::vector<uint64_t>& numerator,
    size_t n
) {
    if (n == 0) {
        throw std::invalid_argument("zero vanishing degree");
    }
    std::vector<uint64_t> work = numerator;
    if (work.size() <= n) {
        for (uint64_t coeff : work) {
            if (coeff != 0) {
                throw std::runtime_error("residual not divisible by vanishing polynomial");
            }
        }
        return {0};
    }

    std::vector<uint64_t> quotient(work.size() - n, 0);
    for (size_t rev = work.size(); rev-- > n;) {
        uint64_t coeff = work[rev];
        if (coeff == 0) {
            continue;
        }
        size_t qi = rev - n;
        quotient[qi] = add_mod(quotient[qi], coeff);
        work[rev] = 0;
        work[qi] = add_mod(work[qi], coeff);
    }
    for (size_t i = 0; i < std::min(n, work.size()); ++i) {
        if (work[i] != 0) {
            throw std::runtime_error("residual not divisible by vanishing polynomial");
        }
    }
    return trim_poly_vec(std::move(quotient));
}

struct SecondResult {
    // Coefficients of the aggregated Q(X) for PCS commit/open.
    std::vector<uint64_t> Q_coeffs;

    // Coefficients of g_j(X) for each j.
    std::vector<std::vector<uint64_t>> g_coeffs;

    // Values f_j(0) for each j.
    std::vector<uint64_t> f0_vals;

    // Witness polynomial evaluations at beta_1, reused across both rounds.
    std::vector<uint64_t> w_beta_vals;

};


inline SecondResult second_round(
    const std::vector<MatPoly>& mat_polys,
    const std::vector<std::vector<uint64_t>>& ws_coeffs,
    uint64_t alpha_1,
    uint64_t alpha_2,
    uint64_t beta_1,
    const std::vector<uint64_t>& rhos,
    const NTTContext& ctx
) {
    if (ws_coeffs.empty()) {
        throw std::invalid_argument("ws_coeffs is empty");
    }

    const size_t num_w = ws_coeffs.size();
    const size_t B = ctx.n;

    if (B == 0) {
        throw std::invalid_argument("empty witness evals");
    }
    if (mat_polys.size() != num_w || rhos.size() != num_w) {
        throw std::invalid_argument("second-round input size mismatch");
    }
    for (size_t j = 0; j < num_w; ++j) {
        if (ws_coeffs[j].size() != B) {
            throw std::invalid_argument("inconsistent ws_coeffs inner size");
        }
    }

    std::vector<uint64_t> w_beta(num_w, 0);
    for (size_t j = 0; j < num_w; ++j) {
        w_beta[j] = eval_poly(ws_coeffs[j], beta_1);
    }

    const uint64_t common_factor = mult_mod(
        mult_mod(eval_vanishing(B, alpha_1), eval_vanishing(num_w, alpha_2)),
        eval_vanishing(B, beta_1)
    );

    NTTContext ctx_4b;
    uint64_t root_4b = get_ntt_root(PR, B * 4);
    init_ntt_context(ctx_4b, B * 4, root_4b);

    SecondResult res;
    res.g_coeffs.resize(num_w);
    res.f0_vals.resize(num_w, 0);
    res.w_beta_vals = w_beta;
    uint64_t sigma_from_evals = 0;

    std::vector<uint64_t> f_coeff(B, 0);
    std::vector<uint64_t> aggregated_a_coeff(B, 0);
    std::vector<uint64_t> aggregated_bf_coeffs(ctx_4b.n, 0);
    std::vector<uint64_t> col_factor(ctx_4b.n, 0);
    std::vector<uint64_t> row_factor(ctx_4b.n, 0);
    std::vector<uint64_t> mat_factor(ctx_4b.n, 0);
    std::vector<uint64_t> f_factor(ctx_4b.n, 0);
    std::vector<uint64_t> dense_bf_work(ctx_4b.n, 0);
    SparsePolyTerms b_terms;
    constexpr size_t sparse_b_term_threshold = 32;

    // Share one field inversion across a bounded block of witness polynomials.
    // A larger denominator block reduces expensive inv_mod calls; at 32 MiB
    // the batch_inverse input/prefix/output working set stays moderate while
    // cutting the number of true inversions by 4x compared with 8 MiB blocks.
    constexpr size_t denominator_bytes_per_block = 32ULL << 20;
    const size_t polys_per_inverse = std::max<size_t>(
        1,
        std::min(num_w, denominator_bytes_per_block / (B * sizeof(uint64_t)))
    );
    std::vector<uint64_t> denominators;

    for (size_t block_start = 0; block_start < num_w;
         block_start += polys_per_inverse) {
        const size_t block_end = std::min(block_start + polys_per_inverse, num_w);
        const size_t block_size = block_end - block_start;
        denominators.resize(block_size * B);

        for (size_t local_j = 0; local_j < block_size; ++local_j) {
            const MatEvalCoset& evals =
                mat_polys[block_start + local_j].evals_on_K;
            uint64_t* denom = denominators.data() + local_j * B;
            for (size_t k = 0; k < B; ++k) {
                denom[k] = mult_mod(
                    mult_mod(
                        sub_mod(beta_1, evals.col[k]),
                        sub_mod(alpha_1, evals.row[k])
                    ),
                    sub_mod(alpha_2, evals.mat[k])
                );
                if (denom[k] == 0) {
                    throw std::runtime_error("denominator is zero in second_round");
                }
            }
        }

        std::vector<uint64_t> inverse_denominators =
            batch_inverse(denominators);

        for (size_t local_j = 0; local_j < block_size; ++local_j) {
            const size_t j = block_start + local_j;
            const MatEvalCoset& evals = mat_polys[j].evals_on_K;
            const uint64_t* inv_denom =
                inverse_denominators.data() + local_j * B;
            const uint64_t a_scalar = mult_mod(w_beta[j], common_factor);
            for (size_t k = 0; k < B; ++k) {
                f_coeff[k] = mult_mod(
                    mult_mod(a_scalar, evals.val_star[k]),
                    inv_denom[k]
                );
                sigma_from_evals = add_mod(sigma_from_evals, f_coeff[k]);
            }

            bit_reverse_permute(f_coeff);
            intt(f_coeff.data(), ctx);

            res.f0_vals[j] = f_coeff[0];
            if (f_coeff.size() >= 2) {
                res.g_coeffs[j].assign(f_coeff.begin() + 1, f_coeff.end());
            } else {
                res.g_coeffs[j].clear();
            }

            const uint64_t weighted_a_scalar = mult_mod(rhos[j], a_scalar);
            const auto& val_star_coeffs = mat_polys[j].coeffs.val_star;
            for (size_t i = 0; i < val_star_coeffs.size(); ++i) {
                aggregated_a_coeff[i] = add_mod(
                    aggregated_a_coeff[i],
                    mult_mod(weighted_a_scalar, val_star_coeffs[i])
                );
            }

            if (build_sparse_b_terms(
                    beta_1,
                    alpha_1,
                    alpha_2,
                    mat_polys[j].coeffs,
                    sparse_b_term_threshold,
                    b_terms)) {
                for (const auto& [degree, coeff] : b_terms) {
                    const uint64_t weighted_coeff = mult_mod(rhos[j], coeff);
                    if (weighted_coeff == 0) {
                        continue;
                    }
                    for (size_t i = 0; i < f_coeff.size(); ++i) {
                        aggregated_bf_coeffs[i + degree] = add_mod(
                            aggregated_bf_coeffs[i + degree],
                            mult_mod(weighted_coeff, f_coeff[i])
                        );
                    }
                }
            } else {
                evaluate_constant_minus_poly_on_ntt_domain(
                    col_factor, beta_1, mat_polys[j].coeffs.col, ctx_4b);
                evaluate_constant_minus_poly_on_ntt_domain(
                    row_factor, alpha_1, mat_polys[j].coeffs.row, ctx_4b);
                evaluate_constant_minus_poly_on_ntt_domain(
                    mat_factor, alpha_2, mat_polys[j].coeffs.mat, ctx_4b);
                std::fill(f_factor.begin(), f_factor.end(), 0);
                std::copy(f_coeff.begin(), f_coeff.end(), f_factor.begin());
                ntt(f_factor.data(), ctx_4b);

                for (size_t i = 0; i < ctx_4b.n; ++i) {
                    dense_bf_work[i] = mult_mod(
                        mult_mod(col_factor[i], row_factor[i]),
                        mult_mod(mat_factor[i], f_factor[i])
                    );
                }
                intt(dense_bf_work.data(), ctx_4b);
                for (size_t i = 0; i < ctx_4b.n; ++i) {
                    aggregated_bf_coeffs[i] = add_mod(
                        aggregated_bf_coeffs[i],
                        mult_mod(rhos[j], dense_bf_work[i])
                    );
                }
            }
        }
    }

    std::vector<uint64_t> aggregated_residual = std::move(aggregated_bf_coeffs);
    for (size_t i = 0; i < aggregated_residual.size(); ++i) {
        const uint64_t a_i = i < aggregated_a_coeff.size()
            ? aggregated_a_coeff[i]
            : 0;
        aggregated_residual[i] = sub_mod(a_i, aggregated_residual[i]);
    }

    res.Q_coeffs = div_by_vanishing_xn_minus_one(
        trim_poly_vec(std::move(aggregated_residual)),
        B
    );

    uint64_t sigma_via_f0 = 0;
    for (size_t j = 0; j < num_w; ++j) {
        sigma_via_f0 = add_mod(sigma_via_f0, res.f0_vals[j]);
    }
    sigma_via_f0 = mult_mod(mod(B), sigma_via_f0);

    if (sigma_from_evals != sigma_via_f0) {
        throw std::runtime_error("sigma mismatch between K-evals and f_j(0) identity");
    }
    return res;
}
