#pragma once

#include <vector>
#include <cstdint>
#include "wasp/wasp_c/wasp_c_helpers.h"
#include "wasp/wasp_c/wasp_c_sumcheck.h"

inline std::vector<uint64_t> poly_mul_ntt_ctx(
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b,
    const NTTContext& ctx_mul
) {
    if (a.empty() || b.empty()) {
        return {0};
    }
    if (a.size() + b.size() - 1 > ctx_mul.n) {
        throw std::invalid_argument("multiplication context too small");
    }

    std::vector<uint64_t> a_pad(ctx_mul.n, 0);
    std::vector<uint64_t> b_pad(ctx_mul.n, 0);
    std::copy(a.begin(), a.end(), a_pad.begin());
    std::copy(b.begin(), b.end(), b_pad.begin());

    ntt(a_pad.data(), ctx_mul);
    ntt(b_pad.data(), ctx_mul);
    for (size_t i = 0; i < ctx_mul.n; ++i) {
        a_pad[i] = mult_mod(a_pad[i], b_pad[i]);
    }
    intt(a_pad.data(), ctx_mul);

    a_pad.resize(a.size() + b.size() - 1);
    while (a_pad.size() > 1 && a_pad.back() == 0) {
        a_pad.pop_back();
    }
    return a_pad;
}

std::vector<std::vector<uint64_t>> compute_tj_eval(
    const SparseMat& M,                            // Indexed by global row.
    const std::vector<uint64_t>& eta_i,           // Block weights.
    const std::vector<uint64_t>& r_alpha_on_y,    // Evaluations on y, size B.
    size_t B
) {
    if (B == 0) {
        throw std::invalid_argument("B must be positive");
    }
    if (M.empty()) {
        throw std::invalid_argument("M is empty");
    }
    if (M.size() % B != 0) {
        throw std::invalid_argument("M.size() must be divisible by B");
    }
    if (r_alpha_on_y.size() != B) {
        throw std::invalid_argument("r_alpha_on_y size must equal B");
    }

    const size_t N = M.size();
    const size_t num_blocks = N / B;

    if (eta_i.size() != num_blocks) {
        throw std::invalid_argument("eta_i size mismatch");
    }

    // tj_eval[j][x] accumulates source contributions for block j at point x.
    // The row index encodes the target pair (i, y), and the column index
    // encodes the source pair (j, x).
    std::vector<std::vector<uint64_t>> tj_eval(
        num_blocks, std::vector<uint64_t>(B, 0)
    );

    for (size_t row = 0; row < N; ++row) {
        const SparseEntry& e = M[row];

        if (e.col >= N) {
            throw std::out_of_range("column index out of range");
        }

        const size_t i = row / B;
        const size_t y = row % B;
        const size_t j = e.col / B;
        const size_t x = e.col % B;

        uint64_t contrib = mult_mod(
            mult_mod(eta_i[i], e.val),
            r_alpha_on_y[y]
        );
        tj_eval[j][x] = add_mod(tj_eval[j][x], contrib);
    }

    return tj_eval;
}

void compute_tjwj(
    const std::vector<std::vector<uint64_t>>& tj_eval,   // Indexed by [j][x].
    const std::vector<std::vector<uint64_t>>& wj_eval,   // Indexed by [j][x].
    const NTTContext& ctx_n,
    std::vector<uint64_t>& sum_eval_n                   // Accumulated over x.
) {
    const size_t num_j = tj_eval.size();
    if (num_j != wj_eval.size()) {
        throw std::invalid_argument("tj_eval and wj_eval size mismatch");
    }
    if (num_j == 0) {
        sum_eval_n.clear();
        return;
    }

    const size_t n = tj_eval[0].size();
    if (n == 0) {
        throw std::invalid_argument("empty polynomial eval");
    }

    for (size_t j = 0; j < num_j; ++j) {
        if (tj_eval[j].size() != n || wj_eval[j].size() != n) {
            throw std::invalid_argument("inconsistent inner vector size");
        }
    }

    sum_eval_n.assign(n, 0);
    for (size_t j = 0; j < num_j; ++j) {
        const uint64_t* tj = tj_eval[j].data();
        const uint64_t* wj = wj_eval[j].data();
        for (size_t x = 0; x < n; ++x) {
            sum_eval_n[x] = add_mod(
                sum_eval_n[x],
                mult_mod(tj[x], wj[x])
            );
        }
    }
}

struct FirstResult {
    std::vector<uint64_t> r_alpha_eval;  // Size B.
    std::vector<uint64_t> eta_z;         // Size num_w3.
    std::vector<uint64_t> left_x;        // Size B.
    std::vector<uint64_t> right_x;       // Size B.
    std::vector<uint64_t> F_x;           // Size B.
    std::vector<uint64_t> F_coeffs;      // Size B.
    std::vector<uint64_t> q_coeffs;      // Quotient in F = Q * Z_H + X * R + c.
    std::vector<uint64_t> r_coeffs;      // Remainder without the constant term.
    uint64_t c = 0;
    uint64_t remainder_sum = 0;
};

FirstResult first_round(
    const SparseMat& mats,
    const WitnessPolys& witness_polys,
    const NTTContext& ctx_n,
    uint64_t alpha_1,
    uint64_t alpha_2
) {
    FirstResult res;

    const auto& ws_evals = witness_polys.evals_on_H;
    if (ws_evals.empty()) {
        throw std::invalid_argument("ws_evals is empty");
    }

    const size_t num_w3 = ws_evals.size();
    const size_t B = ws_evals[0].size();

    if (B == 0) {
        throw std::invalid_argument("empty witness evals");
    }

    for (size_t j = 0; j < num_w3; ++j) {
        if (ws_evals[j].size() != B) {
            throw std::invalid_argument("ws_evals inner size mismatch");
        }
    }

    if (ctx_n.n != B) {
        throw std::invalid_argument("ctx_n.n must equal witness domain size B");
    }

    res.r_alpha_eval = eval_r_x(domain_elements(ctx_n), alpha_1);

    NTTContext ctx_w;
    uint64_t root_w = get_ntt_root(PR, num_w3);
    init_ntt_context(ctx_w, num_w3, root_w);
    res.eta_z = eval_r_x(domain_elements(ctx_w), alpha_2);

    std::vector<std::vector<uint64_t>> tj_eval =
        compute_tj_eval(mats, res.eta_z, res.r_alpha_eval, B);
    compute_tjwj(tj_eval, ws_evals, ctx_n, res.right_x);

    std::vector<uint64_t> A_eval(B, 0);
    for (size_t i = 0; i < num_w3; ++i) {
        const uint64_t eta = res.eta_z[i];
        const uint64_t* ws = ws_evals[i].data();
        for (size_t x = 0; x < B; ++x) {
            A_eval[x] = add_mod(A_eval[x], mult_mod(eta, ws[x]));
        }
    }

    res.left_x.assign(B, 0);
    for (size_t x = 0; x < B; ++x) {
        res.left_x[x] = mult_mod(res.r_alpha_eval[x], A_eval[x]);
    }

    res.F_x.assign(B, 0);
    for (size_t x = 0; x < B; ++x) {
        res.F_x[x] = sub_mod(res.left_x[x], res.right_x[x]);
    }

    NTTContext ctx_2b;
    uint64_t root_2b = get_ntt_root(PR, B * 2);
    init_ntt_context(ctx_2b, B * 2, root_2b);
    const bool has_witness_2b_ntt =
        witness_polys.coeffs_ntt_2b.size() == num_w3 &&
        !witness_polys.coeffs_ntt_2b.empty() &&
        witness_polys.coeffs_ntt_2b[0].size() == ctx_2b.n;

    std::vector<uint64_t> r_alpha_coeffs = res.r_alpha_eval;
    bit_reverse_permute(r_alpha_coeffs);
    intt(r_alpha_coeffs.data(), ctx_n);

    std::vector<uint64_t> a_coeffs = witness_polys.coeffs[0];
    std::fill(a_coeffs.begin(), a_coeffs.end(), 0);
    for (size_t i = 0; i < num_w3; ++i) {
        const uint64_t eta = res.eta_z[i];
        const uint64_t* coeffs = witness_polys.coeffs[i].data();
        for (size_t x = 0; x < B; ++x) {
            a_coeffs[x] = add_mod(
                a_coeffs[x],
                mult_mod(eta, coeffs[x])
            );
        }
    }

    std::vector<uint64_t> left_poly = poly_mul_ntt_ctx(r_alpha_coeffs, a_coeffs, ctx_2b);

    // Accumulate all t_j(X)w_j(X) products in the 2B-point NTT domain.
    // This replaces one inverse NTT per witness polynomial with one inverse
    // NTT after the complete sum.
    std::vector<uint64_t> right_product_evals(ctx_2b.n, 0);
    std::vector<uint64_t> tj_padded(ctx_2b.n, 0);
    std::vector<uint64_t> wj_padded(ctx_2b.n, 0);
    for (size_t j = 0; j < num_w3; ++j) {
        std::vector<uint64_t> tj_coeffs = tj_eval[j];
        bit_reverse_permute(tj_coeffs);
        intt(tj_coeffs.data(), ctx_n);

        std::fill(tj_padded.begin(), tj_padded.end(), 0);
        std::copy(tj_coeffs.begin(), tj_coeffs.end(), tj_padded.begin());
        ntt(tj_padded.data(), ctx_2b);
        const uint64_t* wj_ntt = nullptr;
        if (has_witness_2b_ntt) {
            wj_ntt = witness_polys.coeffs_ntt_2b[j].data();
        } else {
            std::fill(wj_padded.begin(), wj_padded.end(), 0);
            std::copy(
                witness_polys.coeffs[j].begin(),
                witness_polys.coeffs[j].end(),
                wj_padded.begin()
            );
            ntt(wj_padded.data(), ctx_2b);
            wj_ntt = wj_padded.data();
        }

        for (size_t k = 0; k < ctx_2b.n; ++k) {
            right_product_evals[k] = add_mod(
                right_product_evals[k],
                mult_mod(tj_padded[k], wj_ntt[k])
            );
        }
    }
    intt(right_product_evals.data(), ctx_2b);
    std::vector<uint64_t> right_poly = std::move(right_product_evals);
    right_poly.resize(std::max<size_t>(1, B * 2 - 1));
    while (right_poly.size() > 1 && right_poly.back() == 0) {
        right_poly.pop_back();
    }

    const size_t f_size = std::max(right_poly.size(), left_poly.size());
    res.F_coeffs.assign(f_size, 0);
    for (size_t k = 0; k < f_size; ++k) {
        uint64_t lv = k < left_poly.size() ? left_poly[k] : 0;
        uint64_t rv = k < right_poly.size() ? right_poly[k] : 0;
        res.F_coeffs[k] = sub_mod(lv, rv);
    }
    while (res.F_coeffs.size() > 1 && res.F_coeffs.back() == 0) {
        res.F_coeffs.pop_back();
    }

    uni_sumcheck(B, res.F_coeffs, res.q_coeffs, res.r_coeffs, res.c, res.remainder_sum);
    if (res.q_coeffs.size() < B) {
        res.q_coeffs.resize(B, 0);
    }

    return res;
}
