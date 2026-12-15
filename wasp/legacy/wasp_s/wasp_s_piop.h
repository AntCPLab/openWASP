#pragma once
#include <vector>
#include <cstdint>
#include <algorithm>
#include "seal/seal.h"
#include "seal/util/ntt.h"
#include "wasp/legacy/wasp_pcs/wasp_pcs_simd.h"
#include <NTL/ZZ_pX.h>

using namespace std;
using namespace NTL;

using Clock = std::chrono::high_resolution_clock;

inline uint64_t eval_poly(std::vector<uint64_t>& coeffs, uint64_t z) {
    return eval_poly(static_cast<const std::vector<uint64_t>&>(coeffs), z);
}

// we use this: 
void batch_mult_check_fast(
    uint64_t log_slots,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<std::vector<uint64_t>> &g_coeffs,
    const std::vector<std::vector<uint64_t>> &h_coeffs,
    const std::vector<uint64_t> &beta,        // weights
    std::vector<uint64_t> &q_coeffs           // output coefficients of q(X)
) {
    std::cout << "============= BATCH TEST sum beta_k*(f_k*g_k - h_k) = q*z (z = X^N + 1) [FAST] =============\n";

    uint64_t N = 1ULL << log_slots;
    size_t batch_size = f_coeffs.size();
    if (!(g_coeffs.size() == batch_size &&
          h_coeffs.size() == batch_size &&
          beta.size()    == batch_size)) {
        std::cerr << "batch_mult_check_fast: size mismatch\n";
        return;
    }

    // -----------------------------
    // 1. NTT tables (only convolution NTT)
    //    Only one set of conv NTT needed: to perform full convolution f_k*g_k, then fold F_k to get h_k (if needed).
    //    Here we only need F_k to construct E(X) = sum beta_k*(F_k - h_k).
    // -----------------------------
    uint64_t log_L = log_slots + 1; // L = 2N
    uint64_t L = 1ULL << log_L;

    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    seal::util::CreateNTTTables(
        log_L,
        std::vector<seal::Modulus>{ seal::Modulus(PR) },
        ntt_conv_ptr,
        seal::MemoryPoolHandle::Global()
    );
    std::cout << "Convolution NTT tables (length " << L << ") created.\n";

    // -----------------------------
    // 2. Accumulate E(X) = sum_k beta_k * (f_k*g_k - h_k)
    //    Calculate F_k(X) = f_k*g_k (full convolution) using conv NTT
    // -----------------------------
    // E's degree < 2N-1, initially use array of length 2N to hold all coefficients

    auto start = Clock::now();
    std::vector<uint64_t> E_poly(2 * N, 0);

    for (size_t k = 0; k < batch_size; ++k) {
        const auto &f_vec = f_coeffs[k];
        const auto &g_vec = g_coeffs[k];
        const auto &h_vec = h_coeffs[k];

        // Only supports degree < N
        if (f_vec.size() > N || g_vec.size() > N || h_vec.size() > N) {
            std::cerr << "batch_mult_check_fast: poly degree >= N at index " << k << "\n";
            return;
        }

        // 2a. Calculate F_k(X) = f_k*g_k (full convolution) using conv NTT
        std::vector<uint64_t> f_pad(L, 0), g_pad(L, 0);
        for (size_t i = 0; i < f_vec.size(); ++i) f_pad[i] = f_vec[i];
        for (size_t i = 0; i < g_vec.size(); ++i) g_pad[i] = g_vec[i];

        seal::util::ntt_negacyclic_harvey(f_pad.data(), *ntt_conv_ptr);
        seal::util::ntt_negacyclic_harvey(g_pad.data(), *ntt_conv_ptr);
        for (size_t i = 0; i < L; ++i) {
            f_pad[i] = mult_mod(f_pad[i], g_pad[i]);
        }
        seal::util::inverse_ntt_negacyclic_harvey(f_pad.data(), *ntt_conv_ptr);

        // f_pad[0..2N-2] are coefficients of F_k
        // 2b. Construct D_k(X) = F_k(X) - h_k(X), multiply by beta_k, add to E_poly
        uint64_t beta_k = mod(beta[k]);  // assume beta[k] < PR
        for (size_t i = 0; i < 2 * N && i < L; ++i) {
            uint64_t Fki = f_pad[i];
            uint64_t hki = (i < h_vec.size() ? h_vec[i] : 0);
            // D_k[i] = Fki - hki
            uint64_t Dki = (hki == 0) ? Fki : mod(Fki + PR - hki);
            // beta_k * Dki
            uint64_t term = mult_mod(beta_k, Dki);
            // E[i] += term
            E_poly[i] = (term == 0) ? E_poly[i] : mod(E_poly[i] + term);
        }
    }

    // At this point E_poly contains coefficients of E(X) = sum beta_k (f_k*g_k - h_k), degree < 2N-1.

    // -----------------------------
    // 3. Use E(X) = q(X)*(X^N+1) to recover q(X)
    //    E(X) = q(X)X^N + q(X)
    //    => For 0 <= i < N: E[i] = q_i, E[i+N] = q_i
    // -----------------------------
    std::vector<uint64_t> q_vec(N, 0);
    for (size_t i = 0; i < N; ++i) {
        q_vec[i] = E_poly[i + N]; // Or E_poly[i], theoretically should be equal
    }

    // Consistency check: E[i] == E[i+N]
    bool consistent = true;
    for (size_t i = 0; i < N; ++i) {
        if (E_poly[i] != E_poly[i + N]) {
            consistent = false;
            break;
        }
    }
    std::cout << "E[i] == E[i+N] consistency: " << (consistent ? "OK" : "FAIL") << "\n";

    // -----------------------------
    // 4. Output q_coeffs (trailing zeros removed)
    // -----------------------------
    long deg_q = (long)N - 1;
    while (deg_q >= 0 && q_vec[(size_t)deg_q] == 0) --deg_q;
    if (deg_q < 0) {
        // All zeros, zero polynomial
        q_coeffs.assign(1, 0);
    } else {
        q_coeffs.assign(q_vec.begin(), q_vec.begin() + deg_q + 1);
    }

    auto end = Clock::now();
    std::cout << "Time elapsed: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << " ms\n";

    // -----------------------------
    // 5. (Optional) Overall verification at random r:
    //    sum_k beta_k (f_k(r)*g_k(r) - h_k(r)) == q(r)*z(r)
    // -----------------------------
    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    uint64_t r_point = mod(uniform_num(eng));

    // z(X) = X^N + 1
    uint64_t zr = 1;
    {
        // zr = r^N + 1
        uint64_t r_pow = 1;
        for (uint64_t i = 0; i < N; ++i) r_pow = mult_mod(r_pow, r_point);
        zr = mod(r_pow + 1);
    }

    uint64_t left = 0;
    for (size_t k = 0; k < batch_size; ++k) {
        const auto &f_vec = f_coeffs[k];
        const auto &g_vec = g_coeffs[k];
        const auto &h_vec = h_coeffs[k];

        uint64_t fr = eval_poly(f_vec, r_point);
        uint64_t gr = eval_poly(g_vec, r_point);
        uint64_t hr = eval_poly(h_vec, r_point);
        uint64_t tmp = mod(mult_mod(fr, gr) + PR - hr); // f_k(r)*g_k(r) - h_k(r)
        tmp = mult_mod(tmp, mod(beta[k]));
        left = mod(left + tmp);
    }

    uint64_t qr = eval_poly(q_vec, r_point);
    uint64_t right = mult_mod(qr, zr);

    std::cout << "Random r = " << r_point << "\n";
    std::cout << "Left  = sum beta_k*(f_k(r)*g_k(r) - h_k(r)) = " << left << "\n";
    std::cout << "Right = q(r)*z(r) = " << right << "\n";

    if (left == right) {
        std::cout << "[OK] batch mult check holds at r\n";
    } else {
        std::cout << "[FAIL] batch mult check mismatch at r\n";
    }
}


void simd_mult_check(
    ProverParams &pp,
    std::vector<std::vector<uint64_t>>& f_coeffs, 
    std::vector<std::vector<uint64_t>>& q_coeffs,
    std::vector<std::vector<uint64_t>>& h_coeffs,
    std::vector<std::vector<uint64_t>>& g_coeffs,
    ZZ_pX& vanishing_polys
) {
    // Initialize modulus
    ZZ p;      
    p = conv<ZZ>(pp.t); 
    ZZ_p::init(p); 
    
    size_t batch_size = f_coeffs.size();
    if (!(g_coeffs.size() == batch_size &&
          q_coeffs.size() == batch_size &&
          h_coeffs.size() == batch_size)) {
        std::cerr << "simd_mult_check: size mismatch in input vectors" << std::endl;
        return;
    }
    // Perform mult_check separately for each "line" (polynomial pair f_i, g_i)
    for (size_t idx = 0; idx < batch_size; ++idx) {
        const auto &f_i = f_coeffs[idx];
        const auto &g_i = g_coeffs[idx];
        size_t num_polys = std::max(f_i.size(), g_i.size());

        ZZ_pX f, g, h;
        // construct NTL f, g
        for (size_t i = 0; i < num_polys; i++) {
            if (i < f_i.size())
                SetCoeff(f, i, conv<ZZ_p>(f_i[i]));
            else
                SetCoeff(f, i, ZZ_p::zero());
            if (i < g_i.size())
                SetCoeff(g, i, conv<ZZ_p>(g_i[i]));
            else
                SetCoeff(g, i, ZZ_p::zero());
        }
        // h = f * g mod vanishing_polys
        h = MulMod(f, g, vanishing_polys);
        // fg_ntl = f * g - h
        ZZ_pX fg_ntl = f * g - h;
        ZZ_pX q_ntl, r_ntl;
        DivRem(q_ntl, r_ntl, fg_ntl, vanishing_polys);

        if (deg(r_ntl) != (-1)) {
            std::cout << "line " << idx << ", deg(r_ntl): " << deg(r_ntl) << std::endl;
            return;
        }
        // return q_ntl, h to q_coeffs[idx], h_coeffs[idx]
        q_coeffs[idx].assign(deg(q_ntl) + 1, 0);
        for (long i = 0; i <= deg(q_ntl); i++) {
            q_coeffs[idx][i] = conv<uint64_t>(q_ntl[i]);
        }
        h_coeffs[idx].assign(deg(h) + 1, 0);
        for (long i = 0; i <= deg(h); i++) {
            h_coeffs[idx][i] = conv<uint64_t>(h[i]);
        }
    }
}

void batch_mult_check(
    ProverParams &pp,
    std::vector<std::vector<uint64_t>>& f_coeffs, 
    std::vector<std::vector<uint64_t>>& g_coeffs,
    std::vector<std::vector<uint64_t>>& h_coeffs,
    std::vector<uint64_t>& q_coeffs,
    std::vector<uint64_t>& beta,
    ZZ_pX& vanishing_polys
) {
    // Initialize modulus
    ZZ p;      
    p = conv<ZZ>(pp.t); 
    ZZ_p::init(p); 
    
    size_t batch_size = f_coeffs.size();
    if (!(g_coeffs.size() == batch_size &&
          h_coeffs.size() == batch_size)) {
        std::cerr << "simd_mult_check: size mismatch in input vectors" << std::endl;
        return;
    }
    ZZ_pX fg_ntl = ZZ_pX::zero();
    // Perform mult_check separately for each "line" (polynomial pair f_i, g_i)
    for (size_t idx = 0; idx < batch_size; ++idx) {
        const auto &f_i = f_coeffs[idx];
        const auto &g_i = g_coeffs[idx];
        const auto &h_i = h_coeffs[idx];
        size_t num_polys = h_i.size();

        ZZ_pX f, g, h;
        // construct NTL f, g
        for (size_t i = 0; i < num_polys; i++) {
            if (i < f_i.size())
                SetCoeff(f, i, conv<ZZ_p>(f_i[i]));
            else
                SetCoeff(f, i, ZZ_p::zero());
            if (i < g_i.size())
                SetCoeff(g, i, conv<ZZ_p>(g_i[i]));
            else
                SetCoeff(g, i, ZZ_p::zero());
            if (i < h_i.size())
                SetCoeff(h, i, conv<ZZ_p>(h_i[i]));
            else
                SetCoeff(h, i, ZZ_p::zero());
        }
        // fg_ntl = f * g - h
        fg_ntl += beta[idx] * (f * g - h);
    }

    ZZ_pX q_ntl, r_ntl;
    DivRem(q_ntl, r_ntl, fg_ntl, vanishing_polys);

    if (deg(r_ntl) != (-1)) {
        std::cout << "deg(r_ntl): " << deg(r_ntl) << ", not equal" << std::endl;
        return;
    }
    // return q_ntl, h to q_coeffs[idx], h_coeffs[idx]
    q_coeffs.assign(deg(q_ntl) + 1, 0);
    for (long i = 0; i <= deg(q_ntl); i++) {
        q_coeffs[i] = conv<uint64_t>(q_ntl[i]);
    }
}
