#pragma once

#include <vector>
#include <random>
#include <iostream>

#include "wasp/legacy/wasp_pcs/wasp_pcs_simd_chunked.h"   // Contains: PolyUniverse, CommitResult, OpenResult, build_poly_universe, commit_polys_by_chunks, open_polys_by_chunks, verify_polys_by_chunks

// Should already have: mod, add_mod, mult_mod, eval_poly, PR constants, etc.

struct MultPCSProof {
    CommitResult commit_res;      // Chunked commitments of all f,g,h,q
    PolyUniverse uni;             // Gamma per polynomial (for PCS)
    uint64_t z;                   // PCS evaluation point
    OpenResult open_res;          // Quotient, macp_zero and f_z from PCS open
    std::vector<uint64_t> beta;   // Beta_k used for multiplication constraints (Verifier must know)
    std::vector<std::vector<uint64_t>> f_coeffs;
    std::vector<std::vector<uint64_t>> g_coeffs;
    std::vector<std::vector<uint64_t>> h_coeffs;
    std::vector<uint64_t> q_coeffs;
};


// Computes q(X) such that:
//   E(X) = sum_k beta_k*(f_k(X)*g_k(X) - h_k(X)) = q(X)*(X^N+1)
// Returns q_coeffs
inline void mult_prover_compute_q(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<std::vector<uint64_t>> &g_coeffs,
    const std::vector<std::vector<uint64_t>> &h_coeffs,
    const std::vector<uint64_t> &beta,        // polys_num random beta[k]
    std::vector<uint64_t> &q_coeffs
) {
    uint64_t N = f_coeffs[0].size();
    size_t polys_num = f_coeffs.size();
    if (!(g_coeffs.size() == polys_num &&
          h_coeffs.size() == polys_num &&
          beta.size()    == polys_num)) {
        throw std::runtime_error("mult_prover_compute_q: size mismatch");
    }

    uint64_t L = 2 * N; // Original code has L as 2N

    std::vector<uint64_t> E_poly(2 * N, 0);

    for (size_t k = 0; k < polys_num; ++k) {
        const auto &f_vec = f_coeffs[k];
        const auto &g_vec = g_coeffs[k];
        const auto &h_vec = h_coeffs[k];

        if (f_vec.size() > N || g_vec.size() > N || h_vec.size() > N) {
            throw std::runtime_error("mult_prover_compute_q: poly degree >= N");
        }

        std::vector<uint64_t> f_pad(L, 0), g_pad(L, 0);
        for (size_t i = 0; i < f_vec.size(); ++i) f_pad[i] = f_vec[i];
        for (size_t i = 0; i < g_vec.size(); ++i) g_pad[i] = g_vec[i];

        seal::util::ntt_negacyclic_harvey(f_pad.data(), *pp.ntt_conv_ptr);
        seal::util::ntt_negacyclic_harvey(g_pad.data(), *pp.ntt_conv_ptr);
        for (size_t i = 0; i < L; ++i) {
            f_pad[i] = mult_mod(f_pad[i], g_pad[i]);
        }
        seal::util::inverse_ntt_negacyclic_harvey(f_pad.data(), *pp.ntt_conv_ptr);

        uint64_t beta_k = mod(beta[k]);
        for (size_t i = 0; i < 2 * N && i < L; ++i) {
            uint64_t Fki = f_pad[i];
            uint64_t hki = (i < h_vec.size() ? h_vec[i] : 0);
            uint64_t Dki = (hki == 0) ? Fki : mod(Fki + PR - hki);
            uint64_t term = mult_mod(beta_k, Dki);
            E_poly[i] = (term == 0) ? E_poly[i] : mod(E_poly[i] + term);
        }
    }

    // E(X) = q(X)*(X^N + 1), q(X) degree < N
    std::vector<uint64_t> q_vec(N, 0);
    for (size_t i = 0; i < N; ++i) {
        q_vec[i] = E_poly[i + N];
    }

    long deg_q = (long)N - 1;
    while (deg_q >= 0 && q_vec[(size_t)deg_q] == 0) --deg_q;
    if (deg_q < 0) {
        q_coeffs.assign(1, 0);
    } else {
        q_coeffs.assign(q_vec.begin(), q_vec.begin() + deg_q + 1);
    }
}


// Prover: Given f,g,h,beta, computes q, then performs PCS commit + open
inline MultPCSProof mult_pcs_prover(
    ProverParams &pp,
    std::default_random_engine &e1,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<std::vector<uint64_t>> &g_coeffs,
    const std::vector<std::vector<uint64_t>> &h_coeffs,
    const std::vector<uint64_t>            &beta
) {

    size_t poly_num = f_coeffs.size();

    if (g_coeffs.size() != poly_num ||
        h_coeffs.size() != poly_num ||
        beta.size()     != poly_num) {
        throw std::runtime_error("mult_pcs_prover: size mismatch");
    }

    // 1. Copy to local (could also use references, done here for convenience in proof storage)
    std::vector<std::vector<uint64_t>> f_vec = f_coeffs;
    std::vector<std::vector<uint64_t>> g_vec = g_coeffs;
    std::vector<std::vector<uint64_t>> h_vec = h_coeffs;
    std::vector<uint64_t> beta_vec = beta;

    // 2. Compute q(X)
    std::vector<uint64_t> q_coeffs;
    auto mult_start = std::chrono::high_resolution_clock::now();
    mult_prover_compute_q(pp, f_vec, g_vec, h_vec, beta_vec, q_coeffs);
    auto mult_end = std::chrono::high_resolution_clock::now();
    std::cout << "Mult compute q time: "
              << std::chrono::duration<double>(mult_end - mult_start).count()
              << " s\n";

    // std::vector<uint64_t> q_vec_padded(pp.slots, 0);
    // for (size_t i = 0; i < q_coeffs.size(); ++i) {
    //     q_vec_padded[i] = q_coeffs[i];
    // }

    // 3. Organize as families = {f, g, h, q}
    // families: [family][poly][coeff]
    std::vector<std::vector<std::vector<uint64_t>>> families;
    families.push_back(f_vec);                                // family 0: all f_k
    families.push_back(g_vec);                                // family 1: all g_k
    families.push_back(h_vec);                                // family 2: all h_k
    // families.push_back(std::vector<std::vector<uint64_t>>{q_coeffs});

    // 4. Build PolyUniverse (gamma per polynomial for PCS)
    PolyUniverse uni = build_poly_universe(families, pp.t, e1);

    // 5. PCS commit (automatically chunk by slots)
    CommitResult commit_res = commit_polys_by_chunks(pp, families);

    // 6. Select PCS evaluation point z
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);
    uint64_t z = mod(uniform_num(e1));

    // 7. PCS open (based on chunks)
    OpenResult open_res = open_polys_by_chunks(pp, commit_res, uni, z);

    // Summary output
    MultPCSProof proof;
    proof.commit_res = std::move(commit_res);
    proof.uni        = std::move(uni);
    proof.z          = z;
    proof.open_res   = std::move(open_res);
    proof.beta       = std::move(beta_vec);
    proof.f_coeffs   = std::move(f_vec);
    proof.g_coeffs   = std::move(g_vec);
    proof.h_coeffs   = std::move(h_vec);
    proof.q_coeffs   = std::move(q_coeffs);
    return proof;
}

// Verification of multiplication constraint at random point:
// sum_k beta_k*(f_k(r)*g_k(r) - h_k(r)) == q(r)*(r^N+1) ?
inline bool mult_verify_check_relation(
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<std::vector<uint64_t>> &g_coeffs,
    const std::vector<std::vector<uint64_t>> &h_coeffs,
    const std::vector<uint64_t> &beta,
    const std::vector<uint64_t> &q_coeffs,
    uint64_t N
) {
    size_t polys_num = f_coeffs.size();
    if (!(g_coeffs.size() == polys_num &&
          h_coeffs.size() == polys_num &&
          beta.size() == polys_num)) {
        std::cerr << "mult_verify_check_relation: size mismatch\n";
        return false;
    }

    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    uint64_t r_point = mod(uniform_num(eng));

    // z(X) = X^N + 1
    uint64_t zr = 1;
    {
        uint64_t r_pow = 1;
        for (uint64_t i = 0; i < N; ++i) r_pow = mult_mod(r_pow, r_point);
        zr = mod(r_pow + 1);
    }

    uint64_t left = 0;
    for (size_t k = 0; k < polys_num; ++k) {
        const auto &f_vec = f_coeffs[k];
        const auto &g_vec = g_coeffs[k];
        const auto &h_vec = h_coeffs[k];

        uint64_t fr = eval_poly(f_vec, r_point);
        uint64_t gr = eval_poly(g_vec, r_point);
        uint64_t hr = eval_poly(h_vec, r_point);
        uint64_t tmp = mod(mult_mod(fr, gr) + PR - hr);
        tmp = mult_mod(tmp, mod(beta[k]));
        left = mod(left + tmp);
    }

    uint64_t qr = eval_poly(q_coeffs, r_point);
    uint64_t right = mult_mod(qr, zr);

    std::cout << "[MultCheck] r = " << r_point
              << ", Left = " << left
              << ", Right = " << right << std::endl;

    return left == right;
}

// Integrated PCS + Mult Verifier
inline bool mult_pcs_verifier(
    VerifierParams &vp,
    const MultPCSProof &proof
) {
    const CommitResult &commit_res = proof.commit_res;
    const PolyUniverse &uni        = proof.uni;
    const OpenResult   &orst       = proof.open_res;
    uint64_t z = proof.z;
    uint64_t N = proof.f_coeffs[0].size(); // Should equal Prover's N

    // 1. PCS verification: call encapsulated verify_polys_by_chunks
    bool pcs_ok = verify_polys_by_chunks(vp, commit_res, uni, orst, z);
    std::cout << "[PCS] verification: " << (pcs_ok ? "OK" : "FAIL") << std::endl;
    if (!pcs_ok) return false;

    // 2. Multiplication constraint verification: sum beta_k*(f_k*g_k - h_k) == q*(X^N+1)
    bool mult_ok = mult_verify_check_relation(
        proof.f_coeffs,
        proof.g_coeffs,
        proof.h_coeffs,
        proof.beta,
        proof.q_coeffs,
        N
    );
    std::cout << "[Mult] relation check: " << (mult_ok ? "OK" : "FAIL") << std::endl;

    return pcs_ok && mult_ok;
}