#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "wasp/wasp_pcs/wasp_pcs_simd_batch.h"

namespace wasp_s
{

using Clock = std::chrono::high_resolution_clock;
constexpr size_t kOpeningPointCount = 3;

struct SimdMultGeneralProof
{
    GeneralCommitment commitment;

    std::vector<std::vector<uint64_t>> opened_values;
    std::vector<uint64_t> opening_points;

    seal::Ciphertext opening_quotient;
    seal::Ciphertext macp_zero;

    seal::Ciphertext q_commitment;
    seal::Ciphertext q_opening_quotient;
    seal::Ciphertext q_macp_zero;
    std::vector<uint64_t> q_values;

    std::vector<uint64_t> gammas;
    std::vector<uint64_t> beta;

    size_t poly_count = 0;
    size_t ring_size = 0;
};

struct OptSingleQParams
{
    std::vector<seal::Ciphertext> lambda_chunks;
    std::vector<seal::Ciphertext> lambda_cph_0123;
};

inline OptSingleQParams setup_opt_single_q_params(
    ProverParams &pp,
    VerifierParams &vp,
    size_t coeff_count)
{
    OptSingleQParams params;
    const size_t chunk_size = pp.slots;
    const size_t chunk_count = (coeff_count + chunk_size - 1) / chunk_size;
    params.lambda_chunks.resize(chunk_count);
    params.lambda_cph_0123.resize(kOpeningPointCount + 1);

    // Each lambda ciphertext needs fresh encryption randomness.
    std::stringstream ss;

    for (size_t chunk = 0; chunk < chunk_count; ++chunk)
    {
        seal::Plaintext lambda_plain;
        lambda_plain.resize(chunk_size);
        for (size_t i = 0; i < chunk_size; ++i)
        {
            lambda_plain[i] = 0;
        }
        for (size_t i = 0; i < chunk_size; ++i)
        {
            const size_t power_idx = chunk * chunk_size + i;
            lambda_plain[i] = (power_idx < vp.lambda_vec.size()) ? vp.lambda_vec[power_idx] : 0;
        }

        static_cast<seal::Encryptor &>(*pp.encryptor_ptr).encrypt_symmetric(lambda_plain, params.lambda_chunks[chunk]);
        ss.str("");
        ss.clear();
        params.lambda_chunks[chunk].save(ss);
        params.lambda_chunks[chunk].load(pp.bgv_context, ss);
    }

    for (size_t i = 0; i < params.lambda_cph_0123.size(); ++i)
    {
        seal::Plaintext lambda_plain;
        lambda_plain.resize(1);
        lambda_plain[0] = (i < vp.lambda_vec.size()) ? vp.lambda_vec[i] : 0;

        static_cast<seal::Encryptor &>(*pp.encryptor_ptr).encrypt_symmetric(lambda_plain, params.lambda_cph_0123[i]);
        ss.str("");
        ss.clear();
        params.lambda_cph_0123[i].save(ss);
        params.lambda_cph_0123[i].load(pp.bgv_context, ss);
    }

    return params;
}

inline void opt_single_commit(
    ProverParams &pp,
    const OptSingleQParams &opt_params,
    const std::vector<uint64_t> &f_vec,
    seal::Ciphertext &commitment,
    uint64_t &macp_f)
{
    const size_t chunk_size = pp.slots;
    const size_t chunk_count = (f_vec.size() + chunk_size - 1) / chunk_size;
    if (chunk_count > opt_params.lambda_chunks.size())
    {
        throw std::runtime_error("opt_single_commit: insufficient lambda chunks");
    }

    bool acc_initialized = false;
    for (size_t chunk = 0; chunk < chunk_count; ++chunk)
    {
        const size_t start = chunk * chunk_size;
        const size_t len = std::min(chunk_size, f_vec.size() - start);

        seal::Plaintext f_plain;
        f_plain.resize(chunk_size);
        for (size_t k = 0; k < chunk_size; ++k)
        {
            f_plain[k] = 0;
        }
        f_plain[0] = f_vec[start];
        for (size_t k = 1; k < len; ++k)
        {
            const uint64_t neg_f = (f_vec[start + k] == 0) ? 0 : pp.t - f_vec[start + k];
            const size_t idx = (pp.slots - k) % pp.slots;
            f_plain[idx] = neg_f;
        }

        bool all_zero = true;
        for (size_t k = 0; k < chunk_size; ++k)
        {
            if (f_plain[k] != 0)
            {
                all_zero = false;
                break;
            }
        }
        if (all_zero)
        {
            continue;
        }

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(opt_params.lambda_chunks[chunk], f_plain, temp);
        if (!acc_initialized)
        {
            commitment = temp;
            acc_initialized = true;
        }
        else
        {
            pp.evaluator_ptr->add_inplace(commitment, temp);
        }
    }

    if (!acc_initialized)
    {
        pp.encryptor_ptr->encrypt_zero_symmetric(commitment);
    }

    if (static_cast<size_t>(pp.counter) >= pp.voleu.size())
    {
        throw std::runtime_error("opt_single_commit: empty vole triples");
    }

    seal::Plaintext mask_plain;
    mask_plain.resize(1);
    mask_plain[0] = pp.voleu[pp.counter];
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    macp_f = pp.volew[pp.counter];
    pp.counter += 1;
}

inline void opt_single_open(
    ProverParams &pp,
    const OptSingleQParams &opt_params,
    const std::vector<uint64_t> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    std::vector<uint64_t> &f_z,
    seal::Ciphertext &proof,
    seal::Ciphertext &macp_zero,
    uint64_t macp_f,
    uint64_t &macp_q)
{
    if (z_vec.size() != kOpeningPointCount)
    {
        throw std::runtime_error("opt_single_open: expected three opening points");
    }

    std::vector<std::vector<uint64_t>> f_z_nested;
    std::vector<uint64_t> q_coeffs;
    std::vector<std::vector<uint64_t>> polys{f_coeffs};
    std::vector<uint64_t> gammas{1};
    open_on_three_points(polys, gammas, z_vec[0], z_vec[1], z_vec[2], f_z_nested, q_coeffs);
    f_z = f_z_nested[0];

    opt_single_commit(pp, opt_params, q_coeffs, proof, macp_q);

    Cubic t = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);
    std::vector<uint64_t> t_coeffs{
        mult_mod(macp_q, t.c0),
        mult_mod(macp_q, t.c1),
        mult_mod(macp_q, t.c2),
        macp_q};

    seal::Ciphertext acc_cph;
    bool acc_initialized = false;
    for (size_t i = 0; i < t_coeffs.size(); ++i)
    {
        seal::Plaintext coeff_plain;
        coeff_plain.resize(pp.slots);
        for (size_t j = 0; j < pp.slots; ++j)
        {
            coeff_plain[j] = t_coeffs[i];
        }

        seal::Ciphertext temp_cph;
        pp.evaluator_ptr->multiply_plain(opt_params.lambda_cph_0123[i], coeff_plain, temp_cph);
        if (!acc_initialized)
        {
            acc_cph = temp_cph;
            acc_initialized = true;
        }
        else
        {
            pp.evaluator_ptr->add_inplace(acc_cph, temp_cph);
        }
    }

    seal::Plaintext macp_f_plain;
    macp_f_plain.resize(1);
    macp_f_plain[0] = macp_f;
    pp.evaluator_ptr->sub_plain(acc_cph, macp_f_plain, macp_zero);
}

inline bool opt_single_verify(
    VerifierParams &vp,
    const seal::Ciphertext &commitment,
    const seal::Ciphertext &proof,
    const seal::Ciphertext &macp_zero,
    const std::vector<uint64_t> &f_z,
    const std::vector<uint64_t> &z_vec)
{
    if (z_vec.size() != kOpeningPointCount || f_z.size() != kOpeningPointCount)
    {
        std::cout << "opt_single_verify: expected three values\n";
        return false;
    }
    if (vp.counter + 2 > static_cast<int>(vp.volev.size()))
    {
        std::cout << "opt_single_verify: VOLE insufficient\n";
        return false;
    }

    seal::Plaintext commitment_plain;
    vp.decryptor_ptr->decrypt(commitment, commitment_plain);
    uint64_t commitment_value = mod(commitment_plain[0]);

    uint64_t K_f = add_mod(
        vp.volev[vp.counter],
        vp.t - mult_mod(vp.Delta, commitment_value));
    vp.counter += 1;

    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);
    uint64_t proof_value = mod(proof_plain[0]);

    uint64_t K_q = add_mod(
        vp.volev[vp.counter],
        vp.t - mult_mod(vp.Delta, proof_value));
    vp.counter += 1;

    Quad L1 = lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]);
    Quad L2 = lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]);
    Quad L3 = lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]);

    uint64_t lam = vp.lambda_vec[1];
    uint64_t interp_coeff_2 = add_mod(
        add_mod(mult_mod(f_z[0], L1.a), mult_mod(f_z[1], L2.a)),
        mult_mod(f_z[2], L3.a));
    uint64_t interp_coeff_1 = add_mod(
        add_mod(mult_mod(f_z[0], L1.b), mult_mod(f_z[1], L2.b)),
        mult_mod(f_z[2], L3.b));
    uint64_t interp_coeff_0 = add_mod(
        add_mod(mult_mod(f_z[0], L1.c), mult_mod(f_z[1], L2.c)),
        mult_mod(f_z[2], L3.c));
    uint64_t value_at_lambda = eval_poly({interp_coeff_0, interp_coeff_1, interp_coeff_2}, lam);

    Cubic t = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);
    uint64_t t_eval = eval_poly({t.c0, t.c1, t.c2, 1}, lam);

    uint64_t K_fn = add_mod(K_f, mult_mod(vp.Delta, value_at_lambda));
    uint64_t macv_zero = add_mod(mult_mod(K_q, t_eval), vp.t - K_fn);

    seal::Plaintext macp_zero_plain;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    uint64_t macp_zero_value = mod(macp_zero_plain[0]);

    if (macp_zero_value != macv_zero)
    {
        std::cout << "opt_single_verify failed: "
                  << macp_zero_value << " vs " << macv_zero << std::endl;
        return false;
    }

    return true;
}

inline void compute_batch_mult_quotient(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<std::vector<uint64_t>> &g_coeffs,
    const std::vector<std::vector<uint64_t>> &h_coeffs,
    const std::vector<uint64_t> &beta,
    std::vector<uint64_t> &q_coeffs)
{
    const size_t poly_count = f_coeffs.size();
    if (poly_count == 0 ||
        g_coeffs.size() != poly_count ||
        h_coeffs.size() != poly_count || beta.size() != poly_count)
    {
        throw std::runtime_error("compute_batch_mult_quotient: input size mismatch");
    }

    const size_t ring_size = f_coeffs[0].size();
    const size_t conv_size = 2 * ring_size;
    std::vector<uint64_t> quotient(ring_size, 0);
    std::vector<uint64_t> f_pad(conv_size, 0);
    std::vector<uint64_t> g_pad(conv_size, 0);

    for (size_t k = 0; k < poly_count; ++k)
    {
        if (f_coeffs[k].size() != ring_size ||
            g_coeffs[k].size() != ring_size || h_coeffs[k].size() != ring_size)
        {
            throw std::runtime_error("compute_batch_mult_quotient: inconsistent polynomial length");
        }

        std::fill(f_pad.begin(), f_pad.end(), 0);
        std::fill(g_pad.begin(), g_pad.end(), 0);
        std::copy(f_coeffs[k].begin(), f_coeffs[k].end(), f_pad.begin());
        std::copy(g_coeffs[k].begin(), g_coeffs[k].end(), g_pad.begin());

        seal::util::ntt_negacyclic_harvey(f_pad.data(), *pp.ntt_conv_ptr);
        seal::util::ntt_negacyclic_harvey(g_pad.data(), *pp.ntt_conv_ptr);
        for (size_t i = 0; i < conv_size; ++i)
        {
            f_pad[i] = mult_mod(f_pad[i], g_pad[i]);
        }
        seal::util::inverse_ntt_negacyclic_harvey(f_pad.data(), *pp.ntt_conv_ptr);

        const uint64_t beta_k = beta[k];
        for (size_t i = 0; i < ring_size; ++i)
        {
            // Reuse the product already computed for the quotient; no extra NTT.
            if (h_coeffs[k][i] != add_mod(f_pad[i], PR - f_pad[i + ring_size]))
                throw std::invalid_argument("witness violates the ring multiplication relation");
            quotient[i] = add_mod(quotient[i], mult_mod(beta_k, f_pad[i + ring_size]));
        }
    }

    q_coeffs = std::move(quotient);
}

inline bool check_opened_mult_relation(const SimdMultGeneralProof &proof)
{
    const size_t point_count = proof.opening_points.size();
    if (point_count != kOpeningPointCount || proof.beta.size() != proof.poly_count ||
        proof.opened_values.size() != 3 * proof.poly_count ||
        proof.q_values.size() != point_count)
    {
        std::cout << "[Mult] invalid opened value layout\n";
        return false;
    }

    for (size_t k = 0; k < proof.poly_count; ++k)
    {
        if (proof.opened_values[k].size() != point_count ||
            proof.opened_values[proof.poly_count + k].size() != point_count ||
            proof.opened_values[2 * proof.poly_count + k].size() != point_count)
        {
            std::cout << "[Mult] inconsistent opened point count\n";
            return false;
        }
    }

    for (size_t j = 0; j < point_count; ++j)
    {
        const uint64_t r = proof.opening_points[j];
        uint64_t lhs = 0;
        for (size_t k = 0; k < proof.poly_count; ++k)
        {
            const uint64_t fr = proof.opened_values[k][j];
            const uint64_t gr = proof.opened_values[proof.poly_count + k][j];
            const uint64_t hr = proof.opened_values[2 * proof.poly_count + k][j];
            const uint64_t diff = add_mod(mult_mod(fr, gr), PR - hr);
            lhs = add_mod(lhs, mult_mod(proof.beta[k], diff));
        }

        const uint64_t q_r = proof.q_values[j];
        const uint64_t vanishing_r = add_mod(pow_mod(r, proof.ring_size), 1);
        const uint64_t rhs = mult_mod(q_r, vanishing_r);

        std::cout << "[Mult] challenge[" << j << "] = " << r
                  << ", lhs = " << lhs
                  << ", rhs = " << rhs << std::endl;

        if (lhs != rhs)
        {
            return false;
        }
    }

    return true;
}

inline SimdMultGeneralProof prove_simd_mult_with_general_pcs(
    ProverParams &pp,
    const OptSingleQParams &opt_q_params,
    std::default_random_engine &eng,
    std::vector<std::vector<uint64_t>> f_coeffs,
    std::vector<std::vector<uint64_t>> g_coeffs,
    std::vector<std::vector<uint64_t>> h_coeffs,
    std::vector<uint64_t> beta)
{
    const size_t poly_count = f_coeffs.size();
    if (poly_count == 0 || g_coeffs.size() != poly_count || h_coeffs.size() != poly_count || beta.size() != poly_count)
        throw std::invalid_argument("invalid SIMD witness column count");
    for (uint64_t weight : beta)
        if (weight >= PR) throw std::invalid_argument("noncanonical SIMD batching weight");
    const size_t ring_size = pp.ntt_ring_ptr->coeff_count();
    if (ring_size < kOpeningPointCount)
        throw std::invalid_argument("SIMD domain must contain at least three coefficients");
    for (const auto *batch : {&f_coeffs, &g_coeffs, &h_coeffs})
        for (const auto &poly : *batch)
        {
            if (poly.size() != ring_size) throw std::invalid_argument("SIMD witness length differs from setup");
            for (uint64_t value : poly)
                if (value >= PR) throw std::invalid_argument("noncanonical SIMD witness value");
        }

    auto start_mult = Clock::now();
    std::vector<uint64_t> q_coeffs;
    compute_batch_mult_quotient(pp, f_coeffs, g_coeffs, h_coeffs, beta, q_coeffs);
    auto end_mult = Clock::now();
    std::cout << "mult quotient compute time: "
              << std::chrono::duration<double>(end_mult - start_mult).count()
              << " s\n";
    std::cout << "mult quotient degree: " << q_coeffs.size() - 1 << std::endl;

    std::vector<std::vector<uint64_t>> all_coeffs;
    all_coeffs.reserve(3 * poly_count);
    for (auto &poly : f_coeffs)
    {
        all_coeffs.push_back(std::move(poly));
    }
    for (auto &poly : g_coeffs)
    {
        all_coeffs.push_back(std::move(poly));
    }
    for (auto &poly : h_coeffs)
    {
        all_coeffs.push_back(std::move(poly));
    }

    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    std::vector<uint64_t> gammas(all_coeffs.size());
    for (auto &gamma : gammas)
    {
        gamma = mod(uniform_num(eng));
    }
    std::vector<uint64_t> opening_points(kOpeningPointCount);
    for (auto &point : opening_points)
    {
        point = mod(uniform_num(eng));
    }

    SimdMultGeneralProof proof;
    proof.gammas = gammas;
    proof.opening_points = opening_points;
    proof.beta = std::move(beta);
    proof.poly_count = poly_count;
    proof.ring_size = ring_size;

    std::vector<std::vector<uint64_t>> macp_chunks;

    auto start_commit = Clock::now();
    general_commit(pp, all_coeffs, proof.commitment, macp_chunks);
    auto end_commit = Clock::now();
    std::cout << "commit time: "
              << std::chrono::duration<double>(end_commit - start_commit).count()
              << " s\n";

    std::vector<uint64_t> macp_q;

    auto start_open = Clock::now();
    general_batch_open_with_layout(
        pp,
        all_coeffs,
        proof.commitment,
        opening_points,
        proof.opened_values,
        proof.gammas,
        proof.opening_quotient,
        proof.macp_zero,
        macp_chunks,
        macp_q);
    auto end_open = Clock::now();
    std::cout << "open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";

    uint64_t q_macp = 0;
    uint64_t q_opening_macp = 0;
    auto start_q_commit = Clock::now();
    opt_single_commit(pp, opt_q_params, q_coeffs, proof.q_commitment, q_macp);
    auto end_q_commit = Clock::now();
    std::cout << "q opt commit time: "
              << std::chrono::duration<double>(end_q_commit - start_q_commit).count()
              << " s\n";

    auto start_q_open = Clock::now();
    opt_single_open(
        pp,
        opt_q_params,
        q_coeffs,
        opening_points,
        proof.q_values,
        proof.q_opening_quotient,
        proof.q_macp_zero,
        q_macp,
        q_opening_macp);
    auto end_q_open = Clock::now();
    std::cout << "q opt open time: "
              << std::chrono::duration<double>(end_q_open - start_q_open).count()
              << " s\n";

    return proof;
}

inline bool verify_simd_mult_with_general_pcs(VerifierParams &vp, const SimdMultGeneralProof &proof)
{
    auto start_verify = Clock::now();

    const bool pcs_ok = general_batch_verify(
        vp,
        proof.commitment,
        proof.opening_quotient,
        proof.opened_values,
        proof.opening_points,
        proof.gammas,
        proof.macp_zero);
    std::cout << "[PCS f/g/h] verification: " << (pcs_ok ? "OK" : "FAIL") << std::endl;

    const bool q_pcs_ok = pcs_ok && opt_single_verify(
        vp,
        proof.q_commitment,
        proof.q_opening_quotient,
        proof.q_macp_zero,
        proof.q_values,
        proof.opening_points);
    std::cout << "[PCS q opt] verification: " << (q_pcs_ok ? "OK" : "FAIL") << std::endl;

    const bool mult_ok = q_pcs_ok && check_opened_mult_relation(proof);
    std::cout << "[Mult] relation check: " << (mult_ok ? "OK" : "FAIL") << std::endl;

    auto end_verify = Clock::now();
    std::cout << "verify time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";

    return pcs_ok && q_pcs_ok && mult_ok;
}

} // namespace wasp_s
