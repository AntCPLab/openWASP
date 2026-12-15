#pragma once

#include "wasp/wasp_c/wasp_c_first_round.h" 
#include "wasp/wasp_c/wasp_c_second_round.h"
#include <chrono>
#include "seal/seal.h"
#include "batch-zk/seal_patch.h"
#include "emp-tool/emp-tool.h"
#include "test/test.h"
#include "wasp/pack_cipher.h"
#include "wasp/utils.h"
#include "wasp/wasp_pcs/wasp_pcs_simd_batch.h"

namespace optpcs {
using namespace std;
#include "wasp/wasp_pcs/wasp_pcs_c.h"
}

struct ProofWireConsist {
    std::vector<seal::Ciphertext> opt_commitments;
    seal::Ciphertext opt_macp_zero;
    seal::Ciphertext opt_open_proof;
    std::vector<std::vector<uint64_t>> opt_f_z_vec;

    GeneralCommitment simd_commitment;
    seal::Ciphertext simd_macp_zero;
    seal::Ciphertext simd_open_proof;
    std::vector<std::vector<uint64_t>> simd_f_z_vec;

    std::vector<uint64_t> f0_vals;
    std::vector<uint64_t> w_beta_vals;
};

struct ProtocolPolys {
    std::vector<std::vector<uint64_t>> opt_Fx;
    std::vector<std::vector<uint64_t>> online_simd_Fx;
};

inline ProtocolPolys build_protocol_polys(
    const FirstResult& res1,
    const SecondResult& res2,
    size_t B,
    size_t num_w3
) {
    ProtocolPolys polys;

    polys.opt_Fx.push_back(res1.q_coeffs);
    polys.opt_Fx.push_back(res1.r_coeffs);
    polys.opt_Fx.push_back(res2.Q_coeffs);
    if (polys.opt_Fx[0].size() > B || polys.opt_Fx[1].size() > B) {
        throw std::runtime_error("round-1 polynomial size mismatch");
    }
    size_t opt_len = 0;
    for (const auto& poly : polys.opt_Fx) {
        opt_len = std::max(opt_len, poly.size());
    }
    if (opt_len == 0 || opt_len > 4 * B) {
        throw std::runtime_error("opt polynomial size exceeds WASP-C correctness bound");
    }
    for (auto& poly : polys.opt_Fx) {
        poly.resize(opt_len, 0);
    }

    polys.online_simd_Fx = res2.g_coeffs;
    if (polys.online_simd_Fx.size() != num_w3) {
        throw std::runtime_error("g polynomial count mismatch");
    }

    return polys;
}

bool wire_consist_verify(
    optpcs::VerifierParams &opt_vp,
    VerifierParams &simd_vp,
    size_t num_w,
    const ProofWireConsist &proof,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &opt_gammas,
    const std::vector<uint64_t> &simd_gammas,
    const std::vector<uint64_t> &rhos,
    size_t B,
    uint64_t alpha_1,
    uint64_t alpha_2,
    uint64_t beta_1,
    const NTTContext& ctx_n,
    const std::vector<std::vector<uint64_t>> &matrix_constants
);

inline void verify_full_second_round_relations(
    size_t num_w,
    const ProofWireConsist& proof,
    const std::vector<uint64_t>& z_vec,
    const std::vector<uint64_t>& rhos,
    uint64_t alpha_1,
    uint64_t alpha_2,
    uint64_t beta_1,
    size_t B
) {
    if (proof.simd_f_z_vec.size() != num_w * 5) {
        throw std::runtime_error("full simd opening layout mismatch");
    }
    if (proof.f0_vals.size() != num_w ||
        proof.w_beta_vals.size() != num_w) {
        throw std::runtime_error("second round proof size mismatch");
    }
    if (proof.opt_f_z_vec.size() < 3 || proof.opt_f_z_vec[2].size() != z_vec.size()) {
        throw std::runtime_error("missing Q2 opened values");
    }
    uint64_t common_factor = mult_mod(
        mult_mod(eval_vanishing(B, alpha_1), eval_vanishing(num_w, alpha_2)),
        eval_vanishing(B, beta_1)
    );
    const size_t g_base = num_w * 4;
    for (size_t p = 0; p < z_vec.size(); ++p) {
        uint64_t z = z_vec[p];
        uint64_t lhs = 0;
        for (size_t j = 0; j < num_w; ++j) {
            uint64_t row = proof.simd_f_z_vec[j * 4 + 0][p];
            uint64_t col = proof.simd_f_z_vec[j * 4 + 1][p];
            uint64_t mat = proof.simd_f_z_vec[j * 4 + 2][p];
            uint64_t val_star = proof.simd_f_z_vec[j * 4 + 3][p];
            uint64_t g_z = proof.simd_f_z_vec[g_base + j][p];

            uint64_t f_z = add_mod(proof.f0_vals[j], mult_mod(z, g_z));
            uint64_t a_z = mult_mod(
                mult_mod(common_factor, proof.w_beta_vals[j]),
                val_star
            );
            uint64_t b_z = mult_mod(
                mult_mod(sub_mod(beta_1, col), sub_mod(alpha_1, row)),
                sub_mod(alpha_2, mat)
            );
            uint64_t residual = sub_mod(a_z, mult_mod(b_z, f_z));
            lhs = add_mod(lhs, mult_mod(rhos[j], residual));
        }

        uint64_t rhs = mult_mod(eval_vanishing(B, z), proof.opt_f_z_vec[2][p]);
        if (lhs != rhs) {
            throw std::runtime_error("full verifier second-round quotient relation failed");
        }
    }
}

inline uint64_t compute_round1_beta_rhs_term(
    const std::vector<uint64_t>& eta_vals,
    const std::vector<uint64_t>& w_beta_vals,
    const NTTContext& ctx_n,
    uint64_t alpha_1,
    uint64_t beta_1
) {
    if (eta_vals.empty() || eta_vals.size() != w_beta_vals.size()) {
        throw std::invalid_argument("round-1 beta input size mismatch");
    }

    uint64_t weighted_w_beta = 0;
    for (size_t i = 0; i < eta_vals.size(); ++i) {
        weighted_w_beta = add_mod(
            weighted_w_beta,
            mult_mod(eta_vals[i], w_beta_vals[i])
        );
    }

    uint64_t r_alpha_beta = eval_r_xy(domain_elements(ctx_n), alpha_1, beta_1);
    return mult_mod(r_alpha_beta, weighted_w_beta);
}

struct WireProverKey {
    SparseMat matrix;
    std::vector<MatPoly> mat_polys;
    std::vector<std::vector<uint64_t>> matrix_coeffs;
    GeneralCommitment matrix_commitment;
    std::vector<std::vector<uint64_t>> matrix_macs;
    NTTContext domain;
    size_t block_count = 0;
};

struct WireSetup;
class WireVerifierKey {
public:
    size_t block_count() const { return block_count_; }
    size_t block_size() const { return domain_.n; }
private:
    size_t block_count_ = 0;
    NTTContext domain_;
    std::vector<std::vector<uint64_t>> matrix_constants_;
    std::shared_ptr<const seal::Decryptor> opt_context_, simd_context_;
    friend WireSetup setup_wire(SparseMat, size_t);
    friend bool verify_wire(const WireVerifierKey &, optpcs::VerifierParams &, VerifierParams &,
                            const ProofWireConsist &, const ProtocolChallenges &);
};

struct WireSetup {
    optpcs::Params opt;
    params simd;
    WireProverKey prover_key;
    WireVerifierKey verifier_key;
};

inline WireSetup setup_wire(SparseMat matrix, size_t B)
{
    if (B < 4 || (B & (B - 1)) || matrix.empty() || matrix.size() % B)
        throw std::invalid_argument("invalid wire circuit dimensions");
    const size_t num_w3 = matrix.size() / B;
    if (num_w3 & (num_w3 - 1)) throw std::invalid_argument("block count must be a power of two");
    for (const auto &entry : matrix)
        if (entry.col >= matrix.size() || entry.val >= PR)
            throw std::invalid_argument("invalid sparse matrix entry");
    const size_t logB = seal::util::get_power_of_two(B);
    WireProverKey pk;
    pk.matrix = std::move(matrix);
    pk.block_count = num_w3;
    init_ntt_context(pk.domain, B, get_ntt_root(PR, B));
    pk.mat_polys = generate_mat_polys(SplitTo4D(pk.matrix, pk.matrix.size(), B), num_w3, pk.domain);
    pk.matrix_coeffs = flatten_matrix_coeffs(pk.mat_polys);
    auto opt = optpcs::setup(logB + 2);
    optpcs::ttp_vole(opt.pp, opt.vp, 4);
    constexpr size_t simd_slots = 1ULL << 13;
    const size_t online_chunks = (num_w3 + simd_slots - 1) / simd_slots;
    auto simd = general_setup(logB, pk.matrix_coeffs.size(), online_chunks + 1);
    general_commit(simd.pp, pk.matrix_coeffs, pk.matrix_commitment, pk.matrix_macs);
    WireVerifierKey vk;
    vk.block_count_ = num_w3;
    vk.domain_ = pk.domain;
    vk.opt_context_ = opt.vp.decryptor_ptr;
    vk.simd_context_ = simd.vp.decryptor_ptr;
    for (size_t i = 0; i < pk.matrix_commitment.chunks.size(); ++i)
    {
        seal::Plaintext plain;
        simd.vp.decryptor_ptr->decrypt(pk.matrix_commitment.chunks[i], plain);
        std::vector<uint64_t> values;
        simd.vp.encoder_ptr->decode(plain, values);
        values.resize(pk.matrix_commitment.chunk_sizes[i]);
        vk.matrix_constants_.push_back(std::move(values));
    }
    return {std::move(opt), std::move(simd), std::move(pk), std::move(vk)};
}

inline ProofWireConsist prove_wire(
    const WireProverKey &key, optpcs::ProverParams &opt_pp, ProverParams &simd_pp,
    const std::vector<std::vector<uint64_t>> &ws_evals, const ProtocolChallenges &challenges)
{
    const size_t num_w3 = key.block_count;
    const size_t B = key.domain.n;
    if (num_w3 == 0 || B < 4) throw std::invalid_argument("unprepared wire proving key");
    if (ws_evals.size() != num_w3) throw std::invalid_argument("wire witness block count mismatch");
    for (const auto &row : ws_evals)
    {
        if (row.size() != B) throw std::invalid_argument("wire witness block length mismatch");
        for (uint64_t value : row)
            if (value >= PR) throw std::invalid_argument("noncanonical wire witness value");
    }
    // The supported relation is w[row] = M[row].val * w[M[row].col].
    for (size_t row = 0; row < key.matrix.size(); ++row)
    {
        const auto &entry = key.matrix[row];
        if (ws_evals[row / B][row % B] != mult_mod(entry.val, ws_evals[entry.col / B][entry.col % B]))
            throw std::invalid_argument("witness violates a wire consistency constraint");
    }
    if (challenges.z_vec.size() != 3 || challenges.opt_gammas.size() < 3 ||
        challenges.simd_gammas.size() < 5 * num_w3 || challenges.rhos.size() != num_w3)
        throw std::invalid_argument("wire challenge dimensions mismatch");
    const auto &M_flat = key.matrix;
    const auto &mat_polys = key.mat_polys;
    const auto &matrix_Fx = key.matrix_coeffs;
    const auto &matrix_commitment = key.matrix_commitment;
    const auto &matrix_macp_chunks = key.matrix_macs;
    const auto &ctx_n = key.domain;
    constexpr size_t witness_ntt_precompute_max_B = 8192;
    WitnessPolys witness_polys;
    if (B <= witness_ntt_precompute_max_B) {
        NTTContext ctx_2b_for_witness;
        uint64_t root_2b_for_witness = get_ntt_root(PR, B * 2);
        init_ntt_context(ctx_2b_for_witness, B * 2, root_2b_for_witness);
        witness_polys = build_witness_polys(ws_evals, ctx_n, &ctx_2b_for_witness);
    } else {
        witness_polys = build_witness_polys(ws_evals, ctx_n);
    }

    const std::vector<uint64_t>& simd_gammas = challenges.simd_gammas;
    const std::vector<uint64_t>& z_vec = challenges.z_vec;
    cout << "preprocessing done.\n";

    // Challenge-dependent work starts here.  The matrix commitment above is
    // public-statement preprocessing, but matrix opening values and the
    // gamma-weighted prefix depend on z_vec/simd_gammas, so they are included
    // in the strict proving time.
    auto strict_prove_start = Clock::now();
    auto start_matrix_open_prefix = Clock::now();
    GeneralBatchOpenPrefix matrix_open_prefix =
        precompute_general_batch_open_prefix(
            matrix_Fx,
            z_vec,
            simd_gammas,
            matrix_macp_chunks,
            simd_pp.slots
        );
    auto end_matrix_open_prefix = Clock::now();
    cout << "post-challenge matrix opening prefix took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(
                end_matrix_open_prefix - start_matrix_open_prefix)
                .count()
         << " ms";
    cout << "\n";

    // Use this session's supplied protocol challenges.
    uint64_t alpha_1 = challenges.alpha_1;
    uint64_t alpha_2 = challenges.alpha_2;
    uint64_t beta_1  = challenges.beta_1;
    const std::vector<uint64_t>& rhos = challenges.rhos;
    // Run the first round.
    auto engineering_prove_start = Clock::now();
    auto start = std::chrono::high_resolution_clock::now();
    FirstResult res1 = first_round(
        M_flat,
        witness_polys,
        ctx_n,
        alpha_1,
        alpha_2
    );

    auto end = std::chrono::high_resolution_clock::now();
    cout << "first_round took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
         << " ms\n";

    // Run the second round.
    start = std::chrono::high_resolution_clock::now();
    SecondResult res2 = second_round(
        mat_polys,
        witness_polys.coeffs,
        alpha_1,
        alpha_2,
        beta_1,
        rhos,
        ctx_n
    );
    end = std::chrono::high_resolution_clock::now();
    cout << "second_round took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
         << " ms\n";
    if (res1.c != 0 || res1.remainder_sum != 0) {
        throw std::runtime_error("round-1 sumcheck claim is not zero");
    }

    seal::Ciphertext opt_macp_zero, opt_open_proof;
    uint64_t opt_macp_open_q;
    std::vector<uint64_t> opt_macps;

    seal::Ciphertext simd_macp_zero, simd_open_proof;
    std::vector<uint64_t> simd_macp_open_q;
    std::vector<std::vector<uint64_t>> simd_macp_chunks;
    std::vector<std::vector<uint64_t>> simd_f_z_vec;

    std::vector<std::vector<uint64_t>> opt_f_z_vec;
    auto start_open = Clock::now();

    ProtocolPolys polys = build_protocol_polys(res1, res2, B, num_w3);
    const std::vector<std::vector<uint64_t>>& opt_Fx = polys.opt_Fx;
    const std::vector<std::vector<uint64_t>>& online_simd_Fx = polys.online_simd_Fx;

    const std::vector<uint64_t>& opt_gammas = challenges.opt_gammas;

    std::vector<seal::Ciphertext> opt_commitments(opt_Fx.size());
    opt_macps.resize(opt_Fx.size());
    auto start_opt_commit = Clock::now();
    for (size_t i = 0; i < opt_Fx.size(); ++i) {
        optpcs::commit(opt_pp, opt_Fx[i], opt_commitments[i], opt_macps[i]);
    }
    auto end_opt_commit = Clock::now();
    cout << "opt commit took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(end_opt_commit - start_opt_commit).count()
         << " ms\n";

    optpcs::batch_open(
        opt_pp,
        opt_Fx,
        z_vec,
        opt_gammas,
        opt_f_z_vec,
        opt_open_proof,
        opt_macp_zero,
        opt_macps,
        opt_macp_open_q
    );

    GeneralCommitment online_simd_commitment;
    std::vector<std::vector<uint64_t>> online_simd_macp_chunks;
    auto start_simd_commit = Clock::now();
    general_commit(simd_pp, online_simd_Fx, online_simd_commitment, online_simd_macp_chunks);
    auto end_simd_commit = Clock::now();
    cout << "online g general_commit took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(end_simd_commit - start_simd_commit).count()
         << " ms\n";

    GeneralCommitment simd_commitment;
    simd_commitment.chunks = matrix_commitment.chunks;
    simd_commitment.chunks.insert(
        simd_commitment.chunks.end(),
        online_simd_commitment.chunks.begin(),
        online_simd_commitment.chunks.end());
    simd_commitment.chunk_sizes = matrix_commitment.chunk_sizes;
    simd_commitment.chunk_sizes.insert(
        simd_commitment.chunk_sizes.end(),
        online_simd_commitment.chunk_sizes.begin(),
        online_simd_commitment.chunk_sizes.end());
    simd_commitment.poly_count = matrix_commitment.poly_count + online_simd_commitment.poly_count;
    simd_commitment.coeff_count = std::max(matrix_commitment.coeff_count, online_simd_commitment.coeff_count);

    simd_macp_chunks = matrix_macp_chunks;
    simd_macp_chunks.insert(
        simd_macp_chunks.end(),
        online_simd_macp_chunks.begin(),
        online_simd_macp_chunks.end());

    general_batch_open_with_prefix(
        simd_pp,
        matrix_open_prefix,
        online_simd_Fx,
        simd_commitment,
        z_vec,
        simd_f_z_vec,
        simd_gammas,
        simd_open_proof,
        simd_macp_zero,
        simd_macp_chunks,
        simd_macp_open_q
    );
    if (opt_f_z_vec.size() != opt_Fx.size()) {
        throw std::runtime_error("opt opening value count mismatch");
    }
    if (simd_f_z_vec.size() != matrix_Fx.size() + online_simd_Fx.size()) {
        throw std::runtime_error("simd opening value count mismatch");
    }
    auto end_open = Clock::now();
    cout << "batch_open took "
         << std::chrono::duration_cast<std::chrono::milliseconds>(end_open - start_open).count()
         << " ms\n";
    auto prove_end = Clock::now();
    cout << "Engineering proving time excluding matrix opening prefix: "
         << std::chrono::duration_cast<std::chrono::milliseconds>(
                prove_end - engineering_prove_start)
                .count()
         << " ms\n";
    cout << "Total proving time: "
         << std::chrono::duration_cast<std::chrono::milliseconds>(
                prove_end - strict_prove_start)
                .count()
         << " ms (strict, includes matrix opening prefix)\n";

    ProofWireConsist proof{
        .opt_commitments = std::move(opt_commitments),
        .opt_macp_zero = std::move(opt_macp_zero),
        .opt_open_proof = std::move(opt_open_proof),
        .opt_f_z_vec = std::move(opt_f_z_vec),
        .simd_commitment = std::move(simd_commitment),
        .simd_macp_zero = std::move(simd_macp_zero),
        .simd_open_proof = std::move(simd_open_proof),
        .simd_f_z_vec = std::move(simd_f_z_vec),
        .f0_vals = std::move(res2.f0_vals),
        .w_beta_vals = std::move(res2.w_beta_vals),
    };

    return proof;
}



bool wire_consist_verify(
    optpcs::VerifierParams &opt_vp,
    VerifierParams &simd_vp,
    size_t num_w,
    const ProofWireConsist &proof,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &opt_gammas,
    const std::vector<uint64_t> &simd_gammas,
    const std::vector<uint64_t> &rhos,
    size_t B,
    uint64_t alpha_1,
    uint64_t alpha_2,
    uint64_t beta_1,
    const NTTContext& ctx_n,
    const std::vector<std::vector<uint64_t>> &matrix_constants
) {
    // --------------------------- verification --------------------------------
    
    auto verify_start = Clock::now();
    
    bool opt_ok = optpcs::batch_verify(
        opt_vp,
        proof.opt_commitments,
        proof.opt_open_proof,
        proof.opt_f_z_vec,
        z_vec,
        opt_gammas,
        proof.opt_macp_zero
    );

    bool simd_ok = general_batch_verify(
        simd_vp,
        proof.simd_commitment,
        proof.simd_open_proof,
        proof.simd_f_z_vec,
        z_vec,
        simd_gammas,
        proof.simd_macp_zero,
        matrix_constants
    );
    bool ok = opt_ok && simd_ok;
    if (!opt_ok) {
        std::cout << "opt PCS verification failed" << std::endl;
    }
    if (!simd_ok) {
        std::cout << "simd PCS verification failed" << std::endl;
    }
    std::cout << "PCS openings: " << (ok ? "OK" : "FAIL") << std::endl;

    uint64_t sigma_via_f0 = 0;
    for (size_t j = 0; j < proof.f0_vals.size(); ++j) {
        sigma_via_f0 = add_mod(sigma_via_f0, proof.f0_vals[j]);
    }
    sigma_via_f0 = mult_mod(mod(B), sigma_via_f0);

    std::cout << "Round 2 sigma derived from f_j(0): "
              << sigma_via_f0 << std::endl;

    bool round2_relation_ok = true;
    try {
        verify_full_second_round_relations(
            num_w,
            proof,
            z_vec,
            rhos,
            alpha_1,
            alpha_2,
            beta_1,
            B
        );
    } catch (const std::exception& ex) {
        ok = false;
        round2_relation_ok = false;
        std::cout << "full verifier relation failed: " << ex.what() << std::endl;
    }
    std::cout << "Round 2 quotient relation: "
              << (round2_relation_ok ? "OK" : "FAIL") << std::endl;

    if (z_vec.empty() || z_vec[0] != beta_1 ||
        proof.opt_f_z_vec.size() < 2 ||
        proof.opt_f_z_vec[0].empty() ||
        proof.opt_f_z_vec[1].empty()) {
        std::cout << "Round 1 closure: FAIL (missing beta_1 openings)" << std::endl;
        return false;
    }

    NTTContext ctx_w;
    uint64_t root_w = get_ntt_root(PR, proof.w_beta_vals.size());
    init_ntt_context(ctx_w, proof.w_beta_vals.size(), root_w);
    std::vector<uint64_t> eta_vals =
        eval_r_x(domain_elements(ctx_w), alpha_2);
    uint64_t left_beta_term = compute_round1_beta_rhs_term(
        eta_vals,
        proof.w_beta_vals,
        ctx_n,
        alpha_1,
        beta_1
    );

    bool round1_closure_ok = true;
    uint64_t f_beta = sub_mod(left_beta_term, sigma_via_f0);
    uint64_t q_beta = proof.opt_f_z_vec[0][0];
    uint64_t r_beta = proof.opt_f_z_vec[1][0];
    uint64_t rhs_beta = add_mod(
        mult_mod(q_beta, eval_vanishing(B, beta_1)),
        mult_mod(beta_1, r_beta)
    );
    if (f_beta != rhs_beta) {
        ok = false;
        round1_closure_ok = false;
        std::cout << "first-round beta check failed with second-round sigma: "
                  << "left(beta) - sigma = "
                  << f_beta
                  << ", Q(beta)Z_H(beta)+betaR(beta) = "
                  << rhs_beta << std::endl;
    }
    std::cout << "Round 1 closure: "
              << (round1_closure_ok ? "OK" : "FAIL") << std::endl;

    auto verify_end = Clock::now();
    cout << "Total verification time: "
         << std::chrono::duration_cast<std::chrono::milliseconds>(verify_end - verify_start).count()
         << " ms\n";

    std::cout << "WASP-C verification results: " << (ok ? "OK" : "FAIL") << std::endl;
    return ok;
}

inline bool verify_wire(const WireVerifierKey &key, optpcs::VerifierParams &opt_vp,
                        VerifierParams &simd_vp, const ProofWireConsist &proof,
                        const ProtocolChallenges &challenges)
{
    if (!key.opt_context_ || key.opt_context_.get() != opt_vp.decryptor_ptr.get() ||
        key.simd_context_.get() != simd_vp.decryptor_ptr.get() || opt_vp.counter != 0 || simd_vp.counter != 0 ||
        proof.opt_commitments.size() != 3 || proof.opt_f_z_vec.size() != 3 ||
        proof.simd_f_z_vec.size() != 5 * key.block_count_ || proof.f0_vals.size() != key.block_count_ ||
        proof.w_beta_vals.size() != key.block_count_ || challenges.z_vec.size() != 3 ||
        challenges.opt_gammas.size() < 3 || challenges.simd_gammas.size() < 5 * key.block_count_ ||
        challenges.rhos.size() != key.block_count_)
        return false;
    for (const auto *values : {&proof.opt_f_z_vec, &proof.simd_f_z_vec})
        for (const auto &row : *values) if (row.size() != 3) return false;
    const bool accepted = wire_consist_verify(opt_vp, simd_vp, key.block_count_, proof,
        challenges.z_vec, challenges.opt_gammas, challenges.simd_gammas, challenges.rhos,
        key.domain_.n, challenges.alpha_1, challenges.alpha_2, challenges.beta_1,
        key.domain_, key.matrix_constants_);
    if (!accepted) opt_vp.counter = simd_vp.counter = 0;
    return accepted;
}
