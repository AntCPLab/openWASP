#pragma once

#include <chrono>
#include <vector>
#include <thread>
#include "seal/seal.h"
#include "vole/vole.h"
#include "batch-zk/seal_patch.h"
#include "emp-tool/emp-tool.h"
#include "test/test.h"
#include "wasp/utils.h"

using Clock = std::chrono::high_resolution_clock;

struct ProverParams
{
    uint64_t t;
    size_t slots;
    seal::SEALContext bgv_context;
    seal::GaloisKeys galois_keys;
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    std::shared_ptr<seal::BatchEncoder> encoder_ptr;
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr;
    std::shared_ptr<seal::Evaluator> evaluator_ptr;
    vector<seal::Ciphertext> lambda_cph_list;
    vector<seal::Ciphertext> lambda_cph_123;
    vector<uint64_t> volew; // VOLE mask
    vector<uint64_t> voleu; // VOLE input
    int counter;
};

struct VerifierParams
{
    uint64_t t;
    size_t slots;
    seal::SEALContext bgv_context;
    seal::SecretKey sk;
    std::shared_ptr<seal::BatchEncoder> encoder_ptr;
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr;
    std::shared_ptr<seal::Decryptor> decryptor_ptr;
    std::shared_ptr<seal::Evaluator> evaluator_ptr;
    vector<seal::Ciphertext> lambda_cph_list;
    vector<vector<uint64_t>> lambda_vec;
    vector<uint64_t> volev; // VOLE input
    uint64_t Delta;         // VOLE correlation
    int counter;
};

struct Params
{
    ProverParams pp;
    VerifierParams vp;
};

inline void ttp_vole(ProverParams &pp, VerifierParams &vp, int vole_len)
{

    // Sample VOLE correlation.
    uint64_t Delta;

    emp::PRG prg;
    prg.random_data(&Delta, sizeof(uint64_t));
    Delta = mod(Delta);

    vp.Delta = Delta;
    vp.volev.resize(vole_len);

    pp.volew.resize(vole_len);
    pp.voleu.resize(vole_len);

    for (int i = 0; i < vole_len; i++)
    {

        uint64_t voleu, volev;
        prg.random_data(&voleu, sizeof(uint64_t));
        prg.random_data(&volev, sizeof(uint64_t));

        voleu = mod(voleu);
        volev = mod(volev);

        // Compute w = v + u * Delta mod p.
        uint64_t volew = add_mod(volev, mult_mod(voleu, Delta));

        // Store the VOLE tuple.
        pp.voleu[i] = voleu;
        pp.volew[i] = volew;
        vp.volev[i] = volev;
    }
}

inline Params setup(uint64_t log_srs_size)
{

    const uint64_t log_slots = 13;
    const uint64_t slots = 1 << log_slots;
    const uint64_t srs_size = 1 << log_srs_size;
    const uint64_t t = PR;

    seal::EncryptionParameters bgv_params(seal::scheme_type::bgv);
    bgv_params.set_plain_modulus(t);
    bgv_params.set_poly_modulus_degree(slots);
    bgv_params.set_coeff_modulus(seal::CoeffModulus::Create(slots, std::vector<int>{54, 54, 55, 55}));

    assert(bgv_params.coeff_modulus()[0].value() != t &&
           bgv_params.coeff_modulus()[1].value() != t &&
           bgv_params.coeff_modulus()[2].value() != t &&
           bgv_params.coeff_modulus()[3].value() != t);

    seal::SEALContext bgv_context(bgv_params);

    // Initialize encryption primitives.
    std::shared_ptr<seal::KeyGenerator> kg_ptr = std::make_shared<seal::KeyGenerator>(bgv_context);
    seal::SecretKey sk = kg_ptr->secret_key();
    std::cout << "generate bgv secret key" << std::endl;

    std::shared_ptr<seal::BatchEncoder> encoder_ptr = std::make_shared<seal::BatchEncoder>(bgv_context);
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr = std::make_shared<seal::EncryptorExtended>(bgv_context, sk);
    std::shared_ptr<seal::Decryptor> decryptor_ptr = std::make_shared<seal::Decryptor>(bgv_context, sk);
    std::shared_ptr<seal::Evaluator> evaluator_ptr = std::make_shared<seal::Evaluator>(bgv_context);

    seal::GaloisKeys rot_key;
    vector<uint32_t> galois_elt(log_slots);
    for (size_t i = 0; i < log_slots; i++)
        galois_elt[i] = (1UL << (i + 1)) + 1;
    kg_ptr->create_galois_keys(galois_elt, rot_key);

    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t - 1);

    // Each lambda ciphertext needs fresh encryption randomness.

    // Encrypt lambda powers.

    size_t lambda_len = srs_size / slots; // Number of ciphertext rows.
    if (lambda_len == 0)
    {
        lambda_len = 1;
    }
    uint64_t lambda = mod(uniform_num(e1));

    std::vector<std::vector<uint64_t>> lambda_vec(lambda_len, std::vector<uint64_t>(slots));

    // Build successive lambda powers.
    uint64_t cur = mod(1); // Lambda^0.

    for (size_t i = 0; i < lambda_len; ++i)
    {
        for (size_t j = 0; j < slots; ++j)
        {
            lambda_vec[i][j] = cur;      // Current power.
            cur = mult_mod(cur, lambda); // Multiply by lambda mod p.
        }
    }

    std::stringstream ss;
    std::vector<seal::Ciphertext> lambda_cph_list(lambda_len);

    for (size_t i = 0; i < lambda_len; i++)
    {
        seal::Plaintext lambda_plain;
        lambda_plain.resize(slots);
        for (size_t j = 0; j < slots; ++j)
            lambda_plain[j] = 0;
        for (size_t k = 0; k < slots; ++k)
        {
            lambda_plain[k] = mod(lambda_vec[i][k]);
        }

        static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain, lambda_cph_list[i]);
        ss.str("");
        lambda_cph_list[i].save(ss);
        lambda_cph_list[i].load(bgv_context, ss);
    }

    // Encrypt the first four lambda powers separately.
    vector<seal::Ciphertext> lambda_cph_123(4);
    for (size_t i = 0; i < 4; i++)
    {
        seal::Plaintext lambda_plain_123;
        lambda_plain_123.resize(1);
        lambda_plain_123[0] = lambda_vec[0][i];
        static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain_123, lambda_cph_123[i]);
        ss.str("");
        lambda_cph_123[i].save(ss);
        lambda_cph_123[i].load(bgv_context, ss);
    }

    std::cout << "lambda ciphertexts created.\n";

    // Create NTT tables.
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::CreateNTTTables(
        log_srs_size,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Ring NTT tables created.\n";

    uint64_t ntt_size_plus = log_srs_size + 1; // Convolution size: 2N.

    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    seal::util::CreateNTTTables(
        ntt_size_plus,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_conv_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Convolution NTT tables created.\n";

    // Initialize VOLE masks.
    uint64_t Delta;
    vector<uint64_t> volew, voleu, volev;

    ProverParams pp = ProverParams{
        t,
        slots,
        bgv_context,
        rot_key,
        std::move(ntt_ring_ptr),
        std::move(ntt_conv_ptr),
        encoder_ptr,
        encryptor_ptr,
        evaluator_ptr,
        lambda_cph_list,
        lambda_cph_123,
        volew,
        voleu,
        0};

    VerifierParams vp = VerifierParams{
        t,
        slots,
        bgv_context,
        sk,
        encoder_ptr,
        encryptor_ptr,
        decryptor_ptr,
        evaluator_ptr,
        lambda_cph_list,
        lambda_vec,
        volev,
        Delta,
        0};

    ttp_vole(pp, vp, 100);

    return Params{std::move(pp), std::move(vp)};
}

void commit(
    ProverParams &pp,
    const std::vector<uint64_t> &f_vec,
    seal::Ciphertext &commitment,
    uint64_t &macp_f)
{

    size_t chunk_size = pp.slots;
    size_t total = f_vec.size();
    size_t poly_chunks = (total + chunk_size - 1) / chunk_size; // Ceiling division.

    std::vector<std::vector<uint64_t>> polys(poly_chunks);

    for (size_t i = 0; i < poly_chunks; ++i)
    {
        size_t start = i * chunk_size;
        size_t len = std::min(chunk_size, total - start);

        polys[i].assign(f_vec.begin() + start, f_vec.begin() + start + len);
        polys[i].resize(chunk_size, 0); // Zero padding.
    }

    bool acc_initialized = false;

    for (size_t i = 0; i < poly_chunks; i++)
    {
        seal::Plaintext f_plain;
        f_plain.resize(chunk_size);

        f_plain[0] = polys[i][0];
        for (size_t k = 1; k < chunk_size; ++k)
        {
            uint64_t neg_f = (polys[i][k] == 0 ? 0 : pp.t - polys[i][k]); // -b_k mod t.
            size_t idx = (pp.slots - k) % pp.slots;                       // X^{N-k}.
            f_plain[idx] = neg_f;
        }
        // Skip zero chunks.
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
            continue; // Avoid redundant multiplication.
        }

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_list[i], f_plain, temp);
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

    seal::Plaintext mask_plain;
    mask_plain.resize(1);

    // std::vector<uint64_t> sub_vec = {pp.voleu[pp.counter]};
    // pp.encoder_ptr->encode(sub_vec, mask_plain);
    mask_plain[0] = pp.voleu[pp.counter];
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    macp_f = pp.volew[pp.counter];
    pp.counter += 1; // Consume one VOLE tuple.
}

void batch_open(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    std::vector<std::vector<uint64_t>> &f_z,
    seal::Ciphertext &proof,
    seal::Ciphertext &macp_zero,
    const std::vector<uint64_t> &macp_f,
    uint64_t &macp_q)
{
    size_t poly_num = f_coeffs.size();

    std::vector<uint64_t> q_coeffs;
    auto start1 = Clock::now();
    open_on_three_points(f_coeffs, gammas, z_vec[0], z_vec[1], z_vec[2], f_z, q_coeffs);
    auto end1 = Clock::now();
    std::cout << "open_on_three_points time: " << std::chrono::duration_cast<std::chrono::milliseconds>(end1 - start1).count() << "ms" << std::endl;

    commit(pp, q_coeffs, proof, macp_q);

    // Compute the zero-check MAC term.

    Cubic c = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);

    std::vector<uint64_t> temp(4);
    temp[0] = mult_mod(macp_q, c.c0);
    temp[1] = mult_mod(macp_q, c.c1);
    temp[2] = mult_mod(macp_q, c.c2);
    temp[3] = macp_q;

    seal::Ciphertext acc_cph;
    bool acc_initialized = false;

    for (size_t i = 0; i < temp.size(); i++)
    {
        seal::Plaintext temp_plain;
        // std::vector<uint64_t> temptemp = {temp[i]};
        // pp.encoder_ptr->encode(temptemp, temp_plain);
        temp_plain.resize(pp.slots);
        for (size_t j = 0; j < pp.slots; ++j)
            temp_plain[j] = temp[i];

        seal::Ciphertext temp_cph;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_123[i], temp_plain, temp_cph);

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

    uint64_t macp_f_merged = mod(0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        uint64_t term = mult_mod(gammas[i], macp_f[i]);
        macp_f_merged = add_mod(macp_f_merged, term);
    }
    std::vector<uint64_t> macp_f_merged_vec = {macp_f_merged};

    // seal::Plaintext macp_f_plain;
    // pp.encoder_ptr->encode(macp_f_merged_vec, macp_f_plain);
    // pp.evaluator_ptr->sub_plain(acc_cph, macp_f_plain, macp_zero);
    seal::Plaintext macp_f_plain;
    macp_f_plain.resize(1);
    macp_f_plain[0] = macp_f_merged;
    pp.evaluator_ptr->sub_plain(acc_cph, macp_f_plain, macp_zero);
}

bool batch_verify(
    VerifierParams &vp,
    const std::vector<seal::Ciphertext> &commitment_vec,
    const seal::Ciphertext &proof,
    const std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    const seal::Ciphertext &macp_zero)
{

    size_t poly_num = f_z_vec.size();
    // Recover and merge commitment MACs.
    std::vector<uint64_t> K_f_vec;

    auto start_decrypt = Clock::now();
    for (size_t i = 0; i < commitment_vec.size(); ++i)
    {
        seal::Plaintext commit_plain_i;
        vp.decryptor_ptr->decrypt(commitment_vec[i], commit_plain_i);

        uint64_t com = commit_plain_i[0];
        uint64_t K_f_i = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, com));
        vp.counter += 1;
        K_f_vec.push_back(K_f_i);
    }
    auto end_decrypt = Clock::now();
    std::cout << "decrypt and merge time: " << std::chrono::duration_cast<std::chrono::milliseconds>(end_decrypt - start_decrypt).count() << "ms" << std::endl;
    uint64_t K_f_merged = mod(0);
    for (size_t s = 0; s < K_f_vec.size(); ++s)
    {
        K_f_merged = add_mod(K_f_merged, mult_mod(gammas[s], K_f_vec[s]));
    }

    // Interpolate at lambda and aggregate with gammas.
    
    /*
    uint64_t lam = vp.lambda_vec[0][1];

    Quad L1 = lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]);
    Quad L2 = lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]);
    Quad L3 = lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]);

    auto eval_quad_direct = [](const Quad &q, uint64_t x) -> uint64_t {
        uint64_t x2 = mult_mod(x, x);
        uint64_t res = mod(0);
        res = add_mod(res, mult_mod(q.a, x2));
        res = add_mod(res, mult_mod(q.b, x));
        res = add_mod(res, q.c);
        return res;
    };

    uint64_t l1_eval = eval_quad_direct(L1, lam);
    uint64_t l2_eval = eval_quad_direct(L2, lam);
    uint64_t l3_eval = eval_quad_direct(L3, lam);

    // Aggregate the three columns first.
    uint64_t acc1 = mod(0);
    uint64_t acc2 = mod(0);
    uint64_t acc3 = mod(0);

    for (size_t i = 0; i < poly_num; ++i)
    {
        acc1 = add_mod(acc1, mult_mod(gammas[i], f_z_vec[i][0]));
        acc2 = add_mod(acc2, mult_mod(gammas[i], f_z_vec[i][1]));
        acc3 = add_mod(acc3, mult_mod(gammas[i], f_z_vec[i][2]));
    }

    uint64_t value_merged = mod(0);
    value_merged = add_mod(value_merged, mult_mod(acc1, l1_eval));
    value_merged = add_mod(value_merged, mult_mod(acc2, l2_eval));
    value_merged = add_mod(value_merged, mult_mod(acc3, l3_eval));
    */
    
    auto start_merge = Clock::now();
    uint64_t value_merged = mod(0);
    Quad L1 = lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]);
    Quad L2 = lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]);
    Quad L3 = lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]);

    for (size_t i = 0; i < poly_num; ++i)
    {

        // Evaluations at the three query points.
        uint64_t y1 = f_z_vec[i][0];
        uint64_t y2 = f_z_vec[i][1];
        uint64_t y3 = f_z_vec[i][2];

        // Interpolated quadratic g_i(X).
        uint64_t a = 0, b = 0, c = 0;
        a = add_mod(a, mult_mod(y1, L1.a));
        a = add_mod(a, mult_mod(y2, L2.a));
        a = add_mod(a, mult_mod(y3, L3.a));
        b = add_mod(b, mult_mod(y1, L1.b));
        b = add_mod(b, mult_mod(y2, L2.b));
        b = add_mod(b, mult_mod(y3, L3.b));
        c = add_mod(c, mult_mod(y1, L1.c));
        c = add_mod(c, mult_mod(y2, L2.c));
        c = add_mod(c, mult_mod(y3, L3.c));

        uint64_t g_eval = eval_poly({c, b, a}, vp.lambda_vec[0][1]);

        value_merged = add_mod(value_merged, mult_mod(g_eval, gammas[i]));
    } 

    auto end_merge = Clock::now();
    std::cout << "merge time: " << std::chrono::duration_cast<std::chrono::milliseconds>(end_merge - start_merge).count() << "ms" << std::endl;
    

    // Decrypt the quotient commitment.
    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);

    uint64_t q_plain = mod(proof_plain[0]);

    // Quotient follows the committed polynomials.
    uint64_t K_q = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, q_plain));
    vp.counter += 1;

    // Compute the expected zero-check MAC.
    uint64_t K_fn = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged));
    ;

    Cubic tx = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);

    // Evaluate t(lambda).
    uint64_t t_eval = eval_poly({tx.c0, tx.c1, tx.c2, 1}, vp.lambda_vec[0][1]);
    uint64_t K_qn = mult_mod(K_q, t_eval);
    uint64_t macv_zero = add_mod(K_qn, vp.t - K_fn);

    // Decrypt the prover zero-check MAC.
    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec(1);
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    // vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);
    macp_zero_vec[0] = macp_zero_plain[0];
    cout << "macp_zero: " << macp_zero_vec[0] << endl;

    if (macp_zero_vec[0] != macv_zero)
    {
        std::cout << "check zero failed: "
                  << macp_zero_vec[0] << " vs " << macv_zero << std::endl;
        return false;
    }
    return true;
}

// ------------------------------------------------------------------
// Single-point opening
// ------------------------------------------------------------------

void open(
    ProverParams &pp,
    const std::vector<uint64_t> &f_coeffs,
    const uint64_t z,
    uint64_t &f_z,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    const uint64_t &macp_f,
    uint64_t &macp_q)
{

    // Evaluate f(z) with Horner's method.
    f_z = eval_poly(f_coeffs, z);

    // Construct q(X).
    std::vector<uint64_t> q_coeffs;

    if (f_coeffs.empty())
    {
        throw std::runtime_error("f_coeffs is empty!");
    }

    // deg(q) = deg(f) - 1.
    size_t deg_f = f_coeffs.size() - 1;
    if (deg_f == 0)
    {
        // Constant polynomial: q(X) = 0.
        q_coeffs = {0};
    }
    else
    {
        q_coeffs.resize(deg_f);
        q_coeffs[deg_f - 1] = f_coeffs[deg_f];

        // Compute q(X) with Horner's method.
        for (int k = deg_f - 1; k >= 1; --k)
        {
            q_coeffs[k - 1] = add_mod(f_coeffs[k], mult_mod(q_coeffs[k], z));
        }
    }

    commit(pp, q_coeffs, quotient, macp_q);

    // Compute the zero-check MAC term.

    seal::Plaintext z_plain;
    seal::Ciphertext lam_sub_z;
    std::vector<uint64_t> z_vec(1, z);
    pp.encoder_ptr->encode(z_vec, z_plain);
    // z_plain.resize(1);
    // z_plain[0] = z;
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_123[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    std::vector<uint64_t> macp_q_vec(1, macp_q);
    pp.encoder_ptr->encode(macp_q_vec, macp_q_plain);
    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    seal::Plaintext macp_f_plain;
    std::vector<uint64_t> macp_f_vec(1, macp_f);
    pp.encoder_ptr->encode(macp_f_vec, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}

bool verify(
    VerifierParams &vp,
    seal::Ciphertext &commitment,
    seal::Ciphertext &proof,
    const uint64_t &f_z,
    uint64_t ch,
    seal::Ciphertext &macp_zero)
{
    // Decrypt proof and commitment.
    seal::Plaintext proof_plain;
    seal::Plaintext commit_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);
    vp.decryptor_ptr->decrypt(commitment, commit_plain);

    // Read plaintext values.

    uint64_t proof_decoded = mod(proof_plain[0]);
    uint64_t commit_decoded = mod(commit_plain[0]);

    // Recover commitment and quotient MACs.
    uint64_t K_f = add_mod(vp.volev[vp.counter], vp.t - (mult_mod(vp.Delta, commit_decoded)));
    vp.counter += 1;
    uint64_t K_q = add_mod(vp.volev[vp.counter], vp.t - (mult_mod(vp.Delta, proof_decoded)));
    vp.counter += 1;

    // Compute the expected zero-check MAC.
    uint64_t K_qn = mult_mod(K_q, add_mod(vp.lambda_vec[0][1], vp.t - ch));
    uint64_t K_fn = add_mod(K_f, mult_mod(vp.Delta, f_z));
    uint64_t macv_zero = add_mod(K_qn, vp.t - K_fn);

    // Verify the zero-check MAC.

    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    uint64_t macp_zero_decode = mod(macp_zero_plain[0]);

    if (macv_zero != macp_zero_decode)
    {
        std::cout << "check zero failed!" << std::endl;
        return false;
    }

    return true;
}
