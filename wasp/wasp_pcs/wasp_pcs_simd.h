#pragma once
#include <chrono>
#include <vector>
#include <thread>
#include "seal/seal.h"
#include "vole/vole.h"
#include "batch-zk/seal_patch.h"
#include "batch-zk/easy_com.h"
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
    vector<seal::Ciphertext> lambda_cph_ntt_list;
    vector<uint64_t> volew; // vole
    vector<uint64_t> voleu; // vole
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
    vector<uint64_t> lambda_vec;
    vector<uint64_t> volev; // vole
    uint64_t Delta;         // vole
    int counter;
};

struct params
{
    ProverParams pp;
    VerifierParams vp;
};

inline void ttp_vole(ProverParams &pp, VerifierParams &vp, int vole_len)
{

    // 1. generate Delta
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

        // Compute M = volev + voleu * Delta  (mod p)
        uint64_t volew = add_mod(volev, mult_mod(voleu, Delta));

        // Store
        pp.voleu[i] = voleu;
        pp.volew[i] = volew;
        vp.volev[i] = volev;
    }
}

inline params setup(uint64_t poly_deg, uint64_t poly_num)
{

    const uint64_t log_slots = 13;
    const uint64_t slots = 1 << log_slots;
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

    // encrypto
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
    // kg_ptr->create_galois_keys(rot_key);

    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t - 1);

    // Each lambda ciphertext needs fresh encryption randomness.

    // Generate λ_i ciphertext

    // size_t lambda_len = max(batch_num, slots);
    size_t lambda_len = 1 << poly_deg;

    vector<uint64_t> lambda_vec(lambda_len);
    lambda_vec[0] = mod(1);
    lambda_vec[1] = mod(uniform_num(e1));

    for (size_t i = 2; i < lambda_len; i++)
    {
        lambda_vec[i] = mult_mod(lambda_vec[i - 1], lambda_vec[1]);
    }

    std::stringstream ss;
    std::vector<seal::Ciphertext> lambda_cph_list(lambda_len);

    bool choose = 1; // 0: rot, 1: copy
    if (choose == 1)
    {

        for (size_t i = 0; i < lambda_len; i++)
        {
            seal::Plaintext lambda_plain;
            lambda_plain.resize(1); // Only 1
            lambda_plain[0] = lambda_vec[i];

            static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain, lambda_cph_list[i]);
            ss.str("");
            lambda_cph_list[i].save(ss);
            lambda_cph_list[i].load(bgv_context, ss);
        }

        std::cout << "lambda ciphertexts created.\n";
    }
    else
    {

        // Pack λ^i into a slots-size plaintext vector
        std::vector<uint64_t> lambda_slots(slots, 0);
        for (size_t i = 0; i < std::min(lambda_len, (size_t)slots); ++i)
        {
            lambda_slots[i] = lambda_vec[i];
        }

        seal::Plaintext lambda_plain_packed;
        encoder_ptr->encode(lambda_slots, lambda_plain_packed);

        // Encrypt into a packed ciphertext C_lambda
        seal::Ciphertext C_lambda;
        static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain_packed, C_lambda);

        ss.str("");
        C_lambda.save(ss);
        C_lambda.load(bgv_context, ss);

        // Expand to lambda_cph_list[i] using rotation in setup
        // Interface remains same: lambda_cph_list[i] is Ciphertext
        lambda_cph_list[0] = C_lambda;

        for (size_t i = 1; i < lambda_len; ++i)
        {
            lambda_cph_list[i] = lambda_cph_list[i - 1];
            evaluator_ptr->rotate_rows_inplace(lambda_cph_list[i], 1, rot_key);
            ss.str("");
            lambda_cph_list[i].save(ss);
            lambda_cph_list[i].load(bgv_context, ss);
        }

        std::cout << "packed lambda ciphertext + rotations created.\n";
    }

    // create ntt table
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::CreateNTTTables(
        poly_deg,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Ring NTT tables created.\n";

    uint64_t ntt_size_plus = poly_deg + 1; // L = 2N

    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    seal::util::CreateNTTTables(
        ntt_size_plus,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_conv_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Convolution NTT tables created.\n";

    std::vector<seal::Ciphertext> lambda_cph_ntt_list(lambda_cph_list.size());
    for (size_t i = 0; i < lambda_cph_list.size(); ++i)
    {
        evaluator_ptr->transform_to_ntt(lambda_cph_list[i], lambda_cph_ntt_list[i]);
    }

    // invoke vole to generate masks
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
        std::move(lambda_cph_ntt_list),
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

    ttp_vole(pp, vp, poly_num * slots);

    return params{std::move(pp), std::move(vp)};
}

void commit(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_vec, // [num_poly][batch_num]
    seal::Ciphertext &commitment,
    std::vector<uint64_t> &macp_f)
{

    size_t num_poly = f_vec.size();
    if (num_poly == 0)
    {
        throw std::runtime_error("empty f_vec");
    }
    size_t batch_num = f_vec[0].size(); // Original f_vec_trans.size()

    if (num_poly > pp.slots)
    {
        throw std::runtime_error("num_poly exceeds slots; need batching by blocks");
    }

    seal::Plaintext f_plain;
    seal::Plaintext f_plain_ntt;
    bool acc_initialized = false;
    std::vector<uint64_t> line(pp.slots, 0);

    // i = dimension/coefficient index
    for (size_t i = 0; i < batch_num; ++i)
    {
        // Construct this round's plaintext vector: slot j = coefficient at i-th dimension of j-th polynomial
        bool all_zero = true;
        for (size_t j = 0; j < num_poly; ++j)
        {
            line[j] = f_vec[j][i];
            all_zero = all_zero && line[j] == 0;
        }

        if (all_zero)
        {
            continue;
        }
        pp.encoder_ptr->encode(line, f_plain);
        pp.evaluator_ptr->transform_to_ntt(
            f_plain,
            pp.lambda_cph_ntt_list[i].parms_id(),
            f_plain_ntt
        );

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_ntt_list[i], f_plain_ntt, temp);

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
    else if (commitment.is_ntt_form())
    {
        pp.evaluator_ptr->transform_from_ntt_inplace(commitment);
    }

    // Subtract VOLE mask
    seal::Plaintext mask_plain;

    if ((pp.voleu.size() - pp.counter) < pp.slots)
    {
        throw std::runtime_error("empty vole triples!");
    }
    size_t len = pp.slots;

    std::vector<uint64_t> sub_vec(pp.voleu.begin() + pp.counter,
                                  pp.voleu.begin() + pp.counter + len);
    pp.encoder_ptr->encode(sub_vec, mask_plain);
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    std::vector<uint64_t> sub_volew(pp.volew.begin() + pp.counter,
                                    pp.volew.begin() + pp.counter + len);
    macp_f = sub_volew;
    pp.counter += len; // consume VOLE triples
}

void open(
    ProverParams &pp,
    std::vector<std::vector<uint64_t>> &f_coeffs,
    uint64_t z,
    std::vector<uint64_t> &f_z,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    std::vector<uint64_t> &macp_f,
    std::vector<uint64_t> &macp_q)
{

    std::vector<std::vector<uint64_t>> q_coeffs_list;
    f_z.clear();

    for (auto &poly_coeffs : f_coeffs)
    {
        // 1. eval f(z) Horner
        f_z.push_back(eval_poly(poly_coeffs, z));

        // 2. construct q(X)
        std::vector<uint64_t> q_coeffs;

        if (poly_coeffs.empty())
        {
            throw std::runtime_error("f_coeffs is empty!");
        }

        // deg(q) = deg(f) - 1
        size_t deg_f = poly_coeffs.size() - 1;
        if (deg_f == 0)
        {
            // constant poly, f(X) - f(z) = 0, q(X) = 0
            q_coeffs = {0};
        }
        else
        {
            q_coeffs.resize(deg_f);
            q_coeffs[deg_f - 1] = poly_coeffs[deg_f];

            // Horner method to compute q(x)
            for (int k = deg_f - 1; k >= 1; --k)
            {
                q_coeffs[k - 1] = add_mod(poly_coeffs[k], mult_mod(q_coeffs[k], z));
            }
        }

        // all q polys
        q_coeffs_list.push_back(q_coeffs);
    }

    commit(pp, q_coeffs_list, quotient, macp_q);

    // mq (lambda[1] - z) -mf = maczero

    seal::Plaintext z_plain;
    seal::Ciphertext lam_sub_z;
    std::vector<uint64_t> z_vec(pp.slots, z);
    pp.encoder_ptr->encode(z_vec, z_plain);
    // z_plain.resize(1);
    // z_plain[0] = z;
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);
    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}

bool verify(
    VerifierParams &vp,
    seal::Ciphertext &commitment,
    seal::Ciphertext &proof,
    const std::vector<uint64_t> &value_vec,
    uint64_t ch,
    seal::Ciphertext &macp_zero)
{
    // decrypt
    seal::Plaintext proof_plain;
    seal::Plaintext commit_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);
    vp.decryptor_ptr->decrypt(commitment, commit_plain);

    // decode
    std::vector<uint64_t> proof_decoded;
    std::vector<uint64_t> commit_decoded;
    vp.encoder_ptr->decode(proof_plain, proof_decoded);
    vp.encoder_ptr->decode(commit_plain, commit_decoded);

    assert(proof_decoded.size() != commit_decoded.size() && (proof_decoded.size() != vp.slots));

    // K = v - b * Delta (commitment)
    std::vector<uint64_t> K_f(commit_decoded.size());
    std::vector<uint64_t> K_q(proof_decoded.size());
    for (size_t i = 0; i < commit_decoded.size(); i++)
    {
        K_f[i] = add_mod(vp.volev[i + vp.counter], vp.t - (mult_mod(vp.Delta, commit_decoded[i])));
    }
    vp.counter += commit_decoded.size();

    for (size_t i = 0; i < proof_decoded.size(); i++)
    {
        K_q[i] = add_mod(vp.volev[i + vp.counter], vp.t - (mult_mod(vp.Delta, proof_decoded[i])));
    }
    vp.counter += proof_decoded.size();

    // K'_q = K_q * (lambda - ch), K'_f = K_f + Delta * value. // k' = k - Delta * c
    std::vector<uint64_t> K_qn(K_q.size());
    std::vector<uint64_t> K_fn(K_f.size());
    std::vector<uint64_t> macv_zero(vp.slots);
    for (size_t i = 0; i < vp.slots; i++)
    {
        K_qn[i] = mult_mod(K_q[i], add_mod(vp.lambda_vec[1], vp.t - ch));
        K_fn[i] = add_mod(K_f[i], mult_mod(vp.Delta, value_vec[i]));
        macv_zero[i] = add_mod(K_qn[i], vp.t - K_fn[i]);
    }

    // check zero

    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);

    std::vector<uint64_t> left_vec(macp_zero_vec.begin(), macp_zero_vec.begin() + value_vec.size() - 1);
    std::vector<uint64_t> right_vec(macv_zero.begin(), macv_zero.begin() + value_vec.size() - 1);

    if (left_vec != right_vec)
    {
        std::cout << "check zero failed!" << std::endl;
        return false;
    }

    return true;
}

void batch_open(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &gammas,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    const std::vector<uint64_t> &macp_f_vec,
    std::vector<uint64_t> &macp_q
){
    // ========= 0. Basic checks =========
    size_t poly_num = f_coeffs.size();
    if (poly_num == 0)
    {
        throw std::runtime_error("f_coeffs is empty in batch_open");
    }
    size_t m = z_vec.size();
    if (m == 0)
    {
        throw std::runtime_error("z_vec is empty in batch_open");
    }

    // Check consistent polynomial lengths
    size_t L = f_coeffs[0].size(); // deg+1
    if (L == 0)
        throw std::runtime_error("f_coeffs[0] is empty");
    for (size_t i = 1; i < poly_num; ++i)
    {
        if (f_coeffs[i].size() != L)
        {
            throw std::runtime_error("inconsistent poly length in f_coeffs[i]");
        }
    }

    // ========= 1. Compute all f_i(z_j) =========
    f_z_vec.assign(poly_num, std::vector<uint64_t>(m, 0));
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < m; ++j)
        {
            f_z_vec[i][j] = eval_poly(f_coeffs[i], z_vec[j]);
        }
    }

    // ========= 2. Aggregate f_i(x) to F(x) by i first =========
    // F(x) = sum_i gammas[i] * f_i(x)
    std::vector<uint64_t> F_coeffs(L, 0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        uint64_t alpha_i = gammas[i]; // Used as α_i
        const auto &fi = f_coeffs[i];
        for (size_t k = 0; k < L; ++k)
        {
            uint64_t term = mult_mod(alpha_i, fi[k]);
            F_coeffs[k] = add_mod(F_coeffs[k], term);
        }
    }

    // ========= 3. Calculate q_j(x) for each z_j =========
    // q_j(x) = (F(x) - F(z_j)) / (x - z_j)
    // Using Horner method from open function
    size_t Lq = L - 1; // deg(q_j) = deg(F) - 1
    std::vector<std::vector<uint64_t>> qj_list(m, std::vector<uint64_t>(Lq));

    for (size_t j = 0; j < m; ++j)
    {
        uint64_t zj = z_vec[j];

        auto &qj = qj_list[j];
        if (L == 1)
        {
            // F is constant polynomial, q_j(x)=0
            std::fill(qj.begin(), qj.end(), 0);
            continue;
        }

        // Highest degree
        qj[Lq - 1] = F_coeffs[L - 1];

        // Recursion, identical to q(x) construction in open:
        for (int k = static_cast<int>(Lq) - 1; k >= 1; --k)
        {
            qj[k - 1] = add_mod(F_coeffs[k], mult_mod(qj[k], zj));
        }
    }

    commit(pp, qj_list, quotient, macp_q); // macp_q is a vector of slots length

    // ========= 6. MAC part =========

    uint64_t macp_f_merged = mod(0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        uint64_t term = mult_mod(gammas[i], macp_f_vec[i]);
        macp_f_merged = add_mod(macp_f_merged, term);
    }
    std::vector<uint64_t> macp_f_merged_vec(m, macp_f_merged);

    // Batch here too, calculate macp_q[j] for each z_j, then compute one maczero
    // macp_zero = \sum_i gamma_i * macp_q_i[j] * (lambda[1] - z_i) - macp_f_merged
    // With SIMD property, can compute one macp_zero ciphertext

    seal::Plaintext z_plain;
    seal::Ciphertext lam_sub_z;
    pp.encoder_ptr->encode(z_vec, z_plain); // Same slot order as q later?
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);
    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f_merged_vec, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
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

    //
    std::vector<uint64_t> K_f_vec;
    for (size_t i = 0; i < commitment_vec.size(); ++i)
    {
        seal::Plaintext commit_plain_i;
        vp.decryptor_ptr->decrypt(commitment_vec[i], commit_plain_i);

        std::vector<uint64_t> m_i;
        vp.encoder_ptr->decode(commit_plain_i, m_i);

        size_t base_idx = i * vp.slots;
        if (base_idx + vp.slots > vp.volev.size())
        {
            std::cout << "VOLE volev insufficient for commitment " << i << "\n";
            return false;
        }

        for (size_t s = 0; s < f_z_vec.size(); ++s)
        {
            uint64_t K_f_is = add_mod(vp.volev[base_idx + s], vp.t - mult_mod(vp.Delta, m_i[s]));
            K_f_vec.push_back(K_f_is);
        }
    }
    // ================= 3. Calculate K_f_merged =================
    uint64_t K_f_merged = mod(0);
    for (size_t s = 0; s < K_f_vec.size(); ++s)
    {
        K_f_merged = add_mod(K_f_merged, mult_mod(gammas[s], K_f_vec[s]));
    }

    std::vector<uint64_t> value_merged(f_z_vec[0].size(), 0); // size = m, aggregated values
    for (size_t j = 0; j < value_merged.size(); ++j)
    { // j = point j
        uint64_t acc = mod(0);
        for (size_t i = 0; i < f_z_vec.size(); ++i)
        { // i = poly i
            uint64_t term = mult_mod(gammas[i], f_z_vec[i][j]);
            acc = add_mod(acc, term);
        }
        value_merged[j] = acc; // = sum_i gammas[i] * f_i(z_j)
    }
    std::cout << "f_z_vec[0] size: " << f_z_vec[0].size() << ", f_z_vec.size() size: " << f_z_vec.size()
              << ", kf vec.size" << K_f_vec.size() << std::endl;

    // --------------------------- 6. dec proof ---------------------------------
    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);

    std::vector<uint64_t> q_decoded;
    vp.encoder_ptr->decode(proof_plain, q_decoded);

    size_t q_base = commitment_vec.size() * vp.slots;
    if (q_base + vp.slots > vp.volev.size())
    {
        std::cout << "VOLE volev insufficient for quotient in batch_verify\n";
        return false;
    }

    std::vector<uint64_t> K_q(3);
    for (size_t s = 0; s < 3; ++s)
    {
        K_q[s] = add_mod(vp.volev[q_base + s], vp.t - mult_mod(vp.Delta, q_decoded[s]));
    }

    // ------------------------------------------------------------

    // ================= 3. macv_zero =================
    std::vector<uint64_t> K_fn(K_f_vec.size());
    std::vector<uint64_t> K_qn(3);
    std::vector<uint64_t> macv_zero(3);

    std::cout << "q_decode size: " << q_decoded.size() << ", Kf size: " << K_f_vec.size() << std::endl;

    for (size_t s = 0; s < 3; ++s)
    {
        uint64_t lambda_minus_ch = add_mod(vp.lambda_vec[1], vp.t - z_vec[s]);
        K_qn[s] = mult_mod(K_q[s], lambda_minus_ch);
        K_fn[s] = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged[s]));
        macv_zero[s] = add_mod(K_qn[s], vp.t - K_fn[s]);
    }

    // ================= 4. macp_zero =================
    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);

    vp.counter += commitment_vec.size() * vp.slots + vp.slots; // consume VOLE
    // compare the value_len elements
    for (size_t s = 0; s < 3; ++s)
    {
        if (macp_zero_vec[s] != macv_zero[s])
        {
            std::cout << "check zero failed at slot " << s << ": "
                      << macp_zero_vec[s] << " vs " << macv_zero[s] << std::endl;
            return false;
        }
    }

    return true;
}
