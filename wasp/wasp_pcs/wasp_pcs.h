#pragma once

#include <chrono>
#include <vector>
#include <thread>
#include "seal/seal.h"
#include "vole/vole.h"
#include "batch-zk/seal_patch.h"
#include "emp-tool/emp-tool.h"
#include "test/test.h"
#include "wasp/pack_cipher.h"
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
    vector<vector<uint64_t>> lambda_vec;
    vector<uint64_t> volev; // vole
    uint64_t Delta;         // vole
    int counter;
};

struct Params
{
    ProverParams pp;
    VerifierParams vp;
};

struct PackedBatchProof
{
    std::vector<seal::Ciphertext> packed_ciphertexts;
    size_t commitment_count = 0;
    size_t ciphertext_count = 0;
    size_t chunk_size = 0;
};

// Each group keeps its own quotient and MAC equation. Commitments shared by
// groups occur only once in the packed ciphertext; their indexes are verifier-owned.
struct OpeningCiphertexts
{
    seal::Ciphertext quotient;
    seal::Ciphertext mac_zero;
};

struct PackedOpeningGroupsProof
{
    std::vector<seal::Ciphertext> packed_ciphertexts;
};

inline void pack_opening_groups(
    ProverParams &pp,
    std::vector<seal::Ciphertext> commitments,
    std::vector<OpeningCiphertexts> groups,
    PackedOpeningGroupsProof &packed)
{
    if (commitments.empty() || groups.empty())
        throw std::invalid_argument("empty opening groups");
    commitments.reserve(commitments.size() + 2 * groups.size());
    for (auto &group : groups)
    {
        commitments.push_back(std::move(group.quotient));
        commitments.push_back(std::move(group.mac_zero));
    }
    packed.packed_ciphertexts.clear();
    auto pack = [&](const std::vector<seal::Ciphertext> &inputs) {
        seal::Ciphertext ciphertext;
        packed_cipher(inputs, ciphertext, pp.bgv_context, *pp.evaluator_ptr, pp.galois_keys);
        reduce_ct_size(ciphertext, pp.bgv_context, *pp.evaluator_ptr, inputs.size(), 2, true);
        packed.packed_ciphertexts.push_back(std::move(ciphertext));
    };
    if (commitments.size() <= pp.slots)
    {
        pack(commitments); // Avoid copying the common single-chunk case.
    }
    else
    {
        for (size_t start = 0; start < commitments.size(); start += pp.slots)
        {
            const size_t end = std::min(start + pp.slots, commitments.size());
            std::vector<seal::Ciphertext> chunk;
            chunk.reserve(end - start);
            for (size_t i = start; i < end; ++i) chunk.push_back(std::move(commitments[i]));
            pack(chunk);
        }
    }
}

// expected_count comes from the protocol's trusted layout, never proof metadata.
inline bool decode_opening_groups(
    const VerifierParams &vp, const PackedOpeningGroupsProof &packed,
    size_t expected_count, std::vector<uint64_t> &constants)
{
    if (!expected_count || !vp.slots || (vp.slots & (vp.slots - 1)) ||
        packed.packed_ciphertexts.size() != (expected_count - 1) / vp.slots + 1)
        return false;
    constants.clear();
    constants.reserve(expected_count);
    try
    {
        for (const auto &ct : packed.packed_ciphertexts)
        {
            if (ct.poly_modulus_degree() != vp.slots || ct.size() != 2 ||
                ct.coeff_modulus_size() != 2 || ct.is_ntt_form() ||
                !seal::is_valid_for(ct, vp.bgv_context))
                return false;
            const size_t count = std::min(vp.slots, expected_count - constants.size());
            const size_t padded = size_t(1) << seal::util::get_significant_bit_count(count - 1);
            const size_t stride = vp.slots / padded;
            seal::Plaintext plain;
            vp.decryptor_ptr->decrypt(ct, plain);
            for (size_t i = 0; i < count; ++i)
                constants.push_back(i * stride < plain.coeff_count() ? plain[i * stride] : 0);
        }
    }
    catch (const std::exception &)
    {
        return false;
    }
    return constants.size() == expected_count;
}

// Read-only verification: the caller advances correlation state only after all
// opening groups pass. Indexes and counters are selected by the verifier.
inline bool verify_opening_group(
    const VerifierParams &vp,
    const std::vector<uint64_t> &constants,
    const std::vector<size_t> &commitment_indexes,
    size_t correlation_begin, size_t quotient_counter,
    size_t quotient_index, size_t mac_index,
    const std::vector<std::vector<uint64_t>> &values,
    const std::vector<uint64_t> &points,
    const std::vector<uint64_t> &gammas)
{
    if (values.empty() || values.size() != commitment_indexes.size() ||
        gammas.size() < values.size() || points.size() != 3 || vp.lambda_vec.empty() ||
        vp.lambda_vec[0].size() < 2 || quotient_counter >= vp.volev.size() ||
        correlation_begin > vp.volev.size() || quotient_index >= constants.size() ||
        mac_index >= constants.size())
        return false;
    for (uint64_t point : points) if (point >= vp.t) return false;
    if (points[0] == points[1] || points[0] == points[2] || points[1] == points[2])
        return false;
    const uint64_t lambda = vp.lambda_vec[0][1];
    auto basis = [lambda](const Quad &q) {
        return add_mod(mult_mod(add_mod(mult_mod(q.a, lambda), q.b), lambda), q.c);
    };
    const uint64_t l1 = basis(lagrange_basis_quad(points[0], points[1], points[2]));
    const uint64_t l2 = basis(lagrange_basis_quad(points[1], points[0], points[2]));
    const uint64_t l3 = basis(lagrange_basis_quad(points[2], points[0], points[1]));
    uint64_t K_f = 0, evaluation = 0;
    for (size_t i = 0; i < values.size(); ++i)
    {
        const size_t index = commitment_indexes[i];
        if (index >= constants.size() || index >= vp.volev.size() - correlation_begin ||
            values[i].size() != 3 || gammas[i] >= vp.t)
            return false;
        for (uint64_t value : values[i]) if (value >= vp.t) return false;
        const uint64_t key = add_mod(vp.volev[correlation_begin + index],
                                     vp.t - mult_mod(vp.Delta, constants[index]));
        K_f = add_mod(K_f, mult_mod(gammas[i], key));
        const uint64_t interpolated = add_mod(add_mod(mult_mod(values[i][0], l1),
            mult_mod(values[i][1], l2)), mult_mod(values[i][2], l3));
        evaluation = add_mod(evaluation, mult_mod(gammas[i], interpolated));
    }
    const uint64_t K_q = add_mod(vp.volev[quotient_counter],
                                 vp.t - mult_mod(vp.Delta, constants[quotient_index]));
    const Cubic t = make_t_cubic(points[0], points[1], points[2]);
    const uint64_t t_at_lambda = eval_poly({t.c0, t.c1, t.c2, 1}, lambda);
    const uint64_t expected_mac = add_mod(mult_mod(K_q, t_at_lambda),
        vp.t - add_mod(K_f, mult_mod(vp.Delta, evaluation)));
    return expected_mac == constants[mac_index];
}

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
    pp.counter = 0;
    vp.counter = 0;

    for (int i = 0; i < vole_len; i++)
    {

        uint64_t voleu, volev;
        prg.random_data(&voleu, sizeof(uint64_t));
        prg.random_data(&volev, sizeof(uint64_t));

        voleu = mod(voleu);
        volev = mod(volev);

        // 3. compute M = volev + voleu * Delta  (mod p)
        uint64_t volew = add_mod(volev, mult_mod(voleu, Delta));

        // 4. store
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

    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t - 1);

    // Each lambda ciphertext needs fresh encryption randomness.

    // Generate λ_i ciphertext

    size_t lambda_len = srs_size / slots; // rows
    if (lambda_len == 0)
    {
        lambda_len = 1;
    }
    uint64_t lambda = mod(uniform_num(e1));

    std::vector<std::vector<uint64_t>> lambda_vec(lambda_len, std::vector<uint64_t>(slots));

    // t^k
    uint64_t cur = mod(1); // t^0

    for (size_t i = 0; i < lambda_len; ++i)
    {
        for (size_t j = 0; j < slots; ++j)
        {
            lambda_vec[i][j] = cur;      // t^k
            cur = mult_mod(cur, lambda); // cur *= t (mod)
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

    // create lambda_cph_123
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

    // create ntt table
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::CreateNTTTables(
        log_srs_size,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Ring NTT tables created.\n";

    uint64_t ntt_size_plus = log_srs_size + 1; // L = 2N

    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    seal::util::CreateNTTTables(
        ntt_size_plus,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_conv_ptr,
        seal::MemoryPoolHandle::Global());
    std::cout << "Convolution NTT tables created.\n";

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
    size_t poly_chunks = (total + chunk_size - 1) / chunk_size; // upward ceil

    std::vector<std::vector<uint64_t>> polys(poly_chunks);

    for (size_t i = 0; i < poly_chunks; ++i)
    {
        size_t start = i * chunk_size;
        size_t len = std::min(chunk_size, total - start);

        polys[i].assign(f_vec.begin() + start, f_vec.begin() + start + len);
        polys[i].resize(chunk_size, 0); // pad zero
    }

    bool acc_initialized = false;

    for (size_t i = 0; i < poly_chunks; i++)
    {
        seal::Plaintext f_plain;
        f_plain.resize(chunk_size);

        f_plain[0] = polys[i][0];
        for (size_t k = 1; k < chunk_size; ++k)
        {
            uint64_t neg_f = (polys[i][k] == 0 ? 0 : pp.t - polys[i][k]); // -b_k (mod t)
            size_t idx = (pp.slots - k) % pp.slots;                       // X^{N-k}
            f_plain[idx] = neg_f;
        }
        // Skip this iteration if f_plain is all zeros (no contribution to the commitment)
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
            continue; // still count i, but avoid an unnecessary multiply_plain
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

    if (!acc_initialized)
    {
        pp.encryptor_ptr->encrypt_zero_symmetric(commitment);
    }

    seal::Plaintext mask_plain;
    mask_plain.resize(1);

    // std::vector<uint64_t> sub_vec = {pp.voleu[pp.counter]};
    // pp.encoder_ptr->encode(sub_vec, mask_plain);
    mask_plain[0] = pp.voleu[pp.counter];
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    macp_f = pp.volew[pp.counter];
    pp.counter += 1; // decrease vole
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

    // mq (lambda[3] + c2 * lambda[2] + c1 * lambda[1] + c0 * lambda[0]) - mf = maczero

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
    // ================= 1. decrypt, K_f_merged =================
    std::vector<uint64_t> K_f_vec;
    for (size_t i = 0; i < commitment_vec.size(); ++i)
    {
        seal::Plaintext commit_plain_i;
        vp.decryptor_ptr->decrypt(commitment_vec[i], commit_plain_i);

        uint64_t com = commit_plain_i[0];
        uint64_t K_f_i = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, com));
        vp.counter += 1;
        K_f_vec.push_back(K_f_i);
    }

    uint64_t K_f_merged = mod(0);
    for (size_t s = 0; s < K_f_vec.size(); ++s)
    {
        K_f_merged = add_mod(K_f_merged, mult_mod(gammas[s], K_f_vec[s]));
    }

    // ================= 2. merge =================
    // z_vec and f_z_vec interpolate to get multiple polynomials' values at lambda point, then aggregate with gammas
    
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

    // first aggregate the three columns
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
    
    uint64_t value_merged = mod(0);
    Quad L1 = lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]);
    Quad L2 = lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]);
    Quad L3 = lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]);

    for (size_t i = 0; i < poly_num; ++i)
    {

        // 3.1 f_i(r1), f_i(r2), f_i(r3)
        uint64_t y1 = f_z_vec[i][0];
        uint64_t y2 = f_z_vec[i][1];
        uint64_t y3 = f_z_vec[i][2];

        // 3.2 g_i(X) = aX^2 + bX + c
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
    

    // --------------------------- 3. dec proof ---------------------------------
    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);

    uint64_t q_plain = mod(proof_plain[0]);

    // quotient is the m-th commitment (after m f_i)
    uint64_t K_q = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, q_plain));
    vp.counter += 1;

    // ================= 3. compute expected macv_zero =================
    uint64_t K_fn = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged));
    ;

    Cubic tx = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);

    // eval t(x)
    uint64_t t_eval = eval_poly({tx.c0, tx.c1, tx.c2, 1}, vp.lambda_vec[0][1]);
    uint64_t K_qn = mult_mod(K_q, t_eval);
    uint64_t macv_zero = add_mod(K_qn, vp.t - K_fn);

    // ================= 4. dec macp_zero =================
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

void pack_batch_proof(
    ProverParams &pp,
    const std::vector<seal::Ciphertext> &commitment_vec,
    const seal::Ciphertext &proof,
    const seal::Ciphertext &macp_zero,
    PackedBatchProof &packed_proof,
    size_t target_mod_size = 2,
    bool using_mod_switch = true)
{
    std::vector<seal::Ciphertext> ct_list;
    ct_list.reserve(commitment_vec.size() + 2);
    ct_list.insert(ct_list.end(), commitment_vec.begin(), commitment_vec.end());
    ct_list.push_back(proof);
    ct_list.push_back(macp_zero);

    if (ct_list.empty())
    {
        throw std::runtime_error("pack_batch_proof: empty ciphertext list");
    }
    packed_proof.packed_ciphertexts.clear();
    packed_proof.commitment_count = commitment_vec.size();
    packed_proof.ciphertext_count = ct_list.size();
    packed_proof.chunk_size = pp.slots;

    for (size_t start = 0; start < ct_list.size(); start += pp.slots)
    {
        size_t len = std::min(pp.slots, ct_list.size() - start);
        std::vector<seal::Ciphertext> chunk(
            ct_list.begin() + start,
            ct_list.begin() + start + len);

        seal::Ciphertext packed_chunk;
        packed_cipher(
            chunk,
            packed_chunk,
            pp.bgv_context,
            *pp.evaluator_ptr,
            pp.galois_keys);
        reduce_ct_size(
            packed_chunk,
            pp.bgv_context,
            *pp.evaluator_ptr,
            len,
            target_mod_size,
            using_mod_switch);

        packed_proof.packed_ciphertexts.push_back(std::move(packed_chunk));
    }
}

void batch_open_packed(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    std::vector<std::vector<uint64_t>> &f_z,
    const std::vector<seal::Ciphertext> &commitment_vec,
    PackedBatchProof &packed_proof,
    const std::vector<uint64_t> &macp_f,
    uint64_t &macp_q)
{
    if (commitment_vec.size() != f_coeffs.size())
    {
        throw std::runtime_error("batch_open_packed: commitment count mismatch");
    }
    if (macp_f.size() != f_coeffs.size())
    {
        throw std::runtime_error("batch_open_packed: mac count mismatch");
    }

    seal::Ciphertext proof;
    seal::Ciphertext macp_zero;
    batch_open(
        pp,
        f_coeffs,
        z_vec,
        gammas,
        f_z,
        proof,
        macp_zero,
        macp_f,
        macp_q);

    pack_batch_proof(pp, commitment_vec, proof, macp_zero, packed_proof);
}

bool batch_verify_packed(
    VerifierParams &vp,
    const PackedBatchProof &packed_proof,
    const std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    const std::vector<uint64_t> &expected_commitment_prefix = {})
{
    // Bind only against verifier-owned preprocessing, never values from proof.
    // Validate all indexes before decrypting or consuming correlation state.
    if (expected_commitment_prefix.size() > f_z_vec.size() ||
        gammas.size() < f_z_vec.size() || z_vec.size() != 3 || vp.counter < 0 ||
        static_cast<size_t>(vp.counter) >= vp.volev.size() ||
        f_z_vec.size() >= vp.volev.size() - static_cast<size_t>(vp.counter))
    {
        return false;
    }
    for (const auto &values : f_z_vec)
    {
        if (values.size() != 3)
            return false;
    }
    if (packed_proof.ciphertext_count != packed_proof.commitment_count + 2)
    {
        std::cout << "bad packed proof metadata\n";
        return false;
    }
    if (packed_proof.commitment_count != f_z_vec.size())
    {
        std::cout << "packed commitment count mismatch\n";
        return false;
    }
    if (packed_proof.ciphertext_count == 0)
    {
        std::cout << "empty packed proof\n";
        return false;
    }

    if (packed_proof.chunk_size == 0 || packed_proof.packed_ciphertexts.empty())
    {
        std::cout << "bad packed proof chunks\n";
        return false;
    }

    if (packed_proof.chunk_size > vp.slots ||
        (packed_proof.chunk_size & (packed_proof.chunk_size - 1)) != 0 ||
        packed_proof.packed_ciphertexts.size() !=
            (packed_proof.ciphertext_count - 1) / packed_proof.chunk_size + 1)
    {
        return false;
    }

    std::vector<uint64_t> packed_constants;
    packed_constants.reserve(packed_proof.ciphertext_count);

    for (size_t chunk_index = 0; chunk_index < packed_proof.packed_ciphertexts.size(); ++chunk_index)
    {
        const auto &packed_chunk = packed_proof.packed_ciphertexts[chunk_index];
        size_t global_start = chunk_index * packed_proof.chunk_size;
        size_t useful_num = std::min(
            packed_proof.chunk_size,
            packed_proof.ciphertext_count - global_start);

        seal::Plaintext packed_plain;
        vp.decryptor_ptr->decrypt(packed_chunk, packed_plain);

        uint32_t log_pad_ct_num = seal::util::get_significant_bit_count(useful_num - 1);
        uint32_t pad_ct_num = 1UL << log_pad_ct_num;
        size_t offset = packed_chunk.poly_modulus_degree() / pad_ct_num;

        for (size_t i = 0; i < useful_num; ++i)
        {
            size_t coeff_index = i * offset;
            if (coeff_index >= packed_plain.coeff_count())
            {
                std::cout << "packed proof plaintext index out of range\n";
                return false;
            }
            packed_constants.push_back(mod(packed_plain[coeff_index]));
        }
    }

    if (packed_constants.size() != packed_proof.ciphertext_count)
    {
        std::cout << "packed proof decode count mismatch\n";
        return false;
    }

    if (!std::equal(expected_commitment_prefix.begin(), expected_commitment_prefix.end(),
                    packed_constants.begin()))
    {
        std::cout << "packed circuit commitment mismatch\n";
        return false;
    }

    const int counter_start = vp.counter;
    uint64_t K_f_merged = 0;
    for (size_t i = 0; i < packed_proof.commitment_count; ++i)
    {
        uint64_t com = packed_constants[i];
        uint64_t K_f_i = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, com));
        vp.counter += 1;
        K_f_merged = add_mod(K_f_merged, mult_mod(gammas[i], K_f_i));
    }

    // Interpolation is linear: evaluate the three basis polynomials once at
    // lambda instead of constructing and evaluating a quadratic per opening.
    const uint64_t lambda = vp.lambda_vec[0][1];
    auto basis_at_lambda = [lambda](const Quad &basis) {
        return add_mod(mult_mod(add_mod(mult_mod(basis.a, lambda), basis.b), lambda), basis.c);
    };
    const uint64_t l1 = basis_at_lambda(lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]));
    const uint64_t l2 = basis_at_lambda(lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]));
    const uint64_t l3 = basis_at_lambda(lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]));

    uint64_t value_merged = 0;
    for (size_t i = 0; i < f_z_vec.size(); ++i)
    {
        const auto &values = f_z_vec[i];
        uint64_t g_eval = add_mod(
            add_mod(mult_mod(values[0], l1), mult_mod(values[1], l2)),
            mult_mod(values[2], l3));
        value_merged = add_mod(value_merged, mult_mod(g_eval, gammas[i]));
    }

    uint64_t q_plain = packed_constants[packed_proof.commitment_count];
    uint64_t K_q = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, q_plain));
    vp.counter += 1;

    uint64_t K_fn = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged));

    Cubic tx = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);
    uint64_t t_eval = eval_poly({tx.c0, tx.c1, tx.c2, 1}, vp.lambda_vec[0][1]);
    uint64_t K_qn = mult_mod(K_q, t_eval);
    uint64_t macv_zero = add_mod(K_qn, vp.t - K_fn);

    uint64_t macp_zero = packed_constants[packed_proof.commitment_count + 1];
    if (macp_zero != macv_zero)
    {
        vp.counter = counter_start;
        std::cout << "packed check zero failed: "
                  << macp_zero << " vs " << macv_zero << std::endl;
        return false;
    }

    return true;
}

bool batch_verify_packed_with_commitment_counters(
    VerifierParams &vp,
    const PackedBatchProof &packed_proof,
    const std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    const std::vector<size_t> &commitment_counters)
{
    if (packed_proof.ciphertext_count != packed_proof.commitment_count + 2)
    {
        std::cout << "bad packed proof metadata\n";
        return false;
    }
    if (packed_proof.commitment_count != f_z_vec.size() ||
        packed_proof.commitment_count != commitment_counters.size())
    {
        std::cout << "packed commitment count mismatch\n";
        return false;
    }
    if (packed_proof.ciphertext_count == 0)
    {
        std::cout << "empty packed proof\n";
        return false;
    }
    if (packed_proof.chunk_size == 0 || packed_proof.packed_ciphertexts.empty())
    {
        std::cout << "bad packed proof chunks\n";
        return false;
    }

    std::vector<uint64_t> packed_constants;
    packed_constants.reserve(packed_proof.ciphertext_count);

    for (size_t chunk_index = 0; chunk_index < packed_proof.packed_ciphertexts.size(); ++chunk_index)
    {
        const auto &packed_chunk = packed_proof.packed_ciphertexts[chunk_index];
        size_t global_start = chunk_index * packed_proof.chunk_size;
        size_t useful_num = std::min(
            packed_proof.chunk_size,
            packed_proof.ciphertext_count - global_start);

        seal::Plaintext packed_plain;
        vp.decryptor_ptr->decrypt(packed_chunk, packed_plain);

        uint32_t log_pad_ct_num = seal::util::get_significant_bit_count(useful_num - 1);
        uint32_t pad_ct_num = 1UL << log_pad_ct_num;
        size_t offset = packed_chunk.poly_modulus_degree() / pad_ct_num;

        for (size_t i = 0; i < useful_num; ++i)
        {
            size_t coeff_index = i * offset;
            if (coeff_index >= packed_plain.coeff_count())
            {
                std::cout << "packed proof plaintext index out of range\n";
                return false;
            }
            packed_constants.push_back(mod(packed_plain[coeff_index]));
        }
    }

    if (packed_constants.size() != packed_proof.ciphertext_count)
    {
        std::cout << "packed proof decode count mismatch\n";
        return false;
    }

    std::vector<uint64_t> K_f_vec;
    K_f_vec.reserve(packed_proof.commitment_count);
    for (size_t i = 0; i < packed_proof.commitment_count; ++i)
    {
        size_t counter = commitment_counters[i];
        if (counter >= vp.volev.size())
        {
            std::cout << "commitment counter out of range\n";
            return false;
        }

        uint64_t com = packed_constants[i];
        uint64_t K_f_i = add_mod(vp.volev[counter], vp.t - mult_mod(vp.Delta, com));
        K_f_vec.push_back(K_f_i);
    }

    uint64_t K_f_merged = mod(0);
    for (size_t s = 0; s < K_f_vec.size(); ++s)
    {
        K_f_merged = add_mod(K_f_merged, mult_mod(gammas[s], K_f_vec[s]));
    }

    uint64_t value_merged = mod(0);
    Quad L1 = lagrange_basis_quad(z_vec[0], z_vec[1], z_vec[2]);
    Quad L2 = lagrange_basis_quad(z_vec[1], z_vec[0], z_vec[2]);
    Quad L3 = lagrange_basis_quad(z_vec[2], z_vec[0], z_vec[1]);

    for (size_t i = 0; i < f_z_vec.size(); ++i)
    {
        uint64_t y1 = f_z_vec[i][0];
        uint64_t y2 = f_z_vec[i][1];
        uint64_t y3 = f_z_vec[i][2];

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

    uint64_t q_plain = packed_constants[packed_proof.commitment_count];
    uint64_t K_q = add_mod(vp.volev[vp.counter], vp.t - mult_mod(vp.Delta, q_plain));
    vp.counter += 1;

    uint64_t K_fn = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged));

    Cubic tx = make_t_cubic(z_vec[0], z_vec[1], z_vec[2]);
    uint64_t t_eval = eval_poly({tx.c0, tx.c1, tx.c2, 1}, vp.lambda_vec[0][1]);
    uint64_t K_qn = mult_mod(K_q, t_eval);
    uint64_t macv_zero = add_mod(K_qn, vp.t - K_fn);

    uint64_t macp_zero = packed_constants[packed_proof.commitment_count + 1];
    if (macp_zero != macv_zero)
    {
        std::cout << "packed check zero failed: "
                  << macp_zero << " vs " << macv_zero << std::endl;
        return false;
    }

    return true;
}


// test 

void test_opt_pcs_packed_batch(
    uint64_t log_srs_size,
    size_t poly_num,
    bool expect_chunking = false)
{
    uint64_t srs_size = 1ULL << log_srs_size;

    std::cout << "============= OPT PCS PACKED TEST START =============\n";
    std::cout << "polynomial length: " << srs_size
              << ", polynomial count: " << poly_num << std::endl;

    auto start_setup = Clock::now();
    auto pp_vp = setup(log_srs_size);
    auto end_setup = Clock::now();

    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    // poly_num commitments + one quotient commitment are consumed by this test.
    ttp_vole(pp, vp, static_cast<int>(poly_num + 1));

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";

    std::mt19937_64 eng(20260420 + log_srs_size + poly_num);
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    std::vector<std::vector<uint64_t>> polys(poly_num, std::vector<uint64_t>(srs_size));
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < srs_size; ++j)
        {
            polys[i][j] = mod(uniform_num(eng));
        }
    }

    std::vector<uint64_t> gammas(poly_num);
    for (size_t i = 0; i < poly_num; ++i)
    {
        gammas[i] = mod(uniform_num(eng));
    }

    std::vector<uint64_t> z_vec(3);
    for (size_t i = 0; i < z_vec.size(); ++i)
    {
        z_vec[i] = mod(uniform_num(eng));
    }

    std::vector<seal::Ciphertext> commitments(poly_num);
    std::vector<uint64_t> macps(poly_num);

    auto start_commit = Clock::now();
    for (size_t i = 0; i < poly_num; ++i)
    {
        commit(pp, polys[i], commitments[i], macps[i]);
    }
    auto end_commit = Clock::now();
    std::cout << "commit time: "
              << std::chrono::duration<double>(end_commit - start_commit).count()
              << " s\n";

    PackedBatchProof packed_proof;
    std::vector<std::vector<uint64_t>> f_z_vec;
    uint64_t macp_q = 0;

    auto start_open = Clock::now();
    batch_open_packed(
        pp,
        polys,
        z_vec,
        gammas,
        f_z_vec,
        commitments,
        packed_proof,
        macps,
        macp_q);
    auto end_open = Clock::now();
    std::cout << "packed open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";
    std::cout << "packed chunks: " << packed_proof.packed_ciphertexts.size()
              << ", packed ciphertext count: " << packed_proof.ciphertext_count
              << std::endl;
    if (expect_chunking && packed_proof.packed_ciphertexts.size() <= 1)
    {
        throw std::runtime_error("expected packed proof to span multiple chunks");
    }
    if (expect_chunking && packed_proof.ciphertext_count <= packed_proof.chunk_size)
    {
        throw std::runtime_error("expected packed ciphertext count to exceed one chunk");
    }

    auto start_verify = Clock::now();
    bool ok = batch_verify_packed(
        vp,
        packed_proof,
        f_z_vec,
        z_vec,
        gammas);
    auto end_verify = Clock::now();

    std::cout << "packed verify time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";
    std::cout << "OPT PCS packed verification results: "
              << (ok ? "OK" : "FAIL") << std::endl;
    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;
    std::cout << "============= OPT PCS PACKED TEST END =============\n";

    if (!ok)
    {
        throw std::runtime_error("opt pcs packed verification failed");
    }
}
