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

struct ProverParams {
    uint64_t t;
    size_t slots;
    seal::SEALContext bgv_context;
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    std::shared_ptr<seal::BatchEncoder> encoder_ptr;
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr;
    std::shared_ptr<seal::Evaluator> evaluator_ptr;
    vector<seal::Ciphertext> lambda_cph_list;
    vector<uint64_t> volew; // vole
    vector<uint64_t> voleu; // vole
    int counter;
};

struct VerifierParams {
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
    uint64_t Delta; // vole
    int counter;
};


struct params {
    ProverParams pp;
    VerifierParams vp;
};

inline void ttp_vole(ProverParams &pp, VerifierParams &vp, int vole_len) {

    // 1. generate Delta
    uint64_t Delta;

    emp::PRG prg;
    prg.random_data(&Delta, sizeof(uint64_t));
    Delta = mod(Delta);

    vp.Delta = Delta;
    vp.volev.resize(vole_len);

    pp.volew.resize(vole_len);
    pp.voleu.resize(vole_len);

    for (int i = 0; i < vole_len; i++) {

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


std::vector<std::vector<uint64_t>> transpose(const std::vector<std::vector<uint64_t>>& matrix) {
    if (matrix.empty()) return {};

    size_t n = matrix.size();  
    size_t m = matrix[0].size();   

    std::vector<std::vector<uint64_t>> result(m, std::vector<uint64_t>(n));

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < m; ++j) {
            result[j][i] = matrix[i][j];
        }
    }

    return result;
}

inline params setup(uint64_t poly_deg, uint64_t poly_num) {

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
    kg_ptr->create_galois_keys(rot_key);

    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t-1);
    
    // Each lambda ciphertext needs fresh encryption randomness.

    // Generate λ_i ciphertext

    // size_t lambda_len = max(batch_num, slots);
    size_t lambda_len = 1 << poly_deg;

    vector<uint64_t> lambda_vec(lambda_len); 
    lambda_vec[0] = mod(1);
    lambda_vec[1] = mod(uniform_num(e1));

    for (size_t i = 2; i < lambda_len; i++) {
        lambda_vec[i] = mult_mod(lambda_vec[i-1], lambda_vec[1]);
    }

    std::stringstream ss;
    std::vector<seal::Ciphertext> lambda_cph_list(lambda_len);

    bool choose = 1; // 0: rot, 1: copy
    if (choose == 1) {
        
        for (size_t i = 0; i < lambda_len; i++) {
            seal::Plaintext lambda_plain;
            lambda_plain.resize(1); // Only 1
            lambda_plain[0] = lambda_vec[i];

            static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain, lambda_cph_list[i]);
            ss.str("");
            lambda_cph_list[i].save(ss);
            lambda_cph_list[i].load(bgv_context, ss); 
        }

        std::cout << "lambda ciphertexts created.\n";
    } else {

        // Pack lambda powers into a slots-sized plaintext vector.
        std::vector<uint64_t> lambda_slots(slots, 0);
        for (size_t i = 0; i < std::min(lambda_len, (size_t)slots); ++i) {
            lambda_slots[i] = lambda_vec[i];
        }

        seal::Plaintext lambda_plain_packed;
        encoder_ptr->encode(lambda_slots, lambda_plain_packed);

        // Encrypt the packed ciphertext C_lambda.
        seal::Ciphertext C_lambda;
        static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain_packed, C_lambda);

        ss.str("");
        C_lambda.save(ss);
        C_lambda.load(bgv_context, ss); 

        // Expand into lambda_cph_list[i] with rotations during setup.
        // Keep the same interface: lambda_cph_list[i] is a Ciphertext.
        lambda_cph_list[0] = C_lambda;

        for (size_t i = 1; i < lambda_len; ++i) {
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
        std::vector<seal::Modulus>{ seal::Modulus(PR) },
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global()
    );
    std::cout << "Ring NTT tables created.\n";

    uint64_t ntt_size_plus = poly_deg + 1; // L = 2N

    seal::util::Pointer<seal::util::NTTTables> ntt_conv_ptr;
    seal::util::CreateNTTTables(
        ntt_size_plus,
        std::vector<seal::Modulus>{ seal::Modulus(PR) },
        ntt_conv_ptr,
        seal::MemoryPoolHandle::Global()
    );
    std::cout << "Convolution NTT tables created.\n";

    // invoke vole to generate masks
    uint64_t Delta;
    vector<uint64_t> volew, voleu, volev;

    ProverParams pp = ProverParams{
        t,
        slots,
        bgv_context,
        std::move(ntt_ring_ptr),
        std::move(ntt_conv_ptr),
        encoder_ptr,
        encryptor_ptr,
        evaluator_ptr,
        lambda_cph_list,
        volew,
        voleu,
        0
    };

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
        0
    };

    ttp_vole(pp, vp, poly_num * slots);

    return params {std::move(pp), std::move(vp)};
}


void commit (
    ProverParams &pp,
    std::vector<std::vector<uint64_t>>& f_vec,
    seal::Ciphertext& commitment,
    std::vector<uint64_t>& macp_f
) {

    std::cout << "poly_num: " << f_vec.size() << std::endl;
    std::vector<std::vector<uint64_t>> f_vec_trans = transpose(f_vec);
    size_t batch_num = f_vec_trans.size();
    std::cout << "batch_num: " << batch_num << std::endl;

    seal::Plaintext f_plain;
    bool acc_initialized = false;
    
    for (size_t i = 0; i < batch_num; i++) {
        pp.encoder_ptr->encode(f_vec_trans[i], f_plain);

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_list[i], f_plain, temp);
        if (!acc_initialized) {
            commitment = temp;
            acc_initialized = true;
        } else {
            pp.evaluator_ptr->add_inplace(commitment, temp);
        }
    }
    
    seal::Plaintext mask_plain;

    if ((pp.voleu.size() - pp.counter) < pp.slots) throw std::runtime_error("empty vole triples!");;
    size_t len = pp.slots;

    std::vector<uint64_t> sub_vec(pp.voleu.begin() + pp.counter, pp.voleu.begin() + pp.counter + len);
    pp.encoder_ptr->encode(sub_vec, mask_plain);
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    // std::stringstream ss;
    // ss.str("");
    // commitment.save(ss);
    // commitment.load(pp.bgv_context, ss); 

    std::vector<uint64_t> sub_volew(pp.volew.begin() + pp.counter, pp.volew.begin() + pp.counter + len);
    macp_f = sub_volew;
    pp.counter += len; // decrease vole


}


void commit_no_trans(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_vec,  // [num_poly][batch_num]
    seal::Ciphertext &commitment,
    std::vector<uint64_t> &macp_f
) {
    // All polynomials share the same length.
    size_t num_poly  = f_vec.size();
    if (num_poly == 0) {
        throw std::runtime_error("empty f_vec");
    }
    size_t batch_num = f_vec[0].size();  // Formerly f_vec_trans.size().

    std::cout << "batch_num: " << batch_num << std::endl;
    if (num_poly > pp.slots) {
        throw std::runtime_error("num_poly exceeds slots; need batching by blocks");
    }

    seal::Plaintext f_plain;
    bool acc_initialized = false;

    // i indexes the coefficient dimension.
    for (size_t i = 0; i < batch_num; ++i) {
        // Slot j stores the i-th coefficient of polynomial j.
        std::vector<uint64_t> line(pp.slots, 0);  // Fill unused slots with zero.
        for (size_t j = 0; j < num_poly; ++j) {
            line[j] = f_vec[j][i];  // Equivalent to f_vec_trans[i][j].
        }

        pp.encoder_ptr->encode(line, f_plain);

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_list[i], f_plain, temp);

        if (!acc_initialized) {
            commitment = temp;
            acc_initialized = true;
        } else {
            pp.evaluator_ptr->add_inplace(commitment, temp);
        }
    }

    // Subtract the VOLE mask.
    seal::Plaintext mask_plain;

    if ((pp.voleu.size() - pp.counter) < pp.slots) {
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
    pp.counter += len;  // consume VOLE triples
}


void open (
    ProverParams& pp, 
    std::vector<std::vector<uint64_t>>& f_coeffs, 
    uint64_t z,
    std::vector<uint64_t>& f_z,
    seal::Ciphertext& quotient,
    seal::Ciphertext& macp_zero,
    std::vector<uint64_t>& macp_f,
    std::vector<uint64_t>& macp_q
) {

    std::vector<std::vector<uint64_t>> q_coeffs_list;
    f_z.clear();

    for (auto& poly_coeffs : f_coeffs) {
        // Evaluate f(z) with Horner's method.
        f_z.push_back(eval_poly(poly_coeffs, z));

        // Construct q(X).
        std::vector<uint64_t> q_coeffs;

        if (poly_coeffs.empty()) {
            throw std::runtime_error("f_coeffs is empty!");
        }

        // deg(q) = deg(f) - 1.
        size_t deg_f = poly_coeffs.size() - 1;
        if (deg_f == 0) {
            // Constant polynomial: q(X) = 0.
            q_coeffs = {0};
        } else {
            q_coeffs.resize(deg_f);
            q_coeffs[deg_f - 1] = poly_coeffs[deg_f];

            // Compute q(X) with Horner's method.
            for (int k = deg_f - 1; k >= 1; --k) {
                q_coeffs[k - 1] = add_mod(poly_coeffs[k], mult_mod(q_coeffs[k], z));
            }
        }

        // Collect all quotient polynomials.
        q_coeffs_list.push_back(q_coeffs);
    }

    commit(pp, q_coeffs_list, quotient, macp_q);


    // Compute the zero-check MAC term.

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


bool verify (
    VerifierParams& vp, 
    seal::Ciphertext& commitment, 
    seal::Ciphertext& proof, 
    const std::vector<uint64_t>& value_vec, 
    uint64_t ch,
    seal::Ciphertext& macp_zero
) {
    // Decrypt proof and commitment.
    seal::Plaintext proof_plain;
    seal::Plaintext commit_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);
    vp.decryptor_ptr->decrypt(commitment, commit_plain);

    // Decode plaintext vectors.
    std::vector<uint64_t> proof_decoded;
    std::vector<uint64_t> commit_decoded;
    vp.encoder_ptr->decode(proof_plain, proof_decoded);
    vp.encoder_ptr->decode(commit_plain, commit_decoded);

    assert(proof_decoded.size() != commit_decoded.size() && (proof_decoded.size() != vp.slots)); 

    // Recover commitment and quotient MACs.
    std::vector<uint64_t> K_f(commit_decoded.size());
    std::vector<uint64_t> K_q(proof_decoded.size());
    for (size_t i = 0; i < commit_decoded.size(); i++) {
        K_f[i] = add_mod(vp.volev[i + vp.counter], vp.t - (mult_mod(vp.Delta, commit_decoded[i])));
    }
    vp.counter += commit_decoded.size();

    for (size_t i = 0; i < proof_decoded.size(); i++) {
        K_q[i] = add_mod(vp.volev[i + vp.counter], vp.t - (mult_mod(vp.Delta, proof_decoded[i])));
    }
    vp.counter += proof_decoded.size();


    // Compute the expected zero-check MAC.
    std::vector<uint64_t> K_qn(K_q.size());
    std::vector<uint64_t> K_fn(K_f.size());
    std::vector<uint64_t> macv_zero(vp.slots);
    for (size_t i = 0; i < vp.slots; i++) {
        K_qn[i] = mult_mod(K_q[i], add_mod(vp.lambda_vec[1], vp.t - ch ));
        K_fn[i] = add_mod(K_f[i], mult_mod(vp.Delta, value_vec[i]));
        macv_zero[i] = add_mod(K_qn[i], vp.t - K_fn[i]);
    }

    // Verify the zero-check MAC.

    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);


    std::vector<uint64_t> left_vec(macp_zero_vec.begin(), macp_zero_vec.begin() + value_vec.size() - 1);
    std::vector<uint64_t> right_vec(macv_zero.begin(), macv_zero.begin() + value_vec.size() - 1);

    if (left_vec != right_vec) {
        std::cout << "check zero failed!" << std::endl;
        return false;
    }

    return true;
}


void batch_open(
    ProverParams& pp, 
    const std::vector<std::vector<std::vector<uint64_t>>>& f_coeffs, // Three levels.
    uint64_t z,
    std::vector<std::vector<uint64_t>>& f_z_vec,
    const std::vector<uint64_t>& gammas,      // Matches the outermost f_coeffs[i].
    seal::Ciphertext& quotient,
    seal::Ciphertext& macp_zero,
    const std::vector<std::vector<uint64_t>>& macp_f_vec, // MAC vector for each f_i.
    std::vector<uint64_t>& macp_q
) {
    // Basic checks.
    size_t m = f_coeffs.size(); // Number of outer instances.
    if (m == 0) {
        throw std::runtime_error("f_coeffs is empty in batch_open");
    }
    if (macp_f_vec.size() != m) {
        throw std::runtime_error("macp_f_vec size mismatch in batch_open");
    }

    // Check second-level shape consistency.
    const auto& f0 = f_coeffs[0];
    size_t num_polys = f0.size();   // Number of polynomials in each f_i.
    if (num_polys == 0) {
        throw std::runtime_error("f_coeffs[0] is empty in batch_open");
    }

    for (size_t i = 1; i < m; ++i) {
        if (f_coeffs[i].size() != num_polys) {
            throw std::runtime_error("inconsistent number of polys in f_coeffs[i] in batch_open");
        }
    }

    // Check polynomial length consistency at each position p.
    std::vector<size_t> poly_deg(num_polys);
    for (size_t p = 0; p < num_polys; ++p) {
        size_t len0 = f_coeffs[0][p].size();
        if (len0 == 0) {
            throw std::runtime_error("f_coeffs[0][p] empty in batch_open");
        }
        poly_deg[p] = len0;
        for (size_t i = 1; i < m; ++i) {
            if (f_coeffs[i][p].size() != len0) {
                throw std::runtime_error("inconsistent poly length at [i][p] in batch_open");
            }
        }
    }

    // Check MAC vector length consistency.
    size_t mac_len = macp_f_vec[0].size();
    for (size_t i = 1; i < m; ++i) {
        if (macp_f_vec[i].size() != mac_len) {
            throw std::runtime_error("macp_f_vec[i] length mismatch in batch_open");
        }
    }

    // Evaluate f(z).
    f_z_vec.clear();
    f_z_vec.resize(m);
    for (size_t i = 0; i < m; ++i) {
        f_z_vec[i].resize(num_polys);
        for (size_t p = 0; p < num_polys; ++p) {
            f_z_vec[i][p] = eval_poly(f_coeffs[i][p], z);
        }
    }

    // Merge outer polynomials with gamma weights.
    // F_coeffs_merged[p][k] = sum_i gamma_i * f_coeffs[i][p][k].
    std::vector<std::vector<uint64_t>> F_coeffs_merged(num_polys);
    for (size_t p = 0; p < num_polys; ++p) {
        size_t L = poly_deg[p];
        F_coeffs_merged[p].assign(L, 0);

        for (size_t i = 0; i < m; ++i) {
            uint64_t gamma_i = gammas[i];
            const auto& poly_i = f_coeffs[i][p]; // Polynomial p from instance i.

            for (size_t k = 0; k < L; ++k) {
                uint64_t term = mult_mod(gamma_i, poly_i[k]);
                F_coeffs_merged[p][k] = add_mod(F_coeffs_merged[p][k], term);
            }
        }
    }

    // Merge MACs: macp_f_merged = sum_i gamma_i * macp_f_vec[i].
    std::vector<uint64_t> macp_f_merged(mac_len, 0);
    for (size_t i = 0; i < m; ++i) {
        uint64_t gamma_i = gammas[i];
        const auto& macp_f_i = macp_f_vec[i];
        for (size_t s = 0; s < mac_len; ++s) {
            uint64_t term = mult_mod(gamma_i, macp_f_i[s]);
            macp_f_merged[s] = add_mod(macp_f_merged[s], term);
        }
    }

    // Run the original opening kernel on F_coeffs_merged.
    std::vector<std::vector<uint64_t>> q_coeffs_list;

    for (auto& poly_coeffs : F_coeffs_merged) {

        // Construct q_p(X).
        std::vector<uint64_t> q_coeffs;

        if (poly_coeffs.empty()) {
            throw std::runtime_error("poly_coeffs is empty in batch_open internal loop");
        }

        size_t deg_f = poly_coeffs.size() - 1;
        if (deg_f == 0) {
            // Constant polynomial.
            q_coeffs = {0};
        } else {
            q_coeffs.resize(deg_f);
            q_coeffs[deg_f - 1] = poly_coeffs[deg_f];

            // Compute q(X) with Horner's method.
            for (int k = static_cast<int>(deg_f) - 1; k >= 1; --k) {
                q_coeffs[k - 1] = add_mod(poly_coeffs[k],
                                          mult_mod(q_coeffs[k], z));
            }
        }

        q_coeffs_list.push_back(q_coeffs);
    }

    // Commit q_coeffs_list to obtain quotient and macp_q.
    commit(pp, q_coeffs_list, quotient, macp_q);

    // Keep the same MAC kernel: mq (lambda[1] - z) - mf_merged = maczero.

    seal::Plaintext z_plain;
    seal::Ciphertext lam_sub_z;
    std::vector<uint64_t> z_vec(pp.slots, z);
    pp.encoder_ptr->encode(z_vec, z_plain);
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);
    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f_merged, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}


bool batch_verify(
    VerifierParams& vp, 
    const std::vector<seal::Ciphertext>& commitment_vec,   // Commitments for m instances f_i.
    seal::Ciphertext& proof,                               // Single quotient commitment.
    const std::vector<std::vector<uint64_t>>& value_vec,   // value_vec[i][s] = f_i(z)[s]
    uint64_t ch,                                           // challenge
    const std::vector<uint64_t>& gammas,                   // gamma_i for i=0..m-1
    seal::Ciphertext& macp_zero                            // Aggregated MAC-zero commitment.
) {
    size_t m = commitment_vec.size();
    if (m == 0) {
        std::cout << "empty commitment_vec in batch_verify\n";
        return false;
    }
    // if (value_vec.size() != m || gammas.size() != m) {
    //     std::cout << "size mismatch in batch_verify\n";
    //     return false;
    // }

    // Process each commitment f_i.
    std::vector<uint64_t> K_f_merged(vp.slots, 0);
    std::vector<uint64_t> value_merged(vp.slots, 0);

    // Check inner lengths and determine the active range.
    size_t value_len = value_vec[0].size();
    for (size_t i = 1; i < m; ++i) {
        if (value_vec[i].size() != value_len) {
            std::cout << "value_vec inner size mismatch\n";
            return false;
        }
    }
    if (value_len > vp.slots) {
        std::cout << "value_vec inner size exceeds slots\n";
        return false;
    }

    for (size_t i = 0; i < m; ++i) {
        // Decrypt commitment i.
        seal::Plaintext commit_plain_i;
        vp.decryptor_ptr->decrypt(commitment_vec[i], commit_plain_i);

        std::vector<uint64_t> m_i;
        vp.encoder_ptr->decode(commit_plain_i, m_i);
        if (m_i.size() != vp.slots) {
            std::cout << "commitment " << i << " decoded size != slots\n";
            return false;
        }

        // Load the matching VOLE v block.
        size_t base_idx = i * vp.slots;
        if (base_idx + vp.slots > vp.volev.size()) {
            std::cout << "VOLE volev insufficient for commitment " << i << "\n";
            return false;
        }

        uint64_t gamma_i = gammas[i];

        // Accumulate K_f^{(i)} * gamma_i into K_f_merged.
        for (size_t s = 0; s < vp.slots; ++s) {
            uint64_t v_is = vp.volev[base_idx + s];
            uint64_t K_f_is = add_mod(v_is, vp.t - mult_mod(vp.Delta, m_i[s]));
            K_f_merged[s] = add_mod(K_f_merged[s], mult_mod(gamma_i, K_f_is));
        }

        // Accumulate value_merged += gamma_i * value_vec[i].
        for (size_t s = 0; s < value_len; ++s) {
            value_merged[s] = add_mod(value_merged[s], mult_mod(gamma_i, value_vec[i][s]));
        }
        // Slots beyond value_len remain zero.
    }

    // Decrypt the quotient proof and compute K_q.
    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);

    std::vector<uint64_t> q_decoded;
    vp.encoder_ptr->decode(proof_plain, q_decoded);
    if (q_decoded.size() != vp.slots) {
        std::cout << "proof decoded size != slots\n";
        return false;
    }

    // The quotient follows the m commitments f_i.
    size_t q_base = m * vp.slots;
    if (q_base + vp.slots > vp.volev.size()) {
        std::cout << "VOLE volev insufficient for quotient in batch_verify\n";
        return false;
    }

    std::vector<uint64_t> K_q(vp.slots);
    for (size_t s = 0; s < vp.slots; ++s) {
        uint64_t v_qs = vp.volev[q_base + s];
        K_q[s] = add_mod(v_qs, vp.t - mult_mod(vp.Delta, q_decoded[s]));
    }

    // Compute the expected macv_zero.
    std::vector<uint64_t> K_qn(vp.slots);
    std::vector<uint64_t> K_fn(vp.slots);
    std::vector<uint64_t> macv_zero(vp.slots);

    uint64_t lambda_minus_ch = add_mod(vp.lambda_vec[1], vp.t - ch);
    for (size_t s = 0; s < vp.slots; ++s) {
        K_qn[s] = mult_mod(K_q[s], lambda_minus_ch);
        K_fn[s] = add_mod(K_f_merged[s], mult_mod(vp.Delta, value_merged[s]));
        macv_zero[s] = add_mod(K_qn[s], vp.t - K_fn[s]);
    }

    // Decrypt and verify macp_zero.
    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);

    if (macp_zero_vec.size() != vp.slots) {
        std::cout << "macp_zero decoded size != slots\n";
        return false;
    }

    // Compare only the first value_len entries, matching open().
    for (size_t s = 0; s < value_len; ++s) {
        if (macp_zero_vec[s] != macv_zero[s]) {
            std::cout << "check zero failed at slot " << s << ": "
                      << macp_zero_vec[s] << " vs " << macv_zero[s] << std::endl;
            return false;
        }
    }

    vp.counter += (m + 1) * vp.slots;

    return true;
}
