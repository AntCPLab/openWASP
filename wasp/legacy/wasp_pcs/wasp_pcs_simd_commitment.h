#pragma once
#include <chrono>
#include <unistd.h>
#include <sstream>
#include "seal/seal.h"
#include "emp-tool/emp-tool.h"
#include "vole/vole.h"
#include "test/test.h"
#include "batch-zk/seal_patch.h"

using namespace std;
using Clock = std::chrono::high_resolution_clock;

void transpose(std::vector<std::vector<uint64_t>>& mat)
{
    if (mat.empty()) return;

    // find max column (compatible with irregular matrix)
    size_t max_col = 0;
    for (const auto& row : mat) {
        max_col = std::max(max_col, row.size());
    }

    // create result matrix with transposed dimensions
    std::vector<std::vector<uint64_t>> result(max_col);

    // perform transposition
    for (size_t i = 0; i < mat.size(); ++i) {
        for (size_t j = 0; j < mat[i].size(); ++j) {
            result[j].push_back(mat[i][j]);
        }
    }

    // swap result with original matrix
    mat.swap(result);
}

struct SetupParams {
    uint64_t t;
    size_t slots;
    seal::SEALContext bgv_context;
    seal::SecretKey sk;
    std::shared_ptr<seal::BatchEncoder> encoder_ptr;
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr;
    std::shared_ptr<seal::Decryptor> decryptor_ptr;
    std::shared_ptr<seal::Evaluator> evaluator_ptr;
    vector<seal::Ciphertext> lambda_cph_list;
    vector<uint64_t> masks;
    vector<uint64_t> lambda_vec; // remove after checking
};

SetupParams setup_bgv_parameters(uint64_t logn, uint64_t batch_num) {

    const uint64_t slots = 1 << logn;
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

    std::shared_ptr<seal::KeyGenerator> kg_ptr = std::make_shared<seal::KeyGenerator>(bgv_context);
    seal::SecretKey sk = kg_ptr->secret_key();
    std::cout << "generate bgv secret key" << std::endl;

    std::shared_ptr<seal::BatchEncoder> encoder_ptr = std::make_shared<seal::BatchEncoder>(bgv_context);
    std::shared_ptr<seal::EncryptorExtended> encryptor_ptr = std::make_shared<seal::EncryptorExtended>(bgv_context, sk);
    std::shared_ptr<seal::Decryptor> decryptor_ptr = std::make_shared<seal::Decryptor>(bgv_context, sk);
    std::shared_ptr<seal::Evaluator> evaluator_ptr = std::make_shared<seal::Evaluator>(bgv_context);

    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t-1);
    
    // Each lambda ciphertext needs fresh encryption randomness.

    // Generate λ_i ciphertext
    vector<uint64_t> lambda_vec(batch_num); 
    lambda_vec[1] = mod(uniform_num(e1));

    for (size_t i = 0; i < batch_num; i++) {
        lambda_vec[i] = mod(std::pow(lambda_vec[1], i));  
    }

    std::stringstream ss;
    std::vector<seal::Ciphertext> lambda_cph_list(batch_num);  // Preallocated larger than the online batch count.
    for (size_t i = 0; i < batch_num; i++) {
        seal::Plaintext lambda_plain;
        lambda_plain.resize(1); // Only 1
        lambda_plain[0] = lambda_vec[i];

        static_cast<seal::Encryptor &>(*encryptor_ptr).encrypt_symmetric(lambda_plain, lambda_cph_list[i]);
        ss.str("");
        lambda_cph_list[i].save(ss);
        lambda_cph_list[i].load(bgv_context, ss); 
    }

    // invoke vole to generate masks
    vector<uint64_t> masks(slots);

    for (size_t j = 0; j < slots; j++) {
        masks[j] = mod(uniform_num(e1));
    }

    SetupParams params{
        t,
        slots,
        bgv_context,
        sk,
        encoder_ptr,
        encryptor_ptr,
        decryptor_ptr,
        evaluator_ptr,
        lambda_cph_list,
        masks,
        lambda_vec
    };
    
    return params;
}

void commit_polynomial (
    SetupParams &params,
    vector<std::vector<uint64_t>> &f_vec
) {

    size_t batch_num = f_vec.size();

    transpose(f_vec);

    // Parallel multiplication
    seal::Plaintext f_plain;
    std::vector<seal::Ciphertext> temp_list(batch_num);
    
    auto worker = [&](size_t start, size_t end) {
        for (size_t i = start; i < end; i++) {
            params.encoder_ptr->encode(f_vec[i], f_plain);
            params.evaluator_ptr->multiply_plain(params.lambda_cph_list[i], f_plain, temp_list[i]);
        }
    };

    unsigned num_threads = std::thread::hardware_concurrency();
    num_threads = 1;
    std::vector<std::thread> threads;
    size_t chunk = (batch_num + num_threads - 1) / num_threads;

    for (unsigned t = 0; t < num_threads; t++) {
        size_t start = t * chunk;
        size_t end = std::min(batch_num, start + chunk);
        if (start < end) {
            threads.emplace_back(worker, start, end);
        }
    }

    for (auto &th : threads) th.join();

    // Serial addition
    seal::Ciphertext acc = temp_list[0];
    for (size_t i = 1; i < batch_num; i++) {
        params.evaluator_ptr->add_inplace(acc, temp_list[i]);
    }

    seal::Plaintext mask_plain;
    params.encoder_ptr->encode(params.masks, mask_plain);
    params.evaluator_ptr->sub_plain_inplace(acc, mask_plain);

    // Decrypt and decode the result
    seal::Plaintext acc_plain;
    params.decryptor_ptr->decrypt(acc, acc_plain);
    std::vector<uint64_t> acc_decoded;
    params.encoder_ptr->decode(acc_plain, acc_decoded);

    // Check result

    std::vector<uint64_t> acc_expected(params.slots, 0);
    for (size_t j = 0; j < params.slots; j++) {
        uint64_t sum = 0;
        for (size_t i = 0; i < batch_num; i++) {
            sum = add_mod(mult_mod(params.lambda_vec[i], f_vec[i][j]), sum);
        }
        sum = add_mod(sum, params.t - params.masks[j]);
        acc_expected[j] = sum;
    }

    std::cout << "Check first 10 slots:" << std::endl;
    for (size_t j = 0; j < std::min(params.slots, size_t(10)); j++) {
        std::cout << "slot[" << j << "]: dec=" << acc_decoded[j]
                  << "  expected=" << acc_expected[j] << std::endl;
    }
}
