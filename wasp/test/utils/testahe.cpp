#pragma once
#include <chrono>
#include <unistd.h>
#include <sstream>
#include "seal/seal.h"
#include "emp-tool/emp-tool.h"
#include "vole/vole.h"
#include "batch-zk/seal_patch.h"
#include "wasp/legacy/wasp_pcs/wasp_pcs_simd_commitment.h"


using namespace std;

using Clock = std::chrono::high_resolution_clock;

int party, port;

void test_simd_commit() {
    std::cout << "SIMD commitment test" << std::endl;
    const uint64_t logn = 13;
    const uint64_t n = 1<<logn;
    seal::EncryptionParameters bgv_params(seal::scheme_type::bgv);
    const uint64_t t = PR;
    bgv_params.set_plain_modulus(t);
    bgv_params.set_poly_modulus_degree(n);
    bgv_params.set_coeff_modulus(seal::CoeffModulus::Create(n, std::vector<int>{54, 54, 55, 55}));

    std::cout << "number of packed elements: " << n << std::endl;

    assert(bgv_params.coeff_modulus()[0].value() != t && 
           bgv_params.coeff_modulus()[1].value() != t && 
           bgv_params.coeff_modulus()[2].value() != t &&
           bgv_params.coeff_modulus()[3].value() != t);
    
    seal::SEALContext bgv_context(bgv_params);
    std::cout << "generate bgv context" << std::endl;

    // const uint64_t rns_size = bgv_params.coeff_modulus().size();

    seal::KeyGenerator kg(bgv_context);
    seal::SecretKey sk = kg.secret_key();
    std::cout << "generate bgv secret key" << std::endl;

    seal::BatchEncoder ecd(bgv_context);
    seal::EncryptorExtended enc(bgv_context, sk);
    seal::Decryptor dec(bgv_context, sk);
    seal::Evaluator eval(bgv_context);
    std::cout << "init encoder, encryptor, decryptor, evaluator" << std::endl;

    // Sample the setup evaluation point.
    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, t-1);
    
    // Each lambda ciphertext needs fresh encryption randomness.

    size_t batch_num = n;          // poly number

    vector<uint64_t> lambda_vec(batch_num);   
    vector<vector<uint64_t>> f_vec(batch_num); 
    vector<uint64_t> mask(n);

    // random λ_i and f_i
    lambda_vec[0] = mod(1);
    lambda_vec[1] = mod(uniform_num(e1));

    for (size_t i = 0; i < batch_num; i++) {
        lambda_vec[i] = mult_mod(lambda_vec[i-1], lambda_vec[1]);

        f_vec[i].resize(n);
        for (size_t j = 0; j < n; j++) {
            f_vec[i][j] = mod(uniform_num(e1));
            mask[j] = mod(uniform_num(e1));
        }
    }

    // --- 1. generate λ_i ciphertext ---
    vector<seal::Ciphertext> lambda_cph_list(batch_num);
    std::stringstream ss;
    
    for (size_t i = 0; i < batch_num; i++) {

        seal::Plaintext lambda_plain;
        seal::Plaintext lambda_plain_decrypted;

        lambda_plain.resize(1);       // method 1
        lambda_plain[0] = lambda_vec[i];

        // 是否encode不影响 correctness，重点是load规范化，encode的话可以所有都是c，也可以第一个c，其他都是0
        // ecd.encode(vector<uint64_t>(n, lambda_vec[i]), lambda_plain);  // method 2
        // ecd.encode(vector<uint64_t>(n, 0), lambda_plain);  // method 3
        // lambda_plain[0] = lambda_vec[i]; // method 1 3 本质上都是对明文空间改变，而不是消息空间，消息空间会直接影响明文空间

        static_cast<seal::Encryptor &>(enc).encrypt_symmetric(lambda_plain, lambda_cph_list[i]);

        ss.str("");
        lambda_cph_list[i].save(ss);
        lambda_cph_list[i].load(bgv_context, ss);

    }


    // --- 2. mul + add ---
    // seal::Plaintext f_plain;
    // seal::Ciphertext acc;
    // bool acc_initialized = false;


    // auto d_start = Clock::now();
    
    // for (size_t i = 0; i < batch_num; i++) {
    //     ecd.encode(f_vec[i], f_plain);

    //     seal::Ciphertext temp;
    //     eval.multiply_plain(lambda_cph_list[i], f_plain, temp);

    //     if (!acc_initialized) {
    //         acc = temp;
    //         acc_initialized = true;
    //     } else {
    //         eval.add_inplace(acc, temp);
    //     }
    // }

    // --- 2. parallel mul + serial reduce ---

    seal::Plaintext f_plain;
    vector<seal::Ciphertext> temp_list(batch_num);  

    // ---- parallel multiply_plain ----

    auto start1 = Clock::now();
    transpose(f_vec);
    auto end1 = Clock::now();
    std::cout << "transpose: "
        << std::chrono::duration<double>(end1 - start1).count()
        << " s\n";


    auto d_start = Clock::now();

    // thread worker
    auto worker = [&](size_t start, size_t end) {
        for (size_t i = start; i < end; i++) {
            seal::Plaintext f_plain;
            ecd.encode(f_vec[i], f_plain);

            eval.multiply_plain(lambda_cph_list[i], f_plain, temp_list[i]);
        }
    };

    // ---- launch threads ----
    unsigned num_threads = std::thread::hardware_concurrency();
    // num_threads = std::min<unsigned>(num_threads, batch_num);
    num_threads = 1;

    vector<std::thread> threads;
    size_t chunk = (batch_num + num_threads - 1) / num_threads;

    for (unsigned t = 0; t < num_threads; t++) {
        size_t start = t * chunk;
        size_t end = std::min(batch_num, start + chunk);
        if (start < end) {
            threads.emplace_back(worker, start, end);
        }
    }

    for (auto &th : threads) th.join();

    // ---- serial add reduction ----
    seal::Ciphertext acc = temp_list[0];
    for (size_t i = 1; i < batch_num; i++) {
        eval.add_inplace(acc, temp_list[i]);
    }

    seal::Plaintext mask_plain;
    ecd.encode(mask, mask_plain);
    eval.sub_plain_inplace(acc, mask_plain);

    auto d_end = Clock::now();
    std::cout << "total SIMD commit time: "
        << std::chrono::duration<double>(d_end - d_start).count()
        << " s\n";

    cout << "acc ciphertext size: ";
    ss.str("");
    acc.save(ss);
    cout << ss.str().size() << " bytes" << endl;

    // ---- decrypt decode ----

    seal::Plaintext acc_plain;
    dec.decrypt(acc, acc_plain);

    vector<uint64_t> acc_decoded;
    ecd.decode(acc_plain, acc_decoded);

    // ---- expect ----

    vector<uint64_t> acc_expected(n, 0);
    for (size_t j = 0; j < n; j++) {
        uint64_t sum = 0;
        for (size_t i = 0; i < batch_num; i++) {
            sum = add_mod(mult_mod(lambda_vec[i], f_vec[i][j]), sum);
        }
        sum = add_mod(sum, t - mask[j]);
        acc_expected[j] = sum;
    }

    // ---- check ----
    cout << "Check first 10 slots:" << endl;
    for (size_t j = 0; j < std::min<size_t>(static_cast<size_t>(n), size_t(10)); j++) {
        cout << "slot[" << j << "]: dec=" << acc_decoded[j]
            << "  expected=" << acc_expected[j] << endl;
    }

}


void testsetupcommit() {
 
    uint64_t logn = 13;      
    uint64_t batch_num = 1 << logn; 

    auto start_set = Clock::now();
    SetupParams params = setup_bgv_parameters(logn, batch_num);
    auto end_set = Clock::now();

    cout << "setup time: " << std::chrono::duration<double>(end_set - start_set).count() << " s\n";
   
    std::vector<std::vector<uint64_t>> f_vec(batch_num);  

    // random f_vec
    std::random_device rd;
    std::default_random_engine e1(rd());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    for (size_t i = 0; i < batch_num; i++) {
        f_vec[i].resize(params.slots);
        for (size_t j = 0; j < params.slots; j++) {
            f_vec[i][j] = mod(uniform_num(e1));
        }
    }

    auto start_com = Clock::now();
    commit_polynomial(params, f_vec);
    auto end_com = Clock::now();

    cout << "commit time: " << std::chrono::duration<double>(end_com - start_com).count() << " s\n";
}


int main(int argc, char **argv) {

    // test_simd_commit();
    testsetupcommit();
    return 0;
}
