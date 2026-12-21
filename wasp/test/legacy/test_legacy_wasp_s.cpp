#pragma once

#include <chrono>
#include <random>
#include <iostream>
#include <sstream>

#include "vole/utility.h"
#include "seal/util/ntt.h"
#include "batch-zk/polynomial_operation.h"
#include "wasp/legacy/wasp_s/wasp_s.h"

using namespace std;

using Clock = std::chrono::high_resolution_clock;

void test_zk(uint64_t poly_deg, uint64_t log_poly_num) {
    std::cout << "============= TEST batch_mult_check + PCS =============\n";
    uint64_t N = 1ULL << poly_deg;
    // 批量大小：多项式条数
    size_t poly_num = 1ULL << log_poly_num; // 这里设为 8192，可根据内存改
    // 输入容器
    std::vector<std::vector<uint64_t>> f_coeffs(poly_num);
    std::vector<std::vector<uint64_t>> g_coeffs(poly_num);
    std::vector<std::vector<uint64_t>> h_coeffs(poly_num);
    std::vector<uint64_t> beta(poly_num);
    // NTT table for ring multiplication R = F_p[X]/(X^N+1)
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::CreateNTTTables(
        poly_deg,
        std::vector<seal::Modulus>{ seal::Modulus(PR) },
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global()
    );
    std::cout << "Ring NTT tables (negacyclic) created for test.\n";
    // 随机生成 f_k, g_k，并用 ring NTT 计算 h_k = f_k*g_k mod (X^N+1)
    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    for (size_t k = 0; k < poly_num; ++k) {
        f_coeffs[k].assign(N, 0);
        g_coeffs[k].assign(N, 0);
        h_coeffs[k].assign(N, 0);
        // 随机 f, g
        for (size_t i = 0; i < N; ++i) {
            f_coeffs[k][i] = mod(uniform_num(eng));
            g_coeffs[k][i] = mod(uniform_num(eng));
        }
        // ring NTT 做 h_k = f_k*g_k mod (X^N+1)
        std::vector<uint64_t> f_ntt = f_coeffs[k];
        std::vector<uint64_t> g_ntt = g_coeffs[k];
        seal::util::ntt_negacyclic_harvey(f_ntt.data(), *ntt_ring_ptr);
        seal::util::ntt_negacyclic_harvey(g_ntt.data(), *ntt_ring_ptr);
        for (size_t i = 0; i < N; ++i) {
            h_coeffs[k][i] = mult_mod(f_ntt[i], g_ntt[i]);
        }
        seal::util::inverse_ntt_negacyclic_harvey(h_coeffs[k].data(), *ntt_ring_ptr);
        // 随机 beta_k
        beta[k] = mod(uniform_num(eng));
    }
    // -----------------------------
    // Setup PCS
    // -----------------------------
    auto start_setup = Clock::now();
    // 第二个参数是 “多项式个数上界”，我们这里有 f/g/h：3*poly_num，加上 q：1 条，
    // 可以给一个 >= 3*poly_num+1 的值，这里简单给 4*poly_num。
    auto pp_vp = setup(poly_deg, poly_num);
    auto end_setup = Clock::now();
    ProverParams   &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;
    std::cout << "PCS setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    // -----------------------------
    // Prover: mult + PCS
    // -----------------------------
    auto start_prover = Clock::now();
    // 注意：这里直接把我们在 test 里生成的 f,g,h,beta 传给 mult_pcs_prover
    MultPCSProof proof = mult_pcs_prover(pp, eng, f_coeffs, g_coeffs, h_coeffs, beta);
    auto end_prover = Clock::now();
    std::cout << "Prover time (mult+PCS): "
              << std::chrono::duration<double>(end_prover - start_prover).count()
              << " s\n";

    
    std::stringstream ss;

    // 1. 所有 commitments 的总大小
    size_t commitments_total_size = 0;
    for (const auto &ct : proof.commit_res.commitments) {
        ss.str("");
        ss.clear();              // 清掉标志位，防止 EOF
        ct.save(ss);
        commitments_total_size += ss.str().size();
    }
    std::cout << "commitments total size = "
            << commitments_total_size << " bytes" << std::endl;

    // 2. quotient 大小
    ss.str("");
    ss.clear();
    proof.open_res.quotient.save(ss);
    size_t quotient_size = ss.str().size();
    std::cout << "quotient size = " << quotient_size << " bytes" << std::endl;

    // 3. macp_zero 大小
    ss.str("");
    ss.clear();
    proof.open_res.macp_zero.save(ss); 
    size_t macp_zero_size = ss.str().size();
    std::cout << "macp_zero size = " << macp_zero_size << " bytes" << std::endl;

    // 4. 三部分密文总大小
    size_t total_cipher_size =
        commitments_total_size + quotient_size + macp_zero_size;
    std::cout << "total ciphertext size = "
            << total_cipher_size << " bytes" << std::endl;

    // -----------------------------
    // Verifier: PCS + Mult relation check
    // -----------------------------
    auto start_verifier = Clock::now();
    bool ok = mult_pcs_verifier(vp, proof);
    auto end_verifier = Clock::now();
    std::cout << "Verifier time (mult+PCS): "
              << std::chrono::duration<double>(end_verifier - start_verifier).count()
              << " s\n";
    std::cout << "Overall result: " << (ok ? "OK" : "FAIL") << std::endl;
    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;
    std::cout << "============= TEST END batch_mult_check + PCS =============\n";
}


int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: pcs_test_single poly_deg log_poly_num\n";
        return 1;
    }
    uint64_t poly_deg    = std::stoull(argv[1]);
    uint64_t log_poly_num = std::stoull(argv[2]);
    test_zk(poly_deg, log_poly_num);
    return 0;
}
