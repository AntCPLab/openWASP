#pragma once

#include <chrono>
#include <random>
#include <iostream>
#include "vole/utility.h"
#include "seal/util/ntt.h"
#include "batch-zk/polynomial_operation.h"
#include "wasp/legacy/wasp_s/wasp_s_piop.h"

using namespace std;
using namespace NTL;

using Clock = std::chrono::high_resolution_clock;


void test_simd_piop()
{
    std::cout << "============= TEST batch_mult_check_fast (sum beta_k*(f_k*g_k - h_k) = q*z) =============\n";

    uint64_t poly_deg = 13;
    uint64_t N = 1ULL << poly_deg;

    // 批量大小
    size_t batch_size = 1 << 13; // 可以改大一点

    // 输入容器
    std::vector<std::vector<uint64_t>> f_coeffs(batch_size);
    std::vector<std::vector<uint64_t>> g_coeffs(batch_size);
    std::vector<std::vector<uint64_t>> h_coeffs(batch_size);
    std::vector<uint64_t> beta(batch_size);
    std::vector<uint64_t> q_coeffs; // 输出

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

    for (size_t k = 0; k < batch_size; ++k) {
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

    // 调用批量检查函数
    batch_mult_check_fast(
        poly_deg,
        f_coeffs,
        g_coeffs,
        h_coeffs,
        beta,
        q_coeffs
    );

    // q_coeffs 已经在 batch_mult_check_fast 内部通过随机点评证过
    std::cout << "q degree = " << (q_coeffs.size() ? q_coeffs.size() - 1 : 0) << "\n";
}


void test_batch_mult_check(uint64_t poly_deg, uint64_t poly_num) {
    // uint64_t poly_deg = 13;  
    size_t slots = 1 << poly_deg; // 每个多项式最大长度
    size_t batch_size = 1 << poly_num; // polys number

    std::cout << "polynomials degree: " << slots << ", polynomials number: " << batch_size << std::endl;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();

    auto pp_vp = setup(poly_deg, batch_size);
    
    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    ZZ p;      
    p = conv<ZZ>(pp.t); 
    ZZ_p::init(p); 

    auto end_setup = Clock::now();
    std::cout << "setup time: "
        << std::chrono::duration<double>(end_setup - start_setup).count()
        << " s\n";

    std::cout << "SIMD test setup complete." << std::endl;

    // -----------------------------
    // 2. Random input
    // -----------------------------

    std::vector<std::vector<uint64_t>> f_vec(batch_size, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> g_vec(batch_size, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> h_vec(batch_size, std::vector<uint64_t>(slots));
    std::vector<uint64_t> z_vec(slots + 1);
    std::vector<uint64_t> beta(batch_size);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    // 随机 f,g,h
    for (size_t b = 0; b < batch_size; ++b) {
        for (size_t i = 0; i < slots; i++) {
            f_vec[b][i] = mod(uniform_num(e1));
            g_vec[b][i] = mod(uniform_num(e1));
        }
        beta[b] = mod(uniform_num(e1));
    }

    // 构造 zx = x^slots - 1
    ZZ_pX zx;
    SetCoeff(zx, slots, conv<ZZ_p>(1));
    SetCoeff(zx, 0, -conv<ZZ_p>(1));
    std::cout << "deg(zx) = " << deg(zx) << std::endl;

    for (size_t i = 0; i <= (size_t)deg(zx); i++) {
        z_vec[i] = conv<uint64_t>(zx[i]);
    }

    // hx

    for (size_t idx = 0; idx < batch_size; ++idx) {
        const auto &f_i = f_vec[idx];
        const auto &g_i = g_vec[idx];
        size_t num_polys = f_i.size();

        ZZ_pX f, g, h;
        // construct NTL f, g
        for (size_t i = 0; i < num_polys; i++) {
            if (i < f_i.size())
                SetCoeff(f, i, conv<ZZ_p>(f_i[i]));
            else
                SetCoeff(f, i, ZZ_p::zero());
            if (i < g_i.size())
                SetCoeff(g, i, conv<ZZ_p>(g_i[i]));
            else
                SetCoeff(g, i, ZZ_p::zero());
        }
        // h = f * g mod vanishing_polys
        h = MulMod(f, g, zx);

        h_vec[idx].assign(deg(h) + 1, 0);
        for (long i = 0; i <= deg(h); i++) {
            h_vec[idx][i] = conv<uint64_t>(h[i]);
        }
    }

    // -----------------------------
    // 3. Prove mult
    // -----------------------------
    // 线性组合成 F,G,H
    auto start_mult_check = Clock::now();

    // 调用 mult_check：计算 q、h
    std::vector<uint64_t> Q_vec(slots);
    batch_mult_check(pp, f_vec, g_vec, h_vec, Q_vec, beta, zx);
    auto end_mult_check = Clock::now();
    std::cout << "mult_check time: "
        << std::chrono::duration<double>(end_mult_check - start_mult_check).count()
        << " s\n";

    // -----------------------------
    // 4. Check mult
    // -----------------------------

    // 随机挑战 ch 来验证 f,g,h,q的关系
    uint64_t ch = mod(uniform_num(e1));

    auto start_verify_multiply = Clock::now();

    uint64_t zr = eval_poly(z_vec, ch);
    uint64_t qr = eval_poly(Q_vec, ch);
    std::vector<uint64_t> lhs(batch_size);

    for (size_t b = 0; b < batch_size; ++b) {

        uint64_t fr = eval_poly(f_vec[b], ch);
        uint64_t gr = eval_poly(g_vec[b], ch);
        uint64_t hr = eval_poly(h_vec[b], ch);

        // 等式：f(r)g(r) - h(r) = z(r)q(r)
        lhs[b] = add_mod(mult_mod(fr, gr), pp.t - hr);
    }

    uint64_t lhsr = mod(0);
    for (size_t b = 0; b < batch_size; ++b) {
        lhsr = add_mod(lhsr, mult_mod(beta[b], lhs[b]));
    }
    
    uint64_t rhsr = mult_mod(zr, qr);

    if (lhsr != rhsr) {
        std::cout << "verification wrong!" << std::endl;
    } else {
        std::cout << "verification correct!" << std::endl;
    }
    
    auto end_verify_multiply = Clock::now();
    std::cout << "verify_multiply time: "
        << std::chrono::duration<double>(end_verify_multiply - start_verify_multiply).count()
        << " s\n";

}


int main() {
    // for (uint64_t poly_deg : {13}) {
    //     for (uint64_t poly_num : {6, 7, 8, 9, 10, 11, 12, 13}) {
    //         test_batch_mult_check(poly_deg, poly_num);
    //     }
    // }
    test_simd_piop();
    return 0;
}
