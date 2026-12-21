#pragma once

#include <chrono>
#include <random>
#include <iostream>
#include "vole/utility.h"
#include "seal/util/ntt.h"
#include "batch-zk/polynomial_operation.h"
#include "wasp/legacy/wasp_s/wasp_s_piop.h"
#include "wasp/ntt_opera.h"

using namespace std;
using namespace NTL;

using Clock = std::chrono::high_resolution_clock;

void test_seal_ntt()
{

    std::cout << "============= TEST START =============\n";

    uint64_t log_slots = 13;
    uint64_t slots = 1 << log_slots;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    seal::util::Pointer<seal::util::NTTTables> ntt_table_ptr;
    seal::util::CreateNTTTables(log_slots, std::vector<seal::Modulus>{seal::Modulus(PR)}, ntt_table_ptr, seal::MemoryPoolHandle::Global());
    auto end_setup = Clock::now();
    std::cout << "create NTT table time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";

    std::cout << "Setup complete." << std::endl;

    std::vector<uint64_t> f_vec(slots);
    std::vector<uint64_t> g_vec(slots);
    std::vector<uint64_t> h_vec(slots);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    for (size_t i = 0; i < slots; i++)
    {
        f_vec[i] = mod(uniform_num(e1));
        g_vec[i] = mod(uniform_num(e1));
        // f_vec[i] = 1;
        // g_vec[i] = 1;
    }

    // f*g = h without NTT
    // for (size_t j = 0; j < f_vec.size(); ++j) {
    //     if (f_vec[j] != mod(0)) {  // skip 0
    //         for (size_t k = 0; k < g_vec.size(); ++k) {
    //             h_coeffs[j + k] = add_mod(h_coeffs[j + k], mult_mod(f_vec[j], g_vec[k]));
    //         }
    //     }
    // }

    // 朴素实现：模 x^n - 1 的乘法（循环卷积）
    // std::vector<uint64_t> h_coeffs(slots, 0);

    // for (size_t j = 0; j < slots; ++j)
    // {
    //     if (f_vec[j] != 0)
    //     {
    //         for (size_t k = 0; k < slots; ++k)
    //         {
    //             size_t idx = (j + k) % slots; // 关键：模 slots
    //             h_coeffs[idx] = add_mod(h_coeffs[idx],
    //                                     mult_mod(f_vec[j], g_vec[k]));
    //         }
    //     }
    // }

    // 朴素实现：模 x^n + 1 的乘法（负循环卷积）
    size_t n = slots;
    std::vector<uint64_t> h_coeffs(n, 0);
    for (size_t j = 0; j < n; ++j) {
        if (f_vec[j] == 0) continue;
        for (size_t k = 0; k < n; ++k) {
            if (g_vec[k] == 0) continue;
            size_t s = j + k;
            uint64_t prod = mult_mod(f_vec[j], g_vec[k]);
            if (s < n) {
                // 直接加到 x^s
                h_coeffs[s] = add_mod(h_coeffs[s], prod);
            } else {
                // 折回到 x^{s-n}，并取负号
                size_t idx = s - n;
                uint64_t neg = (prod == 0) ? 0 : (PR - prod);
                h_coeffs[idx] = add_mod(h_coeffs[idx], neg);
            }
        }
    }

    // // f*g = h NTT
    // seal::util::ntt_cyclic_harvey(f_vec.data(), *ntt_table_ptr);
    // seal::util::ntt_cyclic_harvey(g_vec.data(), *ntt_table_ptr);

    seal::util::ntt_negacyclic_harvey(f_vec.data(), *ntt_table_ptr);
    seal::util::ntt_negacyclic_harvey(g_vec.data(), *ntt_table_ptr);

    for (size_t j = 0; j < slots; ++j)
    {
        h_vec[j] = mult_mod(f_vec[j], g_vec[j]);
    }
    auto start_intt = Clock::now();
    seal::util::inverse_ntt_negacyclic_harvey(h_vec.data(), *ntt_table_ptr);
    auto end_intt = Clock::now();
    std::cout << "inverse NTT time: "
              << std::chrono::duration<double>(end_intt - start_intt).count()
              << " s\n";

    bool correct = true;
    for (size_t i = 0; i < slots; ++i)
    {
        if (h_coeffs[i] != h_vec[i])
        {
            std::cout << "Mismatch at " << i << ": " << h_coeffs[i] << " vs " << h_vec[i] << "\n";
            correct = false;
            break;
        }
    }
    std::cout << "NTT multiplication is " << (correct ? "CORRECT" : "WRONG") << "\n";
}

// ----------- NTL 测试函数 -----------
void test_ntl_mult()
{
    uint64_t degree = 1 << 13;                // 4096 次多项式
    ZZ p = (ZZ(1) << 59) - (ZZ(1) << 28) + 1; // 质数模数
    uint64_t mod_p = conv<uint64_t>(p);
    ZZ_p::init(p);

    cout << "Setup complete: degree = " << degree << ", p = " << mod_p << endl;

    // ====== 生成随机多项式 ======
    ZZ_pX f, g;
    f.SetMaxLength(degree);
    g.SetMaxLength(degree);

    random_device rd;
    mt19937_64 gen(rd());
    uniform_int_distribution<uint64_t> dis(0, mod_p - 1);

    vector<uint64_t> f_vec(degree), g_vec(degree);
    for (size_t i = 0; i < degree; i++)
    {
        uint64_t fv = dis(gen);
        uint64_t gv = dis(gen);
        f_vec[i] = fv;
        g_vec[i] = gv;
        SetCoeff(f, i, conv<ZZ_p>(fv));
        SetCoeff(g, i, conv<ZZ_p>(gv));
    }

    // ====== NTL 朴素乘法 ======
    auto t1 = chrono::high_resolution_clock::now();
    ZZ_pX h_naive;
    PlainMul(h_naive, f, g);
    auto t2 = chrono::high_resolution_clock::now();

    // ====== NTL FFT乘法 ======
    auto t3 = chrono::high_resolution_clock::now();
    ZZ_pX h_fft = f * g; // 使用NTL内部优化
    auto t4 = chrono::high_resolution_clock::now();

    // ====== 手写普通乘法 ======
    vector<uint64_t> h_vec(2 * degree - 1, 0);
    auto t5 = chrono::high_resolution_clock::now();
    for (size_t j = 0; j < degree; j++)
    {
        if (f_vec[j] == 0)
            continue;
        for (size_t k = 0; k < degree; k++)
        {
            h_vec[j + k] = add_mod(h_vec[j + k], mult_mod(f_vec[j], g_vec[k]));
        }
    }
    auto t6 = chrono::high_resolution_clock::now();

    // ====== 验证结果一致 ======
    bool correct1 = true;
    bool correct2 = true;
    for (size_t i = 0; i < 2 * degree - 1; i++)
    {
        uint64_t v_ntl_naive = conv<uint64_t>(rep(h_naive[i]));
        uint64_t v_ntl_fft = conv<uint64_t>(rep(h_fft[i]));
        if (v_ntl_naive != h_vec[i])
            correct1 = false;
        if (v_ntl_fft != h_vec[i])
            correct2 = false;
    }

    // ====== 输出结果 ======
    double t_naive = chrono::duration<double>(t2 - t1).count();
    double t_fft = chrono::duration<double>(t4 - t3).count();
    double t_manual = chrono::duration<double>(t6 - t5).count();

    cout << "NTL 朴素乘法: " << t_naive << " s" << endl;
    cout << "NTL FFT乘法: " << t_fft << " s" << endl;
    cout << "手写双循环乘法: " << t_manual << " s" << endl;

    cout << "NTL naive == 手写? " << (correct1 ? "yes" : "no") << endl;
    cout << "NTL FFT == 手写? " << (correct2 ? "yes" : "bo") << endl;
    cout << "FFT 加速比 (相对朴素): " << t_naive / t_fft << "x" << endl;
    cout << "手写 vs FFT 加速比: " << t_manual / t_fft << "x" << endl;
}

inline uint64_t inv_mod_uint64(uint64_t a, uint64_t mod)
{
    ZZ A = conv<ZZ>(a);
    ZZ P = conv<ZZ>(mod);
    ZZ inv;
    InvMod(inv, A, P);
    return conv<uint64_t>(inv);
}

// 对向量多项式求除法 (f/g)
pair<vector<uint64_t>, vector<uint64_t>> poly_divmod(
    vector<uint64_t> f, const vector<uint64_t> &g, uint64_t mod)
{
    int deg_f = (int)f.size() - 1;
    int deg_g = (int)g.size() - 1;
    vector<uint64_t> q(max(0, deg_f - deg_g + 1), 0);

    uint64_t g_lead_inv = inv_mod_uint64(g[deg_g], mod);

    while (deg_f >= deg_g && f[deg_f] != 0)
    {
        uint64_t coeff = mult_mod(f[deg_f], g_lead_inv);
        int shift = deg_f - deg_g;
        q[shift] = coeff;
        for (int i = 0; i <= deg_g; i++)
        {
            uint64_t prod = mult_mod(coeff, g[i]);
            f[i + shift] = add_mod(f[i + shift], PR - prod);
        }
        while (deg_f >= 0 && f[deg_f] == 0)
            deg_f--;
    }

    f.resize(deg_g);
    return {q, f};
}

void test_ntl_div()
{
    uint64_t degree = 1 << 13; //
    ZZ p = (ZZ(1) << 59) - (ZZ(1) << 28) + 1;
    uint64_t mod_p = conv<uint64_t>(p);
    ZZ_p::init(p);

    cout << "Setup complete: degree = " << degree << ", p = " << mod_p << endl;

    random_device rd;
    mt19937_64 gen(rd());
    uniform_int_distribution<uint64_t> dis(1, mod_p - 1);

    // 四个随机多项式（系数向量）
    vector<uint64_t> f_vec(degree), g_vec(degree), h_vec(degree), z_vec(degree / 2);

    for (size_t i = 0; i < degree; i++)
    {
        f_vec[i] = dis(gen);
        g_vec[i] = dis(gen);
        h_vec[i] = dis(gen);
        if (i < z_vec.size())
            z_vec[i] = dis(gen);
    }
    // 保证 z(x) 可除：首项非 0
    if (z_vec.back() == 0)
        z_vec.back() = 1;

    // 转换成 NTL 多项式
    ZZ_pX f, g, h, z;
    for (size_t i = 0; i < degree; i++)
    {
        SetCoeff(f, i, conv<ZZ_p>(f_vec[i]));
        SetCoeff(g, i, conv<ZZ_p>(g_vec[i]));
        SetCoeff(h, i, conv<ZZ_p>(h_vec[i]));
        if (i < z_vec.size())
            SetCoeff(z, i, conv<ZZ_p>(z_vec[i]));
    }

    // --- NTL计算 ---
    auto t1 = chrono::high_resolution_clock::now();

    ZZ_pX fg_ntl = f * g - h;
    ZZ_pX q_ntl, r_ntl;
    DivRem(q_ntl, r_ntl, fg_ntl, z);

    auto t2 = chrono::high_resolution_clock::now();

    // --- 手算版本 ---
    // (f*g - h)
    vector<uint64_t> fg_sub_h(2 * degree - 1, 0);
    for (size_t i = 0; i < degree; i++)
    {
        for (size_t j = 0; j < degree; j++)
        {
            fg_sub_h[i + j] = add_mod(fg_sub_h[i + j],
                                      mult_mod(f_vec[i], g_vec[j]));
        }
    }
    // 减去 h(x)
    for (size_t i = 0; i < degree && i < fg_sub_h.size(); i++)
        fg_sub_h[i] = add_mod(fg_sub_h[i], PR - h_vec[i]);

    auto t3 = chrono::high_resolution_clock::now();
    auto [q_manual, r_manual] = poly_divmod(fg_sub_h, z_vec, mod_p);
    auto t4 = chrono::high_resolution_clock::now();

    // --- 验证 ---
    bool correct = true;
    for (long i = 0; i <= deg(q_ntl); i++)
    {
        uint64_t a = conv<uint64_t>(rep(q_ntl[i]));
        uint64_t b = (i < q_manual.size()) ? q_manual[i] : 0;
        if (a != b)
        {
            correct = false;
            break;
        }
    }

    double t_ntl = chrono::duration<double>(t2 - t1).count();
    double t_manual = chrono::duration<double>(t4 - t3).count();

    cout << "NTL 计算时间: " << t_ntl << " s" << endl;
    cout << "手写版本时间: " << t_manual << " s" << endl;
    cout << "结果验证: " << (correct ? "一致" : "不一致") << endl;
    cout << "加速比 (手写/NTL): " << t_manual / t_ntl << "x" << endl;

    uint64_t r = dis(gen);
    uint64_t fr = eval_poly(f_vec, r);
    uint64_t gr = eval_poly(g_vec, r);
    uint64_t hr = eval_poly(h_vec, r);
    uint64_t zr = eval_poly(z_vec, r);
    uint64_t qr = eval_poly(q_manual, r);
    uint64_t rr = eval_poly(r_manual, r);
    if (add_mod(mult_mod(fr, gr), mod_p - hr) != add_mod(mult_mod(zr, qr), rr))
    {
        cout << "错误：" << endl;
        cout << "f(r) = " << fr << endl;
        cout << "g(r) = " << gr << endl;
        cout << "h(r) = " << hr << endl;
        cout << "z(r) = " << zr << endl;
        cout << "q(r) = " << qr << endl;
        cout << "r(r) = " << rr << endl;
    }
}

// our ntt hand-written (using)

void test_compare_my_ntt_and_seal_negantt()
{
    std::cout << "============= TEST START =============\n";

    uint64_t log_slots = 13;
    uint64_t slots = 1ULL << log_slots;


    NTTContext ctx;
    init_ntt_context(ctx, slots, get_ntt_root(PR, slots));

    // -----------------------------
    // 1. Setup SEAL NTT
    // -----------------------------
    auto start_setup = Clock::now();
    seal::util::Pointer<seal::util::NTTTables> ntt_table_ptr;
    seal::util::CreateNTTTables(
        log_slots,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_table_ptr,
        seal::MemoryPoolHandle::Global());
    auto end_setup = Clock::now();

    std::cout << "create SEAL NTT table time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";

    std::cout << "Setup complete." << std::endl;

    // -----------------------------
    // 2. Random input
    // -----------------------------
    std::vector<uint64_t> f_vec(slots);
    std::vector<uint64_t> g_vec(slots);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    for (size_t i = 0; i < slots; i++)
    {
        f_vec[i] = mod(uniform_num(e1));
        g_vec[i] = mod(uniform_num(e1));
    }

    // =========================================================
    // Part A. 朴素循环卷积 vs 普通 NTT
    // ring: mod (x^n - 1)
    // =========================================================
    std::vector<uint64_t> h_cyclic_naive(slots, 0);
    std::vector<uint64_t> h_my_ntt(slots, 0);

    auto start_naive_cyclic = Clock::now();
    for (size_t j = 0; j < slots; ++j)
    {
        if (f_vec[j] == 0) continue;
        for (size_t k = 0; k < slots; ++k)
        {
            if (g_vec[k] == 0) continue;
            size_t idx = (j + k) % slots;
            h_cyclic_naive[idx] = add_mod(
                h_cyclic_naive[idx],
                mult_mod(f_vec[j], g_vec[k]));
        }
    }
    auto end_naive_cyclic = Clock::now();

    std::vector<uint64_t> f_my = f_vec;
    std::vector<uint64_t> g_my = g_vec;

    auto start_my_ntt = Clock::now();

    // 普通 NTT：对应 x^n - 1
    ntt(f_my.data(), ctx);
    ntt(g_my.data(), ctx);

    for (size_t i = 0; i < slots; ++i)
    {
        h_my_ntt[i] = mult_mod(f_my[i], g_my[i]);
    }

    intt(h_my_ntt.data(), ctx);

    auto end_my_ntt = Clock::now();

    bool my_correct = true;
    for (size_t i = 0; i < slots; ++i)
    {
        if (h_cyclic_naive[i] != h_my_ntt[i])
        {
            std::cout << "[My NTT] Mismatch at " << i
                      << ": " << h_cyclic_naive[i]
                      << " vs " << h_my_ntt[i] << "\n";
            my_correct = false;
            break;
        }
    }

    std::cout << "naive cyclic multiplication time: "
              << std::chrono::duration<double>(end_naive_cyclic - start_naive_cyclic).count()
              << " s\n";

    std::cout << "my normal NTT multiplication time: "
              << std::chrono::duration<double>(end_my_ntt - start_my_ntt).count()
              << " s\n";

    std::cout << "My normal NTT multiplication is "
              << (my_correct ? "CORRECT" : "WRONG") << "\n";

    // =========================================================
    // Part B. 朴素负循环卷积 vs SEAL negacyclic NTT
    // ring: mod (x^n + 1)
    // =========================================================
    std::vector<uint64_t> h_negacyclic_naive(slots, 0);
    std::vector<uint64_t> h_seal(slots, 0);

    auto start_naive_negacyclic = Clock::now();
    for (size_t j = 0; j < slots; ++j)
    {
        if (f_vec[j] == 0) continue;
        for (size_t k = 0; k < slots; ++k)
        {
            if (g_vec[k] == 0) continue;

            size_t s = j + k;
            uint64_t prod = mult_mod(f_vec[j], g_vec[k]);

            if (s < slots)
            {
                h_negacyclic_naive[s] = add_mod(h_negacyclic_naive[s], prod);
            }
            else
            {
                size_t idx = s - slots;
                uint64_t neg = (prod == 0 ? 0 : PR - prod);
                h_negacyclic_naive[idx] = add_mod(h_negacyclic_naive[idx], neg);
            }
        }
    }
    auto end_naive_negacyclic = Clock::now();

    std::vector<uint64_t> f_seal = f_vec;
    std::vector<uint64_t> g_seal = g_vec;

    auto start_seal_ntt = Clock::now();

    seal::util::ntt_negacyclic_harvey(f_seal.data(), *ntt_table_ptr);
    seal::util::ntt_negacyclic_harvey(g_seal.data(), *ntt_table_ptr);

    for (size_t i = 0; i < slots; ++i)
    {
        h_seal[i] = mult_mod(f_seal[i], g_seal[i]);
    }

    seal::util::inverse_ntt_negacyclic_harvey(h_seal.data(), *ntt_table_ptr);

    auto end_seal_ntt = Clock::now();

    bool seal_correct = true;
    for (size_t i = 0; i < slots; ++i)
    {
        if (h_negacyclic_naive[i] != h_seal[i])
        {
            std::cout << "[SEAL NegaNTT] Mismatch at " << i
                      << ": " << h_negacyclic_naive[i]
                      << " vs " << h_seal[i] << "\n";
            seal_correct = false;
            break;
        }
    }

    std::cout << "naive negacyclic multiplication time: "
              << std::chrono::duration<double>(end_naive_negacyclic - start_naive_negacyclic).count()
              << " s\n";

    std::cout << "SEAL negacyclic NTT multiplication time: "
              << std::chrono::duration<double>(end_seal_ntt - start_seal_ntt).count()
              << " s\n";

    std::cout << "SEAL negacyclic NTT multiplication is "
              << (seal_correct ? "CORRECT" : "WRONG") << "\n";

    // =========================================================
    // Summary
    // =========================================================
    double t_my = std::chrono::duration<double>(end_my_ntt - start_my_ntt).count();
    double t_seal = std::chrono::duration<double>(end_seal_ntt - start_seal_ntt).count();

    std::cout << "\n============= SUMMARY =============\n";
    std::cout << "My normal NTT   (x^n - 1) time: " << t_my << " s\n";
    std::cout << "SEAL nega NTT   (x^n + 1) time: " << t_seal << " s\n";

    if (t_my < t_seal)
    {
        std::cout << "My normal NTT is faster by "
                  << (t_seal / t_my) << "x (roughly)\n";
    }
    else
    {
        std::cout << "SEAL nega NTT is faster by "
                  << (t_my / t_seal) << "x (roughly)\n";
    }
}

void test_compare_my_ntt_with_ntl()
{
    uint64_t degree = 1 << 13;
    ZZ p = (ZZ(1) << 59) - (ZZ(1) << 28) + 1;
    uint64_t mod_p = conv<uint64_t>(p);
    ZZ_p::init(p);

    NTTContext ctx;
    init_ntt_context(ctx, degree, get_ntt_root(PR, degree));

    cout << "============= MY NTT vs NTL =============" << endl;
    cout << "degree = " << degree << ", p = " << mod_p << endl;

    // -----------------------------
    // 1. random input
    // -----------------------------
    vector<uint64_t> f_vec(degree), g_vec(degree);
    ZZ_pX f_ntl, g_ntl;
    f_ntl.SetMaxLength(degree);
    g_ntl.SetMaxLength(degree);

    random_device rd;
    mt19937_64 gen(rd());
    uniform_int_distribution<uint64_t> dis(0, mod_p - 1);

    for (size_t i = 0; i < degree; i++)
    {
        uint64_t fv = mod(dis(gen));
        uint64_t gv = mod(dis(gen));
        f_vec[i] = fv;
        g_vec[i] = gv;
        SetCoeff(f_ntl, i, conv<ZZ_p>(fv));
        SetCoeff(g_ntl, i, conv<ZZ_p>(gv));
    }

    // -----------------------------
    // 2. My NTT: mod (x^n - 1)
    // -----------------------------
    vector<uint64_t> f_my = f_vec;
    vector<uint64_t> g_my = g_vec;
    vector<uint64_t> h_my(degree, 0);

    auto t1 = chrono::high_resolution_clock::now();

    ntt(f_my.data(), ctx);
    ntt(g_my.data(), ctx);

    for (size_t i = 0; i < degree; i++)
    {
        h_my[i] = mult_mod(f_my[i], g_my[i]);
    }

    intt(h_my.data(), ctx);

    auto t2 = chrono::high_resolution_clock::now();

    // -----------------------------
    // 3. NTL multiply + fold to mod (x^n - 1)
    // -----------------------------
    ZZ_pX h_full;
    vector<uint64_t> h_ntl(degree, 0);

    auto t3 = chrono::high_resolution_clock::now();

    h_full = f_ntl * g_ntl;
    auto t4 = chrono::high_resolution_clock::now();

    long d = deg(h_full);
    for (long i = 0; i <= d; i++)
    {
        uint64_t c = conv<uint64_t>(rep(coeff(h_full, i)));
        size_t idx = static_cast<size_t>(i) % degree;
        h_ntl[idx] = add_mod(h_ntl[idx], c);
    }

    // auto t4 = chrono::high_resolution_clock::now();

    // -----------------------------
    // 4. check
    // -----------------------------
    bool correct = true;
    for (size_t i = 0; i < degree; i++)
    {
        if (h_my[i] != h_ntl[i])
        {
            cout << "Mismatch at " << i
                 << ": my = " << h_my[i]
                 << ", ntl = " << h_ntl[i] << endl;
            correct = false;
            break;
        }
    }

    double t_my = chrono::duration<double>(t2 - t1).count();
    double t_ntl = chrono::duration<double>(t4 - t3).count();

    cout << "my NTT multiply + intt time: " << t_my << " s" << endl;
    cout << "NTL multiply( no fold time):    " << t_ntl << " s" << endl;
    cout << "result match? " << (correct ? "yes" : "no") << endl;

    if (t_my < t_ntl)
        cout << "My NTT is faster by " << (t_ntl / t_my) << "x" << endl;
    else
        cout << "NTL is faster by " << (t_my / t_ntl) << "x" << endl;
}

int main()
{
    // test_ntl_mult();
    // test_ntl_div();
    // test_ntt_seal();
    // test_main(1 << 13); // ours using NTT
    for (int i = 0; i < 10; i++) {
        cout << "==================== Run " << (i + 1) << " ====================" << endl;
        test_compare_my_ntt_and_seal_negantt();
        test_compare_my_ntt_with_ntl();
    }
    return 0;
}
