#pragma once
#include "wasp/wasp_pcs/wasp_pcs_simd.h"

uint64_t homomorphic_inner_product(
    const std::vector<uint64_t>& a, // A 的向量
    const std::vector<uint64_t>& b, // B 的向量
    seal::SEALContext& context,
    seal::EncryptorExtended& encryptor,
    seal::Evaluator& evaluator,
    seal::Decryptor& decryptor,
    const seal::SecretKey& sk        // 新增：secret key
) {
    auto &parms = context.first_context_data()->parms();
    size_t N = parms.poly_modulus_degree();
    uint64_t t = parms.plain_modulus().value();

    size_t n = a.size();
    if (b.size() != n) {
        throw std::invalid_argument("a and b must have the same length");
    }
    // if (2 * n > N) {
    //     throw std::invalid_argument("poly_modulus_degree N must satisfy N >= 2*n");
    // }

    // ========= 1. 构造 P_a(X) = sum a_k X^k =========
    seal::Plaintext Pa;
    Pa.resize(N);
    for (size_t i = 0; i < N; ++i) Pa[i] = 0;
    for (size_t k = 0; k < n; ++k) {
        Pa[k] = a[k] % t; // 直接放在 X^k
    }

    // ========= 2. 构造 P_b(X) = sum (-b_k) X^{N-k} =========
    seal::Plaintext Pb;
    Pb.resize(N);
    for (size_t i = 0; i < N; ++i) Pb[i] = 0;
    Pb[0] = b[0] % t;
    for (size_t k = 1; k < n; ++k) {
        uint64_t bk_mod = b[k] % t;
        uint64_t neg_bk = (bk_mod == 0 ? 0 : t - bk_mod); // -b_k (mod t)
        size_t idx = (N - k) % N; // X^{N-k}
        Pb[idx] = neg_bk;
    }

    // ========= 3. A 加密 Pa，用对称接口 =========
    seal::Ciphertext Ca;
    seal::prng_seed_type public_seed;
    seal::prng_seed_type noise_seed;
    rand_field_element(public_seed.data(), 8);
    rand_field_element(noise_seed.data(), 8);

    encryptor.encrypt_symmetric(
        context,
        sk,
        Pa,
        public_seed,
        noise_seed,
        Ca
    );

    std::stringstream ss;
    ss.str("");
    Ca.save(ss);
    Ca.load(context, ss);

    // ========= 4. B 进行同态乘法 Cc = Ca * Pb =========
    seal::Ciphertext Cc;
    evaluator.multiply_plain(Ca, Pb, Cc);

    // ========= 5. A 解密 Cc 得到内积 =========
    seal::Plaintext Pc;
    decryptor.decrypt(Cc, Pc);

    uint64_t inner = Pc[0] % t; // 常数项
    return inner;
}

uint64_t inner_product_with_current_setup(
    params &prm,
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b
) {
    auto &pp = prm.pp;
    auto &vp = prm.vp;
    return homomorphic_inner_product(
        a, b,
        pp.bgv_context,
        *pp.encryptor_ptr,
        *pp.evaluator_ptr,
        *vp.decryptor_ptr,
        vp.sk                    // 把 sk 传进去
    );
}

inline void test_homomorphic_inner_product() {
    uint64_t poly_deg = 7;
    uint64_t poly_num = 1;
    params prm = setup(poly_deg, poly_num);

    auto &pp = prm.pp;
    uint64_t t = pp.t;
    size_t N = pp.slots;

    size_t n = N; // 保证 2*n <= N
    std::vector<uint64_t> a(n), b(n);

    std::mt19937_64 rng(12346);
    std::uniform_int_distribution<uint64_t> dist(0, t - 1);

    for (size_t i = 0; i < n; ++i) {
        a[i] = dist(rng);
        b[i] = dist(rng);
    }

    // 明文内积
    uint64_t ip_plain = 0;
    for (size_t i = 0; i < n; ++i) {
        __uint128_t tmp = (__uint128_t)a[i] * (__uint128_t)b[i] + ip_plain;
        ip_plain = (uint64_t)(tmp % t);
    }

    // 同态内积
    uint64_t ip_he = inner_product_with_current_setup(prm, a, b);

    std::cout << "[InnerProductTest] t=" << t 
              << " N=" << N 
              << " n=" << n 
              << " ip_plain=" << ip_plain 
              << " ip_he=" << ip_he << std::endl;

    if (ip_plain != ip_he) {
        std::cerr << "ERROR: inner products do not match!" << std::endl;
    } else {
        std::cout << "Inner product test passed." << std::endl;
    }
}


int main() {
    test_homomorphic_inner_product();
    return 0;
}
