#pragma once
#include "vole/vole.h"

// 1. t(X) = (X-r1)(X-r2)(X-r3) = X^3 + c2 X^2 + c1 X + c0
struct Cubic {
    uint64_t c0, c1, c2;
};

Cubic make_t_cubic(uint64_t r1, uint64_t r2, uint64_t r3) {
    uint64_t sum_r  = add_mod(add_mod(r1, r2), r3);                         // r1 + r2 + r3
    uint64_t prod12 = mult_mod(r1, r2);
    uint64_t prod13 = mult_mod(r1, r3);
    uint64_t prod23 = mult_mod(r2, r3);
    uint64_t sum_rr = add_mod(add_mod(prod12, prod13), prod23);             // r1r2 + r1r3 + r2r3
    uint64_t prod123 = mult_mod(prod12, r3);                                // r1r2r3

    Cubic t;
    t.c2 = PR - sum_r;             // - (r1 + r2 + r3)
    if (t.c2 == PR) t.c2 = 0;
    t.c1 = sum_rr;                  // r1r2 + r1r3 + r2r3
    t.c0 = PR - prod123;           // - r1r2r3
    if (t.c0 == PR) t.c0 = 0;
    return t;
}

// 2. poly F evaluation at point z using Horner's method, coeffs stored from low to high degree
uint64_t eval_poly(const std::vector<uint64_t>& coeffs, uint64_t z) {
    if (coeffs.empty()) return mod(0);
    uint64_t result = coeffs.back(); 
    for (int i = coeffs.size() - 2; i >= 0; --i) {
        result = add_mod(mult_mod(result, z), coeffs[i]);
    }
    return result;
}

// 3. precompute coefficients of Lagrange basis l_j(X) (quadratic polynomial)
struct Quad {
    uint64_t a, b, c; // aX^2 + bX + c
};

// l_j(X) = ∏_{k!=j} (X - r_k) / (r_j - r_k)
Quad lagrange_basis_quad(uint64_t rj,
                         uint64_t rk1, uint64_t rk2) {
    // (X - rk1)(X - rk2) = X^2 - (rk1+rk2)X + rk1*rk2
    uint64_t sum_rk  = add_mod(rk1, rk2);
    uint64_t prod_rk = mult_mod(rk1, rk2);
    uint64_t a = 1;
    uint64_t b = PR - sum_rk; if (b == PR) b = 0;
    uint64_t c = prod_rk;

    uint64_t denom = mult_mod(add_mod(rj, PR - rk1), add_mod(rj, PR - rk2)); // (rj-rk1)(rj-rk2)
    uint64_t inv_d = inv_mod(denom);

    a = mult_mod(a, inv_d);
    b = mult_mod(b, inv_d);
    c = mult_mod(c, inv_d);

    return Quad{a, b, c};
}

// 4. div monic cubic: t(X) = X^3 + c2 X^2 + c1 X + c0
void div_by_cubic_monic(const std::vector<uint64_t>& F,
                        const Cubic& t,
                        std::vector<uint64_t>& Q) {
    size_t n = F.size();
    if (n <= 3) {
        Q.assign(1, 0);
        return;
    }
    std::vector<uint64_t> R = F;
    size_t degF = n - 1;
    size_t degQ = degF - 3;
    Q.assign(degQ + 1, 0);

    for (int k = (int)degF; k >= 3; --k) {
        uint64_t Rk = R[k];
        if (Rk == 0) continue;
        size_t q_idx = k - 3;
        Q[q_idx] = Rk;

        // R[k] -= Rk;  // the highest term eliminated
        R[k]   = add_mod(R[k],   PR - Rk);
        R[k-1] = add_mod(R[k-1], PR - mult_mod(Rk, t.c2));
        R[k-2] = add_mod(R[k-2], PR - mult_mod(Rk, t.c1));
        R[k-3] = add_mod(R[k-3], PR - mult_mod(Rk, t.c0));
    }
    // R[0..2] are remainder, ignored
}

// 5. q(X) = sum_i (f_i(X) - g_i(X))/t(X)
void open_on_three_points(
    const std::vector<std::vector<uint64_t>>& fx,
    const std::vector<uint64_t>& gammas,   // gamma_i
    uint64_t r1, uint64_t r2, uint64_t r3,
    std::vector<std::vector<uint64_t>>& f_z,
    std::vector<uint64_t>& qx_out
) {
    size_t n = fx.size();
    if (n == 0) {
        qx_out.assign(1, 0);
        return;
    }
    size_t L = fx[0].size();

    // ensure f_i length
    f_z.assign(n, std::vector<uint64_t>(3));

    // 1. t(X)
    Cubic t = make_t_cubic(r1, r2, r3);

    // 2. Lagrange basis
    Quad L1 = lagrange_basis_quad(r1, r2, r3);
    Quad L2 = lagrange_basis_quad(r2, r1, r3);
    Quad L3 = lagrange_basis_quad(r3, r1, r2);

    // 3. H(X) = sum_i gamma_i * (f_i(X) - g_i(X))
    std::vector<uint64_t> H(L, 0);

    for (size_t i = 0; i < n; ++i) {
        const auto& fi = fx[i];
        uint64_t gamma_i = gammas[i];

        // 3.1 f_i(r1), f_i(r2), f_i(r3)
        uint64_t y1 = eval_poly(fi, r1);
        uint64_t y2 = eval_poly(fi, r2);
        uint64_t y3 = eval_poly(fi, r3);

        f_z[i][0] = y1;
        f_z[i][1] = y2;
        f_z[i][2] = y3;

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

        // 3.3 H += gamma_i * f_i(X)
        for (size_t k = 0; k < L; ++k) {
            uint64_t term = mult_mod(gamma_i, fi[k]);
            H[k] = add_mod(H[k], term);
        }

        // 3.4 H -= gamma_i * g_i(X) = gamma_i*(aX^2 + bX + c)
        uint64_t ga = mult_mod(gamma_i, a);
        uint64_t gb = mult_mod(gamma_i, b);
        uint64_t gc = mult_mod(gamma_i, c);

        H[0] = add_mod(H[0], PR - gc);
        if (L > 1) H[1] = add_mod(H[1], PR - gb);
        if (L > 2) H[2] = add_mod(H[2], PR - ga);
    }

    // 4. q(X) = H(X) / t(X)
    std::vector<uint64_t> Q;
    div_by_cubic_monic(H, t, Q); // Q.size() <= L-3
    qx_out = std::move(Q);
}


// random oracle
struct FSCh {
    uint64_t alpha;
    uint64_t beta;
    uint64_t gamma;
    uint64_t delta;
    uint64_t k1;
    uint64_t k2;
    std::vector<uint64_t> epsilon;
    std::vector<uint64_t> z_vec;
    // uint64_t zeta;
};
FSCh random_oracle()
{
    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);
    FSCh ch;
    // coset k1, k2
    // ch.k1  = uniform_num(eng);
    // ch.k2  = uniform_num(eng);
    ch.k1  = 1;
    ch.k2  = 1;
    ch.alpha = uniform_num(eng);
    ch.beta  = uniform_num(eng);
    ch.gamma = uniform_num(eng);
    ch.delta = uniform_num(eng);

    size_t N = 1ULL << 10;
    ch.epsilon.resize(N);
    for (size_t i = 0; i < N; ++i) {
        ch.epsilon[i] = uniform_num(eng);
    }
    ch.z_vec.resize(10);
    for (size_t i = 0; i < 10; ++i) {
        ch.z_vec[i] = uniform_num(eng);
    }
    // ch.epsilon = uniform_num(eng);
    // ch.zeta    = uniform_num(eng);
    return ch;
}