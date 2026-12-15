#include "wasp/wasp_pcs/wasp_pcs_scalar.h"
void test_open_on_three_points() {
    std::cout << "============= TEST open_on_three_points (q = (sum_i gamma_i (f_i - g_i))/t) =============\n";

    size_t poly_deg  = 13;
    size_t poly_len  = (1ULL << poly_deg);
    size_t poly_num  = 1ULL << 13;

    std::cout << "poly degree: " << poly_len - 1
              << ", poly number: " << poly_num << std::endl;

    std::vector<std::vector<uint64_t>> fx(poly_num,
                                          std::vector<uint64_t>(poly_len));

    std::random_device rdev;
    std::mt19937_64 eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    for (size_t i = 0; i < poly_num; ++i) {
        for (size_t k = 0; k < poly_len; ++k) {
            fx[i][k] = uniform_num(eng) % PR;
        }
    }

    // random gamma_i
    std::vector<uint64_t> gammas(poly_num);
    for (size_t i = 0; i < poly_num; ++i) {
        gammas[i] = uniform_num(eng) % PR;
    }

    // random r1, r2, r3
    uint64_t r1 = uniform_num(eng) % PR;
    uint64_t r2 = uniform_num(eng) % PR;
    while (r2 == r1) r2 = uniform_num(eng) % PR;
    uint64_t r3 = uniform_num(eng) % PR;
    while (r3 == r1 || r3 == r2) r3 = uniform_num(eng) % PR;

    std::cout << "r1 = " << r1
              << ", r2 = " << r2
              << ", r3 = " << r3 << std::endl;

    // invoke open_on_three_points, q(X)
    std::vector<uint64_t> qx;
    std::vector<std::vector<uint64_t>> f_z;
    auto start = Clock::now();
    open_on_three_points(fx, gammas, r1, r2, r3, f_z, qx);
    auto end = Clock::now();
    std::cout << "open_on_three_points time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
              << " ms" << std::endl;

    std::cout << "q length = " << qx.size()
              << ", degree = " << (qx.size() ? qx.size() - 1 : 0) << std::endl;

    // t(X) = (X-r1)(X-r2)(X-r3)
    Cubic t = make_t_cubic(r1, r2, r3);
    std::vector<uint64_t> t_coeffs(4);
    t_coeffs[0] = t.c0;
    t_coeffs[1] = t.c1;
    t_coeffs[2] = t.c2;
    t_coeffs[3] = 1; // X^3

    // lhs(x) = (sum_i gamma_i (f_i(x) - g_i(x))) / t(x)
    // rhs(x) = q(x)
    auto eval_gi_at_x = [&](uint64_t x,
                             uint64_t y1, uint64_t y2, uint64_t y3,
                             uint64_t r1, uint64_t r2, uint64_t r3) {
        // Lagrange computation g_i(x)
        uint64_t denom1 = mult_mod(add_mod(r1, PR - r2), add_mod(r1, PR - r3));
        uint64_t denom2 = mult_mod(add_mod(r2, PR - r1), add_mod(r2, PR - r3));
        uint64_t denom3 = mult_mod(add_mod(r3, PR - r1), add_mod(r3, PR - r2));
        uint64_t inv1   = inv_mod(denom1);
        uint64_t inv2   = inv_mod(denom2);
        uint64_t inv3   = inv_mod(denom3);

        auto L_val = [&](uint64_t x,
                         uint64_t rk1, uint64_t rk2,
                         uint64_t invd) {
            // (x-rk1)(x-rk2) / ((rj-rk1)(rj-rk2))
            uint64_t num = mult_mod(add_mod(x, PR - rk1),
                                    add_mod(x, PR - rk2));
            return mult_mod(num, invd);
        };

        uint64_t L1x = L_val(x, r2, r3, inv1);
        uint64_t L2x = L_val(x, r1, r3, inv2);
        uint64_t L3x = L_val(x, r1, r2, inv3);

        uint64_t gx = 0;
        gx = add_mod(gx, mult_mod(y1, L1x));
        gx = add_mod(gx, mult_mod(y2, L2x));
        gx = add_mod(gx, mult_mod(y3, L3x));
        return gx;
    };

    bool ok = true;
    int num_trials = 30;

    for (int trial = 0; trial < num_trials; ++trial) {
        uint64_t x = uniform_num(eng) % PR;
        // avoid t(x)=0
        if (x == r1 || x == r2 || x == r3) {
            --trial;
            continue;
        }

        uint64_t t_x = eval_poly(t_coeffs, x);
        uint64_t t_x_inv = inv_mod(t_x);

        // lhs = (sum_i gamma_i (f_i(x) - g_i(x))) / t(x)
        uint64_t num = 0;
        for (size_t i = 0; i < poly_num; ++i) {
            uint64_t y1 = eval_poly(fx[i], r1);
            uint64_t y2 = eval_poly(fx[i], r2);
            uint64_t y3 = eval_poly(fx[i], r3);

            uint64_t fi_x = eval_poly(fx[i], x);
            uint64_t gi_x = eval_gi_at_x(x, y1, y2, y3, r1, r2, r3);

            uint64_t hi_x = add_mod(fi_x, PR - gi_x);     // f_i(x) - g_i(x)
            uint64_t term = mult_mod(gammas[i], hi_x);    // gamma_i * (f_i(x) - g_i(x))
            num = add_mod(num, term);
        }
        uint64_t lhs = mult_mod(num, t_x_inv);

        uint64_t rhs = eval_poly(qx, x);

        if (lhs != rhs) {
            ok = false;
            std::cout << "Mismatch at trial " << trial
                      << ", x=" << x
                      << ", lhs=" << lhs
                      << ", rhs=" << rhs << std::endl;
            break;
        }
    }

    std::cout << "open_on_three_points test result: "
              << (ok ? "OK" : "FAIL") << std::endl;
    std::cout << "========================================================\n";
}

// test_general_pcs

// void test_general_pcs(uint64_t log_srs_size) {

//     uint64_t srs_size = 1 << log_srs_size;


//     std::cout << "============= TEST START =============\n";
//     std::cout << "polynomials degree: " << srs_size << std::endl;

//     // -----------------------------
//     // 1. Setup
//     // -----------------------------
//     auto start_setup = Clock::now();
//     auto pp_vp = setup(log_srs_size);
//     auto end_setup = Clock::now();

//     ProverParams   &pp = pp_vp.pp;
//     VerifierParams &vp = pp_vp.vp;

//     std::cout << "setup time: "
//               << std::chrono::duration<double>(end_setup - start_setup).count()
//               << " s\n";
//     std::cout << "Setup complete." << std::endl;

//     // -----------------------------
//     // 2. Random input & construct f,g,h
//     // -----------------------------
//     std::vector<uint64_t> f_vec(srs_size);
//     std::vector<uint64_t> g_vec(srs_size);
//     std::vector<uint64_t> h_vec(srs_size);
//     std::vector<uint64_t> gammas(srs_size + 3); // poly number gammas(3)

//     std::random_device r;
//     std::default_random_engine e1(r());
//     std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

//     // 随机 f,g, beta
//     for (size_t b = 0; b < srs_size; ++b) {
//         f_vec[b] = mod(uniform_num(e1));
//         g_vec[b] = mod(uniform_num(e1));
//         h_vec[b] = mod(uniform_num(e1));
//         gammas[b] = mod(uniform_num(e1));
//     }

//     std::cout << "Random polynomials f,g and h constructed.\n";

//     // -----------------------------
//     // 3. PCS Commit (for f, g, h)
//     // -----------------------------
//     seal::Ciphertext commitment_f, commitment_g, commitment_h;
//     uint64_t macp_f, macp_g, macp_h;
//     auto start_commit = Clock::now();
//     commit(pp, f_vec, commitment_f, macp_f);
//     commit(pp, g_vec, commitment_g, macp_g);
//     commit(pp, h_vec, commitment_h, macp_h);
//     auto end_commit = Clock::now();
//     std::cout << "Commit time (f,g,h): "
//               << std::chrono::duration<double>(end_commit - start_commit).count()
//               << " s\n";
    

//     // -----------------------------
//     // 4. Batch Open
//     // -----------------------------
//     seal::Ciphertext macp_zero, proof;
//     uint64_t macp_q;

//     std::vector<uint64_t> z_vec(3);

//     for (size_t i = 0; i < 3; ++i){
//         z_vec[i] = mod(uniform_num(e1));
//     }

//     std::vector<uint64_t> f_z(3);
//     std::vector<uint64_t> g_z(3);
//     std::vector<uint64_t> h_z(3);

//     std::vector<std::vector<uint64_t>> f_z_vec = {f_z, g_z, h_z};

//     auto start_open = Clock::now();

//     batch_open(
//         pp, 
//         {f_vec, g_vec, h_vec}, 
//         z_vec,  
//         gammas,
//         f_z_vec,
//         proof,
//         macp_zero,
//         {macp_f, macp_g, macp_h},
//         macp_q
//     );

//     auto end_open = Clock::now();
//     std::cout << "Open time: "
//               << std::chrono::duration<double>(end_open - start_open).count()
//               << " s\n";
//     std::cout << "Open done." << std::endl;

//     // -----------------------------
//     // 5. PCS Verify 
//     // -----------------------------
//     auto start_verify = Clock::now();

//     bool ok = batch_verify(vp, {commitment_f, commitment_g, commitment_h}, proof,
//                             f_z_vec, z_vec, gammas, macp_zero);

//     auto end_verify = Clock::now();
//     std::cout << "Verify time: "
//               << std::chrono::duration<double>(end_verify - start_verify).count()
//               << " s\n";

//     std::cout << "PCS verification results: " << (ok ? "OK" : "FAIL") << std::endl;

//     std::cout << "pp.counter = " << pp.counter
//               << "  vp.counter = " << vp.counter << std::endl;


//     std::cout << "============= TEST END =============\n";
// }

void test_general_pcs(uint64_t log_srs_size) {

    uint64_t srs_size = 1ULL << log_srs_size;

    std::cout << "============= TEST START =============\n";
    std::cout << "polynomials degree: " << srs_size << std::endl;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    auto pp_vp = setup(log_srs_size);
    auto end_setup = Clock::now();

    ProverParams   &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    std::cout << "Setup complete." << std::endl;

    // -----------------------------
    // 2. Generate random polynomials
    // -----------------------------
    const size_t poly_num = 15;

    // 9 polynomials, each with length srs_size
    std::vector<std::vector<uint64_t>> polys(poly_num, std::vector<uint64_t>(srs_size));

    // gammas: polynomial count + 3
    std::vector<uint64_t> gammas(srs_size + 3);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    // Random polynomial coefficients and gammas
    for (size_t i = 0; i < poly_num; ++i) {
        for (size_t b = 0; b < srs_size; ++b) {
            polys[i][b] = mod(uniform_num(e1));
        }
    }
    for (size_t b = 0; b < srs_size + 3; ++b) {
        gammas[b] = mod(uniform_num(e1));
    }

    std::cout << "Random polynomials constructed.\n";

    // -----------------------------
    // 3. PCS Commit (for 9 polys)
    // -----------------------------
    std::vector<seal::Ciphertext> commitments(poly_num);
    std::vector<uint64_t> macps(poly_num);

    auto start_commit = Clock::now();
    for (size_t i = 0; i < poly_num; ++i) {
        commit(pp, polys[i], commitments[i], macps[i]);
    }
    auto end_commit = Clock::now();

    std::cout << "Commit time : "
              << std::chrono::duration<double>(end_commit - start_commit).count()
              << " s\n";

    // -----------------------------
    // 4. Batch Open
    // -----------------------------
    seal::Ciphertext macp_zero, proof;
    uint64_t macp_q;

    // 9 random evaluation points z_i
    std::vector<uint64_t> z_vec(3);
    for (size_t i = 0; i < 3; ++i) {
        z_vec[i] = mod(uniform_num(e1));
    }

    // f_z_vec[i] = value of i-th polynomial at z_i (or as defined in protocol)
    std::vector<std::vector<uint64_t>> f_z_vec(poly_num);

    auto start_open = Clock::now();

    batch_open(
        pp,
        polys,        // 9 polynomials
        z_vec,        // 3 evaluation points
        gammas,
        f_z_vec,      // output: values of polynomials at their respective points
        proof,
        macp_zero,
        macps,        // 9 MACs
        macp_q
    );


    std::vector<std::vector<uint64_t>> f_z_vec2(1);
    seal::Ciphertext macp_zero2, proof2;
    uint64_t macp_q2;

    batch_open(
        pp,
        {polys[0]},        // 1 polynomial
        z_vec,        // 3 evaluation points
        gammas,
        f_z_vec2,      // output: values of polynomials at their respective points
        proof2,
        macp_zero2,
        {macps[0]},        // 1 MAC
        macp_q2
    );

    auto end_open = Clock::now();
    std::cout << "Open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";
    std::cout << "Open done." << std::endl;

    // -----------------------------
    // 5. PCS Verify 
    // -----------------------------
    auto start_verify = Clock::now();

    bool ok = batch_verify(
        vp,
        commitments,  // 9 commitments
        proof,
        f_z_vec,
        z_vec,
        gammas,
        macp_zero
    );

    bool ok2 = batch_verify(
        vp,
        {commitments[0]},
        proof2,
        f_z_vec2,
        z_vec,
        gammas,
        macp_zero2
    );

    auto end_verify = Clock::now();
    std::cout << "Verify time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";

    std::cout << "PCS verification results: " << (ok ? "OK" : "FAIL") << std::endl;

    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;

    std::cout << "============= TEST END =============\n";
}


int main() {
    // test_open_on_three_points();
    for (int i = 10; i < 27; ++i) {
        test_general_pcs(i);
    }
    return 0;
}
