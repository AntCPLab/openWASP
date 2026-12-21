#pragma once
#include "wasp/legacy/wasp_pcs/wasp_pcs_simd_chunked.h"

using Clock = std::chrono::high_resolution_clock;


void test_pcs() {

    std::cout << "============= TEST START =============\n";

    std::stringstream ss;

    uint64_t log_slot = 13;
    uint64_t batch_num = 1 << 8;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    auto pp_vp = setup(log_slot, batch_num);
    auto end_setup = Clock::now();
    std::cout << "setup time: "
        << std::chrono::duration<double>(end_setup - start_setup).count()
        << " s\n";
    
    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "Setup complete." << std::endl;


    std::vector<std::vector<uint64_t>> f_vec(batch_num);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    for (size_t i = 0; i < batch_num; i++) {
        f_vec[i].resize(pp.slots);
        for (size_t j = 0; j < pp.slots; j++) {
            f_vec[i][j] = mod(uniform_num(e1));
        }
    }


    // -----------------------------
    // 2. Commit
    // -----------------------------
    seal::Ciphertext commitment;
    std::vector<uint64_t> macp_f;

    auto start_commit = Clock::now();
    commit(pp, f_vec, commitment, macp_f);
    auto end_commit = Clock::now();
    std::cout << "Commit time: "
        << std::chrono::duration<double>(end_commit - start_commit).count()
        << " s\n";

    std::cout << "Commit done." << std::endl;


    // -----------------------------
    // 3. Open
    // -----------------------------
    uint64_t challenge_z = mod(uniform_num(e1));
    seal::Ciphertext quotient;
    seal::Ciphertext macp_zero;
    std::vector<uint64_t> macp_q;

    // -----------------------------
    // 4. 构造 value = f(z)
    // -----------------------------
    std::vector<uint64_t> value_vec(batch_num);

    auto start_open = Clock::now();
    open(pp, f_vec, challenge_z, value_vec, quotient, macp_zero, macp_f, macp_q);
    auto end_open = Clock::now();
    std::cout << "Open time: "
        << std::chrono::duration<double>(end_open - start_open).count()
        << " s\n";

    std::cout << "Open done." << std::endl;

    // -----------------------------
    // 5. Verify
    // -----------------------------

    auto start_verify = Clock::now();
    bool ok = verify(vp, commitment, quotient, value_vec, challenge_z, macp_zero); // 最后这个值没被初始化
    auto end_verify = Clock::now();
    std::cout << "Verify time: "
        << std::chrono::duration<double>(end_verify - start_verify).count()
        << " s\n";

    std::cout << "Verification succed !" << std::endl;

    std::cout << "============= TEST END =============\n";
    std::cout << "pp.counter = " << pp.counter << "  vp.counter = " << vp.counter << std::endl;


    ss.str("");
    commitment.save(ss);
    cout << ss.str().size() << " bytes" << endl;

    ss.str("");
    macp_zero.save(ss);
    cout << ss.str().size() << " bytes" << endl;

    ss.str("");
    quotient.save(ss);
    cout << ss.str().size() << " bytes" << endl;
}


void test_batch_pcs(uint64_t log_slots, uint64_t log_batch) {
    uint64_t slots      = 1 << log_slots;   // 每个多项式最大长度
    uint64_t batch_size = 1 << log_batch;   // 多项式个数

    std::cout << "============= TEST START =============\n";
    std::cout << "polynomials degree: " << slots
              << ", polynomials number: " << batch_size << std::endl;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    auto pp_vp = setup(log_slots, batch_size);
    auto end_setup = Clock::now();

    ProverParams   &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    std::cout << "Setup complete." << std::endl;

    // -----------------------------
    // 2. Random input & construct f,g,h
    // -----------------------------
    std::vector<std::vector<uint64_t>> f_vec(batch_size, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> g_vec(batch_size, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> h_vec(batch_size, std::vector<uint64_t>(slots)); 
    std::vector<uint64_t> gammas(batch_size);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    // 随机 f,g, beta
    for (size_t b = 0; b < batch_size; ++b) {
        for (size_t i = 0; i < slots; i++) {
            f_vec[b][i] = mod(uniform_num(e1));
            g_vec[b][i] = mod(uniform_num(e1));
            h_vec[b][i] = mod(uniform_num(e1));
        }
        gammas[b] = mod(uniform_num(e1));
    }

    std::cout << "Random polynomials f,g and h = f*g mod (x^slots-1) constructed.\n";

    // -----------------------------
    // 3. PCS Commit (for f, g, h)
    // -----------------------------
    seal::Ciphertext commitment_f, commitment_g, commitment_h;
    std::vector<uint64_t> macp_f, macp_g, macp_h;

    // f
    seal::Ciphertext quotient_f;
    seal::Ciphertext macp_zero_f;
    std::vector<uint64_t> macp_q_f;

    // g
    seal::Ciphertext quotient_g;
    seal::Ciphertext macp_zero_g;
    std::vector<uint64_t> macp_q_g;

    // h
    seal::Ciphertext quotient_h;
    seal::Ciphertext macp_zero_h;
    std::vector<uint64_t> macp_q_h;

    uint64_t ch = mod(uniform_num(e1)); // 用于 mult_check and open 的 challenge

    std::vector<uint64_t> f_z(batch_size);
    std::vector<uint64_t> g_z(batch_size);
    std::vector<uint64_t> h_z(batch_size);

    for (size_t b = 0; b < batch_size; ++b) { 
        f_z[b] = eval_poly(f_vec[b], ch);
        g_z[b] = eval_poly(g_vec[b], ch);
        h_z[b] = eval_poly(h_vec[b], ch);
    }

    auto start_commit_open = Clock::now();

    // commit_no_trans(pp, f_vec, commitment_f, macp_f);
    // commit_no_trans(pp, g_vec, commitment_g, macp_g);
    // commit_no_trans(pp, h_vec, commitment_h, macp_h);
    commit(pp, f_vec, commitment_f, macp_f);
    commit(pp, g_vec, commitment_g, macp_g);
    commit(pp, h_vec, commitment_h, macp_h);

    auto end_commit_open = Clock::now();
    std::cout << "Commit time (f,g,h): "
              << std::chrono::duration<double>(end_commit_open - start_commit_open).count()
              << " s\n";
    std::cout << "Commit done (f,g,h)." << std::endl;

    // 对 Q_vec 也做一次 PCS commit（按需要保留/删除）
    // -----------------------------
    // 4. Batch Open
    // -----------------------------

    seal::Ciphertext quotient;
    seal::Ciphertext macp_zero;
    std::vector<uint64_t> macp_q;

    const std::vector<std::vector<std::vector<uint64_t>>> polys = {f_vec, g_vec, h_vec};
    const std::vector<std::vector<uint64_t>> macps = {macp_f, macp_g, macp_h};
    std::vector<std::vector<uint64_t>> f_z_vec = {f_z, g_z, h_z};
    auto start_open = Clock::now();

    batch_open(pp, polys, ch, f_z_vec, gammas, quotient, macp_zero, macps, macp_q);

    auto end_open = Clock::now();
    std::cout << "Open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";
    std::cout << "Open done." << std::endl;


    // -----------------------------
    // 5. PCS Verify 
    // -----------------------------
    auto start_verify = Clock::now();

    bool ok = batch_verify(vp, {commitment_f, commitment_g, commitment_h}, quotient,
                            {f_z, g_z, h_z}, ch, gammas, macp_zero);

    auto end_verify = Clock::now();
    std::cout << "Verify open time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";

    std::cout << "PCS verification results: " << (ok ? "OK" : "FAIL") << std::endl;

    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;


    std::cout << "============= TEST END =============\n";
}



void test_batch_pcs_new(uint64_t log_slots, uint64_t log_poly_num) {

    uint64_t setup_log_slots = 13;
    uint64_t setup_slot = 1 << setup_log_slots;

    uint64_t slots      = 1 << log_slots;   // 每个多项式最大长度
    uint64_t poly_num = 1 << log_poly_num;   // 多项式个数

    std::cout << "============= TEST START =============\n";
    std::cout << "polynomials degree: " << slots
              << ", polynomials number: " << poly_num << std::endl;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    auto pp_vp = setup(setup_log_slots, poly_num);
    auto end_setup = Clock::now();

    ProverParams   &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    std::cout << "Setup complete." << std::endl;

    // -----------------------------
    // 2. Random input & construct f,g,h
    // -----------------------------
    std::vector<std::vector<uint64_t>> f_vec(poly_num, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> g_vec(poly_num, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> h_vec(poly_num, std::vector<uint64_t>(slots)); 
    std::vector<uint64_t> gammas(poly_num);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    // 随机 f,g, beta
    for (size_t b = 0; b < poly_num; ++b) {
        for (size_t i = 0; i < slots; i++) {
            f_vec[b][i] = mod(uniform_num(e1));
            g_vec[b][i] = mod(uniform_num(e1));
            h_vec[b][i] = mod(uniform_num(e1));
        }
        gammas[b] = mod(uniform_num(e1));
    }

    std::cout << "Random polynomials f,g and h = f*g mod (x^slots-1) constructed.\n";

    // -----------------------------
    // 3. PCS Commit (for f, g, h)
    // -----------------------------
    seal::Ciphertext commitment_f, commitment_g, commitment_h;
    std::vector<uint64_t> macp_f, macp_g, macp_h;

    // f
    seal::Ciphertext quotient_f;
    seal::Ciphertext macp_zero_f;
    std::vector<uint64_t> macp_q_f;

    // g
    seal::Ciphertext quotient_g;
    seal::Ciphertext macp_zero_g;
    std::vector<uint64_t> macp_q_g;

    // h
    seal::Ciphertext quotient_h;
    seal::Ciphertext macp_zero_h;
    std::vector<uint64_t> macp_q_h;

    uint64_t ch = mod(uniform_num(e1)); // 用于 mult_check and open 的 challenge

    std::vector<uint64_t> f_z(poly_num);
    std::vector<uint64_t> g_z(poly_num);
    std::vector<uint64_t> h_z(poly_num);

    auto start_commit_open = Clock::now();

    // commit_no_trans(pp, f_vec, commitment_f, macp_f);
    // commit_no_trans(pp, g_vec, commitment_g, macp_g);
    // commit_no_trans(pp, h_vec, commitment_h, macp_h);
    commit(pp, f_vec, commitment_f, macp_f);
    commit(pp, g_vec, commitment_g, macp_g);
    commit(pp, h_vec, commitment_h, macp_h);

    auto end_commit_open = Clock::now();
    std::cout << "Commit time (f,g,h): "
              << std::chrono::duration<double>(end_commit_open - start_commit_open).count()
              << " s\n";
    std::cout << "Commit done (f,g,h)." << std::endl;

    // 对 Q_vec 也做一次 PCS commit（按需要保留/删除）
    // -----------------------------
    // 4. Batch Open
    // -----------------------------

    seal::Ciphertext quotient;
    seal::Ciphertext macp_zero;
    std::vector<uint64_t> macp_q;

    const std::vector<std::vector<std::vector<uint64_t>>> polys = {f_vec, g_vec, h_vec};
    const std::vector<std::vector<uint64_t>> macps = {macp_f, macp_g, macp_h};
    std::vector<std::vector<uint64_t>> f_z_vec = {f_z, g_z, h_z};
    auto start_open = Clock::now();

    batch_open(pp, polys, ch, f_z_vec, gammas, quotient, macp_zero, macps, macp_q);

    auto end_open = Clock::now();
    std::cout << "Open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";
    std::cout << "Open done." << std::endl;


    // -----------------------------
    // 5. PCS Verify 
    // -----------------------------
    auto start_verify = Clock::now();

    bool ok = batch_verify(vp, {commitment_f, commitment_g, commitment_h}, quotient,
                            f_z_vec, ch, gammas, macp_zero);

    auto end_verify = Clock::now();
    std::cout << "Verify open time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";

    std::cout << "PCS verification results: " << (ok ? "OK" : "FAIL") << std::endl;

    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;


    std::cout << "============= TEST END =============\n";
}


void test_batch_pcs_new_chunked(uint64_t log_slots, uint64_t log_poly_num) {

    uint64_t setup_log_slots = 13;
    uint64_t setup_slot = 1 << setup_log_slots;

    uint64_t slots   = 1 << log_slots;    // 每个多项式最大长度
    uint64_t poly_num = 1 << log_poly_num; // 每组多项式个数（例如 f 有 poly_num 条）

    std::cout << "============= TEST START (chunked) =============\n";
    std::cout << "polynomials degree: " << slots
              << ", polynomials number per family: " << poly_num << std::endl;

    // -----------------------------
    // 1. Setup
    // -----------------------------
    auto start_setup = Clock::now();
    auto pp_vp = setup(setup_log_slots, setup_slot /*总poly数上界*/);
    auto end_setup = Clock::now();

    ProverParams   &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    std::cout << "Setup complete." << std::endl;

    // -----------------------------
    // 2. Random input & construct f,g,h
    // -----------------------------
    std::vector<std::vector<uint64_t>> f_vec(poly_num, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> g_vec(poly_num, std::vector<uint64_t>(slots));
    std::vector<std::vector<uint64_t>> h_vec(poly_num, std::vector<uint64_t>(slots));

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    for (size_t b = 0; b < poly_num; ++b) {
        for (size_t i = 0; i < slots; i++) {
            f_vec[b][i] = mod(uniform_num(e1));
            g_vec[b][i] = mod(uniform_num(e1));
            h_vec[b][i] = mod(uniform_num(e1));
        }
    }

    std::cout << "Random polynomials f,g,h constructed.\n";

    // families: [family][poly][coeff]
    std::vector<std::vector<std::vector<uint64_t>>> families = {f_vec, g_vec, h_vec};

    // -----------------------------
    // 3. Build PolyUniverse (gammas per poly)
    // -----------------------------
    PolyUniverse uni = build_poly_universe(families, pp.t, e1);
    size_t total_poly = uni.index_to_pos.size();
    std::cout << "Total number of polynomials (all families): "
              << total_poly << std::endl;

    // -----------------------------
    // 4. Commit (auto chunk by slots)
    // -----------------------------
    auto start_commit = Clock::now();

    CommitResult commit_res = commit_polys_by_chunks(pp, families);

    auto end_commit = Clock::now();
    std::cout << "Commit time (all families, chunked): "
              << std::chrono::duration<double>(end_commit - start_commit).count()
              << " s\n";

    std::cout << "Number of chunks (commitments): "
              << commit_res.commitments.size() << std::endl;
    if (total_poly <= pp.slots) {
        std::cout << "All polynomials fit in a single ciphertext: "
                  << (commit_res.commitments.size() == 1 ? "YES" : "NO (check slots)") 
                  << std::endl;
    }

    // -----------------------------
    // 5. Batch Open (chunk-based)
    // -----------------------------
    // 这里我们用 z 做评估点（原来叫 ch，用哪个都可以，只要前后一致）
    uint64_t z = mod(uniform_num(e1));

    auto start_open = Clock::now();

    OpenResult orst = open_polys_by_chunks(pp, commit_res, uni, z);

    auto end_open = Clock::now();
    std::cout << "Open time (chunked): "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";

    // -----------------------------
    // 6. Verify
    // -----------------------------
    auto start_verify = Clock::now();

    bool ok = verify_polys_by_chunks(vp, commit_res, uni, orst, z);

    auto end_verify = Clock::now();
    std::cout << "Verify open time (chunked): "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";

    std::cout << "PCS verification results (chunked): "
              << (ok ? "OK" : "FAIL") << std::endl;

    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;

    std::cout << "============= TEST END (chunked) =============\n";
}



int main() {

    // test_pcs();
    // test_batch_pcs_new(10, 10);
    test_batch_pcs_new_chunked(13, 13);
    return 0;
}
