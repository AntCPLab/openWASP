#include "wasp/wasp_pcs/wasp_pcs_simd_batch.h"

bool test_simd_general_pcs(uint64_t log_poly_len, size_t poly_num)
{
    size_t poly_len = 1ULL << log_poly_len;

    std::cout << "============= GENERAL SIMD PCS TEST START =============\n";
    std::cout << "polynomials degree: " << poly_len - 1
              << ", polynomials number: " << poly_num << std::endl;

    auto start_setup = Clock::now();
    auto pp_vp = general_setup(log_poly_len, poly_num);
    auto end_setup = Clock::now();

    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";
    std::cout << "slots: " << pp.slots
              << ", commitment chunks: " << ((poly_num + pp.slots - 1) / pp.slots)
              << std::endl;

    std::vector<std::vector<uint64_t>> f_vec(poly_num);
    std::vector<uint64_t> gammas(poly_num);

    std::random_device r;
    std::default_random_engine e1(r());
    std::uniform_int_distribution<uint64_t> uniform_num(0, pp.t - 1);

    for (size_t i = 0; i < poly_num; ++i)
    {
        size_t coeff_count = 1 + (i % poly_len);
        f_vec[i].resize(coeff_count);
        for (size_t k = 0; k < coeff_count; ++k)
        {
            f_vec[i][k] = mod(uniform_num(e1));
        }
        gammas[i] = mod(uniform_num(e1));
    }

    GeneralCommitment commitment_f;
    std::vector<std::vector<uint64_t>> macp_f_chunks;

    auto start_commit = Clock::now();
    general_commit(pp, f_vec, commitment_f, macp_f_chunks);
    auto end_commit = Clock::now();

    std::cout << "commit time: "
              << std::chrono::duration<double>(end_commit - start_commit).count()
              << " s\n";
    std::cout << "actual commitment chunks: " << commitment_f.chunks.size() << std::endl;

    std::vector<uint64_t> z_vec(3);
    for (size_t j = 0; j < z_vec.size(); ++j)
    {
        z_vec[j] = mod(uniform_num(e1));
    }

    std::vector<std::vector<uint64_t>> f_z_vec;
    seal::Ciphertext quotient;
    seal::Ciphertext macp_zero;
    std::vector<uint64_t> macp_q;

    auto start_open = Clock::now();
    general_batch_open(
        pp,
        f_vec,
        z_vec,
        f_z_vec,
        gammas,
        quotient,
        macp_zero,
        macp_f_chunks,
        macp_q);
    auto end_open = Clock::now();

    std::cout << "open time: "
              << std::chrono::duration<double>(end_open - start_open).count()
              << " s\n";

    auto start_verify = Clock::now();
    bool ok = general_batch_verify(
        vp,
        commitment_f,
        quotient,
        f_z_vec,
        z_vec,
        gammas,
        macp_zero);
    auto end_verify = Clock::now();

    std::cout << "verify time: "
              << std::chrono::duration<double>(end_verify - start_verify).count()
              << " s\n";
    std::cout << "PCS verification result: " << (ok ? "OK" : "FAIL") << std::endl;
    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;
    std::cout << "============= GENERAL SIMD PCS TEST END =============\n";
    return ok;
}

int main()
{
    return test_simd_general_pcs(14, (1ULL << 10)) ? 0 : 1;
}
