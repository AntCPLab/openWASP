#include "wasp/test/utils/test_cli.h"
#include "wasp/test/wasp_s/wasp_s_fixtures.h"

namespace {
using namespace wasp_s;
using namespace wasp_s_test;

bool test_simd_zk_general(uint64_t log_poly_len, uint64_t log_poly_num)
{
    const size_t ring_size = 1ULL << log_poly_len;
    const size_t poly_count = 1ULL << log_poly_num;
    const size_t committed_poly_count = 3 * poly_count;

    std::cout << "============= TEST SIMD MULT + GENERAL PCS =============\n";
    std::cout << "ring size: " << ring_size
              << ", multiplication instances: " << poly_count << std::endl;

    auto start_setup = Clock::now();
    auto pp_vp = general_setup(log_poly_len, committed_poly_count, 2);
    auto end_setup = Clock::now();

    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;

    std::cout << "setup time: "
              << std::chrono::duration<double>(end_setup - start_setup).count()
              << " s\n";

    auto start_q_setup = Clock::now();
    OptSingleQParams opt_q_params = setup_opt_single_q_params(pp, vp, ring_size);
    auto end_q_setup = Clock::now();
    std::cout << "q opt setup time: "
              << std::chrono::duration<double>(end_q_setup - start_q_setup).count()
              << " s\n";

    std::cout << "f/g/h commitment chunks: "
              << ((committed_poly_count + pp.slots - 1) / pp.slots)
              << ", total reserved commitment slots: "
              << ((committed_poly_count + pp.slots - 1) / pp.slots) + 2
              << std::endl;

    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    std::vector<std::vector<uint64_t>> f_coeffs(poly_count, std::vector<uint64_t>(ring_size, 0));
    std::vector<std::vector<uint64_t>> g_coeffs(poly_count, std::vector<uint64_t>(ring_size, 0));
    std::vector<std::vector<uint64_t>> h_coeffs(poly_count, std::vector<uint64_t>(ring_size, 0));
    std::vector<uint64_t> beta(poly_count, 0);

    auto start_input = Clock::now();
    for (size_t k = 0; k < poly_count; ++k)
    {
        for (size_t i = 0; i < ring_size; ++i)
        {
            f_coeffs[k][i] = mod(uniform_num(eng));
            g_coeffs[k][i] = mod(uniform_num(eng));
        }
        compute_ring_product(pp, f_coeffs[k], g_coeffs[k], h_coeffs[k]);
        beta[k] = mod(uniform_num(eng));
    }
    auto end_input = Clock::now();
    std::cout << "input generation time: "
              << std::chrono::duration<double>(end_input - start_input).count()
              << " s\n";

    auto start_prover = Clock::now();
    SimdMultGeneralProof proof = prove_simd_mult_with_general_pcs(
        pp,
        opt_q_params,
        eng,
        std::move(f_coeffs),
        std::move(g_coeffs),
        std::move(h_coeffs),
        std::move(beta));
    auto end_prover = Clock::now();
    std::cout << "prover time (mult + PCS): "
              << std::chrono::duration<double>(end_prover - start_prover).count()
              << " s\n";

    const size_t commitment_bytes =
        commitment_size(proof.commitment);
        // ciphertext_size(proof.q_commitment);
    const size_t opening_bytes =
        ciphertext_size(proof.opening_quotient);
        // ciphertext_size(proof.macp_zero) +
        // ciphertext_size(proof.q_opening_quotient) +
        // ciphertext_size(proof.q_macp_zero);

    std::cout << "commitment size = " << commitment_bytes << " bytes\n";
    std::cout << "opening ciphertext size = " << opening_bytes << " bytes\n";
    std::cout << "total ciphertext size = " << commitment_bytes + opening_bytes << " bytes\n";

    const bool ok = verify_simd_mult_with_general_pcs(vp, proof);
    std::cout << "overall result: " << (ok ? "OK" : "FAIL") << std::endl;
    std::cout << "pp.counter = " << pp.counter
              << "  vp.counter = " << vp.counter << std::endl;
    std::cout << "============= TEST END SIMD MULT + GENERAL PCS =============\n";

    return ok;
}

} // namespace

int main(int argc, char **argv)
{
    size_t log_batch_size, log_circuit_size;
    if (argc != 3 || !test_cli::parse_log(argv[1], 2, 29, log_batch_size) ||
        !test_cli::parse_log(argv[2], 0, 29, log_circuit_size))
        return test_cli::usage(argc, "test_wasp_s <log_batch_size> <log_circuit_size>");

    return test_simd_zk_general(log_batch_size, log_circuit_size) ? 0 : 1;
}
