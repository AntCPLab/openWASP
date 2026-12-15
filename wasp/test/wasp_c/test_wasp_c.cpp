#include "wasp/test/utils/test_cli.h"
#include <iostream>
#include <utility>
#include "wasp/test/wasp_c/wasp_c_fixtures.h"

bool run_wasp_c_correctness_case(size_t num_w, size_t B) {
    std::cout << "\n==== WASP-C correctness case: num_w=" << num_w
              << ", B=" << B << " ====\n";
    std::random_device rd;
    std::mt19937_64 engine(rd());
    auto instance = build_toy_local_shift_instance(num_w, B, engine);
    auto prepared = setup_wire(std::move(instance.flat_matrix), B);
    auto challenges = sample_protocol_challenges(engine, B, num_w, 3, num_w * 5);
    auto proof = prove_wire(prepared.prover_key, prepared.opt.pp, prepared.simd.pp,
                            instance.witness_evals, challenges);
    print_wire_proof_size(proof, num_w);
    return verify_wire(prepared.verifier_key, prepared.opt.vp, prepared.simd.vp, proof, challenges);
}

int main(int argc, char **argv)
{
    size_t log_size;
    if (argc != 2 || !test_cli::parse_log(argv[1], 8, 30, log_size))
        return test_cli::usage(argc, "test_wasp_c <log_size>");

    constexpr size_t B = 8;
    return run_wasp_c_correctness_case((1ULL << log_size) / B, B) ? 0 : 1;
}
