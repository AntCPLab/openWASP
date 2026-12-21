#include "wasp/test/utils/test_cli.h"
#include <exception>
#include <string>
#include "wasp/wasp_g/wasp_g_io.h"

#include "wasp/test/wasp_g/wasp_g_fixtures.h"

using Clock = std::chrono::high_resolution_clock;

bool test_plonk_ourpcs(size_t log_n)
{
    // 1. build circuit

    size_t n = 1 << log_n; // number of gates
    size_t layer = 1;
    size_t num_mul_gates = 1 << (log_n - 1);
    size_t num_add_gates = 1 << (log_n - 1);

    Circuit circuit;
    auto start = Clock::now();
    build_circuit(n, layer, num_mul_gates, num_add_gates, circuit);
    auto end = Clock::now();
    std::cout << "[test] build_circuit time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // 2. setup
    CRSP crsp;
    CRSV crsv;
    start = Clock::now();
    WitnessTable witness = make_demo_witness(circuit);
    end = Clock::now();
    std::cout << "[test] input generation time: "
              << std::chrono::duration<double, std::milli>(end - start).count() << " ms\n";
    FSCh fsc;
    Params pp_vp = setup(log_n);
    ProverParams &pp = pp_vp.pp;
    VerifierParams &vp = pp_vp.vp;
    start = Clock::now();
    setup_zk(std::move(circuit), pp_vp, crsp, crsv, fsc);
    end = Clock::now();
    std::cout << "[test] setup time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    std::cout << "[test] setup done, witness size = "
              << witness.w_l_vals.size() << std::endl;

    // 3. prover
    start = Clock::now();
    PlonkProof proof = prover(crsp, pp, witness, fsc);
    end = Clock::now();
    std::cout << "[test] prover time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    std::cout << "[test] prover finished." << std::endl;

    start = Clock::now();
    bool ok = verify(crsv, vp, proof, fsc);
    end = Clock::now();
    double time_ms = std::chrono::duration<double, std::milli>(end - start).count();

    std::cout << "[test] verify time: "
            << time_ms << " ms" << std::endl;
    std::cout << "[test] verify result: " << (ok ? "OK" : "FAIL") << std::endl;
    // Report a complete versioned proof frame, outside prover/verify timing.
    std::ostringstream wire(std::ios::out | std::ios::binary);
    start = Clock::now();
    const size_t bytes = save_wasp_g_proof(proof, wire);
    end = Clock::now();
    std::cout << "[test] packed constants: " << PlonkProof::packed_value_count
              << ", ciphertexts: " << proof.packed_opening.packed_ciphertexts.size() << '\n';
    std::cout << "[test] serialized proof: " << bytes << " bytes (" << bytes / 1024.0 << " KiB)\n";
    std::cout << "[test] serialize + compress time: "
              << std::chrono::duration<double, std::milli>(end - start).count() << " ms\n";
    return ok;
}

int main(int argc, char **argv)
{
    size_t log_size;
    if (argc != 2 || !test_cli::parse_log(argv[1], 2, 25, log_size))
        return test_cli::usage(argc, "test_wasp_g <log_size>");

    return test_plonk_ourpcs(log_size) ? 0 : 1;
}
