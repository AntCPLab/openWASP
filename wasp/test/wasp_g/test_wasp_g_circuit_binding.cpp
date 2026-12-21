#include <stdexcept>
#include "wasp/test/wasp_g/wasp_g_fixtures.h"

namespace {

void require(bool condition, const char *message)
{
    if (!condition)
        throw std::runtime_error(message);
}

void test_circuit_binding()
{
    constexpr size_t log_n = 4;
    constexpr size_t n = 1ULL << log_n;
    Circuit circuit;
    build_circuit(n, 1, n / 2, n / 2, circuit);
    auto params = setup(log_n);
    CRSP crsp;
    CRSV key;
    WitnessTable witness = make_demo_witness(circuit);
    FSCh challenges;
    setup_zk(circuit, params, crsp, key, challenges);
    auto proof = prover(crsp, params.pp, witness, challenges);

    auto verifier = params.vp;
    require(verify(key, verifier, proof, challenges), "honest proof rejected");
    require(verifier.counter == params.pp.counter, "honest proof consumed wrong correlations");

    // A copied verifier key retains its circuit binding.
    const CRSV copied_key = key;
    verifier = params.vp;
    require(verify(copied_key, verifier, proof, challenges), "copied key rejected");

    auto prepare_target = [&](const Circuit &target) {
        // Test only: reuse the original correlation positions to isolate circuit
        // binding from rejection due to different masks or different PCS keys.
        params.pp.counter = 0;
        CRSP target_crsp;
        CRSV target_key;
        FSCh target_challenges;
        setup_zk(target, params, target_crsp, target_key, target_challenges);
        return target_key;
    };

    Circuit impossible = circuit;
    impossible.ql[0] = impossible.qr[0] = impossible.qm[0] = impossible.qo[0] = 0;
    impossible.qc[0] = 1; // This gate enforces 1 = 0 for every witness.
    auto impossible_key = prepare_target(impossible);
    verifier = params.vp;
    require(!verify(impossible_key, verifier, proof, challenges),
            "proof accepted for an impossible target circuit");
    require(verifier.counter == 0, "circuit rejection consumed correlations");

    Circuit rewired = circuit;
    std::swap(rewired.per_vals[0], rewired.per_vals[1]);
    auto rewired_key = prepare_target(rewired);
    verifier = params.vp;
    require(!verify(rewired_key, verifier, proof, challenges),
            "proof accepted for a different wire permutation");

    // Tamper every constant: the circuit prefix, witness/Z commitments, and
    // BOTH quotient/MAC pairs. Claimed evaluations and PLONK identities stay
    // unchanged, so rejection must happen during packed PCS verification.
    for (size_t position = 0; position < PlonkProof::packed_value_count; ++position)
    {
        auto tampered = proof;
        auto &packed = tampered.packed_opening;
        auto &ciphertext = packed.packed_ciphertexts.front();
        const size_t padded_count = 1ULL << seal::util::get_significant_bit_count(
            PlonkProof::packed_value_count - 1);
        const size_t coefficient = position * ciphertext.poly_modulus_degree() / padded_count;
        seal::Plaintext delta;
        delta.resize(coefficient + 1);
        delta[coefficient] = 1;
        params.vp.evaluator_ptr->add_plain_inplace(ciphertext, delta);
        verifier = params.vp;
        require(!verify(key, verifier, tampered, challenges),
                "tampered packed opening constant accepted");
        require(verifier.counter == 0, "commitment rejection consumed correlations");
    }

    verifier = params.vp;
    require(!verify(CRSV{}, verifier, proof, challenges), "unprepared key accepted");
    verifier.counter = 1;
    require(!verify(key, verifier, proof, challenges), "wrong correlation position accepted");
    verifier = params.vp;
    verifier.volev.resize(5);
    require(!verify(key, verifier, proof, challenges), "insufficient correlations accepted");
    verifier = params.vp;
    verifier.volev.resize(20); // Enough for the main opening, missing the shifted quotient.
    require(!verify(key, verifier, proof, challenges), "missing shifted correlation accepted");

    auto wrong_setup = setup(log_n);
    require(!verify(key, wrong_setup.vp, proof, challenges), "wrong PCS setup accepted");

    auto truncated_challenges = challenges;
    truncated_challenges.z_vec.clear();
    verifier = params.vp;
    require(!verify(key, verifier, proof, truncated_challenges), "empty challenge points accepted");
    truncated_challenges = challenges;
    truncated_challenges.epsilon.resize(18);
    require(!verify(key, verifier, proof, truncated_challenges), "short batching weights accepted");

    auto malformed = proof;
    malformed.packed_opening.packed_ciphertexts.push_back(
        malformed.packed_opening.packed_ciphertexts.front());
    require(!verify(key, verifier, malformed, challenges), "extra packed chunk accepted");

    // Circuit builder edits cannot rewrite a previously prepared key.
    verifier = params.vp;
    require(verify(key, verifier, proof, challenges), "original key binding was changed");

    // A key also records nonzero preprocessing correlation positions.
    params.pp.counter = 3;
    CRSP offset_crsp;
    CRSV offset_key;
    WitnessTable offset_witness = make_demo_witness(circuit);
    FSCh offset_challenges;
    setup_zk(circuit, params, offset_crsp, offset_key, offset_challenges);
    auto offset_proof = prover(offset_crsp, params.pp, offset_witness, offset_challenges);
    require(params.vp.counter == 3, "preprocessing lost the correlation offset");
    require(verify(offset_key, params.vp, offset_proof, offset_challenges),
            "honest proof with nonzero correlation offset rejected");
    require(params.vp.counter == params.pp.counter, "offset proof consumed wrong correlations");
}

} // namespace

int main()
{
    try
    {
        test_circuit_binding();
        std::cout << "WASP-G circuit binding regression passed\n";
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
