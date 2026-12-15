#include "wasp/wasp_c/wasp_c.h"
#include <stdexcept>

namespace {
void require(bool condition, const char *message)
{
    if (!condition) throw std::runtime_error(message);
}
}

int main()
{
    try {
        constexpr size_t B = 8;
        SparseMat matrix;
        std::vector<std::vector<uint64_t>> witness(2, std::vector<uint64_t>(B));
        for (size_t i = 0; i < B; ++i) {
            matrix.push_back({B + i, 2});
            witness[0][i] = 2 * (i + 1);
        }
        for (size_t i = 0; i < B; ++i) {
            matrix.push_back({i, inv_mod(2)});
            witness[1][i] = i + 1;
        }
        auto prepared = setup_wire(std::move(matrix), B);
        std::mt19937_64 engine(42);
        auto challenges = sample_protocol_challenges(engine, B, 2, 3, 10);
        const int initial_counter = prepared.simd.pp.counter;
        auto rejects = [&](auto bad) {
            bool threw = false;
            try {
                (void)prove_wire(prepared.prover_key, prepared.opt.pp, prepared.simd.pp,
                                 bad, challenges);
            } catch (const std::invalid_argument &) {
                threw = true;
            }
            require(threw, "invalid wire witness accepted");
            require(prepared.opt.pp.counter == 0 && prepared.simd.pp.counter == initial_counter,
                    "invalid wire witness consumed correlations");
        };
        auto bad = witness;
        bad[0][0]++;
        rejects(bad);
        bad = witness;
        bad[1].pop_back();
        rejects(bad);
        bad = witness;
        bad[0][0] = PR;
        rejects(bad);

        auto proof = prove_wire(prepared.prover_key, prepared.opt.pp, prepared.simd.pp,
                                witness, challenges);
        // Copies isolate independent verification assertions in this regression only.
        auto accepts = [&](const ProofWireConsist &candidate) {
            auto opt_vp = prepared.opt.vp;
            auto simd_vp = prepared.simd.vp;
            return verify_wire(prepared.verifier_key, opt_vp, simd_vp, candidate, challenges);
        };
        require(accepts(proof), "valid external wire witness rejected");
        auto altered = proof;
        altered.w_beta_vals[0] = add_mod(altered.w_beta_vals[0], 1);
        require(!accepts(altered), "tampered wire proof accepted");
        altered = proof;
        altered.simd_commitment.chunk_sizes[0]--;
        require(!accepts(altered), "malformed matrix commitment layout accepted");

        // Alter one masked matrix slot without changing any opened value.
        altered = proof;
        std::vector<uint64_t> delta(prepared.simd.vp.slots, 0);
        delta[0] = 1;
        seal::Plaintext plain;
        prepared.simd.vp.encoder_ptr->encode(delta, plain);
        prepared.simd.vp.evaluator_ptr->add_plain_inplace(altered.simd_commitment.chunks[0], plain);
        require(!accepts(altered), "tampered matrix commitment accepted");
        std::cout << "WASP-C external witness regression passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
