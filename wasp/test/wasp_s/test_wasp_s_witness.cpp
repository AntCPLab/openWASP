#include "wasp/wasp_s/wasp_s.h"
#include <stdexcept>

int main()
{
    try {
        auto params = general_setup(3, 6, 2);
        auto q_params = wasp_s::setup_opt_single_q_params(params.pp, params.vp, 8);
        std::vector<std::vector<uint64_t>> f(2, std::vector<uint64_t>(8)), g = f, h = f;
        // (2 + X)(3 + X) = 6 + 5X + X^2.
        f[0][0] = 2; f[0][1] = 1;
        g[0][0] = 3; g[0][1] = 1;
        h[0][0] = 6; h[0][1] = 5; h[0][2] = 1;
        // Negacyclic wraparound: X^7 * X = -1.
        f[1][7] = 1; g[1][1] = 1; h[1][0] = PR - 1;
        std::default_random_engine engine(42);
        auto rejects = [&](auto bad_f, auto bad_h, std::vector<uint64_t> weights) {
            bool threw = false;
            try {
                (void)wasp_s::prove_simd_mult_with_general_pcs(
                    params.pp, q_params, engine, std::move(bad_f), g,
                    std::move(bad_h), std::move(weights));
            } catch (const std::invalid_argument &) {
                threw = true;
            }
            if (!threw || params.pp.counter != 0)
                throw std::runtime_error("invalid SIMD input accepted/consumed state");
        };
        auto bad_h = h;
        bad_h[0][0] = 7;
        rejects(f, bad_h, {2, 3});
        rejects(f, bad_h, {0, 3}); // Input validation must check even a zero-weight product.
        auto bad_f = f;
        bad_f[0].pop_back();
        rejects(bad_f, h, {2, 3});
        bad_f = f;
        bad_f[0][0] = PR;
        rejects(bad_f, h, {2, 3});
        rejects(f, h, {PR, 3});
        auto proof = wasp_s::prove_simd_mult_with_general_pcs(
            params.pp, q_params, engine, std::move(f), std::move(g), std::move(h), {2, 3});
        auto malformed = proof;
        malformed.beta.clear();
        auto verifier = params.vp; // Test-only snapshot for an independent malformed-proof check.
        if (wasp_s::verify_simd_mult_with_general_pcs(verifier, malformed))
            throw std::runtime_error("truncated SIMD batching weights accepted");
        if (!wasp_s::verify_simd_mult_with_general_pcs(params.vp, proof))
            throw std::runtime_error("valid SIMD witness rejected");
        std::cout << "WASP-S external witness regression passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
