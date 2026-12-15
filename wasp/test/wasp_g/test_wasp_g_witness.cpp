#include "wasp/wasp_g/wasp_g.h"
#include <numeric>
#include <stdexcept>

static void require(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}

int main() {
    try {
        constexpr size_t n = 8;
        Circuit circuit;
        circuit.log_size = 3; circuit.circuit_size = n; circuit.layer = 1;
        circuit.ql.assign(n, 0); circuit.qr.assign(n, 0); circuit.qm.assign(n, 0);
        circuit.qo.assign(n, 0); circuit.qc.assign(n, 0);
        circuit.per_vals.resize(3 * n);
        std::iota(circuit.per_vals.begin(), circuit.per_vals.end(), 0);
        // a*b=c, and c must equal the public circuit constant 12.
        circuit.qm[0] = 1; circuit.qo[0] = PR - 1;
        circuit.ql[1] = 1; circuit.qc[1] = PR - 12;
        std::swap(circuit.per_vals[2 * n], circuit.per_vals[1]);
        // Exercise a three-wire copy cycle, not only identity wiring.
        circuit.per_vals[0] = n + 2;
        circuit.per_vals[n + 2] = 2 * n + 3;
        circuit.per_vals[2 * n + 3] = 0;
        auto run = [&](uint64_t a, uint64_t b) {
            WitnessTable witness;
            witness.w_l_vals.assign(n, 0); witness.w_r_vals.assign(n, 0); witness.w_o_vals.assign(n, 0);
            witness.w_l_vals[0] = a; witness.w_r_vals[0] = b; witness.w_o_vals[0] = 12;
            witness.w_l_vals[1] = 12; witness.w_r_vals[2] = a; witness.w_o_vals[3] = a;
            auto params = setup(3); CRSP pk; CRSV vk; FSCh challenges;
            setup_zk(circuit, params, pk, vk, challenges);
            const int initial_counter = params.pp.counter;
            auto rejects = [&](WitnessTable bad) {
                bool threw = false;
                try { (void)prover(pk, params.pp, bad, challenges); }
                catch (const std::invalid_argument &) { threw = true; }
                require(threw, "invalid caller-supplied witness was accepted");
                require(params.pp.counter == initial_counter, "invalid witness consumed correlations");
            };
            auto bad = witness; bad.w_o_vals[0] = 13; rejects(bad);
            bad = witness; bad.w_r_vals[2] = add_mod(a, 1); rejects(bad);
            bad = witness; bad.w_l_vals.pop_back(); rejects(bad);
            bad = witness; bad.w_l_vals[0] = PR; rejects(bad);
            auto proof = prover(pk, params.pp, witness, challenges);
            require(verify(vk, params.vp, proof, challenges), "valid external witness rejected");
            require(params.pp.counter == params.vp.counter, "counter mismatch");
        };
        run(3, 4); run(2, 6);
        std::cout << "WASP-G external witnesses and nontrivial wiring passed\n";
        return 0;
    } catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
