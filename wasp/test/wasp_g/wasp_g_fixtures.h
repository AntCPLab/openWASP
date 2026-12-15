#pragma once
#include "wasp/wasp_g/wasp_g.h"

// Benchmark-only identity-wiring circuit and satisfying witness generator.
inline void build_circuit(
    size_t n, // number of gates
    size_t layer,
    size_t num_mul_gates, // multiplication gate count (<= n)
    size_t num_add_gates, // addition gate count (<= n), remaining gates can be constant gates
    Circuit &circuit)
{
    circuit.circuit_size = n;
    circuit.layer = layer;
    circuit.log_size = log2(n);

    // 4) Initialize selector polynomials q* (evaluations on H)
    circuit.qm.assign(n, 0);
    circuit.ql.assign(n, 0);
    circuit.qr.assign(n, 0);
    circuit.qo.assign(n, 0);
    circuit.qc.assign(n, 0);

    // 5) Randomly assign gate types: multiplication or addition
    //    For simplicity, first num_mul_gates gates set as multiplication, next num_add_gates as addition
    size_t m = std::min(num_mul_gates, n);
    size_t a = std::min(num_add_gates, n - m);

    // First m: multiplication gates c = a * b
    // qM = 1, qO = -1
    for (size_t i = 0; i < m; ++i)
    {
        circuit.qm[i] = 1;
        circuit.qo[i] = mod(PR - 1); // -1 mod p
    }

    // Next a: addition gates c = a + b
    // qL = 1, qR = 1, qO = -1
    for (size_t i = m; i < m + a; ++i)
    {
        circuit.ql[i] = 1;
        circuit.qr[i] = 1;
        circuit.qo[i] = mod(PR - 1); // -1
    }

    // circuit.qc[n - 1] = 1; // last gate adds constant 1

    // Remaining gates if any (left empty, equivalent to arbitrary gates)

    // 6) Construct permutation: simplest identity permutation

    size_t N3 = 3 * n;
    circuit.per_vals.resize(N3);
    for (size_t i = 0; i < N3; ++i)
    {
        circuit.per_vals[i] = i;
    }

}

inline WitnessTable make_demo_witness(const Circuit &circuit)
{
    WitnessTable witness;
    const size_t n = circuit.circuit_size;
    witness.w_l_vals.resize(n);
    witness.w_r_vals.resize(n);
    witness.w_o_vals.resize(n);
    std::random_device rd;
    std::default_random_engine engine(rd());
    std::uniform_int_distribution<uint64_t> sample(0, PR - 1);
    for (size_t i = 0; i < n; ++i)
    {
        const F left = witness.w_l_vals[i] = sample(engine);
        const F right = witness.w_r_vals[i] = sample(engine);
        F gate = add_mod(mult_mod(circuit.ql[i], left), mult_mod(circuit.qr[i], right));
        gate = add_mod(gate, mult_mod(circuit.qm[i], mult_mod(left, right)));
        gate = add_mod(gate, circuit.qc[i]);
        witness.w_o_vals[i] = circuit.qo[i] ? mult_mod(PR - gate, inv_mod(circuit.qo[i])) : 0;
    }
    return witness;
}
