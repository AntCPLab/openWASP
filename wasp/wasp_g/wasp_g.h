#pragma once

#include "wasp/wasp_pcs/wasp_pcs.h"
#include "wasp/poly_operations.h"
#include "batch-zk/lagrange.h"
#include "wasp/pack_cipher.h"
// =========================
// Basic Types
// =========================
using Clock = std::chrono::high_resolution_clock;

using F = uint64_t; // Canonical field element in [0, PR).

// Declarations
inline void build_permu_x(
    const std::vector<F> &f_vals,
    const std::vector<F> &g_vals,
    std::vector<F> &permu_evals);
void poly_div_vanish(
    const std::vector<uint64_t> &H,
    size_t N,
    std::vector<uint64_t> &T);
void split_tx_standard(
    const std::vector<uint64_t> &t,
    std::vector<uint64_t> &t_lo,
    std::vector<uint64_t> &t_mid,
    std::vector<uint64_t> &t_hi,
    size_t n);

// =========================
// Circuit Structure
// =========================

struct Circuit
{
    size_t log_size = 0;     // log2 of number of gates
    size_t circuit_size = 0; // number of gates
    size_t layer = 0;

    // Selector evaluations on H, each containing exactly n entries.
    std::vector<F> qm;
    std::vector<F> ql;
    std::vector<F> qr;
    std::vector<F> qo;
    std::vector<F> qc;

    // Permutation polynomial values
    std::vector<F> per_vals; // Permutation of [0, 3n), in left/right/output column order.

};

// =========================
// PIOP
// =========================

// Input: circuit + NTT parameters + PCS parameters
// Output: witness-independent circuit polynomials and commitments.

struct WitnessTable
{
    std::vector<F> w_l_vals;
    std::vector<F> w_r_vals;
    std::vector<F> w_o_vals;
};

struct PlonkProof
{
    // Fixed layout: 19 commitments, main quotient/MAC, shifted quotient/MAC.
    // Both opening groups refer to the SAME Z commitment at index 15.
    static constexpr size_t commitment_count = 19;
    static constexpr size_t permutation_index = 15;
    static constexpr size_t packed_value_count = commitment_count + 4;
    PackedOpeningGroupsProof packed_opening;

    // eval
    std::vector<F> wl_z, wr_z, wo_z;
    std::vector<F> perm_z, perm_om_z;
    std::vector<F> t_lo_z, t_mid_z, t_hi_z;

    std::vector<F> qm_z, ql_z, qr_z, qo_z, qc_z;
    std::vector<F> sl_z, sr_z, so_z;
    std::vector<F> idl_z, idr_z, ido_z, l0_z;
};

struct CRSP
{

    Circuit circuit; // Owned snapshot; preprocessing contains no witness.
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::Pointer<seal::util::NTTTables> ntt_extend_ptr;

    // coeffs
    std::vector<F> qm_coeffs, ql_coeffs, qr_coeffs, qo_coeffs, qc_coeffs;
    std::vector<F> sl_coeffs, sr_coeffs, so_coeffs;
    std::vector<F> idl_coeffs, idr_coeffs, ido_coeffs;
    std::vector<F> l0_coeffs;

    // evals
    std::vector<F> qm;
    std::vector<F> ql;
    std::vector<F> qr;
    std::vector<F> qo;
    std::vector<F> qc;

    std::vector<F> sl;
    std::vector<F> sr;
    std::vector<F> so;

    std::vector<F> idl;
    std::vector<F> idr;
    std::vector<F> ido;
    std::vector<F> l0;


    seal::Ciphertext com_ql, com_qr, com_qm, com_qo, com_qc;
    seal::Ciphertext com_sl, com_sr, com_so;
    seal::Ciphertext com_idl, com_idr, com_ido, com_l0;

    F macp_ql, macp_qr, macp_qm, macp_qo, macp_qc;
    F macp_sl, macp_sr, macp_so;
    F macp_idl, macp_idr, macp_ido, macp_l0;

};

// Verifier-local key for one trusted circuit preprocessing instance. Its
// circuit and PCS binding can only be prepared by setup_zk, not by a proof.
// This PCS verifies masked constant coefficients; cache those coefficients
// once so the online verifier needs neither circuit scans nor extra decryptions.
class CRSV
{
public:
    static constexpr size_t circuit_commitment_count = 12;

    size_t circuit_size() const { return n_; }

private:
    size_t n_ = 0;
    F omega_ = 0;
    size_t correlation_begin_ = 0;
    std::vector<F> circuit_commitments_;
    std::shared_ptr<const seal::Decryptor> decryptor_;

    friend void setup_zk(Circuit, Params &, CRSP &, CRSV &, FSCh &);
    friend bool verify(const CRSV &, VerifierParams &, const PlonkProof &, const FSCh &);
};

inline F plonk_wire_label(size_t wire_index, size_t n, size_t extended_N, const FSCh &fsc)
{
    if (wire_index < n)
    {
        return mod(wire_index);
    }
    if (wire_index < 2 * n)
    {
        return mult_mod(fsc.k1, mod((wire_index - n) + extended_N));
    }
    return mult_mod(fsc.k2, mod((wire_index - 2 * n) + 2 * extended_N));
}

inline void validate_circuit(const Circuit &circuit)
{
    const size_t n = circuit.circuit_size;
    if (n < 4 || (n & (n - 1)) || circuit.log_size > 25 ||
        n != (1ULL << circuit.log_size) || circuit.per_vals.size() != 3 * n)
        throw std::invalid_argument("invalid circuit dimensions");
    for (const auto *column : {&circuit.ql, &circuit.qr, &circuit.qm, &circuit.qo, &circuit.qc})
    {
        if (column->size() != n) throw std::invalid_argument("invalid selector length");
        for (F value : *column)
            if (value >= PR) throw std::invalid_argument("noncanonical selector value");
    }
    std::vector<bool> seen(3 * n, false);
    for (F index : circuit.per_vals)
    {
        if (index >= 3 * n || seen[index]) throw std::invalid_argument("invalid wire permutation");
        seen[index] = true;
    }
}

inline void validate_witness(const Circuit &circuit, const WitnessTable &witness)
{
    const size_t n = circuit.circuit_size;
    if (witness.w_l_vals.size() != n || witness.w_r_vals.size() != n || witness.w_o_vals.size() != n)
        throw std::invalid_argument("witness columns must match the circuit size");
    const std::vector<F> *columns[] = {&witness.w_l_vals, &witness.w_r_vals, &witness.w_o_vals};
    for (size_t i = 0; i < n; ++i)
    {
        const F a = witness.w_l_vals[i], b = witness.w_r_vals[i], c = witness.w_o_vals[i];
        if (a >= PR || b >= PR || c >= PR) throw std::invalid_argument("noncanonical witness value");
        F gate = add_mod(mult_mod(circuit.ql[i], a), mult_mod(circuit.qr[i], b));
        gate = add_mod(gate, mult_mod(circuit.qm[i], mult_mod(a, b)));
        gate = add_mod(gate, add_mod(mult_mod(circuit.qo[i], c), circuit.qc[i]));
        if (gate != 0) throw std::invalid_argument("witness violates a gate constraint");
        for (size_t column = 0; column < 3; ++column)
        {
            const size_t target = circuit.per_vals[column * n + i];
            if ((*columns[column])[i] != (*columns[target / n])[target % n])
                throw std::invalid_argument("witness violates a copy constraint");
        }
    }
}

void setup_zk(
    Circuit circuit_input,
    Params &params,
    CRSP &crsp,
    CRSV &crsv,
    FSCh &fsc)
{
    // Failed/repeated preprocessing must not leave an old usable key behind.
    crsv = CRSV{};
    validate_circuit(circuit_input);
    crsp.circuit = std::move(circuit_input);
    const Circuit &circuit = crsp.circuit;
    size_t n = circuit.circuit_size;
    size_t N = 1 << (circuit.log_size + 2);

    fsc = random_oracle();
    // ntt table
    seal::util::Pointer<seal::util::NTTTables> ntt_ring_ptr;
    seal::util::CreateNTTTables(
        circuit.log_size,
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_ring_ptr,
        seal::MemoryPoolHandle::Global());
    crsp.ntt_ring_ptr = std::move(ntt_ring_ptr);
    crsv.omega_ = mult_mod(crsp.ntt_ring_ptr->get_root(), crsp.ntt_ring_ptr->get_root());

    seal::util::Pointer<seal::util::NTTTables> ntt_extend_ptr;
    seal::util::CreateNTTTables(
        (circuit.log_size + 2),
        std::vector<seal::Modulus>{seal::Modulus(PR)},
        ntt_extend_ptr,
        seal::MemoryPoolHandle::Global());
    crsp.ntt_extend_ptr = std::move(ntt_extend_ptr);

    // interpolate to get all coefficient forms, then NTT to larger eval form
    extend_domain(
        circuit.ql,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.ql,
        crsp.ql_coeffs);
    extend_domain(
        circuit.qr,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.qr,
        crsp.qr_coeffs);
    extend_domain(
        circuit.qm,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.qm,
        crsp.qm_coeffs);
    extend_domain(
        circuit.qo,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.qo,
        crsp.qo_coeffs);
    extend_domain(
        circuit.qc,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.qc,
        crsp.qc_coeffs);

    std::vector<F> sigma_l_vals(n), sigma_r_vals(n), sigma_o_vals(n);
    for (size_t i = 0; i < n; ++i)
    {
        sigma_l_vals[i] = plonk_wire_label(circuit.per_vals[i], n, N, fsc);
        sigma_r_vals[i] = plonk_wire_label(circuit.per_vals[i + n], n, N, fsc);
        sigma_o_vals[i] = plonk_wire_label(circuit.per_vals[i + 2 * n], n, N, fsc);
    }
    extend_domain(
        sigma_l_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.sl,
        crsp.sl_coeffs);
    extend_domain(
        sigma_r_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.sr,
        crsp.sr_coeffs);
    extend_domain(
        sigma_o_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.so,
        crsp.so_coeffs);

    std::vector<F> idl_vals(n), idr_vals(n), ido_vals(n);
    for (size_t i = 0; i < n; ++i)
    {
        idl_vals[i] = mod(i);
        idr_vals[i] = mult_mod(fsc.k1, mod(i + N));
        ido_vals[i] = mult_mod(fsc.k2, mod(i + 2 * N));
    }
    extend_domain(
        idl_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.idl,
        crsp.idl_coeffs);
    extend_domain(
        idr_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.idr,
        crsp.idr_coeffs);
    extend_domain(
        ido_vals,
        crsp.ntt_ring_ptr,
        crsp.ntt_extend_ptr,
        crsp.ido,
        crsp.ido_coeffs);

    std::vector<F> l0_evals(n, 0);
    l0_evals[0] = 1;
    lagrange_to_coeff(l0_evals, crsp.ntt_ring_ptr, crsp.l0_coeffs);
    crsp.l0.assign(N, 0);
    for (size_t i = 0; i < crsp.l0_coeffs.size(); ++i)
    {
        crsp.l0[i] = crsp.l0_coeffs[i];
    }
    coeff_to_eval(crsp.l0, crsp.ntt_extend_ptr);

    crsv.correlation_begin_ = static_cast<size_t>(params.pp.counter);

    cout << "commit ql" << endl;
    commit(params.pp, crsp.ql_coeffs, crsp.com_ql, crsp.macp_ql);
    commit(params.pp, crsp.qr_coeffs, crsp.com_qr, crsp.macp_qr);
    commit(params.pp, crsp.qm_coeffs, crsp.com_qm, crsp.macp_qm);
    commit(params.pp, crsp.qo_coeffs, crsp.com_qo, crsp.macp_qo);
    commit(params.pp, crsp.qc_coeffs, crsp.com_qc, crsp.macp_qc);
    commit(params.pp, crsp.sl_coeffs, crsp.com_sl, crsp.macp_sl);
    commit(params.pp, crsp.sr_coeffs, crsp.com_sr, crsp.macp_sr);
    commit(params.pp, crsp.so_coeffs, crsp.com_so, crsp.macp_so);
    commit(params.pp, crsp.idl_coeffs, crsp.com_idl, crsp.macp_idl);
    commit(params.pp, crsp.idr_coeffs, crsp.com_idr, crsp.macp_idr);
    commit(params.pp, crsp.ido_coeffs, crsp.com_ido, crsp.macp_ido);
    commit(params.pp, crsp.l0_coeffs, crsp.com_l0, crsp.macp_l0);

    // Must match the public-polynomial prefix of the packed main opening.
    crsv.circuit_commitments_.reserve(CRSV::circuit_commitment_count);
    for (const auto *commitment : {
             &crsp.com_ql, &crsp.com_qr, &crsp.com_qm, &crsp.com_qo, &crsp.com_qc,
             &crsp.com_sl, &crsp.com_sr, &crsp.com_so,
             &crsp.com_idl, &crsp.com_idr, &crsp.com_ido, &crsp.com_l0})
    {
        seal::Plaintext plain;
        params.vp.decryptor_ptr->decrypt(*commitment, plain);
        crsv.circuit_commitments_.push_back(plain.coeff_count() ? plain[0] : 0);
    }
    crsv.n_ = n;
    crsv.decryptor_ = params.vp.decryptor_ptr;
    params.vp.counter = static_cast<int>(crsv.correlation_begin_);
}

PlonkProof prover(
    const CRSP &crsp,
    ProverParams &pp,
    const WitnessTable &witness,
    const FSCh &fsc)
{
    const Circuit &circuit = crsp.circuit;
    if (circuit.circuit_size < 4)
        throw std::invalid_argument("unprepared proving key");
    validate_witness(circuit, witness);
    const size_t n = circuit.circuit_size;
    const size_t N = 1ULL << (circuit.log_size + 2);
    // Exactly one interpolation/extension per column, from this call's witness.
    std::vector<F> w_l_vals, w_r_vals, w_o_vals;
    std::vector<F> w_l_coeffs, w_r_coeffs, w_o_coeffs;
    extend_domain(witness.w_l_vals, crsp.ntt_ring_ptr, crsp.ntt_extend_ptr, w_l_vals, w_l_coeffs);
    extend_domain(witness.w_r_vals, crsp.ntt_ring_ptr, crsp.ntt_extend_ptr, w_r_vals, w_r_coeffs);
    extend_domain(witness.w_o_vals, crsp.ntt_ring_ptr, crsp.ntt_extend_ptr, w_o_vals, w_o_coeffs);

    cout << "circuit size: " << n << ", extended domain size: " << N << endl;


    // permutation σ evals on the extended domain
    const std::vector<F> &sigma_l_vals = crsp.sl;
    const std::vector<F> &sigma_r_vals = crsp.sr;
    const std::vector<F> &sigma_o_vals = crsp.so;

    // id(·) three columns on the extended domain
    const std::vector<F> &idl_vals = crsp.idl;
    const std::vector<F> &idr_vals = crsp.idr;
    const std::vector<F> &ido_vals = crsp.ido;

    F alpha = fsc.alpha;
    F beta = fsc.beta;
    F gamma = fsc.gamma;

    // -----------------------------
    // 1. Build f, g on the original n-point domain, then interpolate z(X).
    // -----------------------------
    std::vector<F> f_vals_base(n), g_vals_base(n);

    auto start = Clock::now();

    for (size_t i = 0; i < n; ++i)
    {
        // f(ω^i) = (wL + β*idL + γ)(wR + β*idR + γ)(wO + β*idO + γ)
        F idl_i = mod(i);
        F idr_i = mult_mod(fsc.k1, mod(i + N));
        F ido_i = mult_mod(fsc.k2, mod(i + 2 * N));

        F A1 = add_mod(witness.w_l_vals[i], add_mod(mult_mod(beta, idl_i), gamma));
        F B1 = add_mod(witness.w_r_vals[i], add_mod(mult_mod(beta, idr_i), gamma));
        F C1 = add_mod(witness.w_o_vals[i], add_mod(mult_mod(beta, ido_i), gamma));
        f_vals_base[i] = mult_mod(A1, mult_mod(B1, C1));

        // g(ω^i) = (wL + β*σL + γ)(wR + β*σR + γ)(wO + β*σO + γ)
        F sigma_l_i = plonk_wire_label(circuit.per_vals[i], n, N, fsc);
        F sigma_r_i = plonk_wire_label(circuit.per_vals[i + n], n, N, fsc);
        F sigma_o_i = plonk_wire_label(circuit.per_vals[i + 2 * n], n, N, fsc);

        F A2 = add_mod(witness.w_l_vals[i], add_mod(mult_mod(beta, sigma_l_i), gamma));
        F B2 = add_mod(witness.w_r_vals[i], add_mod(mult_mod(beta, sigma_r_i), gamma));
        F C2 = add_mod(witness.w_o_vals[i], add_mod(mult_mod(beta, sigma_o_i), gamma));
        g_vals_base[i] = mult_mod(A2, mult_mod(B2, C2));
    }

    auto end = Clock::now();
    std::cout << "[prover] build f,g time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // -----------------------------
    // 2. Build z coeffs on the original domain, then evaluate z(X) and z(ωX)
    //    on the extended domain. This keeps the committed z polynomial and
    //    quotient construction consistent.
    // -----------------------------
    std::vector<F> permu_base_evals(n), permu_coeffs;

    start = Clock::now();
    build_permu_x(f_vals_base, g_vals_base, permu_base_evals);
    lagrange_to_coeff(permu_base_evals, crsp.ntt_ring_ptr, permu_coeffs);
    // cout << "permu_coeffs size: " << permu_coeffs.size() << endl;

    F omega = mult_mod(crsp.ntt_ring_ptr->get_root(), crsp.ntt_ring_ptr->get_root());
    std::vector<F> permu_coeffs_ext(N, 0);
    std::vector<F> per_om_coeffs_ext(N, 0);
    F omega_power = 1;
    for (size_t i = 0; i < permu_coeffs.size(); ++i)
    {
        permu_coeffs_ext[i] = permu_coeffs[i];
        per_om_coeffs_ext[i] = mult_mod(permu_coeffs[i], omega_power);
        omega_power = mult_mod(omega_power, omega);
    }

    std::vector<F> permu_evals = permu_coeffs_ext;
    std::vector<F> per_om_evals = per_om_coeffs_ext;
    coeff_to_eval(permu_evals, crsp.ntt_extend_ptr);
    coeff_to_eval(per_om_evals, crsp.ntt_extend_ptr);

    std::vector<F> f_vals(N), g_vals(N);
    for (size_t i = 0; i < N; ++i)
    {
        F A1 = add_mod(w_l_vals[i], add_mod(mult_mod(beta, idl_vals[i]), gamma));
        F B1 = add_mod(w_r_vals[i], add_mod(mult_mod(beta, idr_vals[i]), gamma));
        F C1 = add_mod(w_o_vals[i], add_mod(mult_mod(beta, ido_vals[i]), gamma));
        f_vals[i] = mult_mod(A1, mult_mod(B1, C1));

        F A2 = add_mod(w_l_vals[i], add_mod(mult_mod(beta, sigma_l_vals[i]), gamma));
        F B2 = add_mod(w_r_vals[i], add_mod(mult_mod(beta, sigma_r_vals[i]), gamma));
        F C2 = add_mod(w_o_vals[i], add_mod(mult_mod(beta, sigma_o_vals[i]), gamma));
        g_vals[i] = mult_mod(A2, mult_mod(B2, C2));
    }

    end = Clock::now();
    std::cout << "[prover] build z time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // -----------------------------
    // 3. Build h(ω^i) evals on H
    // h = gate_part + α * perm_part + α^2 * boundary_part
    // -----------------------------
    std::vector<F> h_vals(N);

    // gate_part(ω^i) = qL*wl + qR*wr + qM*wl*wr + qO*wo + qC
    start = Clock::now();
    for (size_t i = 0; i < N; ++i)
    {
        F term = 0;

        // qL * wl
        term = add_mod(term, mult_mod(crsp.ql[i], w_l_vals[i]));
        // qR * wr
        term = add_mod(term, mult_mod(crsp.qr[i], w_r_vals[i]));
        // qM * wl * wr
        F wlwr = mult_mod(w_l_vals[i], w_r_vals[i]);
        term = add_mod(term, mult_mod(crsp.qm[i], wlwr));
        // qO * wo
        term = add_mod(term, mult_mod(crsp.qo[i], w_o_vals[i]));
        // + qC
        term = add_mod(term, crsp.qc[i]);
        h_vals[i] = term;
    }

    // perm_part(ω^i) = z(ω^{i+1})*g(ω^i) - z(ω^i)*f(ω^i)
    // Then multiply by α
    for (size_t i = 0; i < N; ++i)
    {
        F t1 = mult_mod(per_om_evals[i], g_vals[i]);
        F t2 = mult_mod(permu_evals[i], f_vals[i]);
        F diff = add_mod(t1, PR - t2);          // t1 - t2
        F scaled = mult_mod(alpha, diff);       // α * (t1 - t2)
        h_vals[i] = add_mod(h_vals[i], scaled); // add to h_vals
    }

    // boundary_part(X) = L0(X) * (z(X) - 1)
    F alpha2 = mult_mod(alpha, alpha);
    for (size_t i = 0; i < N; ++i)
    {
        F z_minus1 = add_mod(permu_evals[i], PR - 1);
        F boundary = mult_mod(crsp.l0[i], z_minus1);
        h_vals[i] = add_mod(h_vals[i], mult_mod(alpha2, boundary));
    }

    // -----------------------------
    // 4. Convert h from eval to coeff form h(X)
    // -----------------------------
    std::vector<F> hx;
    lagrange_to_coeff(h_vals, crsp.ntt_extend_ptr, hx);

    end = Clock::now();
    std::cout << "[prover] build h time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // -----------------------------
    // 5. Divide by vanishing polynomial to get t(X)
    // -----------------------------
    start = Clock::now();
    std::vector<F> tx;
    poly_div_vanish(hx, n, tx);

    // cout << "h val 0: " << h_vals[0] << ", hx size: " << hx.size() << ", tx size: " << tx.size() << endl;

    end = Clock::now();
    std::cout << "[prover] build t time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // -----------------------------
    // 6. Split t(X) into t_lo, t_mid, t_hi based on b0,b1
    // -----------------------------
    start = Clock::now();
    std::vector<F> t_lo, t_mid, t_hi;
    split_tx_standard(tx, t_lo, t_mid, t_hi, n);

    // cout << "tx 0: " << tx[0] << ", t_lo 0: " << t_lo[10] << ", t_mid 0: " << t_mid[0] << ", t_hi 0: " << t_hi[0] << endl;
    // cout << "t_lo size: " << t_lo.size() << ", t_mid size: " << t_mid.size() << ", t_hi size: " << t_hi.size() << endl;

    end = Clock::now();
    std::cout << "[prover] split t time: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << "ms" << std::endl;

    // commit
    PlonkProof proof;
    seal::Ciphertext com_wl, com_wr, com_wo, com_z, com_t_lo, com_t_mid, com_t_hi;
    F macp_wl, macp_wr, macp_wo, macp_z, macp_t_lo, macp_t_mid, macp_t_hi;
    F macp_q, macp_q_shift;
    std::vector<OpeningCiphertexts> openings(2);
    commit(pp, w_l_coeffs, com_wl, macp_wl);
    commit(pp, w_r_coeffs, com_wr, macp_wr);
    commit(pp, w_o_coeffs, com_wo, macp_wo);
    commit(pp, permu_coeffs, com_z, macp_z);
    commit(pp, t_lo, com_t_lo, macp_t_lo);
    commit(pp, t_mid, com_t_mid, macp_t_mid);
    commit(pp, t_hi, com_t_hi, macp_t_hi);

    std::vector<seal::Ciphertext> opening_commitments = {
        crsp.com_ql,
        crsp.com_qr,
        crsp.com_qm,
        crsp.com_qo,
        crsp.com_qc,
        crsp.com_sl,
        crsp.com_sr,
        crsp.com_so,
        crsp.com_idl,
        crsp.com_idr,
        crsp.com_ido,
        crsp.com_l0,
        com_wl,
        com_wr,
        com_wo,
        com_z,
        com_t_lo,
        com_t_mid,
        com_t_hi};

    std::vector<uint64_t> opening_macps = {
        crsp.macp_ql,
        crsp.macp_qr,
        crsp.macp_qm,
        crsp.macp_qo,
        crsp.macp_qc,
        crsp.macp_sl,
        crsp.macp_sr,
        crsp.macp_so,
        crsp.macp_idl,
        crsp.macp_idr,
        crsp.macp_ido,
        crsp.macp_l0,
        macp_wl,
        macp_wr,
        macp_wo,
        macp_z,
        macp_t_lo,
        macp_t_mid,
        macp_t_hi};

    // Main PLONK identity is checked at three independent random points.
    std::vector<uint64_t> z_vec = {fsc.z_vec[0], fsc.z_vec[1], fsc.z_vec[2]};
    std::vector<std::vector<uint64_t>> f_z_vec(19);

    batch_open(
        pp,
        {crsp.ql_coeffs, crsp.qr_coeffs, crsp.qm_coeffs, crsp.qo_coeffs, crsp.qc_coeffs,
         crsp.sl_coeffs, crsp.sr_coeffs, crsp.so_coeffs,
         crsp.idl_coeffs, crsp.idr_coeffs, crsp.ido_coeffs, crsp.l0_coeffs,
         w_l_coeffs, w_r_coeffs, w_o_coeffs,
         permu_coeffs, t_lo, t_mid, t_hi},
        z_vec,
        fsc.epsilon,
        f_z_vec,
        openings[0].quotient,
        openings[0].mac_zero,
        opening_macps,
        macp_q);

    proof.ql_z = f_z_vec[0];
    proof.qr_z = f_z_vec[1];
    proof.qm_z = f_z_vec[2];
    proof.qo_z = f_z_vec[3];
    proof.qc_z = f_z_vec[4];
    proof.sl_z = f_z_vec[5];
    proof.sr_z = f_z_vec[6];
    proof.so_z = f_z_vec[7];
    proof.idl_z = f_z_vec[8];
    proof.idr_z = f_z_vec[9];
    proof.ido_z = f_z_vec[10];
    proof.l0_z = f_z_vec[11];
    proof.wl_z = f_z_vec[12];
    proof.wr_z = f_z_vec[13];
    proof.wo_z = f_z_vec[14];
    proof.perm_z = f_z_vec[15];
    proof.t_lo_z = f_z_vec[16];
    proof.t_mid_z = f_z_vec[17];
    proof.t_hi_z = f_z_vec[18];

    // The permutation identity at r_i also needs Z(omega*r_i). Open only Z
    // at those shifted points, reusing the existing Z commitment.
    std::vector<uint64_t> shifted_z_vec = {
        mult_mod(omega, z_vec[0]),
        mult_mod(omega, z_vec[1]),
        mult_mod(omega, z_vec[2])};
    std::vector<std::vector<uint64_t>> shifted_f_z_vec(1);
    batch_open(
        pp,
        {permu_coeffs},
        shifted_z_vec,
        fsc.epsilon,
        shifted_f_z_vec,
        openings[1].quotient,
        openings[1].mac_zero,
        {macp_z},
        macp_q_shift);
    proof.perm_om_z = std::move(shifted_f_z_vec[0]);
    pack_opening_groups(pp, std::move(opening_commitments), std::move(openings), proof.packed_opening);

    cout << "finish prove" << endl;

    return proof;
}

inline void build_permu_x(
    const std::vector<F> &f_vals,
    const std::vector<F> &g_vals,
    std::vector<F> &permu_evals)
{
    size_t N = f_vals.size();
    // 1) First do batch inverse: compute all g_vals[i] inverses
    std::vector<F> inv_g(N);
    {
        // prefix products
        std::vector<F> prefix(N);
        F acc = 1;
        for (size_t i = 0; i < N; ++i)
        {
            prefix[i] = acc;
            acc = mult_mod(acc, g_vals[i]); // acc = g0 * g1 * ... * g_{i}
        }

        // acc = ∏_{i=0}^{N-1} g_vals[i]
        if (acc == 0) throw std::invalid_argument("degenerate permutation challenge");
        F acc_inv = inv_mod(acc); // only one inverse operation

        // backward: compute each inv_g[i]
        for (size_t i = N; i-- > 0;)
        {
            // inv_g[i] = acc_inv * prefix[i]
            inv_g[i] = mult_mod(acc_inv, prefix[i]);
            // update acc_inv *= g_vals[i]
            acc_inv = mult_mod(acc_inv, g_vals[i]);
        }
    }

    // SEAL stores evaluations in bit-reversed order on the odd powers of
    // a primitive 2N-th root. Accumulate along the natural cyclic order.
    permu_evals.resize(N);
    const int log_n = seal::util::get_power_of_two(N);
    F product = 1;
    for (size_t step = 0; step < N; ++step)
    {
        const size_t i = seal::util::reverse_bits(static_cast<uint64_t>(step), log_n);
        permu_evals[i] = product;
        product = mult_mod(product, mult_mod(f_vals[i], inv_g[i]));
    }
    if (product != 1)
        throw std::invalid_argument("permutation product does not close");

}

// Input: coefficients of H(x), where H[k] is coefficient of x^k (low order first)
// Goal: find T(x) such that H(x) = T(x) * (x^N + 1) + R(x), return only T

void poly_div_vanish(
    const std::vector<uint64_t> &H,
    size_t N,
    std::vector<uint64_t> &T)
{
    size_t L_H = H.size();
    if (L_H <= N)
    {
        // deg(H) < N, quotient is 0
        T.assign(1, 0);
        cout << "H degree < N" << endl;
        return;
    }

    size_t L_T = L_H - N; // Length of T
    T.assign(L_T, 0);

    // Mutable copy, storing current "remaining H"
    std::vector<uint64_t> H_tmp = H;

    // Eliminate from highest degree down:
    // For k = L_H-1, L_H-2, ..., N:
    //   According to H_tmp[k] = T[k] + T[k-N], but T[k] is 0 when k >= L_T,
    //   So H_tmp[k] = T[k-N], let T[k-N] = H_tmp[k],
    //   Then subtract its contribution from H_tmp[k-N].
    for (long k = (long)L_H - 1; k >= (long)N; --k)
    {
        size_t idx = (size_t)k;
        size_t t_idx = idx - N; // corresponding index in T, must be < L_T

        uint64_t tk = H_tmp[idx]; // T[t_idx] = H_tmp[idx]

        // H_tmp[idx-N] -= tk   (mod PR)
        uint64_t &h_low = H_tmp[t_idx];
        h_low = add_mod(h_low, PR - tk);

        T[t_idx] = tk;
    }

    // H_tmp[0..N-1] are coefficients of remainder R(x), not needed
}

// t.size() <= 3*n

void split_tx_standard(
    const std::vector<uint64_t> &t,
    std::vector<uint64_t> &t0,
    std::vector<uint64_t> &t1,
    std::vector<uint64_t> &t2,
    size_t n)
{
    size_t deg_t = t.size();

    t0.assign(n, 0);
    t1.assign(n, 0);
    t2.assign(n, 0);

    // t0[i] = t[i]
    for (size_t i = 0; i < n && i < deg_t; ++i)
    {
        t0[i] = t[i];
    }
    // t1[i] = t[n + i]
    for (size_t i = 0; i < n && n + i < deg_t; ++i)
    {
        t1[i] = t[n + i];
    }
    // t2[i] = t[2n + i]
    for (size_t i = 0; i < n && 2 * n + i < deg_t; ++i)
    {
        t2[i] = t[2 * n + i];
    }
}

// ============ Verifier check functions ============

bool verify(
    const CRSV &crsv,
    VerifierParams &vp,
    const PlonkProof &proof,
    const FSCh &fsc)
{
    // The trusted key is the statement. Do not accept a second, mutable circuit
    // argument whose contents could disagree with the prepared commitments.
    constexpr size_t main_commitment_count = CRSV::circuit_commitment_count + 7;
    static_assert(main_commitment_count == PlonkProof::commitment_count, "WASP-G opening layout mismatch");
    constexpr size_t correlation_count = main_commitment_count + 2; // Two quotient openings.
    if (!crsv.decryptor_ || crsv.decryptor_.get() != vp.decryptor_ptr.get() ||
        crsv.circuit_commitments_.size() != CRSV::circuit_commitment_count ||
        vp.counter < 0 || static_cast<size_t>(vp.counter) != crsv.correlation_begin_ ||
        crsv.correlation_begin_ > vp.volev.size() ||
        vp.volev.size() - crsv.correlation_begin_ < correlation_count ||
        fsc.z_vec.size() < 3 || fsc.epsilon.size() < main_commitment_count)
    {
        return false;
    }
    const size_t n = crsv.n_;

    F alpha = fsc.alpha;
    F beta  = fsc.beta;
    F gamma = fsc.gamma;

    F omega = crsv.omega_;
    cout << "verifier omega: " << omega << endl;
    std::vector<uint64_t> z_vec = {fsc.z_vec[0], fsc.z_vec[1], fsc.z_vec[2]};
    std::vector<uint64_t> shifted_z_vec = {
        mult_mod(omega, z_vec[0]),
        mult_mod(omega, z_vec[1]),
        mult_mod(omega, z_vec[2])};

    auto has_points = [](const std::vector<F> &values, size_t count) {
        return values.size() == count;
    };

    constexpr size_t challenge_count = 3;
    if (!has_points(proof.wl_z, challenge_count) ||
        !has_points(proof.wr_z, challenge_count) ||
        !has_points(proof.wo_z, challenge_count) ||
        !has_points(proof.perm_z, challenge_count) ||
        !has_points(proof.perm_om_z, challenge_count) ||
        !has_points(proof.t_lo_z, challenge_count) ||
        !has_points(proof.t_mid_z, challenge_count) ||
        !has_points(proof.t_hi_z, challenge_count) ||
        !has_points(proof.ql_z, challenge_count) ||
        !has_points(proof.qr_z, challenge_count) ||
        !has_points(proof.qm_z, challenge_count) ||
        !has_points(proof.qo_z, challenge_count) ||
        !has_points(proof.qc_z, challenge_count) ||
        !has_points(proof.sl_z, challenge_count) ||
        !has_points(proof.sr_z, challenge_count) ||
        !has_points(proof.so_z, challenge_count) ||
        !has_points(proof.idl_z, challenge_count) ||
        !has_points(proof.idr_z, challenge_count) ||
        !has_points(proof.ido_z, challenge_count) ||
        !has_points(proof.l0_z, challenge_count))
    {
        cout << "plonk proof does not contain enough opened points" << endl;
        return false;
    }

    F alpha2 = mult_mod(alpha, alpha);

    for (size_t i = 0; i < challenge_count; ++i)
    {
        F x = z_vec[i];
        F wl_x = proof.wl_z[i];
        F wr_x = proof.wr_z[i];
        F wo_x = proof.wo_z[i];

        F gate_part = 0;
        gate_part = add_mod(gate_part, mult_mod(proof.ql_z[i], wl_x));
        gate_part = add_mod(gate_part, mult_mod(proof.qr_z[i], wr_x));
        gate_part = add_mod(gate_part, mult_mod(proof.qm_z[i], mult_mod(wl_x, wr_x)));
        gate_part = add_mod(gate_part, mult_mod(proof.qo_z[i], wo_x));
        gate_part = add_mod(gate_part, proof.qc_z[i]);

        F A1 = add_mod(wl_x, add_mod(mult_mod(beta, proof.idl_z[i]), gamma));
        F B1 = add_mod(wr_x, add_mod(mult_mod(beta, proof.idr_z[i]), gamma));
        F C1 = add_mod(wo_x, add_mod(mult_mod(beta, proof.ido_z[i]), gamma));
        F fx = mult_mod(A1, mult_mod(B1, C1));

        F A2 = add_mod(wl_x, add_mod(mult_mod(beta, proof.sl_z[i]), gamma));
        F B2 = add_mod(wr_x, add_mod(mult_mod(beta, proof.sr_z[i]), gamma));
        F C2 = add_mod(wo_x, add_mod(mult_mod(beta, proof.so_z[i]), gamma));
        F gx = mult_mod(A2, mult_mod(B2, C2));

        F perm_part = add_mod(
            mult_mod(proof.perm_om_z[i], gx),
            PR - mult_mod(proof.perm_z[i], fx));

        F boundary_part = mult_mod(proof.l0_z[i], add_mod(proof.perm_z[i], PR - 1));

        F h_x_expected = 0;
        h_x_expected = add_mod(h_x_expected, gate_part);
        h_x_expected = add_mod(h_x_expected, mult_mod(alpha, perm_part));
        h_x_expected = add_mod(h_x_expected, mult_mod(alpha2, boundary_part));

        F x_pow_n = pow_mod(x, n);
        F x_pow_2n = mult_mod(x_pow_n, x_pow_n);

        F t_x = 0;
        t_x = add_mod(t_x, proof.t_lo_z[i]);
        t_x = add_mod(t_x, mult_mod(x_pow_n, proof.t_mid_z[i]));
        t_x = add_mod(t_x, mult_mod(x_pow_2n, proof.t_hi_z[i]));

        F ZH_x = add_mod(x_pow_n, 1);
        F left = mult_mod(t_x, ZH_x);
        F right = h_x_expected;

        if (left != right)
        {
            cout << "plonk main check failed at challenge " << i
                 << ": x = " << x
                 << ", left = " << left
                 << ", right = " << right << endl;
            return false;
        }
    }

    std::vector<uint64_t> constants;
    if (!decode_opening_groups(vp, proof.packed_opening, PlonkProof::packed_value_count, constants) ||
        !std::equal(crsv.circuit_commitments_.begin(), crsv.circuit_commitments_.end(), constants.begin()))
        return false;

    const size_t begin = crsv.correlation_begin_;
    std::vector<size_t> main_indexes(main_commitment_count);
    for (size_t i = 0; i < main_indexes.size(); ++i) main_indexes[i] = i;
    const bool main_ok = verify_opening_group(
        vp, constants, main_indexes, begin, begin + main_commitment_count,
        main_commitment_count, main_commitment_count + 1,
        {proof.ql_z, proof.qr_z, proof.qm_z, proof.qo_z, proof.qc_z,
         proof.sl_z, proof.sr_z, proof.so_z,
         proof.idl_z, proof.idr_z, proof.ido_z, proof.l0_z,
         proof.wl_z, proof.wr_z, proof.wo_z,
         proof.perm_z, proof.t_lo_z, proof.t_mid_z, proof.t_hi_z}, z_vec, fsc.epsilon);
    const bool shifted_ok = main_ok && verify_opening_group(
        vp, constants, {PlonkProof::permutation_index}, begin, begin + main_commitment_count + 1,
        main_commitment_count + 2, main_commitment_count + 3,
        {proof.perm_om_z}, shifted_z_vec, fsc.epsilon);
    if (!shifted_ok) return false;
    vp.counter = static_cast<int>(begin + correlation_count);

    return true;
}
