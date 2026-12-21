#pragma once

#include "wasp/wasp_s/wasp_s.h"

// Demo witness construction and reporting; not part of the protocol.
namespace wasp_s_test
{

inline size_t ciphertext_size(const seal::Ciphertext &ct)
{
    std::stringstream ss;
    ct.save(ss);
    return ss.str().size();
}

inline size_t commitment_size(const GeneralCommitment &commitment)
{
    size_t total = 0;
    for (const auto &chunk : commitment.chunks)
    {
        total += ciphertext_size(chunk);
    }
    return total;
}

inline void compute_ring_product(
    ProverParams &pp,
    const std::vector<uint64_t> &f_coeffs,
    const std::vector<uint64_t> &g_coeffs,
    std::vector<uint64_t> &h_coeffs)
{
    if (f_coeffs.size() != g_coeffs.size() || f_coeffs.size() != pp.ntt_ring_ptr->coeff_count())
    {
        throw std::runtime_error("compute_ring_product: input length mismatch");
    }

    h_coeffs = f_coeffs;
    std::vector<uint64_t> g_ntt = g_coeffs;

    seal::util::ntt_negacyclic_harvey(h_coeffs.data(), *pp.ntt_ring_ptr);
    seal::util::ntt_negacyclic_harvey(g_ntt.data(), *pp.ntt_ring_ptr);

    for (size_t i = 0; i < h_coeffs.size(); ++i)
    {
        h_coeffs[i] = mult_mod(h_coeffs[i], g_ntt[i]);
    }

    seal::util::inverse_ntt_negacyclic_harvey(h_coeffs.data(), *pp.ntt_ring_ptr);
}

} // namespace wasp_s_test
