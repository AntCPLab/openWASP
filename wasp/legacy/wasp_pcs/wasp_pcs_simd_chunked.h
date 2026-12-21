#pragma once

#include <vector>
#include <stdexcept>
#include <random>
#include "wasp/legacy/wasp_pcs/wasp_pcs_simd.h"


using std::vector;
using uint64 = uint64_t;

// ====================== Utility Structure Definitions ======================

// Describes position of a polynomial in original families:
// families[family_idx].polys[poly_idx]
struct PolyPos {
    size_t family_idx;
    size_t poly_idx;
};

// Global polynomial universe: assigns a global index to each polynomial and generates a gamma for it.
struct PolyUniverse {
    // global_poly_idx -> (family_idx, poly_idx_in_family)
    vector<PolyPos> index_to_pos;

    // gamma[global_poly_idx]
    vector<uint64> gammas;
};

// Commit "chunk": contains several polynomials in one block (number <= slots)
struct CommitChunk {
    // Coefficients of polynomials to commit in this chunk [num_poly_in_chunk][deg+1]
    vector<vector<uint64>> polys;

    // polys[k] corresponds to global polynomial index
    vector<size_t> global_poly_indices;
};

// Commit results for multiple chunks
struct CommitResult {
    vector<seal::Ciphertext> commitments;      // One commitment per chunk
    vector<vector<uint64>> macp_f_vec;         // One MAC vector per chunk
    vector<CommitChunk> chunks;                // Chunk info, for open / verify
};

// Information after open operation
struct OpenResult {
    // f_z_vec_chunks[ci][p] = Value at evaluation point z of p-th polynomial in chunk ci
    vector<vector<uint64>> f_z_vec_chunks;

    seal::Ciphertext quotient;
    seal::Ciphertext macp_zero;
    vector<uint64> macp_q;
};

// ====================== Utility Functions ======================

// Builds "global polynomial universe", globally numbering all families[family][poly] and generating gamma
//
// families: [family_idx][poly_idx][coeff]
// t: Modulus (pp.t)
// e1: Existing random engine
inline PolyUniverse build_poly_universe(
    const vector<vector<vector<uint64>>> &families,
    uint64 t,
    std::default_random_engine &e1
) {
    PolyUniverse uni;
    std::uniform_int_distribution<uint64> uniform_num(0, t - 1);

    for (size_t fi = 0; fi < families.size(); ++fi) {
        const auto &fam = families[fi];  // [poly][coeff]
        for (size_t pi = 0; pi < fam.size(); ++pi) {
            uni.index_to_pos.push_back(PolyPos{fi, pi});
            uni.gammas.push_back(mod(uniform_num(e1)));
        }
    }
    return uni;
}

// Linearly arranges all polynomials in families by slots and chunks:
// Each CommitChunk's polys.size() <= slots
inline vector<CommitChunk> make_chunks_by_slots(
    const vector<vector<vector<uint64>>> &families, // [family][poly][coeff]
    size_t slots
) {
    vector<CommitChunk> chunks;

    CommitChunk cur;
    cur.polys.reserve(slots);
    cur.global_poly_indices.reserve(slots);

    size_t global_idx = 0;
    for (size_t fi = 0; fi < families.size(); ++fi) {
        const auto &fam = families[fi];
        for (size_t pi = 0; pi < fam.size(); ++pi, ++global_idx) {
            if (cur.polys.size() == slots) {
                chunks.push_back(std::move(cur));
                cur = CommitChunk{};
                cur.polys.reserve(slots);
                cur.global_poly_indices.reserve(slots);
            }
            cur.polys.push_back(fam[pi]);
            cur.global_poly_indices.push_back(global_idx);
        }
    }

    if (!cur.polys.empty()) {
        chunks.push_back(std::move(cur));
    }

    return chunks;
}

// ====================== Upper Layer Commit Wrapper ======================
//
// Input:
//   families: [family][poly][coeff], e.g., {f_vec, g_vec, h_vec}
// Output:
//   CommitResult: Contains chunked commitments / macp_f_vec / chunks
inline CommitResult commit_polys_by_chunks(
    ProverParams &pp,
    const vector<vector<vector<uint64>>> &families // [family][poly][coeff]
) {
    CommitResult res;

    // 1. Chunk by slots
    res.chunks = make_chunks_by_slots(families, pp.slots);

    // 2. Call lower-level commit for each chunk
    for (auto &chunk : res.chunks) {
        seal::Ciphertext c;
        vector<uint64> mac_f;

        // chunk.polys: [num_poly_in_chunk][coeff], matches original commit interface
        // Note: commit interface is not const, so const_cast is used here
        commit(pp,
               reinterpret_cast<vector<vector<uint64>>&>(chunk.polys),
               c, mac_f);

        res.commitments.push_back(std::move(c));
        res.macp_f_vec.push_back(std::move(mac_f));
    }

    return res;
}

// ====================== Upper Layer Open Wrapper ======================
//
// Input:
//   pp: ProverParams
//   commit_res: result from commit_polys_by_chunks
//   uni: contains gamma for each polynomial (global_gamma)
//   z: evaluation point
//
// Output:
//   OpenResult: f_z_vec_chunks / quotient / macp_zero / macp_q
//
// Explanation:
//   - Uses chunk as outermost dimension for batch_open:
//       f_coeffs[chunk_idx] = chunks[chunk_idx].polys
//   - Constructs equivalent gamma_chunk[chunk_idx] = Σ_gamma_of_polys_in_chunk for each chunk
inline OpenResult open_polys_by_chunks(
    ProverParams &pp,
    const CommitResult &commit_res,
    const PolyUniverse &uni,
    uint64 z
) {
    OpenResult orst;
    size_t num_chunks = commit_res.chunks.size();
    if (num_chunks == 0) {
        throw std::runtime_error("open_polys_by_chunks: no chunks");
    }

    // 1. Construct f_coeffs: f_coeffs[ci] = chunks[ci].polys
    vector<vector<vector<uint64>>> f_coeffs(num_chunks);
    for (size_t ci = 0; ci < num_chunks; ++ci) {
        f_coeffs[ci] = commit_res.chunks[ci].polys;
    }

    // 2. Construct gamma_chunk[ci] = Σ_{g_idx in chunk ci} gamma[g_idx]
    vector<uint64> gammas_chunk(num_chunks, 0);
    for (size_t ci = 0; ci < num_chunks; ++ci) {
        uint64 acc = 0;
        for (auto g_idx : commit_res.chunks[ci].global_poly_indices) {
            acc = add_mod(acc, uni.gammas[g_idx]);
        }
        gammas_chunk[ci] = acc;
    }

    // 3. Use existing batch_open
    vector<vector<uint64>> f_z_vec_chunks;
    batch_open(
        pp,
        f_coeffs,
        z,
        f_z_vec_chunks,             // Output: [chunk][num_poly_in_chunk]
        gammas_chunk,
        orst.quotient,
        orst.macp_zero,
        commit_res.macp_f_vec,      // One macp_f per chunk
        orst.macp_q
    );

    orst.f_z_vec_chunks = std::move(f_z_vec_chunks);
    return orst;
}

// ====================== Upper Layer Verify Wrapper ======================
//
// Packs open result f_z_vec_chunks into value_vec[chunk][slots],
// fills first num_poly_in_chunk slots with corresponding f(z), remaining slots with 0, then calls existing batch_verify.
inline vector<vector<uint64>> pack_values_for_verify(
    const CommitResult &commit_res,
    const vector<vector<uint64>> &f_z_vec_chunks, // [chunk][num_poly_in_chunk]
    size_t slots
) {
    size_t num_chunks = commit_res.chunks.size();
    if (f_z_vec_chunks.size() != num_chunks) {
        throw std::runtime_error("pack_values_for_verify: f_z_vec_chunks size mismatch");
    }

    vector<vector<uint64>> value_vec(num_chunks);

    for (size_t ci = 0; ci < num_chunks; ++ci) {
        const auto &chunk = commit_res.chunks[ci];
        size_t num_poly_in_chunk = chunk.polys.size();
        if (num_poly_in_chunk > slots) {
            throw std::runtime_error("pack_values_for_verify: num_poly_in_chunk > slots");
        }
        if (f_z_vec_chunks[ci].size() != num_poly_in_chunk) {
            throw std::runtime_error("pack_values_for_verify: f_z_vec_chunks[ci] size mismatch");
        }

        value_vec[ci].assign(slots, 0);
        for (size_t p = 0; p < num_poly_in_chunk; ++p) {
            value_vec[ci][p] = f_z_vec_chunks[ci][p];
        }
    }
    return value_vec;
}

// Wrapper used at Verifier side:
//   - Recompute gammas_chunk based on uni.gammas and chunk.global_poly_indices
//   - Pack f_z into value_vec
//   - Call batch_verify
inline bool verify_polys_by_chunks(
    VerifierParams &vp,
    const CommitResult &commit_res,
    const PolyUniverse &uni,
    const OpenResult &orst,
    uint64 z   // Evaluation point (should match Prover side)
) {
    size_t num_chunks = commit_res.chunks.size();
    if (num_chunks == 0) {
        std::cout << "verify_polys_by_chunks: no chunks\n";
        return false;
    }

    // 1. Reconstruct gammas_chunk
    vector<uint64> gammas_chunk(num_chunks, 0);
    for (size_t ci = 0; ci < num_chunks; ++ci) {
        uint64 acc = 0;
        for (auto g_idx : commit_res.chunks[ci].global_poly_indices) {
            acc = add_mod(acc, uni.gammas[g_idx]);
        }
        gammas_chunk[ci] = acc;
    }

    // 2. Pack f(z) as value_vec
    auto value_vec = pack_values_for_verify(
        commit_res,
        orst.f_z_vec_chunks,
        vp.slots
    );

    // 3. Call existing batch_verify
    bool ok = batch_verify(
        vp,
        commit_res.commitments,
        const_cast<seal::Ciphertext&>(orst.quotient),
        value_vec,
        z,
        gammas_chunk,
        const_cast<seal::Ciphertext&>(orst.macp_zero)
    );

    return ok;
}