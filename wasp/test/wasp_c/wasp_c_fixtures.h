#pragma once
#include "wasp/wasp_c/wasp_c.h"

struct SatisfiableTestInstance {
    SparseMat flat_matrix;
    std::vector<std::vector<uint64_t>> witness_evals;
};

inline SatisfiableTestInstance build_toy_local_shift_instance(
    size_t num_blocks,
    size_t B,
    std::mt19937_64& eng
) {
    if (num_blocks == 0 || (num_blocks & (num_blocks - 1))) {
        throw std::invalid_argument("num_blocks must be a power of two");
    }
    if (B == 0 || (B & (B - 1))) {
        throw std::invalid_argument("B must be a power of two");
    }

    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    SatisfiableTestInstance out;
    out.witness_evals.assign(num_blocks, std::vector<uint64_t>(B, 0));

    // Build a permutation-style local-shift instance.
    // Each source block contributes to one target block, so |K| remains B.
    std::vector<uint64_t> base_row(B, 0);
    for (size_t i = 0; i < B; ++i) {
        base_row[i] = mod(uniform_num(eng));
    }
    for (size_t block = 0; block < num_blocks; ++block) {
        for (size_t x = 0; x < B; ++x) {
            out.witness_evals[block][x] = base_row[(x + B - (block % B)) % B];
        }
    }

    out.flat_matrix.reserve(num_blocks * B);
    for (size_t target_block = 0; target_block < num_blocks; ++target_block) {
        for (size_t y = 0; y < B; ++y) {
            size_t src_block = (target_block + 1) % num_blocks;
            size_t row_shift = target_block + 1 == num_blocks
                ? (B - ((num_blocks - 1) % B)) % B
                : 1;
            size_t src_row = (y + row_shift) % B;
            out.flat_matrix.push_back(SparseEntry{
                .col = static_cast<uint64_t>(src_block * B + src_row),
                .val = 1
            });
        }
    }

    return out;
}


inline void print_wire_proof_size(const ProofWireConsist &proof, size_t num_w) {
    std::stringstream ss;
    double online_bytes = 0.0;

    const size_t matrix_poly_count = num_w * 4;
    size_t covered_matrix_polys = 0;
    for (size_t i = 0; i < proof.simd_commitment.chunks.size(); ++i) {
        ss.str(""); ss.clear();
        proof.simd_commitment.chunks[i].save(ss);
        if (proof.simd_commitment.poly_count > num_w &&
            covered_matrix_polys < matrix_poly_count) {
            covered_matrix_polys += proof.simd_commitment.chunk_sizes[i];
        } else {
            online_bytes += ss.str().size();
        }
    }

    for (const auto &commitment : proof.opt_commitments) {
        ss.str(""); ss.clear();
        commitment.save(ss);
        online_bytes += ss.str().size();
    }

    ss.str(""); ss.clear();
    proof.opt_macp_zero.save(ss);
    online_bytes += ss.str().size();

    ss.str(""); ss.clear();
    proof.opt_open_proof.save(ss);
    online_bytes += ss.str().size();

    ss.str(""); ss.clear();
    proof.simd_macp_zero.save(ss);
    online_bytes += ss.str().size();

    ss.str(""); ss.clear();
    proof.simd_open_proof.save(ss);
    online_bytes += ss.str().size();

    online_bytes += proof.f0_vals.size() * sizeof(uint64_t);
    online_bytes += proof.w_beta_vals.size() * sizeof(uint64_t);

    size_t fz_bytes = 0;
    for (auto &row : proof.opt_f_z_vec) {
        fz_bytes += row.size() * sizeof(uint64_t);
    }
    for (const auto &row : proof.simd_f_z_vec) {
        fz_bytes += row.size() * sizeof(uint64_t);
    }
    online_bytes += fz_bytes;

    std::cout << "Online size = " << online_bytes / 1024.0 << " KB" << std::endl;
    
}
