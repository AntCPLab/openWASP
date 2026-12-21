#pragma once

#include <algorithm>

#include "wasp/wasp_pcs/wasp_pcs_simd.h"

struct GeneralCommitment
{
    std::vector<seal::Ciphertext> chunks;
    std::vector<size_t> chunk_sizes;
    size_t poly_count = 0;
    size_t coeff_count = 0;
};

struct GeneralBatchOpenPrefix
{
    size_t poly_count = 0;
    size_t coeff_count = 0;
    std::vector<std::vector<uint64_t>> f_z_vec;
    std::vector<uint64_t> F_coeffs;
    uint64_t macp_f_merged = 0;
};

inline params general_setup(uint64_t poly_deg, uint64_t poly_num, uint64_t extra_commitments = 1)
{
    constexpr uint64_t log_slots = 13;
    constexpr uint64_t slots = 1ULL << log_slots;
    uint64_t commit_chunks = (poly_num + slots - 1) / slots;
    return setup(poly_deg, commit_chunks + extra_commitments);
}

inline size_t check_general_pcs_input(
    const ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_vec)
{
    if (f_vec.empty())
    {
        throw std::runtime_error("empty f_vec");
    }

    size_t max_coeff_count = 0;
    for (size_t i = 0; i < f_vec.size(); ++i)
    {
        if (f_vec[i].empty())
        {
            throw std::runtime_error("empty polynomial");
        }
        max_coeff_count = std::max(max_coeff_count, f_vec[i].size());
    }
    if (max_coeff_count > pp.lambda_cph_list.size())
    {
        throw std::runtime_error("polynomial degree exceeds setup poly_deg");
    }

    return max_coeff_count;
}

inline std::vector<std::vector<uint64_t>> pad_general_pcs_block(
    std::vector<std::vector<uint64_t>>::const_iterator begin,
    std::vector<std::vector<uint64_t>>::const_iterator end,
    size_t coeff_count)
{
    std::vector<std::vector<uint64_t>> block;
    block.reserve(static_cast<size_t>(end - begin));
    for (auto it = begin; it != end; ++it)
    {
        block.emplace_back(*it);
        block.back().resize(coeff_count, 0);
    }
    return block;
}

inline void commit_general_block_view(
    ProverParams &pp,
    std::vector<std::vector<uint64_t>>::const_iterator begin,
    std::vector<std::vector<uint64_t>>::const_iterator end,
    size_t coeff_count,
    seal::Ciphertext &commitment,
    std::vector<uint64_t> &macp_f)
{
    const size_t num_poly = static_cast<size_t>(end - begin);
    if (num_poly == 0)
    {
        throw std::runtime_error("empty commit block");
    }
    if (num_poly > pp.slots)
    {
        throw std::runtime_error("num_poly exceeds slots; need batching by blocks");
    }

    seal::Plaintext f_plain;
    seal::Plaintext f_plain_ntt;
    bool acc_initialized = false;
    std::vector<uint64_t> line(pp.slots, 0);

    for (size_t i = 0; i < coeff_count; ++i)
    {
        bool all_zero = true;
        size_t j = 0;
        for (auto it = begin; it != end; ++it, ++j)
        {
            line[j] = i < it->size() ? (*it)[i] : 0;
            all_zero = all_zero && line[j] == 0;
        }
        if (all_zero)
        {
            continue;
        }

        pp.encoder_ptr->encode(line, f_plain);
        pp.evaluator_ptr->transform_to_ntt(
            f_plain,
            pp.lambda_cph_ntt_list[i].parms_id(),
            f_plain_ntt
        );

        seal::Ciphertext temp;
        pp.evaluator_ptr->multiply_plain(pp.lambda_cph_ntt_list[i], f_plain_ntt, temp);

        if (!acc_initialized)
        {
            commitment = temp;
            acc_initialized = true;
        }
        else
        {
            pp.evaluator_ptr->add_inplace(commitment, temp);
        }
    }

    if (!acc_initialized)
    {
        pp.encryptor_ptr->encrypt_zero_symmetric(commitment);
    }
    else if (commitment.is_ntt_form())
    {
        pp.evaluator_ptr->transform_from_ntt_inplace(commitment);
    }

    seal::Plaintext mask_plain;
    if ((pp.voleu.size() - pp.counter) < pp.slots)
    {
        throw std::runtime_error("empty vole triples!");
    }

    std::vector<uint64_t> sub_vec(pp.voleu.begin() + pp.counter,
                                  pp.voleu.begin() + pp.counter + pp.slots);
    pp.encoder_ptr->encode(sub_vec, mask_plain);
    pp.evaluator_ptr->sub_plain_inplace(commitment, mask_plain);

    std::vector<uint64_t> sub_volew(pp.volew.begin() + pp.counter,
                                    pp.volew.begin() + pp.counter + pp.slots);
    macp_f = std::move(sub_volew);
    pp.counter += pp.slots;
}

inline void general_commit(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_vec,
    GeneralCommitment &commitment,
    std::vector<std::vector<uint64_t>> &macp_f_chunks)
{
    size_t coeff_count = check_general_pcs_input(pp, f_vec);

    commitment = GeneralCommitment{};
    commitment.poly_count = f_vec.size();
    commitment.coeff_count = coeff_count;
    macp_f_chunks.clear();

    for (size_t start = 0; start < f_vec.size(); start += pp.slots)
    {
        size_t end = std::min(start + pp.slots, f_vec.size());
        seal::Ciphertext block_commitment;
        std::vector<uint64_t> block_macp;
        commit_general_block_view(
            pp,
            f_vec.begin() + start,
            f_vec.begin() + end,
            coeff_count,
            block_commitment,
            block_macp);

        commitment.chunks.push_back(std::move(block_commitment));
        commitment.chunk_sizes.push_back(end - start);
        macp_f_chunks.push_back(std::move(block_macp));
    }
}

inline void general_batch_open(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &gammas,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    const std::vector<std::vector<uint64_t>> &macp_f_chunks,
    std::vector<uint64_t> &macp_q)
{
    size_t coeff_count = check_general_pcs_input(pp, f_coeffs);
    if (z_vec.empty())
    {
        throw std::runtime_error("empty z_vec");
    }
    if (z_vec.size() > pp.slots)
    {
        throw std::runtime_error("too many opening points for one quotient commitment");
    }
    if (gammas.size() < f_coeffs.size())
    {
        throw std::runtime_error("not enough gammas");
    }

    size_t expected_chunks = (f_coeffs.size() + pp.slots - 1) / pp.slots;
    if (macp_f_chunks.size() != expected_chunks)
    {
        throw std::runtime_error("macp_f_chunks size does not match polynomial chunks");
    }

    size_t poly_num = f_coeffs.size();
    size_t point_num = z_vec.size();

    f_z_vec.assign(poly_num, std::vector<uint64_t>(point_num, 0));
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < point_num; ++j)
        {
            f_z_vec[i][j] = eval_poly(f_coeffs[i], z_vec[j]);
        }
    }

    std::vector<uint64_t> F_coeffs(coeff_count, 0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t k = 0; k < f_coeffs[i].size(); ++k)
        {
            F_coeffs[k] = add_mod(F_coeffs[k], mult_mod(gammas[i], f_coeffs[i][k]));
        }
    }

    size_t q_coeff_count = std::max<size_t>(1, coeff_count - 1);
    std::vector<std::vector<uint64_t>> qj_list(point_num, std::vector<uint64_t>(q_coeff_count, 0));
    if (coeff_count > 1)
    {
        for (size_t j = 0; j < point_num; ++j)
        {
            uint64_t zj = z_vec[j];
            auto &qj = qj_list[j];
            qj[q_coeff_count - 1] = F_coeffs[coeff_count - 1];
            for (int k = static_cast<int>(q_coeff_count) - 1; k >= 1; --k)
            {
                qj[k - 1] = add_mod(F_coeffs[k], mult_mod(qj[k], zj));
            }
        }
    }

    commit(pp, qj_list, quotient, macp_q);

    uint64_t macp_f_merged = mod(0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        size_t chunk_idx = i / pp.slots;
        size_t slot_idx = i % pp.slots;
        if (slot_idx >= macp_f_chunks[chunk_idx].size())
        {
            throw std::runtime_error("invalid macp slot");
        }
        macp_f_merged = add_mod(
            macp_f_merged,
            mult_mod(gammas[i], macp_f_chunks[chunk_idx][slot_idx]));
    }

    seal::Plaintext z_plain;
    pp.encoder_ptr->encode(z_vec, z_plain);

    seal::Ciphertext lam_sub_z;
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);

    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    std::vector<uint64_t> macp_f_merged_vec(point_num, macp_f_merged);
    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f_merged_vec, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}

inline void general_batch_open_with_layout(
    ProverParams &pp,
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const GeneralCommitment &commitment_layout,
    const std::vector<uint64_t> &z_vec,
    std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &gammas,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    const std::vector<std::vector<uint64_t>> &macp_f_chunks,
    std::vector<uint64_t> &macp_q)
{
    size_t coeff_count = check_general_pcs_input(pp, f_coeffs);
    if (z_vec.empty())
    {
        throw std::runtime_error("empty z_vec");
    }
    if (z_vec.size() > pp.slots)
    {
        throw std::runtime_error("too many opening points for one quotient commitment");
    }
    if (gammas.size() < f_coeffs.size())
    {
        throw std::runtime_error("not enough gammas");
    }
    if (commitment_layout.poly_count != f_coeffs.size())
    {
        throw std::runtime_error("commitment layout poly count mismatch");
    }
    if (commitment_layout.chunk_sizes.size() != macp_f_chunks.size())
    {
        throw std::runtime_error("macp_f_chunks size does not match commitment layout");
    }

    size_t poly_num = f_coeffs.size();
    size_t point_num = z_vec.size();

    f_z_vec.assign(poly_num, std::vector<uint64_t>(point_num, 0));
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < point_num; ++j)
        {
            f_z_vec[i][j] = eval_poly(f_coeffs[i], z_vec[j]);
        }
    }

    std::vector<uint64_t> F_coeffs(coeff_count, 0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t k = 0; k < f_coeffs[i].size(); ++k)
        {
            F_coeffs[k] = add_mod(F_coeffs[k], mult_mod(gammas[i], f_coeffs[i][k]));
        }
    }

    size_t q_coeff_count = std::max<size_t>(1, coeff_count - 1);
    std::vector<std::vector<uint64_t>> qj_list(point_num, std::vector<uint64_t>(q_coeff_count, 0));
    if (coeff_count > 1)
    {
        for (size_t j = 0; j < point_num; ++j)
        {
            uint64_t zj = z_vec[j];
            auto &qj = qj_list[j];
            qj[q_coeff_count - 1] = F_coeffs[coeff_count - 1];
            for (int k = static_cast<int>(q_coeff_count) - 1; k >= 1; --k)
            {
                qj[k - 1] = add_mod(F_coeffs[k], mult_mod(qj[k], zj));
            }
        }
    }

    commit(pp, qj_list, quotient, macp_q);

    uint64_t macp_f_merged = mod(0);
    size_t global_poly = 0;
    for (size_t chunk_idx = 0; chunk_idx < commitment_layout.chunk_sizes.size(); ++chunk_idx)
    {
        size_t chunk_size = commitment_layout.chunk_sizes[chunk_idx];
        if (chunk_size > macp_f_chunks[chunk_idx].size())
        {
            throw std::runtime_error("invalid macp chunk size");
        }
        for (size_t slot_idx = 0; slot_idx < chunk_size; ++slot_idx)
        {
            macp_f_merged = add_mod(
                macp_f_merged,
                mult_mod(gammas[global_poly], macp_f_chunks[chunk_idx][slot_idx]));
            ++global_poly;
        }
    }
    if (global_poly != poly_num)
    {
        throw std::runtime_error("commitment layout chunk sizes do not match poly count");
    }

    seal::Plaintext z_plain;
    pp.encoder_ptr->encode(z_vec, z_plain);

    seal::Ciphertext lam_sub_z;
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);

    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    std::vector<uint64_t> macp_f_merged_vec(point_num, macp_f_merged);
    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f_merged_vec, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}

inline GeneralBatchOpenPrefix precompute_general_batch_open_prefix(
    const std::vector<std::vector<uint64_t>> &f_coeffs,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    const std::vector<std::vector<uint64_t>> &macp_f_chunks,
    size_t slots)
{
    if (z_vec.empty())
    {
        throw std::runtime_error("empty z_vec");
    }
    if (gammas.size() < f_coeffs.size())
    {
        throw std::runtime_error("not enough gammas for prefix");
    }

    GeneralBatchOpenPrefix prefix;
    prefix.poly_count = f_coeffs.size();
    prefix.coeff_count = 0;
    for (const auto &poly : f_coeffs)
    {
        if (poly.empty())
        {
            throw std::runtime_error("empty prefix polynomial");
        }
        prefix.coeff_count = std::max(prefix.coeff_count, poly.size());
    }

    const size_t point_num = z_vec.size();
    prefix.f_z_vec.assign(prefix.poly_count, std::vector<uint64_t>(point_num, 0));
    prefix.F_coeffs.assign(prefix.coeff_count, 0);

    for (size_t i = 0; i < prefix.poly_count; ++i)
    {
        const auto& poly = f_coeffs[i];
        const uint64_t gamma = gammas[i];
        std::vector<uint64_t> eval_acc(point_num, 0);
        for (size_t rev = poly.size(); rev-- > 0;)
        {
            const uint64_t coeff = poly[rev];
            prefix.F_coeffs[rev] = add_mod(
                prefix.F_coeffs[rev],
                mult_mod(gamma, coeff));
            for (size_t point = 0; point < point_num; ++point)
            {
                eval_acc[point] = add_mod(
                    mult_mod(eval_acc[point], z_vec[point]),
                    coeff);
            }
        }
        for (size_t point = 0; point < point_num; ++point)
        {
            prefix.f_z_vec[i][point] = eval_acc[point];
        }
    }

    size_t expected_chunks = (prefix.poly_count + slots - 1) / slots;
    if (macp_f_chunks.size() != expected_chunks)
    {
        throw std::runtime_error("prefix macp chunk count mismatch");
    }
    size_t global_poly = 0;
    for (size_t chunk_idx = 0; chunk_idx < macp_f_chunks.size(); ++chunk_idx)
    {
        const size_t chunk_size = std::min(slots, prefix.poly_count - global_poly);
        if (chunk_size > macp_f_chunks[chunk_idx].size())
        {
            throw std::runtime_error("invalid prefix macp chunk size");
        }
        for (size_t slot_idx = 0; slot_idx < chunk_size; ++slot_idx)
        {
            prefix.macp_f_merged = add_mod(
                prefix.macp_f_merged,
                mult_mod(gammas[global_poly], macp_f_chunks[chunk_idx][slot_idx]));
            ++global_poly;
        }
    }
    if (global_poly != prefix.poly_count)
    {
        throw std::runtime_error("prefix macp layout mismatch");
    }

    return prefix;
}

inline void general_batch_open_with_prefix(
    ProverParams &pp,
    const GeneralBatchOpenPrefix &prefix,
    const std::vector<std::vector<uint64_t>> &suffix_coeffs,
    const GeneralCommitment &commitment_layout,
    const std::vector<uint64_t> &z_vec,
    std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &gammas,
    seal::Ciphertext &quotient,
    seal::Ciphertext &macp_zero,
    const std::vector<std::vector<uint64_t>> &macp_f_chunks,
    std::vector<uint64_t> &macp_q)
{
    if (suffix_coeffs.empty())
    {
        throw std::runtime_error("empty suffix_coeffs");
    }
    if (z_vec.empty())
    {
        throw std::runtime_error("empty z_vec");
    }
    if (z_vec.size() > pp.slots)
    {
        throw std::runtime_error("too many opening points for one quotient commitment");
    }

    const size_t suffix_count = suffix_coeffs.size();
    const size_t poly_num = prefix.poly_count + suffix_count;
    const size_t point_num = z_vec.size();
    if (commitment_layout.poly_count != poly_num)
    {
        throw std::runtime_error("commitment layout poly count mismatch");
    }
    if (gammas.size() < poly_num)
    {
        throw std::runtime_error("not enough gammas");
    }

    size_t coeff_count = prefix.coeff_count;
    for (const auto &poly : suffix_coeffs)
    {
        if (poly.empty())
        {
            throw std::runtime_error("empty suffix polynomial");
        }
        coeff_count = std::max(coeff_count, poly.size());
    }
    if (coeff_count > pp.lambda_cph_list.size())
    {
        throw std::runtime_error("polynomial degree exceeds setup poly_deg");
    }

    f_z_vec = prefix.f_z_vec;
    f_z_vec.resize(poly_num, std::vector<uint64_t>(point_num, 0));

    std::vector<uint64_t> F_coeffs = prefix.F_coeffs;
    F_coeffs.resize(coeff_count, 0);

    for (size_t i = 0; i < suffix_count; ++i)
    {
        const size_t global_i = prefix.poly_count + i;
        const auto& poly = suffix_coeffs[i];
        const uint64_t gamma = gammas[global_i];
        std::vector<uint64_t> eval_acc(point_num, 0);
        for (size_t rev = poly.size(); rev-- > 0;) {
            const uint64_t coeff = poly[rev];
            F_coeffs[rev] = add_mod(F_coeffs[rev], mult_mod(gamma, coeff));
            for (size_t point = 0; point < point_num; ++point) {
                eval_acc[point] = add_mod(
                    mult_mod(eval_acc[point], z_vec[point]),
                    coeff
                );
            }
        }
        for (size_t point = 0; point < point_num; ++point) {
            f_z_vec[global_i][point] = eval_acc[point];
        }
    }

    size_t q_coeff_count = std::max<size_t>(1, coeff_count - 1);
    std::vector<std::vector<uint64_t>> qj_list(point_num, std::vector<uint64_t>(q_coeff_count, 0));
    if (coeff_count > 1)
    {
        for (size_t j = 0; j < point_num; ++j)
        {
            uint64_t zj = z_vec[j];
            auto &qj = qj_list[j];
            qj[q_coeff_count - 1] = F_coeffs[coeff_count - 1];
            for (int k = static_cast<int>(q_coeff_count) - 1; k >= 1; --k)
            {
                qj[k - 1] = add_mod(F_coeffs[k], mult_mod(qj[k], zj));
            }
        }
    }

    commit(pp, qj_list, quotient, macp_q);

    if (commitment_layout.chunk_sizes.size() != macp_f_chunks.size())
    {
        throw std::runtime_error("macp_f_chunks size does not match commitment layout");
    }
    uint64_t macp_f_merged = 0;
    size_t global_poly = 0;
    for (size_t chunk_idx = 0; chunk_idx < commitment_layout.chunk_sizes.size(); ++chunk_idx)
    {
        size_t chunk_size = commitment_layout.chunk_sizes[chunk_idx];
        if (chunk_size > macp_f_chunks[chunk_idx].size())
        {
            throw std::runtime_error("invalid macp chunk size");
        }
        for (size_t slot_idx = 0; slot_idx < chunk_size; ++slot_idx)
        {
            macp_f_merged = add_mod(
                macp_f_merged,
                mult_mod(gammas[global_poly], macp_f_chunks[chunk_idx][slot_idx]));
            ++global_poly;
        }
    }
    if (global_poly != poly_num)
    {
        throw std::runtime_error("suffix macp layout mismatch");
    }

    seal::Plaintext z_plain;
    pp.encoder_ptr->encode(z_vec, z_plain);

    seal::Ciphertext lam_sub_z;
    pp.evaluator_ptr->sub_plain(pp.lambda_cph_list[1], z_plain, lam_sub_z);

    seal::Plaintext macp_q_plain;
    pp.encoder_ptr->encode(macp_q, macp_q_plain);

    seal::Ciphertext mq_mul_lam_sub_z;
    pp.evaluator_ptr->multiply_plain(lam_sub_z, macp_q_plain, mq_mul_lam_sub_z);

    std::vector<uint64_t> macp_f_merged_vec(point_num, macp_f_merged);
    seal::Plaintext macp_f_plain;
    pp.encoder_ptr->encode(macp_f_merged_vec, macp_f_plain);
    pp.evaluator_ptr->sub_plain(mq_mul_lam_sub_z, macp_f_plain, macp_zero);
}

inline bool general_batch_verify(
    VerifierParams &vp,
    const GeneralCommitment &commitment,
    const seal::Ciphertext &proof,
    const std::vector<std::vector<uint64_t>> &f_z_vec,
    const std::vector<uint64_t> &z_vec,
    const std::vector<uint64_t> &gammas,
    const seal::Ciphertext &macp_zero,
    const std::vector<std::vector<uint64_t>> &expected_commitment_prefix = {})
{
    if (commitment.chunks.empty() || commitment.chunks.size() != commitment.chunk_sizes.size())
    {
        std::cout << "invalid general commitment\n";
        return false;
    }
    if (f_z_vec.size() != commitment.poly_count || gammas.size() < commitment.poly_count)
    {
        std::cout << "invalid f_z_vec or gammas size\n";
        return false;
    }
    if (z_vec.empty() || z_vec.size() > vp.slots)
    {
        std::cout << "invalid z_vec size\n";
        return false;
    }
    for (size_t i = 0; i < f_z_vec.size(); ++i)
    {
        if (f_z_vec[i].size() != z_vec.size())
        {
            std::cout << "inconsistent f_z_vec point count\n";
            return false;
        }
    }

    if (vp.counter < 0 || expected_commitment_prefix.size() > commitment.chunks.size()) return false;
    size_t checked_count = 0;
    for (size_t i = 0; i < commitment.chunk_sizes.size(); ++i)
    {
        const size_t count = commitment.chunk_sizes[i];
        if (count == 0 || count > vp.slots || checked_count > commitment.poly_count ||
            count > commitment.poly_count - checked_count ||
            (i < expected_commitment_prefix.size() && count != expected_commitment_prefix[i].size()))
            return false;
        checked_count += count;
    }
    if (checked_count != commitment.poly_count) return false;

    size_t start_counter = vp.counter;
    size_t q_base = start_counter + commitment.chunks.size() * vp.slots;
    if (q_base + vp.slots > vp.volev.size())
    {
        std::cout << "VOLE volev insufficient in general_batch_verify\n";
        return false;
    }

    uint64_t K_f_merged = mod(0);
    size_t global_poly = 0;
    for (size_t chunk_idx = 0; chunk_idx < commitment.chunks.size(); ++chunk_idx)
    {
        seal::Plaintext commit_plain;
        vp.decryptor_ptr->decrypt(commitment.chunks[chunk_idx], commit_plain);

        std::vector<uint64_t> decoded;
        vp.encoder_ptr->decode(commit_plain, decoded);
        if (chunk_idx < expected_commitment_prefix.size() &&
            !std::equal(expected_commitment_prefix[chunk_idx].begin(),
                        expected_commitment_prefix[chunk_idx].end(), decoded.begin()))
            return false;

        for (size_t slot_idx = 0; slot_idx < commitment.chunk_sizes[chunk_idx]; ++slot_idx)
        {
            uint64_t K_f = add_mod(
                vp.volev[start_counter + chunk_idx * vp.slots + slot_idx],
                vp.t - mult_mod(vp.Delta, decoded[slot_idx]));
            K_f_merged = add_mod(K_f_merged, mult_mod(gammas[global_poly], K_f));
            ++global_poly;
        }
    }
    if (global_poly != commitment.poly_count)
    {
        std::cout << "commitment chunk sizes do not match poly count\n";
        return false;
    }

    std::vector<uint64_t> value_merged(z_vec.size(), 0);
    for (size_t j = 0; j < z_vec.size(); ++j)
    {
        for (size_t i = 0; i < f_z_vec.size(); ++i)
        {
            value_merged[j] = add_mod(value_merged[j], mult_mod(gammas[i], f_z_vec[i][j]));
        }
    }

    seal::Plaintext proof_plain;
    vp.decryptor_ptr->decrypt(proof, proof_plain);

    std::vector<uint64_t> q_decoded;
    vp.encoder_ptr->decode(proof_plain, q_decoded);

    std::vector<uint64_t> macv_zero(z_vec.size(), 0);
    for (size_t j = 0; j < z_vec.size(); ++j)
    {
        uint64_t K_q = add_mod(
            vp.volev[q_base + j],
            vp.t - mult_mod(vp.Delta, q_decoded[j]));
        uint64_t lambda_minus_z = add_mod(vp.lambda_vec[1], vp.t - z_vec[j]);
        uint64_t K_qn = mult_mod(K_q, lambda_minus_z);
        uint64_t K_fn = add_mod(K_f_merged, mult_mod(vp.Delta, value_merged[j]));
        macv_zero[j] = add_mod(K_qn, vp.t - K_fn);
    }

    seal::Plaintext macp_zero_plain;
    std::vector<uint64_t> macp_zero_vec;
    vp.decryptor_ptr->decrypt(macp_zero, macp_zero_plain);
    vp.encoder_ptr->decode(macp_zero_plain, macp_zero_vec);

    for (size_t j = 0; j < z_vec.size(); ++j)
    {
        if (macp_zero_vec[j] != macv_zero[j])
        {
            std::cout << "check zero failed at point " << j << ": "
                      << macp_zero_vec[j] << " vs " << macv_zero[j] << std::endl;
            return false;
        }
    }

    vp.counter = q_base + vp.slots;
    return true;
}
