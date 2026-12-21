#pragma once
#include "wasp/wasp_pcs/wasp_pcs_simd.h"

// Packed constant item into one ciphertext
// Note: Current implementation only supports packing fewer than N ciphertexts
// Ref: https://github.com/secretflow/spu/blob/feb185aded764a05dbe5e21dc44459bc1d495e3c/src/libspu/mpc/cheetah/rlwe/packlwes.cc
// https://github.com/2646jx/RhombusEnd2End/blob/main/Rhombus/Rhombus/seal_api.cpp #Line 929-1002
// https://eprint.iacr.org/2023/1678.pdf Figure 6.
// https://eprint.iacr.org/2024/1611 Algorithm 1.

void multiply_power_of_x(const seal::Ciphertext &encrypted, seal::Ciphertext &destination,
                         uint64_t exponent_of_x, const seal::SEALContext &context)
{
    if (encrypted.is_ntt_form())
        throw std::invalid_argument("Encrypted cannot be in NTT form");
    auto parms_id = encrypted.parms_id();
    auto context_data_ptr = context.get_context_data(parms_id);
    auto &context_data = *context_data_ptr;
    auto &parms = context_data.parms();

    uint64_t coeff_mod_count = parms.coeff_modulus().size();
    uint64_t coeff_count = parms.poly_modulus_degree();

    uint64_t encrypted_count = encrypted.size();
    destination = encrypted;

    for (size_t i = 0; i < encrypted_count; ++i)
    {
        for (size_t j = 0; j < coeff_mod_count; ++j)
        {
            seal::util::negacyclic_shift_poly_coeffmod(encrypted.data(i) + (j * coeff_count),
                                                       coeff_count, exponent_of_x, parms.coeff_modulus()[j],
                                                       destination.data(i) + (j * coeff_count));
        }
    }
}

void mul_inv_pow2_inplace(seal::Ciphertext &encrypted,
                          const seal::SEALContext &context, uint64_t pack_coeff)
{
    using namespace seal::util;
    int bits = get_power_of_two(pack_coeff);
    if (bits == -1)
        throw std::invalid_argument("pack coeff must be a power of two");
    if (bits == 0)
        return;

    auto context_data_ptr = context.get_context_data(encrypted.parms_id());
    auto &context_data = *context_data_ptr;
    auto &parms = context_data.parms();
    auto &coeff_modulus = parms.coeff_modulus();
    auto coeff_modulus_size = coeff_modulus.size();
    size_t N = parms.poly_modulus_degree();

    std::vector<uint64_t> inv_2_bits_mod_q(coeff_modulus_size);
    for (size_t i = 0; i < coeff_modulus_size; ++i)
    {
        inv_2_bits_mod_q[i] = coeff_modulus[i].value() - (coeff_modulus[i].value() >> bits);
    }

    SEAL_ITERATE(iter(encrypted), encrypted.size(), [&](auto I)
                 { SEAL_ITERATE(iter(I, size_t(0), coeff_modulus), coeff_modulus.size(), [&](auto J)
                                { multiply_poly_scalar_coeffmod(get<0>(J), N, inv_2_bits_mod_q[get<1>(J)], get<2>(J), get<0>(J)); }); });
}

// input ct_list: list of ciphertexts to be packed (size <= N)
// output packed_ct: the packed ciphertext
void packed_cipher(
    const std::vector<seal::Ciphertext> &ct_list, seal::Ciphertext &packed_ct, seal::SEALContext &context, seal::Evaluator &evaluator, seal::GaloisKeys &galois_keys)
{
    auto start = std::chrono::system_clock::now();
    auto context_data_ptr = context.get_context_data(ct_list[0].parms_id());
    size_t N = ct_list[0].poly_modulus_degree();

    size_t ct_num = ct_list.size();
    // check the number of ciphertexts smaller than N
    assert(ct_num > 0);
    assert(ct_num <= N);
    if (ct_num == 1)
    {
        packed_ct = ct_list[0];
        return;
    }
    uint32_t log_pad_rlwe_num = seal::util::get_significant_bit_count(ct_num - 1);
    uint32_t pad_rlwe_num = 1UL << log_pad_rlwe_num;
    std::vector<seal::Ciphertext> temp(pad_rlwe_num >> 1);
    std::vector<seal::Ciphertext> input_temp(ct_num);

    for (size_t i = 0; i < ct_num; i++)
    {
        if (ct_list[i].is_ntt_form())
        {
            evaluator.transform_from_ntt(ct_list[i], input_temp[i]);
        }
        else
        {
            input_temp[i] = ct_list[i];
        }
        mul_inv_pow2_inplace(input_temp[i], context, pad_rlwe_num);
        // Using Modulus Switch
        // evaluator.mod_switch_to_next_inplace(input_temp[i]);
    }

    auto pack_two_rlwes = [&](const seal::Ciphertext &rlwe1, const seal::Ciphertext &rlwe2,
                              bool rlwe2_is_zero, seal::Ciphertext &destination, uint32_t exp_of_x)
    {
        uint32_t N = rlwe1.poly_modulus_degree();
        uint32_t galois_elt = N / exp_of_x + 1;
        seal::Ciphertext temp;
        if (rlwe2_is_zero)
        {
            temp = rlwe1;
            evaluator.apply_galois_inplace(temp, galois_elt, galois_keys);
            evaluator.add(rlwe1, temp, destination);
        }
        else
        {
            // std::cout << galois_keys.has_key(galois_elt) << std::endl;
            seal::Ciphertext temp_add, temp_sub;
            multiply_power_of_x(rlwe2, temp, exp_of_x, context);
            evaluator.add(rlwe1, temp, temp_add);
            evaluator.sub(rlwe1, temp, temp_sub);
            evaluator.apply_galois_inplace(temp_sub, galois_elt, galois_keys);
            evaluator.add(temp_add, temp_sub, destination);
        }
    };

    uint32_t thread_count = 0;
    uint32_t init_exp_of_x = N >> 1;
    for (uint32_t i = 0; i < log_pad_rlwe_num; ++i)
    {
        uint32_t steps_j = pad_rlwe_num >> (i + 1);
        for (uint32_t j = 0; j < steps_j; j++)
        {
            if (i == 0)
            {
                uint32_t rlwe1_index = j;
                uint32_t bit_rev_r1 = seal::util::reverse_bits(rlwe1_index, log_pad_rlwe_num);
                uint32_t rlwe2_index = seal::util::reverse_bits(bit_rev_r1 + 1, log_pad_rlwe_num);
                uint32_t dest_index = bit_rev_r1 >> 1;
                bool is_zero = (rlwe2_index >= ct_num);
                if (is_zero)
                {
                    pack_two_rlwes(std::cref(input_temp[rlwe1_index]),
                                   std::cref(input_temp[rlwe1_index]) /* no use */, is_zero, std::ref(temp[dest_index]), init_exp_of_x);
                }
                else
                {
                    pack_two_rlwes(std::cref(input_temp[rlwe1_index]),
                                   std::cref(input_temp[rlwe2_index]),
                                   is_zero, std::ref(temp[dest_index]), init_exp_of_x);
                }
            }
            else
            {
                pack_two_rlwes(std::cref(temp[j << 1]), std::cref(temp[(j << 1) + 1]),
                               false, std::ref(temp[j]), init_exp_of_x >> i);
            }
        }
    }
    packed_ct = temp[0];

    auto end = std::chrono::system_clock::now();
    auto pack_time = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "Packing Time: " << pack_time << " ms" << std::endl;
}

// ct: the ciphertext to be reduced
// 1. using modulus switch to reduce the size first
// 2. clean unused coefficients by setting them to zero
void reduce_ct_size(seal::Ciphertext &ct, seal::SEALContext &context, seal::Evaluator &evaluator, size_t useful_num, size_t target_mod_size, bool using_mod_switch)
{
    auto start = std::chrono::system_clock::now();
    auto N = ct.poly_modulus_degree();
    std::stringstream ss;

    std::cout << "Before Reduce: size = " << ct.save(ss) / 1024.0 << " KB" << std::endl;

    if (using_mod_switch == true)
    {
        while (context.get_context_data(ct.parms_id())->parms().coeff_modulus().size() > target_mod_size)
        {
            evaluator.mod_switch_to_next_inplace(ct);
        }
    }

    uint32_t log_pad_poly_num = seal::util::get_significant_bit_count(useful_num - 1);
    uint32_t pad_poly_num = 1UL << log_pad_poly_num;
    size_t offset = N / pad_poly_num;

    size_t modulus_size = context.get_context_data(ct.parms_id())->parms().coeff_modulus().size();

    // (\poly(b),\poly(a)) -> m = a \cdot s - b
    // Set unused coefficients in polynomial b to be zero to reduce the size of ciphertext
    for (size_t j = 0; j < modulus_size; ++j)
    {
        for (size_t i = 0; i < N; ++i)
        {
            if ((i % offset != 0) || ((i / offset) >= useful_num))
            {
                ct.data(0)[j * N + i] = 0;
            }
        }
    }
    auto end = std::chrono::system_clock::now();
    auto reduce_time = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "After Reduce: size = " << ct.save(ss) / 1024.0 << " KB" << std::endl;

    std::cout << "Reduce Time: " << reduce_time << " ms" << std::endl;
}

seal::Ciphertext homomorphic_inner_product(
    const std::vector<uint64_t> &a, // A
    const std::vector<uint64_t> &b, // B
    seal::SEALContext &context,
    seal::EncryptorExtended &encryptor,
    seal::Evaluator &evaluator,
    seal::Decryptor &decryptor,
    const seal::SecretKey &sk)
{
    auto &parms = context.first_context_data()->parms();
    size_t N = parms.poly_modulus_degree();
    uint64_t t = parms.plain_modulus().value();

    size_t n = a.size();
    if (b.size() != n)
    {
        throw std::invalid_argument("a and b must have the same length");
    }

    // ========= 1. P_a(X) = sum a_k X^k =========
    seal::Plaintext Pa;
    Pa.resize(N);
    for (size_t i = 0; i < N; ++i)
        Pa[i] = 0;
    for (size_t k = 0; k < n; ++k)
    {
        Pa[k] = a[k] % t; // X^k
    }

    // ========= 2.  P_b(X) = sum (-b_k) X^{N-k} =========
    seal::Plaintext Pb;
    Pb.resize(N);
    for (size_t i = 0; i < N; ++i)
        Pb[i] = 0;
    Pb[0] = b[0] % t;
    for (size_t k = 1; k < n; ++k)
    {
        uint64_t bk_mod = b[k] % t;
        uint64_t neg_bk = (bk_mod == 0 ? 0 : t - bk_mod); // -b_k (mod t)
        size_t idx = (N - k) % N;                         // X^{N-k}
        Pb[idx] = neg_bk;
    }

    // ========= 3. A enc Pa =========
    seal::Ciphertext Ca;
    seal::prng_seed_type public_seed;
    seal::prng_seed_type noise_seed;
    rand_field_element(public_seed.data(), 8);
    rand_field_element(noise_seed.data(), 8);

    encryptor.encrypt_symmetric(
        context,
        sk,
        Pa,
        public_seed,
        noise_seed,
        Ca);

    std::stringstream ss;
    ss.str("");
    Ca.save(ss);
    Ca.load(context, ss);

    // ========= 4. B 进行同态乘法 Cc = Ca * Pb =========
    seal::Ciphertext Cc;
    evaluator.multiply_plain(Ca, Pb, Cc);

    // ========= 5. A dec Cc 得到内积 =========
    return Cc;
}

void test_homomorphic_inner_product()
{
    uint64_t poly_deg = 13;
    params prm = setup(poly_deg, 1);

    auto &pp = prm.pp;
    auto &vp = prm.vp;
    uint64_t t = pp.t;
    size_t N = pp.slots;

    uint64_t poly_num = 11;
    size_t n = N;
    std::vector<std::vector<uint64_t>> a(poly_num, std::vector<uint64_t>(n)), b(poly_num, std::vector<uint64_t>(n));

    std::random_device rdev;
    std::default_random_engine eng(rdev());
    std::uniform_int_distribution<uint64_t> uniform_num(0, PR - 1);

    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < n; ++j)
        {
            a[i][j] = mod(uniform_num(eng));
            b[i][j] = mod(uniform_num(eng));
        }
    }

    // 明文内积
    std::vector<uint64_t> ip_plain(poly_num, 0);
    for (size_t i = 0; i < poly_num; ++i)
    {
        for (size_t j = 0; j < n; ++j)
        {
            __uint128_t tmp = (__uint128_t)a[i][j] * (__uint128_t)b[i][j] + ip_plain[i];
            ip_plain[i] = (uint64_t)(tmp % t);
        }
    }

    // 同态内积
    std::vector<seal::Ciphertext> Cc;
    for (size_t i = 0; i < poly_num; ++i)
    {
        Cc.push_back(homomorphic_inner_product(
            a[i], b[i],
            pp.bgv_context,
            *pp.encryptor_ptr,
            *pp.evaluator_ptr,
            *vp.decryptor_ptr,
            vp.sk));
    }

    /* TO DO: pack_cipher() */
    seal::Ciphertext packed_cipher_ct;
    packed_cipher(Cc, packed_cipher_ct, pp.bgv_context, *pp.evaluator_ptr, pp.galois_keys);

    reduce_ct_size(packed_cipher_ct, pp.bgv_context, *pp.evaluator_ptr, poly_num, /*target modulus size*/ 2, /*using modulus switch*/ true);

    seal::Plaintext Pc;
    vp.decryptor_ptr->decrypt(packed_cipher_ct, Pc);

    uint32_t log_pad_poly_num = seal::util::get_significant_bit_count(poly_num - 1);
    uint32_t pad_poly_num = 1UL << log_pad_poly_num;
    size_t offset = packed_cipher_ct.poly_modulus_degree() / pad_poly_num;

    for (size_t i = 0; i < poly_num; ++i)
    {
        uint64_t ip_he = Pc[i * offset] % t; // 常数项
        if (ip_plain[i] != ip_he)
        {
            std::cerr << "ERROR: inner products do not match!" << std::endl;
            seal::Plaintext tmp;
            vp.decryptor_ptr->decrypt(Cc[i], tmp);
            if (ip_plain[i] == tmp[0])
            {
                std::cout << "[InnerProductTest] t=" << t
                          << " N=" << N
                          << " n=" << n
                          << " ip_plain=" << ip_plain[i]
                          << " ip_he=" << ip_he << std::endl;

                std::cerr << "ERROR: Packing Error" << std::endl;
            }
            return;
        }
    }
    std::cout << "Inner product test passed." << std::endl;
}

int main()
{
    test_homomorphic_inner_product();
    return 0;
}
