#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

// These implementations define overlapping global types, so build one
// executable per setup rather than including them in a single translation unit.
#if WASP_SETUP_VARIANT == 1
#include "wasp/wasp_pcs/wasp_pcs.h"
#elif WASP_SETUP_VARIANT == 2
#include "wasp/wasp_pcs/wasp_pcs_scalar.h"
#elif WASP_SETUP_VARIANT == 3
#include "wasp/wasp_pcs/wasp_pcs_c.h"
#elif WASP_SETUP_VARIANT == 4
#include "wasp/wasp_pcs/wasp_pcs_simd.h"
#elif WASP_SETUP_VARIANT == 5
#include "wasp/wasp_s/wasp_s.h"
using wasp_s::setup_opt_single_q_params;
#else
#error Unsupported WASP_SETUP_VARIANT
#endif

namespace {

struct SetupCiphertextCheck {
    seal::Decryptor &decryptor;
    std::vector<const seal::Ciphertext *> seen;

    void check(const seal::Ciphertext &ciphertext, const std::vector<uint64_t> &expected)
    {
        seal::Plaintext decoded;
        decryptor.decrypt(ciphertext, decoded);
        const size_t size = std::max(decoded.coeff_count(), expected.size());
        for (size_t i = 0; i < size; ++i)
        {
            const uint64_t actual = i < decoded.coeff_count() ? decoded[i] : 0;
            const uint64_t wanted = i < expected.size() ? expected[i] : 0;
            if (actual != wanted)
                throw std::runtime_error("lambda ciphertext decrypts to the wrong polynomial");
        }

        // In BGV, c1 is the public random polynomial a. The original setup
        // reused it (and the noise) for every plaintext under this key.
        const size_t words = ciphertext.poly_modulus_degree() * ciphertext.coeff_modulus_size();
        for (const auto *previous : seen)
        {
            if (std::equal(ciphertext.data(1), ciphertext.data(1) + words, previous->data(1)))
                throw std::runtime_error("setup reused the public encryption randomness");
        }
        seen.push_back(&ciphertext);
    }
};

} // namespace

int main()
{
    try
    {
#if WASP_SETUP_VARIANT <= 3
        // Two full chunks plus four scalar powers: cover both setup loops.
        auto params = setup(14);
        SetupCiphertextCheck check{*params.vp.decryptor_ptr, {}};
        for (size_t i = 0; i < params.pp.lambda_cph_list.size(); ++i)
            check.check(params.pp.lambda_cph_list[i], params.vp.lambda_vec[i]);
        for (size_t i = 0; i < params.pp.lambda_cph_123.size(); ++i)
            check.check(params.pp.lambda_cph_123[i], {params.vp.lambda_vec[0][i]});
#else
        auto params = setup(4, 3);
        SetupCiphertextCheck check{*params.vp.decryptor_ptr, {}};
        for (size_t i = 0; i < params.pp.lambda_cph_list.size(); ++i)
            check.check(params.pp.lambda_cph_list[i], {params.vp.lambda_vec[i]});
#if WASP_SETUP_VARIANT == 5
        // Two chunks also test independent encryptions of the zero padding.
        auto quotient = setup_opt_single_q_params(params.pp, params.vp, params.pp.slots + 1);
        for (size_t chunk = 0; chunk < quotient.lambda_chunks.size(); ++chunk)
        {
            std::vector<uint64_t> expected(params.pp.slots, 0);
            for (size_t i = 0; i < expected.size(); ++i)
            {
                const size_t index = chunk * params.pp.slots + i;
                if (index < params.vp.lambda_vec.size())
                    expected[i] = params.vp.lambda_vec[index];
            }
            check.check(quotient.lambda_chunks[chunk], expected);
        }
        for (size_t i = 0; i < quotient.lambda_cph_0123.size(); ++i)
            check.check(quotient.lambda_cph_0123[i], {params.vp.lambda_vec[i]});
#endif
#endif
        std::cout << "Setup encryption randomness and plaintext checks passed\n";
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
