#include "wasp/wasp_g/wasp_g_io.h"
#include "wasp/test/wasp_g/wasp_g_fixtures.h"
#include <stdexcept>

namespace {
void require(bool condition, const char *message)
{
    if (!condition) throw std::runtime_error(message);
}
void put_u64(std::string &bytes, size_t offset, uint64_t value)
{
    for (size_t i = 0; i < 8; ++i) bytes[offset + i] = static_cast<char>(value >> (8 * i));
}
}

int main()
{
    try {
        Circuit circuit;
        build_circuit(16, 1, 8, 8, circuit);
        auto witness = make_demo_witness(circuit);
        auto params = setup(4);
        CRSP pk; CRSV vk; FSCh challenges;
        setup_zk(std::move(circuit), params, pk, vk, challenges);
        auto proof = prover(pk, params.pp, witness, challenges);
        require(proof.packed_opening.packed_ciphertexts.size() == 1, "joint proof must have one ciphertext");

        std::string raw, compressed;
        for (auto mode : {WaspGProofCompression::none, WaspGProofCompression::zlib}) {
            std::ostringstream output(std::ios::out | std::ios::binary);
            const size_t bytes = save_wasp_g_proof(proof, output, mode);
            require(bytes == output.str().size(), "proof byte count differs from bytes written");
            std::istringstream input(output.str(), std::ios::in | std::ios::binary);
            auto decoded = load_wasp_g_proof(input, params.vp.bgv_context);
            const auto before = wasp_g_io_detail::columns(proof);
            const auto after = wasp_g_io_detail::columns(decoded);
            for (size_t i = 0; i < before.size(); ++i)
                require(*before[i] == *after[i], "opened values changed in serialization");
            std::ostringstream original_ct, decoded_ct;
            proof.packed_opening.packed_ciphertexts[0].save(original_ct, seal::compr_mode_type::none);
            decoded.packed_opening.packed_ciphertexts[0].save(decoded_ct, seal::compr_mode_type::none);
            require(original_ct.str() == decoded_ct.str(), "ciphertext changed in serialization");
            auto vp = params.vp; // Isolated assertions on the same proof, not fresh proofs with reused masks.
            require(verify(vk, vp, decoded, challenges), "serialized joint proof rejected");
            require(vp.counter == params.pp.counter, "serialized proof consumed wrong correlations");
            (mode == WaspGProofCompression::none ? raw : compressed) = output.str();
        }
        require(compressed.size() < 128 * 1024, "compressed proof exceeds expected 128 KiB envelope");
        require(compressed.size() * 5 < raw.size() * 3, "compression did not reduce the proof");
        auto rejects = [&](const std::string &bytes) {
            bool threw = false;
            try {
                std::istringstream input(bytes, std::ios::in | std::ios::binary);
                (void)load_wasp_g_proof(input, params.vp.bgv_context);
            } catch (const std::exception &) { threw = true; }
            require(threw, "malformed proof frame accepted");
        };
        rejects(compressed.substr(0, 31));
        rejects(compressed.substr(0, compressed.size() - 1));
        auto altered = compressed; altered[7] = '0'; rejects(altered);
        altered = compressed; altered[8] = 9; rejects(altered);
        altered = compressed; altered[9] = 1; rejects(altered);
        altered = compressed; put_u64(altered, 16, uint64_t(1) << 40); rejects(altered);
        altered = compressed; put_u64(altered, 24, uint64_t(1) << 40); rejects(altered);
        altered = compressed; altered[altered.size() / 2] ^= 1; rejects(altered);
        altered = compressed; altered.push_back('x'); put_u64(altered, 24, altered.size() - 32); rejects(altered);
        altered = raw; put_u64(altered, 32, PR); rejects(altered);
        altered = raw; put_u64(altered, 16, raw.size()); rejects(altered);
        // Embedded SEAL header length must match the bounded ciphertext payload.
        altered = raw; put_u64(altered, 32 + wasp_g_io_detail::field_bytes + 8, uint64_t(1) << 40); rejects(altered);

        // The main and shifted equations cannot exchange quotient/MAC positions.
        std::vector<uint64_t> constants;
        require(decode_opening_groups(params.vp, proof.packed_opening,
                    PlonkProof::packed_value_count, constants), "joint constants could not be decoded");
        auto swapped = proof;
        seal::Plaintext delta;
        delta.resize(params.vp.slots);
        const size_t stride = params.vp.slots / 32;
        for (size_t i : {size_t(19), size_t(20)}) {
            delta[i * stride] = add_mod(constants[i + 2], PR - constants[i]);
            delta[(i + 2) * stride] = add_mod(constants[i], PR - constants[i + 2]);
        }
        params.vp.evaluator_ptr->add_plain_inplace(swapped.packed_opening.packed_ciphertexts[0], delta);
        auto vp = params.vp;
        require(!verify(vk, vp, swapped, challenges), "swapped opening groups accepted");
        require(vp.counter == params.vp.counter, "failed grouped proof consumed correlations");
        std::cout << "WASP-G proof I/O passed: raw=" << raw.size()
                  << " bytes, compressed=" << compressed.size() << " bytes\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
