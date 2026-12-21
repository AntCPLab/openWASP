#pragma once

#include <array>
#include <cstdint>
#include <istream>
#include <ostream>
#include <sstream>
#include <string>
#include <zlib.h>

#include "wasp/wasp_g/wasp_g.h"

enum class WaspGProofCompression : uint8_t { none = 0, zlib = 1 };

namespace wasp_g_io_detail {

// Version 1 carries the joint 23-constant layout. No keys, challenges, masks,
// or redundant uncompressed commitments are part of the proof frame.
constexpr size_t header_size = 32;
constexpr size_t field_bytes = 20 * 3 * sizeof(uint64_t);
constexpr size_t max_payload_bytes = 1 << 20;
constexpr char magic[] = "WASPGP01";

template<class Proof>
inline auto columns(Proof &proof) -> std::array<decltype(&proof.ql_z), 20>
{
    return {{&proof.ql_z, &proof.qr_z, &proof.qm_z, &proof.qo_z, &proof.qc_z,
             &proof.sl_z, &proof.sr_z, &proof.so_z,
             &proof.idl_z, &proof.idr_z, &proof.ido_z, &proof.l0_z,
             &proof.wl_z, &proof.wr_z, &proof.wo_z, &proof.perm_z,
             &proof.t_lo_z, &proof.t_mid_z, &proof.t_hi_z, &proof.perm_om_z}};
}

inline void append_u64(std::string &output, uint64_t value)
{
    for (size_t i = 0; i < 8; ++i) output.push_back(static_cast<char>(value >> (8 * i)));
}

inline uint64_t read_u64(const char *input)
{
    uint64_t value = 0;
    for (size_t i = 0; i < 8; ++i)
        value |= uint64_t(static_cast<unsigned char>(input[i])) << (8 * i);
    return value;
}

inline std::string read_exact(std::istream &input, size_t size)
{
    std::string result(size, '\0');
    input.read(result.data(), static_cast<std::streamsize>(size));
    if (!input) throw std::invalid_argument("truncated WASP-G proof");
    return result;
}

inline bool valid_ciphertext_shape(const seal::Ciphertext &ct)
{
    return ct.size() == 2 && ct.poly_modulus_degree() == 8192 &&
           ct.coeff_modulus_size() == 2 && !ct.is_ntt_form();
}

} // namespace wasp_g_io_detail

// Compression is a separate transport step, outside prover()/verify() timing.
inline size_t save_wasp_g_proof(
    const PlonkProof &proof, std::ostream &output,
    WaspGProofCompression compression = WaspGProofCompression::zlib)
{
    using namespace wasp_g_io_detail;
    if (compression != WaspGProofCompression::none && compression != WaspGProofCompression::zlib)
        throw std::invalid_argument("unsupported WASP-G proof compression");
    if (proof.packed_opening.packed_ciphertexts.size() != 1 ||
        !valid_ciphertext_shape(proof.packed_opening.packed_ciphertexts[0]))
        throw std::invalid_argument("invalid WASP-G packed proof shape");
    std::string payload;
    payload.reserve(field_bytes + 262257);
    for (const auto *column : columns(proof))
    {
        if (column->size() != 3) throw std::invalid_argument("invalid WASP-G opening count");
        for (uint64_t value : *column)
        {
            if (value >= PR) throw std::invalid_argument("noncanonical WASP-G opening value");
            append_u64(payload, value);
        }
    }
    std::ostringstream ciphertext_stream(std::ios::out | std::ios::binary);
    proof.packed_opening.packed_ciphertexts[0].save(ciphertext_stream, seal::compr_mode_type::none);
    payload += ciphertext_stream.str();
    if (payload.size() > max_payload_bytes) throw std::invalid_argument("WASP-G proof too large");
    const size_t raw_size = payload.size();
    std::string body;
    if (compression == WaspGProofCompression::zlib)
    {
        uLongf size = compressBound(static_cast<uLong>(payload.size()));
        body.resize(size);
        const int status = compress2(reinterpret_cast<Bytef *>(body.data()), &size,
            reinterpret_cast<const Bytef *>(payload.data()), static_cast<uLong>(payload.size()), 6);
        if (status != Z_OK) throw std::runtime_error("WASP-G proof compression failed");
        body.resize(size);
    }
    else body = std::move(payload);
    std::string header(magic, 8);
    header.push_back(static_cast<char>(compression));
    header.resize(16, '\0');
    append_u64(header, raw_size);
    append_u64(header, body.size());
    output.write(header.data(), static_cast<std::streamsize>(header.size()));
    output.write(body.data(), static_cast<std::streamsize>(body.size()));
    if (!output) throw std::ios_base::failure("cannot write WASP-G proof");
    return header.size() + body.size();
}

inline PlonkProof load_wasp_g_proof(std::istream &input, const seal::SEALContext &context)
{
    using namespace wasp_g_io_detail;
    const std::string header = read_exact(input, header_size);
    if (header.compare(0, 8, magic, 8) != 0)
        throw std::invalid_argument("unsupported WASP-G proof version");
    for (size_t i = 9; i < 16; ++i)
        if (header[i] != 0) throw std::invalid_argument("invalid WASP-G reserved header bytes");
    const auto mode = static_cast<WaspGProofCompression>(static_cast<unsigned char>(header[8]));
    if (mode != WaspGProofCompression::none && mode != WaspGProofCompression::zlib)
        throw std::invalid_argument("unsupported WASP-G proof compression");
    const uint64_t raw_size = read_u64(header.data() + 16);
    const uint64_t body_size = read_u64(header.data() + 24);
    if (raw_size <= field_bytes || raw_size > max_payload_bytes || body_size == 0 ||
        body_size > compressBound(max_payload_bytes) ||
        (mode == WaspGProofCompression::none && body_size != raw_size))
        throw std::invalid_argument("invalid WASP-G proof length");
    std::string body = read_exact(input, static_cast<size_t>(body_size));
    std::string payload;
    if (mode == WaspGProofCompression::zlib)
    {
        payload.resize(static_cast<size_t>(raw_size));
        z_stream stream{};
        stream.next_in = reinterpret_cast<Bytef *>(body.data());
        stream.avail_in = static_cast<uInt>(body.size());
        stream.next_out = reinterpret_cast<Bytef *>(payload.data());
        stream.avail_out = static_cast<uInt>(payload.size());
        if (inflateInit(&stream) != Z_OK) throw std::runtime_error("cannot initialize proof decompression");
        const int status = inflate(&stream, Z_FINISH);
        const bool complete = status == Z_STREAM_END && stream.total_in == body_size && stream.total_out == raw_size;
        inflateEnd(&stream);
        if (!complete) throw std::invalid_argument("invalid compressed WASP-G proof");
    }
    else payload = std::move(body);
    PlonkProof proof;
    size_t offset = 0;
    for (auto *column : columns(proof))
    {
        column->resize(3);
        for (auto &value : *column)
        {
            value = read_u64(payload.data() + offset);
            offset += sizeof(uint64_t);
            if (value >= PR) throw std::invalid_argument("noncanonical WASP-G opening value");
        }
    }
    std::istringstream ciphertext_stream(payload.substr(offset), std::ios::in | std::ios::binary);
    seal::Serialization::SEALHeader seal_header;
    seal::Serialization::LoadHeader(ciphertext_stream, seal_header);
    if (seal_header.compr_mode != seal::compr_mode_type::none || seal_header.size != payload.size() - offset)
        throw std::invalid_argument("invalid WASP-G ciphertext frame");
    ciphertext_stream.seekg(0);
    seal::Ciphertext ct;
    ct.load(context, ciphertext_stream);
    if (!valid_ciphertext_shape(ct)) throw std::invalid_argument("invalid WASP-G packed ciphertext");
    proof.packed_opening.packed_ciphertexts.push_back(std::move(ct));
    return proof;
}
