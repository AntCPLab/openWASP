#include "vole/vole.h"
#include "seal/seal.h"
#include "batch-zk/seal_patch.h"
#include "seal/util/ntt.h"
// Coefficient -> evaluation on H
void coeff_to_eval(
    std::vector<uint64_t> &a,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr)
{
    seal::util::ntt_negacyclic_harvey(a.data(), *ntt_ptr);
}

// Evaluation on H -> coefficient
void eval_to_coeff(
    std::vector<uint64_t> &a,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr)
{
    seal::util::inverse_ntt_negacyclic_harvey(a.data(), *ntt_ptr);
    // size_t last_nz = a.size();
    // cout << "Before trim size = " << last_nz << endl;
    // while (last_nz > 0 && a[last_nz - 1] == 0) {
    //     --last_nz;
    // }
    // a.resize(last_nz);
}

// ============ Polynomial basic operations ============

// N-point Lagrange -> coefficient form (interpolation)
void lagrange_to_coeff(
    const std::vector<uint64_t> &values,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr,
    std::vector<uint64_t> &coeffs)
{
    coeffs = values;
    eval_to_coeff(coeffs, ntt_ptr);
}

// Coefficient form -> N-point Lagrange evaluation
void coeff_to_lagrange(
    const std::vector<uint64_t> &coeffs,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr,
    std::vector<uint64_t> &values)
{
    values.assign(coeffs.size(), 0);
    for (size_t i = 0; i < coeffs.size(); ++i)
        values[i] = coeffs[i];
    coeff_to_eval(values, ntt_ptr);
}

// Extend domain
void extend_domain(
    const std::vector<uint64_t> &eval_n,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_n,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_m,
    std::vector<uint64_t> &eval_m,
    std::vector<uint64_t> &coeff_n)
{
    size_t n = eval_n.size();
    size_t m = 4 * n;
    // 1. eval_n -> coeff_n (size=n)
    coeff_n = eval_n;
    seal::util::inverse_ntt_negacyclic_harvey(coeff_n.data(), *ntt_n);
    // 2. coeff_n -> coeff_m (size=m, padding zeros)
    std::vector<uint64_t> coeff_m(m, 0);
    for (size_t i = 0; i < coeff_n.size() && i < m; ++i)
        coeff_m[i] = coeff_n[i];
    // 3. coeff_m -> eval_m (size=m)
    seal::util::ntt_negacyclic_harvey(coeff_m.data(), *ntt_m);
    eval_m = std::move(coeff_m);
}

// -----------------------------------------------------------------------------
// Polynomial arithmetic
// -----------------------------------------------------------------------------

// Polynomial multiplication using convolution NTT (size automatically extended to power of 2)

// void poly_mul(
//     const std::vector<uint64_t> &A,
//     const std::vector<uint64_t> &B,
//     const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr,
//     std::vector<uint64_t> &C
// ) {
//     size_t degA = A.size();
//     size_t degB = B.size();
//     if (degA == 0 || degB == 0) {
//         C.assign(1, 0);
//         return;
//     }
//     size_t L = 1;
//     while (L < degA + degB - 1) L <<= 1;

//     std::vector<uint64_t> a_pad(L, 0), b_pad(L, 0);
//     for (size_t i = 0; i < degA; ++i) a_pad[i] = A[i];
//     for (size_t i = 0; i < degB; ++i) b_pad[i] = B[i];

//     seal::util::ntt_negacyclic_harvey(a_pad.data(), *ntt_ptr);
//     seal::util::ntt_negacyclic_harvey(b_pad.data(), *ntt_ptr);
//     for (size_t i = 0; i < L; ++i) {
//         a_pad[i] = mult_mod(a_pad[i], b_pad[i]);
//     }
//     seal::util::inverse_ntt_negacyclic_harvey(a_pad.data(), *ntt_ptr);

//     C.assign(degA + degB - 1, 0);
//     for (size_t i = 0; i < C.size(); ++i) C[i] = mod(a_pad[i]);
// }

void poly_mul(
    const std::vector<uint64_t> &A,
    const std::vector<uint64_t> &B,
    const seal::util::Pointer<seal::util::NTTTables> &ntt_ptr,
    std::vector<uint64_t> &C)
{
    size_t degA = A.size();
    size_t degB = B.size();
    if (degA == 0 || degB == 0)
    {
        C.assign(1, 0);
        return;
    }

    // Get NTT length from ntt_ptr (interface name may vary depending on SEAL version)
    size_t n_ntt = ntt_ptr->coeff_count(); // example
    cout << "N: " << n_ntt << endl
         << "degA: " << degA << endl
         << "degB: " << degB << endl;

    // Check if sufficient
    if (degA + degB - 1 > n_ntt)
    {
        // throw std::runtime_error("poly_mul: NTT length too small");
    }

    std::vector<uint64_t> a_pad(n_ntt, 0), b_pad(n_ntt, 0);
    for (size_t i = 0; i < degA; ++i)
        a_pad[i] = A[i];
    for (size_t i = 0; i < degB; ++i)
        b_pad[i] = B[i];

    seal::util::ntt_negacyclic_harvey(a_pad.data(), *ntt_ptr);
    seal::util::ntt_negacyclic_harvey(b_pad.data(), *ntt_ptr);

    for (size_t i = 0; i < n_ntt; ++i)
    {
        a_pad[i] = mult_mod(a_pad[i], b_pad[i]);
    }

    seal::util::inverse_ntt_negacyclic_harvey(a_pad.data(), *ntt_ptr);

    C.assign(degA + degB - 1, 0);
    for (size_t i = 0; i < C.size(); ++i)
    {
        C[i] = mod(a_pad[i]);
    }
}

// Polynomial addition C = A + B
void poly_add(
    const std::vector<uint64_t> &A,
    const std::vector<uint64_t> &B,
    std::vector<uint64_t> &C)
{
    C = A;
    if (B.size() > C.size())
        C.resize(B.size(), 0);
    for (size_t i = 0; i < B.size(); ++i)
        C[i] = add_mod(C[i], B[i]);
}

// Polynomial subtraction C = A - B
void poly_sub(
    const std::vector<uint64_t> &A,
    const std::vector<uint64_t> &B,
    std::vector<uint64_t> &C)
{
    C = A;
    if (B.size() > C.size())
        C.resize(B.size(), 0);
    for (size_t i = 0; i < B.size(); ++i)
        C[i] = add_mod(C[i], PR - B[i]);
}

// Polynomial scalar multiplication B = k*A
void poly_scale(
    const std::vector<uint64_t> &A,
    uint64_t k,
    std::vector<uint64_t> &B)
{
    B.resize(A.size());
    for (size_t i = 0; i < A.size(); ++i)
        B[i] = mult_mod(A[i], k);
}

// -----------------------------------------------------------------------------

// C = A + B
inline void eval_add(
    const std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval,
    std::vector<uint64_t> &C_eval)
{
    size_t N = A_eval.size();
    C_eval.resize(N);
    for (size_t i = 0; i < N; ++i)
        C_eval[i] = add_mod(A_eval[i], B_eval[i]);
}

// in-place: A += B
inline void eval_add_inplace(
    std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval)
{
    size_t N = A_eval.size();
    for (size_t i = 0; i < N; ++i)
        A_eval[i] = add_mod(A_eval[i], B_eval[i]);
}

// C = A - B
inline void eval_sub(
    const std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval,
    std::vector<uint64_t> &C_eval)
{
    size_t N = A_eval.size();
    C_eval.resize(N);
    for (size_t i = 0; i < N; ++i)
        C_eval[i] = add_mod(A_eval[i], PR - B_eval[i]);
}

// in-place: A -= B
inline void eval_sub_inplace(
    std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval)
{
    size_t N = A_eval.size();
    for (size_t i = 0; i < N; ++i)
        A_eval[i] = add_mod(A_eval[i], PR - B_eval[i]);
}

// C = k * A
inline void eval_scale(
    const std::vector<uint64_t> &A_eval,
    uint64_t k,
    std::vector<uint64_t> &B_eval)
{
    size_t N = A_eval.size();
    B_eval.resize(N);
    for (size_t i = 0; i < N; ++i)
        B_eval[i] = mult_mod(A_eval[i], k);
}

// in-place: A *= k
inline void eval_scale_inplace(
    std::vector<uint64_t> &A_eval,
    uint64_t k)
{
    size_t N = A_eval.size();
    for (size_t i = 0; i < N; ++i)
        A_eval[i] = mult_mod(A_eval[i], k);
}

// C = A * B, pointwise multiplication
inline void eval_mul_pointwise(
    const std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval,
    std::vector<uint64_t> &C_eval)
{
    size_t N = A_eval.size();
    C_eval.resize(N);
    for (size_t i = 0; i < N; ++i)
        C_eval[i] = mult_mod(A_eval[i], B_eval[i]);
}

// in-place: A *= B
inline void eval_mul_pointwise_inplace(
    std::vector<uint64_t> &A_eval,
    const std::vector<uint64_t> &B_eval)
{
    size_t N = A_eval.size();
    for (size_t i = 0; i < N; ++i)
        A_eval[i] = mult_mod(A_eval[i], B_eval[i]);
}