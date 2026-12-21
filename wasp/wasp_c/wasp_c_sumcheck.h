#pragma once

#include <vector>
#include <iostream>
#include <chrono>
#include <random>
#include <cstdint>
#include "test/test.h"
#include "wasp/utils.h"
#include "vole/vole.h"

using Clock = std::chrono::high_resolution_clock;


/**
 * @brief Decompose a polynomial over the given domain.
 * f(X) = q(X) * (X^N - 1) + X * r(X) + c
 */
void uni_sumcheck(
    uint64_t B,
    const std::vector<uint64_t> &f_coeffs,
    std::vector<uint64_t> &q_coeffs,
    std::vector<uint64_t> &r_coeffs,
    uint64_t &c,
    uint64_t &sigma
) {
    std::cout << "============= DECOMPOSE f(X) = q(X)*(X^N-1) + X*r(X) + c =============\n";

    auto start = Clock::now();

    if (f_coeffs.empty()) {
        q_coeffs.assign(1, 0); r_coeffs.assign(1, 0);
        c = 0; sigma = 0;
        return;
    }

    // Work on an in-place copy.
    std::vector<uint64_t> work = f_coeffs;
    size_t q_size = (work.size() > B ? work.size() - B : 1);
    q_coeffs.assign(q_size, 0);

    // Perform long division by (X^N - 1).
    // For i >= N:
    // coeff * X^i = coeff * X^(i-N) * (X^N - 1) + coeff * X^(i-N).
    for (long i = (long)work.size() - 1; i >= (long)B; --i) {
        uint64_t coeff = work[(size_t)i];
        if (coeff == 0) continue;

        size_t qi = (size_t)i - B;
        // q[qi] += coeff
        q_coeffs[qi] = add_mod(q_coeffs[qi], coeff);

        // work[qi] += coeff from the remainder term.
        work[qi] = add_mod(work[qi], coeff);

        // Clear the high-degree term.
        work[(size_t)i] = 0;
    }

    // The remainder is rem(X) = f(X) mod (X^N - 1) = c + X * r(X).
    c = (work.size() > 0) ? work[0] : 0;

    // sigma usually denotes sum_{a^N=1} f(a) under X^N - 1.
    sigma = mult_mod(mod(B), c);

    // Extract r(X).
    if (B <= 1) {
        r_coeffs.assign(1, 0);
    } else {
        size_t rem_limit = std::min((size_t)B, work.size());
        if (rem_limit <= 1) {
            r_coeffs.assign(1, 0);
        } else {
            r_coeffs.assign(work.begin() + 1, work.begin() + rem_limit);
        }
        
        // Trim trailing zeros.
        while (r_coeffs.size() > 1 && r_coeffs.back() == 0) r_coeffs.pop_back();
    }

    // Trim trailing zeros from q.
    while (q_coeffs.size() > 1 && q_coeffs.back() == 0) q_coeffs.pop_back();

    auto end = Clock::now();
    std::cout << "B = " << B << "\n";
    std::cout << "Input degree <= " << (f_coeffs.empty() ? 0 : (long)f_coeffs.size() - 1) << "\n";
    std::cout << "q degree <= " << (q_coeffs.empty() ? 0 : (long)q_coeffs.size() - 1) << "\n";
    std::cout << "r degree <= " << (r_coeffs.empty() ? 0 : (long)r_coeffs.size() - 1) << "\n";
    std::cout << "c = " << c << "\n";
    std::cout << "sigma = sum_{a^N=1} f(a) = " << sigma << "\n";
    std::cout << "Time elapsed: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
              << " ms\n";

    std::vector<uint64_t> reconstructed(
        std::max(
            f_coeffs.size(),
            q_coeffs.size() + static_cast<size_t>(B)
        ),
        0
    );
    reconstructed[0] = c;
    for (size_t i = 0; i < r_coeffs.size(); ++i) {
        reconstructed[i + 1] = add_mod(reconstructed[i + 1], r_coeffs[i]);
    }
    for (size_t i = 0; i < q_coeffs.size(); ++i) {
        reconstructed[i] = sub_mod(reconstructed[i], q_coeffs[i]);
        reconstructed[i + B] = add_mod(reconstructed[i + B], q_coeffs[i]);
    }
    for (size_t i = 0; i < reconstructed.size(); ++i) {
        const uint64_t expected = i < f_coeffs.size() ? f_coeffs[i] : 0;
        if (reconstructed[i] != expected) {
            throw std::runtime_error("sumcheck polynomial decomposition mismatch");
        }
    }
}


void test_uni_sumcheck_basic() {
    uint64_t B = 3;

    // f(X) = 3 + 5X + 7X^2 + 11X^3 + 13X^4
    std::vector<uint64_t> f = {3, 5, 7, 11, 13};

    std::vector<uint64_t> q, r;
    uint64_t c = 0, sigma = 0;

    uni_sumcheck(B, f, q, r, c, sigma);

    // Expected values:
    // q(X) = 11 + 13X
    std::vector<uint64_t> q_expected = {11, 13};

    // rem(X) = 14 + 18X + 7X^2 = c + X*r(X)
    // Hence c = 14 and r(X) = 18 + 7X.
    std::vector<uint64_t> r_expected = {18, 7};

    uint64_t c_expected = 14;
    uint64_t sigma_expected = 42; // N * c = 3 * 14

    assert(q == q_expected);
    assert(r == r_expected);
    assert(c == c_expected);
    assert(sigma == sigma_expected);

    std::cout << "[PASS] test_uni_sumcheck_basic\n";
}
