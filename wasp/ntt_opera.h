#include <cstdint>
#include <vector>
#include <stdexcept>
#include <algorithm>

#include "vole/vole.h"


inline uint64_t sub_mod(uint64_t a, uint64_t b) {
    return add_mod(a, PR - b);
}

struct NTTContext {
    size_t n = 0;
    uint64_t root = 0;
    uint64_t iroot = 0;
    uint64_t n_inv = 0;
    unsigned log_n = 0;

    std::vector<uint64_t> roots;      // roots[len + j]
    std::vector<uint64_t> inv_roots;  // inv_roots[len + j]
};

inline std::vector<uint64_t> factorize_distinct(uint64_t x) {
    std::vector<uint64_t> fac;
    for (uint64_t p = 2; p * p <= x; ++p) {
        if (x % p == 0) {
            fac.push_back(p);
            while (x % p == 0) x /= p;
        }
    }
    if (x > 1) fac.push_back(x);
    return fac;
}

inline uint64_t primitive_root_mod_prime(uint64_t p) {
    if (p == 2) return 1;

    uint64_t phi = p - 1;
    auto fac = factorize_distinct(phi);

    for (uint64_t g = 2; g < p; ++g) {
        bool ok = true;
        for (uint64_t q : fac) {
            if (pow_mod(g, phi / q) == 1) {
                ok = false;
                break;
            }
        }
        if (ok) return g;
    }

    throw std::runtime_error("primitive root not found");
}

inline uint64_t get_ntt_root(uint64_t P, size_t n) {
    if (n == 0 || (n & (n - 1))) {
        throw std::runtime_error("get_ntt_root: n must be power of two");
    }
    if ((P - 1) % n != 0) {
        throw std::runtime_error("get_ntt_root: n does not divide PR-1");
    }

    uint64_t g = primitive_root_mod_prime(P);
    uint64_t root = pow_mod(g, (P - 1) / n);

    // sanity check
    if (pow_mod(root, n) != 1) {
        throw std::runtime_error("get_ntt_root: root^n != 1");
    }
    if (n > 1 && pow_mod(root, n >> 1) == 1) {
        throw std::runtime_error("get_ntt_root: root is not primitive");
    }

    return root;
}

inline void init_ntt_context(NTTContext &ctx, size_t n, uint64_t root) {
    if (n == 0 || (n & (n - 1))) {
        throw std::runtime_error("init_ntt_context: n must be a power of two");
    }

    ctx.n = n;
    ctx.root = root;
    ctx.iroot = inv_mod(root);
    ctx.n_inv = inv_mod((uint64_t)n);

    ctx.log_n = 0;
    while ((size_t(1) << ctx.log_n) < n) ++ctx.log_n;

    ctx.roots.assign(n, 0);
    ctx.inv_roots.assign(n, 0);

    ctx.roots[1] = 1;
    ctx.inv_roots[1] = 1;

    for (size_t len = 1; len < n; len <<= 1) {
        uint64_t step  = pow_mod(ctx.root,  n / (len << 1));
        uint64_t istep = pow_mod(ctx.iroot, n / (len << 1));

        uint64_t w = 1;
        uint64_t iw = 1;
        for (size_t j = 0; j < len; ++j) {
            ctx.roots[len + j] = w;
            ctx.inv_roots[len + j] = iw;
            w  = mult_mod(w,  step);
            iw = mult_mod(iw, istep);
        }
    }
}

// -----------------------------
// forward NTT : DIF
// input  : natural order
// output : bit-reversed order
// -----------------------------
inline void ntt(uint64_t *a, const NTTContext &ctx) {
    const size_t n = ctx.n;
    const uint64_t* roots = ctx.roots.data();

    for (size_t len = n; len > 1; len >>= 1) {
        const size_t half = len >> 1;
        const size_t block = len;
        const uint64_t *ws = roots + half;

        for (size_t i = 0; i < n; i += block) {
            uint64_t* p0 = a + i;
            uint64_t* p1 = a + i + half;

            for (size_t j = 0; j < half; ++j) {
                uint64_t u = p0[j];
                uint64_t v = p1[j];

                p0[j] = add_mod(u, v);
                p1[j] = mult_mod(sub_mod(u, v), ws[j]);
            }
        }
    }
}

// -----------------------------
// inverse NTT : DIT
// input  : bit-reversed order
// output : natural order
// -----------------------------
inline void intt(uint64_t *a, const NTTContext &ctx) {
    const size_t n = ctx.n;
    const uint64_t* inv_roots = ctx.inv_roots.data();

    for (size_t len = 1; len < n; len <<= 1) {
        const size_t half = len;
        const size_t block = len << 1;
        const uint64_t *ws = inv_roots + len;

        for (size_t i = 0; i < n; i += block) {
            uint64_t* p0 = a + i;
            uint64_t* p1 = a + i + half;

            for (size_t j = 0; j < half; ++j) {
                uint64_t u = p0[j];
                uint64_t v = mult_mod(p1[j], ws[j]);

                p0[j] = add_mod(u, v);
                p1[j] = sub_mod(u, v);
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        a[i] = mult_mod(a[i], ctx.n_inv);
    }
}

void eval_on_coset(std::vector<uint64_t> &a, uint64_t alpha, const NTTContext &ctx) //input coefficients, output evaluations on coset
{
    uint64_t cur = 1;
    for (size_t j = 0; j < a.size(); ++j)
    {
        a[j] = mult_mod(a[j], cur);   // a[j] *= alpha^j
        cur = mult_mod(cur, alpha);
    }
    ntt(a.data(), ctx);
}

void coset_evals_to_coeffs(std::vector<uint64_t> &a, uint64_t alpha, const NTTContext &ctx)
{
    intt(a.data(), ctx);

    uint64_t inv_alpha = inv_mod(alpha);
    uint64_t cur = 1;
    for (size_t j = 0; j < a.size(); ++j)
    {
        a[j] = mult_mod(a[j], cur);
        cur = mult_mod(cur, inv_alpha);
    }
}

// Input: a contains n evaluations on H.
// Output: a is extended to 2n evaluations on the coset alpha * H'.
void lde_to_coset_2x(std::vector<uint64_t> &a, uint64_t alpha, 
                     const NTTContext &ctx_n, const NTTContext &ctx_2n) 
{
    size_t n = a.size();
    
    // Convert back to coefficient form with an in-place INTT.
    intt(a.data(), ctx_n); 
    
    // Resize to 2n and pad with zeros.
    a.resize(2 * n, 0); 
    
    // Scale coefficients.
    // Alpha is typically chosen as a field generator to separate the coset.
    uint64_t cur = 1;
    for (size_t j = 0; j < n; ++j) {
        a[j] = mult_mod(a[j], cur); // a[j] *= alpha^j
        cur = mult_mod(cur, alpha);
    }
    // Coefficients from n to 2n - 1 are zero, so no extra scaling is needed.
    
    // Run the forward NTT on size 2n.
    ntt(a.data(), ctx_2n);
}


// =====================
// test / benchmark
// =====================

static void check_ntt_roundtrip(size_t n, uint64_t root, int trials = 10) {
    NTTContext ctx;
    init_ntt_context(ctx, n, root);

    std::mt19937_64 rng(123456);
    std::vector<uint64_t> a(n), b(n);

    for (int t = 0; t < trials; ++t) {
        for (size_t i = 0; i < n; ++i) {

            a[i] = mod(rng());
        }
        b = a;

        ntt(b.data(), ctx);
        intt(b.data(), ctx);

        for (size_t i = 0; i < n; ++i) {
            if (a[i] != b[i]) {
                cerr << "Roundtrip failed at trial = " << t
                     << ", idx = " << i
                     << ", expect = " << a[i]
                     << ", got = " << b[i] << endl;
                throw std::runtime_error("NTT/INTT correctness test failed");
            }
        }
    }

    cout << "[OK] correctness passed, n = " << n
         << ", trials = " << trials << '\n';
}

static void bench_ntt_intt(size_t n, uint64_t root, int warmup = 5, int rounds = 50) {
    NTTContext ctx;
    init_ntt_context(ctx, n, root);

    std::mt19937_64 rng(123456);
    std::vector<uint64_t> a(n), orig(n);

    for (size_t i = 0; i < n; ++i) a[i] = mod(rng());
    orig = a;

    // warmup
    for (int i = 0; i < warmup; ++i) {
        std::vector<uint64_t> tmp = a;
        ntt(tmp.data(), ctx);
        intt(tmp.data(), ctx);
    }

    double total_ntt_ms = 0.0;
    double total_intt_ms = 0.0;
    double total_pair_ms = 0.0;

    for (int r = 0; r < rounds; ++r) {
        std::vector<uint64_t> tmp = orig;

        auto t0 = std::chrono::high_resolution_clock::now();
        ntt(tmp.data(), ctx);
        auto t1 = std::chrono::high_resolution_clock::now();
        intt(tmp.data(), ctx);
        auto t2 = std::chrono::high_resolution_clock::now();

        double ntt_ms  = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double intt_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
        double pair_ms = std::chrono::duration<double, std::milli>(t2 - t0).count();

        total_ntt_ms  += ntt_ms;
        total_intt_ms += intt_ms;
        total_pair_ms += pair_ms;

        // correctness guard
        if (tmp != orig) {
            cerr << "Benchmark roundtrip failed at round " << r << endl;
            throw std::runtime_error("Benchmark correctness failed");
        }
    }

    double avg_ntt_ms  = total_ntt_ms / rounds;
    double avg_intt_ms = total_intt_ms / rounds;
    double avg_pair_ms = total_pair_ms / rounds;

    double ns_per_elem_ntt  = avg_ntt_ms  * 1e6 / n;
    double ns_per_elem_intt = avg_intt_ms * 1e6 / n;
    double ns_per_elem_pair = avg_pair_ms * 1e6 / n;

    cout << "========== Benchmark ==========\n";
    cout << "n            : " << n << '\n';
    cout << "rounds       : " << rounds << '\n';
    cout << "avg ntt      : " << avg_ntt_ms  << " ms\n";
    cout << "avg intt     : " << avg_intt_ms << " ms\n";
    cout << "avg ntt+intt : " << avg_pair_ms << " ms\n";
    cout << "ntt  ns/elem : " << ns_per_elem_ntt  << '\n';
    cout << "intt ns/elem : " << ns_per_elem_intt << '\n';
    cout << "pair ns/elem : " << ns_per_elem_pair << '\n';
    cout << "===============================\n";
}

int test_main(size_t n) {
    try {
        uint64_t root = get_ntt_root(PR, n);
        std::cout << "NTT root for n = " << n << " is " << root << std::endl;

        check_ntt_roundtrip(n, root, 5);
        bench_ntt_intt(n, root, 5, 10);
    } catch (const std::exception &e) {
        cerr << "Exception: " << e.what() << endl;
        return 1;
    }
    return 0;
}
