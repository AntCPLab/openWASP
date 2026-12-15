#pragma once

#include <cstdint>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opt_ant_plus_minimal {

struct Field {
    uint64_t p;

    uint64_t mod(int64_t x) const {
        int64_t r = x % static_cast<int64_t>(p);
        if (r < 0) {
            r += static_cast<int64_t>(p);
        }
        return static_cast<uint64_t>(r);
    }

    uint64_t add(uint64_t a, uint64_t b) const {
        return (a + b) % p;
    }

    uint64_t sub(uint64_t a, uint64_t b) const {
        return (a + p - (b % p)) % p;
    }

    uint64_t mul(uint64_t a, uint64_t b) const {
        return (a % p) * (b % p) % p;
    }

    uint64_t pow(uint64_t a, uint64_t e) const {
        uint64_t base = a % p;
        uint64_t out = 1 % p;
        while (e > 0) {
            if (e & 1) {
                out = mul(out, base);
            }
            base = mul(base, base);
            e >>= 1;
        }
        return out;
    }

    uint64_t inv(uint64_t a) const {
        uint64_t x = a % p;
        if (x == 0) {
            throw std::runtime_error("attempted inverse of zero");
        }
        return pow(x, p - 2);
    }
};

inline void expect(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

inline void expect_eq(uint64_t lhs, uint64_t rhs, const std::string& label) {
    if (lhs != rhs) {
        std::ostringstream oss;
        oss << label << " mismatch: lhs=" << lhs << ", rhs=" << rhs;
        throw std::runtime_error(oss.str());
    }
}

inline std::vector<uint64_t> poly_trim(const Field& F, std::vector<uint64_t> poly) {
    while (poly.size() > 1 && poly.back() % F.p == 0) {
        poly.pop_back();
    }
    for (auto& x : poly) {
        x %= F.p;
    }
    return poly;
}

inline std::vector<uint64_t> poly_add(
    const Field& F,
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b
) {
    std::vector<uint64_t> out(std::max(a.size(), b.size()), 0);
    for (size_t i = 0; i < out.size(); ++i) {
        if (i < a.size()) {
            out[i] = F.add(out[i], a[i]);
        }
        if (i < b.size()) {
            out[i] = F.add(out[i], b[i]);
        }
    }
    return poly_trim(F, out);
}

inline std::vector<uint64_t> poly_sub(
    const Field& F,
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b
) {
    std::vector<uint64_t> out(std::max(a.size(), b.size()), 0);
    for (size_t i = 0; i < out.size(); ++i) {
        uint64_t ai = i < a.size() ? a[i] : 0;
        uint64_t bi = i < b.size() ? b[i] : 0;
        out[i] = F.sub(ai, bi);
    }
    return poly_trim(F, out);
}

inline std::vector<uint64_t> poly_mul(
    const Field& F,
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b
) {
    std::vector<uint64_t> out(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b.size(); ++j) {
            out[i + j] = F.add(out[i + j], F.mul(a[i], b[j]));
        }
    }
    return poly_trim(F, out);
}

inline std::vector<uint64_t> poly_scale(
    const Field& F,
    const std::vector<uint64_t>& a,
    uint64_t scale
) {
    std::vector<uint64_t> out(a.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) {
        out[i] = F.mul(a[i], scale);
    }
    return poly_trim(F, out);
}

inline uint64_t poly_eval(const Field& F, const std::vector<uint64_t>& coeffs, uint64_t x) {
    uint64_t acc = 0;
    uint64_t xp = 1 % F.p;
    for (uint64_t coeff : coeffs) {
        acc = F.add(acc, F.mul(coeff, xp));
        xp = F.mul(xp, x);
    }
    return acc;
}

inline std::pair<std::vector<uint64_t>, std::vector<uint64_t>> poly_divmod(
    const Field& F,
    std::vector<uint64_t> num,
    std::vector<uint64_t> den
) {
    num = poly_trim(F, std::move(num));
    den = poly_trim(F, std::move(den));
    expect(!(den.size() == 1 && den[0] == 0), "polynomial division by zero");

    std::vector<uint64_t> q(std::max<size_t>(1, num.size() >= den.size() ? num.size() - den.size() + 1 : 1), 0);
    std::vector<uint64_t> r = num;
    uint64_t inv_lead = F.inv(den.back());

    while (r.size() >= den.size() && !(r.size() == 1 && r[0] == 0)) {
        size_t d = r.size() - den.size();
        uint64_t coeff = F.mul(r.back(), inv_lead);
        q[d] = coeff;

        std::vector<uint64_t> shifted(d, 0);
        std::vector<uint64_t> scaled = poly_scale(F, den, coeff);
        shifted.insert(shifted.end(), scaled.begin(), scaled.end());
        r = poly_sub(F, r, shifted);
    }

    return {poly_trim(F, q), poly_trim(F, r)};
}

inline uint64_t lagrange_basis_eval(
    const Field& F,
    uint64_t a,
    uint64_t x,
    const std::vector<uint64_t>& domain
) {
    uint64_t num = 1;
    uint64_t den = 1;
    for (uint64_t b : domain) {
        if (b == a) {
            continue;
        }
        num = F.mul(num, F.sub(x, b));
        den = F.mul(den, F.sub(a, b));
    }
    return F.mul(num, F.inv(den));
}

inline uint64_t lagrange_eval_on_domain(
    const Field& F,
    const std::map<uint64_t, uint64_t>& values,
    const std::vector<uint64_t>& domain,
    uint64_t x
) {
    uint64_t out = 0;
    for (uint64_t a : domain) {
        auto it = values.find(a);
        expect(it != values.end(), "missing interpolation value");
        out = F.add(out, F.mul(it->second, lagrange_basis_eval(F, a, x, domain)));
    }
    return out;
}

inline std::vector<uint64_t> interpolate_from_domain(
    const Field& F,
    const std::map<uint64_t, uint64_t>& values,
    const std::vector<uint64_t>& domain
) {
    std::vector<uint64_t> poly{0};
    for (uint64_t a : domain) {
        auto it = values.find(a);
        expect(it != values.end(), "missing interpolation value");

        std::vector<uint64_t> basis{1};
        uint64_t den = 1;
        for (uint64_t b : domain) {
            if (b == a) {
                continue;
            }
            basis = poly_mul(F, basis, {F.sub(0, b), 1});
            den = F.mul(den, F.sub(a, b));
        }
        basis = poly_scale(F, basis, F.inv(den));
        poly = poly_add(F, poly, poly_scale(F, basis, it->second));
    }
    return poly_trim(F, poly);
}

struct MinimalExample {
    Field F{7};
    std::vector<uint64_t> H{1, 2, 4};
    std::vector<uint64_t> K{1, 2, 4};
    std::vector<uint64_t> Fp{0, 1, 2, 3, 4, 5, 6};
    uint64_t omega = 2;
    uint64_t alpha1 = 3;
    uint64_t alpha2 = 5;
    uint64_t beta1 = 6;
    uint64_t gamma = 2;
    std::map<uint64_t, std::map<uint64_t, uint64_t>> w{
        {1, {{1, 4}, {2, 4}, {4, 4}}},
        {2, {{1, 1}, {2, 3}, {4, 2}}},
        {4, {{1, 4}, {2, 4}, {4, 4}}},
    };
    std::map<uint64_t, uint64_t> target_of{{1, 4}, {2, 2}, {4, 1}};

    uint64_t ZH(uint64_t x) const {
        return F.sub(F.pow(x, H.size()), 1);
    }

    uint64_t u(uint64_t x, uint64_t y) const {
        return F.add(F.add(F.mul(x, x), F.mul(x, y)), F.mul(y, y));
    }

    uint64_t x_of(uint64_t j, uint64_t y) const {
        if (j == 1) {
            return F.mul(omega, y);
        }
        return y;
    }

    uint64_t M_true(uint64_t j, uint64_t z, uint64_t y, uint64_t x) const {
        return (z == target_of.at(j) && x == x_of(j, y)) ? 1 : 0;
    }

    uint64_t matmap(uint64_t j, uint64_t k) const {
        (void)k;
        return target_of.at(j);
    }

    uint64_t row(uint64_t j, uint64_t k) const {
        (void)j;
        return k;
    }

    uint64_t col(uint64_t j, uint64_t k) const {
        return x_of(j, k);
    }

    uint64_t val(uint64_t j, uint64_t k) const {
        uint64_t denom = u(matmap(j, k), matmap(j, k));
        denom = F.mul(denom, u(row(j, k), row(j, k)));
        denom = F.mul(denom, u(col(j, k), col(j, k)));
        return F.inv(denom);
    }

    uint64_t M_hat(uint64_t j, uint64_t Z, uint64_t Y, uint64_t X) const {
        uint64_t sum = 0;
        for (uint64_t k : K) {
            uint64_t term = F.mul(u(Z, matmap(j, k)), u(Y, row(j, k)));
            term = F.mul(term, u(X, col(j, k)));
            term = F.mul(term, val(j, k));
            sum = F.add(sum, term);
        }
        return sum;
    }

    uint64_t r(uint64_t a, uint64_t y) const {
        return u(a, y);
    }

    uint64_t eta(uint64_t a, uint64_t z) const {
        return u(a, z);
    }

    uint64_t row_star(uint64_t j, uint64_t k) const {
        return col(j, k);
    }

    uint64_t col_star(uint64_t j, uint64_t k) const {
        return row(j, k);
    }

    uint64_t mat_star(uint64_t j, uint64_t k) const {
        return matmap(j, k);
    }

    uint64_t val_star(uint64_t j, uint64_t k) const {
        return F.inv(u(col(j, k), col(j, k)));
    }

    uint64_t M_star_hat(uint64_t j, uint64_t Z, uint64_t Y, uint64_t X) const {
        uint64_t sum = 0;
        for (uint64_t k : K) {
            uint64_t term = F.mul(u(Z, mat_star(j, k)), u(Y, col_star(j, k)));
            term = F.mul(term, u(X, row_star(j, k)));
            term = F.mul(term, val_star(j, k));
            sum = F.add(sum, term);
        }
        return sum;
    }

    uint64_t w_eval(uint64_t j, uint64_t x) const {
        return lagrange_eval_on_domain(F, w.at(j), H, x);
    }
};

inline void run_minimal_general_reference_test() {
    MinimalExample ex;
    const Field& F = ex.F;

    for (uint64_t z : ex.H) {
        for (uint64_t y : ex.H) {
            uint64_t lhs = 0;
            for (uint64_t j : ex.H) {
                for (uint64_t x : ex.H) {
                    lhs = F.add(lhs, F.mul(ex.M_true(j, z, y, x), ex.w.at(j).at(x)));
                }
            }
            expect_eq(lhs, ex.w.at(z).at(y), "matrix relation");
        }
    }

    for (uint64_t j : ex.H) {
        for (uint64_t z : ex.H) {
            for (uint64_t y : ex.H) {
                for (uint64_t x : ex.H) {
                    expect_eq(ex.M_hat(j, z, y, x), ex.M_true(j, z, y, x), "M_hat restriction");
                }
            }
        }
    }

    std::map<uint64_t, uint64_t> eta_prime;
    for (uint64_t z : ex.H) {
        eta_prime[z] = ex.eta(ex.alpha2, z);
    }

    uint64_t round1_rhs = 0;
    for (uint64_t x : ex.H) {
        uint64_t inner = 0;
        for (uint64_t z : ex.H) {
            inner = F.add(inner, F.mul(eta_prime[z], ex.w.at(z).at(x)));
        }
        round1_rhs = F.add(round1_rhs, F.mul(ex.r(ex.alpha1, x), inner));
    }

    uint64_t round1_lhs = 0;
    for (uint64_t j : ex.H) {
        for (uint64_t z : ex.H) {
            for (uint64_t y : ex.H) {
                for (uint64_t x : ex.H) {
                    uint64_t term = F.mul(ex.eta(ex.alpha2, z), ex.r(ex.alpha1, y));
                    term = F.mul(term, ex.M_hat(j, z, y, x));
                    term = F.mul(term, ex.w.at(j).at(x));
                    round1_lhs = F.add(round1_lhs, term);
                }
            }
        }
    }
    expect_eq(round1_lhs, round1_rhs, "round1 aggregate");

    std::map<uint64_t, uint64_t> w_beta;
    for (uint64_t j : ex.H) {
        w_beta[j] = lagrange_eval_on_domain(F, ex.w.at(j), ex.H, ex.beta1);
    }

    std::map<uint64_t, uint64_t> F_direct;
    std::map<uint64_t, uint64_t> F_star_poly;
    std::map<uint64_t, uint64_t> F_star_frac;
    for (uint64_t j : ex.H) {
        uint64_t direct = 0;
        for (uint64_t z : ex.H) {
            for (uint64_t y : ex.H) {
                uint64_t term = F.mul(ex.eta(ex.alpha2, z), ex.r(ex.alpha1, y));
                term = F.mul(term, ex.M_hat(j, z, y, ex.beta1));
                direct = F.add(direct, term);
            }
        }
        F_direct[j] = direct;
        F_star_poly[j] = ex.M_star_hat(j, ex.alpha2, ex.alpha1, ex.beta1);

        uint64_t frac = 0;
        for (uint64_t k : ex.K) {
            uint64_t num = F.mul(F.mul(ex.ZH(ex.beta1), ex.ZH(ex.alpha1)), ex.ZH(ex.alpha2));
            num = F.mul(num, ex.val_star(j, k));
            uint64_t den = F.mul(
                F.mul(F.sub(ex.beta1, ex.row_star(j, k)), F.sub(ex.alpha1, ex.col_star(j, k))),
                F.sub(ex.alpha2, ex.mat_star(j, k))
            );
            frac = F.add(frac, F.mul(num, F.inv(den)));
        }
        F_star_frac[j] = frac;

        expect_eq(F_direct[j], F_star_poly[j], "round2 absorbed/star");
        expect_eq(F_direct[j], F_star_frac[j], "round2 absorbed/fraction");
    }

    uint64_t sigma_target = 0;
    for (uint64_t j : ex.H) {
        sigma_target = F.add(sigma_target, F.mul(F_star_frac[j], w_beta[j]));
    }

    std::map<uint64_t, std::map<uint64_t, uint64_t>> a_eval;
    std::map<uint64_t, std::map<uint64_t, uint64_t>> b_eval;
    std::map<uint64_t, std::map<uint64_t, uint64_t>> f_eval;
    uint64_t sigma_from_f = 0;

    for (uint64_t j : ex.H) {
        for (uint64_t k : ex.K) {
            uint64_t a = F.mul(F.mul(F.mul(ex.ZH(ex.beta1), ex.ZH(ex.alpha1)), ex.ZH(ex.alpha2)), w_beta[j]);
            a = F.mul(a, ex.val_star(j, k));
            uint64_t b = F.mul(
                F.mul(F.sub(ex.beta1, ex.row_star(j, k)), F.sub(ex.alpha1, ex.col_star(j, k))),
                F.sub(ex.alpha2, ex.mat_star(j, k))
            );
            expect(b != 0, "round2 denominator must be non-zero");

            a_eval[j][k] = a;
            b_eval[j][k] = b;
            f_eval[j][k] = F.mul(a, F.inv(b));
            sigma_from_f = F.add(sigma_from_f, f_eval[j][k]);
        }
    }
    expect_eq(sigma_from_f, sigma_target, "sigma via f");

    for (uint64_t j : ex.H) {
        for (uint64_t k : ex.K) {
            uint64_t residual = F.sub(a_eval[j][k], F.mul(b_eval[j][k], f_eval[j][k]));
            expect_eq(residual, 0, "pointwise round2 residual");
        }
    }

    for (uint64_t k : ex.K) {
        uint64_t batched = 0;
        uint64_t gamma_power = ex.gamma;
        for (uint64_t j : ex.H) {
            uint64_t residual = F.sub(a_eval[j][k], F.mul(b_eval[j][k], f_eval[j][k]));
            batched = F.add(batched, F.mul(gamma_power, residual));
            gamma_power = F.mul(gamma_power, ex.gamma);
        }
        expect_eq(batched, 0, "batched round2 residual");
    }

    uint64_t sum_f0 = 0;
    for (uint64_t j : ex.H) {
        sum_f0 = F.add(sum_f0, lagrange_eval_on_domain(F, f_eval[j], ex.K, 0));
    }
    expect_eq(F.mul(static_cast<uint64_t>(ex.K.size()), sum_f0), sigma_from_f, "sigma via f(0)");

    std::map<uint64_t, uint64_t> eta_prime_def;
    for (uint64_t i : ex.H) {
        uint64_t sum = 0;
        for (uint64_t z : ex.H) {
            sum = F.add(sum, F.mul(ex.eta(ex.alpha2, z), lagrange_basis_eval(F, i, z, ex.H)));
        }
        eta_prime_def[i] = sum;
        expect_eq(eta_prime_def[i], ex.eta(ex.alpha2, i), "eta reduction");
    }

    for (uint64_t x : ex.H) {
        uint64_t lhs = 0;
        for (uint64_t z : ex.H) {
            uint64_t w_xz = 0;
            for (uint64_t i : ex.H) {
                w_xz = F.add(w_xz, F.mul(ex.w.at(i).at(x), lagrange_basis_eval(F, i, z, ex.H)));
            }
            lhs = F.add(lhs, F.mul(ex.eta(ex.alpha2, z), w_xz));
        }

        uint64_t rhs = 0;
        for (uint64_t i : ex.H) {
            rhs = F.add(rhs, F.mul(eta_prime_def[i], ex.w.at(i).at(x)));
        }
        expect_eq(lhs, rhs, "eta reduction pointwise");
    }

    auto F_eval = [&](uint64_t x) {
        uint64_t inner = 0;
        for (uint64_t i : ex.H) {
            inner = F.add(inner, F.mul(eta_prime_def[i], ex.w_eval(i, x)));
        }
        uint64_t term1 = F.mul(ex.r(ex.alpha1, x), inner);

        uint64_t term2 = 0;
        for (uint64_t j : ex.H) {
            term2 = F.add(term2, F.mul(ex.M_star_hat(j, ex.alpha2, ex.alpha1, x), ex.w_eval(j, x)));
        }
        return F.sub(term1, term2);
    };

    uint64_t sum_F_on_H = 0;
    std::map<uint64_t, uint64_t> F_values;
    for (uint64_t x : ex.H) {
        sum_F_on_H = F.add(sum_F_on_H, F_eval(x));
    }
    expect_eq(sum_F_on_H, 0, "sumcheck zero-sum");

    for (uint64_t x : ex.Fp) {
        F_values[x] = F_eval(x);
    }

    std::vector<uint64_t> F_poly = interpolate_from_domain(F, F_values, ex.Fp);
    for (uint64_t x : ex.Fp) {
        expect_eq(poly_eval(F, F_poly, x), F_values[x], "F interpolation");
    }

    std::vector<uint64_t> ZH_poly{F.sub(0, 1), 0, 0, 1};
    auto [Q1_try, Rem] = poly_divmod(F, F_poly, ZH_poly);
    uint64_t rem_const = Rem.empty() ? 0 : Rem[0];
    expect_eq(rem_const, 0, "round1 remainder constant");

    std::vector<uint64_t> R1_poly = Rem.size() >= 2
        ? std::vector<uint64_t>(Rem.begin() + 1, Rem.end())
        : std::vector<uint64_t>{0};
    R1_poly = poly_trim(F, R1_poly);

    std::vector<uint64_t> XR1_poly = poly_mul(F, {0, 1}, R1_poly);
    std::vector<uint64_t> recomposed = poly_add(F, poly_mul(F, Q1_try, ZH_poly), XR1_poly);
    expect(poly_trim(F, recomposed) == poly_trim(F, F_poly), "round1 polynomial recomposition mismatch");

    for (uint64_t x : ex.Fp) {
        uint64_t lhs = poly_eval(F, F_poly, x);
        uint64_t rhs = F.add(
            F.mul(poly_eval(F, Q1_try, x), ex.ZH(x)),
            F.mul(x, poly_eval(F, R1_poly, x))
        );
        expect_eq(lhs, rhs, "round1 QZ+XR decomposition");
    }
}

}  // namespace opt_ant_plus_minimal
