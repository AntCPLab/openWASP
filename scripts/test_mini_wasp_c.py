
# ============================================================
# Standalone protocol-order toy test
# ============================================================
# Field/domain setup:
#   F = F_7
#   H = K = {1,2,4}
#
# Protocol order:
#   (0) Start from a permutation matrix P and witness vector w_flat
#   (1) Reorganize into tensor M_j and witness polynomials w_j(X)
#   (2) Round 1 prover: compute sigma1, Q1, R1
#   (3) Verifier samples beta1
#   (4) Round 2 prover: compute sigma2 via a_j, b_j, f_j, q_j, Q2
#   (5) Verifier checks Round 2 at beta2
#   (6) Verifier plugs sigma2 into Round 1 and checks at beta1
# ============================================================

p = 7
H = [1, 2, 4]
K = [1, 2, 4]
omega = 2

alpha1 = 3
alpha2 = 5
beta1  = 6   # round-1 verifier challenge
beta2  = 3   # round-2 verifier challenge
gamma  = 2   # round-2 batching challenge

# ------------------------------------------------------------
# Finite field helpers
# ------------------------------------------------------------
def mod(x):
    return x % p

def inv(x):
    x %= p
    assert x != 0, "attempt to invert zero"
    return pow(x, p - 2, p)

def ZH(x):
    # |H| = 3, so Z_H(X) = X^3 - 1
    return mod(x**3 - 1)

def ZK(x):
    # here K = H in the toy example
    return mod(x**3 - 1)

def u(x, y):
    # u_H(X,Y) = (X^3 - Y^3)/(X-Y) = X^2 + XY + Y^2 over F_7
    return mod(x*x + x*y + y*y)

# ------------------------------------------------------------
# Lagrange interpolation helpers
# ------------------------------------------------------------
def lagrange_basis(a, x, domain):
    num = 1
    den = 1
    for b in domain:
        if b != a:
            num = mod(num * (x - b))
            den = mod(den * (a - b))
    return mod(num * inv(den))

def interpolate_eval(values, x, domain):
    # values: dict {a in domain -> value}
    s = 0
    for a in domain:
        s = mod(s + values[a] * lagrange_basis(a, x, domain))
    return s

# ------------------------------------------------------------
# Polynomial utilities (ascending coefficients)
# ------------------------------------------------------------
def poly_trim(a):
    a = a[:]
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return [x % p for x in a]

def poly_add(a, b):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        if i < len(a):
            c[i] += a[i]
        if i < len(b):
            c[i] += b[i]
        c[i] %= p
    return poly_trim(c)

def poly_sub(a, b):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        ai = a[i] if i < len(a) else 0
        bi = b[i] if i < len(b) else 0
        c[i] = (ai - bi) % p
    return poly_trim(c)

def poly_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i in range(len(a)):
        for j in range(len(b)):
            c[i + j] = (c[i + j] + a[i] * b[j]) % p
    return poly_trim(c)

def poly_scale(a, s):
    return poly_trim([(x * s) % p for x in a])

def poly_eval(a, x):
    acc = 0
    xp = 1
    for coeff in a:
        acc = (acc + coeff * xp) % p
        xp = (xp * x) % p
    return acc

def poly_divmod(num, den):
    num = poly_trim(num)
    den = poly_trim(den)
    if den == [0]:
        raise ZeroDivisionError("polynomial division by zero")

    q = [0] * max(1, len(num) - len(den) + 1)
    r = num[:]
    den_lead_inv = inv(den[-1])

    while len(r) >= len(den) and r != [0]:
        d = len(r) - len(den)
        coeff = mod(r[-1] * den_lead_inv)
        q[d] = coeff
        sub = [0] * d + poly_scale(den, coeff)
        r = poly_sub(r, sub)

    return poly_trim(q), poly_trim(r)

def interpolate_poly(values_dict, domain):
    # return unique polynomial degree < len(domain) matching values on domain
    poly = [0]
    for a in domain:
        basis = [1]
        den = 1
        for b in domain:
            if b != a:
                basis = poly_mul(basis, [(-b) % p, 1])  # (X-b)
                den = mod(den * (a - b))
        basis = poly_scale(basis, inv(den))
        poly = poly_add(poly, poly_scale(basis, values_dict[a]))
    return poly_trim(poly)

# ============================================================
# (0) Public witness vector and permutation matrix P
# ============================================================

# We index local coordinates by H = {1,2,4}
# We index block coordinates by H = {1,2,4}
#
# W[j][x] = value at local coordinate j in block x

W = {
    1: {1: 4, 2: 4, 4: 4},
    2: {1: 1, 2: 3, 4: 2},
    4: {1: 4, 2: 4, 4: 4},
}

# Flatten order: [(z,y) : z in H, y in H]
pairs = [(z, y) for z in H for y in H]
pair_to_idx = {pairs[i]: i for i in range(len(pairs))}

def flatten_W(W):
    return [W[z][y] for (z, y) in pairs]

w_flat = flatten_W(W)

# We now define a toy permutation structure by describing M_j(z,y,x),
# then build the corresponding full permutation matrix P on the flattened witness.
#
# Intuition:
#   j = source local coordinate
#   z = target local coordinate
#   x = source block
#   y = target block
#
# The relation is:
#   sum_{j,x} M_j(z,y,x) * w_j(x) = w_z(y)

target_of = {1: 4, 2: 2, 4: 1}

def x_of(j, y):
    if j == 1:
        return mod(omega * y)  # shifted copy
    return y                   # identity copy

def M_true(j, z, y, x):
    return 1 if (z == target_of[j] and x == x_of(j, y)) else 0

# Build the full permutation matrix P of size 9 x 9:
# P[(z,y),(j,x)] = M_j(z,y,x)
n_full = len(pairs)
P = [[0 for _ in range(n_full)] for _ in range(n_full)]

source_pairs = [(j, x) for j in H for x in H]
source_to_idx = {source_pairs[i]: i for i in range(len(source_pairs))}

for z in H:
    for y in H:
        row_idx = pair_to_idx[(z, y)]
        for j in H:
            for x in H:
                col_idx = source_to_idx[(j, x)]
                P[row_idx][col_idx] = M_true(j, z, y, x)

def mat_vec_mul(M, v):
    out = []
    for i in range(len(M)):
        s = 0
        for j in range(len(v)):
            s = mod(s + M[i][j] * v[j])
        out.append(s)
    return out

Pw = mat_vec_mul(P, w_flat)

print("==== Step 0: start from permutation matrix P and witness vector w ====")
print("w_flat =", w_flat)
print("P w    =", Pw)
assert Pw == w_flat
print("Check: P w = w  ✓")

# ============================================================
# (1) Reorganize into witness polynomials w_j(X)
#     and sparse tensor encoding M_hat_j(Z,Y,X)
# ============================================================

def w_eval(j, x):
    return interpolate_eval(W[j], x, H)

# Sparse maps over K -> H
# Since each M_j has exactly |H| nonzero entries in this toy example,
# we index them by k in K.
def matmap(j, k):
    return target_of[j]

def row(j, k):
    return k

def col(j, k):
    return x_of(j, k)

def val(j, k):
    # original sparse coefficient
    denom = u(matmap(j, k), matmap(j, k))
    denom = mod(denom * u(row(j, k), row(j, k)))
    denom = mod(denom * u(col(j, k), col(j, k)))
    return inv(denom)

def M_hat(j, Z, Y, X):
    s = 0
    for k in K:
        s += (
            u(Z, matmap(j, k))
            * u(Y, row(j, k))
            * u(X, col(j, k))
            * val(j, k)
        )
    return s % p

# Sanity: M_hat matches M_true on H^3
for j in H:
    for z in H:
        for y in H:
            for x in H:
                assert M_hat(j, z, y, x) == M_true(j, z, y, x)

print("\n==== Step 1: tensor arithmetization M_hat_j ====")
print("Check: M_hat_j matches M_true on H^3  ✓")

# ============================================================
# Common kernels
# ============================================================
def r(a, y):
    return u(a, y)

def eta(a, z):
    return u(a, z)

# eta'_i := sum_{Z in H} eta(alpha2,Z) L_i(Z)
eta_prime = {}
for i in H:
    s = 0
    for z in H:
        s = mod(s + eta(alpha2, z) * lagrange_basis(i, z, H))
    eta_prime[i] = s

print("\neta_prime =", eta_prime)

# ============================================================
# Define the starred polynomial M_j^*
#
# We keep the code order as (Z, Y, X), but the free variable is still
# the old X-dimension. The starred maps are:
#   row_star = old col
#   col_star = old row
#   mat_star = old matmap
#   val_star = 1 / u(old col, old col)
# ============================================================
def row_star(j, k):
    return col(j, k)

def col_star(j, k):
    return row(j, k)

def mat_star(j, k):
    return matmap(j, k)

def val_star(j, k):
    return inv(u(col(j, k), col(j, k)))

def M_star_hat(j, Z, Y, X):
    s = 0
    for k in K:
        s += (
            u(Z, mat_star(j, k))
            * u(Y, col_star(j, k))
            * u(X, row_star(j, k))
            * val_star(j, k)
        )
    return s % p

# ============================================================
# (2) Round 1 prover
#
# Define
#   F(X) = r(alpha1,X) * (sum_i eta'_i w_i(X))
#          - sum_j M_j^*(alpha2, alpha1, X) * w_j(X)
#
# Prover computes:
#   sigma1 = sum_{x in H} F(x)
#   F(X) = Q1(X) Z_H(X) + X R1(X) + sigma1 / |H|
# ============================================================

def F_eval(x):
    term1_inner = sum(eta_prime[i] * w_eval(i, x) for i in H) % p
    term1 = r(alpha1, x) * term1_inner
    term2 = sum(M_star_hat(j, alpha2, alpha1, x) * w_eval(j, x) for j in H)
    return (term1 - term2) % p

# compute sigma1
sigma1 = sum(F_eval(x) for x in H) % p

# interpolate F over all field points (toy convenience)
Fp = list(range(p))
F_values = {x: F_eval(x) for x in Fp}
F_poly = interpolate_poly(F_values, Fp)

# decompose:
#   F(X) = Q1(X) Z_H(X) + X R1(X) + sigma1 / |H|
c1 = mod(sigma1 * inv(len(H)))   # sigma1 / |H|
F_minus_c = poly_sub(F_poly, [c1])

ZH_poly = [(-1) % p, 0, 0, 1]    # X^3 - 1 over F_7

Q1_poly, Rem1 = poly_divmod(F_minus_c, ZH_poly)

# For zero-sum form, remainder should have zero constant term:
#   Rem1(X) = X R1(X)
rem1_const = Rem1[0] if len(Rem1) >= 1 else 0
assert rem1_const == 0
R1_poly = poly_trim(Rem1[1:] if len(Rem1) >= 2 else [0])

print("\n==== Step 2: Round 1 prover ====")
print("sigma1 =", sigma1, "   (expected 0)")
print("F_poly coeffs =", F_poly)
print("Q1_poly coeffs =", Q1_poly)
print("R1_poly coeffs =", R1_poly)
assert sigma1 == 0

# ============================================================
# (3) Verifier samples beta1
#     To verify Round 1 at beta1, verifier needs sigma2:
#
# sigma2 = sum_j M_j^*(alpha2, alpha1, beta1) * w_j(beta1)
#
# This is the expensive term delegated to Round 2.
# ============================================================

w_beta = {j: w_eval(j, beta1) for j in H}
sigma2_direct = sum(M_star_hat(j, alpha2, alpha1, beta1) * w_beta[j] for j in H) % p

print("\n==== Step 3: beta1 sampled by verifier ====")
print("beta1 =", beta1)
print("w_j(beta1) =", w_beta)
print("sigma2_direct =", sigma2_direct)

# ============================================================
# (4) Round 2 prover
#
# Goal: prove sigma2 = expensive term
#
# Define for T over K:
#   a_j(T) = Z_H(beta1) Z_H(alpha1) Z_H(alpha2) w_j(beta1) val*_j(T)
#   b_j(T) = (beta1-row*_j(T))(alpha1-col*_j(T))(alpha2-mat*_j(T))
#
# Define f_j(T) on K by
#   f_j(k) = a_j(k) / b_j(k)
#
# Then
#   sigma2 = sum_{k in K} sum_j f_j(k) = |K| * sum_j f_j(0)
#
# And residual:
#   a_j(T) - b_j(T) f_j(T) = q_j(T) Z_K(T)
#
# Batched version:
#   sum_j gamma^j (a_j - b_j f_j) = Q2(T) Z_K(T)
# ============================================================

def interpolate_over_K(values_dict):
    return interpolate_poly(values_dict, K)

# Interpolate sparse maps over K
row_star_poly = {}
col_star_poly = {}
mat_star_poly = {}
val_star_poly = {}

for j in H:
    row_star_vals = {k: row_star(j, k) for k in K}
    col_star_vals = {k: col_star(j, k) for k in K}
    mat_star_vals = {k: mat_star(j, k) for k in K}
    val_star_vals = {k: val_star(j, k) for k in K}

    row_star_poly[j] = interpolate_over_K(row_star_vals)
    col_star_poly[j] = interpolate_over_K(col_star_vals)
    mat_star_poly[j] = interpolate_over_K(mat_star_vals)
    val_star_poly[j] = interpolate_over_K(val_star_vals)

# Build a_j(T), b_j(T), f_j(T), q_j(T)
a_poly = {}
b_poly = {}
f_poly = {}
q_poly = {}

a_eval = {}
b_eval = {}
f_eval = {}

const_factor = mod(ZH(beta1) * ZH(alpha1) * ZH(alpha2))

for j in H:
    # a_j(T)
    a_poly[j] = poly_scale(val_star_poly[j], mod(const_factor * w_beta[j]))

    # b_j(T) = (beta1 - row*_j(T))(alpha1 - col*_j(T))(alpha2 - mat*_j(T))
    beta_minus_row = poly_sub([beta1], row_star_poly[j])
    alpha1_minus_col = poly_sub([alpha1], col_star_poly[j])
    alpha2_minus_mat = poly_sub([alpha2], mat_star_poly[j])
    b_poly[j] = poly_mul(poly_mul(beta_minus_row, alpha1_minus_col), alpha2_minus_mat)

    # evaluations on K
    a_eval[j] = {}
    b_eval[j] = {}
    f_eval[j] = {}
    for k in K:
        ak = poly_eval(a_poly[j], k)
        bk = poly_eval(b_poly[j], k)
        assert bk != 0, ("zero denominator", j, k)
        a_eval[j][k] = ak
        b_eval[j][k] = bk
        f_eval[j][k] = mod(ak * inv(bk))

    # f_j(T): degree < |K| interpolation of f_eval on K
    f_poly[j] = interpolate_over_K(f_eval[j])

    # q_j(T) from residual / Z_K(T)
    residual_poly = poly_sub(a_poly[j], poly_mul(b_poly[j], f_poly[j]))
    ZK_poly = [(-1) % p, 0, 0, 1]
    qj, remj = poly_divmod(residual_poly, ZK_poly)
    assert remj == [0], ("residual not divisible by ZK", j, residual_poly, remj)
    q_poly[j] = qj

# sigma2 from f_j:
sigma2_from_f = 0
for j in H:
    for k in K:
        sigma2_from_f = mod(sigma2_from_f + f_eval[j][k])

sum_f0 = 0
for j in H:
    fj0 = poly_eval(f_poly[j], 0)
    sum_f0 = mod(sum_f0 + fj0)

sigma2_via_0 = mod(len(K) * sum_f0)

# Batched Q2(T)
Q2_poly = [0]
for idx, j in enumerate(H, start=1):
    Q2_poly = poly_add(Q2_poly, poly_scale(q_poly[j], pow(gamma, idx, p)))

print("\n==== Step 4: Round 2 prover ====")
print("sigma2_from_f =", sigma2_from_f)
print("sigma2_via_0  =", sigma2_via_0)
assert sigma2_from_f == sigma2_via_0 == sigma2_direct

# ============================================================
# (5) Round 2 verifier
#
# Verifier checks batched equation at beta2:
#   Q2(beta2) Z_K(beta2)
#   ?= sum_j gamma^j (a_j(beta2) - b_j(beta2) f_j(beta2))
#
# In this toy closure, verifier also checks sigma2 via |K| sum_j f_j(0)
# ============================================================

lhs2 = mod(poly_eval(Q2_poly, beta2) * ZK(beta2))

rhs2 = 0
for idx, j in enumerate(H, start=1):
    aj = poly_eval(a_poly[j], beta2)
    bj = poly_eval(b_poly[j], beta2)
    fj = poly_eval(f_poly[j], beta2)
    rhs2 = mod(rhs2 + pow(gamma, idx, p) * mod(aj - bj * fj))

sigma2_claim = sigma2_via_0

print("\n==== Step 5: Round 2 verifier ====")
print("beta2 =", beta2)
print("Round 2 check: lhs2 =", lhs2, ", rhs2 =", rhs2)
print("sigma2_claim =", sigma2_claim)
assert lhs2 == rhs2

# ============================================================
# (6) Round 1 verifier
#
# Now verifier substitutes sigma2 into the Round-1 evaluation equation:
#
#   Q1(beta1) Z_H(beta1) + beta1 R1(beta1) + sigma1/|H|
#   ?=
#   r(alpha1,beta1) * (sum_i eta'_i w_i(beta1)) - sigma2
#
# This is the protocol-order closure you asked for.
# ============================================================

lhs1 = mod(
    poly_eval(Q1_poly, beta1) * ZH(beta1)
    + beta1 * poly_eval(R1_poly, beta1)
    + c1
)

term1_beta1 = mod(r(alpha1, beta1) * sum(eta_prime[i] * w_beta[i] for i in H))
rhs1 = mod(term1_beta1 - sigma2_claim)

print("\n==== Step 6: Round 1 verifier ====")
print("lhs1 =", lhs1)
print("rhs1 =", rhs1)
assert lhs1 == rhs1

print("\n============================================================")
print("All protocol-order checks passed.")
print("Summary:")
print("  P w = w                              ✓")
print("  Round 1 prover produced sigma1,Q1,R1 ✓")
print("  sigma1 =", sigma1, "(should be 0)")
print("  Round 2 prover produced sigma2,Q2    ✓")
print("  sigma2 =", sigma2_claim)
print("  Round 2 verifier check at beta2      ✓")
print("  Round 1 verifier check at beta1      ✓")
print("============================================================")
