#!/usr/bin/env python3
"""Standalone exact verification suite for:
Stress-free hydrodynamic rigidity and automatic parity restoration:
a C^2 PDE characterization of the three-dimensional Navier-Stokes equations.

Uses only the Python 3 standard library (fractions) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction


# Multivariate polynomials over Q represented as dict {(e1, ..., ed): Fraction}
def poly_clean(p):
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p, q, scale=Fraction(1)):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p, q):
    out = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def poly_diff(p, var_idx):
    out = {}
    for k, v in p.items():
        e = k[var_idx]
        if e > 0:
            nk = k[:var_idx] + (e - 1,) + k[var_idx + 1 :]
            out[nk] = out.get(nk, Fraction(0)) + e * v
    return poly_clean(out)


def poly_eval_zero(p, d):
    return p.get((0,) * d, Fraction(0))


class QSqrt2:
    """Exact arithmetic in Q(sqrt(2)): represents a + b * sqrt(2)."""

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, other):
        other = other if isinstance(other, QSqrt2) else QSqrt2(other)
        return QSqrt2(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        other = other if isinstance(other, QSqrt2) else QSqrt2(other)
        return QSqrt2(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        other = other if isinstance(other, QSqrt2) else QSqrt2(other)
        return QSqrt2(self.a * other.a + 2 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __eq__(self, other):
        other = other if isinstance(other, QSqrt2) else QSqrt2(other)
        return self.a == other.a and self.b == other.b


def rref_rank(mat):
    """Exact Gaussian elimination rank over Fraction."""
    m = [[Fraction(v) for v in row] for row in mat]
    rows = len(m)
    cols = len(m[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        m[r] = [v / pv for v in m[r]]
        for i in range(rows):
            if i != r and m[i][c] != 0:
                fac = m[i][c]
                m[i] = [m[i][j] - fac * m[r][j] for j in range(cols)]
        r += 1
    return r


def verify_virtual_work_homotopy():
    # Test inhomogeneous potential pot = 3*x1*x2 + x1^2*x3 + x1^3*x2 + x2^2*x3^2 - x1*x3^3
    pot = {
        (1, 1, 0): Fraction(3),
        (2, 0, 1): Fraction(1),
        (3, 1, 0): Fraction(1),
        (0, 2, 2): Fraction(1),
        (1, 0, 3): Fraction(-1),
    }
    r_poly = [poly_add({}, poly_diff(pot, i), Fraction(-1)) for i in range(3)]
    # p_rec(x) = -int_0^1 sum_j x_j r_j(s x) ds: for monomial c * x^k in x_j * r_j(x) of total deg D,
    # int_0^1 s^(D - 1) ds = 1 / D.
    sum_xj_rj = {}
    for j in range(3):
        xj = {(1 if idx == j else 0 for idx in range(3)): Fraction(1)}
        xj = {tuple(1 if idx == j else 0 for idx in range(3)): Fraction(1)}
        sum_xj_rj = poly_add(sum_xj_rj, poly_mul(xj, r_poly[j]))
    p_rec = {k: -v / sum(k) for k, v in sum_xj_rj.items()}
    for i in range(3):
        neg_grad_i = poly_add({}, poly_diff(p_rec, i), Fraction(-1))
        assert neg_grad_i == r_poly[i]
    print("[PASS] 1. Virtual-work pressure homotopy formula verified over Q.")


def verify_2jet_realization_3d_and_2d():
    x_mon = [{tuple(1 if idx == j else 0 for idx in range(3)): Fraction(1)} for j in range(3)]

    # Build basis of J_2(3): H[i][j][k] symmetric in (j, k) with sum_i H[i][i][k] = 0 (dim = 18 - 3 = 15)
    # Free parameters: for each i in {0,1,2} and (j <= k) except (0,0,0), (1,1,1), (2,2,2) -> 15 parameters!
    # Wait: H[0][0][0] = -H[1][1][0] - H[2][2][0], H[1][1][1] = -H[0][0][1] - H[2][2][1], H[2][2][2] = -H[0][0][2] - H[1][1][2].
    free_slots_3d = [
        (i, j, k)
        for i in range(3)
        for j in range(3)
        for k in range(j, 3)
        if not (i == j == k)
    ]
    assert len(free_slots_3d) == 15

    # Test ALL 3 + 8 + 15 = 26 basis vectors of R^3 (+) sl_3(R) (+) J_2(3):
    for mode in range(26):
        u0 = [Fraction(0)] * 3
        A = [[Fraction(0)] * 3 for _ in range(3)]
        H = [[[Fraction(0)] * 3 for _ in range(3)] for _ in range(3)]
        if mode < 3:
            u0[mode] = Fraction(1)
        elif mode < 11:
            idx = mode - 3
            pairs = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
            r, c = pairs[idx]
            A[r][c] = Fraction(1)
            A[2][2] = -A[0][0] - A[1][1]
        else:
            i0, j0, k0 = free_slots_3d[mode - 11]
            H[i0][j0][k0] = Fraction(1)
            H[i0][k0][j0] = Fraction(1)
            H[0][0][0] = -H[1][1][0] - H[2][2][0]
            H[1][1][1] = -H[0][0][1] - H[2][2][1]
            H[2][2][2] = -H[0][0][2] - H[1][1][2]

        P = []
        for i in range(3):
            pi = {(0, 0, 0): u0[i]} if u0[i] != 0 else {}
            for j in range(3):
                if A[i][j] != 0:
                    pi = poly_add(pi, x_mon[j], A[i][j])
                for k in range(3):
                    if H[i][j][k] != 0:
                        pi = poly_add(pi, poly_mul(x_mon[j], x_mon[k]), Fraction(1, 2) * H[i][j][k])
            P.append(pi)

        # Verify div P == 0:
        div_P = {}
        for i in range(3):
            div_P = poly_add(div_P, poly_diff(P[i], i))
        assert div_P == {}

        # Poincare vector potential B(x) = int_0^1 s (P(s x) x x) ds:
        # If P(x) has degree-m term, P(s x) x x has degree m+1 in x and weight s^(m+1),
        # so int_0^1 s^(m+1) ds = 1 / (m + 2) = 1 / (deg_term + 1).
        cross_Px = [
            poly_add(poly_mul(P[1], x_mon[2]), poly_mul(P[2], x_mon[1]), Fraction(-1)),
            poly_add(poly_mul(P[2], x_mon[0]), poly_mul(P[0], x_mon[2]), Fraction(-1)),
            poly_add(poly_mul(P[0], x_mon[1]), poly_mul(P[1], x_mon[0]), Fraction(-1)),
        ]
        B = [{k: v / (sum(k) + 1) for k, v in c.items()} for c in cross_Px]
        curl_B = [
            poly_add(poly_diff(B[2], 1), poly_diff(B[1], 2), Fraction(-1)),
            poly_add(poly_diff(B[0], 2), poly_diff(B[2], 0), Fraction(-1)),
            poly_add(poly_diff(B[1], 0), poly_diff(B[0], 1), Fraction(-1)),
        ]
        for i in range(3):
            assert curl_B[i] == P[i]
            assert poly_eval_zero(curl_B[i], 3) == u0[i]
            for j in range(3):
                assert poly_eval_zero(poly_diff(curl_B[i], j), 3) == A[i][j]
                for k in range(3):
                    assert poly_eval_zero(poly_diff(poly_diff(curl_B[i], j), k), 3) == H[i][j][k]

    # 2D streamfunction check across all 2 + 3 + 4 = 9 basis vectors of R^2 (+) sl_2(R) (+) J_2(2):
    x2_mon = [{(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}]
    for mode in range(9):
        vals = [Fraction(1 if idx == mode else 0) for idx in range(9)]
        u00, u01, a00, a01, a10, h001, h011, h100, h101 = vals
        p1 = poly_clean({
            (0, 0): u00,
            (1, 0): a00,
            (0, 1): a01,
            (2, 0): Fraction(-1, 2) * h101,
            (1, 1): h001,
            (0, 2): Fraction(1, 2) * h011,
        })
        p2 = poly_clean({
            (0, 0): u01,
            (1, 0): a10,
            (0, 1): -a00,
            (2, 0): Fraction(1, 2) * h100,
            (1, 1): h101,
            (0, 2): Fraction(-1, 2) * h001,
        })
        assert poly_add(poly_diff(p1, 0), poly_diff(p2, 1)) == {}
        # psi(x) = int_0^1 (x2 P1(s x) - x1 P2(s x)) ds -> divide each monomial of deg D by D:
        integrand = poly_add(poly_mul(x2_mon[1], p1), poly_mul(x2_mon[0], p2), Fraction(-1))
        psi = {k: v / sum(k) for k, v in integrand.items()}
        assert poly_diff(psi, 1) == p1
        assert poly_add({}, poly_diff(psi, 0), Fraction(-1)) == p2
    print("[PASS] 2. All 26 3D and 9 2D divergence-free 2-jet basis realizations verified over Q.")


def verify_so3_and_so2_classifications():
    s2 = QSqrt2(0, Fraction(1, 2))  # sqrt(2)/2
    ns2 = QSqrt2(0, Fraction(-1, 2))
    z = QSqrt2(0)
    one = QSqrt2(1)
    R45 = [[s2, ns2, z], [s2, s2, z], [z, z, one]]
    R45T = [[R45[j][i] for j in range(3)] for i in range(3)]

    def mat_mul(X, Y):
        return [
            [sum((X[i][k] * Y[k][j] for k in range(3)), QSqrt2(0)) for j in range(3)]
            for i in range(3)
        ]

    def mat_vec(X, v):
        return [sum((X[i][k] * v[k] for k in range(3)), QSqrt2(0)) for i in range(3)]

    # 3D beta = 1: L1(A)_i = b1 * A_{ii} + b2 * (curl A)_i on A_test = diag(1, -1, 0)
    A_test = [[QSqrt2(1), z, z], [z, QSqrt2(-1), z], [z, z, z]]
    A_rot = mat_mul(mat_mul(R45, A_test), R45T)
    # Check b1 = 1, b2 = 0 fails covariance while b1 = 0, b2 = 1 satisfies covariance:
    L1_diag = lambda M: [M[0][0], M[1][1], M[2][2]]
    L1_curl = lambda M: [M[2][1] - M[1][2], M[0][2] - M[2][0], M[1][0] - M[0][1]]
    assert L1_diag(A_rot) != mat_vec(R45, L1_diag(A_test))
    assert L1_curl(A_rot) == mat_vec(R45, L1_curl(A_test))

    # 3D beta = 2: elementary two-jet proof on HA and HB over Q(sqrt(2))
    def rot_H(R, Ht):
        out = [[[QSqrt2(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    acc = QSqrt2(0)
                    for p in range(3):
                        for q in range(3):
                            for r in range(3):
                                if Ht[p][q][r] != QSqrt2(0):
                                    acc = acc + R[a][p] * R[b][q] * R[c][r] * Ht[p][q][r]
                    out[a][b][c] = acc
        return out

    def L2_basis(Ht, m):
        # m = 0: Ht[i][j][j] + Ht[i][k][k]; m = 1: Ht[j][i][j] + Ht[k][i][k]; m = 2: Ht[j][i][k] - Ht[k][i][j]
        out = []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            if m == 0:
                out.append(Ht[i][j][j] + Ht[i][k][k])
            elif m == 1:
                out.append(Ht[j][i][j] + Ht[k][i][k])
            else:
                out.append(Ht[j][i][k] - Ht[k][i][j])
        return out

    HA = [[[QSqrt2(0)] * 3 for _ in range(3)] for _ in range(3)]
    HA[0][0][1] = HA[0][1][0] = QSqrt2(1)
    HA[1][1][1] = QSqrt2(-1)
    HB = [[[QSqrt2(0)] * 3 for _ in range(3)] for _ in range(3)]
    HB[1][0][2] = HB[1][2][0] = QSqrt2(1)

    # Verify manuscript identities in Section 4:
    # (R45 L2(HA))_0 = -c2 / sqrt(2) = (0 - 1/2 sqrt(2)) c2, and L2(R45.HA)_0 = (3 c1 + c2)/(2 sqrt(2)) = (3/4 c1 + 1/4 c2) sqrt(2)
    r_HA = rot_H(R45, HA)
    assert [mat_vec(R45, L2_basis(HA, m))[0] for m in range(3)] == [
        QSqrt2(0, 0),
        QSqrt2(0, Fraction(-1, 2)),
        QSqrt2(0, 0),
    ]
    assert [L2_basis(r_HA, m)[0] for m in range(3)] == [
        QSqrt2(0, Fraction(3, 4)),
        QSqrt2(0, Fraction(1, 4)),
        QSqrt2(0, 0),
    ]
    # Hence 3/4 c1 + 1/4 c2 = -1/2 c2 <=> 3/4 c1 + 3/4 c2 = 0 <=> c2 = -c1!
    r_HB = rot_H(R45, HB)
    assert [mat_vec(R45, L2_basis(HB, m))[0] for m in range(3)] == [
        QSqrt2(0, 0),
        QSqrt2(0, 0),
        QSqrt2(0, Fraction(1, 2)),
    ]
    assert [L2_basis(r_HB, m)[0] for m in range(3)] == [
        QSqrt2(0, 0),
        QSqrt2(0, 0),
        QSqrt2(Fraction(1, 2), 0),
    ]
    # Hence (1/2) c3 = (1/2 sqrt(2)) c3 <=> c3 = 0!

    # Also check full Lie-algebra invariance dim Hom_{so(2)}(J_2(2), R^2) == 2 over Q:
    # Basis of Hom(J_2(2), R^2) has 2 * 4 = 8 parameters k_{i, m} on free_H2 = (h001, h011, h100, h101).
    # Under J = [[0, -1], [1, 0]], compute d_J(H2) explicitly on each of the 4 basis tensors of J_2(2):
    J2 = [[Fraction(0), Fraction(-1)], [Fraction(1), Fraction(0)]]

    def build_H2(vals):
        h001, h011, h100, h101 = vals
        return [[[-h101, h001], [h001, h011]], [[h100, h101], [h101, -h001]]]

    d_free_cols = []
    for b_idx in range(4):
        v = [Fraction(1 if m == b_idx else 0) for m in range(4)]
        H2 = build_H2(v)
        dH = [
            [
                [
                    sum(
                        J2[i][p] * H2[p][j][k] + J2[j][p] * H2[i][p][k] + J2[k][p] * H2[i][j][p]
                        for p in range(2)
                    )
                    for k in range(2)
                ]
                for j in range(2)
            ]
            for i in range(2)
        ]
        d_free_cols.append([dH[0][0][1], dH[0][1][1], dH[1][0][0], dH[1][0][1]])

    # Linear equations on k_{0,0..3}, k_{1,0..3}: for each i in {0,1} and b_idx in {0..3},
    # sum_m k_{i, m} * d_free_cols[b_idx][m] - sum_p J2[i][p] * k_{p, b_idx} == 0
    mat_2d = []
    for i in range(2):
        for b_idx in range(4):
            row = [Fraction(0)] * 8
            for m in range(4):
                row[4 * i + m] += d_free_cols[b_idx][m]
            for p in range(2):
                row[4 * p + b_idx] -= J2[i][p]
            mat_2d.append(row)
    nullity_2d = 8 - rref_rank(mat_2d)
    assert nullity_2d == 2

    # Check J * Lap(u) = -grad(omega) on all degree-3 streamfunction monomials psi = x1^a x2^b (a+b <= 4):
    for a in range(5):
        for b in range(5 - a):
            psi = {(a, b): Fraction(1)}
            u1 = poly_diff(psi, 1)
            u2 = poly_add({}, poly_diff(psi, 0), Fraction(-1))
            omega = poly_add(poly_diff(u2, 0), poly_diff(u1, 1), Fraction(-1))
            lap_u1 = poly_add(poly_diff(poly_diff(u1, 0), 0), poly_diff(poly_diff(u1, 1), 1))
            lap_u2 = poly_add(poly_diff(poly_diff(u2, 0), 0), poly_diff(poly_diff(u2, 1), 1))
            # J * Lap(u) = (-lap_u2, lap_u1)
            assert poly_add(poly_add({}, lap_u2, Fraction(-1)), poly_diff(omega, 0)) == {}
            assert poly_add(lap_u1, poly_diff(omega, 1)) == {}
    print("[PASS] 3. SO(3) parity restoration in 3D and SO(2) Avron odd viscosity in 2D verified.")


def verify_helicity_and_scaling_counterexamples():
    # chi = (1 - (x1^2 + x2^2 + x3^2))^4
    one_minus_r2 = {
        (0, 0, 0): Fraction(1),
        (2, 0, 0): Fraction(-1),
        (0, 2, 0): Fraction(-1),
        (0, 0, 2): Fraction(-1),
    }
    chi = {(0, 0, 0): Fraction(1)}
    for _ in range(4):
        chi = poly_mul(chi, one_minus_r2)
    a_vec = [poly_diff(chi, 1), poly_add({}, poly_diff(chi, 0), Fraction(-1)), {}]
    b_vec = [
        poly_add(poly_diff(a_vec[2], 1), poly_diff(a_vec[1], 2), Fraction(-1)),
        poly_add(poly_diff(a_vec[0], 2), poly_diff(a_vec[2], 0), Fraction(-1)),
        poly_add(poly_diff(a_vec[1], 0), poly_diff(a_vec[0], 1), Fraction(-1)),
    ]
    div_b = {}
    for i in range(3):
        div_b = poly_add(div_b, poly_diff(b_vec[i], i))
    assert div_b == {}
    assert [poly_eval_zero(bi, 3) for bi in b_vec] == [Fraction(0), Fraction(0), Fraction(16)]

    # Ladyzhenskaya p-Laplacian scaling exponents: alpha = (p - 1)/(3 - p), beta = 2/(3 - p)
    for p in (Fraction(4), Fraction(5, 2), Fraction(7, 3), Fraction(11, 4)):
        alpha = (p - 1) / (3 - p)
        beta = Fraction(2) / (3 - p)
        assert alpha + beta == 2 * alpha + 1
        assert (p - 2) * (alpha + 1) + (alpha + 2) == 2 * alpha + 1
    assert (Fraction(4) - 1) / (3 - Fraction(4)) == Fraction(-3)
    assert Fraction(2) / (3 - Fraction(4)) == Fraction(-2)
    for theta in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        p = 2 + theta
        assert (p - 1) / (3 - p) == (1 + theta) / (1 - theta)
        assert Fraction(2) / (3 - p) == Fraction(2) / (1 - theta)
    print("[PASS] 4. Helicity witness b(0) = (0, 0, 16) and p-Laplacian scaling exponents verified.")


if __name__ == "__main__":
    verify_virtual_work_homotopy()
    verify_2jet_realization_3d_and_2d()
    verify_so3_and_so2_classifications()
    verify_helicity_and_scaling_counterexamples()
    print("ALL CHECKS PASSED.")
