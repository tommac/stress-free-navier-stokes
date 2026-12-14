#!/usr/bin/env python3
"""Standalone exact verification suite for:
Stress-free constitutive jet rigidity, automatic parity restoration in three dimensions,
and planar odd-viscosity pressure absorption (v3.0.0).

Uses only the Python 3 standard library (fractions) with RuntimeError guards (immune to
python -O) so offline container replay in python:3.12.7-slim runs with zero dependencies.
"""
from fractions import Fraction


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


# Multivariate polynomials over Q represented as dict {(e1, ..., ed): Fraction}
def poly_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p: dict, q: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def poly_diff(p: dict, var_idx: int) -> dict:
    out: dict = {}
    for k, v in p.items():
        e = k[var_idx]
        if e > 0:
            nk = k[:var_idx] + (e - 1,) + k[var_idx + 1 :]
            out[nk] = out.get(nk, Fraction(0)) + e * v
    return poly_clean(out)


def poly_eval_zero(p: dict, d: int) -> Fraction:
    return p.get((0,) * d, Fraction(0))


def dfact(n: int) -> int:
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def int_unit_ball_over_pi(poly: dict) -> Fraction:
    """Exact integral over the 3D unit ball B_1(0) divided by pi for a polynomial in (x1, x2, x3)."""
    tot = Fraction(0)
    for (i, j, k), val in poly.items():
        if i % 2 == 1 or j % 2 == 1 or k % 2 == 1:
            continue
        s = i + j + k
        num = 4 * dfact(i - 1) * dfact(j - 1) * dfact(k - 1)
        den = (s + 3) * dfact(s + 1)
        tot += val * Fraction(num, den)
    return tot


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


def rref_rank(mat: list) -> int:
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


def verify_virtual_work_homotopy_and_non_gradient_witness() -> None:
    # 1a. Verify homotopy recovery p(x) = -int_0^1 sum_j x_j r_j(s x) ds across EVERY
    #     nonconstant monomial potential x1^a x2^b x3^c of degree 1 <= a + b + c <= 4 (34 basis potentials).
    basis_count = 0
    for a in range(5):
        for b in range(5 - a):
            for c in range(5 - a - b):
                if a + b + c == 0:
                    continue
                basis_count += 1
                pot = {(a, b, c): Fraction(1)}
                r_poly = [poly_add({}, poly_diff(pot, i), Fraction(-1)) for i in range(3)]
                sum_xj_rj: dict = {}
                for j in range(3):
                    xj = {tuple(1 if idx == j else 0 for idx in range(3)): Fraction(1)}
                    sum_xj_rj = poly_add(sum_xj_rj, poly_mul(xj, r_poly[j]))
                p_rec = {k: -v / sum(k) for k, v in sum_xj_rj.items()}
                check(p_rec == pot, f"Homotopy failed on monomial {(a, b, c)}")
                for i in range(3):
                    check(poly_add({}, poly_diff(p_rec, i), Fraction(-1)) == r_poly[i], "Gradient recovery mismatch")
    check(basis_count == 34, f"Expected 34 nonconstant degree<=4 monomials, got {basis_count}")

    # 1b. Theorem 2(1) NS1 witness: rotational force r_rot(x) = (-x2, x1, 0) has curl(r_rot) = (0, 0, 2) != 0,
    #     plus finite-regularity C^3 polynomial virtual-work companion psi(x) = (1 - |x|^2)_+^4,
    #     w_poly = (d_2 psi, -d_1 psi, 0) (div w_poly == 0 on B_1), giving exact unit-ball virtual work
    #     (1/pi) * int_{B_1} r_rot . w_poly dx = 1024 / 3465 > 0 (distinct from the C_c^infty bump in the text).
    r_rot = [{(0, 1, 0): Fraction(-1)}, {(1, 0, 0): Fraction(1)}, {}]
    curl_z = poly_add(poly_diff(r_rot[1], 0), poly_diff(r_rot[0], 1), Fraction(-1))
    check(curl_z == {(0, 0, 0): Fraction(2)}, f"Unexpected curl_z of r_rot: {curl_z}")

    one_minus_r2 = {(0, 0, 0): Fraction(1), (2, 0, 0): Fraction(-1), (0, 2, 0): Fraction(-1), (0, 0, 2): Fraction(-1)}
    psi_c3 = {(0, 0, 0): Fraction(1)}
    for _ in range(4):
        psi_c3 = poly_mul(psi_c3, one_minus_r2)
    w_poly = [poly_diff(psi_c3, 1), poly_add({}, poly_diff(psi_c3, 0), Fraction(-1)), {}]
    check(poly_add(poly_diff(w_poly[0], 0), poly_diff(w_poly[1], 1)) == {}, "w_poly not divergence-free on B_1")
    work_integrand = poly_add(poly_mul(r_rot[0], w_poly[0]), poly_mul(r_rot[1], w_poly[1]))
    work_over_pi = int_unit_ball_over_pi(work_integrand)
    check(work_over_pi == Fraction(1024, 3465), f"Unexpected virtual work/pi: {work_over_pi}")
    print("[PASS] 1. Virtual-work pressure homotopy (34 basis potentials) and NS1 curl + C^3 work (1024*pi/3465) verified.")


def verify_2jet_realization_3d_and_2d() -> None:
    x_mon = [{tuple(1 if idx == j else 0 for idx in range(3)): Fraction(1)} for j in range(3)]
    free_slots_3d = [
        (i, j, k)
        for i in range(3)
        for j in range(3)
        for k in range(j, 3)
        if not (i == j == k)
    ]
    check(len(free_slots_3d) == 15, "dim J_2(3) != 15")

    # Test ALL 3 + 8 + 15 = 26 basis vectors of R^3 (+) sl_3(R) (+) J_2(3):
    for mode in range(26):
        u0 = [Fraction(0)] * 3
        A = [[Fraction(0)] * 3 for _ in range(3)]
        H = [[[Fraction(0)] * 3 for _ in range(3)] for _ in range(3)]
        if mode < 3:
            u0[mode] = Fraction(1)
        elif mode < 11:
            pairs = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
            r, c = pairs[mode - 3]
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

        div_P: dict = {}
        for i in range(3):
            div_P = poly_add(div_P, poly_diff(P[i], i))
        check(div_P == {}, "3D polynomial jet not divergence-free")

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
            check(curl_B[i] == P[i], "curl B != P")
            check(poly_eval_zero(curl_B[i], 3) == u0[i], "0-jet mismatch")
            for j in range(3):
                check(poly_eval_zero(poly_diff(curl_B[i], j), 3) == A[i][j], "1-jet mismatch")
                for k in range(3):
                    check(poly_eval_zero(poly_diff(poly_diff(curl_B[i], j), k), 3) == H[i][j][k], "2-jet mismatch")

    # 2D streamfunction check across all 2 + 3 + 4 = 9 basis vectors of R^2 (+) sl_2(R) (+) J_2(2):
    x2_mon = [{(1, 0): Fraction(1)}, {(0, 1): Fraction(1)}]
    for mode in range(9):
        vals = [Fraction(1 if idx == mode else 0) for idx in range(9)]
        u00, u01, a00, a01, a10, h001, h011, h100, h101 = vals
        p1 = poly_clean({
            (0, 0): u00, (1, 0): a00, (0, 1): a01,
            (2, 0): Fraction(-1, 2) * h101, (1, 1): h001, (0, 2): Fraction(1, 2) * h011,
        })
        p2 = poly_clean({
            (0, 0): u01, (1, 0): a10, (0, 1): -a00,
            (2, 0): Fraction(1, 2) * h100, (1, 1): h101, (0, 2): Fraction(-1, 2) * h001,
        })
        check(poly_add(poly_diff(p1, 0), poly_diff(p2, 1)) == {}, "2D polynomial jet not divergence-free")
        integrand = poly_add(poly_mul(x2_mon[1], p1), poly_mul(x2_mon[0], p2), Fraction(-1))
        psi = {k: v / sum(k) for k, v in integrand.items()}
        check(poly_diff(psi, 1) == p1 and poly_add({}, poly_diff(psi, 0), Fraction(-1)) == p2, "2D streamfunction mismatch")
    print("[PASS] 2. All 26 3D and 9 2D divergence-free 2-jet basis realizations verified over Q.")


def verify_full_unreduced_so3_and_so2_classifications() -> None:
    # 3a. Full unreduced Lie-algebra classification of Hom_{so(3)}(sl_3(R), R^3) (3 * 8 = 24 parameters)
    #     and Hom_{so(3)}(J_2(3), R^3) (3 * 15 = 45 parameters) over Q — no hand ansatz assumed!
    gens_so3 = [
        [[Fraction(0), Fraction(0), Fraction(0)], [Fraction(0), Fraction(0), Fraction(-1)], [Fraction(0), Fraction(1), Fraction(0)]],
        [[Fraction(0), Fraction(0), Fraction(1)], [Fraction(0), Fraction(0), Fraction(0)], [Fraction(-1), Fraction(0), Fraction(0)]],
        [[Fraction(0), Fraction(-1), Fraction(0)], [Fraction(1), Fraction(0), Fraction(0)], [Fraction(0), Fraction(0), Fraction(0)]],
    ]

    pairs_A = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]

    def build_A3(v):
        A = [[Fraction(0)] * 3 for _ in range(3)]
        for idx, (r, c) in enumerate(pairs_A):
            A[r][c] = v[idx]
        A[2][2] = -A[0][0] - A[1][1]
        return A

    mat_so3_A = []
    for G in gens_so3:
        d_cols = []
        for b_idx in range(8):
            A = build_A3([Fraction(1 if m == b_idx else 0) for m in range(8)])
            dA = [[sum(G[i][p] * A[p][j] + G[j][p] * A[i][p] for p in range(3)) for j in range(3)] for i in range(3)]
            d_cols.append([dA[r][c] for (r, c) in pairs_A])
        for i in range(3):
            for b_idx in range(8):
                row = [Fraction(0)] * 24
                for m in range(8):
                    row[8 * i + m] += d_cols[b_idx][m]
                for p in range(3):
                    row[8 * p + b_idx] -= G[i][p]
                mat_so3_A.append(row)
    nullity_3d_A = 24 - rref_rank(mat_so3_A)
    check(nullity_3d_A == 1, f"Expected dim Hom_{{so(3)}}(sl_3, R^3) == 1, got {nullity_3d_A}")

    free_slots_3d = [
        (i, j, k)
        for i in range(3)
        for j in range(3)
        for k in range(j, 3)
        if not (i == j == k)
    ]

    def build_H3(v):
        H = [[[Fraction(0)] * 3 for _ in range(3)] for _ in range(3)]
        for idx, (i0, j0, k0) in enumerate(free_slots_3d):
            H[i0][j0][k0] = v[idx]
            H[i0][k0][j0] = v[idx]
        H[0][0][0] = -H[1][1][0] - H[2][2][0]
        H[1][1][1] = -H[0][0][1] - H[2][2][1]
        H[2][2][2] = -H[0][0][2] - H[1][1][2]
        return H

    mat_so3_H = []
    for G in gens_so3:
        d_cols = []
        for b_idx in range(15):
            H = build_H3([Fraction(1 if m == b_idx else 0) for m in range(15)])
            dH = [
                [
                    [
                        sum(G[i][p] * H[p][j][k] + G[j][p] * H[i][p][k] + G[k][p] * H[i][j][p] for p in range(3))
                        for k in range(3)
                    ]
                    for j in range(3)
                ]
                for i in range(3)
            ]
            d_cols.append([dH[i0][j0][k0] for (i0, j0, k0) in free_slots_3d])
        for i in range(3):
            for b_idx in range(15):
                row = [Fraction(0)] * 45
                for m in range(15):
                    row[15 * i + m] += d_cols[b_idx][m]
                for p in range(3):
                    row[15 * p + b_idx] -= G[i][p]
                mat_so3_H.append(row)
    nullity_3d_H = 45 - rref_rank(mat_so3_H)
    check(nullity_3d_H == 1, f"Expected dim Hom_{{so(3)}}(J_2(3), R^3) == 1, got {nullity_3d_H}")

    # 3b. Verify the on-paper Q(sqrt(2)) two-jet rotation identities on HA and HB, plus explicit
    #     viscosity-identification jet P_lap = (x2^2 / 2, 0, 0) (Delta P_lap = e1 != 0 vs. Delta P^(B) = 0):
    s2, ns2, z, one = QSqrt2(0, Fraction(1, 2)), QSqrt2(0, Fraction(-1, 2)), QSqrt2(0), QSqrt2(1)
    R45 = [[s2, ns2, z], [s2, s2, z], [z, z, one]]

    def mat_vec(X, v):
        return [sum((X[i][k] * v[k] for k in range(3)), QSqrt2(0)) for i in range(3)]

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

    r_HA = rot_H(R45, HA)
    check([mat_vec(R45, L2_basis(HA, m))[0] for m in range(3)] == [QSqrt2(0), QSqrt2(0, Fraction(-1, 2)), QSqrt2(0)], "HA LHS")
    check([L2_basis(r_HA, m)[0] for m in range(3)] == [QSqrt2(0, Fraction(3, 4)), QSqrt2(0, Fraction(1, 4)), QSqrt2(0)], "HA RHS")
    r_HB = rot_H(R45, HB)
    check([mat_vec(R45, L2_basis(HB, m))[0] for m in range(3)] == [QSqrt2(0), QSqrt2(0), QSqrt2(0, Fraction(1, 2))], "HB LHS")
    check([L2_basis(r_HB, m)[0] for m in range(3)] == [QSqrt2(0), QSqrt2(0), QSqrt2(Fraction(1, 2), 0)], "HB RHS")

    check([sum((HB[i][j][j] for j in range(3)), QSqrt2(0)) for i in range(3)] == [QSqrt2(0), QSqrt2(0), QSqrt2(0)], "tr_23(HB) != 0")
    H_lap = [[[Fraction(0)] * 3 for _ in range(3)] for _ in range(3)]
    H_lap[0][1][1] = Fraction(1)
    check([sum(H_lap[i][j][j] for j in range(3)) for i in range(3)] == [Fraction(1), Fraction(0), Fraction(0)], "tr_23(H_lap) != e1")

    # 3c. Verify both the full unreduced 8-parameter (2 * 4 = 8) so(2) intertwiner system K M_J = J_2 K
    #     AND the reduced 4x4 matrix (M_J^T)^2 + I_4 on J_2(2), plus J Delta u = -grad omega:
    J2 = [[Fraction(0), Fraction(-1)], [Fraction(1), Fraction(0)]]

    def build_H2(vals):
        h001, h011, h100, h101 = vals
        return [[[-h101, h001], [h001, h011]], [[h100, h101], [h101, -h001]]]

    d_free_cols = []
    for b_idx in range(4):
        H2 = build_H2([Fraction(1 if m == b_idx else 0) for m in range(4)])
        dH = [
            [
                [
                    sum(J2[i][p] * H2[p][j][k] + J2[j][p] * H2[i][p][k] + J2[k][p] * H2[i][j][p] for p in range(2))
                    for k in range(2)
                ]
                for j in range(2)
            ]
            for i in range(2)
        ]
        d_free_cols.append([dH[0][0][1], dH[0][1][1], dH[1][0][0], dH[1][0][1]])
    M_J = [[d_free_cols[c][r] for c in range(4)] for r in range(4)]
    expected_MJ = [
        [Fraction(0), Fraction(-1), Fraction(0), Fraction(-2)],
        [Fraction(3), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-3)],
        [Fraction(2), Fraction(0), Fraction(1), Fraction(0)],
    ]
    check(M_J == expected_MJ, f"M_J mismatch: {M_J}")

    mat_so2_H = []
    for i in range(2):
        for b_idx in range(4):
            row = [Fraction(0)] * 8
            for m in range(4):
                row[4 * i + m] += M_J[m][b_idx]
            for p in range(2):
                row[4 * p + b_idx] -= J2[i][p]
            mat_so2_H.append(row)
    nullity_2d_full = 8 - rref_rank(mat_so2_H)
    check(nullity_2d_full == 2, f"Expected full 8-param dim Hom_{{so(2)}}(J_2(2), R^2) == 2, got {nullity_2d_full}")

    MT = [[M_J[j][i] for j in range(4)] for i in range(4)]
    MT2_p_I = [[sum(MT[i][k] * MT[k][j] for k in range(4)) + (Fraction(1) if i == j else Fraction(0)) for j in range(4)] for i in range(4)]
    check(4 - rref_rank(MT2_p_I) == 2, "dim ker((M_J^T)^2 + I_4) != 2")

    for a in range(5):
        for b in range(5 - a):
            psi = {(a, b): Fraction(1)}
            u1 = poly_diff(psi, 1)
            u2 = poly_add({}, poly_diff(psi, 0), Fraction(-1))
            omega = poly_add(poly_diff(u2, 0), poly_diff(u1, 1), Fraction(-1))
            lap_u1 = poly_add(poly_diff(poly_diff(u1, 0), 0), poly_diff(poly_diff(u1, 1), 1))
            lap_u2 = poly_add(poly_diff(poly_diff(u2, 0), 0), poly_diff(poly_diff(u2, 1), 1))
            check(poly_add(poly_add({}, lap_u2, Fraction(-1)), poly_diff(omega, 0)) == {}, "J Delta u_1 != -d_1 omega")
            check(poly_add(lap_u1, poly_diff(omega, 1)) == {}, "J Delta u_2 != -d_2 omega")
    print("[PASS] 3. Unreduced 24/45-param so(3) & 8-param (plus 4x4) so(2) classifications + J Delta u = -grad omega verified.")


def verify_helicity_integral_and_symbolic_sharpness() -> None:
    # 4a. Finite-regularity C^3 algebraic companion to Section 4's C_c^infty bump witness:
    #     exact rational 3D unit-ball volume integral of signed helicity int_{B_1} u_pm . (curl u_pm) dx
    #     for compactly supported C^3 cutoff chi_poly(x) = (1 - |x|^2)^4 * 1_{|x|<1}:
    one_minus_r2 = {(0, 0, 0): Fraction(1), (2, 0, 0): Fraction(-1), (0, 2, 0): Fraction(-1), (0, 0, 2): Fraction(-1)}
    chi = {(0, 0, 0): Fraction(1)}
    for _ in range(4):
        chi = poly_mul(chi, one_minus_r2)
    a_vec = [poly_diff(chi, 1), poly_add({}, poly_diff(chi, 0), Fraction(-1)), {}]
    b_vec = [
        poly_add(poly_diff(a_vec[2], 1), poly_diff(a_vec[1], 2), Fraction(-1)),
        poly_add(poly_diff(a_vec[0], 2), poly_diff(a_vec[2], 0), Fraction(-1)),
        poly_add(poly_diff(a_vec[1], 0), poly_diff(a_vec[0], 1), Fraction(-1)),
    ]
    curl_b = [
        poly_add(poly_diff(b_vec[2], 1), poly_diff(b_vec[1], 2), Fraction(-1)),
        poly_add(poly_diff(b_vec[0], 2), poly_diff(b_vec[2], 0), Fraction(-1)),
        poly_add(poly_diff(b_vec[1], 0), poly_diff(b_vec[0], 1), Fraction(-1)),
    ]
    check([poly_eval_zero(bi, 3) for bi in b_vec] == [Fraction(0), Fraction(0), Fraction(16)], "b(0) mismatch")

    b_norm2 = {}
    for i in range(3):
        b_norm2 = poly_add(b_norm2, poly_mul(b_vec[i], b_vec[i]))
    norm_b2_pi = int_unit_ball_over_pi(b_norm2)
    check(norm_b2_pi == Fraction(262144, 15015), f"||b||^2/pi mismatch: {norm_b2_pi}")

    for sign in (+1, -1):
        u_pm = [poly_add(a_vec[i], b_vec[i], Fraction(sign)) for i in range(3)]
        cu_pm = [poly_add(b_vec[i], curl_b[i], Fraction(sign)) for i in range(3)]
        dot_p: dict = {}
        for i in range(3):
            dot_p = poly_add(dot_p, poly_mul(u_pm[i], cu_pm[i]))
        hel_pi = int_unit_ball_over_pi(dot_p)
        check(hel_pi == sign * Fraction(524288, 15015), f"Signed helicity integral mismatch: {hel_pi}")

    # 4b. Symbolic polynomial-ring check over Q[p] for Ladyzhenskaya p-Laplacian
    #     alpha(p) = (p - 1)/(3 - p), beta(p) = 2/(3 - p):
    p_sym = {(1,): Fraction(1)}
    one_p = {(0,): Fraction(1)}
    num_alpha = poly_add(p_sym, one_p, Fraction(-1))        # p - 1
    num_beta = {(0,): Fraction(2)}                          # 2
    denom = poly_add({(0,): Fraction(3)}, p_sym, Fraction(-1))  # 3 - p
    lhs_conv = poly_add(num_alpha, num_beta)
    rhs_conv = poly_add(poly_add({}, num_alpha, Fraction(2)), denom)
    check(lhs_conv == rhs_conv, "Symbolic Q[p] convection scaling identity failed")

    p_minus_2 = poly_add(p_sym, {(0,): Fraction(-2)})
    alpha_p_1 = poly_add(num_alpha, denom)                   # (alpha + 1)*(3 - p)
    alpha_p_2 = poly_add(num_alpha, poly_add({}, denom, Fraction(2)))  # (alpha + 2)*(3 - p)
    lhs_plap = poly_add(poly_mul(p_minus_2, alpha_p_1), alpha_p_2)
    check(lhs_plap == rhs_conv, "Symbolic Q[p] p-Laplacian scaling identity failed")

    # 4c. Time-inhomogeneous viscosity mu * t^2 * Delta u under (NS4a_t) with (alpha, beta) = (-1/3, 2/3):
    alpha_t, beta_t = Fraction(-1, 3), Fraction(2, 3)
    check(alpha_t + beta_t == 2 * alpha_t + 1 and alpha_t + 2 == alpha_t + 3 * beta_t, "Time-inhomogeneous scaling failed")

    # 4d. Nonzero-strain solenoidal shear 2-jet P_sh(x) = (x2 + 1/2 x2^2, 0, 0):
    #     Check div P_sh == 0, S_12(0) = S_21(0) = 1/2, |S(0)|^2 = 1/2 > 0, H_{0,122} = 1 != 0,
    #     and exact symbolic divergence evaluation div(|S|^theta S)|_{x=0} = (1 + theta)*2^{-(2+theta)/2}*t^{1+theta}*e_1
    #     in Q[x1, x2, x3, t] at even polynomial exponents theta in {2, 4} (fractional theta in (0, 1) is analytical):
    t_var = {(0, 0, 0, 1): Fraction(1)}
    p_sh_t = [poly_mul(t_var, {(0, 1, 0, 0): Fraction(1), (0, 2, 0, 0): Fraction(1, 2)}), {}, {}]
    div_sh = poly_add(poly_diff(p_sh_t[0], 0), poly_add(poly_diff(p_sh_t[1], 1), poly_diff(p_sh_t[2], 2)))
    check(div_sh == {}, "Shear jet t*P_sh not divergence-free")

    S_mat = [[{} for _ in range(3)] for _ in range(3)]
    norm_S2: dict = {}
    for i in range(3):
        for j in range(3):
            sij = poly_add(poly_diff(p_sh_t[i], j), poly_diff(p_sh_t[j], i))
            sij = {k: Fraction(1, 2) * v for k, v in sij.items()}
            S_mat[i][j] = sij
            norm_S2 = poly_add(norm_S2, poly_mul(sij, sij))
    check(norm_S2.get((0, 0, 0, 2)) == Fraction(1, 2), f"|S(0)|^2 coefficient mismatch: {norm_S2}")
    check(poly_diff(poly_diff(p_sh_t[0], 1), 1).get((0, 0, 0, 1)) == Fraction(1), "H_{0,122} != 1")

    for k_half, expected_coeff in ((1, Fraction(3, 4)), (2, Fraction(5, 8))):
        theta_even = 2 * k_half
        weight = {(0, 0, 0, 0): Fraction(1)}
        for _ in range(k_half):
            weight = poly_mul(weight, norm_S2)
        div_vec_0 = []
        for i in range(3):
            acc: dict = {}
            for j in range(3):
                acc = poly_add(acc, poly_diff(poly_mul(weight, S_mat[i][j]), j))
            # Evaluate at x = (0, 0, 0), retaining polynomial in t:
            at_x0 = {(e_t,): v for (e1, e2, e3, e_t), v in acc.items() if e1 == 0 and e2 == 0 and e3 == 0}
            div_vec_0.append(at_x0)
        formula_coeff = Fraction(1 + theta_even, 2 ** ((2 + theta_even) // 2))
        check(formula_coeff == expected_coeff, "Formula coeff check")
        check(div_vec_0 == [{(1 + theta_even,): expected_coeff}, {}, {}], f"Even-theta shear divergence mismatch: {div_vec_0}")
    print("[PASS] 4. C^3 ball helicity (+-524288*pi/15015), symbolic Q[p] scaling, and even-theta shear divergence verified.")


if __name__ == "__main__":
    verify_virtual_work_homotopy_and_non_gradient_witness()
    verify_2jet_realization_3d_and_2d()
    verify_full_unreduced_so3_and_so2_classifications()
    verify_helicity_integral_and_symbolic_sharpness()
    print("ALL CHECKS PASSED.")
