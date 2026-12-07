#!/usr/bin/env python3
# Paper 6 audit, check (a): interpolation at centres whose torus parts coincide (Section 5.1, joint separation).
# Chart of arXiv:2611.30820v1, (3.2):  Y_j -> b_j (1 + t_j),   X_i -> zeta_i + U_i + log(1 + t_last) - sum_{j<last} r_ij log(1 + t_j).
# Exact rational arithmetic, truncated power series in (t_1..t_n, U_1..U_m). Written from the statements, not from the author's script.
from fractions import Fraction as Fr
from itertools import product
from math import comb, lcm
import sys

def smul(a, b, D):
    out = {}
    for ea, ca in a.items():
        da = sum(ea)
        for eb, cb in b.items():
            if da + sum(eb) > D: continue
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c != 0}

def unit(N, j, d=1):
    e = [0] * N; e[j] = d; return tuple(e)

def chart(n, m, slopes, b, zeta, D):
    """series of the n torus coordinates and the m additive coordinates at the centre (b, zeta), through total degree D."""
    N = n + m
    logs = [{unit(N, j, d): Fr((-1) ** (d + 1), d) for d in range(1, D + 1)} for j in range(n)]
    Y = [{(0,) * N: Fr(b[j]), unit(N, j): Fr(b[j])} for j in range(n)]
    X = []
    for i in range(m):
        s = {(0,) * N: Fr(zeta[i]), unit(N, n + i): Fr(1)}
        for e, c in logs[n - 1].items(): s[e] = s.get(e, 0) + c
        for j in range(n - 1):
            for e, c in logs[j].items(): s[e] = s.get(e, 0) - Fr(slopes[i][j]) * c
        X.append({e: c for e, c in s.items() if c != 0})
    return Y + X

def indices(N, bound, weights=None, strict=False):
    """exponent vectors of N variables with weighted degree <= bound (or < bound), ordered by (total degree, tuple)."""
    weights = weights or [1] * N
    top = [int(Fr(bound) / Fr(w)) + 1 for w in weights]
    out = []
    for e in product(*[range(t + 1) for t in top]):
        s = sum(Fr(w) * x for w, x in zip(weights, e))
        if (s < bound) if strict else (s <= bound): out.append(e)
    return sorted(out, key=lambda e: (sum(e), e))

def jet_matrix(n, m, slopes, centres, rows, cols):
    N = n + m
    D = max(sum(r) for r in rows)
    M = []
    for (b, zeta) in centres:
        base = chart(n, m, slopes, b, zeta, D)
        emax = [max(c[v] for c in cols) for v in range(N)]
        tabs = []
        for v in range(N):
            t = [{(0,) * N: Fr(1)}]
            for _ in range(emax[v]): t.append(smul(t[-1], base[v], D))
            tabs.append(t)
        series = []
        for c in cols:
            s = {(0,) * N: Fr(1)}
            for v in range(N):
                if c[v]: s = smul(s, tabs[v][c[v]], D)
            series.append(s)
        for r in rows:
            M.append([s.get(r, Fr(0)) for s in series])
    return M

QP = 2305843009213693951            # 2^61 - 1
def rank_mod(M, Q=QP):
    A = [[(x.numerator % Q) * pow(x.denominator % Q, -1, Q) % Q for x in row] for row in M]
    nr, nc = len(A), len(A[0]); piv, r = [], 0
    for c in range(nc):
        p = next((i for i in range(r, nr) if A[i][c]), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c], -1, Q); A[r] = [x * inv % Q for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c]:
                f = A[i][c]; A[i] = [(x - f * y) % Q for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
        if r == nr: break
    return r, piv

def det_frac(M):
    n = len(M); scale = Fr(1); A = []
    for row in M:
        l = 1
        for x in row: l = lcm(l, x.denominator)
        A.append([int(x * l) for x in row]); scale *= l
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None: return Fr(0)
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return Fr(sign * A[n - 1][n - 1]) / scale

def character(r, b):
    """chi_r(b) = b_last^N * prod_{j<last} b_j^(-N r_j), N the product of the reduced denominators of r."""
    Nr = 1
    for x in r: Nr *= Fr(x).denominator
    val = Fr(b[-1]) ** Nr
    for j, x in enumerate(r): val *= Fr(b[j]) ** int(-Nr * Fr(x))
    return val

def check_J(slopes, centres):
    ok = True
    for i, r in enumerate(slopes):
        pairs = [(character(r, b), Fr(z[i])) for b, z in centres]
        ok &= len(set(pairs)) == len(pairs)
    chars_distinct = all(len({character(r, b) for b, _ in centres}) == len(centres) for r in slopes)
    torus_distinct = len({tuple(b) for b, _ in centres}) == len(centres)
    return ok, chars_distinct, torus_distinct

def run(label, n, m, slopes, centres, rows, cols, want_det=False):
    J, cd, td = check_J(slopes, centres)
    M = jet_matrix(n, m, slopes, centres, rows, cols)
    r, piv = rank_mod(M)
    print("%s: %d centres, torus parts distinct: %s, characters distinct: %s, (J): %s; rows %d, columns %d, rank %d%s"
          % (label, len(centres), td, cd, J, len(M), len(cols), r, "  FULL" if r == len(M) else "  DEFICIENT"))
    if want_det and r == len(M):
        d = det_frac([[row[c] for c in piv] for row in M])
        print("   minor on the leftmost independent columns:", d)
    sys.stdout.flush()
    return r == len(M)

if __name__ == "__main__":
    n, m = 2, 2
    slopes = [(Fr(1, 2),), (Fr(-1, 3),)]
    d = (Fr(1, 3), Fr(2, 5))
    rows2 = indices(4, 2); cols5 = indices(4, 5)
    res = {}
    # A: the author's case. Two centres with the same torus point (2,3), markers 0 and 1, all jets of order <= 2, monomials of degree <= 5.
    cA = [((2, 3), tuple(j * x for x in d)) for j in (0, 1)]
    res["A"] = run("A  author's case", n, m, slopes, cA, rows2, cols5, want_det=True)
    # B: three centres on one torus point, markers 0, 1, 2. The three full points lie on the line Y = (2,3), X = s*d.
    # A polynomial of degree D restricted to that line has D+1 coefficients, and jets of order <= 2 at three points of the line
    # give 9 conditions on it. So degree 6 must lose 9 - 7 = 2, degree 7 must lose 1, degree 8 none.
    cB = [((2, 3), tuple(j * x for x in d)) for j in (0, 1, 2)]
    for D, want in ((6, 43), (7, 44), (8, 45)):
        M = jet_matrix(n, m, slopes, cB, rows2, indices(4, D)); r, _ = rank_mod(M)
        print("B  three markers on one torus point, order <= 2, degree <= %d: rows 45, columns %d, rank %d (line count predicts %d)"
              % (D, len(M[0]), r, want)); assert r == want
    res["B8"] = True
    # C: a 3 x 3 box of the shape of Section 5.1: torus part (2,3)^(c1-c2), marker c1+c2 (torus parts repeat along c1-c2 = const).
    cC = [((Fr(2) ** (c1 - c2), Fr(3) ** (c1 - c2)), tuple((c1 + c2) * x for x in d)) for c1 in range(3) for c2 in range(3)]
    res["C"] = run("C  3x3 box, torus (2,3)^(c1-c2), marker c1+c2", n, m, slopes, cC, rows2, indices(4, 8))
    # D: characters collide for the first slope although the torus points differ: chi_(1/2)(Y) = Y_2^2 / Y_1, equal at (2,3) and (8,6).
    cD = [((2, 3), (Fr(0), Fr(0))), ((8, 6), d)]
    assert character(slopes[0], (2, 3)) == character(slopes[0], (8, 6))
    res["D"] = run("D  equal first character, different torus points, different markers", n, m, slopes, cD, rows2, cols5)
    # E: a weighted packet with the filtration of the paper at toy size and separated additive weights:
    #    columns omega|xi| + w.alpha <= H, rows u|lambda| + w.gamma/theta < H, three markers on one torus point.
    #    Necessary counts hold: on the torus fibre 3 * 4 = 12 jet conditions against 16 monomials in X.
    omega, u, w, theta, H = Fr(1), Fr(4), (Fr(1), Fr(6)), Fr(1, 3), Fr(12)
    colsE = indices(4, H, [omega, omega, w[0], w[1]])
    rowsE = indices(4, H, [u, u, w[0] / theta, w[1] / theta], strict=True)
    fibre_rows = len([r for r in rowsE if r[0] == 0 and r[1] == 0]); fibre_cols = len([c for c in colsE if c[0] == 0 and c[1] == 0])
    print("E  fibre count: %d centres x %d pure additive jets = %d against %d monomials in X" % (3, fibre_rows, 3 * fibre_rows, fibre_cols))
    res["E"] = run("E  weighted packet (omega=1, u=4, w=(1,6), theta=1/3, H=12), three markers on one torus point", n, m, slopes, cB, rowsE, colsE)
    # E2: the same packet with theta = 2/3: now 3 centres x 10 pure additive jets = 30 conditions exceed the 21 monomials in X,
    #     so the rank must drop by at least 9 (the necessary condition  s_0 * theta^m <= 1  on a torus fibre, in toy form).
    theta2 = Fr(2, 3)
    rowsE2 = indices(4, H, [u, u, w[0] / theta2, w[1] / theta2], strict=True)
    f2 = len([r for r in rowsE2 if r[0] == 0 and r[1] == 0])
    M = jet_matrix(n, m, slopes, cB, rowsE2, colsE); r, _ = rank_mod(M)
    print("E2 same with theta=2/3: fibre count %d against %d; rows %d, columns %d, rank %d (must lose at least %d)"
          % (3 * f2, fibre_cols, len(M), len(colsE), r, 3 * f2 - fibre_cols))
    assert 3 * f2 > fibre_cols and r <= len(M) - (3 * f2 - fibre_cols)
    # F: three torus coordinates (k = 2), two additive, two coincident torus points; degree 4 loses 6 - 5 = 1 on the line, degree 5 none.
    slopes3 = [(Fr(1, 2), Fr(2, 3)), (Fr(-1, 3), Fr(1, 4))]
    cF = [((2, 3, 5), tuple(j * x for x in d)) for j in (0, 1)]
    for D, want in ((4, 41), (5, 42)):
        M = jet_matrix(3, 2, slopes3, cF, indices(5, 2), indices(5, D)); r, _ = rank_mod(M)
        print("F  n = 3, two markers on one torus point, order <= 2, degree <= %d: rows 42, columns %d, rank %d (line count predicts %d)"
              % (D, len(M[0]), r, want)); assert r == want
    res["F5"] = True
    # negative control: the same full point twice (not allowed by (J)) must give repeated rows.
    cN = [((2, 3), (Fr(0), Fr(0))), ((2, 3), (Fr(0), Fr(0)))]
    okN = run("N  negative control, one full point listed twice", n, m, slopes, cN, rows2, cols5)
    assert all(res.values()) and not okN
    print("ALL CHECKS PASSED")
