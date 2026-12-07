#!/usr/bin/env python3
# Paper 6 audit, check (b): a finite toy for Section 6 with NON-UNIT conjugate offsets at a finite prime.
# Field F = Q(i), base a = 1 + 2i, prime 5 = (1+2i)(1-2i). a is a unit at the place (1-2i) and a non-unit at (1+2i);
# its conjugate 1 - 2i is the other way round. beta = a^L with L = 100 puts the unit embedding of a into 1 + 5^3 Z_5.
# Box: b_c = beta^c1 * conj(beta)^c2, marker k_c = c1 + c2, c in {0,1}^2 (z = 2, n = 1, one additive variable).
# Checks: (1) the transport identity of Section 6 entry by entry at both embeddings F -> Q_5, with the offset entering only
#             as the constant factor offset^xi (never inverted, never passed to a logarithm);
#         (2) the factorisation M = P * R through labels (class mu, additive label delta, Taylor index l) and the lower bound
#             for v_5(det) that it gives (cheapest assignment of distinct labels), against the exact valuation;
#         (3) one global determinant Z in Z[i], non-zero, whose valuations at the two primes above 5 are the two local ones.
# Exact arithmetic throughout (integers, Fractions, Gaussian integers). Written for the audit; shares no code with the author's script.
from fractions import Fraction as Fr
from math import comb, factorial
import sys

P5, NPREC, LTOY = 5, 520, 100
MOD = P5 ** NPREC

def v5(q):
    q = Fr(q)
    if q == 0: return None
    n, d, k = q.numerator, q.denominator, 0
    while n % 5 == 0: n //= 5; k += 1
    while d % 5 == 0: d //= 5; k -= 1
    return k

# ---- 5-adic data: iota^2 = -1, iota = 2 mod 5
iota = 2
for _ in range(12):
    iota = (iota - (iota * iota + 1) * pow(2 * iota, -1, MOD)) % MOD
assert (iota * iota + 1) % MOD == 0 and iota % 5 == 2
u = (1 - 2 * iota) % MOD            # image of a under tau0 (i -> -iota): a unit
pi_ = (1 + 2 * iota) % MOD          # image of conj(a) under tau0: valuation 1
assert u % 5 != 0 and pi_ % 5 == 0 and pi_ % 25 != 0
U = pow(u, LTOY, MOD)               # designated local number, in 1 + 5^3 Z_5
assert (U - 1) % 125 == 0
OFF = pow(pi_, LTOY, MOD)           # the offset: valuation 100
def log5(y):                        # log of y in 1 + 5^3 Z_5, as an integer mod 5^NPREC (series in y - 1)
    d = (y - 1) % MOD; tot = Fr(0); pw = 1
    for k in range(1, NPREC // 3 + 8):
        pw = pw * d % (MOD * 5 ** 8)
        tot += Fr((-1) ** (k - 1) * pw, k)
    return tot.numerator * pow(tot.denominator, -1, MOD) % MOD
X = log5(U); assert v5(X) >= 3
# a tuple (h0, h1) whose form L*h0 + h1*log(beta) is 5-adically small: h1 = 1, h0 = -(X/L) mod 5^9
y = X * pow(LTOY // 25, -1, MOD) % MOD // 25           # X / L  (L = 4 * 25; X is divisible by 125)
assert (y * LTOY - X) % (MOD // 5 ** 3) == 0
h1 = 1
h0 = (-y) % 5 ** 9
if h0 > 5 ** 9 // 2: h0 -= 5 ** 9
h0p = LTOY * h0                                         # constant term after normalisation
LAM = h0p + h1 * X                                      # the small form at the designated place (an integer mod 5^NPREC)
print("L = %d, v_5(log beta) = %d, tuple (h0, h1) = (%d, %d), v_5(L*h0 + h1*log beta) = %d, offset valuation = %d"
      % (LTOY, v5(X), h0, h1, v5(LAM % MOD), v5(OFF)))

# ---- the toy packet
CENT = [(c1, c2) for c1 in (0, 1) for c2 in (0, 1)]
JETS = [(0, 0), (1, 0), (2, 0), (0, 1)]                 # (lambda, gamma)
COLS = [(xi, al) for xi in range(4) for al in range(5) if xi + al <= 5]
ROWS = [(c, lam, gam) for c in CENT for (lam, gam) in JETS]
LOGC = [Fr(0), Fr(1), Fr(-1, 2)]                        # log(1+t) through t^2

def pmul(a, b, D=2):
    out = [Fr(0)] * (D + 1)
    for i, x in enumerate(a):
        if x:
            for j, yv in enumerate(b):
                if i + j <= D and yv: out[i + j] += x * yv
    return out

def ppow(a, e):
    r = [Fr(1), Fr(0), Fr(0)]
    for _ in range(e): r = pmul(r, a)
    return r

def tpoly(xi, power, const):
    """(1+t)^xi * (const + h1*log(1+t))^power through t^2 (rational coefficients)."""
    base = [Fr(const), h1 * LOGC[1], h1 * LOGC[2]]
    return pmul([Fr(comb(xi, j)) for j in range(3)], ppow(base, power))

def direct_entry(bval, k, lam, gam, xi, al):
    """[t^lam U^gam] (b(1+t))^xi * (-k*h0' + U + h1 log(1+t))^al  with the torus value b given as a number."""
    if gam > al: return Fr(0)
    return comb(al, gam) * Fr(bval) ** xi * tpoly(xi, al - gam, -k * h0p)[lam]

def local_matrix(emb, invert=False):
    """The matrix at the embedding emb (0: target beta, classes by c2; 1: target conj(beta), classes by c1)."""
    M = []
    for (c, lam, gam) in ROWS:
        j, mu = (c[0], c[1]) if emb == 0 else (c[1], c[0])
        bval = Fr(pow(OFF, mu, MOD) * pow(U, j, MOD))
        if invert: bval = 1 / bval
        M.append([direct_entry(bval, c[0] + c[1], lam, gam, xi, al) for (xi, al) in COLS])
    return M

LMAX = 190
def labels():
    return [(mu, de, l) for mu in (0, 1) for de in range(5) for l in range(LMAX + 1)]

def transport(emb, invert=False):
    """P (rows x labels) and R (labels x columns) of the labelled expansion at the embedding emb."""
    XP = -X if invert else X                 # logarithm of the designated local number (of 1/beta for the inverted base)
    LAMP = h0p + h1 * XP                     # the form of the tuple at that logarithm
    LAB = labels(); idx = {lab: i for i, lab in enumerate(LAB)}
    # P[row][(mu,de,l)] = [mu = class] * binom(de,gam) * (-s*LAMP)^(de-gam) * [t^lam] (s*XP + log(1+t))^l
    Prow = []
    for (c, lam, gam) in ROWS:
        j, mu = (c[0], c[1]) if emb == 0 else (c[1], c[0])
        s = j
        row = {}
        zs = [Fr(s * XP), LOGC[1], LOGC[2]]                       # y = s*XP + log(1+t)
        pw = [Fr(1), Fr(0), Fr(0)]
        tl = []
        for l in range(LMAX + 1):
            tl.append(pw[lam]); pw = pmul(pw, zs)
        for de in range(gam, 5):
            mult = comb(de, gam) * Fr(-s * LAMP) ** (de - gam)
            if mult == 0: continue
            for l in range(LMAX + 1):
                if tl[l] != 0: row[idx[(mu, de, l)]] = mult * tl[l]
        Prow.append(row)
    # R[(mu,de,l)][col] = l-th Taylor coefficient of  offset_mu^xi * exp(xi*y) * binom(al,de) * (h1*y - mu*h0')^(al-de)
    R = {}
    for (mu, de, l) in LAB:
        off = Fr(pow(OFF, mu, MOD))
        if invert: off = 1 / off
        vals = []
        for (xi, al) in COLS:
            if de > al: vals.append(Fr(0)); continue
            e = al - de
            tot = Fr(0)
            for bdeg in range(0, min(e, l) + 1):          # (h1*y - mu*h0')^e = sum_b C(e,b) (h1*y)^b (-mu*h0')^(e-b)
                cb = comb(e, bdeg) * Fr(h1) ** bdeg * Fr(-mu * h0p) ** (e - bdeg)
                a = l - bdeg
                tot += cb * Fr(xi ** a, factorial(a))
            vals.append(off ** xi * comb(al, de) * tot)
        R[idx[(mu, de, l)]] = vals
    return LAB, Prow, R

def check_embedding(emb, invert=False):
    M = local_matrix(emb, invert)
    LAB, Prow, R = transport(emb, invert)
    worst = None
    for r, row in enumerate(Prow):
        acc = [Fr(0)] * len(COLS)
        for li, pv in row.items():
            rv = R[li]
            for cidx in range(len(COLS)):
                if rv[cidx]: acc[cidx] += pv * rv[cidx]
        for cidx in range(len(COLS)):
            d = acc[cidx] - M[r][cidx]
            if d != 0:
                vv = v5(d); worst = vv if worst is None else min(worst, vv)
    minM = min(v5(x) for row in M for x in row if x != 0)
    return M, LAB, Prow, R, worst, minM

def det_frac(Mx):
    n = len(Mx); A = [row[:] for row in Mx]; det = Fr(1)
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None: return Fr(0)
        if p != k: A[k], A[p] = A[p], A[k]; det = -det
        det *= A[k][k]
        inv = 1 / A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] * inv
                A[i] = [x - f * yv for x, yv in zip(A[i], A[k])]
    return det

def assignment_bound(Prow, R, cols):
    """min over injective maps rows -> labels of sum [ v_5(P[row,label]) + min_col v_5(R[label,col]) ]  (Cauchy-Binet lower bound)."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    used = sorted({li for row in Prow for li in row})
    vR = {}
    for li in used:
        vals = [v5(R[li][c]) for c in cols if R[li][c] != 0]
        vR[li] = min(vals) if vals else None
    used = [li for li in used if vR[li] is not None]
    BIG = 10 ** 7
    cost = np.full((len(Prow), len(used)), BIG, dtype=np.int64)
    for r, row in enumerate(Prow):
        for cidx, li in enumerate(used):
            if li in row: cost[r, cidx] = v5(row[li]) + vR[li]
    ri, ci = linear_sum_assignment(cost)
    return int(cost[ri, ci].sum())

# ---- Gaussian integers for the global determinant
def gmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def gsub(a, b): return (a[0] - b[0], a[1] - b[1])
def gdiv(a, b):
    n = b[0] * b[0] + b[1] * b[1]
    re, im = a[0] * b[0] + a[1] * b[1], a[1] * b[0] - a[0] * b[1]
    assert re % n == 0 and im % n == 0
    return (re // n, im // n)
def gpow(a, e):
    r = (1, 0)
    for _ in range(e): r = gmul(r, a)
    return r
def gdet(A):
    n = len(A); A = [row[:] for row in A]; sign = 1; prev = (1, 0)
    for k in range(n - 1):
        if A[k][k] == (0, 0):
            sw = next((i for i in range(k + 1, n) if A[i][k] != (0, 0)), None)
            if sw is None: return (0, 0)
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = gdiv(gsub(gmul(A[i][j], A[k][k]), gmul(A[i][k], A[k][j])), prev)
        prev = A[k][k]
    d = A[n - 1][n - 1]
    return (sign * d[0], sign * d[1])
def gval(zz, pr):
    k = 0
    n = pr[0] * pr[0] + pr[1] * pr[1]
    while True:
        re, im = zz[0] * pr[0] + zz[1] * pr[1], zz[1] * pr[0] - zz[0] * pr[1]
        if re % n or im % n: return k
        zz = (re // n, im // n); k += 1

if __name__ == "__main__":
    ok = True
    # choose 16 of the 17 columns with a non-zero determinant at tau0
    M0 = local_matrix(0)
    cols = None
    for drop in range(len(COLS)):
        cs = [c for c in range(len(COLS)) if c != drop]
        d = det_frac([[M0[r][c] for c in cs] for r in range(16)])
        if d != 0 and v5(d) < NPREC - 60:
            cols = cs; break
    assert cols is not None
    print("rows %d, columns %d; minor without column %s" % (len(ROWS), len(COLS), COLS[drop]))
    for emb in (0, 1):
        M, LAB, Prow, R, worst, minM = check_embedding(emb)
        dv = v5(det_frac([[M[r][c] for c in cols] for r in range(16)]))
        bound = assignment_bound(Prow, R, cols)
        print("embedding tau%d: transport identity holds to 5-adic precision %s (entries have valuation >= %d); labels %d;"
              " v_5(det) = %d >= bound from distinct labels = %d" % (emb, worst, minM, len(LAB), dv, bound))
        ok &= (worst is None or worst >= NPREC - 130) and dv >= bound
        if emb == 0: dv0 = dv
        else: dv1 = dv
    # the same with the inverted base 1/(1+2i): its conjugate has valuation -1, so the offsets have 5-adic absolute value > 1
    M, LAB, Prow, R, worst, minM = check_embedding(0, invert=True)
    dvi = v5(det_frac([[M[r][c] for c in cols] for r in range(16)]))
    bound = assignment_bound(Prow, R, cols)
    print("inverted base, tau0: transport identity holds to 5-adic precision %s (entries have valuation >= %d, so the offsets are"
          " non-integral); v_5(det) = %d >= bound = %d" % (worst, minM, dvi, bound))
    ok &= (worst is None or worst >= NPREC - 450) and dvi >= bound
    # global determinant in Z[i]: rows multiplied by 2 (the only denominator is the 1/2 of log(1+t))
    beta, betab = gpow((1, 2), LTOY), gpow((1, -2), LTOY)
    G = []
    for (c, lam, gam) in ROWS:
        bc = gmul(gpow(beta, c[0]), gpow(betab, c[1]))
        row = []
        for cidx in cols:
            xi, al = COLS[cidx]
            q = Fr(0) if gam > al else comb(al, gam) * tpoly(xi, al - gam, -(c[0] + c[1]) * h0p)[lam]
            q2 = 2 * q; assert q2.denominator == 1
            bx = gpow(bc, xi)
            row.append((bx[0] * int(q2), bx[1] * int(q2)))
        G.append(row)
    Z = gdet(G)
    assert Z != (0, 0)
    vp, vq = gval(Z, (1, 2)), gval(Z, (1, -2))
    print("global Z = 2^16 * Delta in Z[i]: non-zero, %d and %d decimal digits; valuation at (1+2i): %d, at (1-2i): %d; local values: %d and %d"
          % (len(str(abs(Z[0]))), len(str(abs(Z[1]))), vp, vq, dv0, dv1))
    ok &= {vp, vq} == {dv0, dv1}
    print("ALL CHECKS PASSED" if ok else "SOMETHING FAILED")
    sys.exit(0 if ok else 1)
