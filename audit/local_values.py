#!/usr/bin/env python3
# Paper 6 audit, check (c): the 2-adic and 11-adic values of Section 9 and Section 10, by methods different from the author's script.
# Exact rational arithmetic in Q[x]/(x^2 - U x - V); no modular logarithm routine is shared with verify_adelic_algebraic_logs.py.
from fractions import Fraction as Fr

def v(p, q):
    """p-adic valuation of a nonzero rational q."""
    q = Fr(q); assert q != 0
    n, d, k = q.numerator, q.denominator, 0
    while n % p == 0: n //= p; k += 1
    while d % p == 0: d //= p; k -= 1
    return k

class Quad:
    """a + b*x with x^2 = U*x + V, a, b rational."""
    def __init__(s, U, V): s.U, s.V = U, V
    def mul(s, p, q):
        a, b = p; c, d = q
        return (a*c + s.V*b*d, a*d + b*c + s.U*b*d)
    def pw(s, p, n):
        r = (Fr(1), Fr(0))
        for _ in range(n): r = s.mul(r, p)
        return r
    def norm(s, p):
        a, b = p   # conjugate of x is U - x:  (a + b x)(a + b(U - x)) = a^2 + U a b - V b^2
        return a*a + s.U*a*b - s.V*b*b

def log_series(ring, y, e, terms):
    """(1/e) * sum_{k=1}^{terms} (-1)^(k-1) y^k / k   for y = (unit^e - 1)."""
    acc, pw = (Fr(0), Fr(0)), (Fr(1), Fr(0))
    for k in range(1, terms + 1):
        pw = ring.mul(pw, y)
        c = Fr((-1)**(k-1), k)
        acc = (acc[0] + c*pw[0], acc[1] + c*pw[1])
    return (acc[0]/e, acc[1]/e)

print("== inert 2, phi = (1+sqrt5)/2, x^2 = x + 1")
R = Quad(1, 1); phi = (Fr(0), Fr(1))
p6 = R.pw(phi, 6); p3 = R.pw(phi, 3)
assert (p6[0] - 1, p6[1]) == (4*p3[0], 4*p3[1]); print("phi^6 - 1 = 4 phi^3:", p6, p3)
y = (p6[0] - 1, p6[1])
assert v(2, R.norm(y)) == 4          # v_2(y) = v_2(N y)/2 = 2 > 1 = 1/(p-1): the series converges and log is an isometry there
N = 60                                # every omitted term k > N has valuation 2k - v_2(k) > N
a, b = log_series(R, y, 6, N)
print("log_2(phi) = a + b*phi with v_2(a) = %d, v_2(b) = %d" % (v(2, a), v(2, b)))
# log(phi) = c*sqrt5 = c*(2 phi - 1): a = -c, b = 2c, up to the truncation error (valuation > N - 3)
assert v(2, b + 2*a) >= 40
c = -a
assert v(2, c) == 1 and v(2, b) == 2 and v(2, R.norm((a, b))) == 2   # v_2(log phi) = v_2(norm)/2 = 1
print("v_2(log_2 phi) = %d ; coefficients mod 2^16 in the basis (1, phi): (%d, %d)" % (
    v(2, R.norm((a, b)))//2, a.numerator*pow(a.denominator, -1, 2**16) % 2**16, b.numerator*pow(b.denominator, -1, 2**16) % 2**16))
# distance to Q_2: maximise v_2(log phi - s) = v_2(N(a - s + b phi))/2 over s. Search all s = j/2^3 with j mod 2^16 (finer s cannot help: see below).
best = max(v(2, R.norm((a - Fr(j, 8), b)) or 1) for j in range(0, 2**13))
print("max over s of v_2(N(log phi - s)) on the grid = %d, so dist(log_2 phi, Q_2) = 2^-%d" % (best, best//2))
assert best == 4
# direct argument used in the paper: for odd s, s^2 - 5 = 4 mod 8
assert all(v(2, s*s - 5) == 2 for s in range(1, 4096, 2)) and all(v(2, s*s - 5) == 0 for s in range(0, 4096, 2))

print("== ramified 2, eta = 1 + sqrt2, x^2 = 2x + 1")
S = Quad(2, 1); eta = (Fr(0), Fr(1))
e4 = S.pw(eta, 4); e2 = S.pw(eta, 2)
sqrt2 = (Fr(-1), Fr(1))                                     # sqrt2 = eta - 1
rhs = S.mul((Fr(4), Fr(0)), S.mul(sqrt2, e2))
assert (e4[0] - 1, e4[1]) == rhs; print("eta^4 - 1 = 4 sqrt2 eta^2:", e4)
y = (e4[0] - 1, e4[1])
assert v(2, S.norm(y)) == 5          # v_2(y) = 5/2 > 1
a, b = log_series(S, y, 4, 60)
# log(eta) = c*sqrt2 = c*(eta - 1): a = -c, b = c
assert v(2, a + b) >= 40 and v(2, b) == 0 and v(2, S.norm((a, b))) == 1
print("log_2(eta) = c*sqrt2 with v_2(c) = %d, v_2(log eta) = v_2(norm)/2 = 1/2; coefficients mod 2^16 in (1, eta): (%d, %d)" % (
    v(2, b), a.numerator*pow(a.denominator, -1, 2**16) % 2**16, b.numerator*pow(b.denominator, -1, 2**16) % 2**16))
best = max(v(2, S.norm((a - Fr(j, 8), b)) or 1) for j in range(0, 2**13))
print("max over s of v_2(N(log eta - s)) on the grid = %d, so dist(log_2 eta, Q_2) = 2^-(%d/2)" % (best, best))
assert best == 1

print("== split 11, phi = 8 mod 11")
P = 11; N = 24; M = P**N
r = 8
for _ in range(8):                       # Newton for x^2 - x - 1
    r = (r - (r*r - r - 1) * pow(2*r - 1, -1, M)) % M
assert (r*r - r - 1) % M == 0 and r % 11 == 8
def log11(u):
    """log of a unit u of Z_11 as (1/10) log(u^10), series in y = u^10 - 1 (valuation >= 1), exact residues mod 11^N."""
    y = (pow(u, 10, M*P**4) - 1)
    assert y % P == 0
    tot, pw = Fr(0), 1
    for k in range(1, 60):
        pw = pw * y
        tot += Fr((-1)**(k-1) * pw, k)
    tot /= 10
    return tot.numerator * pow(tot.denominator, -1, M) % M
lphi = log11(r); lconj = log11((1 - r) % M)       # the other root is 1 - r = 4 mod 11
assert (1 - r) % 11 == 4 and (lphi + lconj) % P**20 == 0
w = (433*lphi - 1254) % M
k = 0
while w % P == 0: w //= P; k += 1
print("v_11(log_11 phi) = %d ; log on the two branches are opposite mod 11^20 ; v_11(433 log_11 phi - 1254) = %d" % (
    next(j for j in range(1, 20) if lphi % P**(j+1) != 0), k))
assert k == 6
print("branch logs mod 11^16:", lphi % P**16, lconj % P**16)
# inert sqrt5 at 2: log(sqrt5) = (1/2) log_2(5) lies in Q_2 and v_2(log_2 5) = 2
y = Fr(5) - 1
l5 = sum(Fr((-1)**(k-1)) * y**k / k for k in range(1, 80))
print("v_2(log_2 5) = %d, so log(sqrt5) = (1/2) log_2 5 is in Q_2 with valuation %d" % (v(2, l5), v(2, l5) - 1))
print("ALL CHECKS PASSED")
