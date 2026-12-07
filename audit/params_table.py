#!/usr/bin/env python3
# Paper 6 audit: the four rows of the table in Section 10 against the inequalities stated in Sections 4, 6 and 8 (exact rationals).
from fractions import Fraction as Fr
theta, eta, d = Fr(49, 50), Fr(1, 50000), 2
rows = [  # (label, n, z, rate, A, kappa, C, direct?)
    ("Direct, n=1", 1, 1, Fr(21, 10), Fr(1237, 1250), Fr(9897, 10000), Fr(101, 100), True),
    ("Direct, n=2", 2, 1, Fr(31, 10), Fr(1973, 2000), Fr(19731, 20000), Fr(100671, 100000), True),
    ("Conjugate rho_+=2, n=1", 1, 2, Fr(31, 10), Fr(1973, 2000), Fr(49657, 50000), Fr(10067, 10000), False),
    ("Conjugate rho_+=2, n=2", 2, 2, Fr(41, 10), Fr(24623, 25000), Fr(197979, 200000), Fr(12563, 12500), False),
]
for label, n, z, rate, A, kap, C, direct in rows:
    checks = {}
    if direct:   # Section 4: 0<theta<A<kappa<1<C, A^(n+1)<theta^n, C>A/theta, C*theta<1, kappa<min(C^-n, C*theta), N(T-theta)-d(1-theta)>0
        N = d * rate
        checks["rate exceeds n+1"] = rate > n + 1
        checks["0<theta<A<kappa<1<C"] = 0 < theta < A < kap < 1 < C
        checks["A^(n+1)<theta^n"] = A ** (n + 1) < theta ** n
        checks["C>A/theta, C*theta<1"] = C > A / theta and C * theta < 1
        checks["kappa<min(C^-n, C*theta)"] = kap < min(C ** (-n), C * theta)
        checks["g = N(A(1-eta)-theta) - d(1-theta) > 0"] = N * (A * (1 - eta) - theta) - d * (1 - theta) > 0
    else:        # Section 6: 0<theta<A<1, N(A-theta)>1-theta (with eta), A*C^(z-1)<kappa<min(C^-n, C^z*theta), C^z*theta<1, C>1
        N = rate
        checks["rate exceeds n+z"] = rate > n + z
        checks["0<theta<A<1<C"] = 0 < theta < A < 1 < C
        checks["N(A(1-eta)-theta) > 1-theta"] = N * (A * (1 - eta) - theta) > 1 - theta
        checks["A*C^(z-1)<kappa"] = A * C ** (z - 1) < kap
        checks["kappa<min(C^-n, C^z*theta)"] = kap < min(C ** (-n), C ** z * theta)
        checks["C^z*theta<1"] = C ** z * theta < 1
    checks["Section 8: A*C^z < 1"] = A * C ** z < 1
    checks["solvability: A^(n+z) < theta^(n+z-1)"] = A ** (n + z) < theta ** (n + z - 1)
    bad = [k for k, v in checks.items() if not v]
    print("%-24s A=%s kappa=%s C=%s : %d checks, %s" % (label, A, kap, C, len(checks), "all hold" if not bad else "FAIL " + str(bad)))
    print("     A*C^z = %.9f, kappa/(A*C^(z-1)) = %.9f, C^n*kappa = %.9f, C^z*theta = %.9f" % (
        float(A * C ** z), float(kap / (A * C ** (z - 1))), float(C ** n * kap), float(C ** z * theta)))
    assert not bad
print("ALL CHECKS PASSED")
