# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2) on 6 December 2026, during the audit of the paper. They were written separately from the author's companion script and import nothing from it. Comments in the first person are the auditor's.

The programs are research code and are kept as they were run. They are not part of any proof. `AUDIT.md` in the repository root says what the audit covered and what it did not.

## Running

From the repository root:

```
python3 audit/local_values.py
python3 audit/coincident_centres.py
python3 audit/params_table.py
python3 audit/gaussian_offsets.py
```

Requirements: Python 3.9 or later; only the standard library is used. The logs were produced with Python 3.13.18. The first three programs take a few seconds; `gaussian_offsets.py` took about eight and a half minutes. The checks are `assert` statements, so run the programs without `-O`; a program stops with an error if a check fails, and prints `ALL CHECKS PASSED` otherwise. All arithmetic is exact (integers and rational numbers, and exact arithmetic in quadratic fields).

## Programs

| Program | Recomputes | Sections of the paper | Log |
|---|---|---|---|
| `local_values.py` | The local values of the examples, in exact arithmetic in Q[x]/(x^2 − Ux − V) and without a modular logarithm routine shared with the companion script: φ^6 − 1 = 4φ^3 and v_2(log_2 φ) = 1, the coefficients (45370, 40332) modulo 2^16 and the distance 1/4 to Q_2; for η_0 = 1 + √2 the identity η_0^4 − 1 = 4√2 η_0^2, the coefficients (34317, 31219) and the distance 2^(−1/2); the two 11-adic branches of log φ, which are opposite, and v_11(433 log_11 φ − 1254) = 6; v_2(log_2 5) = 2. | 9, 10 | `logs/local_values.log` |
| `coincident_centres.py` | Interpolation matrices in the affine chart of arXiv:2611.30820v1, (3.2), at centres whose torus parts coincide. Case A reproduces the author's 30 by 126 matrix and its minor exactly. Case B puts three markers on one torus point and shows ranks 43, 44, 45 out of 45 at degrees 6, 7, 8, as an elementary count on the line through the centres predicts. Case C is a 3 by 3 box with full rank 135. Case D has equal first character and different torus points. Case E is a weighted packet satisfying the hypotheses of Lemma 1, with full rank 48; case E2 violates the fibre condition and loses rank by 9, as predicted. Case F repeats B with three torus coordinates. Case N lists one full point twice, as a negative control. | 5.1, 10 | `logs/coincident_centres.log` |
| `gaussian_offsets.py` | A toy version of the conjugate box of Section 6 over Q(i): base 1 + 2i, prime 5, normalization power 100, box {0, 1}^2, 16 rows and 17 columns, coefficient tuple (−394140, 1). The transport identity along the box line is exact to 5-adic precision 5^520 at both embeddings, and the 5-adic valuation of the determinant, 366, is at least the bound 61 from distinct labels. With the inverted base, whose conjugate offsets are not units, the identity holds to 5^220 and the valuation −1643 is at least the bound −2364. One global determinant in Z[i] is nonzero and has valuation 366 at both primes above 5. | 6 | `logs/gaussian_offsets.log` |
| `params_table.py` | The four rows of the table in Section 10 against every inequality the paper states for them, including A C^z < 1 (0.99976 in the tightest row). | 4, 6, 8, 10 | `logs/params_table.log` |

`logs/verify_adelic_algebraic_logs.log` is the output of the author's companion script, run for this release.
