#!/usr/bin/env python3
"""Exact local and determinant checks for Paper 6 (Python 3.9+, SymPy).

Run normally, without the -O switch. The parameter test proves finite inequalities
for explicit numbers in compressed power notation. It does not numerically test
existence of good approximants, interpolation surjectivity, or irrationality
exponents. The source of each group of numerical inequalities is named below.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, lcm, factorial

import sympy as sp


def ceil(x):
    return -(-x.numerator // x.denominator)


def power_gain(base, exponent):
    """Return g such that base**exponent >= 2**g, by Bernoulli, with no huge powers."""
    assert base > 1 and exponent >= 1
    block = ceil(1/(base-1))
    assert 1 + block*(base-1) >= 2
    return exponent//block


def parameter_case(n, degree, rho, A, B, C, effective_rate, z=1):
    """LJZ Cor.4 for n=1; Chudnovsky Defs.3.1-3.2 for n=2; §8 balance.

    The weighted sum of local rates used here is degree*effective_rate. rho
    labels the example. z=1 tests the direct norm schedule; z=2 tests
    the augmented centre schedule with one extra label, (13.1)-(13.3) of
    arXiv:2611.39117v1 and bounded torus fibre multiplicity where required.
    """
    assert n in (1, 2) and degree == 2 and z in (1,2)
    theta, eta = F(49, 50), F(1, 50000)
    t = 10**9
    m = n*t
    k = n-1
    sigma = F(1, 100*(m+k+4))
    gap = effective_rate*(A*(1-eta)-theta) - (1-theta)
    epsilon0 = min(gap/2, F(1, 2))
    F0 = 2**40
    assert 0 < theta < A < B < 1 < C and A**(n+z) < theta**(n+z-1)
    assert A*C**(z-1) < B < C**z*theta < 1 and C**n*B < 1
    assert 0 < eta < 1 and epsilon0 > F(1, 2**18)
    assert F0 > 2/theta and effective_rate*degree/F0 < epsilon0/16
    # Q=floor(C**m), K=Q**z, omega=B**(-t), v=2*(C**z*theta/B)**t.
    # Thus K*(omega/v)**n*theta**m <= 2**(-n).
    # For n==1 this is a valid Cor.4 schedule even without replacing C**m by K in v.
    assert power_gain(C, m) >= 1   # C**m/2 <= Q <= C**m
    assert F(1, 2**n) <= F(1, 2)
    assert (m+n)*3*sigma < F(1, 4)
    # By binomial expansion, (1+3 sigma)**(m+n) <= 1/(1-3(m+n)sigma) < 2.
    assert 1/(1-(m+n)*3*sigma) < 2 and (1+sigma)*theta < 1
    assert power_gain(1/theta, m-1) >= 2
    if n == 1 and z == 2:
        # For phi there are repeated torus centres with distinct integer tags.
        # Max fibre size Q. LJZ Thm.2 additionally needs Q*theta**m<1.
        assert power_gain(1/(C*theta),m)>=2
    if n == 2:
        # Secondary volume (omega/v)*theta**(m-1)=theta**(t-1)/(2*C**(z*t)).
        assert m==2*t and C>1 and 0 < theta**1 < 1
        scale_power = power_gain(1/(C**z*theta), t)
        assert scale_power > 200 and 2**199 > 4*(m+3)/sigma
    # Quantitative version of §8.4, valid simultaneously for b0,b1,kappa,Gamma0 <= 2**64.
    needed = 256
    assert power_gain(C**z*theta/B, t) > needed
    assert power_gain(1/(C**n*B), t) > needed
    assert power_gain(B/(A*C**(z-1)), t) > needed
    # Auxiliary low-block label bound, including a second copy at z=2.
    # Clearing a polynomial factor is harmless since A*C**z < 1.
    assert power_gain(1/(A*C**z), m) > needed
    assert F(2**n*(m+n)**n,2**needed) < eta
    bound = 2**64
    error = F(bound*(m+1), 2**needed) + F(bound, 2**needed)
    assert error < epsilon0/16
    # Collision takes the n-th root after dividing by c_N*Q**(z-1).
    # K >= C**(mz)/2**z, Q <= C**m, c_N <= 2**64. The lower bound is
    # eta**2*(B/(A*C**(z-1)))**t / (8*2**64*(m+n)).
    collision_lower = eta**2 * 2**needed / (8*bound*(m+n))
    assert collision_lower > bound
    # Explicit successive example weights, specified without materializing them:
    # w_i=(2**width)**(3**i), i=0,...,m-1, or take each successive w_i larger
    # than 2**width times the product of ALL previous actual weights.
    # For the largest differing additive index i, higher common indices
    # contribute factors theta. Lower denominator weights cost at most all
    # earlier w_j, theta**(-m), and v**n. Source weights are >=1.
    ell = m+n+1
    width = 1024*(ell+4)
    assert ell < 2**32 and 1 + ell/sigma < 2**72
    # log2(2 ell**ell (1+ell/sigma)**ell) < 1+104*ell.
    # This bounds the chain constant in §4.2 and LJZ §2's C_*.
    # C*theta/B < 2 gives log2(v**n) < n*(t+1); theta > 1/2.
    assert C**z*theta/B < 2 and theta > F(1,2)
    assert width > 1 + 104*ell + n*(t+1) + m
    # The first weight dominates an error of size 2**64*(m+1) / w_min;
    # higher w_i/(product previous w_j) >= 2**width because
    # 3**i - (3**i-1)/2 >= 1 for every i >= 0.
    assert width > needed and F(bound*(m+1), 2**needed) < epsilon0/16
    print("n={}, d={}, rho={}, grid rank z={}: rate {}, theta={}, A={}, B={}, C={}, eta={}, "
          "m={}, gap={}; volume, separation, height, labelled collision pass."
          .format(n,degree,rho,z,effective_rate,theta,A,B,C,eta,m,gap))


def ordp(n, p):
    assert n != 0
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


class Quadratic:
    """Arithmetic with pairs (a,b) in Z[x]/(x^2-U*x-V), optionally mod p^N."""
    def __init__(self, U, V):
        self.U, self.V = U, V

    def mul(self, x, y, modulus):
        a,b = x
        c,d = y
        return ((a*c+self.V*b*d) % modulus,
                (a*d+b*c+self.U*b*d) % modulus)

    def power(self, x, n, modulus):
        result = (1,0)
        while n:
            if n & 1:
                result = self.mul(result,x,modulus)
            x = self.mul(x,x,modulus)
            n //= 2
        return result


def common_power(prime_data):
    exponents=[]
    for p,e,f in prime_data:
        # A principal unit with ideal order b has p-th power of order >= min(p*b,b+e).
        b, t = 1, 0
        while b < 3*e:
            b = min(p*b, b+e)
            t += 1
        exponents.append((p**f-1)*p**t)
    return 2*lcm(*exponents)


def local_log(ring, unit, p, precision, L):
    """Coefficients of log(unit) mod p^precision after deep powering, exact tails.

    In an integral quadratic basis, coefficient congruences mod p^N mean p^N O.
    Scalar units (u,0) also handle one Hensel branch of a split prime.
    """
    loss=ordp(L,p)
    deep_precision=precision+loss
    stop=(deep_precision+1)//2
    guard=0
    while p**(guard+1) <= stop:
        guard += 1
    modulus=p**(deep_precision+guard)
    y=ring.power(unit,L,modulus)
    delta=((y[0]-1)%modulus,y[1])
    assert all(z%p**3==0 for z in delta)
    acc=[0,0]
    power=(1,0)
    for j in range(1,stop+1):
        power=ring.mul(power,delta,modulus)
        strip=p**ordp(j,p)
        assert all(z%strip==0 for z in power)
        inv=pow(j//strip,-1,p**deep_precision)
        for ix in range(2):
            acc[ix]=(acc[ix]+(-1)**(j-1)*(power[ix]//strip)*inv)%p**deep_precision
    # For j>stop, 3j-ordp(j)>=2j>=deep_precision, including p=2.
    assert 2*(stop+1)>=deep_precision
    strip=p**loss
    assert all(z%strip==0 for z in acc)
    inv=pow(L//strip,-1,p**precision)
    return tuple(((z//strip)*inv)%p**precision for z in acc)


def lift_phi(root, p, precision):
    """Hensel lift of x^2-x-1. Each update doubles the p-adic precision."""
    assert (root**2-root-1)%p==0 and gcd(2*root-1,p)==1
    k=1
    while k<precision:
        k=min(2*k,precision)
        modulus=p**k
        root=(root-(root**2-root-1)*pow(2*root-1,-1,modulus))%modulus
        assert (root**2-root-1)%modulus==0
    return root


def local_examples():
    L=common_power(((11,1,1),(2,1,2),(2,2,1)))
    assert L==29040
    phi=Quadratic(1,1)
    precision=16
    roots=[lift_phi(root,11,precision+10) for root in (8,4)]
    logs=[local_log(phi,(root,0),11,precision,L)[0] for root in roots]
    assert (logs[0]+logs[1])%11**precision==0 and ordp(logs[0],11)==1
    # An explicit small integer witness, found once and verified modulo 11^16.
    # Construct by balancing the signed residue and denominator then retain the
    # shortest witness with both coefficients nonzero at valuation at least 6.
    best=None
    small=11**6
    for b in range(1,3001):
        u=(b*logs[0])%small
        u=min((u,u-small),key=abs)
        if not u or gcd(u,b)!=1:
            continue
        entry=(max(abs(u),b),b,u)
        if best is None or entry<best:
            best=entry
    assert best is not None
    _,b,u=best
    witness=(b*logs[0]-u)%11**precision
    exact_valuation=ordp(witness,11)
    assert 6<=exact_valuation<precision
    split_translation(phi, roots[0], logs[0], L, precision)
    print("phi at 11, roots 8,4 mod 11; branch logs mod 11^{} = {}.".format(precision,logs))
    print("v_11({} log(phi) - ({})) = {} on the branch 8 mod 11.".format(b,u,exact_valuation))
    inert=local_log(phi,(0,1),2,precision,L)
    assert (2*inert[0]+inert[1])%2**precision==0 and ordp(inert[0],2)==1
    assert ordp(inert[1],2)==2  # log(phi)=c(2phi-1), v2(c)=1
    assert phi.power((0,1),6,2**20)==(5,8)
    eta=Quadratic(2,1)  # polynomial for eta=1+sqrt(2)
    ramified=local_log(eta,(0,1),2,precision,L)
    # Write log(eta)=c(eta-1). Trace zero and c odd give v_2(log eta)=1/2.
    assert (ramified[0]+ramified[1])%2**precision==0 and ramified[1]%2==1
    assert eta.power((0,1),4,2**20)==(5,12)  # 5+12 eta=17+12 sqrt(2)
    print("L={}; inert log(phi)={} in basis (1,phi), ramified log(eta)={} "
          "in basis (1,eta), mod 2^{}.".format(L,inert,ramified,precision))



def split_translation(ring, root, phi_log, L, precision):
    """Translation of an actual torus jet over Q_11, with its correct unit powers."""
    p, N, j = 11, 9, 2
    modulus = p**N
    log_two = local_log(ring,(2,0),p,precision,L)[0]
    x0 = (L*phi_log) % (p**precision)
    x1 = (L*log_two) % (p**precision)
    v = ordp(x0,p)
    assert v == 3 and precision-v >= N
    c = p**v
    slope0, slope1 = 2,5
    err = slope0*x0+slope1*x1-c
    assert err % c == 0
    delta = (err//c)*pow(x0//c,-1,modulus)%modulus
    a0,a1 = pow(root,L,modulus),pow(2,L,modulus)
    def rational_mod(x):
        u,b = F(x).as_integer_ratio()
        return u*pow(b,-1,modulus)%modulus
    for base,x in ((a0,x0),(a1,x1)):
        # ord_p((j*x)^h/h!) >= 3h-h/(p-1) >= 2h. h=N suffices.
        z = F(1)
        e = 1
        for h in range(1,N):
            z *= F(j*x,h)
            e += rational_mod(z)
        assert e % modulus == pow(base,j,modulus)
    # In polynomials below S0,S1 stand for the *truncated* formal log increments,
    # so every actual log jet agrees through the tested degrees.
    t,s = sp.symbols("t s")
    G = lambda t: t-t**2/2+t**3/3
    torus=(pow(a0,j,modulus)*(1+t))*(pow(a1,j,modulus)*(1+s))**2
    S0,S1 = sp.symbols("S0 S1")
    form=j*c+slope0*S0+slope1*S1
    adjusted=(slope0-delta)*(j*x0+S0)+slope1*(j*x1+S1)
    for gamma in (0,1,2):
        lhs=comb(3,gamma)*form**(3-gamma)
        rhs=sum(comb(a,gamma)*comb(3,a)*(delta*S0)**(a-gamma)*adjusted**(3-a)
                for a in range(gamma,4))
        # Check first in the actual local coefficients, then evaluate one
        # mixed second-order coefficient on each side after log substitution.
        diff=sp.Poly(lhs-rhs,S0,S1)
        assert all(int(z)%modulus==0 for z in diff.coeffs())
        def mixed_coefficient(poly):
            poly=sp.Poly(poly,S0,S1)
            terms=sum((int(z)%modulus)*G(t)**i*G(s)**k
                      for (i,k),z in poly.terms() if i<=1 and k<=2)
            return rational_mod(sp.expand(torus*terms).coeff(t,1).coeff(s,2))
        assert mixed_coefficient(lhs)==mixed_coefficient(rhs)
    print("Exact corrected two-log jet [t s^2 U^gamma] at split 11, gamma=0,1,2, "
          "and exponential centre identity agree mod 11^9.")

def grid_and_labels():
    """A Q=4 augmented grid and finite Cauchy--Binet expansions at split 11."""
    Q,prec,L,p=4,23,10,11
    ring=Quadratic(1,1)
    idx=list(product(range(Q),repeat=2))
    # In the basis of the multiplicative group generated by alpha=phi^2
    # and 4, the torus tuple has exponent vector (s-t,s+t). The integer
    # additive chart tag is s+t, invariant under both field embeddings.
    for sign in (1,-1):
        coordinates=[(sign*(s-t),s+t) for s,t in idx]
        assert len(set(coordinates))==Q**2
        first=[u for u,_ in coordinates]
        assert max(first.count(u) for u in set(first))==Q
        # Every nonzero rational slope p'/q' for the pair phi,2 separates
        # via the two independent multiplicative coordinates, at either embedding.
        for num,den in ((1,3),(-5,8),(7,4)):
            characters={(-num*u,den*v) for u,v in coordinates}
            assert len(characters)==Q**2
        for h0 in (-3,5):
            assert len({(u,h0*j) for u,j in coordinates})==Q**2
    modulus=p**prec
    roots=[lift_phi(r,p,prec+8) for r in (8,4)]
    logs=[local_log(ring,(r,0),p,prec,29040)[0] for r in roots]
    log2=local_log(ring,(2,0),p,prec,29040)[0]
    # The target branch is the first root; conjugate embedding of the grid
    # swaps its active axis from s to t. The positive even power removes signs.
    target=[pow(roots[0],L,modulus),pow(2,L,modulus)]
    outside=[pow(roots[1],L,modulus),pow(2,L,modulus)]
    logtarget=[L*logs[0]%modulus,L*log2%modulus]
    for flip in (False,True):
        for s,t in idx:
            j,label=(t,s) if flip else (s,t)
            direct=[pow((outside if flip else target)[i],s,modulus)*
                    pow((target if flip else outside)[i],t,modulus)%modulus for i in range(2)]
            assert direct==[pow(outside[i],label,modulus)*pow(target[i],j,modulus)%modulus for i in range(2)]
            assert s+t == j+label
        # Four rows from a Q=4 grid, for each centre write j=active, ell=frozen.
        subrows=list(product((0,1),repeat=2))
        for dim in (1,2):
            # Finite Taylor windows of the true exponential curve at the active
            # branch. Coefficients and label factors are reduced modulo 11^prec.
            slots=[(ell,d) for ell in (0,1) for d in
                   ([(0,),(1,),(2,)] if dim==1 else [(0,0),(1,0),(0,1)])]
            cols=[(i,) for i in range(4)] if dim==1 else list(product((0,1),repeat=2))
            P=sp.zeros(4,len(slots))
            R=sp.zeros(len(slots),4)
            direct=sp.zeros(4,4)
            for row,(s,t) in enumerate(subrows):
                j,ell=(t,s) if flip else (s,t)
                for col,h in enumerate(cols):
                    offset=1
                    freq=0
                    for i in range(dim):
                        offset=offset*pow(outside[i],ell*h[i],modulus)%modulus
                        freq+=h[i]*logtarget[i]
                    depth=2 if dim==1 else 1
                    direct[row,col]=offset*sum(pow(j*freq,k,modulus)*pow(factorial(k),-1,modulus)
                                                 for k in range(depth+1))%modulus
                for slot,(tag,d) in enumerate(slots):
                    elem=int(tag==ell)
                    for i,degree in enumerate(d):
                        elem=elem*pow(j*logtarget[i],degree,modulus)%modulus
                    P[row,slot]=elem
            for slot,(ell,d) in enumerate(slots):
                for col,h in enumerate(cols):
                    elem=1
                    for i in range(dim):
                        elem=elem*pow(outside[i],ell*h[i],modulus)*pow(h[i],d[i],modulus)%modulus
                        elem=elem*pow(factorial(d[i]),-1,modulus)%modulus
                    R[slot,col]=elem
            assert all(int(x)%modulus==0 for x in P*R-direct)
            terms=0
            for ids in combinations(range(len(slots)),4):
                terms+=P[:,list(ids)].det()*R[list(ids),:].det()
            det=int(direct.det())%modulus
            assert det and (terms-det)%modulus==0
            print("Q=4 grid, dim={}, conjugate={}, 4x4 truncated Taylor block: "
                  "v_11(det)={}, labelled Cauchy--Binet verified.".format(dim,flip,ordp(det,p)))


def tagged_hermite_packet():
    """Full two-jets at two affine markers with identical torus coordinates.

    Rows are ALL 30 local coefficients in (t0,t1,U0,U1) of total order <=2
    at J=0,1. Columns are ALL 126 original monomials in (Y0,Y1,X0,X1)
    of total degree <=5. Order two keeps the first nonlinear log term.
    """
    slopes=(F(1,2),F(-1,3))
    offsets=(F(1,3),F(2,5))
    torus=(F(2),F(3))
    markers=(0,1)
    for r,c in zip(slopes,offsets):
        # Character does not separate; the character-and-offset pair does.
        values=[torus[1]**r.denominator*torus[0]**(-r.numerator) for j in markers]
        assert len(set(values))==1
        assert len({(v,j*c) for j,v in zip(markers,values)})==2
    zero=(0,0,0,0)
    axes=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    second=[tuple(2*x for x in ax) for ax in axes]
    indices=lambda bound: sorted((i for i in product(range(bound+1),repeat=4) if sum(i)<=bound),
                                 key=lambda i:(sum(i),i))
    jets,columns=indices(2),indices(5)
    def mul_truncated(x,y):
        result={}
        for i,a in x.items():
            for j,b in y.items():
                u=tuple(v+w for v,w in zip(i,j))
                if sum(u)<=2:
                    result[u]=result.get(u,0)+a*b
        return result
    matrix_rows=[]
    for j in markers:
        coordinates=[{zero:torus[i],axes[i]:torus[i]} for i in range(2)]
        for i,(r,c) in enumerate(zip(slopes,offsets)):
            coordinates.append({zero:j*c,axes[2+i]:1,axes[1]:1,axes[0]:-r,
                                second[1]:F(-1,2),second[0]:r/2})
        expansions={zero:{zero:1}}
        for col in columns[1:]:
            i=next(k for k in range(4) if col[k])
            pred=tuple(v-int(k==i) for k,v in enumerate(col))
            expansions[col]=mul_truncated(expansions[pred],coordinates[i])
        assert expansions[axes[2]][second[0]]==F(1,4)
        matrix_rows.extend([[expansions[col].get(jet,0) for col in columns] for jet in jets])
    from sympy.polys.matrices import DomainMatrix
    matrix=sp.Matrix(matrix_rows)
    _,pivots=DomainMatrix.from_Matrix(matrix).rref()
    assert matrix.shape==(30,126) and len(pivots)==30
    delta=matrix[:,list(pivots)].det(method="domain-ge")
    assert delta!=0 and delta.is_Rational
    print("Two identical torus centres with different affine markers: full two-jet "
          "matrix 30x126, rank 30, original-column minor {}.".format(delta))


def algebraic_chart():
    t,s,U=sp.symbols("t s U")
    beta=(1+sp.sqrt(5))/4  # phi/2; 2*beta is integral
    other=sp.Integer(3)
    c=sp.Rational(-2,5)
    r=sp.Rational(3,5)
    # Truncated log coefficients with factorial-free denominators 1,2,3.
    G=lambda x: x-x**2/2+x**3/3
    q, Lcm, den_beta = 5,6,2
    entries=[]
    cols=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,0,1),(0,0,2),(0,1,1),(2,0,1)]
    rows=[(0,0,0,0),(1,0,0,0),(0,0,0,1),(1,1,0,0),
          (0,2,0,0),(1,0,3,0),(0,1,0,1),(1,0,1,1)]
    for j,lam1,lam2,gamma in rows:
        row=[]
        for u,v,alpha in cols:
            expression=(beta**j*(1+t))**u*(other**j*(1+s))**v*(U+j*c+G(s)-r*G(t))**alpha
            row.append(sp.expand(expression).coeff(U,gamma).coeff(t,lam1).coeff(s,lam2))
        entries.append(row)
    matrix=sp.Matrix(entries)
    # A nonzero full-rank minor of the exact submatrix selected from the packet.
    _,pivot_cols=matrix.rref()
    _,pivot_rows=matrix[:,list(pivot_cols)].T.rref()
    R=list(pivot_rows)
    C=list(pivot_cols)
    raw=matrix.extract(R,C)
    delta=sp.simplify(raw.det())
    assert delta!=0 and delta.has(sp.sqrt(5))
    # For z=a+b*sqrt(5) use (a-b)+2*b*phi, since sqrt(5)=2phi-1.
    integral=lambda z: all(x.is_Integer for x in (
        sp.simplify(sp.expand(z).coeff(sp.sqrt(5),0)-sp.expand(z).coeff(sp.sqrt(5))),
        sp.simplify(2*sp.expand(z).coeff(sp.sqrt(5)))))
    col_factors=[den_beta**cols[i][0]*(q*Lcm)**cols[i][2] for i in C]
    row_factors=[(q*Lcm)**rows[i][3] for i in R]
    Zmat=sp.diag(*(sp.Rational(1,e) for e in row_factors))*raw*sp.diag(*col_factors)
    assert all(integral(z) for z in Zmat)
    Z=sp.simplify(Zmat.det())
    assert sp.simplify(Z-delta*sp.prod(col_factors)/sp.prod(row_factors))==0 and integral(Z)
    norm=sp.simplify(Z*Z.xreplace({sp.sqrt(5):-sp.sqrt(5)}))
    assert norm.is_Integer and norm!=0
    # Integral row identity at two velocity coordinates, truncated in each log.
    # Represent beta_1^J exp(log(1+t)) exactly by beta_1^J(1+t).
    L0,L1=sp.Integer(2),sp.Integer(3)  # independent formal sample point, not alleged logs of beta
    j=2
    S0,S1=sp.symbols("S0 S1")
    h0,h1=2,5
    cot=sp.Integer(-3)
    epsilon=(h0*L0+h1*L1-cot)/L0
    ellstar=lambda z0,z1: (h0-epsilon)*z0+h1*z1
    xstar=ellstar(j*L0+S0,j*L1+S1)
    uncorrected=j*cot+h0*S0+h1*S1
    assert sp.expand(uncorrected-xstar-epsilon*S0)==0
    for gamma in range(4):
        lhs=sp.binomial(3,gamma)*uncorrected**(3-gamma)
        rhs=sum(sp.binomial(a,gamma)*(epsilon*S0)**(a-gamma)*sp.binomial(3,a)
                *xstar**(3-a) for a in range(gamma,4))
        assert sp.expand(lhs-rhs)==0
    # Since the identity is polynomial in S0,S1 it holds after S0=G(t), S1=G(s),
    # also for full logs by formal substitution; the common torus factor is harmless.
    print("Quadratic chart {}x{}: Delta={}, integral norm N(Z)={}.".format(len(R),len(C),delta,norm))


if __name__ == "__main__":
    parameter_case(1,2,1,F(98960,100000),F(98970,100000),F(101,100),F(21,10))
    parameter_case(2,2,2,F(98650,100000),F(98655,100000),F(100671,100000),F(31,10))
    parameter_case(1,2,1,F(".9865"),F(".99314"),F("1.0067"),F("3.1"),z=2)
    parameter_case(2,2,2,F(".98492"),F(".989895"),F("1.00504"),F("4.1"),z=2)
    local_examples()
    grid_and_labels()
    tagged_hermite_packet()
    algebraic_chart()
