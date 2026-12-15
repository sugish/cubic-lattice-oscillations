"""Lamoureux, Tables 1.1 and 1.2 (pp. 12-13): test all 28 signs.

    uv run --no-project --with python-flint==0.9.0 python -B check_four_fields.py

Keep check_finite.py alongside this script. It supplies the J kernels.
No table magnitudes are used. Replacing A_K by A_approx shifts the error
by n*(A_approx-A_K). Thus reusing a short decimal approximation can change
the numerical entries even when it preserves their signs. This finite test
does not prove asymptotic oscillation or the absence of real zeros.
"""
from math import isqrt
from flint import arb, arb_series, ctx
from check_finite import kernels


def primes(N):
    a = bytearray([1])*(N+1)
    for p in range(2, isqrt(N)+1):
        if a[p]:
            a[p*p::p] = bytes((N-p*p)//p+1)
    return [p for p in range(2, N+1) if a[p]]


def chi(D, a):
    """Quadratic characters for D = -4, 8, 40. Here chi_40 = chi_8 chi_5."""
    if a % 2 == 0:
        return 0
    if D == -4:
        return 1 if a % 4 == 1 else -1
    assert D in (8, 40)
    c = 1 if a % 8 in (1, 7) else -1
    return c if D == 8 else c * (0, 1, -1, -1, 1)[a % 5]


def degrees(D, p):
    """One residue degree per prime ideal over p, including ramification."""
    if D != -108:
        return {-1: (2,), 0: (1,), 1: (1,1)}[chi(D,p)]
    # X^3-2 and (X+2)^3-2 are Eisenstein at 2 and 3 respectively.
    if p in (2,3):
        return (1,)
    if p % 3 == 2:
        return (1,2)
    return (1,1,1) if pow(2,(p-1)//3,p) == 1 else (3,)


def quadratic_A(D):
    # zeta_K = zeta L. Deflating Hurwitz zeta removes 1/(s-1)
    # from each term, and the sum of character weights is zero.
    m = abs(D)
    s = arb_series([1,1], prec=2)
    assert sum(chi(D,a) for a in range(1,m+1)) == 0
    h = sum(chi(D,a)*s.zeta(arb(a)/m, deflate=True) for a in range(1,m+1))
    assert h[0] > 0
    return 1 - arb(m).log() + h[1]/h[0]


def cubic_A():
    # Q(cuberoot(2)) has discriminant -108. Its primitive Artin function
    # L=zeta_K/zeta has completion Gamma(s)u^(-s)L(s) of root number +1.
    # Multiply truncated Euler factors (1-X) prod_f (1-X^f)^(-1).
    N = 128
    a = [0,1] + [0]*(N-1)
    for p in primes(N):
        for k in range(N//p,0,-1):
            a[k*p] -= a[k]
        for f in degrees(-108,p):
            m = p**f
            for k in range(1,N//m+1):
                a[k*m] += a[k]
    u = 2*arb.pi()/arb(108).sqrt()
    value = deriv = arb(0)
    for n in range(1,N+1):
        if a[n]:
            j,d = kernels(u*n)
            value += a[n]*(j[1]+j[0])
            deriv += a[n]*(d[1]-d[0])
    # Each local coefficient at p^k has modulus <= k+1, so |a[n]| <= n.
    # After folding at 1, both kernels (and their first derivatives)
    # together are bounded by 4t exp(-unt) for t>=1. Since u>0.6,
    # each tail <= sum_{n>=129} 4n exp(-0.6n)/(0.6n-1) < 10^(-31).
    err = arb(0,"1e-31")
    assert value+err > 0
    return 1 + arb.const_euler() + u.log() + (deriv+err)/(value+err)


def check(label, D, signs, approx, prime_list):
    A = cubic_A() if D == -108 else quadratic_A(D)
    assert A.rad() < arb("1e-28")
    # Each prime ideal of norm m contributes log(m) sum_k floor(n/m^k).
    ns = range(100000,700001,100000)
    errors = [n*(A-arb(n).log()) for n in ns]
    for p in prime_list:
        lp = arb(p).log()
        for f in degrees(D,p):
            m = p**f
            power = m
            while power <= ns[-1]:
                term = f*lp
                for i,n in enumerate(ns):
                    if n >= power:
                        errors[i] += (n//power)*term
                power *= m
    print(f"{label}  A_K = {A.str(23)}")
    assert len(signs) == len(ns)
    for n,s,E in zip(ns, signs, errors):
        sign = 1 if s == "+" else -1
        assert sign*E > 41, (D,n,E,s)
        shift = n*(arb(approx)-A)
        assert abs(shift) < arb("0.201")
        assert sign*(E+shift) > 0
        print(f"  n={n}  sign={s}  E={E.str(15)}  shift with A={approx}: {shift.str(7)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    ctx.prec = 384
    P = primes(700000)
    check("Q(i)", -4, "++++-+-", "1.24560959", P)
    check("Q(sqrt(2))", 8, "-+-+--+", "1.632115", P)
    check("Q(sqrt(10))", 40, "-+----+", "1.058425", P)
    check("Q(cuberoot(2))", -108, "---+++-", "1.431688", P)
