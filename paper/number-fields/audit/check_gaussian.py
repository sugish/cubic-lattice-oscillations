"""Recompute the seven signs for Q(i) in Lamoureux, Table 1.1, p. 12.

Run with python-flint 0.9.0. No source data files are needed. This is a
finite illustration of Corollary 5.3, independent of the analytic proof.
"""
from math import isqrt
from flint import arb, ctx


def norm_data(limit):
    # One prime of norm 2, two of norm p for p = 1 mod 4, one of
    # norm p^2 for p = 3 mod 4. Generate each prime-ideal power.
    prime = bytearray([1]) * (limit+1)
    prime[0:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    for p in range(2,limit+1):
        if not prime[p]:
            continue
        norm = p*p if p%4 == 3 else p
        if norm > limit:
            continue
        w = arb(norm).log() * (2 if p%4 == 1 else 1)
        a = norm
        while a <= limit:
            yield a,w
            a *= norm


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    ctx.prec = 160
    # zeta_K(s) = zeta(s) beta(s). The completed beta function is
    # (4/pi)^((s+1)/2) Gamma((s+1)/2) beta(s), invariant under s -> 1-s.
    # At 0 use beta(s) = 4^(-s) (Hurwitz(s,1/4) - Hurwitz(s,3/4))
    # and Hurwitz'(0,a) = log Gamma(a) - log(2 pi)/2.
    C = 1 + arb.const_euler() + (2*arb.pi()).log() - 2*(
        (arb(1)/4).gamma()/(arb(3)/4).gamma()).log()
    print(f"Q(i), A = 1 + beta'(1)/beta(1) = {C.str(31)}")
    data=list(norm_data(700000))
    expected=[1,1,1,1,-1,1,-1]
    for j,sign in enumerate(expected,1):
        n = 100000*j
        total = sum(w*(n//a) for a,w in data if a<=n)
        E = total - n*arb(n).log() + C*n
        assert sign*E>0
        # The coefficient displayed to eight decimals in the comparison.
        rounded = total - n*arb(n).log() + arb("1.24560959")*n
        print(f"n={n}, exact-center E={E.str(17)}, using 1.24560959 gives {rounded.str(11)}")


if __name__ == "__main__":
    main()
