"""Enclose residue-class theta series at a certified zero of the level-23 form."""

from math import isqrt

from flint import acb, arb, ctx


def representations(a, b, c, limit):
    """Yield the nonzero vectors of a*x^2+b*x*y+c*y^2 <= limit (D=-23)."""
    ymax = isqrt(4*a*limit // 23)
    for y in range(-ymax, ymax+1):
        bound = isqrt(4*a*limit - 23*y*y)
        for z in range(-bound + (b*y+bound) % (2*a), bound+1, 2*a):
            n = (z*z+23*y*y)//(4*a)
            if n:
                yield (z-b*y)//(2*a), y, n


def main():
    ctx.prec = 128
    level, limit = 23, 900
    half = arb(1)/2
    g = arb("5.115683328815117598").union(arb("5.115683328815117599"))
    s = acb(half, g)
    lam = 2*arb.pi()/(level*arb(level).sqrt())
    q = (-lam).exp()
    error = 32*q**(limit+1)/(lam*(1-q))
    uncertainty = arb(0, error.upper())
    roots = {j*j % level: j for j in range(1, 12)}
    cosines = [(2*arb.pi()*j/level).cos() for j in range(level)]
    direct = [0]*(limit+1)
    dual = []
    for a,c,sign in [(1,6,1),(2,3,-1)]:
        for _, _, n in representations(a,1,c,limit):
            direct[n] += sign
        for k,l,n in representations(c,-1,a,limit):
            if (k-2*a*l) % level == 0:
                dual.append((a,l,n,sign))
    def mellin(z,n):
        arg = acb(lam*n)
        return arg.gamma_upper(z)/arg**z
    left = {n:mellin(s,n)*direct[n]/2 for n in range(1,limit+1) if direct[n]}
    right = {n:mellin(1-s,n) for n in set(row[2] for row in dual)}
    classes = []
    for b in sorted(roots):
        value = sum((z for n,z in left.items() if n % level == b), acb(0))
        for a,l,n,sign in dual:
            phase = l*roots[4*a*b % level] % level
            value += sign*cosines[phase]*right[n]
        value += acb(uncertainty, uncertainty)
        assert abs(value) > arb("0.000001")
        classes.append(value)
        print(b, abs(value).str(10))
    sums = [acb(0)]
    for value in classes:
        sums += [z+value for z in sums]
    assert len(sums) == 2048 and sums[-1].contains(0)
    lower = min(abs(z).lower() for z in sums[1:-1])
    assert lower > arb("0.0000469059")
    print("minimum certified lower bound over proper nonempty subsets", lower.str(12))
    residue = lower/abs(s*s.gamma()*acb(lam)**(-s))
    assert residue > arb("0.00268424")
    print("minimum lower bound for the absolute Mellin residue", residue.str(12))
    chi = (sum((1 if j in roots else -1)*s.zeta(acb(arb(j)/level))
               for j in range(1,level)) / acb(level)**s)
    zeta_field = (1-acb(level)**(-s))*s.zeta()*chi
    print("absolute value of the depleted quadratic field zeta", abs(zeta_field).str(10))
    assert abs(zeta_field) > arb("1.66316")
    print("uniform tail bound", error.str(8))


if __name__ == "__main__":
    main()
