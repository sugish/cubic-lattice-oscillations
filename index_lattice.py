"""Compare the cubic lattice and the field factorial, without enumerating rational primes.

Python 3 and python-flint. All lattice indices, divisors and series coefficients
are exact integers. Logarithms and real constants use Arb enclosures.
"""

from argparse import ArgumentParser
from itertools import combinations

from flint import arb, ctx, fmpz, fmpz_mat

from cm.check_cm import ONE, determinant, eta_product, multiply, norm_matrix
from index_constant import certified_constant


def jet_product(start, stop):
    if stop - start <= 24:
        acc = tuple(fmpz(v) for v in ONE)
        for j in range(start, stop):
            a, b, c = acc
            acc = c-j*a, a+c-j*b, b-j*c
        return acc
    middle = (start + stop)//2
    return multiply(jet_product(start, middle), jet_product(middle, stop))


def lattice_index(n):
    m = fmpz.fac_ui(n)
    q, e = n, 0
    while q >= 23:
        q //= 23
        e += q
    m //= fmpz(23)**e
    jet = tuple(x % m for x in jet_product(0, n))
    cols = list(zip(*norm_matrix(jet))) + [(m,0,0), (0,m,0), (0,0,m)]
    index = m**3
    for minor in combinations(cols, 3):
        index = index.gcd(determinant(minor))
    if n <= 1000:
        basis = fmpz_mat(cols).hnf()
        assert index == basis[0,0]*basis[1,1]*basis[2,2]
    return index, m


def ideal_series(limit):
    # zeta_F^*(s)=(1-23^{-s})^2 zeta(s)L(s,tau).
    fourier = eta_product(limit)
    zeta_field = [0]*(1+limit)
    for d, value in enumerate(fourier):
        if value:
            for k in range(d, limit+1, d):
                zeta_field[k] += value
    good = zeta_field.copy()
    for d in range(1, limit//23+1):
        good[d*23] -= 2*zeta_field[d]
    for d in range(1, limit//529+1):
        good[d*529] += zeta_field[d]
    # Solve good * quotient = 1 (the coefficients of the ordinary zeta).
    quotient = [0]+[1]*limit
    for d in range(1, limit+1):
        if quotient[d]:
            for k in range(2, limit//d+1):
                quotient[d*k] -= quotient[d]*good[k]
    partial = [0]
    for value in quotient[1:]:
        partial.append(partial[-1]+value)
    assert good[1] == 1 and min(good) >= 0
    return good, partial


def field_log_factorial(n, good, partial):
    # The logarithmic increments have Dirichlet series
    # (-zeta_F^* prime) * (zeta / zeta_F^*).
    return sum((good[d]*partial[n//d])*arb(d).log() for d in range(2, n+1) if good[d])


def ideal_count_from_sublattices(n):
    """Enumerate index-n sublattices with Hermite columns stable under alpha."""
    if n % 23 == 0:
        return 0  # Every ideal of this norm has a factor over the excluded prime.
    count = 0
    for a in range(1, n+1):
        if n % a:
            continue
        for d in range(1, n//a+1):
            if n % (a*d):
                continue
            f = n//(a*d)
            for b in range(a):
                for c in range(a):
                    for e in range(d):
                        cols = ((a,0,0), (b,d,0), (c,e,f))
                        for x, y, z in cols:
                            # alpha*(x+y*alpha+z*alpha^2) has coordinates (z,x+z,y).
                            k, r = divmod(y, f)
                            j, s = divmod(x+z-e*k, d)
                            if r or s or (z-c*k-b*j) % a:
                                break
                        else:
                            count += 1
    return count


def run(indices):
    if min(indices) < 1:
        raise ValueError("N must be positive")
    ctx.prec = 144
    c, delta, _ = certified_constant()
    good, partial = ideal_series(max(indices))
    for n in range(1, min(50, max(indices))+1):
        assert good[n] == ideal_count_from_sublattices(n)
    print("N   log(index)             D_N/N              (D_N-c*N)/sqrt(N)    E_N/sqrt(N)")
    for n in indices:
        index, m = lattice_index(n)
        log_index = arb(index).log()
        centered = log_index - arb(m).log()
        root = arb(n).sqrt()
        error = delta*n - (field_log_factorial(n, good, partial) - log_index)
        assert error >= 0 and error < 24*arb(2).log()*root
        row = [log_index, centered/n, (centered-c*n)/root, error/root]
        print(n, *(value.str(13) for value in row), sep="  ")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("N", nargs="*", type=int, default=[118, 1000, 4096, 16384])
    run(parser.parse_args().N)
