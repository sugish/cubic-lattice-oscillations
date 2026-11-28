"""Exact CM and Taylor-jet checks in Z[a], where a^3 = a+1. Stdlib only."""
from argparse import ArgumentParser
from itertools import combinations
from math import comb, factorial, gcd, log, prod

U = (0, 1, 0)
ONE = (1, 0, 0)
ZERO = (0, 0, 0)
H = (12771880859375, -5151296875, 3491750, 1)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def multiply(x, y, modulus=0):
    coeff = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coeff[i + j] += a * b
    for i in (4, 3):
        coeff[i - 2] += coeff[i]
        coeff[i - 3] += coeff[i]
    return tuple(a % modulus if modulus else a for a in coeff[:3])


def power(x, n, modulus=0):
    result = ONE
    while n:
        if n % 2:
            result = multiply(result, x, modulus)
        x = multiply(x, x, modulus)
        n //= 2
    return result


def evaluate(coeff, x, modulus=0):
    result = ZERO
    for c in reversed(coeff):
        result = add(multiply(result, x, modulus), scale(c, ONE))
    return tuple(v % modulus if modulus else v for v in result)


def norm_matrix(x):
    # Columns are the products by 1, a, a^2.
    cols = [multiply(x, b) for b in (ONE, U, (0, 0, 1))]
    return list(zip(*cols))


def determinant(a):
    return sum(a[0][i] * (a[1][(i+1)%3]*a[2][(i+2)%3]
                           - a[1][(i+2)%3]*a[2][(i+1)%3]) for i in range(3))


def vp(n, p):
    assert n
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def smith_valuations(x, p):
    a = norm_matrix(x)
    d1 = gcd(*(gcd(*row) for row in a))
    d2 = gcd(*(a[i][k]*a[j][l] - a[i][l]*a[j][k]
               for i,j in combinations(range(3), 2)
               for k,l in combinations(range(3), 2)))
    d3 = abs(determinant(a))
    return [vp(d1, p), vp(d2 // d1, p), vp(d3 // d2, p)]


def polynomial_at_integer(coeff, x, p):
    return sum(c * pow(x,k,p) for k,c in enumerate(coeff)) % p


def jet(n):
    result = ONE
    for k in range(n):
        result = multiply(result, (-k, 1, 0))
    return result


def lattice_index(x, modulus):
    """Index of modulus*R + x*R from the 3-by-3 minors of its six columns."""
    scalar_cols = [(modulus,0,0), (0,modulus,0), (0,0,modulus)]
    cols = scalar_cols + list(zip(*norm_matrix(x)))
    return gcd(*(determinant(list(zip(*choice))) for choice in combinations(cols,3)))


def primes(limit):
    flags = [True] * (limit + 1)
    for p in range(2, limit + 1):
        if flags[p]:
            yield p
            for k in range(p*p, limit+1, p):
                flags[k] = False


def eta_product(limit):
    # Euler's pentagonal number expansion for eta(z) eta(23z).
    sparse = [(0,1)]
    k = 1
    while k*(3*k-1)//2 < limit:
        for n in (k*(3*k-1)//2, k*(3*k+1)//2):
            if n < limit:
                sparse.append((n, (-1)**k))
        k += 1
    a = [0]*(limit+1)
    for i, ci in sparse:
        for j, cj in sparse:
            n = 1+i+23*j
            if n <= limit:
                a[n] += ci*cj
    return a


def hasse(j, p):
    """[X^{p-1}](X^3+A*X+B)^{(p-1)/2} for j parametrization."""
    d = add(scale(1728, ONE), scale(-1, j))
    a = scale(3, multiply(j, d, p))
    b = scale(2, multiply(j, multiply(d,d,p), p))
    m = (p-1)//2
    result = ZERO
    for i in range(m+1):
        e = p-1-3*i
        k = m-i-e
        if e >= 0 and k >= 0:
            term = multiply(power(a,e,p), power(b,k,p), p)
            result = add(result, scale(comb(m,i)*comb(m-i,e), term))
    return tuple(c % p for c in result)


def inverse_in_residue_algebra(x, p):
    # Cramer's rule for the multiplication-by-x matrix with target 1.
    columns = list(zip(*norm_matrix(x)))
    invdet = pow(determinant(columns) % p, -1, p)
    out = []
    for k in range(3):
        replace = columns[:]
        replace[k] = ONE
        out.append((determinant(replace) * invdet) % p)
    return tuple(out)


def lifted_frobenius(p, digits):
    x = power(U,p,p)
    deriv = evaluate((-1,0,3), x, p)
    inv = inverse_in_residue_algebra(deriv, p)
    assert multiply(inv, deriv, p) == ONE
    precision = p
    for _ in range(1, digits):
        error = evaluate((-1,-1,0,1), x)
        assert all(v % precision == 0 for v in error)
        error_digit = tuple(v//precision for v in error)
        correction = multiply(error_digit, inv, p)
        x = tuple((v-precision*w) % (precision*p) for v,w in zip(x,correction))
        precision *= p
    assert evaluate((-1,-1,0,1), x, precision) == ZERO
    return x


def trace_zero_matrix(p):
    m = p**3
    frob_u = lifted_frobenius(p,3)
    frob_basis = (frob_u, add(scale(-2, ONE),scale(3,power(frob_u,2,m))))
    cols = []
    for v in frob_basis:
        assert (3*v[0]+2*v[2]) % m == 0
        cols.append((v[1] % m, v[2]*pow(3,-1,m) % m))
    matrix = [list(row) for row in zip(*cols)]
    trace = (matrix[0][0]+matrix[1][1]) % m
    det = (matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]) % m
    assert det == 1
    if p == 13:
        assert trace == m-1  # Cayley-Hamilton: I+sigma+sigma^2 vanishes.
    if p == 59:
        assert matrix == [[1,0], [0,1]] and trace == 2
    return matrix, trace, det


def main():
    parser = ArgumentParser()
    parser.add_argument('--limit', type=int, default=251)
    limit = parser.parse_args().limit
    assert limit >= 59
    j = scale(-125, multiply(power(U,12), multiply(power((-1,2,0),3),power((2,3,0),3))))
    assert evaluate(H, j) == ZERO
    # The absolute index of the power order generated by j in Z[a].
    powers = [ONE, j, multiply(j,j)]
    index = abs(determinant(list(zip(*powers))))
    print("j in 1,a,a^2 =", j, "; index [Z[a]:Z[j]] =", index)
    print("p | roots of Weber polynomial | roots of Hilbert polynomial | j^p-j | Hasse | norm(Hasse) mod p")
    for p in (13, 59):
        roots = [r for r in range(p) if (r**3-r-1) % p == 0]
        j_roots = [r for r in range(p) if polynomial_at_integer(H,r,p) == 0]
        assert sorted(polynomial_at_integer(j,r,p) for r in roots) == j_roots
        frob = tuple((v-w) % p for v,w in zip(power(j,p,p), j))
        h = hasse(j,p)
        assert determinant(norm_matrix(h)) % p
        assert index % p and all(r not in (0,1728%p) for r in j_roots)
        print(p, roots, j_roots, frob, h, determinant(norm_matrix(h)) % p, sep=" | ")
    print("p | arithmetic Frobenius matrix on trace-zero basis (a,3a^2-2) mod p^3 | trace mod p^3 | determinant mod p^3")
    for p in (13,59):
        matrix, tr, det = trace_zero_matrix(p)
        print(p, matrix, tr, det, sep=" | ")
        local_det = ((p+1)**2-(p+1)*tr+det) % (p**3)
        assert local_det == {13: 211, 59: 3481}[p]
    print("p | N | v_p(N!) | Smith exponents of descending jet")
    for p in (13, 59):
        for n in (p, 2*p, p*p):
            print(p, n, vp(factorial(n),p), smith_valuations(jet(n),p), sep=" | ")
    n = 118
    jet_n = jet(n)
    eta = eta_product(limit)
    tested = 0
    for p in primes(limit):
        if p == 23:
            continue
        r = sum((k**3-k-1) % p == 0 for k in range(p))
        assert eta[p] == r-1
        if p > 3:
            chi = 1 if pow(-23,(p-1)//2,p) == 1 else -1
            tau = r-1
            local_det = (p+1)**2-tau*(p+1)+chi
            e = vp(local_det,p)
            b = vp(p+1-chi,p)
            assert 2*tau == 3*e+b-3
            assert chi+2*tau == 3*e+3*b-4
        e = sorted(smith_valuations(jet_n,p))
        assert e[:3-r] == [0]*(3-r)
        assert all(v >= vp(factorial(n),p) for v in e[3-r:])
        tested += 1
    print(f"Universal N={n} test passed at {tested} unramified primes <= {limit}.")
    print(f"eta(z) eta(23z) coefficients independently match the Frobenius trace at all {tested} primes.")
    principal = [p for p in primes(limit) if p != 23 and
                 sum((k**3-k-1) % p == 0 for k in range(p)) == 3]
    crt_modulus = prod(principal)
    print(f"CRT obstruction up to {limit}: {len(principal)} completely split primes; "
          f"log(product)={log(crt_modulus):.6f}; product={crt_modulus}")
    print("N | log(abs(norm jet)) | log(guaranteed divisor) | difference")
    for n in (60, 118, 500, 1000):
        norm = abs(prod(k**3-k-1 for k in range(n)))
        arch_scale = factorial(n-1)**3
        assert arch_scale <= 4*norm and norm <= arch_scale
        assert norm == abs(determinant(norm_matrix(jet(n))))
        guaranteed = 1
        nfactorial = factorial(n)
        for p in primes(n):
            if p != 23:
                r = sum((k**3-k-1) % p == 0 for k in range(p))
                guaranteed *= p**(r*vp(nfactorial,p))
        modulus = nfactorial // (23**vp(nfactorial,23))
        assert lattice_index(jet(n), modulus) == guaranteed
        assert norm % guaranteed == 0
        print(n, f"{log(norm):.6f}", f"{log(guaranteed):.6f}",
              f"{log(norm//guaranteed):.6f}", sep=" | ")


if __name__ == "__main__":
    main()
