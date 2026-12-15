"""Independent check of the two factorial-index examples. Python 3.13.

    uv run --no-project --with python-flint==0.9.0 python -B check_finite.py

No files or coefficients from the repository are used. The proof inputs are
the splitting types, the imaginary quadratic class forms and theta inversion.
The numerical inputs are exact except for Arb's outward-rounded enclosures.
"""
from flint import arb, arb_series, ctx, fmpz, fmpz_mat


def kernels(z):
    """J_s = integral from 1 to infinity of t^(s-1) exp(-zt) dt, and d/ds.

    Expand Gamma(s)/z^s - sum_{j>=0} (-z)^j/(j! (s+j)) at s=0.
    The series in the derivative is -z * 3F3(1,1,1;2,2,2;-z).
    Continue in both directions by z J_{s+1} = s J_s + exp(-z).
    """
    h = arb.const_euler() + z.log()
    d0 = h*h/2 + arb.pi()**2/12 - z*(-z).hypgeom([1]*3, [2]*3)
    j, d, e = {0: z.expint(1)}, {0: d0}, (-z).exp()
    for s in range(81):
        j[s+1], d[s+1] = (s*j[s]+e)/z, (j[s]+s*d[s])/z
    for s in range(-1, -81, -1):
        j[s] = (z*j[s+1]-e)/s
        d[s] = (z*d[s+1]-j[s])/s
    return j, d


def reps(q, a):
    """Half the nonzero representation numbers of the class form, up to 128."""
    r = [0]*129
    # Q(x,y) >= (x^2 + y^2)/2.
    for x in range(-16, 17):
        for y in range(-16, 17):
            n = a*x*x + x*y + (q+1)//(4*a)*y*y
            if 0 < n <= 128:
                r[n] += 1
    assert all(t % 2 == 0 for t in r)
    return [t//2 for t in r]


def center(q):
    # L, zeta_F (F the quadratic resolvent) have respective coefficients
    # r_1-r_2 and r_1+2r_2. Their completions share Gamma(s) u^(-s).
    u = 2*arb.pi()/arb(q).sqrt()
    first, second = reps(q, 1), reps(q, 2)
    powers2, powers3 = (2,4,8,16,32,64), (3,9,27,81)
    kernels_n = [kernels(u*n) for n in range(1,129)]

    def neglog(s, quadratic):
        # Theta inversion contributes 3/2 (1/(s-1) - 1/s) for zeta_F.
        f = df = arb(0)
        if quadratic:
            f = (arb(1)/(s-1) - arb(1)/s)*3/2
            df = (arb(1)/s**2 - arb(1)/(s-1)**2)*3/2
        for n, (j, d) in enumerate(kernels_n, 1):
            a = first[n] + (2 if quadratic else -1)*second[n]
            f += a*(j[s]+j[1-s])
            df += a*(d[s]-d[1-s])
        # Both coefficient sequences satisfy |a(n)| <= d(n) <= n.
        # For n>=129, 1<=s<=81, u>1, use log t <= t and t<=exp(t-1).
        # Either tail <= sum 2n exp(-n)/(n-81) < 12 exp(-129) < 10^-54.
        err = arb(0, "1e-54")
        assert f + err > 0
        return arb(s).digamma()-u.log()-(df+err)/(f+err)

    # For a transposition, -d log(zeta_F/zeta^2) has weight -2
    # at powers p^j with j odd, zero at even powers. Omit q.
    # For a 3-cycle, -d log(L/zeta_F) has weight -3 at powers p^j
    # where 3 does not divide j, zero otherwise. All other unramified
    # classes give zero. Dilation by 2^k,3^k (k>=1) covers each higher-
    # degree term exactly once. The q factors of L and zeta_F cancel.
    base = neglog(1, False) - arb(q).log()/(q-1)
    corr = arb(0)
    for s in powers2:
        zs = arb_series([s, 1], prec=2).zeta()
        corr += neglog(s, True) + 2*zs[1]/zs[0] + arb(q).log()/(q**s-1)
    for s in powers3:
        corr += neglog(s, False) - neglog(s, True)
    # For s>=128 each correction is at most 3 sum_{m>=2} m^(1-s)
    # <= 3*2^(1-s)*(1+2/(s-2)) < 12*2^(-s). Sum over all such s.
    corr += arb(0, arb(24)/2**128)
    return base, -corr, base+corr


def check(q, approx, stop, before, after):
    base, delta, c = center(q)
    assert abs(c-arb(approx)) < arb("7e-18")
    assert c.rad() < arb("1e-36")
    print(f"q={q}, G_*(1)={base.str(32)}, delta={delta.str(32)}, c={c.str(32)}")
    # In the basis 1,alpha,alpha^2, alpha^3 = h*(1+alpha).
    h = 1 if q == 23 else -1

    def mul_alpha(v):
        a,b,d = v
        return h*d, a+h*d, b

    # m_n is n with its q-part removed. (M_n,J_n)=prod_{k<=n}(m_k,J_k):
    # at an unramified degree-one prime over p the kth exponent is v_p(k)
    # since v_P(J_k)>=v_p(k!). All other exponents vanish.
    j = (fmpz(1), fmpz(0), fmpz(0))
    error, minimum = arb(0), None
    for n in range(1, stop+1):
        j = tuple(a-(n-1)*b for a,b in zip(mul_alpha(j), j))
        m = n
        while m % q == 0:
            m //= q
        v = [int(x % m) for x in j]
        w = mul_alpha(v)
        snf = fmpz_mat([[m,0,0], [0,m,0], [0,0,m], v, list(w), list(mul_alpha(w))]).snf()
        index = snf[0,0]*snf[1,1]*snf[2,2]
        error += (arb(index)/m).log() - c
        if n < stop:
            assert error > 0, (q,n,error)
            if minimum is None or error < minimum[0]:
                minimum = error,n
            else:
                assert error > minimum[0]
        else:
            assert error < 0, (q,n,error)
        if n >= stop-1:
            assert abs(error-arb(before if n < stop else after)) < arb("5e-7")
            print(f"  n={n}, E={error.str(25)}")
    assert minimum[1] == 1
    print(f"  min before crossing at n={minimum[1]}, E={minimum[0].str(25)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    ctx.prec = 640
    check(23, "-1.91042113365394271", 585, "2.404910", "-0.446843")
    check(31, "-1.78302610561450235", 8995, "5.072124", "-2.249274")
