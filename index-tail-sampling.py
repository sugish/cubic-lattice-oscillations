"""Bound the doubled variance tail beyond height 80000. See index-tail-sampling.md."""

from flint import arb, arb_series, ctx

from cm.check_cm import eta_product


def tail_bounds():
    ctx.prec = 130
    zeta = arb_series([arb(3)/2, 1], prec=2).zeta()
    assert -2*zeta[1]/zeta[0] < arb("3.1")
    hadamard_constant = (arb(23).sqrt()/(2*arb.pi())).log() - 2*zeta[1]/zeta[0] + arb(1)/27
    assert hadamard_constant < arb("2.8")

    sigma = arb(27)/20
    zeta = arb_series([sigma, 1], prec=2).zeta()
    primes = (2, 3, 5, 7, 11)
    coefficients = eta_product(primes[-1])
    assert [coefficients[p] for p in primes] == [-1, -1, 0, 0, 0]
    saving = sum((2-abs(coefficients[p]))*arb(p).log()/arb(p)**sigma for p in primes)
    corrected = (arb(23).sqrt()/(2*arb.pi())).log() - 2*zeta[1]/zeta[0] + 1/(12*sigma**2) - saving
    assert corrected < arb("3.1")
    corrected_mass_factor = (sigma-arb(1)/2)**2+arb(1)/4
    q = arb(17)/16
    u = arb(80000)
    elementary_total, hilbert_total, corrected_total = arb(0), arb(0), arb(0)
    for _ in range(2000):
        x = (u/(2*arb.pi())).sqrt()
        ell = x.log()
        energy = 1+ell
        derivative_energy = ell**3/12 + ell**2/4 + 4*(-2-ell/2).exp()
        span = (q-1)*u+1
        error = 2*((q.sqrt()-1)*x+1)/x.sqrt() + arb("1.5")/u.sqrt().sqrt()
        energy_factor = energy+(energy*derivative_energy).sqrt()
        log_height = (q*u+3).log()

        def contribution(time_bound, arch_constant, mass_factor):
            mass = mass_factor*(log_height+arch_constant)**2
            polynomial = (time_bound*energy_factor).sqrt()
            return 2*mass*(2*polynomial+error*span.sqrt())**2/u**2

        elementary_total += contribution(span+4*x*(1+ell), 4, arb(5)/4)
        hilbert_time = span+2*arb.pi()*x
        hilbert_total += contribution(hilbert_time, arb("2.8"), arb(5)/4)
        corrected_total += contribution(hilbert_time, arb("3.1"), corrected_mass_factor)
        u *= q
    assert u.log() > 100
    far_tail = 200 / u.sqrt().sqrt() / (1-q**(-arb(1)/4))
    assert far_tail < arb("1e-9")
    return elementary_total + far_tail, hilbert_total + far_tail, corrected_total + far_tail


if __name__ == "__main__":
    elementary, hilbert, corrected = tail_bounds()
    print("Doubled tail above 80000 (elementary mean value):", elementary)
    print("Doubled tail above 80000 (Montgomery--Vaughan):", hilbert)
    print("Doubled tail above 80000 (with five Euler coefficients):", corrected)
    assert elementary < arb("1.029665")
    assert hilbert < arb("0.737542")
    assert corrected < arb("0.596432")
