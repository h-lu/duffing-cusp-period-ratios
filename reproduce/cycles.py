"""Find closed orbits on two polynomial arcs by time-domain shooting.

Run from the command line. The integrator, constants and section convention
are shared with turns.py. No value of the period or multiplier is imposed.
"""
import argparse
from dataclasses import dataclass

from gmpy2 import const_pi, exp, get_context, log, mpfr, sqrt

from turns import REFINED, STANDARD, branch, shoot, test_point


@dataclass(frozen=True)
class ClosedOrbit:
    chi: mpfr
    period: mpfr
    log_multiplier: mpfr
    residual: mpfr
    steps: int


def solve_closed(e, u, outer, chi, scheme):
    """Match the two far turns, starting with a positive trial coordinate."""
    d = sqrt(u)
    s = d/(1+d)
    for steps in range(1, 26):
        # Shared initial data. Derivative refers to the starting energy.
        if outer:
            z, v = s, -sqrt(2*d**3*chi)
            derivative = d**3
        else:
            z, v = s+d*chi, mpfr(0)
            derivative = -d*(1-z)*(z**2-u*(1-z)**2)
        Ep, Tp, Ip = shoot(u, e, z, v, scheme)
        Em, Tm, Im = shoot(u, -e, z, -v, scheme)
        # On either starting section and at the terminal turn the energy
        # coordinate cancels the two section factors in Liouville's formula.
        slope = (exp(e*Ip)-exp(-e*Im))*derivative
        correction = (Ep-Em)/slope
        if abs(correction/chi) < mpfr("1e-17"):
            break
        chi = max(chi/2, chi-correction)
    else:
        raise ArithmeticError(f"cycle did not converge: e={e}, outer={outer}")
    T = Tp+Tm
    log_multiplier = e*(Ip+Im)
    kinetic_scale = chi if outer else chi**2
    residual = abs(Ep-Em)/(d**3*kinetic_scale)
    if residual >= mpfr("1e-17") or log_multiplier <= 0:
        raise ArithmeticError("inaccurate closure or nonpositive logarithmic multiplier")
    return ClosedOrbit(chi, T, log_multiplier, residual, steps)


def orbit(n, outer, scheme):
    e = mpfr(10)**(-n)
    L = -log(e)
    k = 1/sqrt(mpfr(204))
    b, two = mpfr(5)/6, sqrt(mpfr(2))
    u, D, _, Li = test_point(e, outer)
    c = 2*two*k*k*sqrt(k)/D
    if outer:
        # A polynomial arc for e=t^4 with contact exponent 11/4.
        u += c*e**2*sqrt(e)*sqrt(sqrt(e))
        chi = 12*sqrt(sqrt(e))/L
    else:
        # u=e^2 Pi(sqrt(e)). This is polynomial for e=t^2.
        chi = 6*sqrt(e)*sqrt(sqrt(e))
    sol = solve_closed(e, u, outer, chi, scheme)
    T, chi = sol.period, sol.chi
    d = sqrt(u)
    s = d/(1+d)
    scaled = sqrt(2*k*e)*T
    if outer:
        target = 2*log(576*b*k*k*sqrt(k)/(4*two*D*c))
        offset = scaled-L/2-2*log(L)
    else:
        target = log(432*b*k*k*sqrt(k)/(two*D*Li))
        offset = scaled-3*L/2
    # Shoot backwards from the saddle and the cycle to exactly the same q.
    # These two section energies give x_* from the manuscript directly.
    q = mpfr(1)/16
    zc, vc = branch(d, -e, mpfr(scheme.seed), scheme.order)
    hc = shoot(u, -e, zc, vc, scheme, section=q)[0]
    z0, v0 = (s, sqrt(2*d**3*chi)) if outer else (s+d*chi, mpfr(0))
    h = shoot(u, -e, z0, v0, scheme, section=q)[0]
    local_gap = ((h-hc) if outer else (hc-h))/d**3
    if local_gap <= 0:
        raise ArithmeticError("section point on the wrong side of the saddle")
    nu = e/sqrt(d)
    trace = nu*(b-s)
    lam = (trace + sqrt(trace**2+8/(1+d)))/2
    rho = 1-trace/lam
    time_error = lam*sqrt(d)*T-log(576/local_gap)
    if outer:
        time_error -= log(576/(4*two*nu+local_gap**rho))
    centered = (sol.log_multiplier/e-(b-s)*T+2*two*const_pi())/sqrt(d)
    coefficient = (12 if outer else 6)*two
    return (scaled/L, offset, target, sol.log_multiplier/(e*T), time_error,
            centered, coefficient, sol.residual, sol.steps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", type=int, nargs="+", default=[8, 12, 16])
    parser.add_argument("--refine", action="store_true", help="repeat with smaller steps")
    args = parser.parse_args()
    if not all(8 <= n <= 16 for n in args.powers):
        parser.error("use exponents from 8 to 16")
    for outer in (False, True):
        print("outer" if outer else "inner")
        print("   n     normalized T         offset   offset limit   log(m)/(eT)"
              "     time error     centered       target      residual  it")
        for n in sorted(set(args.powers)):
            scheme = STANDARD
            with get_context().copy() as ctx:
                ctx.precision = scheme.bits
                row = orbit(n, outer, scheme)
                if args.refine:
                    ref = REFINED
                    with get_context().copy() as hi:
                        hi.precision = ref.bits
                        more = orbit(n, outer, ref)
                        if max(abs(row[i]-more[i]) for i in (0, 1, 3, 4, 5)) > mpfr("1e-12"):
                            raise ArithmeticError(f"refinement disagreement n={n}")
                R, offset, target, mrate, time_error, center, coeff, residual, steps = row
                print(f"{n:4d} {R:16.10f} {offset:14.9f} {target:14.9f} "
                      f"{mrate:13.9f} {time_error:14.4e} {center:12.7f} {coeff:12.7f}"
                      f" {residual:13.3e} {steps:3d}", flush=True)


if __name__ == "__main__":
    main()

