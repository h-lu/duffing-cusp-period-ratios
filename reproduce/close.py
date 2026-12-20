"""Probe paths defined by distance to a numerically located homoclinic.

The secant solve matches the forward and reverse saddle shots first. Newton
iteration then solves a separate periodic orbit problem at the displaced
parameter. The two loops are solved independently. There are no saved roots.
"""
import argparse
from dataclasses import dataclass

from gmpy2 import exp, expm1, get_context, log, mpfr, sqrt

from cycles import solve_closed
from turns import REFINED, STANDARD, potential_at_turn, test_point


@dataclass(frozen=True)
class Sample:
    root: mpfr
    delta: mpfr
    period: mpfr
    multiplier: mpfr
    gap: mpfr
    error: mpfr
    observable: mpfr
    target: mpfr
    root_residual: mpfr
    cycle_residual: mpfr


def connection(e, outer, scale, scheme):
    """Secant search in u. Error tests use the requested offset as unit."""
    u0, D, _, _ = test_point(e, outer)

    def mismatch(u):
        Ep = potential_at_turn(u, e, outer, scheme)
        Em = potential_at_turn(u, -e, False, scheme)
        return (Ep-Em)/(2*D*e)

    f0 = mismatch(u0)
    u = u0+f0
    for _ in range(12):
        f = mismatch(u)
        if abs(f) < scale*mpfr("1e-19"):
            return u, abs(f/scale)
        new = u-f*(u-u0)/(f-f0)
        u0, f0, u = u, f, new
    raise ArithmeticError(f"homoclinic solve failed: e={e}, outer={outer}")


def sample(n, outer, critical, scheme):
    e = mpfr(10)**(-n)
    k, b = 1/sqrt(mpfr(204)), mpfr(5)/6
    J = 2*sqrt(mpfr(2))
    L = -log(e)
    _, D, _, Lo = test_point(e, True)
    if critical:
        delta = 2*Lo*e**3*L
        guess = 15*sqrt(e)
    else:
        gamma = sqrt(2*k)*log(mpfr(2))/b
        delta = e**2*sqrt(e)*exp(-gamma/sqrt(e))
        trial = 2500*sqrt(e)*exp(-gamma/sqrt(e))/gamma
        guess = trial if outer else sqrt(trial)

    root, check = connection(e, outer, delta, scheme)
    u = root+delta if outer else root-delta
    if abs(abs(u-root)/delta-1) > mpfr("1e-25"):
        raise ArithmeticError("precision loss when adding parameter offset")
    orbit = solve_closed(e, u, outer, guess, scheme)
    T, m = orbit.period, exp(orbit.log_multiplier)

    # Test the additive estimate at the actual contracting eigenvalue.
    d = sqrt(u)
    trace = e*(b-d/(1+d))
    contraction = (sqrt(trace**2+8*d/(1+d))-trace)/2
    H = log(e**2*sqrt(e)/delta)
    theta = H+min(H, L/2) if outer else H
    Z = (2*D*delta/(k**3*e**2))/(-expm1(-b*sqrt(e/(2*k))*theta))
    predicted = log(576/Z)
    if outer:
        predicted += log(576/(Z+2*J*sqrt(e/k)))
    error = contraction*T-predicted
    if critical:
        value, target = sqrt(2*k*e)*T-L, log(576**2*k/(8*J**2))
    else:
        value, target = m, mpfr(2)
    return Sample(root, delta, T, m, orbit.chi, error, value, target,
                  check, orbit.residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="run both resolutions")
    parser.add_argument("--case", choices=["inner", "outer", "critical", "all"],
                        default="all")
    args = parser.parse_args()
    for case in ("inner", "outer", "critical"):
        if args.case not in (case, "all"):
            continue
        critical = case == "critical"
        outer = case != "inner"
        metric = "scaled T - L" if critical else "multiplier"
        print(f"{case}   n     delta          {metric:>12}      limit"
              "     time error   root check  orbit check")
        for n in ([8, 12, 16] if critical else [3, 4, 5]):
            scheme = STANDARD
            with get_context().copy() as ctx:
                ctx.precision = scheme.bits
                row = sample(n, outer, critical, scheme)
                if args.refine:
                    ref = REFINED
                    with get_context().copy() as hi:
                        hi.precision = ref.bits
                        other = sample(n, outer, critical, ref)
                        errors = (abs(row.root-other.root)/row.delta,
                                  abs(row.period/other.period-1),
                                  abs(row.multiplier/other.multiplier-1),
                                  abs(row.gap/other.gap-1),
                                  abs(row.error-other.error))
                        if max(errors) > mpfr("1e-12"):
                            raise ArithmeticError(f"refinement disagreement {case}, n={n}: {errors}")
                print(f"{case:8s} {n:2d}  {row.delta:11.4e}   {row.observable:13.9f} "
                      f"{row.target:10.7f}   {row.error:12.4e}  {row.root_residual:11.3e}"
                      f"  {row.cycle_residual:11.3e}", flush=True)


if __name__ == "__main__":
    main()
