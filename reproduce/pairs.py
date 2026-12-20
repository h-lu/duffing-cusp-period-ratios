"""Shoot on both sides at the same distance and solve T_outer = 2*T_inner.

All inputs to the time integration are in the original physical units.
Each calculation locates both connections before varying the common distance.
Trial values on opposite sides and all secant iterates use new periodic orbits.
"""
import argparse
from dataclasses import dataclass

from gmpy2 import get_context, log, mpfr, sqrt

from mpmath import mp
from universal import peak, solve
from close import connection
from cycles import solve_closed
from turns import STANDARD, REFINED, test_point


@dataclass(frozen=True)
class Pair:
    coordinate: mpfr
    inner: mpfr
    outer: mpfr
    difference: mpfr
    closure: mpfr


def equal_times(e, roots, scale, large, k, J, scheme):
    """Solve in a multiple of the given distance unit, from two fixed trials."""
    nu0 = sqrt(e/k)

    history = []

    def evaluate(x):
        delta = x*scale
        ui, uo = roots[0]-delta, roots[1]+delta
        if min(ui, uo) <= 0:
            raise ArithmeticError("invalid parameter on the shooting interval")
        if max(abs((roots[0]-ui)/delta-1), abs((uo-roots[1])/delta-1)) > mpfr("1e-25"):
            raise ArithmeticError("precision loss in the common distance")
        if large:
            ci, co = mpfr(4), mpfr(18)
        else:
            ci, co = sqrt(4*J*nu0*x/3), 2*J*nu0*x/3
        if len(history) >= 2:
            # Extrapolate starting coordinates only. The new orbits still have
            # to pass the Newton and residual tests in solve_closed.
            xa, ia, oa = history[-2]
            xb, ib, ob = history[-1]
            factor = (x-xb)/(xb-xa)
            pi, po = ib+factor*(ib-ia), ob+factor*(ob-oa)
            if min(pi, po) > 0:
                ci, co = pi, po
        inner = solve_closed(e, ui, False, ci, scheme)
        outer = solve_closed(e, uo, True, co, scheme)
        history.append((x, inner.chi, outer.chi))
        it = sqrt(2*k*e)*inner.period
        ot = sqrt(2*k*e)*outer.period
        return Pair(x, it, ot, ot-2*it, max(inner.residual, outer.residual))

    x0, x1 = (16, 19) if large else (1, 2)
    left, right = evaluate(mpfr(x0)), evaluate(mpfr(x1))
    sign = -1 if large else 1
    if not (sign*left.difference < 0 < sign*right.difference):
        raise ArithmeticError(f"initial sign test failed: {left}, {right}")
    a, b = left, right
    worst = max(a.closure, b.closure)
    for count in range(1, 16):
        slope = (b.difference-a.difference)/(b.coordinate-a.coordinate)
        step = b.difference/slope
        if abs(step) < mpfr("1e-12") and abs(b.difference) < mpfr("1e-14"):
            return (left, right, b, worst, count+1)
        x = b.coordinate-step
        if not x0 < x < x1:
            raise ArithmeticError(f"secant left initial interval: {x}")
        a, b = b, evaluate(x)
        worst = max(worst, b.closure)
    raise ArithmeticError("secant failed to meet both tolerances")


def small_prediction(K, J):
    """Solve the analytic system with t=1/K by eliminating the inner coordinate."""
    w0 = 4*J/3
    first = 1+(log(576/w0)+1+mpfr("2.5")*log(mpfr(4)/3))/K
    y = w0/2
    for _ in range(12):
        z = sqrt(y*(2*J+y))
        c = log(576/z)
        bi = z*(1+c)
        bo = y*(2+2*c)-2*J*log(1+y/(2*J))
        residual = z-2*y+(bi-bo)/K
        # At these two coordinates the outer bounded time equals 2*c.
        slope = ((y+J)/z-2)*(1+c/K)
        y -= residual/slope
    if abs(residual) > mpfr("1e-50"):
        raise ArithmeticError("small-distance inverse did not converge")
    return first, (z+bi/K)/w0


def limit_values():
    """Convert the independently evaluated special-function limits once."""
    small = peak(60)
    large = solve(60)
    return tuple(mpfr(mp.nstr(x, 52)) for x in
                 (small[2], small[3], small[4], large[2], large[4], small[6]))


def peak_test(e, roots, base, unit, ratio_point, scheme):
    """Check the fixed limiting peak coordinate and its polynomial pair."""
    k = 1/sqrt(mpfr(204))
    offset = ratio_point*unit
    result = []
    for ui, uo in ((roots[0]-offset, roots[1]+offset),
                   (base+(1-ratio_point)*unit, base+(2+ratio_point)*unit)):
        if not (0 < ui < roots[0] and uo > roots[1]):
            raise ArithmeticError("one of the near-peak samples missed its branch")
        inner = solve_closed(e, ui, False, mpfr("0.5"), scheme)
        outer = solve_closed(e, uo, True, mpfr("0.14"), scheme)
        result.extend((sqrt(2*k*e)*inner.period, sqrt(2*k*e)*outer.period))
    return tuple(result)


def sample(n, scheme, values):
    e = mpfr(10)**(-n)
    k, J = 1/sqrt(mpfr(204)), 2*sqrt(mpfr(2))
    _, D, _, Lo = test_point(e, True)
    c = J*k*k*sqrt(k)/D
    L = -log(e)
    K = (L+log(k))/2
    small = (2*Lo/3)*e**3*L
    large = c*e**2*sqrt(e)
    a, ar = connection(e, False, small, scheme)
    b, br = connection(e, True, small, scheme)
    if not a < b:
        raise ArithmeticError("two connections in the wrong order")
    data = []
    for flag, scale in [(False, small), (True, large)]:
        left, right, hit, error, count = equal_times(e, (a, b), scale, flag, k, J, scheme)
        data.append((hit.coordinate, left.difference, right.difference, hit.difference,
                     hit.inner, hit.outer, error, count))
    first, analytic = small_prediction(K, J)
    peak_times = peak_test(e, (a, b), k*k*e*e, large, values[0], scheme)
    return (a, b, small, max(ar, br), 2*K*first/L, 2*K*analytic/L, *data, peak_times)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", nargs="+", type=int, choices=(8, 12, 16), default=[8, 12, 16])
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    print("Two crossings of T_outer/T_inner = 2. Units: (2*Lo/3)*e^3*L, c*e^(5/2).",
          flush=True)
    print("   n root   delta/unit        trial-L      trial-R    scaled T_i"
          "       zero check    orbit check   evals", flush=True)
    shifts, peaks = {}, {}
    with get_context().copy() as ctx:
        ctx.precision = REFINED.bits
        values = limit_values()
    for n in sorted(set(args.powers)):
        with get_context().copy() as ctx:
            ctx.precision = STANDARD.bits
            row = sample(n, STANDARD, values)
            if args.refine:
                with get_context().copy() as hi:
                    hi.precision = REFINED.bits
                    other = sample(n, REFINED, values)
                    errors = [abs(row[i]-other[i])/row[2] for i in range(2)]
                    errors.extend(abs(row[i]-other[i]) for i in (4, 5))
                    errors.extend(abs(row[i][j]-other[i][j])
                                  for i in (6, 7) for j in range(6))
                    errors.extend(abs(x-y) for x, y in zip(row[8], other[8]))
                    if max(errors) > mpfr("1e-12"):
                        raise ArithmeticError(f"disagreement at n={n}: {max(errors)}")
            for j, r in enumerate(row[6:8], 1):
                print(f"  {n:2d}   {j}  {r[0]:16.11f} {r[1]:12.5e} {r[2]:12.5e}"
                      f" {r[4]:12.8f}   {abs(r[3]):12.4e}   {r[6]:12.4e}  {r[7]:3d}")
            shifts[n] = row[7][0]
            print(f"  max connection check {row[3]:11.3e}. First delta/unit, two terms"
                  f" {row[4]:.11f}, implicit {row[5]:.11f}", flush=True)
            eq_i, eq_o, pol_i, pol_o = row[8]
            peaks[n] = eq_o/eq_i
            print(f"  At r_m, common distance: {peaks[n]:.12f}."
                  f" Polynomial pair: {pol_o/pol_i:.12f}.", flush=True)
            correction = (pol_o/pol_i-values[1])/sqrt(mpfr(10)**(-n))
            print(f"  Polynomial pair: (ratio-M_*)/sqrt(e) = {correction:.9f}"
                  f" (limit {values[5]:.9f}).", flush=True)
    if 8 in shifts and 16 in shifts:
        with get_context().copy() as ctx:
            ctx.precision = STANDARD.bits
            k, J = 1/sqrt(mpfr(204)), 2*sqrt(mpfr(2))
            _, D, _, Lo = test_point(mpfr("1e-8"), True)
            c = J*k*k*sqrt(k)/D
            _, peak_value, peak_coefficient, rstar, chi, _ = values

            def drift(index):
                return c*(rstar-shifts[index])/(Lo*mpfr(10)**(-index//2))

            def peak_drift(index):
                return c*(peaks[index]-peak_value)/(Lo*mpfr(10)**(-index//2))

            secant = (drift(16)-drift(8))/(8*log(mpfr(10)))
            peak_slope = (peak_drift(16)-peak_drift(8))/(8*log(mpfr(10)))
            print(f"  Second distance, secant estimate of chi from n=8,16: {secant:.7f}"
                  f" (limit {chi:.7f}).")
            print(f"  Ratio at r_m, secant estimate from n=8,16: {peak_slope:.7f}"
                  f" (limit {peak_coefficient:.7f}).")


if __name__ == "__main__":
    main()
