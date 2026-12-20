"""Propagate eight section points at epsilon = 1e-8 with SciPy.

Run in the directory containing reproduce.py. This optional calculation
uses the rounded crossing distances printed for n=8 by pairs.py. It
recomputes the two homoclinic values and the periodic section points by
multiple precision shooting, then integrates the physical equations anew
with DOP853. It does not independently locate the section points.
"""
from math import isfinite

import scipy
from gmpy2 import get_context, log, mpfr, sqrt

from crosscheck import flight
from close import connection
from cycles import solve_closed
from turns import STANDARD, test_point
from pairs import limit_values


def section_data(e, u, outer, guess):
    sol = solve_closed(e, u, outer, guess, STANDARD)
    d = sqrt(u)
    z, vel = d/(1+d), mpfr(0)
    if outer:
        vel = -sqrt(2*d**3*sol.chi)
    else:
        z += d*sol.chi
    return tuple(map(float, (e, u, z, vel, sol.period, sol.log_multiplier)))


def parameters():
    e = mpfr("1e-8")
    k, J = 1/sqrt(mpfr(204)), 2*sqrt(mpfr(2))
    _, D, _, lo = test_point(e, True)
    small = -(2*lo/3)*e**3*log(e)
    unit = J*(k*e)**2*sqrt(k*e)/D
    base = (k*e)**2
    ui, _ = connection(e, False, small, STANDARD)
    uo, _ = connection(e, True, small, STANDARD)
    first = mpfr("1.59773026117")
    last = mpfr("17.66734527098")
    peak = limit_values()[0]
    x = 2*J*sqrt(e/k)*first/3
    p, q = mpfr("0.5"), mpfr("0.14")
    yield "first", ui-first*small, uo+first*small, sqrt(2*x), x
    yield "second", ui-last*unit, uo+last*unit, mpfr(4), mpfr(18)
    yield "fixed-r", ui-peak*unit, uo+peak*unit, p, q
    yield "polynomial", base+(1-peak)*unit, base+(2+peak)*unit, p, q


def compare(point, tolerance):
    e, u, z, v, T, log_m = point
    a, x, integrated_a = flight(e, u, z, v, 1, tolerance)
    b, y, integrated_b = flight(e, u, z, v, -1, tolerance)
    time = a+b
    trace = e*(5*time/6-integrated_a-integrated_b)
    differences = (abs(time/T-1), abs(trace/log_m-1), abs(x-y))
    if not all(isfinite(d) and d < 1e-8 for d in differences):
        raise ArithmeticError("propagation check failed")
    return time, differences


def main():
    print("SciPy", scipy.__version__, "epsilon=1e-8")
    print("point        rel. tol.     Taylor ratio    DOP853 ratio   max rel. T   max rel. log m    max turn gap")
    with get_context().copy() as ctx:
        ctx.precision = STANDARD.bits
        for label, ui, uo, ci, co in parameters():
            i = section_data(mpfr("1e-8"), ui, False, ci)
            o = section_data(mpfr("1e-8"), uo, True, co)
            for tol in (2e-12, 3e-14):
                ti, di = compare(i, tol)
                to, do = compare(o, tol)
                observed = to/ti
                reference = o[4]/i[4]
                if abs(observed-reference) > 1e-8:
                    raise ArithmeticError("ratio check failed")
                if label in ("first", "second") and abs(reference-2) > 1e-10:
                    raise ArithmeticError("crossing check failed")
                differences = [max(a, b) for a, b in zip(di, do)]
                print(f"{label:12} {tol:7.1e} {reference:16.12f} {observed:16.12f}"
                      f"{differences[0]:13.4g}{differences[1]:17.4g}{differences[2]:16.4g}",
                      flush=True)


if __name__ == "__main__":
    main()
