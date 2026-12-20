"""Supplementary check of a local maximum at epsilon=1e-8.

This diagnostic is independent of the limiting peak calculation. It uses
the same time integrator as pairs.py. No inference about uniqueness
or about the exact position of the global maximum is made from this test.
"""
from gmpy2 import get_context, log, mpfr, sqrt
from close import connection
from cycles import solve_closed
from turns import STANDARD, REFINED, test_point


def probe(scheme):
    with get_context().copy() as ctx:
        ctx.precision = scheme.bits
        e = mpfr("1e-8")
        k, J = 1/sqrt(mpfr(204)), 2*sqrt(mpfr(2))
        _, D, _, Lo = test_point(e, True)
        unit = J*(k*e)**2*sqrt(k*e)/D
        small = -(2*Lo/3)*e**3*log(e)
        ui, _ = connection(e, False, small, scheme)
        uo, _ = connection(e, True, small, scheme)

        def ratio(x):
            delta = x * unit
            i = solve_closed(e, ui-delta, False, mpfr("0.5"), scheme)
            o = solve_closed(e, uo+delta, True, mpfr("0.14"), scheme)
            return o.period/i.period

        # Sample the ratio at three distances, fit a quadratic through the
        # values and center the next sample at its vertex.
        x = mpfr("0.27")
        results = []
        for h in map(mpfr, ("0.04", "0.01", "0.001", "0.0001", "0.00001", "0.000001")):
            left, mid, right = ratio(x-h), ratio(x), ratio(x+h)
            curvature = (left-2*mid+right)/h**2
            if not curvature < 0:
                raise ArithmeticError("nonnegative second difference")
            shift = (left-right)/(2*h*curvature)
            if not abs(shift) < h:
                raise ArithmeticError("no interior quadratic maximum")
            new = x+shift
            print(f"{scheme.bits} {h:9.1e} {x:.12f} {mid:.15f} {new:.12f} "
                  f"{curvature: .10f} {mid-left:+.3e} {mid-right:+.3e}", flush=True)
            results.append((x, mid, new, curvature))
            x = new
        if not (mid > left and mid > right):
            raise ArithmeticError("three-point comparison failed")
        return results


if __name__ == "__main__":
    print("bits      step center         center ratio      vertex         curvature      Q-Q_left  Q-Q_right")
    first, second = probe(STANDARD), probe(REFINED)
    for low, high in zip(first, second):
        if not all(abs(a-b) < mpfr("1e-11") for a, b in zip(low, high)):
            raise ArithmeticError("resolution check failed")
    print("Matched both resolutions. The vertex belongs to an interpolating quadratic.")
