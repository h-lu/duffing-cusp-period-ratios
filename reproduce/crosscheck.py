"""Optional independent integration at four section points.

Requires scipy in addition to the main numerical dependencies. The multiple
precision solver supplies the section points. No high-precision trajectory
is passed to the double precision integration. This test does not determine
the points independently or bound errors by interval arithmetic.
"""
from math import isfinite

import scipy
from scipy.integrate import solve_ivp
from gmpy2 import get_context, log, mpfr, sqrt

from cycles import solve_closed
from profiles import regular_shot
from turns import STANDARD, test_point


def reference(near, outer):
    """Use exactly the shots from profiles.py at n=6 and cycles.py at n=8."""
    if not near:
        e = mpfr("1e-6")
        u = e**2/102 if outer else mpfr(0)
        length = (e**2/204)**(mpfr(2)/5)
        chi, T, integral, _ = regular_shot(e, u, length, -1 if outer else 1, STANDARD)
        return e, u, length*chi, mpfr(0), T, e*integral

    e = mpfr("1e-8")
    u, D, _, _ = test_point(e, outer)
    k = 1/sqrt(mpfr(204))
    if outer:
        c = 2*sqrt(mpfr(2))*k**2*sqrt(k)/D
        u += c*e**2*sqrt(e)*sqrt(sqrt(e))
        chi = -12*sqrt(sqrt(e))/log(e)
    else:
        chi = 6*sqrt(e)*sqrt(sqrt(e))
    orbit = solve_closed(e, u, outer, chi, STANDARD)
    d = sqrt(u)
    s = d/(1+d)
    if outer:
        z, v = s, -sqrt(2*d**3*orbit.chi)
    else:
        z, v = s+d*orbit.chi, mpfr(0)
    return e, u, z, v, orbit.period, orbit.log_multiplier


def flight(e, u, z0, v0, direction, rtol):
    """Advance the physical velocity forwards or backwards to a maximum."""
    def field(time, state):
        z, v, _ = state
        force = (1-z)*(z**2-u*(1-z)**2)
        return (direction*v, direction*(force+e*(5/6-z)*v), z)

    def maximum(time, state):
        return direction*state[1]

    maximum.terminal = True
    maximum.direction = -1  # Ignore ordinary minima including any initial one.
    sol = solve_ivp(field, [0, 2e6], [z0, v0, 0.], events=maximum, method="DOP853",
                    rtol=rtol, atol=[1e-31, 1e-42, rtol*1e-4])
    if sol.status != 1 or sol.y[0, -1] <= 1:
        raise ArithmeticError("large turn missed")
    return sol.t[-1], sol.y[0, -1], sol.y[2, -1]


def main():
    print("SciPy", scipy.__version__)
    for near in (False, True):
        for outer in (False, True):
            with get_context().copy() as ctx:
                ctx.precision = STANDARD.bits
                e, u, z, v, T, log_m = map(float, reference(near, outer))
            print("outer" if outer else "inner", f"e={e}, u={u}, z={z}, v={v}")
            print(f"  reference T={T}, log(m)={log_m}")
            for tol in (2e-12, 3e-14):
                t1, x1, j1 = flight(e, u, z, v, 1, tol)
                t2, x2, j2 = flight(e, u, z, v, -1, tol)
                time = t1+t2
                predicted = e*(5*time/6-j1-j2)
                dt, dm = abs(time/T-1), abs(predicted/log_m-1)
                gap = abs(x1-x2)
                print(f"  rtol={tol}  turn gap={gap:.3g}  relative errors "
                      f"T={dt:.3g}, log(m)={dm:.3g}")
                if not all(isfinite(x) for x in (gap, dt, dm)) or max(gap, dt, dm) > 1e-8:
                    raise ArithmeticError("integration discrepancy")


if __name__ == "__main__":
    main()

