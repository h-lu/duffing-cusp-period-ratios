"""Numerical check of the next logarithm when F vanishes.

Use two polynomial changes of damping, both with b=1. Subtract neighboring
shots to remove the unknown constant of order e^4 in the connection.
"""
import argparse

from gmpy2 import const_pi, get_context, log, mpfr, sqrt

from turns import STANDARD, REFINED, potential_at_turn


def sample(n, positive, scheme):
    e, two, pi = mpfr(10)**(-n), sqrt(mpfr(2)), const_pi()
    if positive:
        weight = (1, -1, 18, -mpfr(93)/2, 27)
        C, D = two*pi*236911/16074450, two*pi*79/162
    else:
        weight = (1, 3, -mpfr(17)/2, 4)
        C, D = two*pi*1928/492075, two*pi*85/243
    r, value = residual(e, weight, C, D, scheme)
    J = 12*two/5
    k = sqrt(C/D)
    target = 18*J*(-1-2*weight[1])*k*k*sqrt(k)/(35*D)
    return r, value, target


def residual(e, weight, C, D, scheme):
    """Inner shooting residual at u=e^2 Pi(sqrt(e)), for b=1 and F=0."""
    two, pi = sqrt(mpfr(2)), const_pi()
    p0, J = C/D, 12*two/5
    k = sqrt(p0)
    J1 = -(12*weight[1]+6)*two/7
    I = two*(mpfr(31)/50-2*pi**2/5)
    c = J*p0*sqrt(k)/D
    c2 = 5*J*sqrt(k)*c/(4*D)
    c3 = (J*sqrt(k)*(5*c2/4 + 5*c*c/(32*p0)) + J1*k**3*sqrt(k) + I*k*sqrt(k))/D
    r = sqrt(e)
    u = e**2*(p0+r*(c+r*(c2+r*c3)))
    Ep = potential_at_turn(u, e, False, scheme, weight)
    Em = potential_at_turn(u, -e, False, scheme, weight)
    return r, (Ep-Em)/(2*D*e**5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="run both resolutions")
    args = parser.parse_args()
    for positive in (False, True):
        print("positive coefficient" if positive else "negative coefficient")
        print("   n       scaled residual              secant    change / log step"
              "             target")
        previous = None
        with get_context().copy() as ctx:
            ctx.precision = STANDARD.bits
            for n in [4, 8, 12, 16]:
                r, value, target = sample(n, positive, STANDARD)
                if args.refine:
                    with get_context().copy() as hi:
                        hi.precision = REFINED.bits
                        _, other, _ = sample(n, positive, REFINED)
                        if abs(value-other) > r*mpfr("1e-12"):
                            raise ArithmeticError(f"refinement disagreement n={n}: {value} {other}")
                secant, slope = None, None
                if previous:
                    r0, value0, prev_secant = previous
                    secant = (value-value0)/(r-r0)
                    if prev_secant is not None:
                        slope = (secant-prev_secant)/(4*log(mpfr(10)))
                previous = (r, value, secant)
                a = "--" if secant is None else f"{secant:.12f}"
                b = "--" if slope is None else f"{slope:.12f}"
                print(f"{n:4d} {value:21.14f} {a:>19} {b:>20} {target:18.12f}", flush=True)


if __name__ == "__main__":
    main()
