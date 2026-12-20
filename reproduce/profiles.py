"""Period and multiplier at ordinary turns, on u=0 and u=2 e^2/204.

Search for a common minimum in the time equation by secants. This calculation
uses no invariant-graph data, no homoclinic root and no variational derivative.
"""
import argparse
from dataclasses import dataclass

from gmpy2 import const_pi, gamma, get_context, mpfr, sqrt

from turns import REFINED, STANDARD, shoot


@dataclass(frozen=True)
class Profile:
    turn: mpfr
    period: mpfr
    target_period: mpfr
    difference: mpfr
    next_term: mpfr
    target_next: mpfr
    residual: mpfr


def regular_shot(e, u, length, sign, scheme):
    """Locate a minimum z=sign*length*chi by matching the two large turns."""
    zero = mpfr(0)

    def evaluate(chi):
        z = sign*length*chi
        Ep, Tp, Ip = shoot(u, e, z, zero, scheme)
        Em, Tm, Im = shoot(u, -e, z, zero, scheme)
        return (Ep-Em)/length**3, Tp+Tm, Ip+Im

    x0, x = mpfr("0.5"), mpfr("1.2")
    f0, _, _ = evaluate(x0)
    for _ in range(20):
        f, T, I = evaluate(x)
        if abs(f) < mpfr("1e-25") and abs(x-x0) < mpfr("1e-25"):
            if I <= 0:
                raise ArithmeticError("nonpositive divergence integral")
            return sign*x, T, I, abs(f)
        if f == 0:
            x0 = x
            continue
        new = x-f*(x-x0)/(f-f0)
        if new <= 0:
            raise ArithmeticError("secant crossed zero")
        x0, f0, x = x, f, new
    raise ArithmeticError("no closing minimum found")


def sample(n, outer, scheme):
    e, b = mpfr(10)**(-n), mpfr(5)/6
    k2 = mpfr(1)/204
    u = 2*k2*e**2 if outer else mpfr(0)
    length = abs(u-k2*e**2)**(mpfr(2)/5)
    turn, T, I, check = regular_shot(e, u, length, -1 if outer else 1, scheme)
    pi = const_pi()
    two, three = sqrt(mpfr(2)), sqrt(mpfr(3))
    D = 17*two*pi/81
    alpha = two/three
    P = gamma(mpfr(1)/6)*sqrt(pi)/(3*gamma(mpfr(2)/3))
    tau = 2*P/alpha * (three if outer else 1)
    turn_limit = (5*D/(b*tau))**(mpfr(2)/5)
    period_limit = tau/sqrt(turn_limit)
    diff = I-b*T
    next_term = T*(diff+2*two*pi)
    target = (12 if outer else 4)*three*pi
    return Profile(turn, sqrt(length)*T, period_limit, diff, next_term, target, check)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="run both resolutions")
    args = parser.parse_args()
    for outer in (False, True):
        print("u=2*k^2*e^2" if outer else "u=0")
        print("   n     minimum/l      sqrt(l)*T      target       difference"
              "      next term       target      residual")
        for n in (6, 10, 14):
            with get_context().copy() as ctx:
                ctx.precision = STANDARD.bits
                p = sample(n, outer, STANDARD)
                if args.refine:
                    with get_context().copy() as hi:
                        hi.precision = REFINED.bits
                        other = sample(n, outer, REFINED)
                        errors = [abs(getattr(p, name)-getattr(other, name))
                                  for name in ("turn", "period", "difference", "next_term")]
                        if max(errors) > mpfr("1e-12"):
                            raise ArithmeticError(f"refinement disagreement n={n}: {errors}")
                print(f"{n:4d} {p.turn:13.9f} {p.period:13.9f} {p.target_period:11.7f}"
                      f" {p.difference:16.10f} {p.next_term:14.8f} {p.target_next:12.8f}"
                      f" {p.residual:13.3e}", flush=True)


if __name__ == "__main__":
    main()
