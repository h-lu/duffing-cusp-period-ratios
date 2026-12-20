"""Shoot from the Duffing saddle and compare the potentials at the large turn.

No return-map expansion is used in the integrator. All the shooting variables
are rescaled back to z and dz/dt before advancing in physical time.
"""
import argparse
from dataclasses import dataclass
from math import comb

from gmpy2 import const_pi, get_context, mpfr, sqrt, cbrt, log


@dataclass(frozen=True)
class Scheme:
    bits: int
    order: int
    step: str
    seed: str


STANDARD = Scheme(384, 88, "0.105", "0.015")
REFINED = Scheme(480, 104, "0.083", "0.009")


def branch(d, e, offset, order, weight=None):
    """Local invariant graph w=w(S+x) in z=d(S+x), v=d^(3/2) w.

    The positive slope is the unstable one. Reversing time amounts to
    reversing e as well as velocity. For offset < 0 the first flight is to
    the small turn. At order n>=2 the unknown coefficient in w*w' has
    prefactor (n+1)*a[1].
    """
    s = 1 / (1 + d)
    nu = e / sqrt(d)
    weight = weight or (mpfr(5)/6, -1)
    # Coefficients of nu * B(d(s+x)).
    damping = [nu*sum(weight[m]*d**m*comb(m, j)*s**(m-j)
                      for m in range(j, len(weight))) for j in range(len(weight))]
    # g(U) = (1-d*U) * (U^2 - (1-d*U)^2)
    coeff = [0, 2 / (1 + d), 1 - 3 * d, d**3 - d]
    slope = (damping[0] + sqrt(damping[0]**2 + 4 * coeff[1])) / 2
    a = [0, slope]
    for n in range(2, order + 1):
        known = sum(a[i] * a[n+1-i] for i in range(2, n)) * (n+1) / 2
        force = coeff[n] if n <= 3 else 0
        drive = sum(damping[j]*a[n-j] for j in range(1, min(n, len(damping))))
        a.append((force + drive - known) / ((n+1)*slope - damping[0]))
    w = mpfr(0)
    for term in reversed(a):
        w = offset * w + term
    return d * (s + offset), d * sqrt(d) * w


def jet(z, v, u, e, order, weight=None):
    """Time series using z'' = G + e*(primitive of B(z))'."""
    a = [z, v]
    square = [z*z]
    b = mpfr(5)/6
    if weight is not None:
        powers = [None, a, square]+[[z**j] for j in range(3, len(weight)+1)]
    for n in range(order - 1):
        if weight is None:
            cube = sum(a[i] * square[n-i] for i in range(n+1))
        else:
            cube = powers[3][n]
        g = 3*u*a[n] + (1-3*u)*square[n] - (1-u)*cube
        if n == 0:
            g -= u
        m = n + 1
        square_m = 2 * sum(a[i] * a[m-i] for i in range((m+1)//2))
        if m % 2 == 0:
            square_m += a[m//2] ** 2
        square.append(square_m)
        if weight is None:
            primitive = b*a[m] - square_m/2
        else:
            for j in range(3, len(powers)):
                powers[j].append(sum(a[i]*powers[j-1][m-i] for i in range(m+1)))
            primitive = sum(c*powers[j][m]/j for j, c in enumerate(weight, 1))
        a.append((g/m + e*primitive)/(m+1))
    return a


def advance(a, h):
    z, v = a[-1], mpfr(0)
    for c in reversed(a[:-1]):
        v, z = v*h + z, z*h + c
    return z, v


def work_time(a, h):
    """Integral of B(z(t)) in positive elapsed time for one series step."""
    acc = mpfr(0)
    for j in range(len(a), 0, -1):
        acc = acc*h + a[j-1]/j
    return h*(mpfr(5)/6-acc)


def shoot(u, e, z, v, scheme, section=None, weight=None):
    """Advance to a maximum of z or a specified rising section.

    Return energy, elapsed time and, for the original damping, the integral
    of B. For polynomial test weights of degree at least two, omit the integral.
    In reversed time a rising section corresponds to negative forward velocity.
    """
    d = sqrt(u)
    time = mpfr(0)
    work = mpfr(0)
    step = mpfr(scheme.step)
    for _ in range(20000):
        h = step / max(sqrt(abs(z)+d), cbrt(abs(v)))
        a = jet(z, v, u, e, scheme.order, weight)
        new_z, new_v = advance(a, h)
        at_turn = v > 0 and new_v <= 0
        at_section = section is not None and z < section <= new_z
        if at_turn and (new_z < 1 or (section is not None and not at_section)):
            raise ArithmeticError("unexpected turn")
        if at_section or at_turn:
            if at_section:
                tau = h*(section-z)/(new_z-z)
            else:
                tau = h*v/(v-new_v)
            for _ in range(10):
                y, w = advance(a, tau)
                if at_section:
                    tau -= (y-section)/w
                else:
                    value = mpfr(5)/6-y if weight is None else sum(
                        c*y**j for j, c in enumerate(weight))
                    accel = (1-y)*(y*y-u*(1-y)**2) + e*value*w
                    tau -= w/accel
            y, w = advance(a, tau)
            error = y-section if at_section else w
            if not 0 < tau <= h or abs(error) > mpfr(2)**(12-scheme.bits):
                raise ArithmeticError("missed event")
            potential = -y**3/3 + y**4/4 + u*(1-(1-y)**4)/4
            energy = potential+w*w/2 if at_section else potential
            total = work+work_time(a, tau) if weight is None else None
            return energy, time+tau, total
        z, v = new_z, new_v
        time += h
        if weight is None:
            work += work_time(a, h)
    raise ArithmeticError("step limit exceeded")


def potential_at_turn(u, e, outer, scheme, weight=None):
    seed = mpfr(scheme.seed)
    z, v = branch(sqrt(u), e, -seed if outer else seed, scheme.order, weight)
    return shoot(u, e, z, v, scheme, weight=weight)[0]


def test_point(e, outer):
    """Truncate the Puiseux part just before the first predicted logarithm."""
    b, pi, two = mpfr(5)/6, const_pi(), sqrt(mpfr(2))
    p0 = mpfr(1)/204
    k = sqrt(p0)
    D, J = 17*two*pi/81, 2*two
    c = J*p0*sqrt(k)/D
    r = sqrt(e)
    if outer:
        return e**2*(p0+2*c*r), D, 3, 5/(1224*D)
    m3, j1 = -2*two*pi/3, two
    I = two*b**3*(mpfr(31)/50 - 2*pi**2/5)
    c2 = (5*J*sqrt(k)*c/4 + m3*k**3)/D
    c3 = (J*sqrt(k)*(5*c2/4 + 5*c*c/(32*p0)) + 3*m3*k*c/2
          + j1*k**3*sqrt(k) + I*k*sqrt(k))/D
    p = p0 + r*(c + r*(c2 + r*c3))
    return e**2*p, D, 4, mpfr(45)/1156


def sample(n, outer, scheme):
    e = mpfr(10) ** (-n)
    u, D, power, target = test_point(e, outer)
    forward = potential_at_turn(u, e, outer, scheme)
    backward = potential_at_turn(u, -e, False, scheme)
    residual = (forward - backward) / (2*D*e**(power+1))
    return residual, target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="repeat at higher precision")
    parser.add_argument("--powers", nargs="+", type=int, default=[2, 4, 8, 12, 16])
    args = parser.parse_args()
    if not all(2 <= n <= 16 for n in args.powers):
        parser.error("use exponents from 2 to 16")
    for outer in (False, True):
        print("outer" if outer else "inner")
        print("   n       scaled residual         secant slope              target")
        previous = None
        for n in sorted(set(args.powers)):
            scheme = STANDARD
            with get_context().copy() as ctx:
                ctx.precision = scheme.bits
                y, target = sample(n, outer, scheme)
                if args.refine:
                    ref = REFINED
                    with get_context().copy() as hi:
                        hi.precision = ref.bits
                        more, _ = sample(n, outer, ref)
                        if abs(y - more) > mpfr("1e-12"):
                            raise ArithmeticError(f"refinement disagreement n={n}: {y} {more}")
                slope = " -- "
                if previous is not None:
                    m, value = previous
                    slope = f"{(y-value)/((n-m)*log(mpfr(10))):.12f}"
                print(f"{n:4d} {y:21.12f} {slope:>20} {target:19.12f}", flush=True)
                previous = (n, y)


if __name__ == "__main__":
    main()

