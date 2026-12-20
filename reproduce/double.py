"""Track logarithms of orders 6 and 13/2 by divided differences in sqrt(epsilon).

Use the quartic damping in Section 9.7. Only the cubic Pi is included in
the input parameter u. At the extra cancellation we locate w anew at each
precision, before solving the differential equation.
"""
import argparse

from gmpy2 import const_pi, get_context, log, mpfr, sqrt

from turns import Scheme
from vanishing import residual

STANDARD = Scheme(512, 112, "0.084", "0.012")
REFINED = Scheme(640, 132, "0.068", "0.007")
ROOT_STANDARD = Scheme(576, 128, "0.077", "0.008")
ROOT_REFINED = Scheme(704, 144, "0.063", "0.006")


def cubic(w):
    """Numerator of D Xi(k^2)/(2 pi^2), verified in coefficients.py."""
    return ((2366000*w - 60294900)*w - 110945259)*w + 6893279361


def root():
    w = mpfr(21)
    for _ in range(12):
        slope = (7098000*w - 120589800)*w - 110945259
        w -= cubic(w)/slope
    if not 21 < w < 22 or abs(cubic(w)/992023200) > mpfr(2)**(12-get_context().precision):
        raise ArithmeticError("insufficient precision for the cubic zero")
    return w


def parameters(case):
    norm = sqrt(mpfr(2))*const_pi()
    w = root() if case == "root" else mpfr(case)
    weight = (1, -mpfr(1)/2, w, -w-mpfr(51)/2, mpfr(189)/8)
    C = norm*(-13520*w*w+492306*w-4100319)/9447840
    D = norm*(129-w)/243
    K, q = -mpfr(12)/5, C/D
    if case == "root":
        c = 12*sqrt(mpfr(2))/5 * q*sqrt(sqrt(q))/D
        upsilon = 9*q*(4*w-47)/14
        xi_prime = -norm*(42000*w+478800)/25200
        target = c*(upsilon + K*q*xi_prime/D)
    else:
        D_Xi = norm**2*cubic(w)/992023200
        target = K*q*D_Xi/D**2
    return w, weight, C, D, target


def compute(case, scheme):
    """Rows of all divided differences, then the change per log step."""
    with get_context().copy() as ctx:
        ctx.precision = scheme.bits
        w, weight, C, D, target = parameters(case)
        order = 5 if case == "root" else 4
        points, previous = [], []
        rows = []
        for n in range(2, 11+2*order, 2):
            r, value = residual(mpfr(10)**(-n), weight, C, D, scheme)
            points.append(r)
            row = [value]
            for j in range(1, min(order+1, len(points))):
                row.append((row[-1]-previous[j-1])/(r-points[-j-1]))
            slope = None
            if len(previous) == order+1:
                slope = (row[order]-previous[order])/(2*log(mpfr(10)))
            rows.append((n, row, slope))
            previous = row
        return w, target, rows


def compare(standard, refined, bits):
    w, target, rows = standard
    high_w, high_target, other = refined
    with get_context().copy() as ctx:
        ctx.precision = bits
        if abs(w-high_w) > mpfr("1e-60") or abs(target-high_target) > mpfr("1e-60"):
            raise ArithmeticError("refinement changed the damping or target")
        for (n, row, slope), (m, values, estimate) in zip(rows, other, strict=True):
            if n != m or (slope is None) != (estimate is None):
                raise ArithmeticError("mismatched grids")
            errors = [abs(a-b) for a, b in zip(row, values, strict=True)]
            if slope is not None:
                errors.append(abs(estimate-slope))
            if max(errors) > mpfr("1e-12"):
                raise ArithmeticError(f"refinement disagreement n={n}: {errors}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="run both resolutions")
    cases = ("15", "22", "root")
    parser.add_argument("--weight", choices=cases, help="one damping only")
    args = parser.parse_args()
    for case in ([args.weight] if args.weight else cases):
        if case == "root":
            standard, refined, order = ROOT_STANDARD, ROOT_REFINED, 5
        else:
            standard, refined, order = STANDARD, REFINED, 4
        print(f"quartic family, case={case}, order of divided difference={order}", flush=True)
        result = compute(case, standard)
        if args.refine:
            compare(result, compute(case, refined), refined.bits)
        w, target, rows = result
        print(f"w={w:.16f}")
        print("   n       scaled residual          divided diff    change / log step"
              "             target")
        for n, row, slope in rows:
            last = "--" if len(row) <= order else f"{row[order]:.12f}"
            rate = "--" if slope is None else f"{slope:.12f}"
            print(f"{n:4d} {row[0]:21.14f} {last:>20} {rate:>20} {target:18.12f}", flush=True)


if __name__ == "__main__":
    main()
