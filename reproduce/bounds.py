"""Exact identities for the time comparison and rational bounds for Appendix C.

Uses integer square roots, fractions, and explicit positive-series tail bounds.
The interval computations involve no machine floating-point operations.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

import sympy as sp


GRID = 10**24
DEGREE = 320


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        if self.lo > self.hi:
            raise ArithmeticError("reversed interval")

    def __add__(self, other):
        other = enclose(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-enclose(other))

    def __rsub__(self, other):
        return (-self)+other

    def __mul__(self, other):
        other = enclose(other)
        products = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = enclose(other)
        if other.lo <= 0 <= other.hi:
            raise ArithmeticError("division across zero")
        return self*Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return enclose(other)/self

    def rounded(self, grid=GRID):
        return Interval(Q((self.lo*grid)//1, grid), Q(-((-self.hi*grid)//1), grid))

    def sqrt(self):
        def floor_units(value):
            return isqrt((value*GRID**2)//1)
        return Interval(Q(floor_units(self.lo), GRID), Q(floor_units(self.hi)+1, GRID))

    def near(self, value, tol):
        return value-tol < self.lo and self.hi < value+tol

    def display(self, digits=11):
        """Display positive endpoints using outward rounding on the chosen grid."""
        grid = 10**digits
        outer = self.rounded(grid)
        def decimal(v):
            if v < 0:
                raise ArithmeticError("expected positive endpoints")
            units, rem = divmod(int(v*grid), grid)
            return f"{units}.{rem:0{digits}d}"
        return f"[{decimal(outer.lo)}, {decimal(outer.hi)}]"


def enclose(value):
    if isinstance(value, Interval):
        return value
    value = Q(value)
    return Interval(value, value)


def pi_bounds():
    def arctan(n):
        value = sum(Q((-1)**j, n**(2*j+1)*(2*j+1)) for j in range(20))
        return Interval(value, value+Q(1, 41*n**41))
    interval = 16*arctan(5)-4*arctan(239)
    base = Q("3.141592653589793238462643")
    if not (base < interval.lo <= interval.hi < base+Q(1, GRID)):
        raise ArithmeticError("Machin bounds failed")
    return Interval(base, base+Q(1, GRID))


def elliptic(m):
    """One change of variable prior to summing the two positive series."""
    t = (1-m).sqrt()
    ell = (1-t)/(1+t)
    dell = 1/(t*(1+t)*(1+t))
    value, derivative = series(ell*ell)
    return (1+ell)*value, dell*(value+(1+ell)*2*ell*derivative)


def series(m):
    """Positive coefficients and monotone geometric upper bounds for both tails."""
    cap = Q(4, 5)
    if not (0 < m.lo <= m.hi < cap):
        raise ArithmeticError("outside the specified range")
    coeff = Q(1)
    power, val, der = enclose(1), enclose(1), enclose(0)
    m = m.rounded()
    for j in range(1, DEGREE+1):
        coeff *= Q(2*j-1, 2*j)**2
        der = (der+(power*(j*coeff)).rounded()).rounded()
        power = (m*power).rounded()
        val = (val+(power*coeff).rounded()).rounded()
    pi2 = pi_bounds()/2
    t0 = 2*cap**(DEGREE+1)/(1-cap)
    t1 = 2*(DEGREE+1)*cap**DEGREE/(1-cap)**2
    return ((val*pi2+Interval(Q(0), t0)).rounded(),
            (der*pi2+Interval(Q(0), t1)).rounded())


def row(n, a):
    gamma = 1 if n == 1 else -2
    B = 3*(a*a-1)
    if not (a > 1 if n == 1 else a < -2):
        raise ArithmeticError("incorrect turn")
    v = gamma*(2-3*a+a**3)/4
    root = enclose(B).sqrt()
    C = 4*enclose(3).sqrt()/(n*root.sqrt())
    K, dK = elliptic((2-3*a/root)/4)
    p = C*K
    dp = 4*C/(gamma*B)*(9/(4*B*root)*dK-(3*a/(2*B))*K)
    return gamma-v*(v-gamma)*dp, p


def check_table():
    data = [
        (1, "5.0245022", "17.6689991", "3.7825250"),
        (2, "-4.1236678", "17.6690006", "3.7825258"),
        (1, "5.0246070", "17.6700003", "3.7824843"),
        (2, "-4.1237470", "17.6699995", "3.7824809"),
    ]
    values = []
    print("Appendix C. Outward bounds for A and p at rational turns")
    for n, turn, valA, valp in data:
        A, p = row(n, Q(turn))
        tol = Q(1, 10**7)
        if not (A.near(Q(valA), tol) and p.near(Q(valp), tol)):
            raise ArithmeticError("table mismatch")
        print(f"{turn:>11}  {A.display()}  {p.display()}")
        values.append((A, p))
    (A0, p0), (A1, p1), (A2, p2), (A3, p3) = values
    if not (A0.hi < Q("17.669") < A1.lo and p0.hi < p1.lo and
            A2.lo > Q("17.670") > A3.hi and p2.lo > p3.hi):
        raise ArithmeticError("failed crossing bound")
    print("4 rows, 8 enclosures and both strict comparisons verified.")


def check_peak():
    """Bound the derivative signs at the endpoints of the peak interval."""
    data = [
        ("0.26247", 1, "1.5001162665",  "7.6685592", "0.07335982"),
        ("0.26247", 2, "-2.0437097458", "8.3163073", "0.07335970"),
        ("0.26248", 1, "1.5001262785",  "7.6685187", "0.07335734"),
        ("0.26248", 2, "-2.0437115626", "8.3162634", "0.07335738"),
    ]
    print("Rational bounds at the two sides of the limiting maximum.")
    values = []
    for target, n, start, value, slope in data:
        r = Q(target)
        a0 = Q(start)
        a1 = a0+Q(3, 10**10)
        g = 1 if n == 1 else -2
        A0, p0 = row(n, a0)
        A1, p1 = row(n, a1)
        if not ((A0.hi < r < A1.lo) if n == 1 else (A1.hi < r < A0.lo)):
            raise ArithmeticError("cumulative value not bracketed")
        tol = Q(1, 10**7)
        if not (p0.near(Q(value), tol) and p1.near(Q(value), tol)):
            raise ArithmeticError("peak time estimate failed")
        p = Interval(Q(value)-tol, Q(value)+tol)
        ends = [g*(2-3*a+a**3)/4 for a in (a0, a1)]
        v = Interval(min(ends), max(ends))
        slope_estimate = (r-g)/(v*(v-g)*p*p)
        dtol = Q(1, 10**8)
        if not slope_estimate.near(Q(slope), dtol):
            raise ArithmeticError("matched slope estimate failed")
        values.append((p, Interval(Q(slope)-dtol, Q(slope)+dtol)))
        print(f"r={target}  n={n}  p {p.display(7)}  -p'/p^2 {slope_estimate.display(10)}")
    (p0, d0), (p1, d1), (p2, d2), (p3, d3) = values
    if not (d0.lo > d1.hi and d2.hi < d3.lo):
        raise ArithmeticError("peak not bracketed")
    ratio = 2*Interval(p3.lo, p1.hi)/Interval(p2.lo, p0.hi)
    if not (Q("2.1689") < ratio.lo < ratio.hi < Q("2.1690")):
        raise ArithmeticError("peak value mismatch")
    print("Peak in (0.26247, 0.26248), ratio in", ratio.display(8))

    # Enclose the polynomial-arc correction without solving for r_m.
    # The intervals are the hulls of the corresponding entries in (C.2).
    r = Interval(Q(data[0][0]), Q(data[2][0]))
    width = Q(3, 10**10)
    ai = Interval(Q(data[0][2]), Q(data[2][2])+width)
    ao = Interval(Q(data[3][2]), Q(data[1][2])+width)
    pi = Interval(p2.lo, p0.hi)
    ei, eo = ai-ai*ai*ai/3, ao-ao*ao*ao/3
    vi = (2-3*ei)/4
    k = 1/enclose(204).sqrt()
    root_k = k.sqrt()
    circle = pi_bounds()
    h = 81*root_k/(17*circle)
    g = 36*(1-r)/(5*vi*(1-vi)*pi*pi)
    drift = 5*h/2*((1-r)*(1-r)+(2+r)*(2+r))-circle*root_k/2*(ei+eo)
    correction = ratio*(g*drift-h*(1+2*r)/2)
    if not (Q("0.5281") < g.lo < g.hi < Q("0.5283") and
            Q("5.28") < correction.lo < correction.hi < Q("5.29")):
        raise ArithmeticError("polynomial-arc correction mismatch")
    print("Polynomial pair: g in", g.display(8), "S in", correction.display(8))


def check_identities():
    count = 0

    def zero(expr):
        nonlocal count
        if sp.simplify(expr) != 0:
            raise ArithmeticError(expr)
        count += 1

    h = sp.Rational(5, 36)
    E, y, v, g, x = sp.symbols("E y v g x")
    U = y-y**3/3
    R = E-U
    polynomial = -sp.Rational(2, 9)-E*y/9+7*y**2/18-5*y**4/54
    f = 1/sp.sqrt(R)
    zero((E**2-sp.Rational(4, 9))*f.diff(E, 2)+2*E*f.diff(E)+h*f
         -sp.diff(polynomial*f**3, y))
    zero(U.subs(y, 6*x-1)+sp.Rational(2, 3)-36*x**2+72*x**3)
    Ev = sp.Rational(2, 3)-4*v/(3*g)
    zero((Ev**2-sp.Rational(4, 9))/Ev.diff(v)**2-v*(v-g))
    zero(2*Ev/Ev.diff(v)-(2*v-g))
    a = sp.Symbol("a", positive=True)
    B = 3*(a*a-1)
    m = (2-3*a/sp.sqrt(B))/4
    zero(m.diff(a)-9/(4*B**sp.Rational(3, 2)))
    zero(sp.diff(g*(2-3*a+a**3)/4, a)-g*B/4)
    zero(1+3*a*x**2/sp.sqrt(B)+x**4-((1+x**2)**2-4*m*x**2))
    ell, z = sp.symbols("ell z")
    # The Landen substitution and the coefficient of the derivative.
    factor = (1+ell)*z/(1+ell*z**2)
    zero(1-factor**2-(1-z**2)*(1-ell**2*z**2)/(1+ell*z**2)**2)
    zero(1-4*ell*factor**2/(1+ell)**2-(1-ell*z**2)**2/(1+ell*z**2)**2)
    zero(factor.diff(z)-(1+ell)*(1-ell*z**2)/(1+ell*z**2)**2)
    zero(sp.diff((1-sp.sqrt(1-z))/(1+sp.sqrt(1-z)), z)
         -1/(sp.sqrt(1-z)*(1+sp.sqrt(1-z))**2))
    # Algebra at a stationary value of the limiting ratio.
    r, li, lo, eo, w = sp.symbols("r li lo eo w")
    ei = eo*lo/li
    common = h*lo*w/(eo*(w+2))  # r/(r+2) from the integrated PF equation
    zero(li-lo+(1-eo/h)*common-(1-ei/h)*r/(r-1)
         -(li-lo)*(1-lo*w/(li*(w+2)))-(1-ei/h)*(common-r/(r-1)))
    b, D, k = sp.symbols("b D k", positive=True)
    J = 12*sp.sqrt(2)*b/5
    Lo = J*b*k**2/(2*sp.sqrt(2)*D)
    zero(b*sp.sqrt(2)/3-J*h)
    zero(2*Lo.subs({b: sp.Rational(5, 6), k: 1/sp.sqrt(204)})/3-5/(1836*D))
    zero(2*sp.sqrt(2)*D*(2*Lo/3)/(b*k**sp.Rational(5, 2))-2*J/(3*sp.sqrt(k)))
    # Linearization of the implicit system for the first distance at t=0.
    l0, r0 = sp.symbols("l0 r0")
    wi, wo, dw = sp.symbols("wi wo dw")
    w0 = 4*J/3
    eq = [dw-wi-w0*(1+l0), dw-2*wo-w0/2*(2*l0+2-3*r0),
          2*w0*wi-(w0+2*J)*wo]
    derivative = sp.solve(eq, [dw, wi, wo], dict=True)[0][dw]
    zero(derivative/w0-l0-1-sp.Rational(5, 2)*r0)

    # Expansion in delta = sqrt(epsilon) at a polynomial pair.
    # At the limit both logarithmic derivatives of f are -g0.
    delta, h, g0, c, M = sp.symbols("delta h g0 c M", positive=True)
    q, s, F, Ei, Eo, si, so = sp.symbols("q s F Ei Eo si so")
    zero(sp.diff((q+delta*s/c)/(1+2*h*q*delta)**sp.Rational(5, 4), delta).subs(delta, 0)
         -s/c+5*h*q**2/2)
    qi, qo = 1-r, 2+r
    shift_i = -(si/c-5*h*qi**2/2-F*Ei)
    shift_o = so/c-5*h*qo**2/2-F*Eo
    fi = (1+2*h*qi*delta)**(-sp.Rational(1, 4))*(1-delta*g0*shift_i)
    fo = (1+2*h*qo*delta)**(-sp.Rational(1, 4))*(1-delta*g0*shift_o)
    S = M*(g0*(5*h*(qi**2+qo**2)/2+F*(Ei+Eo))-h*(qo-qi)/2)
    zero(sp.diff(M*fo/fi, delta).subs(delta, 0)-S+M*g0*(si+so)/c)
    zero(J.subs(b, sp.Rational(5, 6))*sp.sqrt(k)/(2*17*sp.sqrt(2)*sp.pi/81)
         -81*sp.sqrt(k)/(17*sp.pi))
    print(f"{count} exact identities for the period comparison verified.")


if __name__ == "__main__":
    check_identities()
    check_table()
    check_peak()
