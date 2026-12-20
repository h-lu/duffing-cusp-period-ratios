"""Algebraic cross-checks for the period and coefficient formulas.

The inputs are formulas from the article. These tests do not prove any
asymptotic estimate, return-map property or count of roots.
"""
from fractions import Fraction as Q
from math import isqrt

import sympy as sp


def check_zero(expr):
    remainder = sp.factor(expr)
    if remainder != 0:
        raise ArithmeticError(f"nonzero remainder {remainder}")


def passage_ratios():
    # In (2.14), a and b below are relative errors, 0 <= m = min(1,L/(2H)) <= 1.
    a, b, m = sp.symbols("a b m")
    check_zero((1+m)*(1+b)/(1+a) - (1+m) - (1+m)*(b-a)/(1+a))
    # L = log(1/epsilon), r = epsilon^theta, H = theta*L - log(c).
    L, c = sp.symbols("L c", positive=True)
    for theta, expected in [(sp.Rational(1, 4), 2), (1, sp.Rational(3, 2)),
                            (2, sp.Rational(5, 4))]:
        H = theta*L - sp.log(c)
        limiting_term = sp.limit(L/(2*H), L, sp.oo)
        check_zero(1 + min(1, limiting_term) - expected)
        print(f"(2.14)  r = epsilon^({theta})  limit {expected}")
    # Delta = epsilon^(5/2) exp(-L^2), hence H = L^2.
    check_zero(sp.limit(L/(2*L**2), L, sp.oo))
    print("(2.14)  H = L^2  limit 1")


def cubic_coefficient():
    t, c, p2, p3, F, J, J1, I = sp.symbols("t c p2 p3 F J J1 I")
    k, D = sp.symbols("k D", positive=True)
    P = k**2 + c*t + p2*t**2 + p3*t**3
    rhs = (D*(k**2-P) + J*t*P**sp.Rational(5, 4)
           + sp.Rational(2, 3)*F*t**2*P**sp.Rational(3, 2)
           + t**3*(J1*P**sp.Rational(7, 4) + I*P**sp.Rational(3, 4)))
    check_zero(sp.diff(rhs, t).subs(t, 0) - (J*k**sp.Rational(5, 2) - D*c))
    lower = J*(5*sp.sqrt(k)*p2/4 + 5*c**2/(32*k**sp.Rational(3, 2))) + F*k*c
    cubic = lower + J1*k**sp.Rational(7, 2) + I*k**sp.Rational(3, 2) - D*p3
    check_zero(sp.diff(rhs, t, 3).subs(t, 0)/6 - cubic)
    print("(2.10)  linear and cubic coefficients by differentiation")


def logarithmic_coefficients():
    b, J, c, C, D = sp.symbols("b J c C_hat D_hat", positive=True)
    dB, X0, X1, U = sp.symbols("B_prime X0 X1 U")
    K = -sp.Rational(12, 5)*b**2
    gamma = 18*J*b**2/35 * (-1-2*dB/b)
    check_zero(gamma - 18*J*b/35 * (-b-2*dB))
    print("(9.6)  fixed Duffing force, Gamma = (18 J b / 35) (-b - 2 B'(0))")
    normalizer = sp.sqrt(2)*sp.pi
    k2 = C/D
    Xi = normalizer*(X0 + k2*X1)
    P, S5 = D*X0+C*X1, D*U+K*X1
    check_zero(Xi - normalizer*P/D)
    # Unknown constant terms are kept free when differentiating in X.
    X, p0, q0 = sp.symbols("X p0 q0")
    p12 = p0 + K*k2*Xi*X/(normalizer*D)
    check_zero(sp.diff(p12, X) - K*k2*P/D**2)
    print("(9.6)  p12' = K k^2 P / D_hat^2")
    # Last row only. F = Gamma = Xi(k^2) = 0, Upsilon(0) = 0, U = Upsilon'.
    p13 = q0 + c*(k2*U + K*k2*(normalizer*X1)/(normalizer*D))*X
    check_zero(sp.diff(p13, X) - c*k2*S5/D)
    print("(9.6)  p13' = c k^2 S_5 / D_hat under the last-row hypotheses")


def polynomial_pair():
    # Inputs: the final turn and time intervals in Appendix C. Exact rational
    # endpoint operations here reproduce the narrower check in reproduce/README.md.
    rl, rh = Q("0.26247"), Q("0.26248")
    il, ih = Q("1.5001162665"), Q("1.5001262788")
    ol, oh = Q("-2.0437115626"), Q("-2.0437097455")
    ti0, ti1 = Q("7.6685186"), Q("7.6685593")
    to0, to1 = Q("8.3162633"), Q("8.3163074")
    M0, M1 = 2*to0/ti1, 2*to1/ti0

    def potential(a):
        return a-a**3/3

    # Both turns have |a| > 1, so U0 decreases on each interval.
    E0, E1 = potential(ih)+potential(oh), potential(il)+potential(ol)
    vl, vh = (2-3*potential(il))/4, (2-3*potential(ih))/4
    if not (0 < E0 < E1 and Q("0.21885") < vl < vh < Q("0.21888")):
        raise ArithmeticError("turn or energy outside bounds")
    g0 = 36*(1-rh)/(5*vh*(1-vh)*ti1**2)
    g1 = 36*(1-rl)/(5*vl*(1-vl)*ti0**2)

    scale = 10**32
    a = isqrt(isqrt(scale**4//204))
    if not 204*a**4 < scale**4 < 204*(a+1)**4:
        raise ArithmeticError("fourth-root enclosure")
    root0, root1 = Q(a, scale), Q(a+1, scale)
    pi0 = Q("3.141592653589793238462643")
    pi1 = pi0 + Q(1, 10**24)  # Appendix C, also checked by reproduce/bounds.py.
    h0, h1 = 81*root0/(17*pi1), 81*root1/(17*pi0)

    def squares(r):
        return (1-r)**2 + (2+r)**2  # 5 + 2r + 2r^2 increases.

    drift0 = 5*h0*squares(rl)/2 - pi1*root1*E1/2
    drift1 = 5*h1*squares(rh)/2 - pi0*root0*E0/2
    low = g0*drift0 - h1*(1+2*rh)/2
    high = g1*drift1 - h0*(1+2*rl)/2
    if not (0 < drift0 < drift1 and 0 < low < high):
        raise ArithmeticError("unexpected sign before multiplication")
    S0, S1 = M0*low, M1*high
    for name, left, lo, hi, right in (
            ("g", "0.5281672414", g0, g1, "0.5281963199"),
            ("S", "5.2843411203", S0, S1, "5.2847771302")):
        if not Q(left) < lo < hi < Q(right):
            raise ArithmeticError(f"{name} enclosure")
        print(f"(8.21)  {left} < {name} < {right}")


if __name__ == "__main__":
    passage_ratios()
    cubic_coefficient()
    logarithmic_coefficients()
    polynomial_pair()
