"""Exact checks for the upper endpoints in Sections 9.6 and 9.7.

All sign tests use rational arithmetic. Monomial moments are computed
with the same recurrences as in coefficients.py. No numerical root
or precomputed polynomial for the sign table is read.
"""
import sympy as sp

from coefficients import (CHECKED, L, R, W, alpha, check, integral, moment,
                          pi, third_moment, two, z)

w, v, r, x = sp.symbols("w v r x")
K = -sp.Rational(12, 5)  # Normalized b = 1.
NORM = two*pi
SIGNS = []


def sign(label, value, expected):
    value = sp.cancel(value)
    if not value.is_Rational or sp.sign(value) != expected:
        raise ArithmeticError(f"{label}: {value} has unexpected sign")
    SIGNS.append(label)


def kinetic_coefficient(weight, a):
    return sp.expand(integral(weight*a, z, 0, z)-a**2/2)


def unit_power(n, degree):
    """Taylor polynomial of (Q/z^(3/2))^(-n) at the origin."""
    return sum(sp.binomial(-sp.Rational(n, 2), i)*(-z/L)**i
               for i in range(degree+1))/alpha**n


def shape_residues(weight, a, energy):
    """Two residues before subtraction in Upsilon.

    Here energy is N - zeta W. Its product with B vanishes at zero.
    The first primitive is z^(-1/2) times a Taylor series starting at z.
    """
    integrand = sp.Poly(weight*energy*unit_power(1, 4), z)
    primitive = sum(integrand.nth(i)*z**i/(i-sp.S.Half) for i in range(1, 5))
    left = sp.Poly(weight*(3*a*energy-a**3)*unit_power(4, 5), z).nth(5)
    right = sp.Poly(weight*primitive*unit_power(3, 4), z).nth(4)
    return sp.factor(left), sp.factor(right)


def low_degrees():
    qweight = 1-(sp.Rational(6, 5)+14*w/15)*z+w*z**2
    qa = z*(3*z-4)*(-sp.Rational(1, 10)+w*z/15)
    qn = kinetic_coefficient(qweight, qa)
    check("quadratic auxiliary A", (sp.diff(qa, z)-qweight)*R+qa*sp.diff(R, z)/2)
    check("quadratic balance", moment(R*qweight))
    check("quadratic finite part", moment(qweight)/NORM+2*(2*w+9)/15)
    check("quadratic work C", moment(qweight*qn)/NORM
          -2*(76*w**3-486*w**2+594*w+1215)/1366875)
    cubic = 1+3*z+w*z**2-(w+sp.Rational(9, 2))*z**3
    check("cubic F=0", moment(cubic))
    check("cubic balance", moment(cubic*R))
    change = z**2-14*z/15
    check("negative change in F", moment(change)/NORM+sp.Rational(4, 15))
    check("conserved balance", moment(change*R))
    # For the cubic and quartic linear systems this submatrix is invertible.
    for i, j, expected in [(1, 3, -1), (3, 4, 1)]:
        determinant = (moment(z**i*R)*moment(z**j)-moment(z**j*R)*moment(z**i))
        sign(f"moment equations z^{i},z^{j}", determinant/NORM**2, expected)


def quintic():
    # Build the entire family including v = 0. Input coefficients in z.
    weight = (1-z/2+w*z**2-(w+sp.Rational(51, 2))*z**3+189*z**4/8
              + v*(z**5-61*z**4/24+55*z**2/36))
    a = (z*(3*z-4)*(405*z**3-(20*w+15)*z**2-18*z-36)/360
         + v*z**3*(3*z-4)*(27*z**2-45*z-55)/648)
    n = kinetic_coefficient(weight, a)
    check("A", (sp.diff(a, z)-weight)*R+a*sp.diff(R, z)/2)
    check("quintic balance", moment(weight*R))
    check("quintic F", moment(weight))
    check("quintic Gamma", sp.diff(weight, z).subs(z, 0)+sp.S.Half)
    C = sp.factor(moment(weight*n)/NORM)
    D = sp.factor(moment(weight*W)/NORM)
    X0 = third_moment(weight*(a**2-n))
    X1 = third_moment(weight*W)
    # Independent moment recurrence from derivatives of z^j/Q.
    for j in range(-2, sp.degree(weight*(a**2-n), z)-2):
        check(f"quintic moment j={j}", third_moment(sp.cancel(
            j*z**(j-1)*R-z**j*sp.diff(R, z)/2)))
    p = sp.Symbol("zeta")
    left, right = shape_residues(weight, a, n-p*W)
    U = sp.diff(left-right, p)
    check("Upsilon at zero", (left-right).subs(p, 0))
    check("Upsilon prime", U-(81*v+36*w-423)/14)
    check("X1", X1+295*v/162+5*w/3+19)
    check("D", D-(1161-16*v-9*w)/2187)
    check("Xi quartic", (X0+p*X1).subs(v, 0)
          -(6875*w-61578-(42000*w+478800)*p)/25200)
    check("quartic left residue", left.subs(v, 0)
          -3*(16*w+3)/160-21*(32*w+609)*p/128)
    check("quartic right residue", right.subs(v, 0)
          -3*(16*w+3)/160-15*(160*w+7773)*p/896)
    check("mu2", -third_moment(weight)/2-v)
    f4 = sp.Poly(weight.subs(v, 0)*sum(
        sp.binomial(-sp.Rational(5, 3), i)*(-z/L)**i for i in range(5)), z).nth(4)
    check("f4", f4+sp.Rational(1001, 128))
    a4, b4 = shape_residues(weight, a, n-p*(W+z**4))
    check("vary W by z^4", a4-b4-left+right+72*p/35)
    for val, expected in [(12, -1), (15, 1), (22, 1), (24, -1)]:
        sign("quartic C", C.subs({w: val, v: 0}), expected)
        sign("quartic D", D.subs({w: val, v: 0}), 1)
    poly = sp.factor((D*X0+C*X1).subs(v, 0))
    check("cubic zeros in [15,22]", sp.Poly(poly, w).count_roots(15, 22)-1)
    sign("quartic P at 21", poly.subs(w, 21), -1)
    print("Normalized quintic D, X1, U:", D, X1, sp.factor(U))
    print("mu2/(sqrt(2)*pi) = v; quartic f4 =", f4)
    return C, D, X0, X1, U


def sign_table(C, D, X0, X1, U):
    """Reconstruct the rational sign table and verify the example v=-200."""
    P = sp.factor(D*X0+C*X1)
    S = sp.factor(D*U+K*X1)
    at_example = {w: 205+x, v: -200}
    sign("P at 205", P.subs(at_example).subs(x, 0), 1)
    sign("P at 206", P.subs(at_example).subs(x, 1), -1)
    # On 0 <= x <= 1, bound each power by 0 and 1.
    for name, formula, direction in [
        ("C", C, 1), ("D", D, 1), ("S+750", S+750, -1)
    ]:
        coefficients = sp.Poly(direction*formula.subs(at_example), x).all_coeffs()
        bound = coefficients[-1]+sum(min(0, c) for c in coefficients[:-1])
        sign("positive bound for "+name, bound, 1)
    coeffs = sp.Poly(C.subs(at_example), x)
    for i, (low, high) in enumerate([(15, 16), (-1, 0), (0, 1)]):
        sign("C coefficient lower", coeffs.nth(i)-low, 1)
        sign("C coefficient upper", coeffs.nth(i)-high, -1)

    a = 459*r-1036
    v_of_r = 243*(4860*r**2+5215*r-4368)/(5*a)
    w_of_r = 129-243*r-16*v/9
    check("eliminate w", D.subs(w, w_of_r)-r)
    check("solve S=0", S.subs(w, w_of_r)-sp.Rational(5, 1890)*a*(v-v_of_r))
    sign("pole impossible", sp.cancel(5*a*v_of_r).subs(r, sp.Rational(1036, 459)), 1)

    def at_root(formula):
        return sp.cancel(formula.subs(w, w_of_r).subs(v, v_of_r))

    check("U on S=0", at_root(U)-18*(303750*r-158369)/(5*a))
    P6 = sp.Poly(sp.cancel(a**3*at_root(C)), r)
    P7 = sp.Poly(sp.cancel(a**4*at_root(X0-C*U/K)), r)
    check("P6 degree", P6.degree()-6)
    check("P7 degree", P7.degree()-7)
    grid = [-3000, 0, 460, 490, 502, 520, 600, 744, 3000, 4120, 4500, 5125, 6000]
    print("1000 r =", *grid)
    for polynomial, signs in [(P6, "-++-++++--+--"), (P7, "+-+++-+--+++-")]:
        if sum(first != second for first, second in zip(signs, signs[1:])) != polynomial.degree():
            raise ArithmeticError("wrong number of isolating intervals")
        for point, symbol in zip(grid, signs, strict=True):
            sign(f"sign P{polynomial.degree()} at {point}/1000",
                 polynomial.eval(sp.Rational(point, 1000)), 1 if symbol == "+" else -1)
        print(f"P{polynomial.degree()}:", " ".join(signs))
    # A second sign test based on exact isolation of all positive roots.
    for (lo, hi), multiplicity in sp.polys.polytools.intervals(
            P7, eps=sp.Rational(1, 10**6), inf=0):
        check("simple positive root", multiplicity-1)
        check("no P6 zero in this interval", P6.count_roots(lo, hi))
        sign("C below zero on the interval", P6.eval(lo)*(459*lo-1036), -1)
        sign("interval avoids pole", (459*lo-1036)*(459*hi-1036), 1)
    check("six positive zeros of P7", P7.count_roots(0, sp.oo)-6)


def formal_coefficients():
    """Local identities in Appendix B, apart from the sign table."""
    b, f2 = sp.symbols("b f2")
    y = sp.Symbol("y", positive=True)
    speed = alpha*y**sp.Rational(3, 2)
    weight = b+f2*y**2
    a = sp.integrate(weight*speed, y)/speed
    n = sp.integrate(weight*a, y)-a**2/2
    current = sp.integrate(weight*n/speed, y)
    left = sp.expand(weight*(3*a*n-a**3)/speed**4).coeff(y, -1)
    right = sp.expand(weight*current/speed**3).coeff(y, -1)
    check("Upsilon first residue", left-3*b**3*f2/10)
    check("Upsilon second residue", right-3*b**3*f2/10)

    # Coefficients of the speed and reciprocal speed at xi=0, u=zeta*beta^2.
    Q, A, T, I, beta = sp.symbols("Q A T I beta")
    vel = Q+beta*A+beta**2*T/Q+beta**3*(I/Q-A*T/Q**2)
    inv = (1/Q-beta*A/Q**2+beta**2*(A**2-T)/Q**3
           +beta**3*((3*A*T-A**3)/Q**4-I/Q**3))
    energy = Q**2/2+beta*A*Q+beta**2*(T+A**2/2)+beta**3*I
    for i in range(4):
        check(f"speed {i}", sp.expand(vel**2/2-energy).coeff(beta, i))
        check(f"reciprocal speed {i}", sp.expand(vel*inv-1).coeff(beta, i))

    # Verify the inverse of F_beta and the terms used at degree three.
    g, g1, g2, h, h1, p, p1, pt, pt1 = sp.symbols("g g1 g2 h h1 p p1 pt pt1")
    shift = -beta*g+beta**2*g*g1-beta**3*(h+g*g1**2+g2*g**2/2)
    composed = shift+beta*(g+g1*shift+g2*shift**2/2)+beta**3*h
    for i in range(1, 4):
        check(f"formal inverse {i}", sp.expand(composed).coeff(beta, i))
    # The linear part with respect to g and its derivatives, together with
    # the h terms, determines the leading coefficient in the case n <= l.
    lam = sp.Symbol("lambda")
    argument = -beta*lam*g-beta**3*h
    transported = (1+lam*beta*g1+beta**3*h1)*(p+argument*p1+beta**2*(pt+argument*pt1))
    cubic = sp.expand(transported).coeff(beta, 3)
    check("transport constant in g", cubic.coeff(lam, 0)-h1*p+h*p1)
    check("transport linear in g", cubic.coeff(lam, 1)-g1*pt+g*pt1)

    # Independent formula from multiplying the binomial series at the cusp.
    def direct(i, j):
        return sum(sp.binomial(sp.S.Half, p)*sp.binomial(-sp.S.Half, j-p)
                   /(i+sp.Rational(5, 2)-3*p) for p in range(j+1))

    for j in range(1, 13):
        check(f"two residues at {j}",
              5*direct(0, j)+(6*j+1)*direct(3*j-2, j))
        for i in range(2, 3*j-3, 3):
            check(f"zero residue i={i}, j={j}", direct(i, j))
    check("second-order coefficient", 9*(direct(0, 2)+direct(4, 2))-sp.Rational(1728, 455))
    check("order 15 constant", sp.Rational(4, 3)*1728/455-sp.Rational(2304, 455))

    # Substitution zeta = k^2 + c*sqrt(e) in the two leading logarithms.
    k, c, D, X1, U, J = sp.symbols("k c D X1 U J", positive=True)
    zeta = k**2+c*x
    lead = K*zeta*X1*(zeta-k**2)+x*J*k**sp.Rational(5, 2)*U*k**2
    check("order 13 substitution", sp.expand(lead).coeff(x, 1).subs(
        J, c*D/k**sp.Rational(5, 2))/D-c*k**2*(U+K*X1/D))
    check("two leading logarithms cancel",
          K*zeta*X1*(zeta-k**2)-D*(zeta-k**2)*zeta*K*X1/D)


def degree_formula():
    """Check both coefficient transformations on all monomials through degree 12."""
    degree = 12

    def summand(i, point):
        return (L**i * sp.ff(3*point+1, i)
                * sp.ff(4*point+sp.Rational(2, 3)-i, degree-i))

    for m in range(7):
        a = -m-sp.Rational(2, 3)
        power = 3*m+1
        base = sp.binomial(a, power)*(-1/L)**power
        for i in range(degree+1):
            direct = (sp.binomial(a, power-i)*(-1/L)**(power-i) if power >= i else 0)
            check(f"local i={i}, m={m}", direct*summand(0, m)-base*summand(i, m))
    for m in range((degree+3)//4+1):
        point = m-sp.Rational(7, 6)
        for i in range(degree+1):
            scaled = (L**i * sp.gamma(i+sp.Rational(5, 2)-3*m)/sp.gamma(i+4-4*m)
                      * (-1)**degree * sp.gamma(degree+4-4*m)
                      / sp.gamma(sp.Rational(5, 2)-3*m))
            check(f"moment i={i}, m={m}", summand(i, point)-scaled)
    for m in range((degree+1)//4):
        for i in range(degree+1):
            check(f"automatic root i={i}, m={m}", summand(i, m+sp.S.One/3))


if __name__ == "__main__":
    low_degrees()
    sign_table(*quintic())
    formal_coefficients()
    degree_formula()
    print(f"Passed {len(CHECKED)} additional exact checks and {len(SIGNS)} sign tests.")
