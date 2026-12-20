"""Exact checks of identities in the text. Requires SymPy, no input files.

The tests are finite algebraic calculations. Analytic estimates, passage
limits and the zero count are proved in the article.
"""
import sympy as sp


CHECKED = []


def check(label, difference):
    """Require a symbolic zero, also under python -O."""
    reduced = sp.factor(sp.cancel(sp.together(difference)))
    if reduced != 0:
        reduced = sp.simplify(reduced)
        if reduced != 0:
            raise ArithmeticError(f"{label}: nonzero residual {reduced}")
    CHECKED.append(label)


def integral(poly, x, start, end):
    """Exact integral of a polynomial by monomial antiderivatives."""
    poly = sp.Poly(sp.cancel(poly), x)
    return sum(a * (end**(m+1) - start**(m+1)) / (m+1)
               for (m,), a in poly.terms())


z, u, d, y, r, t = sp.symbols("z u d y r t", positive=True)
pi, two = sp.pi, sp.sqrt(2)
alpha = sp.sqrt(sp.Rational(2, 3))
b, L = sp.Rational(5, 6), sp.Rational(4, 3)
G = (1-z) * (z**2-u*(1-z)**2)
B = b - z
V = -integral(G, z, 0, z)
R = -2*V.subs(u, 0)                 # R = Q^2
A = z*(L-z)/4
W = sp.diff(V, u)
N = integral(B*A, z, 0, z) - A**2/2


def moment(poly):
    """Finite part integral of poly/Q on (0,L). The constant has zero part.

    z=L*sin(theta)^2 reduces positive monomials to even sine powers.
    Use their integration-by-parts recurrence instead of a beta library.
    """
    p = sp.Poly(sp.expand(poly), z)
    total = 0
    weight = two*pi
    for m in range(1, p.degree()+1):
        total += p.nth(m) * weight
        weight *= L * (2*m-1)/(2*m)
    return sp.factor(total)


def loop():
    x = 1-z
    check("Duffing translation", G-(x-2*x**2+(1-u)*x**3))
    check("potential", V+z**3/3-z**4/4-u*(1-(1-z)**4)/4)
    check("Q^2", R-z**3*(L-z)/2)
    check("primitive AQ", sp.diff(A, z)*R + A*sp.diff(R, z)/2 - B*R)
    check("balance via moments", moment(B*R))
    check("N", N-z**2*(9*z**2-28*z+24)/288)
    # Integral from z to L of 1/Q. Near zero the remainder is O(sqrt(z)).
    cut = 2*two/L * sp.sqrt((L-z)/z)
    check("constant numerator", sp.diff(cut, z)**2*R-1)
    check("singular coefficient", 2*two/sp.sqrt(L)-2/alpha)
    check("finite part", sp.limit(cut-2/(alpha*sp.sqrt(z)), z, 0, dir="+"))
    C, D, F = (moment(B*p) for p in (N, W, 1))
    check("C", C-two*pi/972)
    check("D", D-17*two*pi/81)
    check("F", F+two*pi)
    h = sp.Symbol("h")
    check("regular levels", (B-sp.diff(A, z))*(R+2*h)-A*sp.diff(R, z)/2-h*x)
    print(f"C = {C}, D = {D}, F = {F}, k^2 = {C/D}")
    return C, D, F


def saddle(D, F):
    # Independent integer powers via an exact signed semicircle in x=1-z.
    a = 1-d**2
    s = d/(1+d)
    centre = (1+3*d)/(3*a)
    radius2 = 4*(1+3*d)/(9*a**2)
    gap = 1-s-centre
    kinetic2 = 2*(V.subs(z, s)-V).subs(u, d**2)
    check("saddle location", G.subs({z: s, u: d**2}))
    check("two lobes", kinetic2-a/2*(z-s)**2*(radius2-(1-z-centre)**2))
    # Semicircle has mass pi*radius2/2, mean centre, variance radius2/4.
    signed = (sp.sqrt(a/2)*pi*radius2/2 *
              ((centre-sp.Rational(1, 6))*gap - radius2/4))
    integer_terms = sp.series(signed, d, 0, 4).removeO()
    check("signed work", integer_terms+D*d**2-2*F*d**3/3)
    # Small-lobe variable y=3r^2-2 integrates J and J'(0) over r in [0,1].
    g = sp.cancel(G.subs({z: d*y, u: d**2})/d**2)
    check("scaled force", g-(y*y-1+d*(3*y-y**3)-3*d*d*y*y+d**3*y**3))
    primitive = integral(g, y, 1, y)
    w0sq = 2*primitive.subs(d, 0)
    slope = sp.diff(primitive, d).subs(d, 0)
    Y = 3*r*r-2
    w = (1-Y)*two*r
    check("scaled speed", w**2-w0sq.subs(y, Y))
    J = integral(6*r*b*w, r, 0, 1)
    J1 = integral(6*r*(-Y*w+b*slope.subs(y, Y)/w), r, 0, 1)
    check("J", J-2*two)
    check("J1", J1-two)
    print(f"Signed d^3 coefficient = {2*F/3}, J = {J}, J1 = {J1}")
    return J, J1


def inner():
    # Local coefficient in A_s before integrating B*A_s.
    ratio = sp.diff((1-t)*sp.sqrt(1+2*t), t, 2).subs(t, 0)/2
    K = sp.factor(b*ratio*(2*b-2*b/5))
    check("K", K+12*b*b/5)
    # Appendix substitutions. Verify both antiderivatives by differentiation.
    Y = 3*two*r*(r*r-1)
    Astar = 2*(r-1)*(3*r**3+6*r**2+4*r+2)/(5*r*(r+1))
    rational = 14/(25*(r+1)**2)+4/(25*(r+1)**3)+8/(25*r*r)
    poly = (27*r*r-9)/25
    Nstar = (r*r-1)*(poly+rational)-24*sp.log((r+1)/2)/5
    check("lower A*", Astar.subs(r, 1))
    check("lower N*", Nstar.subs(r, 1))
    check("primitive Y*", sp.diff(Astar*Y, r)-6*r*Y)
    check("primitive A*", sp.diff(Nstar+Astar**2/2, r)-6*r*Astar)
    check("power subtraction",
          sp.limit(integral(poly, r, 1, r)-sp.sqrt(3)*(3*r*r-2)**sp.Rational(3, 2)/25,
                   r, sp.oo))
    change = (1+t)/(1-t)
    check("log measure", sp.diff(change, t)/(change**2-1)-1/(2*t))
    check("log argument", (change+1)/2-1/(1-t))
    constant = sp.integrate(rational, (r, 1, sp.oo))-24*sp.zeta(2)/10
    check("regularized integral", constant-sp.Rational(31, 50)+2*pi*pi/5)
    I = two*b**3*constant
    print(f"K = {K}, I* = {I}")
    return K, I


def polynomial(C, D, F, J, J1, K, I):
    # Truncated coefficients used in turns.py, verified by formal substitution.
    p0 = C/D
    k = sp.sqrt(p0)
    check("k^2", p0-sp.Rational(1, 204))
    c = J*p0*sp.sqrt(k)/D
    M3 = 2*F/3
    c2 = (5*J*sp.sqrt(k)*c/4 + M3*k**3)/D
    c3 = (J*sp.sqrt(k)*(5*c2/4 + 5*c*c/(32*p0)) + 3*M3*k*c/2
          + J1*k**3*sp.sqrt(k) + I*k*sp.sqrt(k))/D
    P = p0 + c*r + c2*r**2 + c3*r**3

    def power(num, den, through):
        x = sp.Poly(P/p0-1, r)
        exponent = sp.Rational(num, den)
        series = sum(sp.binomial(exponent, j)*(x**j).as_expr()
                     for j in range(through+1))
        S = sp.Poly(series, r)
        return p0**exponent*sum(S.nth(j)*r**j for j in range(through+1))

    check("inner cubic",
          C-D*P+J*r*power(5, 4, 2)+M3*r**2*power(3, 2, 1)
          +r**3*(J1*power(7, 4, 0)+I*power(3, 4, 0)))
    check("outer linear", C-D*(p0+2*c*r)+2*J*r*power(5, 4, 0))
    Li, Lo = sp.factor(K*F*p0/D), sp.factor(J*b*p0/(2*two*D))
    check("inner logarithm", Li-sp.Rational(45, 1156))
    check("outer logarithm", Lo-5/(1224*D))
    print("Pi coefficients in ascending degree:",
          ", ".join(str(sp.N(a, 14)) for a in (p0, c, c2, c3)))
    print(f"Li = {Li}, Lo = {Lo}")
    # L_o is half the critical distance coefficient in Section 7.
    balance = 2*two*D*(2*Lo)/(b*k**sp.Rational(5, 2))
    check("critical distance", balance-2*J/sp.sqrt(k))
    check("critical offset", 576**2/(balance*(balance+2*J/sp.sqrt(k))) -
          576**2*k/(8*J**2))
    print("Outer transition offset =", sp.N(sp.log(576**2*k/(8*J**2)), 16))
    return k, Li


def time_constant(k, D, Li):
    # Both truncated Hamiltonian legs use p=sqrt(1+v/3).
    p = sp.Symbol("p", positive=True)
    for sign in (1, -1):
        endpoint = sp.sqrt(1+sign*t/3)
        ratio = (1+endpoint)/(sign*(endpoint-1))
        check(f"leg {sign}", sp.limit(t*ratio, t, 0, dir="+")-12)
        check(f"log primitive {sign}",
              sp.diff(sp.log((p+1)/(sign*(p-1))), p)+2/(p**2-1))
    check("passage", (2*sp.Integer(12))**2-576)
    limit = sp.log(432*b*k**sp.Rational(5, 2)/(two*D*Li))
    print("Inner endpoint offset =", sp.N(limit, 16))


def multiplier_terms():
    """Evaluate the two regularized integrals in Proposition 7.3.

    Work symbolically with independent Gamma(1/6) and Gamma(1/3).
    Use the recurrence at integer translates and reflection at 1/6, 1/3.
    """
    check("I_B for Duffing", moment(B-b)+two*pi)
    l, m = sp.symbols("l m", positive=True)
    # The substitution y=|t| v, t=sign*|t|, in the squared speed.
    def speed(y, t, P):
        return 2*((y**3-t**3)/3-P*(y-t))

    check("inner sign rescaling", speed(l*y, l, m)-l**3*speed(y, 1, m/l**2))
    check("outer sign rescaling", speed(l*y, -l, m)-l**3*speed(y, -1, m/l**2))
    check("inner saddle level", speed(y, 1, 1)-alpha**2*(y-1)**2*(y+2))
    check("outer saddle level", speed(y, -2, 1)-speed(y, 1, 1))
    leg = 2*sp.sqrt(y+2)/alpha
    check("absolute saddle primitive", sp.diff(leg, y)-1/(alpha*sp.sqrt(y+2)))
    check("saddle coefficient", 2*sp.limit(leg-leg.subs(y, 1)-2*sp.sqrt(y)/alpha,
                                            y, sp.oo)+6*two)
    # Check the sign conventions for the two subtractions defining q.
    root = sp.sqrt(1-y**(-3))
    check("positive minimum subtraction",
          sp.diff(2*sp.sqrt(y)*root, y)-(1+2*y**(-3))/(sp.sqrt(y)*root))
    factor = 1/sp.sqrt(1+y**(-3))-1
    check("negative minimum integration by parts",
          2*sp.sqrt(y)*sp.diff(factor, y)-3*y**sp.Rational(-7, 2)/(1+y**(-3))**sp.Rational(3, 2))
    g1, g2 = sp.symbols("g1 g2", positive=True)
    Gvals = {1: g1, 2: g2, 3: sp.sqrt(pi), 4: 2*pi/(sp.sqrt(3)*g2),
             5: 2*pi/g1, 6: sp.Integer(1)}
    for j in (7, 8, 9):
        Gvals[j] = sp.Rational(j-6, 6)*Gvals[j-6]

    def beta(i, j):
        return Gvals[i]*Gvals[j]/Gvals[i+j]

    p_plus, q_plus = beta(1, 3)/3, -2*beta(5, 3)/3
    p_minus = (beta(2, 3)+beta(2, 1))/3
    q_minus = -beta(4, 3)/3-beta(5, 4)
    check("p ratio", p_minus-sp.sqrt(3)*p_plus)
    check("q ratio", q_minus-sp.sqrt(3)*q_plus)
    check("inner multiplier coefficient", 4*p_plus*q_plus/alpha**2+4*sp.sqrt(3)*pi)
    check("outer multiplier coefficient", 4*p_minus*q_minus/alpha**2+12*sp.sqrt(3)*pi)
    print("Duffing multiplier coefficients, ordinary minima:",
          sp.N(4*sp.sqrt(3)*pi, 14), sp.N(12*sp.sqrt(3)*pi, 14))


def variations():
    """An explicit rank test for the Duffing example with m=1.

    Check the derivative in C by expanding C(B+t*p) for three directions.
    This finite example complements the kernel argument for arbitrary order.
    """
    qlog = sp.cancel(sp.diff(R, z)/(2*R))
    rows = []
    for j in (2, 3, 4):
        a = z**j*(L-z)
        p = sp.cancel(sp.diff(a, z)+qlog*a)
        check(f"balance for direction {j}", moment(R*p))
        varied_N = integral((B+t*p)*(A+t*a), z, 0, z)-(A+t*a)**2/2
        derivative_N = integral(2*qlog*A*a, z, 0, z)
        check(f"first variation of N, direction {j}",
              sp.diff(varied_N, t).subs(t, 0)-derivative_N)
        derivative_C = sp.diff(moment((B+t*p)*varied_N), t).subs(t, 0)
        check(f"first variation of C, direction {j}",
              derivative_C-moment(p*N+B*derivative_N))
        rows.append([sp.cancel(v/(two*pi)) for v in (moment(p), moment(W*p), derivative_C)])
    determinant = sp.Matrix(rows).det()
    check("variation determinant", determinant+sp.Rational(10736, 55801305))
    # Coefficient of z^(-1/2)/alpha of the third kernel, for general b.
    b0 = sp.Symbol("b0", positive=True)
    A0, N0 = 2*b0/5, 3*b0**2/25
    lead = sp.Rational(3, 2)*(2*N0-A0**2)+3*A0*(2*b0)
    check("third kernel", lead-63*b0**2/25)
    print("Duffing determinant of (F, D, dC) divided by (sqrt(2)*pi)^3 =", determinant)


def vanishing_part():
    """Check the residue in Appendix B in two ways, and the two signs at m=9."""
    b0, b1, force = sp.symbols("b0 b1 phi1", nonzero=True)
    y1 = 3*force/8
    # First Taylor polynomials of B, Y0 and g=B/Y0. At each power the
    # numerator of h integrates v^(3/2+j) on [0,1].
    y0 = alpha*(1+y1*z)
    g = (b0+b1*z)/y0
    prod = sp.Poly((b0+b1*z)*y0, z)
    h = sum(2*prod.nth(j)*z**j/(5+2*j) for j in range(3))/y0**2
    U = -2*g.subs(z, 0) + 2*sp.diff(g, z).subs(z, 0)*z
    derivative = sp.diff(g*(U-h), z).subs(z, 0)
    check("next logarithmic coefficient", derivative-18*b0*b0*(force-2*b1/b0)/35)
    # Also use the primitive A determined by BQ and extract the residue.
    a = 2*b0*z/5 + 2*(b1-2*b0*y1/5)*z**2/7
    residue = -sp.diff((b0+b1*z)*sp.cancel(a/z)/y0**2, z).subs(z, 0)
    check("residue at z=0", residue-derivative)
    Y = 3*r*r-2
    w = (1-Y)*two*r
    check("J1 for arbitrary slope",
          integral(6*r*(b1*Y*w+b0*(Y**2-1)*(5-Y**2)/(4*w)), r, 0, 1)
          +(12*b1+6*b0)*two/7)
    families = [
        ("minus", 1+3*z-17*z**2/2+4*z**3,
         z*(3*z-4)*(20*z**2-27*z-9)/90, sp.Rational(1928, 492075),
         sp.Rational(85, 243), -7),
        ("plus", 1-z+18*z**2-93*z**3/2+27*z**4,
         z*(3*z-4)*(540*z**3-425*z**2-6*z-42)/420, sp.Rational(236911, 16074450),
         sp.Rational(79, 162), 1),
    ]
    for label, P, aux, c, d0, sign in families:
        check(f"balance {label}", moment(P*R))
        check(f"A {label}", (sp.diff(aux, z)-P)*R+aux*sp.diff(R, z)/2)
        local_N = integral(P*aux, z, 0, z)-aux**2/2
        check(f"C {label}", moment(P*local_N)-two*pi*c)
        check(f"D {label}", moment(P*W)-two*pi*d0)
        check(f"F {label}", moment(P))
        check(f"sign {label}", -1-2*sp.diff(P, z).subs(z, 0)-sign)
        J = 12*two/5
        coef = 18*J*sign*(c/d0)**sp.Rational(5, 4)/(35*two*pi*d0)
        print(f"{label} example, C and D in units sqrt(2)*pi: {c}, {d0}; "
              f"F = 0, next coefficient = {sp.N(coef, 15)}")


def logarithm_propagation():
    """A second calculation of the order-six logarithm after F = Gamma = 0.

    Use s=r*t, beta=lambda*t. Only odd powers of beta are retained at
    the turn. No individual value for either integration constant is used.
    """
    lam = sp.Symbol("lambda")
    K, K3, K4, H4, H6 = sp.symbols("K K3 K4 H4 H6")
    I0, I1, I2, Iu, J1, J2, Ju = sp.symbols("I0 I1 I2 Iu J1 J2 Ju")
    s, v = r*t, lam*t
    H = K*s**2+K3*s**3+K4*s**4
    # Local energy terms from the recurrence.
    local = (v**2*H + v**3*(H*I0+K*s**4*Iu)
             + v**4*s**2*(K*(I1+I0**2/2)+H4)
             + v**5*s**2*(K*(I2+I0*I1+I0**3/6)+H4*I0)
             + v**6*H6 + v**7*H6*I0)
    # First term of the far time integral is -I0 by F = 0.
    exponent = v*(-I0 + v*J1 + v**2*J2 + s**2*Ju)
    far = sum(exponent**j/sp.factorial(j) for j in range(4))
    odd = (local*far-(local*far).subs(lam, -lam))/2
    expected = K*(v**3*s**4*(Iu+Ju)+v**5*s**2*(I2+J2))
    errors = sp.Poly(odd-expected, t)
    for j in range(4, 8):
        check(f"odd propagation, total degree {j}", errors.nth(j))


def third_moment(poly):
    """Finite part of poly/Q^3 divided by sqrt(2)*pi, with independent cutoffs."""
    p = sp.Poly(sp.expand(poly), z)
    total, weight = 0, sp.Integer(-2)
    for m in range(5, p.degree()+1):
        total += p.nth(m)*weight
        weight *= L*(m-sp.Rational(7, 2))/(m-4)
    return sp.factor(total)


def double_zero():
    """Check the entire one-parameter family and the two signs at m=12."""
    w = sp.Symbol("w")
    weight = 1-z/2+w*z**2-(w+sp.Rational(51, 2))*z**3+189*z**4/8
    a = z*(3*z-4)*(405*z**3-(20*w+15)*z**2-18*z-36)/360
    n = integral(weight*a, z, 0, z)-a**2/2
    check("balance w", moment(weight*R))
    check("A w", (sp.diff(a, z)-weight)*R+a*sp.diff(R, z)/2)
    check("F w", moment(weight))
    check("Gamma w", -1-2*sp.diff(weight, z).subs(z, 0))
    c = moment(weight*n)/(two*pi)
    d0 = moment(weight*W)/(two*pi)
    check("C w", c-(-13520*w**2+492306*w-4100319)/9447840)
    check("D w", d0-(129-w)/243)
    poly = weight*(d0*(a**2-n)+c*W)
    # Antiderivatives z^j/Q have zero constant at each end. This checks
    # every moment used in poly by integration by parts and fixes the
    # free normalization independently by cancellation with Q^2.
    for j in range(-2, sp.degree(poly, z)-2):
        numerator = j*z**(j-1)*R-z**j*sp.diff(R, z)/2
        check(f"third moments, derivative j={j}", third_moment(sp.cancel(numerator)))
    for j in range(sp.degree(poly, z)-3):
        check(f"third moments, Q^2 j={j}",
              third_moment(z**j*R)-moment(z**j)/(two*pi))
    d_xi = third_moment(poly)
    cubic = 2366000*w**3-60294900*w**2-110945259*w+6893279361
    check("D Xi cubic", d_xi-cubic/992023200)
    print("D Xi(k^2)/(2*pi^2) =", d_xi)
    for val, target, coefficient in [
        (15, -sp.Rational(20119, 56700), sp.Rational(1624750083, 7682080000)),
        (22, sp.Rational(462920063, 992023200),
         -sp.Rational(86442452124179, 333407702880000))
    ]:
        check(f"D Xi w={val}", d_xi.subs(w, val)-target)
        predicted = (-sp.Rational(12, 5)*c*d_xi/d0**3).subs(w, val)
        check(f"sixth-order logarithm w={val}", predicted-coefficient)
        print(f"w = {val}, D Xi/(2*pi^2) = {target}, "
              f"sixth-order log coefficient = {sp.N(predicted, 15)}")


if __name__ == "__main__":
    C, D, F = loop()
    J, J1 = saddle(D, F)
    K, I = inner()
    k, Li = polynomial(C, D, F, J, J1, K, I)
    time_constant(k, D, Li)
    multiplier_terms()
    variations()
    vanishing_part()
    logarithm_propagation()
    double_zero()
    print(f"All {len(CHECKED)} symbolic identities passed.")

