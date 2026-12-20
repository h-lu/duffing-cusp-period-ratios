"""Numerical estimates of both distinguished points of the limiting ratio.

Rational bounds are in bounds.py. Here we use complete elliptic integrals
for the solve and direct integrals of time, its derivative and work for a check.
"""
from mpmath import mp


def at_turn(n, a):
    """Return v, p(v), dp/dv, A(v) as in Section 8 and Appendix C."""
    g = 1 if n == 1 else -2
    v = g*(2-3*a+a**3)/4
    B = 3*(a*a-1)
    m = (2-3*a/mp.sqrt(B))/4
    C = 4*mp.sqrt(3)/(n*mp.root(B, 4))
    K = mp.ellipk(m)
    dK = mp.diff(mp.ellipk, m)
    p = C*K
    dp = 4*C/(g*B)*(9/(4*B*mp.sqrt(B))*dK-3*a*K/(2*B))
    A = g-v*(v-g)*dp
    return v, p, dp, A


def direct(n, a):
    """Differentiate after translation by the turn. Subtract work at equal y."""
    g = 1 if n == 1 else -2
    a0 = 1 if n == 1 else -2
    alpha = mp.sqrt(mp.mpf(2)/3)
    B = 3*(a*a-1)

    # Put y=a+t^2 to remove the singular initial point.
    def factor(t):
        return mp.sqrt(t**4+3*a*t**2+B)

    C = 4*mp.sqrt(3)/n
    p = C*mp.quad(lambda t: 1/factor(t), [0, 1, 3, mp.inf])
    pa = -C*mp.quad(lambda t: (3*t**2+6*a)/(2*factor(t)**3), [0, 1, 3, mp.inf])
    dp = pa*4/(g*B)

    # A is the work relative to the saddle, in units of J.
    # On the common tail rationalize the difference of the two speeds.
    def speed0(y):
        return alpha*abs(y-1)*mp.sqrt(y+2)

    if n == 1:
        extra = -mp.quad(speed0, [1, a])
        tmin = mp.mpf(0)
        breaks = [0, 1, 3, mp.inf]
    else:
        tmin = mp.sqrt(a0-a)
        extra = mp.quad(lambda t: 2*alpha*t**2*factor(t), [0, tmin])
        breaks = [tmin, mp.sqrt(1-a), 3, mp.inf]

    gap = a-a**3/3-mp.mpf(2)/3

    def difference(t):
        y = a+t*t
        # y>=a0 mathematically. The lower-limit transformation may round down.
        total = alpha*t*factor(t)+speed0(max(a0, y))
        return 4*t*gap/total

    work = extra+mp.quad(difference, breaks)
    sign = -1 if n == 1 else 1
    return p, dp, sign*5*work/(12*mp.sqrt(2))


def solve(places, verify=False):
    with mp.workdps(places):
        def residual(x, y):
            _, pi, _, ai = at_turn(1, x)
            _, po, _, ao = at_turn(2, y)
            return pi-po, ai-ao

        x, y = mp.findroot(residual, (5, -4))
        tol = mp.power(10, -places+14)
        if x <= 1 or y >= -2 or max(map(abs, residual(x, y))) > tol:
            raise ArithmeticError("elliptic solve failed")
        vi, pi, di, ri = at_turn(1, x)
        vo, po, do, ro = at_turn(2, y)
        # The common factor h0*p in both derivatives cancels here.
        chi = do/(do-di)
        if not (mp.mpf("17.669") < ri < mp.mpf("17.670") and chi > 1 and vi > vo > 0):
            raise ArithmeticError("unexpected limit point")
        if verify:
            for n, turn, vals in [(1, x, (pi, di, ri)), (2, y, (po, do, ro))]:
                other = direct(n, turn)
                error = max(abs(u-v) for u, v in zip(vals, other))
                if error > tol:
                    raise ArithmeticError(f"direct quadrature discrepancy {error}")
        return x, y, ri, pi, chi


def peak(places, verify=False):
    with mp.workdps(places):
        def residual(x, y):
            _, pi, _, ai = at_turn(1, x)
            _, po, _, ao = at_turn(2, y)
            # Differentiate in the turn coordinates, including dv/da.
            di = mp.diff(lambda t: at_turn(1, t)[1], x)*4/(3*x*x-3)
            do = mp.diff(lambda t: at_turn(2, t)[1], y)*(-2)/(3*y*y-3)
            return di/pi**2-do/po**2, ai-ao

        x, y = mp.findroot(residual, (mp.mpf("1.5"), mp.mpf("-2.044")))
        tol = mp.power(10, -places+14)
        if x <= 1 or y >= -2 or max(map(abs, residual(x, y))) > tol:
            raise ArithmeticError("peak solve failed")
        vi, pi, di, ri = at_turn(1, x)
        vo, po, do, ro = at_turn(2, y)
        value = 2*po/pi
        if not (mp.mpf("0.26247") < ri < mp.mpf("0.26248") and
                mp.mpf("2.1689") < value < mp.mpf("2.1690")):
            raise ArithmeticError("unexpected location of the limiting maximum")
        if verify:
            for n, turn, vals in [(1, x, (pi, di, ri)), (2, y, (po, do, ro))]:
                other = direct(n, turn)
                error = max(abs(u-v) for u, v in zip(vals, other))
                if error > tol:
                    raise ArithmeticError(f"peak quadrature discrepancy {error}")
        # The peak is stationary, so the two log derivatives must agree.
        g = -di/(mp.mpf(5)/36*pi**2)
        if abs(g+do/(mp.mpf(5)/36*po**2)) > tol:
            raise ArithmeticError("stationarity check failed")
        root_k = 1/mp.root(204, 4)
        h = 81*root_k/(17*mp.pi)
        ei, eo = x-x**3/3, y-y**3/3
        drift = 5*h/2*((1-ri)**2+(2+ri)**2)-mp.pi*root_k/2*(ei+eo)
        S = value*(g*drift-h*(1+2*ri)/2)
        if not mp.mpf("5.28") < S < mp.mpf("5.29"):
            raise ArithmeticError("unexpected polynomial correction")
        return x, y, ri, value, 2*do/(mp.mpf(5)/36*po*pi), g, S


if __name__ == "__main__":
    low = solve(50, verify=True) + peak(50, verify=True)
    high = solve(80, verify=True) + peak(80, verify=True)
    with mp.workdps(80):
        if max(abs(x-y) for x, y in zip(low, high)) > mp.mpf("1e-36"):
            raise ArithmeticError("elliptic solutions disagree")
        print("Cubic travel times. Elliptic solution and direct quadrature at 50 and 80 digits.")
        labels = ("inner a at r_*", "outer a at r_*", "r_*", "time per passage", "chi",
                  "inner a at r_m", "outer a at r_m", "r_m", "M_*", "2 f_o' / f_i",
                  "g at r_m", "polynomial S")
        for name, value in zip(labels, high):
            print(f"{name:>18}   {mp.nstr(value, 30)}")
