"""Optional independent check of both distances at epsilon = 1e-8.

The independent variable is position. Positive speed w satisfies
w w' = G + beta B w, with beta = +/- epsilon according to the direction
of motion. Match at an interior section, starting from zero speed at
both ends. This script imports no other program from the paper. All
truncation and resolution checks here are numerical, not interval bounds.
"""
from dataclasses import dataclass

from gmpy2 import const_pi, get_context, log, mpfr, sqrt


@dataclass(frozen=True)
class Scheme:
    bits: int
    degree: int
    step: str
    last_term: str
    section: str
    saddle_divisor: int
    turn_divisor: int


STANDARD = Scheme(268, 64, "0.215", "1e-49", "1", 25, 250)
REFINED = Scheme(326, 78, "0.198", "1e-60", "0.87", 35, 360)


def force(z, u):
    """Coefficients of G(z + x) in ascending degree."""
    v = 1-z
    a, b = z*z-u*v*v, 2*(z+u*v)
    return v*a, v*b-a, v*(1-u)-b, u-1


def square_part(w, n, first):
    """Coefficient n of w^2 with both indices at least first."""
    value = sum((w[i]*w[n-i] for i in range(first, (n+1)//2)), mpfr(0))
    middle = w[n//2]**2 if n % 2 == 0 and n >= 2*first else 0
    return 2*value+middle


def elapsed(w, h):
    """Absolute value of the integral to h of the reciprocal series."""
    inv = [1/w[0]]
    for n in range(1, len(w)):
        inv.append(-sum(w[i]*inv[n-i] for i in range(1, n+1))/w[0])
    val = mpfr(0)
    for j in range(len(w), 0, -1):
        val = val*h+inv[j-1]/j
    return abs(val*h)


def velocity(series, h):
    value = series[-1]
    for a in reversed(series[:-1]):
        value = value*h+a
    if not value > 0:
        raise ArithmeticError("nonpositive speed")
    return value


def secant(fun, x, y, tolerance):
    a, b = fun(x), fun(y)
    for _ in range(20):
        if abs(b) < tolerance:
            return y
        nxt = y-b*(y-x)/(b-a)
        x, y, a, b = y, nxt, b, fun(nxt)
    raise ArithmeticError("secant failed to meet the residual condition")


class PositionSolver:
    def __init__(self, scheme):
        self.scheme = scheme
        self.e = e = mpfr("1e-8")
        self.k = k = 1/sqrt(mpfr(204))
        self.base = e**2/204
        D = 17*sqrt(mpfr(2))*const_pi()/81
        self.small = -5*e**3*log(e)/(1836*D)
        self.large = 2*sqrt(mpfr(2))*(k*e)**2*sqrt(k*e)/D
        self.q = mpfr(scheme.section)
        self.tol = mpfr(scheme.last_term)
        self.step = mpfr(scheme.step)
        self.max_gap = mpfr(0)

    def launch(self, z, u, beta, sign, saddle, timed):
        """Take the first step in a regular local coordinate t >= 0."""
        G, B = force(z, u), mpfr(5)/6-z
        d = sqrt(u)
        if saddle:
            # z(t) = z + sign*t. The positive slope solves a quadratic.
            if abs(G[0]) > mpfr("1e-85") or timed:
                raise ArithmeticError("invalid saddle data")
            k = (sign*beta*B+sqrt((beta*B)**2+4*G[1]))/2
            w = [mpfr(0), k]
            for n in range(2, self.scheme.degree+1):
                value = (sign**(n+1)*G[n] if n <= 3 else 0)-beta*w[n-1]
                value -= (n+1)*square_part(w, n+1, 2)/2
                w.append(value/((n+1)*k-sign*beta*B))
            h = d/self.scheme.saddle_divisor
            return z+sign*h, velocity(w, h), mpfr(0)

        # z(t) = z + sign*t^2. The initial zero is simple in t.
        if not sign*G[0] > 0:
            raise ArithmeticError("turn on the wrong side")
        k = sqrt(2*sign*G[0])
        w = [mpfr(0), k]
        for n in range(2, self.scheme.degree+1):
            value = 2*sign*beta*B*w[n-1]
            if n >= 3:
                value -= 2*beta*w[n-3]
            if n % 2 == 1 and n <= 7:
                value += 2*sign**((n+1)//2)*G[(n-1)//2]
            value -= (n+1)*square_part(w, n+1, 2)/2
            w.append(value/((n+1)*k))
        length = abs(z-d/(1+d)) if sign > 0 else mpfr("0.4")
        h = sqrt(length/self.scheme.turn_divisor)
        time = 2*elapsed(w[1:], h) if timed else mpfr(0)
        return z+sign*h*h, velocity(w, h), time

    def leg(self, start, end, u, beta, saddle=False, timed=False):
        """Integrate the speed to the section. Return kinetic energy and time."""
        sign = 1 if end > start else -1
        z, w, time = self.launch(start, u, beta, sign, saddle, timed)
        d, order = sqrt(u), self.scheme.degree
        for _ in range(1800):
            G, B = force(z, u), mpfr(5)/6-z
            limit = self.step*w/(sqrt(abs(G[1])+abs(z)+d)+abs(G[0]/w))
            h = sign*min(abs(end-z), limit, abs(z-start)/8)
            coeff = [w]
            # Integrate (w^2/2)' = G + beta*B*w coefficient by coefficient.
            for j in range(1, order+1):
                term = (G[j-1] if j <= 4 else 0)+beta*B*coeff[-1]
                if j > 1:
                    term -= beta*coeff[-2]
                coeff.append((term/j-square_part(coeff, j, 1)/2)/w)
            while max(abs(coeff[j]*h**j) for j in range(order-2, order+1)) > self.tol*w:
                h /= 2
            if not abs(h) > mpfr("1e-47"):
                raise ArithmeticError("step too small")
            if timed:
                time += elapsed(coeff, h)
            w = velocity(coeff, h)
            if abs(h) == abs(end-z):
                return w*w/2, time
            z += h
        raise ArithmeticError("section missed")

    def small_turn(self, u):
        # On the extra excursion, match the two negative velocities at z=0.
        d = sqrt(u)
        energy = self.leg(d/(1+d), mpfr(0), u, -self.e, saddle=True)[0]

        def residual(t):
            return (self.leg(d*t, mpfr(0), u, -self.e)[0]-energy)/d**3

        return d*secant(residual, mpfr("-2.0001"), mpfr("-2.0009"), mpfr("1e-30"))

    def match(self, u, minimum=None, outer=False, timed=False):
        """Eliminate the large turn using the sum of the two mismatches.

        At a connection, the negative velocity ends at the saddle. The
        positive one starts at the saddle (inner) or at the small turn
        (outer). For a cycle the two speeds start at the same minimum.
        """
        d = sqrt(u)
        connection = minimum is None
        minus = d/(1+d) if connection else minimum
        plus = self.small_turn(u) if connection and outer else minus
        pa, ta = self.leg(plus, self.q, u, self.e, connection and not outer, timed)
        pb, tb = self.leg(minus, self.q, u, -self.e, connection, timed)
        data = {}

        def average(turn):
            p, t1 = self.leg(turn, self.q, u, self.e, timed=timed)
            q, t2 = self.leg(turn, self.q, u, -self.e, timed=timed)
            data[turn] = (pa-p)-(pb-q), ta+tb+t1+t2
            return ((pa-p)+(pb-q))/2

        turn = secant(average, mpfr(4)/3, mpfr("1.33333333333332"), mpfr("1e-50"))
        return data[turn]

    def connection(self, outer):
        def residual(x):
            gap, _ = self.match(self.base+self.large*x, outer=outer)
            return gap/(self.e*self.large)

        initial = mpfr(2 if outer else 1)
        x = secant(residual, initial, initial+mpfr("0.01"), mpfr("1e-20"))
        return self.base+self.large*x

    def period(self, u, initial):
        d = sqrt(u)

        def residual(a):
            return self.match(u, minimum=d*a)[0]/(self.e*self.large)

        root = secant(residual, *map(mpfr, initial), mpfr("1e-18"))
        gap, time = self.match(u, minimum=d*root, timed=True)
        self.max_gap = max(self.max_gap, abs(gap))
        return sqrt(2*self.k*self.e)*time

    def crossing(self, ui, uo, first):
        if first:
            unit = self.small
            left, right = mpfr("1.25"), mpfr("1.90")
            a, b = ("1.04", "1.08"), ("-2.0006", "-2.0010")
        else:
            unit = self.large
            left, right = mpfr("16.5"), mpfr("18.5")
            a, b = ("5", "5.05"), ("-4.1", "-4.2")
        data = {}

        def ratio_error(x):
            if not left <= x <= right:
                raise ArithmeticError("secant left test interval")
            ti = self.period(ui-x*unit, a)
            to = self.period(uo+x*unit, b)
            data[x] = ti, to/ti-2
            return data[x][1]

        root = secant(ratio_error, left, right, mpfr("1e-17"))
        if not data[left][1]*data[right][1] < 0:
            raise ArithmeticError("no sign change")
        ti, error = data[root]
        print(f"  root {1 if first else 2}  {root:.14f}   {ti:.12f}   {abs(error):.3e}",
              flush=True)
        return root, ti

    def run(self):
        print(f"{self.scheme.bits} bits, degree {self.scheme.degree}, section {self.q:.2f}",
              flush=True)
        ui, uo = self.connection(False), self.connection(True)
        if not 0 < ui < uo:
            raise ArithmeticError("connection order")
        ci, co = [(u-self.base)/self.large for u in (ui, uo)]
        print(f"  connections in units d2 from k^2 e^2: {ci:.16f}  {co:.16f}")
        print("          distance/unit      scaled T_i        |ratio-2|", flush=True)
        x1, t1 = self.crossing(ui, uo, True)
        x2, t2 = self.crossing(ui, uo, False)
        print(f"  largest final difference of kinetic mismatches {self.max_gap:.3e}",
              flush=True)
        return ci, co, x1, x2, t1, t2


def main():
    results = []
    for scheme in (STANDARD, REFINED):
        with get_context().copy() as ctx:
            ctx.precision = scheme.bits
            results.append(PositionSolver(scheme).run())
    with get_context().copy() as ctx:
        ctx.precision = REFINED.bits
        if not all(abs(a-b) < mpfr("1e-12") for a, b in zip(*results)):
            raise ArithmeticError("resolution check failed")
        # The time-based results are used only after both independent solves.
        expected_connections = ("1.0000724861233329", "2.0033859864220655")
        if tuple(f"{x:.16f}" for x in results[1][:2]) != expected_connections:
            raise ArithmeticError("disagreement with connection() from close.py")
        expected = ("1.59773026117", "17.66734527098", "12.84998835", "3.78266427")
        displayed = tuple(f"{x:.11f}" for x in results[1][2:4])
        displayed += tuple(f"{t:.8f}" for t in results[1][4:])
        if displayed != expected:
            raise ArithmeticError("disagreement with pairs.py at displayed precision")
    print("Both connections agree with close.py to 16 decimal places in d2 units.")
    print("Both distances and both inner times agree with pairs.py at displayed precision.")


if __name__ == "__main__":
    main()
