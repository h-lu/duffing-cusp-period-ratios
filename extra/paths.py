"""Sample three small-distance paths with the time integrator in reproduce/."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reproduce"))
from gmpy2 import const_pi, expm1, get_context, log, mpfr, sqrt
from close import connection
from cycles import solve_closed
from turns import STANDARD, REFINED

def sample(n, scheme):
    e = mpfr(10)**(-n)
    k = 1/sqrt(mpfr(204))
    b = mpfr(5)/6
    D = 17*sqrt(mpfr(2))*const_pi()/81
    c = 2*sqrt(mpfr(2))*k**(mpfr(5)/2)/D
    unit = c*e**(mpfr(5)/2)
    tight = unit*e**2
    ui, ci = connection(e, False, tight, scheme)
    uo, co = connection(e, True, tight, scheme)
    assert 0 < ui < uo
    def contraction(u):
        d = sqrt(u)
        tr = e*(b-d/(1+d))
        return (sqrt(tr*tr+8*d/(1+d))-tr)/2
    print('n', n,'bits',scheme.bits,'ratio of contracting rates',
          f'{contraction(ui)/contraction(uo):.14f}', 'max scaled mismatch', f'{max(ci,co):.2e}')
    rows = []
    for theta in map(mpfr, ['0.25', '1', '2']):
        delta = unit*e**theta
        H = log(e**(mpfr(5)/2)/delta)
        Ti, To = None, None
        def initial(outer):
            t = H+min(H,-log(e)/2) if outer else H
            z = 2*D*delta/(k**3*e**2)/(-expm1(-b*sqrt(e/(2*k))*t))
            return z if outer else sqrt(z)
        assert min(ui-delta, uo+delta)>0
        for err in (ui-(ui-delta),uo+delta-uo):
            assert abs(err/delta-1)<mpfr("1e-25")
        inner = solve_closed(e, ui-delta, False, initial(False), scheme)
        outer = solve_closed(e, uo+delta, True, initial(True), scheme)
        Ti, To = inner.period, outer.period
        ratio = To/Ti
        diff = sqrt(2*k*e)*(To-2*Ti)
        rows.extend((ratio, diff))
        print(f'  theta={theta:.2f}   ratio={ratio:.12f}   scaled diff={diff:.12f}   max residual={max(inner.residual,outer.residual):.2e}')
    return rows

for n in (8, 12, 16):
    samples = []
    for scheme in (STANDARD, REFINED):
        with get_context().copy() as ctx:
            ctx.precision = scheme.bits
            samples.append(sample(n,scheme))
    with get_context().copy() as ctx:
        ctx.precision = REFINED.bits
        error = max(abs(a-b) for a,b in zip(*samples,strict=True))
        print('max resolution difference',f'{error:.2e}')
        assert error < mpfr("1e-12")
