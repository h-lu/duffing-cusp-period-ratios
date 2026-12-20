"""Independent check of the limiting profile in Sect. 8, using the solution
of (8.14) analytic at the inner ordinary value v=1.
The ODE and the action relation are mathematical inputs from the paper.
"""
from flint import acb, arb, ctx, fmpq
ctx.prec = 200
h = arb(5)/36
a = arb(1)/6
b = arb(5)/6
twopi = 2 * arb.pi()

def times(v, gamma):
    # We use exact dyadic v, hence real arguments, even on the outer cut.
    z = acb(1-arb(v)/gamma)
    p = twopi * z.hypgeom_2f1(a, b, 1, abc=True).real
    dp = -twopi * h/gamma * z.hypgeom_2f1(a+1, b+1, 2, abc=True).real
    area = gamma-arb(v)*(arb(v)-gamma)*dp
    return p, area

def invert(r, gamma):
    lo, hi = fmpq(0), fmpq(1)
    while times(hi, gamma)[1] < r:
        hi *= 2
    assert times(hi, gamma)[1] > r
    for _ in range(100):
        mid = (lo+hi)/2
        area = times(mid, gamma)[1]
        if area < r:
            lo = mid
        elif area > r:
            hi = mid
        else:
            raise ArithmeticError('undecided area')
    pl, al = times(lo, gamma)
    ph, ah = times(hi, gamma)
    assert al < r < ah and ph < pl
    p = pl.union(ph)
    v = arb(lo).union(arb(hi))
    slope = (r-gamma)/(v*(v-gamma)*p*p)
    return p, slope

def evaluate(x):
    r = arb(x)
    pi, di = invert(r,1)
    po, do = invert(r,-2)
    Q = 2*po/pi
    print(x, 'ratio', Q.str(25), 'h*Q\'/Q', (di-do).str(13))
    return Q, di-do, pi, po

q1,d1,i1,o1 = evaluate('0.26247761169532045')
q2,d2,i2,o2 = evaluate('0.26247761169532046')
assert d1 > 0 > d2
print('peak height by time monotonicity', (2*o2/i1).union(2*o1/i2).str(18))
left = evaluate('17.66919227617621026')
right = evaluate('17.66919227617621027')
assert left[0] > 2 > right[0]
print('Checked slope and level brackets.')
