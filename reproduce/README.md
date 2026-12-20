# Computational methods and checks

[Paper](../duffing.pdf) · [Setup and commands](../README.md) · [Main output](results.txt)

The paper proves the existence and asymptotic results. The scripts check finite identities and compare the formulas with trajectories at specified positive parameter values. The main trajectory solvers start without saved roots or orbit data. The optional DOP853 comparison uses two printed, rounded distances and recomputes the initial section points. The figure check compares new coordinates with the supplied TikZ source.

All commands in this guide start in the directory containing [reproduce.py](../reproduce.py). With the dependencies installed, run the following to compare the main calculation with the supplied output.

~~~sh
log=$(mktemp)
python3 -B reproduce.py all > "$log" && cmp "$log" reproduce/results.txt
~~~

The first two lines describe the PDF build. A different TeX installation may produce a different binary even when the document renders correctly. The command `python3 -B reproduce.py exact` runs only the exact checks and rational enclosures. To compare all seven supplementary outputs, run `python3 -B extra/run.py`.

In the output, `e` stands for $\varepsilon$, the column `n` means $\varepsilon=10^{-n}$, and $\mathcal L=\log(1/\varepsilon)$. The independent variable for a graph of parameters is always stated below. The period is measured in the time of (1.1).

## Symbolic calculations

[coefficients.py](coefficients.py) tests 120 identities by reduction to exact zero in SymPy. A failure raises an exception. The checks cover the following calculations.

- On the Duffing loop they check the change of coordinate, potential, cancellation of the work, the functions $A,N$, the three integrals $C,D,F$, and the polynomial identity used for localization. Positive monomials in the numerator of the moment integral are integrated by recurrence. The constant numerator uses its cut-off primitive.
- At the saddle the signed work is evaluated by a second method. After extracting $z-s$, the remaining square root is a semicircle. Its first two moments give the integer powers through $d^3$. The small lobe gives $J,J_1$ by polynomial integration.
- For the inner boundary they check the coefficient $K$, the antiderivatives and subtractions of Appendix A, and the equation for $\Pi$ modulo $r^4$. Both logarithmic coefficients and the constants in the time calculation are checked.
- For Proposition 7.3 they check the two changes of scale, the elementary subtractions, the saddle coefficients and the beta products. The latter use the gamma recurrence and reflection formulas, leaving $\Gamma(1/6)$ and $\Gamma(1/3)$ as independent symbols.
- For Proposition 9.2 they check a concrete rank calculation with three variations and the leading coefficient of the general third kernel. The proof in the article covers every prescribed finite order.
- In Sections 9.4–9.7 and Appendix B they compute $\Gamma/J$ in (B.14) in two ways. A separate formal multiplication checks cancellation of two integration constants in the odd part through order seven before division by $\varepsilon$, giving the logarithm at order six in (B.2). They evaluate $B_-$ and $B_+$, the whole family $B_w$ and its signs at $w=15,22$. The moments in (9.16) are computed by recurrence. As a separate check, integration of $(z^j/Q)'$ should give finite part zero, and multiplying a numerator by $Q^2$ should recover the moments for $1/Q$. Both checks cover the degrees needed for the quartic calculation.

[degree.py](degree.py) adds 337 exact checks and 61 signs of rational numbers. Together these first two scripts perform 457 exact equality checks and 61 sign tests. Some are algebraic identities in free parameters. Others are individual tests at specified indices or rational arguments.

- For low degrees the script checks the balance and finite parts, two moment determinants and the quadratic formula for $C$. It constructs (9.18) with free $w,v$, computes $A,N$ and both residues in (9.4), and checks (9.17) and (9.19). It also computes $\mu_2,f_4$ in the cases after (9.20), and the effect of adding $z^4$ to $W$.
- For the quintic exclusion, `S` in the function `sign_table` denotes $S_5$ of Section 9.7. The script checks by substitution the solutions of the two successive linear equations in (9.20). It forms $P_6,P_7$ from the integrals and tests every sign in the sign table in Section 9.7. Independently of that grid it isolates all six positive roots of $P_7$ in rational intervals of width at most $10^{-6}$. It checks that these intervals avoid the pole and the zeros of $P_6$, and that $\widehat C<0$ there. The example $v=-200$ uses rational polynomial bounds throughout $205\le w\le206$.
- In Appendix B the checks include the speed and its reciprocal through order three, the substitution in the order-$13/2$ logarithm, cancellation of the two residues at $\zeta=0$ under $\Gamma=0$, and the inverse and linear terms in (B.24)–(B.27). Direct multiplication of two binomial series checks the pairs of coefficients in the proof of (B.22) for $1\le r\le12$. For (9.12) the degree is set to 12. Each monomial $z^i$, $0\le i\le12$, is tested for $m=0,\ldots,6$ in the first class, $r=0,\ldots,3$ in the second and $p=0,1,2$ in the third.

[bounds.py](bounds.py) checks 19 further identities for Sections 8.2–8.6 and Appendix C, bringing the total to **476**. They include the differential identity for the real period integrals, the change from cubic energy to $v$, the two changes of variable in the elliptic integral, the subtraction at a stationary point in Lemma 8.5, and the first corrections on polynomial arcs and at the smaller crossing. Run `python3 -B reproduce/bounds.py` to isolate these checks and the following enclosures.

### Rational enclosures

The same script verifies (C.1) and (C.2) at twelve rational turns. Four are listed in (C.1) and two are used for each of the four rows of (C.2). Every terminating decimal in the input denotes a rational number. Square roots are bounded with integer square roots on a grid of spacing $10^{-24}$. After the Landen substitution, the script uses the first 321 coefficients of the complete elliptic integral (including the constant term) and differentiates that polynomial. It rounds outwards and uses the geometric tail bounds in Appendix C for both functions. The script checks the time inequalities, the brackets in accumulated work and the two signs of the derivative of the limiting ratio. It then bounds the coefficient in (8.21) from the same intervals. No floating-point values enter these inequalities.

The optional script [derivations.py](../extra/derivations.py) gives a narrower enclosure of $S$ in (8.21) from the final turn and time intervals of Appendix C. Monotonicity gives the endpoints of $E_{\rm i}^*+E_{\rm o}^*$ by evaluating $U_0$ at both upper turns for the lower bound and both lower turns for the upper bound. Use the endpoints of $v$ without interval multiplication to bound $v(1-v)$, which increases on the inner interval $0.21885<v<0.21888$. Likewise use the two endpoints of $r$ for $q_{\rm i}^2+q_{\rm o}^2=5+2r+2r^2$. For $\sqrt k$ take the two consecutive multiples of $10^{-32}$ whose fourth powers bracket $1/204$. Using the bounds on $\pi$ from Appendix C, these replacements give $0.5281672414<g<0.5281963199$ and $5.2843411203<S<5.2847771302$ in (8.21).

The tables only locate the points. Existence, simplicity and uniqueness follow from the analytic argument in Section 8. In particular the numerical plot does not count critical points.

These calculations use standard identities, including $\zeta(2)=\pi^2/6$. They do not test uniform error estimates, the limiting arguments, or existence and uniqueness of the orbits.

## Limiting comparison and Figure 3

[universal.py](universal.py) uses `mpmath` at 50 and 80 decimal digits. For the crossing it solves $A_{\rm i}=A_{\rm o}$ and $p_{\rm i}=p_{\rm o}$ in the two turn coordinates, starting at $(5,-4)$. For the maximum it solves $A_{\rm i}=A_{\rm o}$ and $p'_{\rm i}/p_{\rm i}^2=p'_{\rm o}/p_{\rm o}^2$, starting at $(1.5,-2.044)$. The primes are in the separate energy coordinates $v$. The solves use elliptic integrals and (8.15). At each of the four resulting turns the script checks $p,p',A$ by direct quadrature. It sets $y=a+t^2$ before differentiating the time integral and computes the work difference from the saddle orbit by rationalizing the speed difference on the common tail. Thus this test of $A$ need not use (8.15). The residual and integral checks use absolute tolerance $10^{14-p}$ at $p$ working digits. The two lists of numbers must agree within $10^{-36}$.

| Quantity | Numerical value | Meaning |
|---|---:|---|
| $r_*$ | 17.669192276176 | Larger crossing in the limit of (1.11) |
| $\chi$ | 10.433143025110 | Size of the shift in (8.18) in units of $L_{\rm o}$ |
| $r_{\rm m}$ | 0.262477611695 | Maximizer of $Q_T$ |
| $M_*$ | 2.168936070211 | $Q_T(r_{\rm m})$ |
| $2f'_{\rm o}/f_{\rm i}$ | −1.145582375536 | Coefficient in (8.19) before multiplication by $L_{\rm o}/c$ |
| $S$ | 5.284514204813 | Correction in (8.20) at $\eta_{\rm i}=\eta_{\rm o}=0$ |

[ratio_plot.py](ratio_plot.py) inverts the two work integrals at 181 points from $-5$ to $4$ in $\log_{10}r$ with spacing $0.05$. It solves in the log of the distance of each turn from its saddle-level value. A second run halves the spacing and increases the working precision from 42 to 60 decimal digits. At the common nodes and the two marked points both coordinates agree within $10^{-24}$. The largest discrepancy of an added midpoint from linear interpolation on the regular grid is about $5.05\cdot10^{-5}$ in $Q_T$. This is a sampling diagnostic. The output of `python3 -B reproduce/ratio_plot.py --print-tex` is the [coordinate file](../figures/ratio-data.tex). The default mode checks the stored file without writing to it.

## Direct trajectory calculation

The single-branch calculations cover 67 parameter samples. In the order of the first six trajectory programs in `reproduce.py` they contribute 10, 6, 6, 9, 8 and 28 rows. They and the paired calculations described below share the Taylor integrator in [turns.py](turns.py). For $d=\sqrt u$ and $s=d/(1+d)$ the force and potential are
$$
G=(1-z)\{z^2-u(1-z)^2\},\qquad
V=-z^3/3+z^4/4+u\{1-(1-z)^4\}/4 .
$$
The default damping is $B=5/6-z$. A forward shot uses $\varepsilon$. A backward shot reverses velocity and uses $-\varepsilon$. For a shot from the saddle, the code finds the positive-slope invariant graph in $y=z/d$, $w=\dot z/d^{3/2}$ by coefficient comparison in
$$
 w\,dw/dy=G(dy,u)/d^2+(\varepsilon/\sqrt d) B(dy)w .
$$
The starting point is $y=s/d$ plus the seed for a shot into the large lobe or minus the seed for the extra excursion. Time integration then uses the original equation for $z$.

| Resolution | MPFR bits | Taylor degree | Step factor | Seed magnitude |
|---|---:|---:|---:|---:|
| Standard | 384 | 88 | 0.105 | 0.015 |
| Refined | 480 | 104 | 0.083 | 0.009 |
| Standard for `double.py` at $15,22$ | 512 | 112 | 0.084 | 0.012 |
| Refined for `double.py` at $15,22$ | 640 | 132 | 0.068 | 0.007 |
| Standard for `double.py` at the cubic zero | 576 | 128 | 0.077 | 0.008 |
| Refined for `double.py` at the cubic zero | 704 | 144 | 0.063 | 0.006 |

At $(z,v)$ the time step is the step factor divided by $\max(\sqrt{|z|+d},\sqrt[3]{|v|})$. The coefficients of $z(t)$ come directly from the differential equation, using $B(z)\dot z=(\int_0^z B(w)\,dw)'$ in time. Events are either a large turn ($v=0$, $z>1$) or a rising crossing of a specified section. The code takes ten Newton corrections within the step and tests the final event residual in $v$ or $z$ against $2^{12-\mathrm{bits}}$.

Write $E_\pm$ for the potentials at the large turns. For an inner connection both half-orbits leave the saddle towards increasing $z$ in their respective time directions. For an outer connection the forward shot traverses the small lobe. The backward shot is unchanged. Thus $(E_+-E_-)/(2\varepsilon)=\Phi_j$ in the notation of Sections 3 and 5.

With `--refine`, each row is computed at both resolutions. Output is from the standard run. The comparisons below are made before rounding. Both resolutions use the same recurrence. They provide a sensitivity check, with no interval enclosures of truncation or roundoff errors.

## Locating the logarithms

**[turns.py](turns.py)** uses $n=2,4,8,12,16$. Each shot is made at the displayed polynomial part of (1.9) or (1.10), omitting the logarithm. For $p_{\rm i}=4$, $p_{\rm o}=3$, `scaled residual` is
$$
 Y_j=\frac{E_+-E_-}{2D\varepsilon^{p_j+1}}=L_j\mathcal L+O(1).
$$
Here $L_j$ is the coefficient in Theorem 2.1. The sign follows from $\partial_u\Phi_j=-D+O(\sqrt\varepsilon)$. The reported secants divide the successive changes in $Y_j$ by the corresponding changes in $\mathcal L$. The two resolutions must agree within $10^{-12}$ in $Y_j$.

For the last pair the inner slope is $0.038927243167$ against $45/1156\approx0.038927335640$. The outer slope is $0.004380529811$ against $5/(1224D)\approx0.004380864428$. The outer secant for $n=2,4$ even has the opposite sign. A bounded remainder alone gives no error bound tending to zero for a secant with fixed spacing in $\mathcal L$.

**[vanishing.py](vanishing.py)** uses $B_-,B_+$ from Section 9.5 at $n=4,8,12,16$. It takes the corresponding $u=\varepsilon^2\Pi(\sqrt\varepsilon)$, using the coefficients for that damping. With $r=\sqrt\varepsilon$ the reported quantity is
$$
 Y=\frac{E_+-E_-}{2D\varepsilon^5}
   =a_0+r(a_1+L_*\mathcal L)+o(r),\qquad L_*=\Gamma k^{5/2}/D.
$$
The first secant $S_n=(Y_n-Y_{n-4})/(r_n-r_{n-4})$ removes $a_0$. The next column gives $(S_n-S_{n-4})/(4\log 10)$. Applied to $r\mathcal L$ it gives one. The allowed difference between resolutions in $Y$ is $10^{-12}r$. At $n=16$ this diagnostic gives $-0.02865298$ and $0.01014476$, compared with $-0.02865036$ and $0.01015255$. The expansion used here follows by substitution of $\Pi$ into (B.1)–(B.2). Keeping the constant $a_1$ separately is what gives a limit for this diagnostic.

**[double.py](double.py)** uses the quartic damping $B_w$ in (9.14) with three choices of $w$. For $w=15,22$ it takes $n=2,4,\ldots,18$ and uses divided differences of order $s=4$. For the zero $w_*\in(21,22)$ of $\Xi(k^2)$ it takes $n=2,4,\ldots,20$ and $s=5$. The code recomputes $w_*$ at each precision, using 12 Newton steps from 21 on
$$
 \frac{D\Xi(k^2)}{2\pi^2}
 =\frac{2366000w^3-60294900w^2-110945259w+6893279361}{992023200}.
$$
It checks the bracket and an absolute residual at most $2^{12-\mathrm{bits}}$. The symbolic scripts verify this cubic and count one zero on $[15,22]$. Numerically $w_*\approx21.2269452053945824$.

Again the shots start from the saddle at $u=\varepsilon^2\Pi(\sqrt\varepsilon)$ for the chosen damping. By (B.1)–(B.2),
$$
 Y=\frac{E_+-E_-}{2D\varepsilon^5}
 =\sum_{i=0}^s a_i r^i+L_{8+s}\,r^s\mathcal L+o(r^s),
 \qquad r=\sqrt\varepsilon .
$$
Here $L_{12}=K k^2\Xi(k^2)/D$. When this vanishes,
$L_{13}=c(\Upsilon(k^2)+K k^2\Xi'/D)$ by (9.6). The derivative term comes from expanding the order-six term at $\zeta=\Pi(r)=k^2+cr+O(r^2)$. The input uses only the four coefficients of $\Pi$ from the homoclinic expansion.

For $r_n=10^{-n/2}$ the script takes $S_{0,n}=Y_n$ and
$$
 S_{j,n}=\frac{S_{j-1,n}-S_{j-1,n-2}}{r_n-r_{n-2j}},\qquad 1\le j\le s.
$$
The output shows $S_{s,n}$ and $(S_{s,n}-S_{s,n-2})/(2\log 10)$. The latter tends to $L_{8+s}$ in exact arithmetic. Indeed the divided difference of order $s$ removes degrees below $s$ and maps $r^s$ to one. Scaling all $s+1$ nodes by $1/10$ therefore increases the divided difference of $r^s\mathcal L$ by $2\log 10$. The divided difference of $o(r^s)$ is $o(1)$ because the nodes have fixed ratios. Both runs must agree within $10^{-60}$ in $w$ and the analytic target, and within $10^{-12}$ in $Y$, every divided difference and the final slope. These are absolute tolerances.

| Damping parameter | Last $n$ | Computed slope | Analytic coefficient |
|---|---:|---:|---:|
| $15$ | 18 | $0.21123727$ | $0.21149872$ |
| $22$ | 18 | $-0.25940976$ | $-0.25926951$ |
| $w_*$ | 20 | $1.03526539$ | $1.03600506$ |

## Ordinary minima

**[profiles.py](profiles.py)** takes $u=0$ and $u=2k^2\varepsilon^2$ at $n=6,10,14$. Set $l=|u-k^2\varepsilon^2|^{2/5}$ and let $\eta=1$ in the first case and $-1$ in the second. Two trajectories start at rest at $z=\eta l\chi$. The secant method starts at $\chi=0.5,1.2$. It requires $|E_+-E_-|/l^3$ and the last change in $\chi$ both below $10^{-25}$ and a positive integral of $B$ in time. The integrals, as well as the two travel times, are summed over the forward and backward trajectories.

For $\tau_\pm=\tau(\pm 1,0)$ in (6.2), one has
$$
 \tau_+=\frac{2}{3\alpha}\mathrm B(1/6,1/2),\qquad
 \tau_-=\sqrt3\,\tau_+,\qquad
 t_*=\eta\left(\frac{5D}{b\tau_\eta}\right)^{2/5}.
$$
The last equality follows by integrating (6.4) from zero at $P_0=0$. The first two columns of results approach $t_*$ and $\tau_\eta/\sqrt{|t_*|}$ by (6.8). The `difference` column is $\log m/\varepsilon-bT$, with limit $-2\sqrt2\,\pi$. The `next term` column is $T(\log m/\varepsilon-bT+2\sqrt2\,\pi)$, with limits $4\sqrt3\,\pi$ and $12\sqrt3\,\pi$ by (7.14). The four observed quantities must agree to absolute tolerance $10^{-12}$ between resolutions. The last column is the scaled energy mismatch.

## Closed orbits

**[cycles.py](cycles.py)** locates a periodic point by matching two turns. For the inner branch the starting point is $z=s+d\chi$, $v=0$. For the outer branch it is $z=s$, $v=-\sqrt{2d^3\chi}$. The initial energy is $h_0=V(z,u)+v^2/2$. If $I_\pm=\int B(z(t))\,dt$ in positive elapsed time on the two shots, the slope used for Newton iteration is
$$
 \frac{d(E_+-E_-)}{d\chi}
  =\left(\exp(\varepsilon I_+)-\exp(-\varepsilon I_-)\right)
       \frac{dh_0}{d\chi}.
$$
This follows from the section determinant in Lemma 3.1. At a turn with energy coordinate $V$, the determinant is also one since $\det((0,G),(-1/G,0))=1$. The two travel times add to $T$, and $\log m=\varepsilon(I_++I_-)$. The algorithm requires a relative Newton correction below $10^{-17}$, a positive $\log m$ and a closure residual below $10^{-17}$. The residual is $|E_+-E_-|/(d^3\chi^2)$ inside and $|E_+-E_-|/(d^3\chi)$ outside. The last column counts Newton iterations.

The two arcs tested at $n=8,12,16$ are
$$
 u=\varepsilon^2\Pi(\sqrt{\varepsilon}),\qquad
 u=k^2\varepsilon^2+2c\varepsilon^{5/2}+c\varepsilon^{11/4}.
$$
They are polynomial in $t$ for $\varepsilon=t^2$ and $\varepsilon=t^4$, respectively.

- `normalized T` is $R=\mathcal T/\mathcal L$ with $\mathcal T=\sqrt{2k\varepsilon}\,T$. The limits are $3/2$ inside and $1/2$ outside.
- `offset` is $\mathcal T-3\mathcal L/2$ inside and $\mathcal T-\mathcal L/2-2\log\mathcal L$ outside. The theoretical offsets in (2.15) are approximately $2.207871343$ and $6.802394763$.
- `log(m)/(eT)` has limit $5/6$. To test (7.4), the code also shoots backwards from the saddle and from the cycle to $q=1/16$ to measure $x_*=|h-h_c|/d^3$. Here `time error` is $\lambda\sqrt d\,T$ minus the explicit logarithms in (7.4).
- `centered` is $(\log m/\varepsilon-(b-s)T+2\sqrt2\,\pi)/\sqrt d$. Its limit is $6\sqrt2\,n_j$ by (7.13).
- Both resolutions must agree to absolute tolerance $10^{-12}$ in $R$, the offset, $\log(m)/(\varepsilon T)$, the time error and the centered quantity.

At $\varepsilon=10^{-8}$ and $10^{-12}$ the outer values of $R$ are $1.30682$ and $1.04491$. The interval in (1.6) concerns limits, so its upper endpoint places no such restriction at a fixed positive parameter. At $\varepsilon=10^{-16}$ the two values of $R$ are $1.56295$ and $0.91647$. On the outer branch the two corrections in (6.10) still contribute $(2\log\mathcal L)/\mathcal L\approx0.19579$ and $6.80239/\mathcal L\approx0.18464$ to $R$. Together with the limit $1/2$ these give $0.88043$. The remaining difference is about $0.03604$. Using the measured section distance, the differences from (7.4) are about $-1.1\cdot10^{-8}$ and $-6.5\cdot10^{-5}$. These time differences include asymptotic remainders. They are distinct from the numerical closure residual.

## Distances from the actual connections

**[close.py](close.py)** first locates each homoclinic parameter by secants in $u$ applied to the saddle shots. It then changes $u$ by $-\Delta_{\rm i}$ or $+\Delta_{\rm o}$ and solves the closed-orbit problem afresh. It reads no saved roots. The quantity `root check` is $|E_+-E_-|/(2D\varepsilon\Delta_j)$ at the estimated connection. It must fall below $10^{-19}$. The relative change in the requested distance due to adding or subtracting it must stay below $10^{-25}$. The column `orbit check` uses the closure residual defined above.

For both branches at $n=3,4,5$ the distance is
$$
 \Delta_j=\varepsilon^{5/2}\exp\left(-\frac{\sqrt{2k}\log 2}{b\sqrt\varepsilon}\right).
$$
The predicted multiplier limit is $2$. At $n=5$, $\Delta_j\approx5.67\cdot10^{-56}$, and the two multipliers are about $2.04468$ and $2.17900$. For the outer branch at $n=8,12,16$, the `critical` rows use $\Delta_{\rm o}=2 L_{\rm o}\varepsilon^3\mathcal L$. The quantity $\mathcal T-\mathcal L$ is compared with $\log(576^2 k/(8J^2))\approx5.89427$ at the end of Section 7.3.

Here `time error` is $\Lambda_- T$ minus the explicit part of (7.11). The magnitude of the negative eigenvalue $\Lambda_-$ is evaluated at the parameter of the cycle. The comparison between resolutions uses absolute tolerance $10^{-12}$ for this error, the same tolerance relative to $\Delta_j$ for the connection root, and relative tolerance $10^{-12}$ for $T,m,\chi$.

For a smaller numerical test use `python3 -B reproduce/cycles.py --powers 8 --refine`. The precision, step sizes and Newton seeds were tested only for the supplied ranges. Increasing $n$ can erase the distance to the connection in finite precision.

## Equal distances and polynomial pairs

For the comparison alone run `python3 -B reproduce.py comparison`. This runs the Section 8 identities, the Appendix C bounds, the two calculations of the limiting times, the Figure 3 check and [pairs.py](pairs.py) with `--refine`. With `python3 -B reproduce/pairs.py --powers 8 --refine` one can restrict the trajectory comparison to the first row on each scale. The default powers are $n=8,12,16$.

### Two distances for a ratio of two

At each $n$ we first find both homoclinic parameters as in `close.py`. The unit for their residual is the smaller leading distance $d_1$ below. The independent distance units for the two secant searches are
$$
 d_1=(2L_{\rm o}/3)\varepsilon^3\mathcal L,\qquad
 d_2=c\varepsilon^{5/2}.
$$
For either unit $d_j$, the search coordinate $x$ gives $\Delta=x d_j$. The two actual parameter values are $u_{\rm i}-\Delta$ and $u_{\rm o}+\Delta$. Each time the distance changes, we solve again for both closed orbits. The function whose zero is sought is
$$
 \mathcal D_T(\Delta)=\sqrt{2k\varepsilon}\,(T_{\rm o}(\Delta)-2T_{\rm i}(\Delta)).
$$
We use initial trials $1,2$ for the first root and $16,19$ for the second. The signs must be $-,+$ in the first search and $+,-$ in the second. Writing $\nu_0=\sqrt{\varepsilon/k}$, initial guesses for the two orbit coordinates are $\sqrt{4J\nu_0 x/3},\,2J\nu_0 x/3$ at the first root and $4,18$ at the second. Thereafter a positive linear extrapolation from the two most recent closed orbits is used when available. This only sets the Newton starting points.

- The secants must stay within the original interval. The predicted change in $x$ must be below $10^{-12}$ and $|\mathcal D_T|$ below $10^{-14}$. The latter is the `zero check` column. The two trial columns give the signed values at the initial endpoints. `orbit check` is the worst closure residual over all pairs evaluated in that search.
- The two MPFR resolutions must agree to absolute tolerance $10^{-12}$ for the two coordinates, signed trial values, final differences, both scaled times, the two approximations to $\Delta_1/d_1$ and the four additional times described below. For the homoclinic parameters the comparison uses the same tolerance in units of $d_1$.
- The two-term approximation uses $w(0)+w'(0)/\mathcal K$ in (8.22). The implicit approximation uses (8.23) with $t=1/\mathcal K$, eliminates $y_{\rm i}=\sqrt{y_{\rm o}(2J+y_{\rm o})}$, and starts at $y_{\rm o}=2J/3$. It takes 12 Newton steps with a final residual check of $10^{-50}$. Neither approximation is a stopping rule for the trajectory solver.

| $n$ | $\Delta_1/d_1$ | Two terms | Implicit | $\Delta_2/d_2$ |
|---:|---:|---:|---:|---:|
| 8 | 1.59773026117 | 1.58829313372 | 1.58637103915 | 17.66734527098 |
| 12 | 1.39139017948 | 1.39219542248 | 1.39123123730 | 17.66906704197 |
| 16 | 1.29356886927 | 1.29414656686 | 1.29356683098 | 17.66918995394 |

The first column of distance ratios still differs noticeably from one at $n=16$. In particular (8.22) involves an inverse logarithm. The implicit approximation is closer than the two-term approximation at $n=12,16$, and slightly farther away at $n=8$.

### Two approaches to the limiting maximum

At each $n$ we compute two more pairs of closed orbits. The first uses equal distances $r_{\rm m} d_2$ from the computed boundaries. Denote its period ratio by $Q^{\rm eq}$. The point $r_{\rm m}$ maximizes the limiting ratio. These runs do not optimize the finite-parameter ratio. The second pair uses the polynomial parameters of Proposition 8.7 with both cubic coefficients zero, giving $Q^{\rm pol}$. Their distances differ by $-L_{\rm o}\varepsilon^3\mathcal L+O(\varepsilon^3)$, outer minus inner. For both pairs the initial guesses for the closure coordinates are $0.5,0.14$.

The two samples have different first corrections. By (8.12) at $r_{\rm m}$, the coefficient in (8.19) also applies to $Q^{\rm eq}$. In (8.20), $(Q^{\rm pol}-M_*)/\sqrt\varepsilon$ tends to $S>0$. The following samples at positive $\varepsilon$ lie on opposite sides of the limiting maximum.

| $n$ | $Q^{\rm eq}$ | $Q^{\rm pol}$ | $(Q^{\rm pol}-M_*)/\sqrt\varepsilon$ |
|---:|---:|---:|---:|
| 8 | 2.165530767379 | 2.169474015303 | 5.379450915 |
| 12 | 2.168890046807 | 2.168941355671 | 5.285460161 |
| 16 | 2.168935492458 | 2.168936123056 | 5.284523664 |

The last column uses unrounded ratios. For example at $n=16$ division by $\sqrt\varepsilon$ magnifies rounding by a factor of $10^8$. The limit predicted by (8.21) is approximately $5.284514205$.

The final secants use the change from $n=8$ to $16$ divided by $8\log 10$ in each of
$$
 \frac{c}{L_{\rm o}\sqrt\varepsilon}
 \left(r_*-\frac{\Delta_2}{d_2}\right),\qquad
 \frac{c}{L_{\rm o}\sqrt\varepsilon}(Q^{\rm eq}-M_*).
$$
By (8.18) and (8.19) these quantities are linear in $\mathcal L$ up to bounded terms, with slopes $\chi$ and $2 f_{\rm o}'(r_{\rm m})/f_{\rm i}(r_{\rm m})$, respectively. The secants are finite diagnostics. A bounded remainder alone guarantees a vanishing slope error when the spacing in $\mathcal L$ diverges. With fixed spacing, additional control on the remainder would be needed.

### Optional sampling near the finite-parameter peak

Run `python3 -B reproduce/finite_peak.py` to reproduce [a separate check](finite_peak.txt) at $\varepsilon=10^{-8}$. [The program](finite_peak.py) recomputes the homoclinic parameters at each resolution and samples the actual period ratio $Q$ at $r-h,r,r+h$, where $\Delta=r d_2$. Starting at $r=0.27$, use $h=0.04,0.01,10^{-3},10^{-4},10^{-5},10^{-6}$. The next center is the vertex of the quadratic through the current three samples,

$$
 r_{\rm next}=r+\frac{Q(r-h)-Q(r+h)}{2h\,C_h},
 \qquad C_h=\frac{Q(r-h)-2Q(r)+Q(r+h)}{h^2}.
$$

At each stage the program requires $C_h<0$ and $|r_{\rm next}-r|<h$. At the last stage the center value must exceed both neighboring values. The two resolutions must agree to within $10^{-11}$ in each center, center ratio, vertex and second difference $C_h$. The last center is near $0.301732$, with a sampled ratio near $2.165731$. For comparison $r_{\rm m}\simeq 0.262478$ gives the lower sample $2.165531$ at the same $\varepsilon$. The position of this finite peak differs visibly from the limiting one. Quadratic interpolation supplies neither a rigorous bracket nor a test of global uniqueness.

## Optional independent solve in the position variable

For $\varepsilon=10^{-8}$, run `python3 -B reproduce/position_check.py`. [This script](position_check.py) uses `gmpy2` and imports none of the other scripts. It solves for the homoclinic parameters, both periodic orbits at every trial distance and the two crossing distances. The [output](position_check.txt) is separate from `results.txt`. The following describes how to check the implementation.

On a monotone segment let $w(z)=|\dot z|$ and $\beta=\operatorname{sgn}(\dot z)\varepsilon$. Then
$$
 (w^2/2)'=G+\beta B w,\qquad |\mathrm dt|=|\mathrm dz|/w .
$$
The sign of $\beta$ is set by physical velocity even when continuing a graph from its terminal turn. At a point of positive speed, use series in the increment of $z$. In degree $j-1$ the derivative on the left contributes $j w_0 w_j$ plus $j/2$ times the convolution of the coefficients with indices $1$ through $j-1$. This determines $w_j$. Integration of the reciprocal series gives the elapsed time.

To start at zero speed at $z=a$, let $\sigma$ specify the side of $a$ being integrated. At an ordinary turn take $z=a+\sigma t^2$. For $w=\sum_{j\ge1} w_j t^j$ the leading coefficient is $\sqrt{2\sigma G(a,u)}$ and the time integrand in $t$ is $2/(w/t)$. At the saddle use $z=a+\sigma t$ and the positive root of $w_1^2-\sigma\beta B(a) w_1-G_z(a,u)=0$. The higher coefficients follow from the same squared-speed equation in the respective variable. Saddle legs are only used to locate connections, so no infinite time is integrated.

The two resolutions use 268 and 326 bits, degrees 64 and 78 and matching sections $z=1$ and $z=0.87$. They also change the launch distances and subsequent step lengths. In the regular part of a leg a trial step is halved until each of the last three terms in the speed polynomial has magnitude at most $10^{-49} w$ or $10^{-60} w$, respectively, at the initial speed $w$. This is a step selection rule.

At a cycle minimum, continue the positive and negative velocity graphs to the section. For a connection, the negative graph ends at the saddle. The positive graph begins at the saddle on the inner branch. On the outer branch the unstable trajectory first moves left. To find its small turn, match the negative speeds from that turn and the saddle at $z=0$. The positive graph then begins at this small turn. For either input also continue both graphs from a trial large turn back to the matching section. Let $m_+,m_-$ be the differences of the kinetic energies at this section, left solution minus right solution for each sign. Choose the large turn so that $(m_++m_-)/2$ vanishes. Then solve $m_+-m_-=0$ by varying $u$ for a connection or the minimum for a cycle. These equations impose equality of both speeds on their respective legs. The four elapsed times add to the period.

The stopping tolerances are $10^{-30}$ in units of $u^{3/2}$ for the small turn and $10^{-50}$ for the average mismatch. For the difference, in units of $\varepsilon d_2$, the tolerances are $10^{-20}$ at connections and $10^{-18}$ at cycles. The final secant searches use $T_{\rm o}/T_{\rm i}-2$ with residual tolerance $10^{-17}$. The starting intervals are $[1.25,1.90]$ in units of $d_1$ and $[16.5,18.5]$ in units of $d_2$. Neither solve takes a root or an orbit from `pairs.py`. The two resolutions must agree to within $10^{-12}$ in the reported coordinates and scaled inner times. Only after both solves does the program compare their printed values with those obtained by shooting in time.

The outputs agree at the eleven decimal places in the distance table and at the eight decimal places printed for the scaled inner times. To reproduce the connection values for this comparison from the time integrator, use the following commands from the article directory.

~~~sh
(
cd reproduce
python3 -B - <<'PY'
from gmpy2 import get_context, log, mpfr, sqrt
from close import connection
from turns import STANDARD, REFINED, test_point

for scheme in (STANDARD, REFINED):
    with get_context().copy() as ctx:
        ctx.precision = scheme.bits
        e, k = mpfr("1e-8"), 1/sqrt(mpfr(204))
        _, D, _, L = test_point(e, True)
        d1 = -(2*L/3)*e**3*log(e)
        d2 = 2*sqrt(mpfr(2))*(k*e)**2*sqrt(k*e)/D
        for outer in (False, True):
            u = connection(e, outer, d1, scheme)[0]
            print(scheme.bits, outer, f"{(u-e**2/204)/d2:.16f}")
PY
)
~~~

Thus the position calculation also tests the choice of section points. The two methods use Taylor series in different variables and both solve nonlinear equations numerically. Their agreement supplies no rigorous error bound.

## Optional comparison of integrators

With SciPy installed, run `python3 -B reproduce/crosscheck.py`. This extra check is separate from `all`. [crosscheck.py](crosscheck.py) recomputes four of the same section points with the standard shooting solver and rounds them to double precision. For the two regular minima at $n=6$ and the two cycles at $n=8$, it integrates in both directions with SciPy's DOP853 until the first maximum of $z$. It evolves the physical velocity and a third variable with derivative $z$ in elapsed time. Thus the integral $J_z$ of $z$ over the two legs gives $\log m=\varepsilon(5T/6-J_z)$.

The [comparison output](crosscheck.txt) uses SciPy 1.18.0, relative tolerances $2\cdot10^{-12}$ and $3\cdot10^{-14}$, and a fixed time cap of $2\cdot10^6$ for each leg. At the supplied points the largest observed relative discrepancy in $T$ or $\log m$ was below $4\cdot10^{-11}$. Output can vary with the platform. In particular, a smaller local tolerance need not reduce the total error near the saddle. The script stops if a turn is missed or any absolute difference in turn position or relative difference in $T,\log m$ exceeds $10^{-8}$. Both integrations start from the same section data, so this comparison checks the time evolution only.

For the comparison of periods, `python3 -B reproduce/check_pairs.py` repeats this propagation test on eight additional section points at $n=8$. [The script](check_pairs.py) uses the two dimensionless distances rounded to the eleven decimal places printed above, recomputes both homoclinic parameters and finds the appropriate closed orbits. It also uses the common-distance sample at $r_{\rm m}$ and the corresponding polynomial pair. [Its output](check_pairs.txt) compares two integrations of each pair, with the same initial data up to rounding. The maximum relative discrepancies in $T$ and $\log m$ were below $2.4\cdot10^{-11}$ and the absolute differences of the two period ratios were below $5\cdot10^{-11}$. The stopping tolerances are $10^{-8}$ for the propagation and ratio differences, and $10^{-10}$ for the absolute difference of the Taylor ratio from two at the rounded crossing distances. Neither optional test independently locates the initial section points.

## Three further comparisons

The command `python3 -B extra/run.py derivations alternate paths` selects the following checks. The other four supplementary runs are the peak sample, the position calculation and the two DOP853 tests above.

- [derivations.py](../extra/derivations.py) checks the division of the two passage-time laws in (2.14) on selected paths, extracts two coefficients of (2.10) by differentiation and checks the substitutions leading to the logarithmic coefficients in (9.6). The last two lines of [its output](../extra/derivations.txt) give the rational enclosures for (8.21) described above.
- [alternate.py](../extra/alternate.py) evaluates the solution of (8.14) analytic at $v=1$ using the Gauss hypergeometric function and 200-bit ball arithmetic. It bisects the two work equations. The [four evaluations](../extra/alternate.txt) check opposite signs of the slope near $r_{\rm m}$ and opposite signs of $Q_T-2$ near $r_*$. The argument for uniqueness is in Section 8.
- [paths.py](../extra/paths.py) uses the same time integrator as the main run to sample $r=\Delta/(c\varepsilon^{5/2})=\varepsilon^\theta$ for $\theta=1/4,1,2$ and $n=8,12,16$. Formula (2.14) gives limiting ratios $2,3/2,5/4$ on these paths. In [the output](../extra/paths.txt), `scaled diff` is $\sqrt{2k\varepsilon}(T_{\rm o}-2T_{\rm i})$. The script compares this difference and the period ratio at 384 and 480 bits, with absolute tolerance $10^{-12}$. It also reports the ratio of the magnitudes of the negative saddle eigenvalues at the computed connections. These are finite-parameter numerical comparisons.
