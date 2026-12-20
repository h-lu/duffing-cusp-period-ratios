# Period growth and period ratios at a Duffing cusp

**Haibo Lu** · Shanghai Institute of Technology · December 20, 2026

[Paper (PDF)](duffing.pdf) · [LaTeX source](duffing.tex) · [Computational methods](reproduce/README.md) · [Results](reproduce/results.txt)

When a periodic orbit approaches a saddle loop, its period grows. What happens when the saddle itself degenerates? The paper studies this question near $(\varepsilon,u)=(0,0)$ for

$$
\ddot x=-x+2x^2-a x^3+\varepsilon(x-1/6)\dot x,\qquad
u=1-a,\qquad \varepsilon>0.
$$

At the cusp, the first-order energy change around the unperturbed loop vanishes. Two homoclinic parameters then govern the periods. For fixed, sufficiently small $\varepsilon$, how often is the outer period twice the inner period at equal distances from these parameters?

## Main results

- **Where cycles occur (Theorem A).** Near the cusp there are two values $u_{\rm i}(\varepsilon)<u_{\rm o}(\varepsilon)$. The closed interval between them contains no parameter with a nonconstant periodic orbit. On either side there is exactly one such orbit, and it repels. The inner cycle surrounds the origin alone. The outer cycle surrounds all three equilibria.
- **Growth along arcs (Theorem B).** Put $k=1/\sqrt{204}$ and let $T$ be the least period. On real analytic parameter arcs through the cusp carrying cycles, $\sqrt{2k\varepsilon}\,T/\log(1/\varepsilon)$ converges. The possible limits are precisely the rationals in $[0,3/2]$ on the inner branch and in $[0,1)$ on the outer branch. The first logarithmic terms in the two homoclinic curves explain the different endpoints.
- **Two crossings (Theorem C).** Compare the periods at $u_{\rm i}-\Delta$ and $u_{\rm o}+\Delta$. Both decrease strictly on a fixed interval $0<\Delta<\Delta_0$. Their ratio $T_{\rm o}/T_{\rm i}$ equals two at exactly two distances and exceeds two precisely between them. The smaller distance has order $\varepsilon^3\log(1/\varepsilon)$ and the larger has order $\varepsilon^{5/2}$. The ratio has a unique maximum on this interval. It approaches $M_*$ from below, with $2.1689<M_*<2.1690$.

Figure 3 takes $\varepsilon\to0$ at fixed positive $r=\Delta/(c\varepsilon^{5/2})$, where $c$ is given in (1.3). The smaller crossing moves to $r=0$. If $\varepsilon$ and $r$ tend to zero together, the ratio depends on the path. For example, $r=\varepsilon^{1/4}$ gives a limit of $2$ and $r=\varepsilon$ gives $3/2$.

The proofs of Theorems A–C conclude in Section 9.2. Corollary 8.6 treats asymptotically equal distances on the two sides. On analytic pairs with common $\varepsilon$ the limiting ratios fill $[3^{3/5},M_*]$. Proposition 8.7 gives a polynomial pair approaching $M_*$ from above.

## Reproduce the calculations

Work in the directory containing [reproduce.py](reproduce.py). The scripts run offline once the dependencies are installed. The reference environment used CPython 3.14.4, MPFR 4.2.1 and pdfTeX 1.40.28 (TeX Live 2025/Debian). For the PDF, install pdfLaTeX with `amsart`, the AMS packages, Latin Modern, `mathtools`, `microtype`, TikZ and `hyperref`. The figures are included as TikZ source.

[Main requirements](reproduce/requirements.txt) pin SymPy, mpmath and gmpy2. [Full requirements](extra/requirements.txt) include these and add NumPy, SciPy and python-flint. To install the full set in an isolated Python environment, use the following from Bash.

```bash
envdir=$(mktemp -d)
python3 -m venv "$envdir"
source "$envdir/bin/activate"
python3 -m pip install -r extra/requirements.txt
```

For a quick check, run `python3 -B reproduce.py check`. This compiles the paper, checks the exact identities and enclosures, evaluates the limiting period ratio and regenerates the coordinates of Figure 3 in memory. To run the full comparison, including both numerical resolutions and the seven supplementary checks, use the following commands. Allow tens of minutes for the trajectory calculations.

```bash
set -euo pipefail
sha256sum --quiet -c SHA256SUMS
work=$(mktemp -d)
python3 -B reproduce.py all --build-log "$work/duffing.log" > "$work/main.txt"
cmp "$work/main.txt" reproduce/results.txt
python3 -B extra/run.py --save-to "$work/supplement"
sha256sum --quiet -c SHA256SUMS
```

The main run checks 476 exact equalities, 61 rational signs and the bounds at twelve rational turning points in Appendix C. It also checks the 181 samples and two marked points in Figure 3. The trajectory integrations and local peak interpolation are numerical comparisons. The proofs of the root counts and global maximum are in the paper. The [methods guide](reproduce/README.md) gives the inputs, tolerances and meanings of the output columns.

| Command | Scope |
| --- | --- |
| `python3 -B reproduce.py pdf` | Compile three times in a temporary directory and **replace** `duffing.pdf`. Uses only Python's standard library and pdfLaTeX. |
| `python3 -B reproduce.py exact` | Run the symbolic checks and rational enclosures without TeX. |
| `python3 -B reproduce.py comparison` | Run the bounds, limiting profile, figure and paired trajectories. |
| `python3 -B reproduce.py numeric` | Run the limiting profile, figure and full trajectory calculations without TeX. |
| `python3 -B extra/run.py position_check` | Solve in the position variable and compare with the supplied output. Omit the check name to run all seven. |

### Interpreting a repeat run

The `check` and `all` actions compare a clean build with the included PDF and leave it in place. TeX, font or numerical library versions can change the PDF digest or printed digits. The build reports a PDF difference without aborting. The `cmp` command above requires identical main output, including that digest. The supplementary runner compares each output separately and prints a diff for any mismatch.

The build stops on a failed TeX pass or a final log containing overfull boxes, `Warning:`, missing characters, unresolved references or multiply defined labels. It sends underfull boxes and pdfTeX warnings to standard error. The reference run reports an underfull vertical box on page 69 and a font expansion warning at the references. Use `--build-log` with a new filename to retain the complete last-pass log.
