# Finite verification of the lower profiles

This note specifies the bounded-range calculation in *An additive-four bound for directed girth*. It accompanies [low.js](low.js), [lower-profiles.json](lower-profiles.json), and [terminal-bounds.tsv](terminal-bounds.tsv) in the data repository. The graph-to-scalar implications are proved in the manuscript's sections on distance layers, repair, and finite induction. This note records the exact recurrence, its rounding directions, and how its finite output is used; a successful replay does not independently prove those graph lemmas or the manuscript's unbounded-range argument.

## Reproduction and fixed inputs

From the repository root, run:

```sh
node low.js 179 > recomputed-lower-profiles.json
python3 -I verify.py
```

The first command computes the lower profiles alone. The second recomputes and compares every lower-output field and terminal row, then checks the upper-range certificate and its independent policy checks. It needs Python's standard library and Node.js with BigInt support, uses no network or external project files, and must be run without Python optimization. See [README.md](README.md) for the complete replay scope.

The optional command `node check-profiles.js` checks the saved coordinates in girth and radius order using the same arithmetic as the generator. It skips the search for stronger candidate values. Of the 8,165 coordinates, 342 are initial values, 514 follow from growth or the preceding profile, and the remaining 7,309 each pass a single enclosure test at their recorded value. The endpoint bisections inside each such test are still necessary. To run the corruption checks, use `node test-direct-check.js`.

The lower calculation has the following fixed inputs:

- Girths $G=9,10,\ldots,179$, visited in order.
- Storage scale $B=10^6$; at most ten trial steps per radius.
- Harmonic bound $F=G/2$; exceptional-gate parameter $\eta=1/20$, hence $2\eta=1/10$.
- Initial anchors $A_h=\max\{2,h/2\}$ for $3\le h\le8$ and old profile $(0,1)$.

The initial anchors come from the absence of digons and the published harmonic bound, as explained in the manuscript. The search generates the profiles and terminal tables from scratch. A separate verification mode takes the saved profiles as its input. The fixed trial count, search windows, and $\eta$ specify the calculation that was run; they do not assert an optimal choice.

Write $T_G$ for the infimum of order divided by positive minimum outdegree over finite loopless simple digraphs of girth at least $G$. For such a graph with minimum outdegree $r$, let $b_j=|B_j^+(v)|/r$, where the positive ball excludes its root. Each profile coordinate $p_j$ is a universal lower bound for $b_j$, at every root. A stored integer $P$ represents the rational $P/B$.

## Rounding and the basic updates

Use exact rational operations, with

$$
[x]_B=\frac{\lfloor Bx\rfloor}{B},\qquad
\lceil x\rceil_B=\frac{\lceil Bx\rceil}{B},\qquad
x_+=\max\{x,0\}.
$$

Mass and incidence lower bounds are rounded down. The ordinary growth update subtracts a ceiling. Accepted divisions have nonnegative numerators and positive denominators, so JavaScript BigInt truncation implements their floors. A nonpositive reserve cannot contribute to a return estimate. Products in the final incidence sum are compared exactly, without rounding them to the storage grid.

At the beginning of girth $G$, set

$$
\tau=\max\{A_{G-1},G/2\},\qquad p_0=0,\quad p_1=1.
$$

Keep this proved input $\tau$ fixed until the entire profile is finished. The rounded basic update is

$$
\mathcal B(x,y)=\max\left\{
y+1-\lceil y/\tau\rceil_B,
\min\left(F-1,y+\left[\frac{F-y}{F-x}\right]_B\right)
\right\}.
$$

Omit the harmonic (second) entry when $y>F-1$. Every call has $0\le x\le y$; on its retained branch $F-x\ge F-y\ge1$.

For width $s\ge2$ and return charge $0\le J\le G-1$, define

$$
R=G-1-J,\qquad
h_s(J)=1+R-\left\lfloor\frac{R+1}{s+1}\right\rfloor.
$$

Here $h_s(J)-1$ is the largest nonnegative $L$ with $L+\lfloor L/s\rfloor+J<G$. Use $A_{s,J}=A_{h_s(J)}$ when $3\le h_s(J)<G$, $A_{s,J}=\tau$ when $h_s(J)=G$, and $A_{s,J}=0$ when $h_s(J)<3$. In particular, the current output anchor $A_G$ is never read while computing its own profile.

The no-deletion strip envelope is

$$
\mathcal S_j(x)=\max\left\{x,
\max_{\substack{2\le s\le j\\ A_{s,0}>x+1}}
\min\left(A_{s,0}-1,
x+\left[\frac{A_{s,0}-x}{A_{s,0}-p_{j-s}}\right]_B\right)
\right\}.
$$

Omit an empty inner maximum. Calls use grid arguments with $x\ge p_{j-s}$. The retained denominator is positive. The unrounded basic and strip expressions are nondecreasing on their capped domains, and downward rounding preserves their order on the grid. At the harmonic cutoff the ordinary branch is already at least $F-1$, since $\tau\ge F$; at a strip cutoff the outer entry $x$ dominates its cap. Thus the complete comparisons remain nondecreasing across cutoffs. If an actual ball mass exceeds a cap, nesting of balls supplies that cap directly.

Initialize $\gamma_0=s_0=0$ and, for $1\le k\le G$, compute

$$
\gamma_k=\gamma_{k-1}+\left[\frac{1+\gamma_{k-1}}{\tau-1}\right]_B,
\qquad
s_k=s_{k-1}+\left[\frac{1-s_{k-1}}{\tau}\right]_B.
$$

For $\rho=1-1/\tau$, these increasing sequences satisfy $\gamma_k\le\rho^{-k}-1$ and $s_k\le1-\rho^k$, with $0\le s_k\le1$.

## Selecting the proposed bounds

For each radius $i=2,\ldots,\lfloor G/2\rfloor$, first set

$$
l=\max\{p_i^{\mathrm{old}},\mathcal B(p_{i-2},p_{i-1}),
\mathcal S_{i-1}(p_{i-1})\},
$$

with missing old coordinates interpreted as zero. For $i<5$, set $p_i=l$. For $i\ge5$, set

$$
u=\max\left\{l,\min\left(\tau-B^{-1},\ l+\frac12,
p_{i-1}+1+\frac1{50}\right)\right\}.
$$

Perform at most ten steps. Put $z=[(l+u)/2]_B$; stop if $z\le l$. Otherwise apply the exclusion test below with $d=i-2$. A successful exclusion replaces $l$ by $z$; an inconclusive test replaces $u$ by $z$. Then store $p_i=l$.

This outer bisection only selects values to try. Its upper endpoint is not an upper bound on a true ball mass, and an inconclusive test asserts neither feasibility nor a new lower bound. Every tested value satisfies $z<\tau$.

## Enclosing all possible intermediate masses

To justify a trial, suppose $b_{d+2}<z$ and put $V=b_d$, $Y=b_{d+1}$. Start with $v_-=p_d$, $y_0=p_{d+1}$, and define

$$
N(x)=\max\{y_0,\mathcal S_d(x),\mathcal B(p_{d-1},x)\}.
$$

For the upper endpoint of $V$, start with $l=v_-$ and $u=z$. While $u-l>2/B$, put $x=[(l+u)/2]_B$. If

$$
\max\{\mathcal S_{d+1}(N(x)),\mathcal B(x,N(x))\}>z,
$$

replace $u$ by $x$; otherwise replace $l$ by $x$. Set $v_+=u$. Obtain $y_+$ by the same procedure starting with $l=y_0$, $u=z$, using the test

$$
\max\{\mathcal S_{d+1}(x),\mathcal B(v_-,x)\}>z.
$$

Finally set $y_-=N(v_-)$. Exclude immediately if $y_->y_+$ or if

$$
\max\{\mathcal S_{d+1}(y_-),\mathcal B(v_-,y_-)\}>z.
$$

Otherwise every feasible real pair remains in the single rectangle

$$
v_-\le V\le v_+,\qquad y_-\le Y\le y_+.
$$

These endpoint searches discard only masses ruled out by monotone necessary growth inequalities. The grid locates enclosing endpoints; actual graph masses may lie between grid points. There is no subdivision or sampling of the rectangle.

Set

$$
q=y_+-v_-,\qquad e=z-y_-,\qquad p=v_+-p_{d-1}.
$$

These are upper bounds for the gate mass, outer-layer mass, and inner-frontier mass, respectively; they need not be attained simultaneously. Use deletion widths $s=2,\ldots,d-1$ and $s=G+1$, with stocks

$$
M_s=v_+-p_{d-s-1}\quad(s<d),\qquad M_{G+1}=v_+.
$$

The last stock weights the whole inner ball. Under the failed-target assumption the true gate mass is positive: an empty next layer would give an induced closed ball of ratio below $\tau$ after removing the root term by independent twins.

## Strict exclusion tests

Apply the following tests in order. Equality never suffices for an exclusion.

**Outer cut.** For every $2\le s\le d+1$, put $A=A_{s,0}$ and $a=p_{d+1-s}$. Exclude if

$$
0\le e<1,\qquad A-y_+>0,\qquad A-y_+>e(A-a).
$$

If none succeeds and $q\le0$ or $e<0$, return no exclusion.

**Covered mass.** Set

$$
c_0=\begin{cases}
\left[(1-q)(F-v_+)/q\right]_B,&q<1\text{ and }F>v_+,\\
0,&\text{otherwise}.
\end{cases}
$$

For each deletion stock with $K=A_{s,0}-v_+>0$ and $M_s>1$, put $D=K+M_s-1$ and $S=K+M_s$. Exclude if either

$$
K>qS\qquad\text{or}\qquad K>pD.
$$

If neither succeeds, retain $[K^2/(2qDS)]_B$ and, when $c_0>0$, also retain

$$
c_0+\left[\frac{(K-c_0D)_+^2}{2DS}\right]_B.
$$

Let $c$ be the maximum of $c_0$ and all retained values. Exclude if $c>p$. These are alternative lower bounds for the same mean covered mass; they are maximized, not added.

**First return.** Put $X_B=[\tau(1-e)]_B$. If $X_B\le q$, return no exclusion. For $1\le k\le G-3$, compute

$$
u_k=\min\left\{1,\left[\frac{(X_B-q)\gamma_k}{q}\right]_B\right\}.
$$

Retain only the first occurrence of each strict increase from initial rank zero, stopping at rank one. If there is no increase, return no exclusion.

**Second return and allowances.** With empty maximum zero, define

$$
\alpha_J=\min\left\{p,
\max_{\substack{s:\ A_{s,J}>v_+\\M_s>1}}
\left[\frac{A_{s,J}-v_+}{A_{s,J}-v_++M_s-1}\right]_B
\right\}.
$$

Put $Z_B=[\tau(1-19q/20)]_B$. If $Z_B\le0$, return no exclusion. Let $r_\ell=[Z_Bs_\ell]_B$ and $m=\lfloor(G-1)/2\rfloor$. For each retained $k$ with $n_k=m-k-1\ge1$, compute

$$
h_k=\max_{1\le\ell\le n_k}\min\{r_\ell,\alpha_{k+\ell+1}\}.
$$

The sequence $r_\ell$ increases and $\alpha_J$ decreases. To evaluate this maximum exactly, find the largest $\ell_*\in\{1,\ldots,n_k\}$ satisfying $r_{\ell_*}\le\alpha_{k+\ell_*+1}$, or use $\ell_*=0$ if none exists. Integer bisection with initial endpoints $0,n_k+1$ finds the crossing. Then

$$
h_k=\begin{cases}
\alpha_{k+2},&\ell_*=0,\\
\max\{r_{\ell_*},\alpha_{k+\ell_*+2}\},&0<\ell_*<n_k,\\
r_{n_k},&\ell_*=n_k.
\end{cases}
$$

**Present and missing incidences.** Start $I=c$, $v_{\mathrm{old}}=0$. In increasing order of retained $k$, set $v=(u_k-1/10)_+$ and update

$$
I\leftarrow I+(v-v_{\mathrm{old}})h_k.
$$

Exclude if $I>p$. If $h_k=0$, stop with no exclusion; otherwise replace $v_{\mathrm{old}}$ by $v$ and continue. Stop also when no admissible second length remains. If no strict test succeeds, return no exclusion.

The deduction $1/10$ removes one common exceptional set of gates, not a new set for each length or width. Covered and missed positive-exposure vertices are disjoint parts of the same frontier. The missed-mass bounds $h_k$ are nonincreasing, and the use of rounded cumulative ranks is justified by summation by parts:

$$
\sum_{k=1}^N(v_k-v_{k-1})h_k
=\sum_{k=1}^N v_k(h_k-h_{k+1}),\qquad v_0=0,\quad h_{N+1}=0.
$$

All coefficients on the right are nonnegative. Thus rounding cumulative ranks down is safe before taking differences; one must not assume each individual rank increment is itself a lower bound. Rounding the allowances down is safe because the retained rank increments are nonnegative. Unchanged ranks contribute zero, and a strict partial-sum excess is sufficient.

## Causal induction and terminal checks

At fixed $G$, each radius reads only smaller-radius coordinates, the already valid old profile, and established anchors. Previous profiles remain valid at greater girth. The harmonic and strip caps, positivity guards, downward rounding, and enclosing bisections ensure that a successful trial excludes every real pair in its rectangle under the failed-target assumption. Closed-ball arguments are transferred to positive balls by adding the root mass $\varepsilon=1/(Mr)$ under uniform independent twins, taking the limit in the unrounded estimates, and only then applying the fixed downward roundings. Strict exclusions persist at a sufficiently large finite twin scale; no continuity of a rounded grid function is assumed.

Only after the profile is complete, set

$$
t_G=p_{\lfloor G/2\rfloor}+p_{\lfloor(G-1)/2\rfloor},
\qquad A_G=\max\{\tau,t_G\},\qquad p^{\mathrm{old}}=p.
$$

Complementary-ball averaging gives $n-1\ge rt_G$ in the original finite graph, justifying the new anchor for subsequent girths. Require $t_G\ge G-4$ at every girth. The implementation checks consecutive coverage and every terminal target in its final assertion; a below-target anchor also stops its loop. No trial uses $G-4$ or the unproved current output as its input anchor.

This separates the two inductions: successful radius exclusions establish a profile, and the completed profile establishes the next girth anchor. Conditional on the manuscript's graph lemmas, the result is $T_G\ge G-4$ for $9\le G\le179$, with $T_{179}\ge175.717782$.

## Worked checks and recorded output

At $G=9$, $F=\tau=9/2$. Both unrounded basic branches give $p_2\ge16/9$. The stored value is $1.777777$; in integer units the ordinary branch is

$$
10^6+10^6-\left\lceil\frac{10^{12}}{4500000}\right\rceil=1777777.
$$

At $G=11$, consider the trial $d=3$, $z=4.184388$. Its fixed input is $\tau=7.385315$. The computed enclosure and preceding coordinate are

$$
[v_-,v_+]=[2.672463,2.685184],\qquad
[y_-,y_+]=[3.450240,3.464507],\qquad p_{d-1}=1.864596.
$$

Thus $q=0.792044$, $e=0.734148$, and $p=0.820588$. The covered-mass bound $c=0.739047$ does not alone exclude the rectangle. After the common exceptional deduction, the first two cumulative ranks are $0.131609$ and $0.399490$, and their missed-mass bounds are $0.325926$ and $0.247556$. Exact arithmetic gives

$$
\begin{aligned}
I&=0.739047+0.131609(0.325926)\\
&\quad +(0.399490-0.131609)(0.247556)\\
&=0.848257343770>0.820588=p.
\end{aligned}
$$

The strict excess excludes the whole rectangle and proves $p_5\ge4.184388$ at that trial; later trials may improve the coordinate further.

| Girth $G$ | Terminal lower bound $t_G$ |
|---:|---:|
| 9 | 6.539680 |
| 60 | 56.006576 |
| 100 | 96.270967 |
| 179 | 175.717782 |

The complete calculation has 171 consecutive girths, 8,165 stored profile coordinates (including radii zero and one), and 73,100 single-enclosure trial tests. Its smallest $t_G-(G-4)$ is $0.006576$, at $G=60$.

Each [lower-profiles.json](lower-profiles.json) record contains integer fields `g`, `seed`, `terminal`, and `cells`, plus the integer array `profile`. All mass and ratio fields use millionths; `cells` counts trial enclosures, not subdivisions. [terminal-bounds.tsv](terminal-bounds.tsv) lists `G` and `lower_bound_millionths`. [verify.py](verify.py) compares every field and terminal row against recomputation, rather than checking only the final bound.

For the bounded-ratio application, positive minimum outdegree ensures finite girth $g$. If $g\le8$, $T_g\ge g/2\ge g-4$; if $9\le g\le178$, use the computed anchor at $G=g$. If $n/r\le175$, then $g\ge179$ is impossible because $T_{179}>175$. Integrality therefore gives $g\le\lfloor n/r\rfloor+4$ in this bounded range. The continuation beyond it is a separate manuscript argument.
