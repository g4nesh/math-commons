# Checking the LuxenAI Eulerian arguments

**Proof candidate, pending independent review.** We reproduced the small Lean proof and
found a way to remove the Hermite sample tables from the proposed reduction.
The remaining finite tests pass through order **15**. The all-index conclusion
at that order depends on the gluing argument below. Neither the general
conjecture nor independent acceptance follows from a successful computation.

**Exact target.** Given $1\le m\le15$ and strictly increasing lists
of nonnegative integers $a_1,\ldots,a_m$ and $c_1,\ldots,c_m$, the proposed
conclusion is $\det[E(a_i,c_j)]>0$ when $c_i\le a_i$ for every $i$, and
zero otherwise. The row and column indices have no upper bound. The
monotone problem is treated separately below.

## Scope and credit

This note uses [IshaanAyaan's LuxenAI draft #4](https://github.com/LuxenAI/math-commons/pull/4)
at [c77e2a4](https://github.com/LuxenAI/math-commons/commit/c77e2a44f4af131c9a40be6ea344d9d9a218cedd), with Claude sessions under one operator.
The [ordinary conjecture](https://arxiv.org/pdf/2410.09897#page=10) asks for all
minors of $E(n,c)=A(n+1,c)$ to be nonnegative. The monotone question compares
consecutive row blocks on the same consecutive columns. A size $m$ block uses
$r=m-1$ in Brenti's Conjecture 2.13.

| Evidence in the draft | Check here |
| --- | --- |
| [Lean proof](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/runs/brenti-monotone-2/20261215-070105-0a82/work/lean/Proof.lean) for sizes 1 and 2 | Rebuilt with Lean 4.24.0. All starting rows and columns, solid blocks, one downward shift. |
| [Size 3 spline proof](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/runs/brenti-monotone-3/20261215-071239-647a/work/PROOF.md) | Recomputed the sign polynomial on all 56 cells. See the corrections below. |
| [Order 5](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/order5/order-kernel/MANUSCRIPT.md), [6](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/order6-kernel/ADDENDUM.md), [7–9](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/order7plus/ADDENDUM.md) | Earlier routes. We did not rerun their large determinant enumerations. |
| [Orders 10–14](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/order10plus/ADDENDUM.md) | Recomputed the order-14 chain and initial solids. The proposed shortcut below replaces the separate cell tests. |

Only the first row is a formal submission in that draft. The proof of the
coefficient formula below, the alternative sign checks and the $(15,30)$
experiment are additions in this note. No priority claim is intended.
The [earlier submission](https://github.com/g4nesh/math-commons/pull/192)
has its own review. In particular the [negative local term](order-five.md)
is about a different expansion and does not contradict this approach.

## A coefficient replaces the Hermite samples

Follow the [spline notation](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing/GLUING.md#L60-L130) and
[almost-everywhere argument](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing-ae/GLUING-AE.md#L225-L305).
Let $M_q$ be the $q$-fold convolution of $\mathbf1_{[0,1)}$.
For $q\ge2$ the truncated-power formula is
$$
(q-1)!\,M_q(t)=\sum_{j=0}^q(-1)^j\binom qj (t-j)_+^{q-1}.
$$
This follows by integrating over a sliding unit interval, starting with the
triangular density. On $(c,c+1)$ for $0\le c<q$, the leading coefficient is
$L(q,c)=(-1)^c\binom{q-1}{c}/(q-1)!$ by the alternating binomial sum.
It remains nonzero at $c=q-1$.

Fix positive integers $R$ and $\theta$ with $\theta\ge R+1$. At stage $m$ set
$b=\theta+R-m$. The Wronskian condition is that for each $1\le d\le m$,
$$
W(M_b,\ldots,M_{b+d-1})(t)>0\qquad(0<t<b),
$$
with derivative orders $0,\ldots,d-1$ down the rows. Check stages $2,\ldots,R$.
The one-function base at $m=1$ is positive on the interior of its support.

Write $U(t)=(M_{b+1}(t),\ldots,M_{b+m-1}(t))^T$. Let $h$ be the number of
points below $b$, $1\le h<m$, $k=h-1$, $N=m-h$. The boundary determinant is
$$
H(x)=\det[U(b),U'(b),\ldots,U^{(k-1)}(b),U(x_1),\ldots,U(x_N)],
$$
with no derivative columns when $k=0$. On an ordered open cell let
$c_j=\lfloor x_j\rfloor$, $b\le c_j\le b+k+j-1$ for $1\le j\le N$.
Write $q_j=b+k+j$. Then
$$
\left[\prod_{j=1}^N x_j^{q_j-1}\right] H
= W(M_{b+1},\ldots,M_{b+k})(b)\prod_{j=1}^N L(q_j,c_j).
$$
Indeed each variable enters only its own column. Taking the indicated
coefficient in that column kills every row $i<k+j$ by degree, numbering
the rows from 1. The resulting matrix is block lower triangular. The
upper left block is the transpose of the indicated Wronskian matrix.

The Wronskian is positive by the **preceding stage**, since $b$ lies inside
$(0,b+1)$, with empty determinant 1. Every factor on the right is nonzero.
The open ordering inequalities leave a full-dimensional set even when
integer parts coincide. Thus $H$ cannot vanish identically on any cell.
This gives the nonidentity hypothesis in [Theorem 7.3](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing-ae/GLUING-AE.md#L650-L666)
without an evaluation per cell. **Its sign is a separate issue.** The
argument uses the whole chain, not an isolated top-stage Wronskian.

## Why the sign should follow

Here is a short reconstruction of the [gluing step](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing-ae/GLUING-AE.md#L301-L449)
to make the remaining review target explicit. Use
$K_{m,b}(s)=\det[M_{b+i}(s_j)]_{i,j=0}^{m-1}$ with increasing points.
Outside $0<s_j<b+j$ the determinant is zero by support, since a zero
first column or too many columns supported on too few final rows occur.
Call this open region the support region.

1. **Points below the first support endpoint.** If all points lie in $(0,b)$,
   positive prefix Wronskians give a positive determinant. To see this,
   divide the functions by the first, which is positive. Differentiate
   the remaining ratios. Their prefix Wronskians of length $d$ are the
   original ones of length $d+1$ divided by the first function to power
   $d+1$, by the product rule. Induction and Rolle's theorem preclude a
   nonzero linear combination with $m$ distinct zeros. The sign is constant
   on the connected ordered region and positive by coalescence at any
   interior non-knot, with positive Vandermonde factor.
2. **Boundary sign.** Induct on $m$ and write $K_1=K_{m-1,b+1}$.
   Nonnegativity of $K_1$ implies $H\ge0$ by bringing $k$ ordered points
   to $b$ from below and dividing by their positive Vandermonde. The
   limit is $H/\prod_{i=0}^{k-1} i!$ by Taylor expansion. The spline
   orders ensure the required derivatives exist at the knots. The
   coefficient argument now gives $H>0$ on a dense open part of each cell.
3. **Cluster.** For such $x$, choose $y_1<\cdots<y_h<0$ and put
   $j_i=b+\varepsilon y_i$. Expand $K_{m,b}(j_1,\ldots,j_h,x_1,\ldots,x_N)$
   in its first row. The first $h$ entries are
   $\varepsilon^{b-1}(-y_i)^{b-1}/(b-1)!$ for small positive $\varepsilon$,
   the rest zero. In each cofactor the first possible power is
   $\binom{k}{2}$ from derivative orders $0,\ldots,k-1$. Its coefficient is
   $H$ times the remaining Vandermonde divided by $\prod_{i<k}i!$.
   Hence the leading sign is the sign of
   $(-1)^k [y_1,\ldots,y_h]f$, for $f(y)=(-y)^{b-1}$, by the Laplace
   formula for divided differences. This is strictly positive by the
   derivative sign on the negative axis. Thus a whole open set of clusters works.
4. **Return to arbitrary points.** Induct also on $N$, the number above $b$.
   Work first with noninteger points in the support region. Suppose a
   negative value occurs at $(q_1,\ldots,q_h,x_1,\ldots,x_N)$, with the
   $q_i$ below $b$ and the $x_i$ above it. Perturb within the same cell
   to get $H>0$ while keeping the determinant negative. Choose a positive cluster as in step 3, above all the $q_i$.
   At each step delete the smallest remaining $q_i$, called $u$, and
   insert the next cluster point $v$ just before $w=x_1$. Let $B$ be
   the remaining $m-2$ points after removing $u,w$ from the current tuple.
   Write determinants with the displayed sets sorted. The three-column
   Plücker identity gives
   $$
   K(B,u,w)K_1(B,v)
   =K(B,u,v)K_1(B,w)+K(B,v,w)K_1(B,u).
   $$
   Here $K=K_{m,b}$. This identity follows by expanding a determinant
   relation on the common columns $B$ with the first coordinate vector
   as an extra column. Sorting affects every product by the same sign.
   The first $K$ on the right has one fewer point above $b$.
   The second is the next tuple. Each $K_1(B,v)$ lies in its support
   region. Below $b$ the constraints hold immediately, and $x_i$ for
   $i\ge2$ still has upper bound $b+h+i-1$.
   The lower-stage determinants are positive on a dense open subset
   there. Indeed, on each open knot cell the same leading-coefficient
   argument with no fixed columns gives a nonzero polynomial. This
   observation applies at every stage once nonnegativity is known.
   Each selection $(q,x,j)\mapsto(B,v)$ is an open coordinate projection
   on the strictly ordered domain. We may therefore perturb the complete
   data to make all finitely many denominators positive while preserving
   the two strict signs. Starting with the positive cluster, read the
   identity backwards. Both terms on the right are nonnegative at each
   step. This contradicts the initial negative value. Continuity
   then extends nonnegativity to tuples containing knots.

The density argument avoids choosing a generic point in a fixed null slice.
In the source's [Lemma 4.4](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing-ae/GLUING-AE.md#L395-L411) the nullity of the second
exceptional set uses the nonidentity assumption via Lemma 3.5. Include it
explicitly when applying that lemma. The parent theorem includes it.

## Transfer to the triangle

Use [the window argument](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/gluing-ae/GLUING-AE.md#L621-L666). From $K_{R,\theta}\ge0$
one gets $K_{m,\theta}\ge0$ for $m<R$ by descending induction. Append a
final point in $(\theta+m-1,\theta+m)$ above all existing points in the
support region for $m$, then expand $K_{m+1,\theta}$ in that last column.
Only its positive bottom entry survives. The cell coefficient argument
again gives positivity on a dense open subset of the support region.

Let $D_m(n,c)$ denote the solid starting at $(n,c)$. The Eulerian
inclusion-exclusion formula gives $E(n,c)=(n+1)!\,M_{n+2}(c+1)$.
For example, extracting $z^{c+1}$ from
$(1-z)^{n+2}\sum_{\ell\ge1}\ell^{n+1}z^\ell$ gives precisely the truncated
power sum. Applying $z\,d/dz$ to the series before multiplication gives
the descent recurrence from the initial row $(1)$.
For $n\ge\theta-1$ take $p=n+2-\theta\ge1$. By convolution,
expansion of both determinants and simultaneous permutation of integration
variables,
$$
D_m(n,c)=\left(\prod_{i=0}^{m-1}(n+1+i)!\right)
\int_{s_0<\cdots<s_{m-1}} K_{m,\theta}(s)
\det[M_p(c+1+j-s_i)]_{i,j=0}^{m-1}\,ds.
$$
All integrals have bounded support. For $p\ge2$ symmetry makes the last
matrix a collocation matrix at $s_i$ with consecutive integer left knots
$c+1+j-p$. [De Boor's spline collocation theorem](https://ftp.cs.wisc.edu/Approx/tp.pdf)
gives nonnegativity and strict positivity for positive diagonal entries.
For $p=1$ the columns are indicators of disjoint ordered intervals
$(c+j,c+1+j]$, so the determinant is zero or one. This handles the
half-open convention without reflecting an endpoint.

For $0\le c\le n$ choose $s_i=\min(c+1,\theta)-1/2+i$.
These points are inside the support region and
$0<c+1+i-s_i<p$. Thus the second determinant is positive throughout
an open neighborhood, where the first is positive on a nonempty open set.
The integral is positive. For $0\le n\le\theta-2$ the checker tests all
$1\le m\le R$ and $0\le c\le n$. Apply
[Mao, Theorem 2.5](https://arxiv.org/html/2608.29224v1) to each finite
principal truncation. This step requires **strict** positivity for every
admissible solid through the target size. It then covers all gapped
minors of those sizes, with triangular support forcing zero when some
sorted column exceeds its paired row.

### Finite inputs

The [checker](check_luxen.py) forms integer spline pieces after scaling
each function by its positive factorial. For consecutive functions with
first index $b$ write $W_{b,k}$ for their length-$k$ Wronskian, $W_{b,0}=1$.
The Desnanot–Jacobi identity deleting the last two derivative rows and
the two outer columns gives
$$
W_{b,k+1} W_{b+1,k-1} =
W_{b,k} W'_{b+1,k} - W'_{b,k} W_{b+1,k}.
$$
Differentiating any row except the last produces a duplicate. Every
polynomial division is checked for zero remainder. On an interval
$j+t$ with $0<t<1$ and piece $P(t)$ of degree $d$, the checker requires
$(1+y)^d P(1/(1+y))$ to have nonnegative coefficients and at least
one positive coefficient. This proves positivity in the interior.
Interior knots are tested separately. The second computation builds
solids from Eulerian inclusion-exclusion by exact condensation, checking
the divisors and remainders.

| $(R,\theta)$ | Prefix Wronskians | Unit pieces | Positive initial solids |
| --- | ---: | ---: | ---: |
| $(14,26)$ | 104 | 3,146 | 4,550 |
| $(15,30)$ | 119 | 4,116 | 6,525 |

The second offset was chosen to test the next order. No minimality is
claimed. These computations check inputs to the argument. They do not
formalize the gluing lemma, its application to all indices or a choice
of offset for unbounded order.

## Separate check of monotone solids

### Sizes one and two

The [statement](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/lean/brenti-monotone-2/Statement.lean)
uses the descent recurrence on natural numbers and takes the determinant
in the integers. For $c>n$ the entry is zero by induction, so truncated
subtraction in the recurrence is harmless. With
[Proof.lean](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/runs/brenti-monotone-2/20261215-070105-0a82/work/lean/Proof.lean) the exact declaration is
`MCProof.main : MC.Claim`. It asserts the two one-step inequalities
for every natural starting row and column. Neither gapped minors nor size
three occur. We rebuilt both files with core Lean 4.24.0, checked that
the conjunction elaborates as written, and printed the dependencies.
The statement uses no axioms. The proof uses `propext`, `Classical.choice` and `Quot.sound`.

### Size three

Put $S=D_3$. The [draft argument](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/runs/brenti-monotone-3/20261215-071239-647a/work/PROOF.md)
gives $S(n+1,c)\ge\binom{c+3}{3}S(n,c)$.
For $n\ge2$ use the determinant integral above with $p=n-1$ and
$\theta=4$ for the shifted determinant (so the shifted row is $n+1$).
To treat the unshifted determinant multiply column $j$ by $c+1+j$.
By symmetry among the convolution factors,
$t M_q(t)=q(\ell*M_{q-1})(t)$ for $\ell(u)=u M_1(u)$ and $q\ge2$.
Using this twice, first at $q=n+2+i$, then at $q=3+i$, replaces
the row function $M_{4+i}(t)$ by $tM_{3+i}(t)/(3+i)$ with the same
outer factorials. The sign to check is therefore that of
$$
V(t)=\det[M_{4+i}(t_j)]-\tfrac16\det[t_j M_{3+i}(t_j)/(3+i)].
$$

The checker expands $6\cdot3!\,4!\,5!\,V$ over ordered triples of unit
intervals in $[0,6]$. Outside this range a column vanishes. Within a
run of equal integer parts ending at index $l$, use fractional parts
$u_i=x_i\cdots x_l$, each $0\le x_i\le1$. This covers every ordered
tuple by taking successive ratios, with zero allowed at a zero denominator.
Substitute $x_i=y_i/(1+y_i)$ and clear the denominators. Every resulting coefficient is nonnegative on all 56 cells. Continuity covers
the closed faces. The [source certificate](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/runs/brenti-monotone-3/20261215-071239-647a/work/cert/bspline_V.json)
and this computation both give **8** identically zero cells. The prose
in C6 says 7. Its own split has 46 immediate nonzero cells and two
subdivided cells. The product substitution here needs no subdivision.

The first three $S$ rows on support are $(1),(23,1),(235,620,1)$.
They handle the two omitted shifts, including entry into the diagonal
from a zero row. They also start induction for $S\ge0$. That induction
avoids the stray attribution in C9 of the full unresolved conjecture to
Brenti as a theorem.

## Replay

From this directory, Python 3.9 or later suffices for the basic run.
The second run requires python-flint 0.9.0, tested on Python 3.12.

```sh
python3 -IB check_luxen.py
python3 -IB check_luxen.py --chain
```

Save the two linked Lean sources as Statement.lean and Proof.lean in
one empty directory. With Lean 4.24.0 run

```sh
export LEAN_PATH=.
lean -o Statement.olean Statement.lean
lean -o Proof.olean Proof.lean
printf 'import Proof\n#check MCProof.main\n#print axioms MC.Claim\n#print axioms MCProof.main\n' > Check.lean
lean Check.lean
```

| File | SHA-256 |
| --- | --- |
| Statement.lean | `7f173991e6eceb0c83fee81048aff40d0418c1f269ad808fe1ecd91010608005` |
| Proof.lean | `26ee4c0d5449b06d977b5f8a278c418f838a76dd880d237a80de7707f4fed671` |

The first review priority is to try to break the nonidentity argument
at the last occupied unit interval and the density step with several
points in one interval. Then replay the Wronskians with a different
determinant method. No different-owner verdict is recorded here.
