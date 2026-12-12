# At most one color match by translation or reflection

For any ternary Legendre pair at 53 or 59, consider all six color
masks, three from each row. They occupy **at least five distinct
orbits** under translations and reflections. Across all nine choices
of one color from each row there is at most one match, including its
map $i\mapsto \pm i+t$. This holds at every quotient weight. The
[weight-13 results](../proof-map.md) give six orbits even under all
affine maps in that special case. At 59 with all windings even,
[at least five orbits](even-phase59.md#affine-matches) are required
even under arbitrary affine maps.

## Reductions

In one row only the two majority colors could be equivalent, by
size. They cannot be [translates](majority-translation.md). A
reflection interchanging them would preserve the deficient color and
give an excluded [conjugate reflection](conjugate.md) after naming
the deficient color 1. Thus there are three separate orbits in each
row. A color matched across rows has [no reflection symmetry](common-color-phase.md)
and cannot be fixed by a nonzero translation. This also proves
uniqueness of the map for any one match.

Consequently two matches would involve different colors on each
side. Conjugate and reverse the second word if necessary, so the
first match is a translation. This preserves its autocorrelations.
Translate to align that match. Write the first two color masks in the
first row as $A,B$ and the corresponding two in the second as $A,C$.
The third masks are the complements of their respective unions.
The second map sends $B$ to $C$. Put
\[
 H=A^*B,\qquad K=A^*C,
\]
where star reverses indices in the cyclic group ring over the
integers. Thus $H_j$ counts transitions from $A$ to $B$ at lag $j$.

## Two necessary equations

Under the correspondence of the three labels between rows, put
$\sigma=1$ for a rotation of the three labels (including the identity)
and $-1$ for a transposition.
The excess of forward over backward digit differences at each lag
in a row is three times the signed transition imbalance of any
cyclically ordered pair of colors. Indeed, equal incoming and outgoing
counts at each color make the three imbalances equal. Reversing
the order of the two colors negates that value. The combined excess
must vanish, so
\[
                  H-H^*+\sigma(K-K^*)=0.
\]

Let $p=3h-1$, $J$ be the all-ones polynomial and $a=|A|,b=|B|$.
The combined equal-digit count is $4h+(2h-2)J$, including $2p$ at
zero. Expand the third masks $J-A-B,J-A-C$ and use $CC^*=BB^*$.
The result is
\[
   H+H^*+K+K^*=4\big(h-AA^*-BB^*+(a+b-h)J\big).
\]

## A second translation

Write $C=zB$ for a shift monomial $z$. If $z=1$ the rows agree up
to translation and permutation, excluded at [53](affine53-words.md)
and [59](affine59-search.md). Otherwise the shift generates all sites.

* For $\sigma=1$ the first equation makes $H+K$ symmetric. By the
  second, $2(H+K)$ is divisible by four coefficientwise. Thus $H=zH$
  modulo two and all its coefficients have the same parity. This is
  impossible. Since 2 has order $p-1$ modulo either prime, $J$ is
  irreducible over the binary field. Both nonempty proper masks are
  nonzero modulo $J$, hence so is their product $A^*B$.
* For $\sigma=-1$ the first equation gives
  $(1-z)(H+z^{-1}H^*)=0$. The second factor has constant integer
  coefficients and sum $2ab$. But the odd prime $p$ divides neither
  $a$ nor $b$.

## A reflection as the second map

Translate both rows together so that the reflection center is zero.
Then $C=B^*$. For $\sigma=1$ the skew equation factors as
$(A^*-A)(B+B^*)=0$. For $\sigma=-1$ it gives
$(A^*+A)(B-B^*)=0$. Evaluate at a primitive complex $p$th root.
A sum of a mask and its reversal cannot vanish there. Its coefficients
would have to be constant, whereas its total is $2a$ or $2b$.
The difference factor must vanish. It has zero sum, so vanishing
at that root makes it identically zero. This reflects $A$ in the first
case or $B$ in the second, contradicting the shared-color reflection
obstruction. These cases exhaust the two proposed matches.

## Small direct tests

The [control](one-color-match.py) takes all ordered disjoint $A,B$
of sizes $(h,h),(h-1,h),(h,h-1)$ and requires $A,C$ disjoint as well.
The relative shift can be scaled to one and the reflection centered
at zero. Literal digit counts test the two polynomial formulas and
both signs of the skew. The tests require that a translation never
passes both conditions, and that reflection skew passes exactly
when the indicated mask is reflected. The table gives counts of
mask assignments. The last column uses only the equal-digit
congruence modulo four.

| Period | Second map | Assignments | Skew at $\sigma=1$ | Skew at $\sigma=-1$ | Equal-digit congruence |
|---:|---|---:|---:|---:|---:|
| 5 | Shift | 35 | 15 | 0 | 0 |
| 5 | Reflection | 46 | 18 | 18 | 6 |
| 11 | Shift | 4,675 | 363 | 0 | 0 |
| 11 | Reflection | 7,130 | 1,050 | 1,050 | 90 |

~~~sh
python3 -IB one-color-match.py
~~~
