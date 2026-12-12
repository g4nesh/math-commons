# Conjugate reversals at quotient weight 13

Let $X,Y$ be a pair with quotient of weight 13 at period 53 or 59.
Compare $X$ with any translate and phase rotation of the conjugate
reversal $Y^\dagger$. **The distance is at least nine at 53 and at
least eleven at 59.** Unlike [plain reversal](mirror-distance.md),
conjugate reversal preserves the original autocorrelation of a row.

## One difference determines the other two

Use the [binary normalization](mirror-blocks.md#three-fixed-masks) and
center the reflection at zero by a common translation. The quotient
$U$ remains unchanged. A common phase rotation by $c$ replaces the
comparison with phase $\alpha$ by one with phase $c^2\alpha$.
Choose $c=\alpha$ to make this phase 1. The deficient label is now
unspecified.

Use $A_i$ to mark the positions of digit $i$ in $X$, where the digits
are exponents of $\omega$. Put $L(A)=(UA)^*$ in the binary cyclic
ring and $K=1+L$. Since $L^2=1$, conjugating the letters of the reversed
row gives three difference masks
\[
 H=A_0+LA_0,\qquad T=A_1+LA_2,\qquad S=A_2+LA_1=LT .
\]
They sum to zero, so $KT=H$ and $KH=0$. The distance is
$d=|H\cup T|$. If $H=0$, a reflection matches corresponding colors
and the [short-block bound](mirror-blocks.md) gives $d\ge13$.
Assume henceforth $H\ne0$.

## Sparse preimages

The [inventory generator](conjugate13-inventory.py) lists all nonzero
even fixed masks $H$ of weight at most 12 by the [two information sets](mirror-distance.md#listing-all-planes-of-support-at-most-14).
Up to six basis vectors from either set suffice. The counts agree with
the complete weight distributions. For each $H$, eliminate the columns
of $K$ at its sites, keeping preimages, dependencies and a reduction
map $\rho$ modulo their span.

For $R=T\setminus H$ require
\[
 |R|\le12-|H|,\qquad \rho(KR)=\rho(H).
\]
For each nonzero size $r$ split the sites of $R$ in increasing order
after the first $\lfloor r/2\rfloor$ sites. Join the two lists by their
reduced column sums and require the first list to precede the second
in site order. Also check the empty $R$ directly. Reduction supplies
one solution inside $H$ for each match. Add every dependency there to
obtain all $T$. Verify $LT=T+H$ for each, including closure under
$T\leftrightarrow T+H$.

## Counts

The [receipt](conjugate13-inventory.json) lists $(d,H,T)$ per support
representative. These are necessary difference patterns. The counts
include the two orders of the moving colors and do not test a physical
filling.

| Period | Below 9 | 9 | 10 | 11 | 12 |
|---:|---:|---:|---:|---:|---:|
| 53 | 0 | 2 | 14 | 66 | 326 |
| 59 | 0 | 0 | 0 | 2 | 18 |

The generator also checks its complete outputs against all choices of
$T$ at 5 and 11 over all 5 and 33 binary units, keeping $H\ne0$. The
lists agree on 120 and 65,472 patterns respectively.

~~~sh
python3 -IB conjugate13-inventory.py --compare conjugate13-inventory.json
~~~
