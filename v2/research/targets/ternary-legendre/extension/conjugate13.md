# Conjugate reversals at quotient weight 13

Let $X,Y$ be a pair with quotient of weight 13 at period 53 or 59.
Compare $X$ with any translate and phase rotation of the conjugate
reversal $Y^\dagger$. **The distance is at least 14 at 53 and at least
13 at 59.** Equality at 13 requires the fixed letter of the comparison
to be a matched majority color at 59.
Conjugate reversal preserves the autocorrelation of a row. The
[plain reversal comparison](mirror-distance.md) has a separate bound.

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
and the [short-block bound](mirror-blocks.md) gives $d\ge13$,
increasing to 14 for a deficient letter. The [full matched-color
search](mirror-colors.md) excludes this case at 53 and for each of the
completed classes at 59. Assume henceforth $H\ne0$.

## Sparse preimages

The [inventory generator](conjugate13-inventory.py) lists all nonzero
even fixed masks $H$ of weight at most 13 by the [two information sets](mirror-distance.md#listing-all-planes-of-support-at-most-14).
Up to six basis vectors from either set suffice. The counts agree with
the complete weight distributions. For each $H$, eliminate the columns
of $K$ at its sites, keeping preimages, dependencies and a reduction
map $\rho$ modulo their span.

For $R=T\setminus H$ require
\[
 |R|\le13-|H|,\qquad \rho(KR)=\rho(H).
\]
For each nonzero size $r$ split the sites of $R$ in increasing order
after the first $\lfloor r/2\rfloor$ sites. Join the two lists by their
reduced column sums and require the first list to precede the second
in site order. Also check the empty $R$ directly. Reduction supplies
one solution inside $H$ for each match. Add every dependency there to
obtain all $T$. Verify $LT=T+H$ for each, including closure under
$T\leftrightarrow T+H$.

## Counts

The [extended inventory](conjugate13-through13.json) lists $(d,H,T)$
per support representative. The [extension driver](conjugate13-extend.py)
checks that all entries through 12 are identical to the [earlier
inventory](conjugate13-inventory.json). These are necessary difference patterns. The counts
include the two orders of the moving colors and do not test a physical
filling.

| Period | Below 9 | 9 | 10 | 11 | 12 | 13 |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 0 | 2 | 14 | 66 | 326 | 1,708 |
| 59 | 0 | 0 | 0 | 2 | 18 | 274 |

The generator also checks its complete outputs against all choices of
$T$ at 5 and 11 over all 5 and 33 binary units, keeping $H\ne0$. The
lists agree on 120 and 65,472 patterns respectively.

~~~sh
python3 -IB conjugate13-inventory.py --compare conjugate13-inventory.json
python3 -IB conjugate13-inventory.py --limit 13 --compare conjugate13-through13.json
~~~

## Completing the patterns

Write $E=A_0$, $F=A_1$ and $P=Y^\dagger$. The first two masks of
$P$ must be $E+H$ and $F+T$. The equations are
\[
          KE=H,\qquad KF=J+S+E .
\]
Indeed $A_2=J+E+F$ and $S=A_2+LF$. These two equations also give
the prescribed $T$. For a fixed pattern they are linear, with
disjointness and size tested separately.

Common conjugation exchanges $T,S$, so keep $T<S$ as integers.
Exchanging $X$ and $P$ preserves the normalized equations since
$L^2=1$. This complements the set $O=E\cap H$ inside $H$. It suffices
to keep $O$ containing the lowest site of $H$, with $|O|=|H|/2$
because $E,E+H$ have equal weights. The other sites of $E$ lie
outside $H\cup T$. In particular a site in $T\setminus H$ changes
between digits 1 and 2 and cannot have digit 0. Solve for the rest
of $E$ by the first equation.

The two weights $|F|,|F+T|$ must sum to $p-|E|$ because conjugation
exchanges the two moving labels. Taking parities gives
$|E|=h-1+(|T|\bmod 2)$ for $p=3h-1$. On $H$, the sites of $F$ are
exactly $(H\cap T)\setminus O$. The remaining sites are free outside
$H\cup E$. Solve the second equation there. This also ensures $F+T$
is disjoint from $E+H$. Enumerate every solution and impose the two
weights in $\{h-1,h\}$ and the required sum.

The [solver](conjugate13.cpp) runs twice per retained pattern. Its
second traversal exchanges $X,P$ and conjugates both, using the larger
of $T,S$ and the complementary choice of $O$. This is a bijection
of completions. It reverses pivot order and tests lags downwards from
$(p-1)/2$. The first traversal checks $4h$ disagreements and zero
skew, starting at lag 1. The second counts the six individual
same-letter and six forward transitions, requiring totals $2h-2$
and $2h$. These are equivalent on a cyclic pair.

The [driver](conjugate13.py) requires both traversals to agree on the
counts through the balanced fillings. Its small controls try all balanced
inputs directly and compare the lag counts in increasing order and
the actual pair sets, including the bijection to the second traversal.
At 5 there are 60 patterns after conjugation, with 90 balanced fillings
and 30 pairs. At 11 the counts are 32,736, 111,100 and 1,650.

## Physical counts

Each row below counts patterns after identifying $T,S$, assignments
of $E$ of the required size, all solutions for $F$, balanced fillings,
and survivors of the first six and seven lags in increasing order.

| Period | Distance | Patterns | Sized $E$ | Solutions for $F$ | Balanced | Through 6 | Through 7 | Pairs |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | [9](conjugate13-53-9.json) | 1 | 34,125 | 8,730,368 | 884,733 | 0 | 0 | 0 |
| 53 | [10](conjugate13-53-10.json) | 7 | 282,689 | 36,199,552 | 4,690,033 | 0 | 0 | 0 |
| 53 | [11](conjugate13-53-11.json) | 33 | 1,468,114 | 102,993,600 | 14,653,615 | 0 | 0 | 0 |
| 53 | [12](conjugate13-53-12.json) | 163 | 7,698,295 | 337,110,880 | 52,065,630 | 2 | 0 | 0 |
| 53 | [13](conjugate13-53-13.json) | 854 | 34,032,853 | 1,182,824,640 | 167,081,532 | 12 | 2 | 0 |
| 59 | [11](conjugate13-59-11.json) | 1 | 294,357 | 37,661,952 | 6,514,046 | 0 | 0 | 0 |
| 59 | [12](conjugate13-59-12.json) | 9 | 2,921,159 | 205,851,072 | 34,787,545 | 1 | 0 | 0 |
| 59 | [13](conjugate13-59-13.json) | 137 | 44,488,942 | 1,889,203,264 | 291,580,238 | 15 | 1 | 0 |

All three fillings surviving the first seven lags fail at lag eight.

In each receipt the patterns follow inventory order with $T<S$.
The entries give the first kernel dimension, choices of $O$, soluble
choices, assignments of $E$, those of the required size, soluble
second systems, solutions for $F$, balanced fillings, successive counts
in increasing lag order, then the decreasing counts in a nested list.
The [receipt checker](conjugate13-check.py) verifies the pattern
selection, first systems, counter identities and both ordered output
digests. The full traversal is needed to reproduce the second systems.

~~~sh
set -eu
python3 -IB conjugate13-check.py conjugate13-53-*.json conjugate13-59-*.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt conjugate13.cpp -o "$D/solve"
for p in 53 59
do
    for d in 9 10 11 12
    do
        if [ "$p" = 59 ] && [ "$d" -lt 11 ]; then continue; fi
        python3 -IB conjugate13.py "$D/work" "$p" "$d" --binary "$D/solve" --controls \
            --compare "conjugate13-$p-$d.json"
    done
    python3 -IB conjugate13-extend.py "$D/extended" "$p" --binary "$D/solve" --controls \
        --compare "conjugate13-$p-13.json"
done
~~~

Checkpoints are per pattern and direction. Repeating the same command
resumes from completed cases. Without the executable and controls the
driver verifies existing outputs. Either traversal stops at a physical
witness on the two target periods.
