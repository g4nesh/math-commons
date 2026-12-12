# Distance after translating corresponding colors

At periods 53 and 59, suppose a ternary Legendre pair has quotient weight
13. Remove the scalar from the quotient and use corresponding labels.
**Every translation leaves at least 12 changed sites.** For comparisons
with an additional relative rotation see [the rotation bound](rotate13.md).

## Marking a color

Use $p=3h-1$ and the [shifted representatives](translate13.md#the-shifted-operators)
$V=Z^q U$. In the binary cyclic ring the three colors in the second
word are the images under $V$ of the corresponding colors in the first.
Each pair of corresponding masks has the same size and
[differs at six or more sites](close13.md). The three difference
weights are even and sum to twice the distance $d$.

Thus $d\ge9$. If $d\le11$, one difference has weight exactly six.
Mark that color and call its masks $E,B=VE$, with $|E|=|B|=k$ in
$\{h-1,h\}$. Write $F,G=VF$ for a second color, choosing the deficient
one if $k=h$. It has size $s=2h-1-k$. This choice is possible by a
common permutation, which preserves the binary quotient and pair
equations. A pair can have more than one marking.

Put $D=E+B$. Center its six positions at sum zero modulo $p$ by a common
translation. This is unique since $6$ is invertible. Let $J$ be the
all-ones mask and use the even inverse $M$ satisfying
$(1+V)M=1+J$ from [the short difference calculation](close13.md).
Recover $E$ from $MD$ if the weight is $h$, or from $MD+J$ if that
weight is $h-1$. The alternatives cannot overlap. Require $B=E+D$ to
have the same size.

## Joining the remaining changes

Put $P=E\cup B$ and let $C$ be its complement. At sites in $E\cap B$
the marked color stays fixed. Every site of $D$ changes and away from
$P$ only the two other colors can switch. Thus
\[
  F+G=T+R,\qquad T\subseteq D,\quad R\subseteq C,\quad |R|=d-6 .
\]
The third difference is $D+T+R$. For $\pi=s\bmod 2$ the only possible
second masks are
\[
 F=M(T+R)+\pi J,\qquad G=F+T+R .
\]
The difference must be even for $VF=G$. On $E$ the mask $F$ must be
zero. On $B$ it must agree with $T$ so that $G$ vanishes there.
These two restrictions are equivalent to
\[
  (MT)|_P + (T\cap B) = (MR)|_P + \pi P .
\]

Eliminate the six columns on the left over the binary field. Keep the
preimages of the pivots and the dependencies. The constant term reduces
to zero, using $T=0$ for $\pi=0$ and $T=D$ for $\pi=1$ since in that
case $MD=E$. Reduce the column for each site of $C$ by the same pivots.
The remaining test is that the reduced columns on $R$ sum to zero.

The [enumerator](translated-distance.cpp) groups all pairs of sites
of $C$ by their reduced sum. For $r=3,4,5$, choose the first $r-2$
sites of $R$ and look up the last two by this sum, requiring them to
follow the others in increasing order. Each soluble $R$ occurs exactly
once for the given $D$. The recorded preimages give one solution for
$T$ and adding all dependencies gives the full set. Check even parity
and the lower bound of six for both other differences, then the sizes
and forward images. Finally test the sum of the two lag skews and the
total number of agreements at every lag up to sign.

## Coverage

The [period-53 receipt](translated-distance-53.json) covers 323
operators, each with 433,160 centered choices of $D$. It records
444,447 deficient and 948,140 majority markings after the two size
tests. The [period-59 receipt](translated-distance-59.json) covers
236 operators with 763,686 choices each, giving 388,925 deficient and
822,975 majority markings. These counts use one representative per
shift orbit.

| Period | $d$ | Soluble $R$ | Solutions $(T,R)$ | Parity and bounds | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 9 | 501,510 | 623,294 | 222,858 | 47,628 | 0 | 0 |
| 53 | 10 | 3,074,727 | 3,776,038 | 2,332,053 | 429,205 | 11,073 | 0 |
| 53 | 11 | 15,552,661 | 18,984,048 | 13,170,478 | 2,268,806 | 0 | 0 |
| 59 | 9 | 181,773 | 228,738 | 75,470 | 15,404 | 0 | 0 |
| 59 | 10 | 1,183,043 | 1,459,757 | 866,032 | 151,450 | 5,412 | 0 |
| 59 | 11 | 6,404,170 | 7,810,532 | 5,429,216 | 879,832 | 0 | 0 |

Each case gives the shift $q$, its orbit size, $M$, the two marking
counts, the six counters in the table for each of the three distances
and the number of reflected matches among the skew survivors. The
archives at [53](translated-distance-53-skew.json.gz) and
[59](translated-distance-59-skew.json.gz) give $(q,D,E,F,T,R)$
for each skew survivor in support order.

All 16,485 such records are at distance ten. In every one, a single
reflection maps both marked colors and hence the whole first row to
the second. Each fails the agreement test by lag 5. These are counts
with markings, so they need not be distinct under the pair symmetries.

## Reproduction

The [archive checker](translated-distance-check.py) applies $V$ directly
to every stored pair of masks. It checks all directed counts at every
lag, searches all reflection centers and compares with the receipts.
Completeness of the search before the skew test requires the full run.

The [driver](translated-distance.py) also checks every balanced output.
Its inventory option independently enumerates centered differences and
counts both marking sizes for each operator. At period 11, direct
enumeration of the marked sets, outside changes and all inside subsets
agrees with the join on all 96 tests using widths 2, 4 and 6. There
are 15,340 balanced records, 920 passing skew and 210 pairs.

~~~sh
set -eu
python3 -IB translated-distance-check.py translated-distance-53.json translated-distance-59.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt translated-distance.cpp -o "$D/solve"
for p in 53 59
do
    python3 -IB translated-distance.py "$D/work" "$p" --binary "$D/solve" --controls \
        --inventory --archive "translated-distance-$p-skew.json.gz" \
        --compare "translated-distance-$p.json"
done
~~~

Each completed operator leaves one checkpoint. The driver verifies
source and executable digests on resumption, and stops for review
if it finds a physical pair.
