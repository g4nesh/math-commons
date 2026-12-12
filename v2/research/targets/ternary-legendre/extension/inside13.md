# Affine equivalence of majority colors within a row

Suppose a ternary Legendre pair at period 53 or 59 has quotient of weight
13. Let $p=3h-1$. The six color masks across the two rows belong to
**six distinct affine orbits with trivial stabilizers**. Together they
have 16,536 distinct images at 53 and 20,532 at 59.
The question here is whether an affine map of the sites
can send the $h$ positions of one majority letter to the $h$ positions of
the other **in the same row**. The [cross-row test](off13.md) has different
constraints.

## Translations and reflections

The [Fourier bound for one word](majority-translation.md) rules out
translations at every odd period, independently of the quotient.
Here is a second proof using the relation between the two rows.

Use the [binary normalization](mirror-blocks.md#three-fixed-masks)
$Y=UX$, with $UU^*=1$. Name the two majority masks of the first row
$E,F$, so their mates are $B=UE,G=UF$. We may choose the row containing
the match first. Exchanging the rows and reversing both restores the
same $U$ since $U^{-1}=U^*$.

If $F=Z^qE$, the quotient commutes with translation, so $G=Z^qB$.
The case $q=0$ contradicts disjointness. At lag $q\ne0$ let $n_{ij}$
count all transitions from digit $i$ to digit $j$ in the two rows.
Use digits $0,1$ for $E,F$ and their mates. Every digit has as many
incoming transitions as outgoing. Consequently
\[
 n_{01}-n_{10}=n_{12}-n_{21}=n_{20}-n_{02}.
\]
Their sum is zero by the pair equations. Now $n_{01}=2h$ forces
$n_{10}=2h$, so another shift by $q$ takes each second mask back to
the first. This would fix $E$ by the nonzero shift $2q$. The argument
applies to every binary quotient with the corresponding mask relation.

A reflection sending $E$ to $F$ also sends $F$ to $E$ and fixes the
deficient mask. This would give a [conjugate reflection](conjugate.md)
of the row. It is excluded at both periods.

## The remaining multipliers

Translate both rows together to put the unique fixed point of the affine
map at zero. The normalization is preserved. Thus $F=D_sE$ with $D_s$
multiplication of positions by $s$, where $s\ne\pm1$. Exchanging the
two majority labels replaces $s$ by $s^{-1}$, so it suffices to use
the smaller of each inverse pair. There are 25 representatives at 53
and 28 at 59.

Disjointness excludes site zero from $E$. On the nonzero sites
multiplication by $s$ gives $c=(p-1)/m$ cycles, where $m$ is the
multiplicative order of $s$. Exactly the independent sets of size $h$
on these cycles satisfy $E\cap D_sE=\varnothing$. For each such $E$
the remaining tests before checking lags are
\[
  B=UE,\qquad G=U D_s E,\qquad
  B\cap G=\varnothing,\qquad |B|=|G|=h .
\]
Since $U$ fixes the all-ones mask, these tests also give the correct
third mask.

The [enumerator](inside13.cpp) orders the cycles by their least element,
following multiplication by $s$ from that element. Split the list of sites
into two equal halves. If $c$ is odd one cycle is cut and at most two
edges cross. Enumerate independent sets of size at most $h$ inside each
half. Group them by size and by which crossing edges have an endpoint
selected. Combine lists of complementary sizes with disjoint edge flags.
Every eligible $E$ occurs once. Each list entry already carries its
contributions to $B,G$, so joining takes two binary additions and a
disjointness check before the size tests.

## Independent counts

For a cycle of length $m$ and a path of length $a$ in vertices the
independence polynomials are
\[
 C_m(t)=\sum_{i=0}^{\lfloor m/2\rfloor}
   \frac m{m-i}\binom{m-i}{i}t^i,\qquad
 P_a(t)=\sum_{i=0}^{\lfloor(a+1)/2\rfloor}
   \binom{a-i+1}{i}t^i.
\]
For the path, subtract $0,1,\ldots,i-1$ in order from the selected
positions. For a cycle, split according to whether a particular
vertex is selected. The case $m=2$ has polynomial $1+2t$.

The [driver](inside13.py) checks the count before testing the second row
against $[t^h]C_m(t)^c$. For each half it checks the sum through degree
$h$ of $C_m(t)^{\lfloor c/2\rfloor}$, including the factor $P_{m/2}(t)$
when $c$ is odd. These counts do not require enumerating either list.

## Period 53

The [receipt](inside13-53.json) and [archived masks](inside13-53-masks.json.gz)
cover all 7 support classes.
All skew survivors fail the agreement test by lag 5.

| Support | Multipliers | Independent sets | Disjoint | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 738835574146 | 25 | 87,642,182,576 | 42,016 | 10,014 | 0 | 0 |
| 8976818252114 | 25 | 87,642,182,576 | 42,005 | 10,068 | 0 | 0 |
| 81536280954894 | 25 | 87,642,182,576 | 41,865 | 10,037 | 0 | 0 |
| 97001837431075 | 25 | 87,642,182,576 | 41,568 | 10,010 | 0 | 0 |
| 140808433329410 | 25 | 87,642,182,576 | 41,642 | 9,982 | 0 | 0 |
| 175925667430658 | 25 | 87,642,182,576 | 42,151 | 10,099 | 0 | 0 |
| 796115423306754 | 25 | 87,642,182,576 | 350,285 | 64,597 | 546 | 0 |
| Total | 175 | 613,495,278,032 | 601,532 | 124,807 | 546 | 0 |

## Comparing the two lists at 53

The 546 skew survivors in this search and the 546 in the
[cross-row calculation](off13.md#period-53) describe the same reflected
pairs. Both counts are before the agreement test. The following
correspondence gives an additional check on both enumerations.

Suppose $B=Z^t E^*$ and $G=Z^t F^*$. In cross-row coordinates
$E=D_sG$ implies
\[
   F=Z^t D_a E,\qquad a=-s^{-1}\pmod p .
\]
The inequality $s<s^{-1}$ between positive representatives implies
$a<a^{-1}$. Subtract the fixed point $t/(1-a)$ from the positions of
both rows. In these new coordinates $F=D_aE$. Write the new reflection
parameter as $v$. Then
\[
  U D_a E=G=Z^v D_a E^*
    =Z^{(1-a)v}(D_a U)D_a E .
\]
Cancel the nonempty proper mask $D_a E$ on the primitive component.
Both operators are odd, so the equality holds also at 1. This gives
$U=Z^{(1-a)v}D_a U$. At 53 the supports used here have position sum
zero. Taking position sums forces $v=0$. Thus $D_a U=U$. Conversely
a simultaneous reflection at zero with $F=D_a E$ gives the cross-row
match for $s=-a^{-1}$.

Only the [quartic support](binary-unitary-53-quartic.md) has a
nonidentity stabilizer. The [comparison](affine13-check.py) tests the
reflection of both masks directly on every balanced entry. For each
multiplier it requires the reflected count to equal the skew count,
since every reflection passes skew. It checks equality of the transported
sets of first masks and closure under the 13 stabilizing dilations.
These orbits have size 13 since a set of 18 sites cannot be a union
of cycles of lengths 1 and 13 with only one fixed point.

| Cross-row $s$ | Within-row $a$ | Reflected records | Dilation orbits |
|---:|---:|---:|---:|
| 4 | 13 | 117 | 9 |
| 6 | 44 | 78 | 6 |
| 7 | 15 | 65 | 5 |
| 11 | 24 | 78 | 6 |
| 17 | 28 | 91 | 7 |
| 37 | 10 | 117 | 9 |
| Total | | 546 | 42 |

~~~sh
python3 -IB affine13-check.py 53
~~~

## Distinct affine orbits

At 53 the two masks within either row have now been checked for every
multiplier. The deficient mask has different size. For opposite rows
the [corresponding-label search](mirror-colors.md#period-53) and the
[different-label search](off13.md#period-53) together exclude every
match. Thus **the six color masks lie in six distinct affine orbits**
at quotient weight 13.

Each mask also has trivial affine stabilizer. The [deficient
case](binary-unitary-six-reflected53.md) is known, and
[neither majority mask has a reflection](binary-unitary-majority-reflected53.md).
A nonzero translation cannot fix a nonempty proper set at prime period.
Any other nonidentity affine map at 53 is conjugate by translation to
multiplication by a unit. A unit of even order has a power equal to
$-1$, which would give a reflection. A nonidentity unit of odd order
has order 13, with one fixed position and cycles of length 13.
An invariant set would have size 0 or 1 modulo 13, excluding 18.
Consequently the six families of affine images at period 53 have
$6\cdot53\cdot52=16{,}536$ distinct sets in total.

## Period 59

The [receipt](inside13-59.json) and [archived masks](inside13-59-masks.json.gz)
cover all 4 support classes.
All 106,468 balanced choices fail skew by lag 10.

| Support | Multipliers | Independent sets | Disjoint | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 42147678219 | 28 | 1,435,017,710,280 | 121,613 | 26,426 | 0 | 0 |
| 152950555145 | 28 | 1,435,017,710,280 | 122,404 | 26,524 | 0 | 0 |
| 558568772617 | 28 | 1,435,017,710,280 | 121,673 | 26,722 | 0 | 0 |
| 562658353245 | 28 | 1,435,017,710,280 | 122,355 | 26,796 | 0 | 0 |
| Total | 112 | 5,740,070,841,120 | 488,045 | 106,468 | 0 | 0 |

Thus at 59 each row separately has three distinct affine orbits of
color masks. The deficient size again separates the third color.
By the [stabilizer calculation](reflected59.md) all three orbits are
free, giving $3\cdot59\cdot58=10{,}266$ distinct images per row.
Across the rows, [different labels](off13.md#period-59) and
corresponding labels under [reflection](mirror-colors.md#period-59)
or [other multipliers](color-norms59.md#other-affine-multipliers)
are both excluded.
Hence the six color masks have $6\cdot59\cdot58=20{,}532$ distinct
images. The [archive comparison](affine13-check.py) checks all 142,829
cross-row and 106,468 within-row balanced entries. No entry gives a
simultaneous reflection, in agreement with the empty skew lists.

~~~sh
python3 -IB affine13-check.py 59
~~~

## Checks and reproduction

The receipt gives each multiplier, the number of crossing edges, the
number of independent subsets on either half through size $h$, the five
table counters and first failures by lag. The archive gives all balanced
$E$ in traversal order. The driver reconstructs both words, verifies the
inverse relabeling and checks directed lag counts on every balanced
output. The archive and receipt together reproduce the ordered output
digest. Repeating the full enumeration checks completeness.

At periods 5 and 11 the controls enumerate all $h$-subsets directly.
They check every binary unitary operator and every multiplier except 1,
including $-1$, and compare both inverse representatives. At 5 there are
15 jobs with 40 balanced choices and 20 pairs. At 11 there are 297
jobs with 3,740 balanced choices and 220 pairs.

The optional compiler flag `-mavx512f` enables eight simultaneous
disjointness tests on a supporting CPU. For each period the first
driver command checks the stored results and the second redoes the
enumeration. A completed multiplier has its own checkpoint. A pair
at 53 or 59 stops the search for review.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt inside13.cpp -o "$D/solve"
python3 -IB inside13.py 53 \
    --compare inside13-53.json --archive inside13-53-masks.json.gz
python3 -IB inside13.py 53 \
    --work "$D/work" --binary "$D/solve" --controls \
    --compare inside13-53.json --archive inside13-53-masks.json.gz
python3 -IB inside13.py 59 \
    --compare inside13-59.json --archive inside13-59-masks.json.gz
python3 -IB inside13.py 59 \
    --work "$D/work" --binary "$D/solve" --controls \
    --compare inside13-59.json --archive inside13-59-masks.json.gz
~~~
