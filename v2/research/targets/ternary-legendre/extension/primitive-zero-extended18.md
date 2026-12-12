# A common-letter constraint at extended weight 18

Suppose a period-59 ternary Legendre pair is aligned so that the
difference vanishes at a primitive root over the four-element field.
Consider either of the following cases.

* The two words differ at 17 sites.
* They differ at 18 sites and have the same deficient letter.

Append the deficient letter of each row as its 60th symbol. Then **the
extended words agree on exactly 14 copies of each letter**. In the first
case these are already the common sites on the original 59 positions.
In the second case the original common counts are 13 for the deficient
letter and 14 for each other letter. For 18 changes with different
deficient letters, [extended weight 19](primitive-zero-extended19.md)
gives common counts of 13, 13 and 15. The [physical completion](asymmetric59-weight18.md#the-rank-30-bound)
excludes that last case.

## Six projective orbits

The [principal-sum calculation](primitive-zero-extension59.md) shows
that the deficient letters are distinct at distance 17. In either case
the extended difference has weight 18. Its entries are zero at common
sites and give the missing letter at changed sites. We show that every
word of this extended weight contains each of the three nonzero letters
**exactly six times**. This sharpens the elementary congruence test,
which also allowed counts $2,6,10$.

Fix one primitive factor as in the [distance audit](primitive-distance-audit.md).
Encode a finite word by bit planes $a,b$ for the coefficients of
$1,\omega$. Bit $j$ refers to site $j$. Each of the six seeds below
has finite weight 17. Append its sum. Verify the counts directly and
puncture all 60 coordinates in turn, using $x\mapsto -1/(x-t)$ for a
finite puncture $t$ and the identity for infinity. These maps preserve
the extended code by the [projective action](primitive-zero-extension59.md#coordinate-sums-in-the-extended-code).
They have determinant one, so the symbols are simply permuted.

To count distinct images, center the support of each finite word at
zero using its centroid. Take the least pair of masks under all 58
multipliers, conjugating at nonsquare multipliers, and all three
nonzero scalars. The orbit size equals 59 times the number of distinct
centered images. Every projective transformation with the same puncture
differs by an affine transformation of the remaining line. Thus this
enumeration covers the full orbit under projective changes and scalars.

The four middle counts give the numbers of distinct finite classes
by weight and orbit size. The last column counts extended words, with
coordinates and field symbols fixed.

| $a$ | $b$ | 17, size 5,133 | 17, size 10,266 | 18, size 5,133 | 18, size 10,266 | Words |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 25274937 | 146508824915378697 | 0 | 9 | 2 | 20 | 307,980 |
| 403899337 | 288247968609928837 | 1 | 4 | 1 | 10 | 153,990 |
| 2853218864 | 18017718695403552 | 0 | 3 | 2 | 6 | 102,660 |
| 2857644416 | 153263125424320772 | 1 | 4 | 1 | 10 | 153,990 |
| 52078098468 | 72102141442414596 | 0 | 3 | 2 | 6 | 102,660 |
| 71407272624 | 3377981067395616 | 0 | 3 | 2 | 6 | 102,660 |
| **Total** | | **2** | **26** | **10** | **58** | **923,940** |

No centered key occurs in two rows of this table. The weight-17
classes contribute 277,182 words, exhausting the audited weight-17
population. The weight-18 classes contribute 646,758, exhausting the
weight-18 population with zero sum. These are exactly the two ways to
puncture an extended word of weight 18. Every operation used above
preserves the unordered triple of nonzero counts. This proves the
claim at the chosen factor, and conjugation gives the other one.

## From missing letters to orientations

Each extended physical row contains 20 copies of every letter. On the
18 changed positions each letter is missing six times, so it occurs
in exactly 12 of the 36 changed entries across both rows. The two rows
have identical common sites, hence each contains six copies of the
letter on its changed sites and 14 on common sites.

Index the three letters cyclically. For a missing letter $i$, a positive
change is from $i+1$ to $i+2$, and a negative change is the reverse.
Write $k_i$ for the number of positive changes missing $i$. The first
row's changed count of letter $i$ is $k_{i-1}+6-k_{i-2}=6$. Thus
$k_0=k_1=k_2=k$. The extended transition table has 14 on the diagonal,
$k$ on one cyclic off-diagonal and $6-k$ on the other.

At finite distance 17 choose the order of the rows to make the change
at infinity positive. For the missing letter there, choose the other
$k-1$ positive changes from five sites. For each other letter choose
$k$ from six. There are
\[
          \sum_{k=1}^6 \binom5{k-1}\binom6k^2=7{,}592
\]
orientations up to exchange. Equivalently one can require the first
finite change to be positive. Each orientation determines the ordered
deficits and asks for 14 common copies of each letter. This gives
**197,392** tasks across the 26 asymmetric shapes before the power and
norm tests. At distance 18 with matching deficits, the count up to
exchange is $\frac12\sum_{k=0}^6\binom6k^3=7{,}592$ per shape for each
choice of the common deficient letter.

## Number of fillings at weight 17

Use the [two primitive evaluations](asymmetric59-lift.md#from-the-actual-roots-to-two-finite-fields)
of the physical pair equations. On each of the 26 canonical asymmetric
shapes the half-mask lies outside the binary span of the 17 supported
terms. Thus every signed norm source is nonzero. For fixed signs,
deficits and norm-one phase, the binary system has $2\cdot42=84$
unknowns. Its rank is 84 for 14 shapes and 83 for the other 12. There
is therefore at most one filling per phase for the first group and at
most two for the second. These ranks and orientation counts do not
decide whether any of the fillings satisfies the integer lag equations.

## Replay

The [checker](primitive-zero-extended18.py) verifies polynomial
membership of the six seeds and all 360 punctures. It checks disjoint
keys and orbit masses, counts orientations by a separate loop over
$2^{16}$ choices and recomputes all 26 ranks. The optional catalog
check compares all 96 keys and their sizes to the radius-seven search.

~~~sh
python3 -IB primitive-zero-extended18.py
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt primitive-distance-audit.cpp -o "$D/audit"
"$D/audit" --orbit59 > "$D/c59"
python3 -IB primitive-zero-extended18.py --catalog59 "$D/c59"
~~~
