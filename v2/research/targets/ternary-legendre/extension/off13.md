# Affine matches of differently named majority colors

Use a [binary quotient](mirror-blocks.md#three-fixed-masks) of weight
13 at period 53 or 59 and remove the scalar. The deficient colors
correspond, so a match of differently named colors under an affine map
must use both majority labels. [Translations](translate13.md) and
[reflections](mirror-colors.md#different-labels-under-a-reflection) are
excluded at both periods. The search below concerns the other multipliers.
The [multipliers at 53](binary-unitary-affine-color53.md) and
[at 59](color-norms59.md#other-affine-multipliers), together with
[the reflection test](mirror-colors.md), already cover corresponding
labels. Combining the two cases rules out **every affine color match
between rows** at both periods. The [within-row calculation](inside13.md#comparing-the-two-lists-at-53)
checks the reflected survivors at 53 by a different enumeration. At 59
neither enumeration leaves any skew survivor.

## A reduction to one mask

Write $Y=UX$ and $p=3h-1$. Let $D_s$ send position $i$ to $si$ modulo
$p$. Take the affine map from the second row to the first. For $s\ne1$
a common translation puts its unique fixed point at zero, leaving the
operator $U$ unchanged. Order the labels so that $X_0=D_s Y_1$. Put
$L=D_s U$ on binary masks and write
\[
  E=X_0,\qquad D=X_1=L^{-1}E,\qquad T=D_sY_0=LE .
\]
The first two masks are $(E,D)$ in the first row and $(T,E)$ in the
reindexed second row. Each remaining mask is the complement of the union
of the first two. Thus the required conditions before checking lags are
\[
 |E|=|D|=|T|=h,\qquad E\cap(D\cup T)=\varnothing .
\]
They suffice for both partitions and the quotient relation since
$LJ=J$ on the all-ones mask $J$. For the lag tests use $(UE,UD)$ in
the original order of the second row.

Exchange the rows, reverse both and interchange labels 0 and 1.
The normalized quotient remains $U$ since $UU^*=1$ and interchanging
two labels is a common phase rotation and conjugation. The new first
mask is $(UD)^*$ and the multiplier becomes $s^{-1}$. This involution
preserves the pair equations. The only self-inverse multipliers are
$1,-1$. Use the smaller of $s,s^{-1}$ in each remaining orbit, giving
25 representatives at 53 and 28 at 59 for each $U$.

## Enumerating the sets

To favor the denser half of $E$, let $H$ be the first $(p-1)/2$ sites.
Split into two disjoint cases. Either $|E\cap H|\ge h/2$ or there are
at least $h/2+1$ sites of $E$ in the complement. In each case put the
chosen half last in the basis, reserving an anchor outside it. All
possible $E$ are even because $h$ is even. A basis for the even space
toggles each non-anchor site together with the anchor. Attach $L^{-1}$
and $L$ images to each basis vector to carry the three masks together.

The [enumerator](off13.cpp) keeps an affine space of triples.
Each remaining basis vector owns one site of $E$ on which the seed
and all other vectors are zero. For the last such vector branch on
its site $i$. A zero drops the vector. A one adds the vector to the
seed and imposes $D_i=T_i=0$. To impose this pair of linear equations,
use the first independent columns of the remaining two-bit projections
as pivots. Reject a seed whose projection lies outside their span.
Otherwise reduce the seed and every other column by those pivots
and drop the pivots. This preserves the owned sites of the remaining
vectors and gives all solutions in the branch.

Prune only by the counts of forced ones, forced zeros and the maximum
possible count in the chosen half. With at most nine variables left,
traverse the entire affine space in Gray order. Check both disjointness
conditions, all three sizes and the half condition. Optional AVX-512
instructions perform the disjointness tests on eight consecutive
assignments together. Reversing the lane order on alternate blocks
preserves the scalar order. The two half searches can encounter the
same balanced assignment before checking the final half condition.
Only its own half can emit it.

## Period 53

The [receipt](off13-53.json) and [archived masks](off13-53-masks.json.gz)
cover all 7 support classes.
All skew survivors fail the agreement test by lag 5.

| Support | Multipliers | Assignments | Disjoint | Sized | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 738835574146 | 25 | 135,493,050,112 | 405,834 | 14,989 | 13,041 | 0 | 0 |
| 8976818252114 | 25 | 135,518,983,552 | 405,786 | 15,367 | 13,278 | 0 | 0 |
| 81536280954894 | 25 | 135,525,452,416 | 404,758 | 14,907 | 12,956 | 0 | 0 |
| 97001837431075 | 25 | 135,525,621,504 | 406,521 | 15,181 | 13,114 | 0 | 0 |
| 140808433329410 | 25 | 135,516,545,024 | 405,872 | 14,992 | 13,064 | 0 | 0 |
| 175925667430658 | 25 | 135,529,454,592 | 405,002 | 15,206 | 13,132 | 0 | 0 |
| 796115423306754 | 25 | 175,780,076,416 | 6,135,512 | 117,998 | 111,930 | 546 | 0 |
| Total | 175 | 988,889,183,616 | 8,569,285 | 208,640 | 190,515 | 546 | 0 |

## Period 59

The [receipt](off13-59.json) and [archived masks](off13-59-masks.json.gz)
cover all 4 support classes.
All 142,829 balanced triples fail skew by lag 10.

| Support | Multipliers | Assignments | Disjoint | Sized | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 42147678219 | 28 | 1,513,061,401,600 | 1,438,636 | 40,507 | 35,354 | 0 | 0 |
| 152950555145 | 28 | 1,513,016,468,992 | 1,438,974 | 40,876 | 35,753 | 0 | 0 |
| 558568772617 | 28 | 1,513,067,733,376 | 1,440,382 | 41,137 | 35,936 | 0 | 0 |
| 562658353245 | 28 | 1,512,941,869,440 | 1,440,245 | 40,921 | 35,786 | 0 | 0 |
| Total | 112 | 6,052,087,473,408 | 5,758,237 | 163,441 | 142,829 | 0 | 0 |

## Checks and reproduction

Each support class records the multipliers in increasing order. For
each multiplier the two counter lists follow the order of the two
half searches. They count visited nodes, terminal spaces, assignments,
disjoint triples, triples of the required sizes, balanced triples
in the designated half, exact skew passes and pairs. The final maps
count first failures of skew and, among its survivors, agreements.

The [driver](off13.py) checks the two forward images and the inverse
representative identity on every balanced output. It computes directed
lag counts from the two words in their original indexing. The archive
contains $E$ for each such record in support, multiplier and half order.
It suffices to reproduce all balanced rows, check their rejections and
reconstruct the output digest. Verifying completeness requires the
full enumeration.

For small controls, try every unitary binary operator and every nonzero
multiplier, including $1,-1$. Enumerate both majority masks directly
and compare all $E$ with the solver at two cutoffs. At period 5 the
20 jobs give 60 balanced triples and 20 pairs. At period 11 the
330 jobs give 5,500 triples and 220 pairs. At the first support in
each larger period a [second check](off13-control.py) takes $s=1$
and expands the [translation archive](translate13.md) at shift zero.
The resulting sets agree exactly, with 1,113 masks at 53 and 1,416
at 59.

The first driver command for each period checks its archive. The
control and full run use the executable. Add the compiler option
`-mavx512f` on a supporting host to enable the eight-lane test.
Completed multipliers are checkpointed separately. Reusing a working
directory checks source and binary digests. A pair at 53 or 59 stops
the search for review.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt off13.cpp -o "$D/solve"
python3 -IB off13.py 53 \
    --compare off13-53.json --archive off13-53-masks.json.gz
python3 -IB off13-control.py "$D/solve" 53
python3 -IB off13.py 53 \
    --work "$D/work" --binary "$D/solve" --controls \
    --compare off13-53.json --archive off13-53-masks.json.gz
python3 -IB off13.py 59 \
    --compare off13-59.json --archive off13-59-masks.json.gz
python3 -IB off13-control.py "$D/solve" 59
python3 -IB off13.py 59 \
    --work "$D/work" --binary "$D/solve" --controls \
    --compare off13-59.json --archive off13-59-masks.json.gz
~~~
