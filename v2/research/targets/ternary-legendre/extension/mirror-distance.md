# Distance from a plain reversal at quotient weight 13

Remove the scalar of the minimum-weight quotient so that corresponding
colors have the same names. Compare the first row $X$ with the second
row read backwards, starting at any site. There is **no conjugation** in
this comparison. The distance $d$ counts unequal letters.

**At period 53, $d$ is even and at least 16. At period 59, $d$ is even
and at least 14.** Equality at 14 requires a corresponding color match
under this reflection. At 53 the [full search for a matched color](mirror-colors.md#period-53)
excludes that kind of match entirely. At 59 it is also excluded for
[the first three representatives](mirror-colors.md#period-59), where $d\ge16$.

## Differences of the color masks

By the [binary normalization](mirror-blocks.md#three-fixed-masks),
take the quotient $U$ from the seven representatives at 53 or the four
at 59. A common translation centers the reflection at zero and preserves
$U$. Write $P=Y^*$ for the plain reversal of the second row. Let
$A_i,B_i$ mark digit $i$ in $X,P$ respectively, where the three digits
denote the powers of $\omega$. In the binary cyclic ring,
\[
  B_i=(UA_i)^*,\qquad D_i=A_i+B_i=KA_i,\qquad
  K(H)=H+(UH)^*.
\]
The symmetric matrix $K$ has square zero and rank $m=(p-1)/2$.
Its image $C$ is self-orthogonal and consists of all even words in its
kernel. Since each changed position belongs to two differences,
\[
 D_0+D_1+D_2=0,\qquad
 d=|D_0\cup D_1|=\tfrac12\sum_i |D_i|.
\]
Both individual weights and the intersection size are even by
self-orthogonality. This proves the parity of $d$.

If all differences vanish, the rows are affine copies, excluded at
[53](affine53-words.md) and [59](affine59-search.md). If just one
vanishes, the two nonzero differences coincide. Their support is the
block called $C$ in the [short-block search](mirror-blocks.md), so
$d\ge14$. This use of the earlier result concerns a matched color only.

Otherwise the three differences are the nonzero words of a plane
(two-dimensional subspace) in $C$. We can order them by weight and
then by mask value. Every common permutation of the letters is a
rotation of the alphabet followed by an optional conjugation. Both
operations preserve a binary quotient and the pair condition.

## Listing all planes of support at most 14

Reduce the columns of $K$ to get a basis of $C$ whose restriction to
$m$ coordinates is the identity. In this order its matrix is $[I\ M]$.
Self-orthogonality gives $MM^\mathsf{T}=I$, so a second set of $m$
independent coordinates exists in the remaining $m+1$. A word of
weight at most 10 has at most five ones on at least one of the two
disjoint sets. Enumerate sums of up to five rows in each corresponding
systematic basis. Deduplicate and check weight.

The lowest nonzero weights are at least 6 at 53 and 8 at 59. For
$d\le14$ the sum of the three weights is at most 28. The second
smallest is at most 11 and hence at most 10. We therefore have both
of the first two words in the list. Form their sum and require that
it be last in the order, even if it has weight greater than 10.
The [inventory](mirror-distance-inventory.json) gives all three masks
of each plane and the weight profiles. The [generator](mirror-distance-inventory.py)
also checks the weight counts against the earlier full distributions.

| Period | Planes with $d<12$ | At 12 | At 14 |
|---:|---:|---:|---:|
| 53 | 0 | 15 | 1,050 |
| 59 | 0 | 0 | 25 |

## Solving one plane

On each of the $d$ changed sites the two differences specify the
unordered pair of letters. Choose one of the two orders independently
at each site. Call the resulting sets for color $i$ in $X,P$ respectively
$H_i,H'_i$. Require $|H_i|=|H'_i|=|D_i|/2$ because the two rows have
the same composition by color. On the common sites $R$, write $F_i$
for the shared positions of each letter. Solve
\[
 K F_i=D_i+K H_i,\qquad \operatorname{supp} F_i\subseteq R
 \quad(i=0,1).
\]
Both affine systems have the same kernel. For each soluble choice,
enumerate each solution space separately. The two masks must be
disjoint, and $F_2$ is the complement of their union in $R$.
The third equation follows by summing since $KJ=0$ for the all-ones
word $J$. All three sizes must be $h-1$ or $h$, where $p=3h-1$.

Let $I_j(A,B)$ count transitions from $A$ to $B$ at lag $j$ minus
those from $B$ to $A$. The skew condition for the original pair is
$I_j(A_0,A_1)=I_j(B_0,B_1)$ because reversal changes the sign. It is
equivalent to equality of the two summed directed counts, since each
row's transition matrix has identical row and column marginals.
Bilinearity over the integers cancels the common term, giving
\[
 I_j(F_0,H_1-H'_1)+I_j(H_0-H'_0,F_1)
   = I_j(H'_0,H'_1)-I_j(H_0,H_1).
\]
This is a join of two lists. The [solver](mirror-distance.cpp)
encodes nine lags with consecutive powers of 128 modulo $2^{64}$.
An exact match always gives equal keys. Among disjoint masks of the
required weights each residual has absolute value at most $2h\le40$,
so reduction modulo 128 and division by 128 successively recover
zero residuals from an equal key. The solver rechecks these lags
directly, then all remaining lags up to $m$. Finally it tests for
$2h-2$ total agreements at every nonzero lag.

## Counts and checks

The two joins use lags $1,\ldots,9$ and $m,m-1,\ldots,m-8$.
The table gives the numbers of choices of orders, choices with equal
sizes on the changed set, choices with both systems soluble, masks
visited per list before size checks, disjoint balanced pairs from each
join, common exact skew survivors and physical pairs.

| Period | Distance | Orders | Equal sizes | Soluble | Per list | Low lags | High lags | Skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | [12](mirror-distance-53-12.json) | 61,440 | 5,398 | 3,184 | 417,333,248 | 3,220 | 2,768 | 0 | 0 |
| 53 | [14](mirror-distance-53-14.json) | 17,203,200 | 1,307,176 | 671,214 | 21,994,340,352 | 43,908 | 41,864 | 22 | 0 |
| 59 | [14](mirror-distance-59-14.json) | 409,600 | 30,680 | 15,970 | 4,186,439,680 | 9,482 | 9,208 | 2 | 0 |

Of the 22 exact skew survivors at 53, twenty fail the agreement count
at lag 1. The other two give $(30,38,38)$ at lag 3 in place of
$(34,36,36)$. The two exact skew survivors at 59 exchange $X$ and $P$.
For the original rows both give $(34,42,42)$ at lag 1 in place of $(38,40,40)$.
The receipts include all exact skew survivors as $D_0,D_1,A_0,A_1$.
Their ten counters insert the two separate size-filtered list lengths
after the per-list column.

The [checker](mirror-distance.py) counts admissible orientations a
second way. It takes all half-size subsets of each of $D_0,D_1$ and
joins complementary choices on the intersection, testing the two
targets modulo the span of the common-site columns. It compares both
searches through the separate list lengths and requires the identical
set of exact skew survivors. It reconstructs the original rows and
checks every directed lag literally for each survivor.

At periods 5 and 11 the checker enumerates balanced words directly
for every binary unitary operator. The same ordering of differences
is used. These controls include positive cases.

| Period | Operators | Planes | Exact skew | Pairs |
|---:|---:|---:|---:|---:|
| 5 | 5 | 5 | 20 | 20 |
| 11 | 33 | 5,115 | 4,950 | 1,100 |

## Reproduction

Run in this directory. Adding the optional argument `--short-work` with
the work directory of the earlier short-block search compares the actual
lists of short even masks. Each plane has a checkpoint for each join.
Repeat a command with the same work directory to resume, or omit the
binary and controls to check already completed outputs. Use a fresh
directory to repeat the enumeration.

~~~sh
set -eu
python3 -IB mirror-distance-inventory.py --compare mirror-distance-inventory.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt mirror-distance.cpp -o "$D/solve"
python3 -IB mirror-distance.py "$D/work" 53 12 --binary "$D/solve" --controls \
    --compare mirror-distance-53-12.json
python3 -IB mirror-distance.py "$D/work" 53 14 --binary "$D/solve" \
    --compare mirror-distance-53-14.json
python3 -IB mirror-distance.py "$D/work" 59 14 --binary "$D/solve" \
    --compare mirror-distance-59-14.json
~~~
