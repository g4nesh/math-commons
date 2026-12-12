# Translated majority colors at quotient weight 13

**At period 53 and quotient weight 13, no color of one row is a translate
of any color of the other row.** The statement includes translation by
zero. The search below covers both differently named majority colors.
The corresponding labels have a direct obstruction at 53 and 59.

## The shifted operators

Write $p=3h-1$. Use the [binary normalization](mirror-blocks.md#three-fixed-masks)
for one of the [seven supports at 53](binary-unitary-53-census.md)
or [four at 59](hermitian59.md). The two rows have the same deficient
label. After allowing all relative translations, the second row's mask
for each label is $VA$ when the first mask is $A$, where $V=Z^qU$,
$0\le q<p$, and $VV^*=1$ in the binary cyclic ring.

No nonempty proper mask $A$ can satisfy $VA=A$. Indeed 2 has order $p-1$
modulo each prime, so the primitive part of the ring is a field. The
only masks vanishing there are zero and the all-ones mask $J$.
Cancellation gives $V=1$ on this part. The masks also agree at 1
since $V$ has odd weight. This would make $V$ a monomial of weight 1.

For a fixed representative $U$, group the $p$ translates $V$ by
multiplication of positions by nonzero residues. This is a simultaneous
dilation of both words and preserves the pair equations. For each least
unused shift take its entire orbit among the $p$ translates. The
[driver](translate13.py) checks that the groups partition the shifts.
This gives 53 cases for each of the first six supports at 53 and five
for the last. At 59 there are 59 cases per support.

## A single unknown mask

The only possible match of different labels is between the two majority
colors. By a common alphabet permutation make the first label 1 and
the second $\omega$. The first row has masks $E,D$ for these letters,
the second has $T,E$. Therefore
\[
 D=V^*E,\qquad T=VE,\qquad E\cap(D\cup T)=\varnothing,\qquad
 |E|=|D|=|T|=h.
\]
The last two masks are the respective complements of $E\cup D$ and
$E\cup T$. Their relation follows from $VJ=J$.

Apply the [strict prefix condition](translated59.md#a-prefix-search-with-linear-constraints)
to $E$. The increments $pE_i-h$ sum to zero and the first $p$ partial
sums, including the initial zero, are distinct modulo $p$. Start at
the minimum to get the unique cyclic reading with more than $jh/p$
ones in each nonempty proper prefix of length $j$.

The [enumerator](translate13.cpp) starts with all even masks $E$ and
the two images. Branch on successive bits of $E$ subject to the prefix
inequalities and available positions. For a one, also force zeros
in $D,T$ at that site. All these conditions are linear over the binary
field. When at most seven free bits remain, visit the entire space
and recheck disjointness, the three sizes and the prefix inequalities.

## Independent rejection of the balanced list

For lag $j$, the difference of the two directed transition counts for
the pair is three times the signed count from letter 1 to $\omega$,
after subtracting the reverse transitions. This follows from equality
of row and column sums in each transition table. Hence for a pair the
integer histogram
\[
      L_j=\sum_{i\in E}(D_{i+j}-T_{i+j})
\]
is symmetric in $j,-j$. The enumerator checks that symmetry and
then the summed agreement counts.

Independently, every odd moment $\sum_j j^k L_j$ must vanish modulo
$p$. The first moment is $h(\sum_{x\in D} x-\sum_{x\in T}x)$.
For each entry of a compressed list, the driver reconstructs the two
other masks from $E$, verifies the ordered output digest including the
search counters, and finds the first odd moment that fails. The list
is sufficient to check rejection. Checking completeness uses the
enumeration.

## Period 53

The [receipt](translate13-53.json) covers 323 shifted operators and 5,339 canonical balanced
triples. The [compressed masks](translate13-53-masks.json.gz) give one $E$
per triple. No triple passes all skew tests. The final columns count
first failures by moment degree.

| Support | Operators | Balanced | Degree 1 | Degree 3 | Degree 5 |
|---:|---:|---:|---:|---:|---:|
| 738835574146 | 53 | 851 | 838 | 12 | 1 |
| 8976818252114 | 53 | 881 | 866 | 15 | 0 |
| 81536280954894 | 53 | 869 | 856 | 13 | 0 |
| 97001837431075 | 53 | 878 | 856 | 20 | 2 |
| 140808433329410 | 53 | 859 | 842 | 17 | 0 |
| 175925667430658 | 53 | 919 | 913 | 6 | 0 |
| 796115423306754 | 5 | 82 | 82 | 0 | 0 |
| Total | 323 | 5,339 | 5,253 | 83 | 3 |

## Period 59

The first two classes are complete. The other two classes remain
open for the different-label test.

The [receipt](translate13-59.json) covers 118 shifted operators and 3,767 canonical balanced
triples. The [compressed masks](translate13-59-masks.json.gz) give one $E$
per triple. No triple passes all skew tests. The final columns count
first failures by moment degree.

| Support | Operators | Balanced | Degree 1 | Degree 3 |
|---:|---:|---:|---:|---:|
| 42147678219 | 59 | 1,843 | 1,826 | 17 |
| 152950555145 | 59 | 1,924 | 1,892 | 32 |
| Total | 118 | 3,767 | 3,718 | 49 |

## Reproduction

The eight counters per case count recursion nodes, terminal spaces,
assignments, disjoint assignments, passes of the three sizes, canonical
balanced triples, exact skew passes and physical pairs. Counts are per
representative and cyclic reading. The controls at 5 and 11 use direct
subset enumeration for all 5 and 33 binary units, obtaining 4 and 60
canonical triples respectively. The sets agree at cutoffs 2 and 7.

The first command checks the archived masks. Use the remaining commands
for a new enumeration. The solver saves one file per operator and stops
for a physical witness. Repeating a command reuses finished operators.

~~~sh
python3 -IB translate13.py 53 --compare translate13-53.json --archive translate13-53-masks.json.gz
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt translate13.cpp -o "$D/solve"
python3 -IB translate13.py 53 --work "$D/work" --binary "$D/solve" --controls \
    --compare translate13-53.json --archive translate13-53-masks.json.gz
python3 -IB translate13.py 59 --supports 42147678219 152950555145 \
    --compare translate13-59.json --archive translate13-59-masks.json.gz
python3 -IB translate13.py 59 --supports 42147678219 152950555145 \
    --work "$D/work" --binary "$D/solve" \
    --compare translate13-59.json --archive translate13-59-masks.json.gz
~~~
