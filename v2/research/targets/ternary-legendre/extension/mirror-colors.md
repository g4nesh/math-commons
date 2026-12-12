# Reflected corresponding colors with no restriction on block sizes

Suppose a ternary Legendre pair at 53 or 59 has a quotient of weight 13.
As in the [short-block argument](mirror-blocks.md), choose a binary
representative $U$ and ask if the positions of one letter in the first
row reflect onto the positions of the same letter in the second. The
deficient letters already correspond after the scalar normalization.
We use the matched color as the first variable. This gives a separate
traversal that includes the earlier short blocks.

**At both periods no affine map carries any color of one row to the
corresponding color in the other row when the quotient has weight 13.**
For these labels, the multiplier arguments at [53](binary-unitary-affine-color53.md)
and [59](color-norms59.md#other-affine-multipliers) leave only a
reflection. The full searches below exclude it in all [seven classes
at 53](#period-53) and all [four at 59](#period-59). Correspondence is
taken after removing the quotient scalar. For different labels the
[translation](translate13.md) and [other multiplier](off13.md) searches
are separate.

## Different labels under a reflection

At either period a reflection cannot match two differently named colors
after the binary normalization. Indeed center the reflection at zero
and put $L(A)=(UA)^*$. This operator is an involution since $UU^*=1$.
If $A_i=LA_j$ for two distinct color masks in the first row, then also
$A_j=LA_i$. The third color goes to itself since $LJ=J$. Thus the
reflection together with a transposition of the letters matches the
entire rows, excluded at [53](affine53-words.md) and
[59](affine59-search.md). This argument uses only a binary unitary
quotient. In particular, wherever the full search below excludes a
corresponding match it excludes every reflected color match.

## Eliminating the preimage condition

Write $p=2m+1=3h-1$, and set $K(H)=H+(UH)^*$ over the binary cyclic
ring. Translate so that the matching reflection is $i\mapsto-i$.
The mask $E$ of letter 1 in the first row is fixed, meaning $KE=0$.
It has size $e=h-1$ or $h$. With $F$ the mask of $\omega$ in that row,
the masks in the second row are $E^*$ and $G=UF$. The agreements outside
$E$ with the **conjugate** reversal of the second row have mask $C=KF$.
The complementary block is $S=J+E+C$. Empty $C$ or $S$ would make
the rows affine copies and are excluded at [53](affine53-words.md)
and [59](affine59-search.md).

Let $B$ be the complement of $E$, and $V_B$ the words supported on $B$.
Define
\[
 Q=\ker K\cap V_B,\qquad Q_0=Q\cap\operatorname{im}K,\qquad
 R=Q_0\cap K(V_B).
\]
Thus $Q_0$ is the even part of $Q$. The only admissible $C$ belong to
$R$. Conversely, every $C\in R$ has a preimage $F$ supported on $B$,
and $G^*=C+F$ is then disjoint from $E$. To find $R$, reduce the basis
vectors of $Q_0$ against the columns of $K$ at sites in $B$. Take all
dependencies of the remainders, without assuming their span is zero.
The column operations also give a linear section $\phi:R\to V_B$ with
$K\phi(C)=C$. All preimages are $F=\phi(C)+z$ for $z\in Q$.

Record dimensions $a,b,d$ of $Q,Q_0,R$ respectively. Put $a_0=|B|-m$.
The restricted map has rank $|B|-a$, so $K(V_B)$ has codimension
$a-a_0$ inside the full image. In particular $b-(a-a_0)\le d\le b$.
When $e$ is odd the even mask $B$ is in the dual of the fixed code,
forcing all words in $Q$ to have even weight. Then $b=a$. When $e$ is
even, $B$ is odd, so $b=a-1$. Also $E$ itself is then in the dual,
giving a nonzero dependency of the coordinate conditions on $E$ and
$a\ge a_0+1$. Each $E$ has $2^b-1$ nonzero candidate blocks before
excluding $B$ itself if it is even. These checks include cases where
the restricted ranks drop.

## The skew residual is quadratic

Write $\circ$ for pointwise product and use the maps from the
[modulo-four test](mirror-blocks.md#a-linear-test-on-either-short-block)
\[
 A_E(H)=HE^*+EH^*,\qquad b_E(C)=(CE^*-EC^*)/2\bmod 2.
\]
The products with stars are cyclic convolutions. The second expression
uses integer lifts of masks before halving. For binary addition of fixed
masks $C,C'$ we have
\[
 b_E(C+C')=b_E(C)+b_E(C')+A_E(C\circ C').
\]
Indeed the indicator of symmetric difference over the integers is the
sum minus twice the intersection. Thus the skew equation for a preimage
is the following **linear system in $z$** for each $C$,
\[
 A_E(C\circ z)=T(C),\qquad
 T(C)=b_E(C)+A_E(C\circ\phi(C)).
\]
The cross term $T(C+C')+T(C)+T(C')$ is
\[
 A_E(C\circ C'+C\circ\phi(C')+C'\circ\phi(C)).
\]
These expressions are symmetric in opposite lags with zero constant
term, so $m$ bits suffice. Precompute the cross terms on basis pairs in
$R$, and the left columns on basis pairs in $R\times Q$. A Gray traversal
of $R$ then updates the entire system by XOR. The [solver](mirror-colors.cpp)
eliminates all columns at each step, enumerating every solution. Both
$C$ and $S$ give independent homogeneous changes to $z$, so a soluble
system gives at least four lifts.

The [driver](mirror-colors.py) checks the integer skew residue of each lift
directly and checks its index in the outer traversal. For balanced lifts
it checks the exact integer skew identity and, if that holds, all digit
transition counts. The size test requires $|F|=|G|=2h-1-e$, since the
two other letters may be conjugated together to make $\omega$ deficient
when $e=h$.

## Coverage

### Period 53

The [completed groups](mirror-colors-53.json) cover 10,108,760 matched color masks
in all seven support classes. This excludes every reflected match between
corresponding colors at quotient weight 13 and period 53.
The [direct controls](mirror-colors-53-audit.json) include both sizes for each covered group.

| Support | Triples | With preimage | Soluble | Lifts | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 738835574146 | 984,537,648 | 737,665,810 | 3,563 | 14,684 | 1,412 | 14 | 0 |
| 8976818252114 | 984,539,584 | 737,775,258 | 3,687 | 15,044 | 1,630 | 12 | 0 |
| 81536280954894 | 985,192,632 | 738,256,067 | 3,716 | 15,256 | 1,470 | 10 | 0 |
| 97001837431075 | 984,130,984 | 737,430,831 | 3,730 | 15,324 | 1,610 | 6 | 0 |
| 140808433329410 | 986,369,112 | 738,908,670 | 3,717 | 15,432 | 1,510 | 32 | 0 |
| 175925667430658 | 987,670,324 | 737,793,753 | 3,837 | 16,388 | 1,732 | 82 | 0 |
| 796115423306754 | 983,482,864 | 737,853,168 | 3,536 | 14,404 | 1,872 | 0 | 0 |
| Total | 6,895,923,148 | 5,165,683,557 | 25,786 | 106,532 | 11,236 | 156 | 0 |

The seven counters in each size record count eligible triples $(E,C,S)$,
triples with a preimage, triples with a solution modulo four, all lifts,
balanced lifts, balanced lifts satisfying exact skew, and physical pairs.
The dimension records list $e,a,b,d$ followed by the number of masks.

### Period 59

The [verified groups](mirror-colors-59.json) cover 31,227,195 matched color masks in all four support classes. This excludes every corresponding color match under reflection at period 59 and quotient weight 13. The [direct controls](mirror-colors-59-audit.json) cover both sizes for each listed support.

| Support | Triples | With preimage | Soluble | Lifts | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 42147678219 | 10,661,465,897 | 7,989,676,056 | 10,021 | 40,928 | 3,980 | 24 | 0 |
| 152950555145 | 10,655,364,225 | 7,988,315,030 | 10,036 | 40,664 | 3,928 | 18 | 0 |
| 558568772617 | 10,651,051,826 | 7,984,535,980 | 9,757 | 39,652 | 3,598 | 8 | 0 |
| 562658353245 | 10,653,144,405 | 7,983,474,112 | 10,172 | 41,496 | 3,884 | 4 | 0 |
| Total | 42,621,026,353 | 31,946,001,178 | 39,986 | 162,740 | 15,390 | 54 | 0 |

## Independent checks

* The fixed masks come from the $2^m$ even words and their complements.
  Rebuild the full weight histogram and require equality with the earlier
  one for each support. Check the two color-size counts against that
  histogram and the number of eligible triples against the dimensions.
* At 5 and 11, independently enumerate all binary units, all fixed masks
  and all subsets $F$ of their complements. The full counters, dimensions
  and lift sets agree for 20 triples on 5 units and 2,860 triples on
  33 units respectively.
* For every block size through 12, compare the number of triples, lifts,
  balanced lifts, exact skew passes and pairs against the first traversal.
  With its saved batches, compare the entire set of $(E,C,F)$ lifts after
  checking the original batch digests.
* The [direct check](mirror-colors-audit.py) takes, for each support and
  each size, the first matched color in traversal order having a lift
  with both blocks larger than 12. It enumerates fixed $C$ by ordinary
  row reduction and solves $KF=C$ together with the individual lag
  equations directly in the site variables of $F$. This checks all lifts
  for that color without using a section or a quadratic table.

The [summary checker](mirror-colors-summary.py) validates the sources,
size and dimension identities, and short-block comparison. Its replay option
reconstructs the selected direct systems. To repeat the entire search
for the listed groups, follow it with the compiled solver and audit below.
Appending `--short-work` with the previous short-block work directory to
the main search also compares the actual lift sets. Batches contain
$2^{20}$ consecutive indices of the outer traversal and can be resumed.
Without a binary the main search rereads completed batches only.

~~~sh
python3 -IB mirror-colors-summary.py mirror-colors-53.json --audit mirror-colors-53-audit.json --replay
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt mirror-colors.cpp -o "$D/solve"
python3 -IB mirror-colors.py "$D/work" 53 \
    --binary "$D/solve" --compare mirror-colors-53.json
python3 -IB mirror-colors-audit.py "$D/work" 53 \
    --compare mirror-colors-53-audit.json
python3 -IB mirror-colors-summary.py mirror-colors-59.json --audit mirror-colors-59-audit.json --replay
python3 -IB mirror-colors.py "$D/work" 59 \
    --binary "$D/solve" --compare mirror-colors-59.json
python3 -IB mirror-colors-audit.py "$D/work" 59 \
    --compare mirror-colors-59-audit.json
~~~
