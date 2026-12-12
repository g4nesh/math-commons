# Other affine matches in the equal-shift branch at 59

Suppose there are two [exceptional alignments](primitive-zero-alignments59.md)
with the same shift. We ask whether an affine map $i\mapsto si+c$ takes a
whole color of the first row to a color of the second. Translations
and reflections are excluded by the [translation](translated59.md) and
[reflection](aligned59.md) checks. For $s\ne\pm1$, the fixed point of the
map is unique. A common translation puts it at zero.

**No affine map takes any whole color of one row to a color of the
other row in this branch.** The search below excludes all 56 remaining
multipliers, completing the argument with the two earlier checks.
It requires both exceptional alignments to have the same shift.

## Reduction to one mask

In the [residue normalization](aligned59.md#the-remaining-six-quotients)
the primitive multiplier is $A$, the indicator of the nonzero quadratic
residues. The phase and shift of the second row are fixed before centering
the affine map. Convolution by $A$ maps each color to its corresponding
color up to adding the constant mask $J$. Matching the same label by an
affine map would [force a reflection](color-norms59.md#other-affine-multipliers).
Rotate the alphabets together and conjugate both if necessary, so that
the proposed match carries 1 to $\omega$.

Use $P_s$ for the permutation of positions by multiplication by $s$.
Name four masks as follows.

| Letter | First row | Second row |
|---|---|---|
| $1$ | $E$ | $G=P_s T$ |
| $\omega$ | $D$ | $B=P_s E$ |

The two disjointness requirements and binary images are
\[
 E\cap(D\cup T)=\varnothing,\qquad
 D=A^*P_s E+aJ,\qquad T=P_s^{-1}AE+bJ .
\]
Here $A^*A=1$. For $|E|=19$, both $D,T$ have size 20 and $a=b=1$.
For $|E|=20$, they have sizes $20-a,20-b$ for bits $a,b$.
The other masks are now determined. The tests use only necessary
conditions up to the final integer checks.

## Reductions in the multiplier

Swap the two rows and the names $1,\omega$. Reverse both rows to
restore the primitive multiplier $A$, since $A^{-1}=A^*$. This takes
$s$ to $s^{-1}$ and interchanges $a,b$. There are no fixed points of
inversion among these multipliers. Take the smaller positive residue
in each pair, giving 14 square and 14 nonsquare representatives.

There is a further reduction for nonsquare $s$. We have
$A^*P_s=P_s A$ as operators, since multiplying the residue sites by
$s$ gives the nonresidues. Thus
\[
                   D=P_{s^2}T+(a+b)J .
\]
If the bits differ, $|D|+|T|=59$, which is impossible. Equal bits give
$G=P_{s^{-1}}D$, a second matching in the opposite direction of
multiplication. If $|E|=20$ and both bits are 1, the second match has size
19. Exchange the two labels together and use that match. Consequently
only $(19,1,1)$ and $(20,0,0)$ need to be checked in the nonsquare case.
We keep all five possibilities for a square multiplier.

## Choosing a representative and enumerating it

Set $g=s$ when $s$ is square and $g=s^2$ otherwise. In either case $g$
has order 29 since the square subgroup has prime order and $s\ne\pm1$.
Multiplication by $g$ preserves $A$, commutes with $P_s$ and rotates
the two cycles $g^j$ and $-g^j$. Keep the bit $E_0$ separate and take the
cycle with more sites of $E$ first, breaking ties in favor of the squares.
Its number $k$ of selected sites lies strictly between 0 and 29.
Choose the reading for which every nonempty proper prefix of length $j$
has count $r$ satisfying $29r>jk$. This reading is unique by starting
after the minimum of the partial sums with increments $29E_i-k$.
The sums at the first 29 starting points are distinct modulo 29.

Start with an affine space of triples $(E,D,T)$ satisfying the two image
equations, the chosen origin bit and the required parity of $|E|$.
As in the [translation search](translated59.md#a-prefix-search-with-linear-constraints),
branch on the next bit of $E$. Eliminate it linearly and force zero
in $D,T$ there if it is selected. On the first cycle keep the required
lower bound on $k$ from the choice of cycle. Each proper prefix gives
the upper bound $\lfloor(29r-1)/j\rfloor$. Discard choices impossible
under these bounds or the final size. On the second cycle any order
suffices. The [enumerator](multiplier59.cpp) uses stride four.

As soon as at most seven free bits remain, enumerate the entire residual
space and recheck sizes, disjointness and the canonical prefix condition.
For every surviving triple reconstruct the actual rows using $B,G$.
A pair must have exactly 38 agreements summed over both rows at each
nonzero lag. Check both directed counts as well for every survivor.

## Coverage

The [square-multiplier receipt](multiplier59-square.json) covers all 28
nonidentity squares through the following 14 representatives. In 280 cases
there are 12,578 canonical balanced triples. None has the required
agreement counts. The [compressed lists](multiplier59-square-masks.json.gz)
give one mask $E$ for each triple in traversal order.

| Representative | Inverse | Balanced triples |
|---:|---:|---:|
| 3 | 20 | 922 |
| 4 | 15 | 859 |
| 5 | 12 | 845 |
| 7 | 17 | 899 |
| 9 | 46 | 890 |
| 16 | 48 | 875 |
| 19 | 28 | 872 |
| 21 | 45 | 930 |
| 22 | 51 | 888 |
| 25 | 26 | 969 |
| 27 | 35 | 887 |
| 29 | 57 | 946 |
| 36 | 41 | 851 |
| 49 | 53 | 945 |

The [nonsquare receipt](multiplier59-nonsquare.json) covers the 28
nonsquares other than $-1$ through the 14 representatives below. Its
112 cases give 95,560 canonical balanced triples. None has the required
agreement counts. The [compressed lists](multiplier59-nonsquare-masks.json.gz)
use the same format as for squares.

| Representative | Inverse | Balanced triples |
|---:|---:|---:|
| 2 | 30 | 6,845 |
| 6 | 10 | 6,915 |
| 8 | 37 | 6,811 |
| 11 | 43 | 6,637 |
| 13 | 50 | 6,881 |
| 14 | 38 | 6,787 |
| 18 | 23 | 6,705 |
| 24 | 32 | 6,821 |
| 31 | 40 | 7,048 |
| 33 | 34 | 6,760 |
| 39 | 56 | 7,005 |
| 42 | 52 | 6,781 |
| 44 | 55 | 6,742 |
| 47 | 54 | 6,822 |

Each case row lists $|E|,a,b$, the sign of the leading cycle, the origin
bit, and eight counters. These count recursion nodes, terminal spaces,
assignments in those spaces, disjoint assignments, assignments with the
specified sizes, canonical balanced triples, passes of the agreement
counts, and exact pairs. Inversion accounts for the omitted multipliers.
The number of triples counts representatives within the stated case splits.

## Verifying the rejection by even moments

For each of the six color masks $Q$ put $M_i(Q)=\sum_{x\in Q}x^i$ in
the field of order 59, with $M_0=|Q|$. The sum of agreement counts
weighted by the $k$th power of the lag is
\[
     \sum_Q\sum_{i=0}^k(-1)^i\binom{k}{i}M_i(Q)M_{k-i}(Q).
\]
For a pair this must vanish for $1\le k<58$, as the lag-zero term does
not contribute and the nonzero power sum is zero. The
[compact checker](multiplier59-compact.py) uses even $k$ and reconstructs
the entire ordered stream of triples from the saved masks $E$. It verifies
the stream digests including the summary lines. The moment test checks
rejection of the lists. Their completeness still uses the enumeration.

The [driver](multiplier59.py) checks each reconstructed triple, including
the inverse-multiplier transformation, and checks the lag counts again.
At 11, all eight nontrivial multipliers other than $-1$ are tested
separately. Direct subset enumeration agrees with cutoffs 2 and 6 on
160 cases including all five flag choices, giving 48 balanced triples.

The square-multiplier lists give 12,342 exclusions at degree 2, another 232
at degree 4 and the last four at degree 6. For nonsquares the counts
at degrees 2, 4, 6 and 8 are 93,931, 1,591, 37 and 1 respectively.
The last triple has $s=44$, $|E|=19$, and $E=27553778572523338$ in
binary mask notation with the integer written in decimal. Its degree-8
sum is 47 modulo 59. At lag 1 it gives 46 agreements instead of 38.

The first two commands check the saved lists. The remaining steps repeat
the search. A completed case is saved separately, checked against its
parameters and reused on resumption.

~~~sh
python3 -IB multiplier59-compact.py multiplier59-square.json multiplier59-square-masks.json.gz
python3 -IB multiplier59-compact.py multiplier59-nonsquare.json multiplier59-nonsquare-masks.json.gz
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt multiplier59.cpp -o "$D/search"
python3 -IB multiplier59.py "$D/work" --binary "$D/search" --controls \
    --multipliers 3 4 5 7 9 16 19 21 22 25 27 29 36 49 --compare multiplier59-square.json
python3 -IB multiplier59-compact.py multiplier59-square.json multiplier59-square-masks.json.gz --work "$D/work"
python3 -IB multiplier59.py "$D/work" --binary "$D/search" \
    --multipliers 2 6 8 11 13 14 18 24 31 33 39 42 44 47 --compare multiplier59-nonsquare.json
python3 -IB multiplier59-compact.py multiplier59-nonsquare.json multiplier59-nonsquare-masks.json.gz --work "$D/work"
~~~
