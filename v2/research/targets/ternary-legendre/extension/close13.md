# Small differences between corresponding translated colors

Take a ternary Legendre pair of period 53 or 59 whose quotient has weight
13. Remove its scalar, so that corresponding colors have the same names.

* For every translation, each pair of corresponding color sets has
  **symmetric difference at least six**. At least three sites of the first
  set must be lost and three gained.
* Hence the two words have **distance at least nine** after any translation
  with this choice of names. Each changed site is counted by two colors.
  [Completing the six-site differences](translated-distance.md) improves
  this distance bound to **twelve**.

This comparison uses neither a further relative alphabet rotation nor a
reversal. The [plain reversal bound](mirror-distance.md) is separate.

## From the difference to both masks

Write $p=3h-1$. Use the [shifted operators](translate13.md#the-shifted-operators)
$V=Z^qU$ in the binary cyclic ring, with $UU^*=1$. For a marked color
let $A$ be the first mask, $B=UA$ the second before translation. Then
\[
       D=A+Z^qB=(1+V)A .
\]
The weights of $A,B$ coincide, so $|D|$ is even. It cannot be zero
by cancellation on the primitive part. We examine weights 2 and 4.

There is a unique even mask $M$ with $(1+V)M=1+J$, where $J$ is
the all-ones mask. Indeed the primitive part is a field of order
$2^{p-1}$, and $1+V$ is nonzero there. The [inventory](close13-inventory.py)
computes $M$ as $(1+V)^{2^{p-1}-2}$ and verifies the product.
It also checks $M+M^*=1+J$, which follows on the primitive part from
$V^*=V^{-1}$ and at the trivial root from parity.

The only possible inputs are $MD$ and $MD+J$. Take the even one for
a majority color of size $h$ and the odd one for a deficient color
of size $h-1$. Check both its size and the size of its image. To remove
common translations, require the sum of sites in $D$ to vanish modulo
$p$. Since $0<|D|<p$, each orbit has precisely one such reading.
Choose all but the greatest site in increasing order and solve for
the last. This gives $\binom{p}{|D|}/p$ masks per shifted operator.

As a cross-check, any difference of size two is reflected onto itself.
More generally, if $D^*=Z^sD$, the equation above gives
$(1+V^*)A^*=Z^s(1+V)A$. Cancelling on the primitive part and using the
same weight parity at 1 yields $A^*=Z^sVA$. Thus a corresponding color
match under reflection would be necessary. At 53 this was already
[excluded](mirror-colors.md#period-53).

## Completing a marked mask

Use the unshifted operator $U$ for the lag tests, as translating a row
preserves its transition counts. Set $k=|A|$ and name the marked color digit 0.
Write $F,G=UF$ for the masks of digit 1 in the two rows.
Require $F,G$ disjoint from $A,B$ respectively and of size $2h-1-k$.
For a marked majority color we may name the deficient color digit 1.
For a marked deficient color interchange the two majority names to make
$F$ omit the first site outside $A$.

The [solver](close13.cpp) therefore has $2h-1$ available sites of $F$.
Eliminate the binary equations requiring zeros in $G$ on $B$ and fixing
the parity of $F$. Traverse the full solution space, testing the two
sizes, then each lag from 1 through $(p-1)/2$. At each lag require
$4h$ summed disagreements and zero total skew between digits 0 and 1.
Equivalently the three directed counts are $(2h-2,2h,2h)$, as in the
[marked-color computation](reflected59.md#physical-completion).

## Coverage

Counts refer to centered differences per shifted operator. Different
alignments can describe the same color mask. The two case columns count
accepted marked masks by size. The final columns count assignments of
$F$ after each indicated test.

| Period | Difference | Centered | Deficient cases | Majority cases | Assignments | Both sizes | Lag 8 | Lag 9 | Lag 10 |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | [2](close13-53-2.json) | 26 | 265 | 273 | 105,906,176 | 14,838,290 | 0 | 0 | 0 |
| 53 | [4](close13-53-4.json) | 5,525 | 9,441 | 19,650 | 5,062,000,640 | 706,906,770 | 2 | 2 | 0 |
| 59 | [2](close13-59-2.json) | 29 | 184 | 176 | 285,212,672 | 35,946,483 | 1 | 0 | 0 |
| 59 | [4](close13-59-4.json) | 7,714 | 6,602 | 13,761 | 14,151,057,408 | 1,780,124,773 | 2 | 1 | 0 |

All 323 shifted representatives at 53 and 236 at 59 are included.
The [driver](close13.py) checks each output against the marked masks
and recomputes the expected number of assignments by eliminating rows
of the system. The operator entries give $q$, its orbit size, $M$ and
the two case counts. The assignment arrays give the initial number,
passes of each of the two size tests in order, then successive lag counts.

The [receipt checker](close13-check.py) starts each difference at a
selected site and recenters it, checking multiplicity $|D|$. It recomputes
the shift orbits from the stabilizer of the centered support of $U$,
checks the inverse identities, rebuilds the accepted masks and verifies
the distribution of solution-space sizes. To check the saved samples,
an independent join splits the available sites into groups of $h-1$
and $h$, matches the forbidden output bits, and checks actual forward
transition counts. The samples include the first case per support and
size and all cases with a filling through lag 8. They account for all
reported counts from that lag onward. Verifying the earlier lag counts
for every case requires the complete traversal.

At periods 5 and 11, both algorithms agree with direct enumeration of
the remaining letter assignments on 15 and 1,045 marked systems,
respectively. These give 15 and 330 physical fillings. The small
nonmonomial operators are also checked by trying every input mask
against every even nonzero difference weight.

## Reproduction

The first Python command checks the inventories and rejoins the saved
cases. The loop repeats all completions. Use the same work directory
to resume by shifted operator. Without a binary the driver checks
existing outputs only. A positive case at 53 or 59 stops the search.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt close13.cpp -o "$D/solve"
python3 -IB close13-check.py close13-53-2.json close13-53-4.json close13-59-2.json close13-59-4.json \
    --binary "$D/solve"
for p in 53 59
do
    for w in 2 4
    do
        python3 -IB close13.py "$D/work" "$p" "$w" --binary "$D/solve" --controls \
            --compare "close13-$p-$w.json"
    done
done
~~~
