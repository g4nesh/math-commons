# Nontrivial forward rotations at eight changes

Consider a ternary Legendre pair at 53 or 59 with quotient weight 13.
The [distance-eight reduction](distance-eight.md) leaves one comparison.
Translate the second word and apply a nonidentity phase rotation, keeping
both reading directions fixed. This search tests that comparison.

## The changed positions give a parity test

Use the [shifted binary operators and inverse](rotate13.md). Over the
four-element field write $P=\omega VX$, $Z=X+P$ and
$R=(1+\omega V)^{-1}$, so $X=RZ$. Here the two deficient symbols are
$1,\omega$. Simultaneous conjugation covers the other rotation.
The support $S$ of $Z$ is centered by translating its site sum to zero.
For $d=|S|=8$ there are $\binom p8/p$ choices per operator and 1,640
nonzero labelings per support with $Z(1)=\omega^2$.

Star reverses sites and a bar conjugates coefficients. Since
$VV^*=1$, conjugating and reversing $1+\omega V$ gives
$1+(\omega V)^{-1}$. Thus
\[
 R+\overline R^*=1 .
\]
In particular $\operatorname{Tr}(R_0)=1$, where the subscript denotes
the coefficient at site zero and $\operatorname{Tr}(x)=x+\bar x$.
At $i\in S$, both $X_i$ and $P_i$ are nonzero exactly when
$X_i/Z_i$ is $\omega$ or $\omega^2$. Equivalently
\[
 1=\operatorname{Tr}(\overline Z_i X_i)
   =1+\sum_{j\in S,\ j\ne i}
      \operatorname{Tr}(\overline Z_i R_{i-j} Z_j).
\]
Each edge contributes the same bit at both ends by the adjoint
identity. Therefore it suffices to test even parity at the first
$d-1$ sites. For a fixed edge the bit is one if and only if
$R_{i-j}\ne0$ and $R_{i-j}Z_j\ne Z_i$.

The [worker](rotation8.cpp) stores the results as bit sets indexed
by the label assignments. For each endpoint the remaining sites are
ordered and split after the first three. Look up the even-parity
mask for the first part and the odd-parity mask for the second.
Their exclusive-or tests even total parity. Take the intersection over
the endpoints. For every surviving labeling, form $X$ from the columns
of $R$ and reject any zero letter. Outside $S$ the two rows coincide.
On success the program also checks directly that $P=X+Z$ has no zeros.

## Folding the supports

An involution at fixed $V$ sends
\[
 (X,P,Z)\longmapsto
  (\omega\overline P^*,\ \omega\overline X^*,\ \omega\overline Z^*).
\]
The new second row is $\omega V$ times the new first since
$VV^*=1$. Reversal and conjugation together preserve autocorrelations,
the row swap preserves their sum and the symbol map exchanges the two
deficient letters. The centered support goes to $-S$. Search the lesser
bit mask of the two, using multiplicity two only for distinct masks.
On a fixed support search all labelings. There are
$\binom{(p-1)/2}{\lfloor d/2\rfloor}$ fixed supports, with zero included
precisely when $d$ is odd. Each balanced word on a skipped support is
reconstructed by the involution and checked separately.

## Coverage

The [driver](rotation8.py) verifies the inverse, the number of supports
and fixed supports, and every balanced record. It recomputes compositions,
the binary image and directed lag counts using the [direct tests](rotate13.py).
It also checks closure of the list under the involution. A physical pair
pauses the search.

For each support class the receipt gives one line per shifted operator.
The first four entries are the shift, its multiplicity under dilation
and the two binary planes of the inverse. The remaining entries are
centered supports, label assignments, support representatives, fixed
supports, trace passes, both words nonzero, balanced, exact skew and
physical pairs. Except for the two support symmetry columns, counts
include the reflected supports. Each balanced list contains the shift
and the two planes each of $Z$ and $X$.

| Period | Classes | Operators | Supports | Labeled | Representatives | Fixed | Trace passes | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](rotation8-53-8.json) | 7 of 7 | 323 | 5,401,551,610 | 8,858,544,640,400 | 2,703,190,230 | 4,828,850 | 69,213,907,140 | 175,443 | 7,120 | 0 | 0 |
| [59](rotation8-59-8.json) | 3 of 4 | 177 | 6,652,414,197 | 10,909,959,283,080 | 3,328,309,062 | 4,203,927 | 85,241,471,415 | 39,714 | 1,544 | 0 | 0 |

This excludes eight changes at 53. At 59 the last class is open.

## Controls

At period 11 the driver independently enumerates every nonzero-letter
word $X$ with $X(1)=1$. Of 33 binary unitary operators, 31 have the
required inverse. For all 31 the counts with both words nonzero and
the complete balanced lists agree at both distances. At distance
seven the totals are 11,140 nonzero, 2,950 balanced and 80 pairs. At
eight they are 11,420 nonzero, 2,560 balanced and 80 pairs.

At the target periods the distance-seven controls cover all 559 shifted
operators. For each one the two inverse planes, support and label counts,
joint nonzero count, balanced list and lag results agree with the
[original enumeration](rotate13.md#results).

| Period | Representatives | Fixed | Trace passes | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](rotation8-53-7.json) | 470,120,040 | 839,800 | 8,029,614,617 | 16,291 | 818 | 0 | 0 |
| [59](rotation8-59-7.json) | 682,730,064 | 862,344 | 11,663,355,782 | 4,660 | 231 | 0 | 0 |

## Reproduction

The first commands check the receipts. To repeat the enumerations,
continue with the compiler and worker commands. The hardware flags
are optional. Use the same executable to resume the same checkpoints.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB rotation8.py "$p" --distance 7 --compare "rotation8-$p-7.json"
done
python3 -IB rotation8.py 53 --compare rotation8-53-8.json
python3 -IB rotation8.py 59 --supports 42147678219 152950555145 558568772617 --compare rotation8-59-8.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt -mbmi2 -mavx512f rotation8.cpp -o "$D/solve"
for p in 53 59
do
    python3 -IB rotation8.py "$p" --distance 7 --controls \
        --binary "$D/solve" --work "$D/work" --compare "rotation8-$p-7.json"
done
python3 -IB rotation8.py 53 \
    --binary "$D/solve" --work "$D/work" --compare rotation8-53-8.json
python3 -IB rotation8.py 59 --supports 42147678219 152950555145 558568772617 \
    --binary "$D/solve" --work "$D/work" --compare rotation8-59-8.json
~~~
