# Nine changes under a rotated reversal

At periods 53 and 59, a ternary Legendre pair of quotient weight 13
must differ in **at least ten positions** whenever the two reading
directions are opposite, even with arbitrary translations and letter
permutations. The remaining case after the [distance-eight tests](distance-eight.md)
is a nontrivial alphabet rotation after reversal. The other reversed
comparisons already require [16](mirror-distance.md) and
[14](conjugate13.md) changes.

## Two reductions

Center the reflection and use the [difference calculation](relabel13.md#rotated-reversal).
In the four-element field the two compared words are
\[
 X=\omega^2 Z+LZ,\qquad P=\omega Z+LZ,\qquad LZ=(UZ)^* .
\]
Here $U$ is the binary quotient and star reverses the indices. The
mask of $Z=X+P$ has size nine and its nonzero labels add to $\omega^2$.

* The entry of $L$ at row $i$, column $j$ is $U_{-i-j}$, symmetric
  in $i,j$. Choose the first eight sites in increasing order. Every
  position $i$ outside these sites and their column supports must
  be covered by the ninth site. The allowed final choices for that
  position are $i$ itself and the support of column $i$. Intersect
  all these sets with the sites larger than the eighth site. This
  gives exactly the covering supports. All ninth choices contribute
  to the initial count before taking this intersection.
* There are $(3^9+1)/4=4,921$ label assignments on each support.
  Interchanging $1,\omega$ and fixing $0,\omega^2$ defines an additive
  involution preserving the required sum. It preserves the
  [nonzero tests](distance-eight.md#rotated-reversal) since they depend
  only on whether a subset sum is zero or equals a specified label.
  The only fixed assignment is constant $\omega^2$. Use 2,461 bits,
  one per orbit. Recover both assignments in each surviving two-element
  orbit before checking any letter counts or directed differences.

The [enumerator](reversal9.cpp) uses the symmetry of $L$ again to
obtain the contributing subset at each position by extracting nine bits
from its column. It tests both reconstructed words for zero coordinates.
The [driver](reversal9.py) verifies support counts, balanced records
and lag equations in the original reading directions. It repeats the
distance-eight calculation, comparing every count and the complete
balanced lists against the earlier receipts.

| Period | Supports | Covering | Labeled | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](reversal9-53.json.gz) | 31,021,294,850 | 1,411,889,942 | 6,947,910,404,582 | 1,316,674 | 21,552 | 0 | 0 |
| [59](reversal9-59.json.gz) | 50,262,685,044 | 289,117,921 | 1,422,749,289,241 | 242,496 | 3,568 | 0 | 0 |

## Checks

The small controls test all binary unitary operators. For each
operator direct enumeration of the color masks must produce exactly
the recorded balanced list. At period 5 and distance five the five
operators give ten balanced records, all pairs. At 11 and distance
nine the 33 operators give 18,920 balanced records, none a pair.

The first loop checks the compressed receipts. The second repeats
the enumeration with the controls. The build flags after the language
standard are optional on systems without those instructions. Resume
with the same binary and work tree. A target pair stops the run.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB reversal9.py "$p" --compare "reversal9-$p.json.gz"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt -mavx512f -mbmi2 reversal9.cpp -o "$D/check"
for p in 53 59
do
    python3 -IB reversal9.py "$p" --work "$D/work" --binary "$D/check" \
        --controls --compare "reversal9-$p.json.gz"
done
~~~
