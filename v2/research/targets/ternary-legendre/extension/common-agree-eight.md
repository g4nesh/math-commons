# Eight additional agreements outside a shared color

Align a [shared color](one-color-match.md) and call it 1 in both
words. Use $E$ for this color, $C$ for the other agreements and $S$
for the switches. At **period 53 at least ten sites outside $E$
must agree**. The [six-site exclusions](common-color-six.md) and
[agreement congruence](shared-color-sum.md#consequences) already give
an even number of at least eight. Here we exclude eight for either
size of $E$. At **period 59** an even number of extra agreements must likewise be **at least ten**. This covers every shared deficient color. The [seven-site exclusion](common-color-seven.md) gives at least nine extra agreements even for a shared majority.

## Which signed blocks must be tested?

Write $p=3h-1$. On the complement of $E$ encode $\omega,\omega^2$
by signs. The two rows of signs are $W+\delta,W-\delta$ with $W$
supported on $C$ and $\delta$ on $S$. Suppose $|C|=8$. The sum
of $W$ is even and lies between $-1$ and 1 by the row compositions.
Thus $W=A-B$ for two disjoint four-sets. Put
$K(E,W)=E^*W-EW^*$ using cyclic products and reversal. The
[integer skew equation](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
requires $K(E,W)=0$. Its first moment gives
$\sum_{i\in A}i=\sum_{i\in B}i\bmod p$.

Translate both sets by the unique shift making both sums zero.
The [driver](common-agree-eight.py) constructs all such four-sets
from three elements. To count ordered disjoint pairs independently,
let $d(T)$ be the number of these sets containing $T$. The required
number is $\sum_T(-1)^{|T|}d(T)^2$ by inclusion-exclusion.

A reflection of $C$ would fix its centroid zero and is
[impossible](common-color-phase.md#the-three-blocks-have-the-same-binary-phase).
Common conjugation exchanges $A,B$. Together with row exchange
this allows independent sign changes on $C,S$. Normalize $A$ to
its least dilation and then take the least possible $B$, allowing
an exchange of the two sets. An unreflected eight-set has trivial
stabilizer here. An even-order multiplier would give a reflection,
and the only possible nontrivial odd orders are 13 or 29, too large.
Thus each retained class accounts for $2(p-1)$ ordered centered
pairs. The counts below are after centering. Only the class column
also takes the quotient by dilations and exchange.

| Period | Ordered pairs | Reflected pairs | Classes | Binary masks | Quadratic zeros |
|---:|---:|---:|---:|---:|---:|
| [53](common-agree-eight-53.json.gz) | 22,091,316 | 94,484 | 211,508 | 221,847,224,320 | 1,256,815 |
| [59](common-agree-eight-59.json.gz) | 44,597,592 | 149,292 | 383,175 | 3,214,875,295,744 | 4,000,746 |

## A quadratic test for all lags at once

For each signed block, compute a binary basis $v_i$ for masks $E$
zero on $C$ and satisfying $K(E,C)=0$ modulo two. Both parities
of $E$ are allowed. Independently, every such mask has the form
\[
 E=t_0J+C\sum_{i=1}^{(p-1)/2}t_i(Z^i+Z^{-i})
\]
by the [binary phase relation](common-color-six.md). Here $J$
is the all-ones mask. Eliminating the eight zeros in this second
basis gives the dimension check.

For $E=\bigoplus_i x_i v_i$ we have
\[
 K(E,W)/2=\sum_i x_i K(v_i,W)/2+
 \sum_{i<j}x_i x_j K(v_i\circ v_j,C)\pmod2.
\]
Indeed, lifting a binary sum modulo four subtracts twice the sum
of pairwise intersections from the integer sum. The operation
$\circ$ is pointwise multiplication. The halves exist by construction
and $W=C$ modulo two. Pack one bit for each lag from 1 to $(p-1)/2$.

The [solver](common-agree-eight.cpp) can evaluate this quadratic
directly or keep six bits free in 64 parallel evaluations. Traverse
the other bits in reflected Gray order. At a flip of bit $t$, the
lower bits are zero except for bit $t-1$ when $t>0$. Only the
derivatives for lower bits need their contributions from the
higher bits updated. For every zero of the quadratic, reconstruct
$E$ and check divisibility by four on the original signed block.

## Completing the switches

Require $e=|E|\in\{h-1,h\}$ and $K(E,W)=0$ over the integers.
Write $\delta=S-2Q$. If $|S|$ is odd normalize the sum of $\delta$
to 1. Otherwise it is zero and we take the first switch positive.
Thus $|Q|=\lfloor|S|/2\rfloor$. At nonzero lags solve
\[
 QS^*+SQ^*=
 (3EE^*+WW^*+SS^*-(2e-h-1)J)/2\bmod2
\]
including weight parity and the first-sign condition when applicable.
An odd numerator fails. Test every solution of the required weight
against the full integer real equation. A survivor must pass a
second check of the ordered differences at all nonzero lags, and
stops the search for review.

| Period | $e$ | Zeros of this weight | Exact skew | Consistent | Sign fills | Balanced | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 17 | 57,409 | 57,135 | 33,828 | 443,248 | 122,495 | 0 |
| 53 | 18 | 113,773 | 113,391 | 72,757 | 1,276,124 | 343,990 | 0 |
| 59 | 19 | 156,735 | 156,194 | 98,644 | 3,014,560 | 751,281 | 0 |
| 59 | 20 | 233,740 | 232,978 | 153,295 | 4,777,256 | 1,155,486 | 0 |

## Reproduction

In deterministic order of signed blocks, each compressed row gives
the binary dimension, the number of quadratic zeros including the
empty mask, and their XOR and sum modulo $2^{64}$ as integer masks.
The last two groups of seven fields follow the second table with
an additional directed-difference count after each pair count.
The first loop checks coverage, dimensions, counters and the digest
of all reconstructed records. The second regenerates them in
restartable batches of 256. The processor flags select the parallel
path and can be omitted.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB common-agree-eight.py "$p" --compare "common-agree-eight-$p.json.gz"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mavx512f -mpopcnt common-agree-eight.cpp -o "$D/agree"
for p in 53 59
do
    python3 -IB common-agree-eight.py "$p" --work "$D/work" --binary "$D/agree" \
        --controls --compare "common-agree-eight-$p.json.gz"
done
~~~

The controls compare direct choices at 11 on all 50 unordered
centered pairs, and at 29 on four signed blocks with the switch
signs tried directly. They also check five target cases per period
by scanning every binary mask in the kernel with literal skew
tests. Finally the program reproduces the [six-site results](common-color-six.md)
for additional agreements starting from the exact skew count.
Only signs with equal position sums can pass this stage, leaving
1,564 orientations at 53 and 2,223 at 59 over all the earlier
unreflected supports.
