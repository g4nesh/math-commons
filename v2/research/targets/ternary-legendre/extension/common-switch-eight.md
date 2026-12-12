# Eight switches outside a shared color

Align a [shared color](one-color-match.md) and call it 1. Write $E$
for its positions, $B$ for switches and $L$ for the other agreements.
At **period 53 at least nine sites switch**. A shared deficient color
forces **at least ten switches**. The [seven-site exclusion](common-color-seven.md)
gives eight as a starting point. A shared majority makes the number
of switches odd by the [agreement congruence](shared-color-sum.md#consequences).
For a shared deficient color the number is even. This leaves only
$|E|=17$ to check when $|B|=8$.

At **period 59 at least nine sites switch**. We check both possible
shared sizes, 19 and 20. If the shared color occurs 19 times,
the remaining letters have equal multiplicities in each row, so
the switches in each direction balance. Again the minimum rises to **ten switches**.

## Supports

Center the switch set by its site sum and discard
[reflected sets](common-color-phase.md#the-three-blocks-have-the-same-binary-phase).
A reflection must fix the centroid 0, so there are exactly
$\binom{(p-1)/2}{4}$ discarded centered sets, each a union of four
opposite pairs. An eight-set with nontrivial multiplicative stabilizer
would either admit this reflection or have orbits of length 13 at
53 or 29 at 59 away from 0. The latter is impossible. The number of
remaining classes is therefore
\[
       \frac{\binom p8/p-\binom{(p-1)/2}4}{p-1}.
\]

The [driver](common-switch-eight.py) represents the $k=7$ or 8
nonzero sites as powers of 2. Multiplication by 2 rotates the mask
of exponents. Keep the smallest integer rotation. Its first bit is
set and the cyclic gap crossing the end of the mask is maximal,
so its last exponent is at most $p-1-\lceil (p-1)/k\rceil$.
Choose the $k-2$ intervening exponents. The zero site sum determines
the last nonzero site. Add 0 for $k=7$ and check distinctness and
the class count above.

## A quadratic test for all 35 signs

Write $p=3h-1$, $e=|E|$. Encode the remaining letters by signs. The
two lists are $W+\delta,W-\delta$ with $W=L-2Q$ and $\delta=B-2N$.
The sums of $W,\delta$ each have absolute value at most one by
composition. Thus $N$ has size four. Row exchange and conjugation of
both rows allow independent sign changes of $W,\delta$. Keep the first
site of $B$ positive, leaving $\binom74=35$ choices. Keep the first
site of $L$ positive if its size is even, or require sum $+1$ on $L$
otherwise. In either case $|Q|=\lfloor |L|/2\rfloor$.

Put $K(X,Y)=X^*Y-XY^*$ for cyclic products, with star denoting
reversal. As in the [six-site calculation](common-color-six.md#sign-tests),
the binary phase constraint gives $K(E,B)=0$ modulo two and requires
\[
             F_N(E)=K(E,B-2N)/2 + E^*(J-E-B)=0\pmod 2 .
\]
Here $J$ is the all-ones mask and subtraction before division is
over the integers. Generate the binary space by eliminating the
eight forbidden sites on
\[
        E=(e\bmod 2)J+B\sum_{j=1}^{(p-1)/2}t_j(Z^j+Z^{-j}).
\]
Its first summand determines the weight parity.

For any two binary masks $X,Y$ satisfying the phase constraint,
$X^*Y=XY^*$ modulo two. Indeed both primitive values are multiples
of $B$ by reversal-fixed elements, and the equality holds at 1 as
well. Thus $E^*(J-E-B)$ is linear over this space including both
parities. Lifting an XOR as $X+Y-2(X\circ Y)$ with $\circ$ denoting
pointwise multiplication now gives
\[
       F_N(X\oplus Y)=F_N(X)+F_N(Y)+K(X\circ Y,B)\pmod 2 .
\]
The last term is independent of the choice of negatives.

The [solver](common-switch-eight.cpp) splits a basis in two, puts
the affine offset on the first side and tabulates each half mask
with all 35 values of $F_N$. It stores one bit per opposite pair
of lags, since both terms are symmetric modulo two and vanish at
zero. For every pair of half masks check the weight of their XOR.
For a match, compute the common correction once and test all 35
entries. Each hit is checked on the original signed skew at every
lag up to sign.

## Completing the other agreements

Require $K(E,W)=0$ and, away from zero lag,
\[
                 3EE^*+WW^*+\delta\delta^*=2e-h-1.
\]
Substituting $W=L-2Q$ makes both equations linear in $Q$ modulo
four. Check the parity of $|Q|$ and the first-sign condition during
elimination. Traverse every solution, test the weight, then check both
integer equations and the full directed differences for all surviving
pairs. The worker stops on a physical witness.

## Results

| Period | Supports | $e$ | Binary masks | Required weight | Parity | Systems | Solutions | Balanced | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](common-switch-eight-53.json.gz) | 321,310 | 17 | 168,485,715,968 | 10,564,474,179 | 11,013 | 4,824 | 22,052 | 6,518 | 0 |
| [59](common-switch-eight-59.json.gz) | 647,595 | 19 | 2,716,449,374,208 | 116,924,168,002 | 14,984 | 6,973 | 60,016 | 16,881 | 0 |
| [59](common-switch-eight-59.json.gz) | 647,595 | 20 | 2,716,449,374,208 | 187,098,778,307 | 24,746 | 11,639 | 100,440 | 28,186 | 0 |

The first two counts after the size refer to shared masks, counted
separately for each switch support. The parity column counts choices
of $E,N$ passing every $F_N$ test. Subsequent columns count consistent
linear systems, their solutions, solutions of the required weight and
verified pairs.

At 59 exactly 57 supports have binary dimension 23 and the other
647,538 have dimension 22. The binary system is consistent for
every support at both sizes. Thus each size gives $647{,}538\cdot 2^{22}+57\cdot 2^{23}$ binary masks.
The two sizes give 45,067 balanced solutions in total, none an exact pair.

## Reproduction

The first pass regenerates the support list, checks binary dimensions
and row counts and reconstructs the stream digest from each compressed
receipt. It also recomputes the dimension by elimination on the site
bits of $E$ for the first support in each batch of 256. The second
pass reruns the search. To resume, reuse the same work directory
with the original executable and sources.

The controls compare the table method with direct signed skew tests
at 11, 29 and eight supports per target period. They also compare
all switch counters for the first 64 supports and every support with
a nonzero switch filter in the [six-site receipts](common-color-six.md).
On CPUs supporting them, add `-mpclmul -mavx512f -mavx512vpopcntdq`
for the vector path.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt common-switch-eight.cpp -o "$D/solve"
for p in 53 59
do
    f=common-switch-eight-$p.json.gz
    python3 -IB common-switch-eight.py "$p" --compare "$f"
    python3 -IB common-switch-eight.py "$p" --work "$D/work" --binary "$D/solve" --controls --compare "$f"
done
~~~
