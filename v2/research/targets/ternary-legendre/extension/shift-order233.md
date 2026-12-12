# Testing order 233 at period 59

Let $T=X_-/X_+$ be the [primitive ratio](shift-ratio.md#primitive-evaluations)
of the two evaluations of a single row. Modulo the three phases
its order divides
\[
          59\cdot233\cdot1103\cdot2089\cdot3033169.
\]
We test **exact order 233 modulo phase**, with no shift. By the
[coefficient criterion](shift-orders53.md#testing-the-number-of-values),
this is the first order left to check for a convolution power with
at most two values.

**Partial coverage.** The first 4 of the eight weight and ratio combinations are excluded. The other 4 combinations remain open.

## Four ratios and two weights

Rotate the alphabet to give $T$ exact order 233, using
$\gcd(3,233)=1$. In the binary field of degree 58 put
\[
  g=(1+Z+Z^3)^{(2^{58}-1)/233}.
\]
The [checker](shift-order233.py) verifies the order of $g$ and
$g^*=g$ for positional reversal. Conjugating letters in both rows
inverts $T$. Dilating sites by two and conjugating letters squares
it. Thus $T=g^j$ needs only representatives under multiplication of
$j$ by $\pm2^k$ modulo 233. The four orbits have size 58.

Use the masks $A,B,C$ of $1,\omega,\omega^2$. Choose
$\rho=420134283961986372$ as in the [period-59 calculation](shift-ratio.md#three-ratios-at-59).
On the primitive factor
\[
        z=B/A=\rho+(1+T)^{-1},\qquad z+z^*=1
\]
because $\rho^*=\rho+1$. If $A$ has size 19 both other letters
have size 20. If $A$ has size 20 we can still require $B$ to
have size 20. Indeed reversing positions and conjugating letters
in both rows interchanges the sizes of $B,C$ while sending the
ratio of masks to $(1+z)^*=z$. In either case $B$ is the product
of the even binary lift of $z$ with $A$ under cyclic convolution,
since this also enforces the correct value at the principal factor.

The lift plus its reverse is $1+J$ where $J=\sum_{j=0}^{58}Z^j$.
There is one occupied site per opposite pair, and site zero is
occupied to give even weight. Thus the winding parity mask
$D=A^*B+AB^*$ is $A^*A+(|A|\bmod2)J$ over the binary field.
For each retained word the checker verifies this against the
directed counts, using $D(s)\equiv 1+M(s)\pmod 2$ for the number
$M(s)$ of agreements.

| $j$ | Even lift, bit $i$ at $Z^i$ |
|---:|---:|
| 1 | 379080584003308501 |
| 3 | 27913622924735391 |
| 7 | 546903974357764449 |
| 17 | 320208573407455005 |

## Coverage

Use both cuts $(18,24)$ and $(17,24)$ of the
[mask search](shift-ratio.md#power-bounds-and-coverage). Each cut
visits $\binom{59}{w}/59$ translation classes. The counts are
23,682,737,320,935 at $w=19$ and 47,365,474,641,870 at $w=20$.
The two cuts must give identical disjoint and balanced counts,
checksum, first rejection histograms and retained words. The
[scanner](shift-ratio.cpp) sums at most 40 differences of unit
vectors. Each summand has error below two grid units, so the
filter at 132 allows 80 units of vector error when $w=20$.
The checker tests every retained word by directed lag counts,
then uses the necessary power ceiling of 120. It rotates the
alphabet to put the deficient letter first before calculating
the norm required of a partner.

| $w$ | $j$ | Disjoint | Balanced | At most 132 | At most 120 |
|---:|---:|---:|---:|---:|---:|
| 19 | 1 | 90,357,529 | 22,671,159 | 64 | 0 |
| 19 | 3 | 90,356,352 | 22,674,288 | 68 | 2 |
| 19 | 7 | 90,362,687 | 22,675,029 | 88 | 2 |
| 19 | 17 | 90,347,893 | 22,666,191 | 68 | 0 |

All the retained rows with powers at most 120 fail the [necessary partner tests](shift-ratio.md#excluding-the-rows-below-the-ceiling). Counting distinct norms gives 2 by coprime divisors.

## Replay

The [receipt](shift-order233.json.gz) includes 100 raw blocks and the norm certificates.
Check it with the first command. The rest repeat both cuts with direct
controls on the largest head counts. Add `-mbmi2 -mpopcnt -mavx512f`
for the vector path on a supporting processor.

~~~sh
set -eu
python3 -IB shift-order233.py --end 4 --compare shift-order233.json.gz
D=$(mktemp -d)
c++ -std=c++17 -O3 -DORDER_LIST shift-ratio.cpp -o "$D/a19"
c++ -std=c++17 -O3 -DORDER_LIST -DMAJORITY shift-ratio.cpp -o "$D/a20"
python3 -IB shift-order233.py --binary "$D/a19" "$D/a20" --controls --work "$D/work" --end 4 --compare shift-order233.json.gz
~~~
