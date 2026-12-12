# Relative alphabet rotations at quotient weight 13

**A pair with quotient weight 13 differs in at least nine sites at 53
and eight at 59 under any relative translation and alphabet rotation.**
The [forward rotation test](rotation8.md) supplies the last step at 53.
After removing the quotient scalar the [corresponding-label bound](translated-distance.md)
is twelve. Here we cover the two remaining rotations. Independent shifts
and phase rotations preserve the pair equations, so the earlier
[exclusion through four changes](four-frontier-coverage.md) applies.
We check distances five through seven at both periods.

## A sparse sum determines the pair

Write $p=3h-1$ and use the [shifted binary operators](translate13.md#the-shifted-operators)
$V$. Normalize the first word to have deficient letter 1, so the
second word before the relative phase has the same deficient letter.
Common conjugation interchanges the two nonidentity phases while leaving
$V$ fixed. Thus the comparison is between $X$ and $P=\omega VX$ over the
four-element field, where $\omega^2+\omega+1=0$.

The support of $Z=X+P$ is precisely the set of changes. Its value at the
trivial root is $1+\omega=\omega^2$ because $h$ is even. In the binary
cyclic ring put $W=1+V+V^2$. Then
\[
  (1+\omega V)(1+\omega^2 V)=W,\qquad
  X=(R_0+\omega R_1)Z,\quad
  R_0=(1+V)W^{-1},\qquad R_1=VW^{-1}.
\]
The inverse exists for every operator here. The [enumerator](rotate13.cpp)
uses the exponent $2^{p-1}-2$ for the binary inverse, checking the
product against 1. One can check invertibility directly from the two
recorded masks by verifying
\[
 R_0+VR_1=1,\qquad R_1+V(R_0+R_1)=0.
\]
These identities are checked separately on every case.

For distance $d$, center the sum of the changed sites at zero modulo
$p$ by a common translation. This gives $\binom pd/p$ supports, since
$d$ is invertible modulo $p$. Select the first $d-1$ sites in increasing
order. The last must make the sum zero and exceed the previous site.
Label every selected site by one of the three nonzero field elements.
The number of assignments with sum $\omega^2$ is
\[
                     (3^d-(-1)^d)/4 .
\]
Indeed each specified nonzero sum has the same count $b_d$ and
$b_{d+1}=3^d-b_d$ with $b_1=1$. Split the sites into two groups and
join their assignments by this sum, adding the columns of the inverse
to recover $X$.

Reject zero letters in $X$, then in $P=X+Z$. Require each of the two
words to have two letters of size $h$ and one of size $h-1$, deficient
at $1,\omega$ respectively. Check the skew at all lags, then the
agreement counts. The [driver](rotate13.py) checks the quotient again
on all balanced candidates and uses literal directed counts to test
them. A physical pair stops the run for review.

## Results

The counts are per shifted representative and centered support. There
are 323 operators at 53 and 236 at 59. The two nonzero columns count
passes of the successive checks on $X$ and $P$.

| Period | Distance | Supports | Labeled | Nonzero $X$ | Both nonzero | Balanced | Exact skew | Pairs |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | [5](rotate13-53-5.json) | 17,488,835 | 1,066,818,935 | 397 | 182 | 34 | 0 | 0 |
| 53 | [6](rotate13-53-6.json) | 139,910,680 | 25,463,743,760 | 7,091 | 2,079 | 252 | 0 | 0 |
| 53 | [7](rotate13-53-7.json) | 939,400,280 | 513,851,953,160 | 125,479 | 16,291 | 818 | 0 | 0 |
| 59 | [5](rotate13-59-5.json) | 20,025,544 | 1,221,558,184 | 117 | 70 | 13 | 0 | 0 |
| 59 | [6](rotate13-59-6.json) | 180,229,896 | 32,801,841,072 | 1,743 | 608 | 70 | 0 | 0 |
| 59 | [7](rotate13-59-7.json) | 1,364,597,784 | 746,434,987,848 | 32,391 | 4,660 | 231 | 0 | 0 |

Each case lists a shift, the size of its orbit, $R_0,R_1$ and the
seven counters above. The balanced lists give the shift and both
binary coefficients of $Z$ followed by both coefficients of $X$.
The [receipt checker](rotate13-check.py) recovers traversal order
from the sites, the first group's sum and the labels. It reconstructs
the output digests and checks each rejection. All 1,104 balanced cases
at 53 fail skew by lag 5, and all 314 at 59 by lag 3.

The controls start directly from every word $X$ with nonzero letters
and value 1 at the trivial root. They check the two nonzero counts
and the entire set of balanced words for distances from 2 through
$\min(7,p-1)$. At 5 all five operators are invertible in the required
equation. At 11, 31 are invertible and the two singular rotations are
omitted. The corresponding balanced counts are 16 and 7,530, including
8 and 100 pairs respectively.

## Reproduction

The first command checks the saved results. To repeat the complete
enumeration, continue with the compiler and loop. Checkpoints are per
operator and distance. Repeating the command reuses completed outputs.

~~~sh
set -eu
python3 -IB rotate13-check.py rotate13-*-*.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt rotate13.cpp -o "$D/solve"
for p in 53 59
do
    for d in 5 6 7
    do
        python3 -IB rotate13.py "$D/work" "$p" "$d" --binary "$D/solve" --controls \
            --compare "rotate13-$p-$d.json"
    done
done
~~~
