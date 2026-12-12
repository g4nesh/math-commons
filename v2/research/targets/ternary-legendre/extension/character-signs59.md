# Frequency signs and an upper bound on the agreement variance

Take the [quadratic-character case at 59](character-winding59.md).
The integer vector $a$ on the 29 opposite lag pairs has sum zero,
entries in $[-2,2]$ and even squared length $Q\le20$.
**Neither $Q=18$ nor $Q=20$ is possible, so $Q\le16$.** This
bounds the sum of the squared deviations of the agreement counts
from 19 by 64. It leaves the smaller cases open to other tests.

## How much mass each sign needs

Let $H_{kj}=2\cos(2\pi kj/59)$ for $1\le k,j\le29$ and $A=Ha$.
The column sums are $-1$ and $H^2=59I-2J$, where $J$ is all ones.
Thus $\sum A_k=0$ and $\sum A_k^2=59Q$. No $A_k$ vanishes. Otherwise
the polynomial with coefficients $a_j$ at both $\pm j$ and zero
constant term would be divisible by $\Phi_{59}$, forcing $a=0$.

Write $\sigma_k=\operatorname{sign}(A_k)$, and swap the rows if
needed to have $l\le14$ positive signs. Put $c=6696/1000$, strictly
larger than the power bound $20-\sqrt{177}$. The positive entries
and the magnitudes of the negative entries each sum to $R$, say.
With total $R=mc+u$, $m=\lfloor R/c\rfloor$, $0\le u<c$, the sum of
squares on either side is at most $mc^2+u^2$. Indeed transferring
mass from the smaller to the larger of two interior entries increases
the square sum until one reaches 0 or $c$.

Inverting this increasing upper bound at $59Q/2$ gives
\[
 h=\left\lfloor\frac{59Q}{2c^2}\right\rfloor,\qquad
 (H\sigma)\cdot a=2R\ \ge\
 L_Q=2\left(hc+\sqrt{59Q/2-hc^2}\right).
\]
In particular $59Q\le2lc^2$ since $R\le lc$. Thus $l$ is 12, 13
or 14 at $Q=18$, and only 14 at $Q=20$.

## One representative per sign orbit

Index frequencies modulo sign by $2^0,2^1,\dots,2^{28}$ in successive
powers of two. Dilation rotates the binary string of positive
frequencies and permutes the sites. Its orbit has size 29 since
29 is prime and both signs occur. Give a one weight $29-l$ and a
zero weight $-l$. The total weight is zero, and no nonempty proper
segment has weight zero by coprimality. Starting just after the
unique minimum of the 29 cyclic prefix sums gives the only rotation
with all nonempty proper prefix sums positive.

The first one must be at position 0. After $i>0$ ones, the next
one can be at $j$ only if $29i>lj$. Checking precisely these
conditions suffices since runs of zeros decrease prefix sums, and
the final run ends at zero. The sign counts are respectively
1,789,515, 2,340,135 and 2,674,440, each $\binom{29}l/29$.

## Enumerating all assignments above a score

The [scan](character-signs59.cpp) uses the [certified cosine grid](one-split-spectrum.py)
$G$ for $SH$, $S=2^{36}$, with error below one per entry. Write
\[
 T_j=S+2\sum_{\sigma_k=1}G_{kj}.
\]
This approximates $S(H\sigma)_j$ with error at most $2l$ by the
column sum identity. For a proposed multiset, let $n,m,p,r$ count
the entries that equal $-2$, are negative, are positive, and equal
$2$, respectively. Each sign has mass $w=Q/2-n-r$, so
$m=w-n$ and $p=w-r$. The necessary integer score is
\[
                 T\cdot a\ \ge\ \lfloor S L_Q\rfloor-4lw .
\]
The floor uses integer square root. All scores fit signed 64-bit
arithmetic, with the scaled radicand and squared trial roots in
signed 128-bit arithmetic.

Sort $T$ in increasing order. The maximum score pairs it with
the sorted multiset. For a fixed prefix, the sorted suffix still
attains the best possible completion by rearrangement. Represent
this suffix by the four starting indices for values at least
$-1,0,1,2$. At site $i$ try each value still available. Moving
a unit layer whose start is $k$ to include position $i$ instead
of $k$ costs $T_k-T_i$ in the sorted order. Each such crossing
advances its start by one in the next suffix. Stop trying larger
values as soon as the loss exceeds the remaining score allowance.
For a whole assignment test every original frequency, requiring
$|\sum_j G_{kj} a_j|\le\lfloor Sc\rfloor+2w$.

| $Q$ | Sign and multiset combinations reaching the score | Assignments tested | Passes |
|---:|---:|---:|---:|
| 18 | 10,399,458 | 182,333,315 | 0 |
| 20 | 191 | 192 | 0 |

An assignment is counted once per sign representative where it
meets the score. The sign of a trial spectrum need not match that
representative. Any feasible vector must be tested for its actual
sign pattern after normalization.

## Replay

The [records](character-signs59.json) give the number of sign
representatives for each $l$, then rows with $l,Q,n,r$ and the
three counts in the table. The [checker](character-signs59.py)
enumerates all four multiplicities independently. Its control
compares the complete assignment and survivor sets with direct
enumeration of all $29\cdot28\cdot27\cdot26$ placements of
$(2,-2,1,-1)$ for a sign pattern with a known survivor.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 character-signs59.cpp -o "$D/signs"
python3 -IB character-signs59.py "$D/signs"
~~~
