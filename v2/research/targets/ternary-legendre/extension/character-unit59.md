# Unit deviations at the top of the character range

In the [rank-30 case at 59](character-winding59.md), all nonzero
deviations $a_j$ from the mean on the half scale are
[unit deviations](character-double59.md). Write $Q=2h$ so that
there are $h$ entries of each sign.

**The case $Q=16$ is impossible.** This leaves $3\le h\le7$ before
the [direct support test](character-sites59.md).
This upper bound uses only the real spectra once the doubled
deviations have been excluded.

## The two sets of sites

Apply the [frequency sign argument](character-signs59.md) with
$c=6696/1000$, $S=2^{36}$, and the same score vector $T$ computed
from the $l$ positive frequencies. At $h=8$ the inequality
$59h\le lc^2$ and normalization give $11\le l\le14$.
For the positive and negative sites $P,N$ we need
\[
       \sum_{j\in P} T_j-\sum_{j\in N}T_j
          \ \ge\ \lfloor S L_{2h}\rfloor-4lh .
\]
Here $L_{2h}$ is the lower bound on the sum of the absolute
spectral values. This includes the grid error for $2h$ sites.

For each sign representative sort the sites by $T_j$. Use scores
$T_j$ for $P$ and $-T_j$ for $N$. The top $h$ sites on each side
give an upper bound on the score. Use opposite tie orders so these
two starting sets are disjoint. The excess of this bound over the
required score is the available allowance.

Every size-$h$ subset on one side is described uniquely by its
deletions from the initial top $h$ and additions from the rest.
Number positions from zero in order of decreasing score. Pair
the deletions in decreasing index order with the additions in
increasing index order. Each exchange costs the deleted score
minus the added score. Each cost is nonnegative and for fixed
deletion increases weakly with the addition index. This permits
stopping a loop as soon as its next cost exceeds the allowance.

The [program](character-unit59.cpp) enumerates every positive set
within the allowance, including the starting set. For each it
enumerates the negative sets within the remaining allowance by
the same recursion. Test disjointness only when evaluating a pair
of sets. An intermediate overlap is allowed since a later exchange
might remove it.

## Testing the spectrum

At scale $g=512$, round each $2g\cos(2\pi jk/59)$ to the nearest
integer, certifying that the enclosure at scale $S$ lies strictly
within its rounding interval. Accumulate the 29 signed sums in
parallel, updating them at each exchange. Each contribution has
absolute value at most 1024. At most 16 terms are needed, so even
the signed 16-bit partial sums fit. Test the absolute values against
$\lfloor gc\rfloor+h$, allowing half a unit of error per occurrence.
A survivor would be tested again at scale $S$ with error $2h$.

| $Q$ | Sign representatives | Reaching the score | Disjoint assignments | Passes at scale 512 |
|---:|---:|---:|---:|---:|
| 16 | 7,997,100 | 6,119,317 | 1,917,943,871 | 0 |

A vector can be counted at more than one sign representative. The
necessary score ensures coverage at its actual signs up to rotation
and simultaneous negation.

## Replay

The [records](character-unit59.json) give $l$, the four counts in
the table and the count passing the finer grid. For a control with
$h=2$ the [checker](character-unit59.py) tries all disjoint pairs
of doubletons for one sign pattern. Comparing the full sets confirms
the same 1,443 assignments above the threshold and 1,009 passing the
spectral tests. The executable needs AVX-512BW and POPCNT.

~~~sh
set -eu
D=$(mktemp -d)
c++ -std=c++17 -O3 -mavx512bw -mpopcnt character-unit59.cpp -o "$D/check"
python3 -IB character-unit59.py "$D/check"
~~~
