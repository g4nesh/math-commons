# The largest remaining supports for character winding at 59

Use the [rank-30 reductions](character-winding59.md). On the 29 lag
pairs write $a_j=(M_j-19)/2$. Each entry is $0$ or $\pm1$ by
the [doubled-deviation exclusion](character-double59.md). The number
$h$ of positive sites equals the number of negative sites. The
[sign bound](character-unit59.md) and [four-site test](character-four59.md)
give $3\le h\le7$.

**Neither $h=6$ nor $h=7$ is possible.** Thus exactly three,
four or five of the 29 opposite lag pairs have 17 agreements,
the same number have 21 and all others have 19. This still
leaves the existence of a rank-30 pair open. See the
[short supports](character-small59.md) for the remaining cases.

## Direct enumeration

The [program](character-sites59.cpp) uses the 29 powers of two
modulo sign to index the sites. A mask with bit $i$ set contains
site $2^i$ up to sign modulo 59. Write $P$ and $N$ for the masks
of the positive and negative sites.

Dilation rotates both masks. First enumerate all positive masks of
size $h$ containing bit 0. Among these keep only the least integer
in each rotation class. It has bit 0 set, since otherwise dividing
by two via a rotation decreases the mask. The classes have size
29 since $0<h<29$ and 29 is prime. For each such $P$, choose
$N$ in all ways from the complement. Thus the number of ordered
placements is $\binom{29}h\binom{29-h}h/29$.

For each placement the power bound requires
\[
  \left|\sum_{j=1}^{29} 2a_j\cos(2\pi kj/59)\right|
      \le 20-\sqrt{177}\quad(1\le k\le29).
\]
The [cosine enclosures](one-split-spectrum.py) at scale $S=2^{36}$
certify rounding to scale $g=512$. Intersect the 29 tests by
computing all entries of the signed sum in parallel. Allow absolute
values up to $\lfloor6.696g\rfloor+h$, since each term has
rounding error at most $1/2$. During the calculation each signed
16-bit lane has absolute value at most $2h\cdot1024$.

Retest each survivor on the $S$ grid. If the peak absolute value
on this grid is $m$, the peak before rounding lies between
$(m-2h)/S$ and $(m+2h)/S$. The program checks $m<7S$, then
compares both bounds with $20-\sqrt{177}$ by squaring. It stops
on any unresolved comparison.

| $h$ | Positive masks | Ordered placements | Pass at 512 | Pass at exact bound |
|---:|---:|---:|---:|---:|
| 6 | 16,380 | 1,653,511,860 | 38 | 34 |
| 7 | 53,820 | 9,178,678,080 | 0 | 0 |

An independent [frequency sign scan](character-unit59.md) at
$h=7$ gives 8,687,790 sign representatives with $10\le l\le14$.
Of these, 8,494,046 reach the score. None of 38,348,176,765
assignments passes the scale-512 test. This count includes trials
of the same assignment at different sign representatives.

## Row exchange and norm obstructions

Swap $P,N$ and rotate to normalize the new positive mask. This
involution has no fixed placement, since a rotation exchanging
the masks would square to the identity on $P$ and the rotation
group has odd prime order. The [checker](character-sites59.py)
pairs the 34 survivors explicitly and keeps the lexicographically
first $(P,N)$ of each pair.

A Legendre pair requires both signs, so an obstruction for
either sign excludes the placement. For each recorded sign
$\epsilon$ compute the [required norm](character-four59.md#replaying-each-exclusion)
of that row by CRT. The checker also compares one example per
sign used against the Newton calculation. It checks coprime
divisors or proves primality of the split factors and imposes
the [joint relative norm conditions](character-winding59.md#keeping-the-same-prime-choices-in-two-fields).

| First obstruction | Orbits |
|---|---:|
| Coprime divisor | 11 |
| Eisenstein residue at 59 | 4 |
| Further residue at 3 | 2 |

## Replay

The [file](character-sites59.json) contains the two rows of search
counts, the masks $P,N$, sign and certificate for each arithmetic
test and counts by obstruction. As a control at $h=2$, the checker
compares the surviving sets with the independent partition into
two doubletons in physical coordinates. The 3,474 ordered survivors
represent precisely the 1,737 orbits passing the earlier power test.

Use AVX-512BW and POPCNT with Python 3.12 and `python-flint==0.9.0`.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mavx512bw -mpopcnt character-sites59.cpp -o "$D/scan"
python3 -IB character-sites59.py "$D/scan"
~~~

To repeat the separate sign check at $h=7$ in the same directory
use the following commands.

~~~sh
c++ -O3 -std=c++17 -mavx512bw -mpopcnt character-unit59.cpp -o "$D/signs"
python3 -IB - "$D/signs" <<'PY'
import runpy, sys
from pathlib import Path
m = runpy.run_path("character-unit59.py")
grid = runpy.run_path("one-split-spectrum.py")["physical_grid"](59)[::3]
rows = m["check"](Path(sys.argv[1]), grid, 7)
m["need"]([sum(v) for v in list(zip(*rows))[1:]] ==
          [8687790, 8494046, 38348176765, 0, 0])
PY
~~~
