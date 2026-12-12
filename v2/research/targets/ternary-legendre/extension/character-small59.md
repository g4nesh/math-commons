# The three short supports at period 59

In the [quadratic-character case](character-winding59.md), the
number $h$ of lag pairs with 21 agreements equals the number with
17. The other $29-2h$ pairs have 19. Only $Q=2h$ in $\{6,8,10\}$
survives the [larger support exclusions](character-sites59.md).

**The case $Q=10$ is excluded.** Of the 1,339 surviving orbits,
1,337 fail the divisor or joint quadratic tests and the last two
fail the cyclotomic norm test. This leaves only $Q=6$ and $Q=8$
for a rank-30 pair at period 59.

## Complete spectral enumeration

Apply the [direct support scan](character-sites59.cpp) separately
at $h=3,4,5$. Columns below count the ordered placements after
dilation, those passing the 512 grid and the exact power test,
then the orbits left after exchanging rows.

| $Q$ | Ordered | Scale 512 | Exact power bound | Unordered |
|---:|---:|---:|---:|---:|
| 6 | 327,600 | 31,390 | 30,870 | 15,435 |
| 8 | 10,360,350 | 29,194 | 27,948 | 13,974 |
| 10 | 174,053,880 | 2,966 | 2,678 | 1,339 |

All **30,748** surviving orbits meet a necessary spectral bound.
No row or pair is inferred from a pass. They are distinct under
the stated equivalences since the checker tests normalization and
pairs off the entire list by row exchange. The finer grid certifies
both sides of each comparison strictly.

## Arithmetic coverage

For each unordered orbit take the lesser of the two normalized
ordered representatives $(P,N)$ lexicographically. As in the
[larger support calculation](character-sites59.md#row-exchange-and-norm-obstructions),
both signs must occur. For the recorded sign the
[checker](character-small59.py) forms the required integer norm
by CRT. It cross-checks one result for each sign used by the
Newton identities. It verifies the coprime divisor or applies
the [joint relative norm tests](character-winding59.md#keeping-the-same-prime-choices-in-two-fields)
to the supplied split primes. If those tests leave an orientation,
the [cyclotomic norm test](cyclotomic-norm.md) must exclude all
compatible choices.

Only the first arithmetic obstruction for each excluded orbit is
counted. The open column counts orbits awaiting an exclusion or
a construction.

| $Q$ | Divisor | At 59 | At 3 | Quadratic lattice | Cyclotomic | Excluded | Open |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [6](character-small59-6.json.gz) | 11,641 | 2,154 | 550 | 393 | 2 | 14,740 | 695 |
| [8](character-small59-8.json.gz) | 10,560 | 1,942 | 482 | 424 | 3 | 13,411 | 563 |
| [10](character-small59-10.json.gz) | 1,027 | 211 | 54 | 45 | 2 | 1,339 | 0 |

**29,490 of the 30,748 orbits are excluded by arithmetic.**
The remaining 1,258 are open in this calculation.

## Reusing the prime choices

The [two relative norms](character-winding59.md#keeping-the-same-prime-choices-in-two-fields)
and the [cyclotomic norm](cyclotomic-norm.md) must come from the
same $V$. This lets us skip lattice tests for incompatible choices.

Write $\sigma$ for conjugation of $\omega$ alone, $W=VV^\sigma$ and
$\tau(u)=\sum_{j=1}^{58}\chi(j)u^j$. If the chosen prime of $V$ above
$q$ evaluates $(\omega,\zeta)$ at $(w,u)$, then $W(u)=0\bmod q$.
The same choice contributes $\tau(u)$ to the CRT residue used in
the quadratic lattice. The opposite prime gives the inverse root
$u^{-1}$ and $\tau(u^{-1})=-\tau(u)$ since $\chi(-1)=-1$.

For each split prime the checker verifies that the cyclotomic
target has just two reciprocal primitive roots. Their Gauss sums
are distinct since their squares are $-59$ modulo $q$ and
$q\nmid118$. Thus the combined residue fixes the root at every
prime. Write $R$ for the set of residues modulo the norm $n$
that passed both relative norm tests. For a CRT root $u$ we keep
its cyclotomic lattice exactly when
\[
            R\cap\{\tau(u),-\tau(u)\}\ne\varnothing\pmod n .
\]
The second sign accounts for simultaneous inversion. Conjugating
$W$ inverts every root and preserves the cyclotomic norm equation
and the required residue at $\zeta=1$. The checker verifies that
these intersections partition $R$ and that no retained lattice
contains a unit vector.

## Replay

Each linked file contains the five search counts including the
number of positive masks, rows $(P,N,\epsilon,\text{proof})$,
counts by reason and the sorted list of all remaining mask pairs.
Bit $i$ represents $2^i$ modulo sign. The proof is an integer
divisor or the split factors and surviving choice counts. The
checker removes every certified row once and recomputes the
remaining list. Run without the final argument for the spectral
counts alone. Use AVX-512BW, POPCNT, Python 3.12 and `python-flint==0.9.0`.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mavx512bw -mpopcnt character-sites59.cpp -o "$D/scan"
python3 -IB character-small59.py "$D/scan"
python3 -IB character-small59.py "$D/scan" 6
python3 -IB character-small59.py "$D/scan" 8
python3 -IB character-small59.py "$D/scan" 10
~~~
