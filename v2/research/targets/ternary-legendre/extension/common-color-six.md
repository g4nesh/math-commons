# Six sites outside a shared color

Suppose a [shared color](one-color-match.md) has been aligned and
called 1 in both words. At 53 **at least eight other positions agree
and at least seven switch**. For a shared deficient color the switches
also number at least eight. Indeed, after the
[five-site exclusions](common-color-five.md) it suffices to exclude
six sites on either side and apply the
[agreement congruence](shared-color-sum.md#consequences). The other
agreements are even in number at 53, and the switches are even when
the shared color is deficient.

At 59 **at least seven other positions agree and at least seven switch**. For a shared deficient color both numbers are even and hence at least eight.

The [seven-site calculation](common-color-seven.md) raises the switch bound at 53 and both bounds at 59.

## The two block sizes

Put $p=3h-1$ and denote the common color by $E$, of size
$e\in\{h-1,h\}$. The extra agreements $C$ and switches $S$ carry
signed masks $W,\delta$, respectively. The signs for the remaining
letters $\omega,\omega^2$ are $W+\delta$ and $W-\delta$ in the two rows.
Let $B$ be the six-site block, either $C$ or $S$, and put $L=J-E-B$.

Both signed sums on $C$ and $S$ are integers of absolute value at
most one by composition. Thus $B$ has three signs of each kind.
For $e=h-1$, $L$ has size $2h-6$ and sum zero. For $e=h$, it has
size $2h-7$ and sum $\pm1$. Row exchange negates the switch signs
and common conjugation negates both sign lists. Fix the first sign
on $B$ positive. On $L$ fix the first sign positive at even size or
the total sum to $+1$ at odd size. In particular there are ten
possible negative triples $N$ on $B$ and exactly $\lfloor |L|/2\rfloor$
negatives $Q$ on $L$.

## Generating shared masks

Enumerate all six-site supports containing $0,1$ and identify them by
normalizing every ordered pair of sites. Check the stabilizer counts
against $\binom p6$. Remove the
[reflected supports](common-color-phase.md#the-three-blocks-have-the-same-binary-phase).
At these primes every remaining support has trivial stabilizer.

As in the [four-switch search](four-frontier-shared.md), $E/B$ at
a primitive binary root is fixed by reversal. Here 2 is primitive and
the unique symmetric lift of that quotient with even augmentation has
zero central coefficient. In the binary cyclic ring every possibility
is given once by
\[
 E=(e\bmod2)J+B\sum_{i=1}^{(p-1)/2}t_i(Z^i+Z^{-i}).
\]
Impose zeros on $B$ by elimination and traverse the affine solution
space in Gray order. Keep the prescribed weight. The
[verifier](common-color-six.py) separately computes dimension and
consistency directly on the bits of $E$ from disjointness, parity
of the weight and $E^*B=EB^*$.

| Period | Classes | Reflected | Searched | Shared size | Binary masks | Of required weight |
|---:|---:|---:|---:|---:|---:|---:|
| [53](common-color-six-53.json.gz) | 8,380 | 100 | 8,280 | 17 | 17,364,418,560 | 676,087,998 |
| [53](common-color-six-53.json.gz) | 8,380 | 100 | 8,280 | 18 | 17,364,418,560 | 1,128,456,422 |
| [59](common-color-six-59.json.gz) | 13,230 | 126 | 13,104 | 19 | 219,848,638,464 | 5,809,111,152 |
| [59](common-color-six-59.json.gz) | 13,230 | 126 | 13,104 | 20 | 219,848,638,464 | 9,889,151,462 |

## Sign tests

Use $K(Y)=E^*Y-EY^*$ over the integers and $Y=B-2N$. The
[shared-color equations](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
and the [winding parity identity](common-color-parity.md) require
\[
 K(N)\equiv K(B)/2+
 \begin{cases}0 & B=C,\\ E^*L & B=S\end{cases}
 \pmod2.
\]
The [enumerator](common-color-six.cpp) obtains $K(B)/2$ modulo two
by adding six shifts of $E$ on two bit planes and comparing the high
plane with its reverse. The low plane is symmetric.
The switch case uses $E^*L=(e\bmod2)J+E^*E+E^*B$ modulo two. For
$B=C$ require the exact equality $K(Y)=0$. It implies
$\sum_i iY_i=0\bmod p$ since $Y(1)=0$.

For each survivor put $V=L-2Q$. At each nonzero lag solve
\[
 LQ^*+QL^* \equiv
 \big(3EE^*+YY^*+LL^*-(2e-h-1)J\big)/2\bmod2.
\]
For $B=S$ also solve $K(Q)=K(L)/2\bmod 2$. Reject odd numerators.
Include the first-sign constraint when applicable and the weight
parity of $Q$. Enumerate every solution, check the required weight
and test the original integer skew and real equations. An exact hit
is checked against the directed differences at every ordered lag
and stops the run for review.

| Period | Shared size | Block | Sign parity | Exact skew if known | Consistent | Assignments | Balanced | Pairs |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 53 | 17 | $C$ | 7,674 | 7,320 | 5,971 | 243,648 | 62,764 | 0 |
| 53 | 17 | $S$ | 186 | 186 | 87 | 1,600 | 440 | 0 |
| 53 | 18 | $C$ | 14,691 | 14,160 | 11,767 | 616,448 | 155,597 | 0 |
| 53 | 18 | $S$ | 0 | 0 | 0 | 0 | 0 | 0 |
| 59 | 19 | $C$ | 19,199 | 18,568 | 16,091 | 1,473,888 | 341,627 | 0 |
| 59 | 19 | $S$ | 209 | 209 | 107 | 3,616 | 975 | 0 |
| 59 | 20 | $C$ | 29,456 | 28,490 | 24,218 | 2,270,432 | 519,620 | 0 |
| 59 | 20 | $S$ | 359 | 359 | 171 | 5,824 | 1,611 | 0 |

At $p=53,e=18$ no switch triple even passes the first sign test.
The [congruence](shared-color-sum.md) gives a separate obstruction to
six switches in this case.

## Reproduction

Each receipt row starts with $B,e$, the dimension, binary count and
weight count. The two groups of seven entries are the six counts in
the last table for $C$ and $S$, each followed by a direct pair counter.
The first loop rechecks coverage, ranks, consistency, counts and
digests. The last loop repeats the physical searches. The processor
flags are optional. To resume after interruption, keep the same
binaries and work directory. Checkpoints cover batches of 16 supports.

At 11 direct subsets test all six support classes. At 29 the three
masks 287, 4127 and 4194447 use an independent elimination on $E$.
The controls enumerate large-block signs directly and require identical
counters. At 29 they exercise eight consistent systems with $B=C$
and two with $B=S$, with three and one balanced assignments respectively.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB common-color-six.py "$p" --compare "common-color-six-$p.json.gz"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpclmul -mpopcnt common-color-six.cpp -o "$D/six"
for p in 53 59
do
    python3 -IB common-color-six.py "$p" --work "$D/work" --binary "$D/six" \
        --controls --compare "common-color-six-$p.json.gz"
done
~~~
