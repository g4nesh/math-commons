# Five sites outside a shared color

Suppose two rows of a ternary Legendre pair at 53 or 59 agree on an
entire color. After naming that color 1, let $E$ be its set of sites,
$C$ the other agreements and $S$ the switches. Then **both $C$ and $S$
have at least six sites**. In particular a five-change alignment that
preserves the pair equations would have to use all three letters at
the changed sites. The [short progression search](five-progressions.md) covers mixed changes on a subset of the supports. The [six-site search](common-color-six.md) strengthens both bounds at 53 and 59.

## Both five-site cases in one traversal

The [earlier bounds](common-color-phase.md) leave the cases $|C|=5$
and $|S|=5$ with $|E|=h$, where $p=3h-1$. In either case let $B$ be the
five-site block and $L$ the other block, of size $2h-6$. Use signed
masks $W$ on $C$ and $\delta$ on $S$. The two rows have signs
$W+\delta,W-\delta$ off $E$ for their letters $\omega,\omega^2$.
The sums of these sign lists are each $1$ or $-1$. Since $B$ has odd
size, its signed sum is $\pm1$ and the signed sum on $L$ is zero.
Exchanging rows negates $\delta$ and common conjugation negates both
signed masks. Thus choose three positives and two negatives on $B$
and require the first site of $L$ positive.

In either case the [binary phase relation](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
gives $E^*B=EB^*$ modulo two. Since 2 is primitive, $E/B$ on the
primitive factor has a unique symmetric lift of even augmentation.
The central coefficient of this lift is zero and $h$ is even.
Consequently every $E$ arises exactly once from
\[
 E=\sum_{i=1}^{(p-1)/2}t_i (Z^i+Z^{-i})B \pmod2 .
\]
Impose $E=0$ on $B$ by binary elimination and traverse the resulting
space in Gray order. Keep masks of weight $h$. An independent rank
calculation operates directly on the $p$ bits of $E$ using zero,
even-weight and symmetric overlap constraints.

The [driver](common-color-five.py) chooses each affine class of $B$
by sending all ordered pairs of its points to 0 and 1. The stabilizer
counts must recover $\binom p5$. The [reflection obstruction](common-color-phase.md)
discards the reflected classes. All other classes have trivial
stabilizer at the two target primes.

| Period | Classes | Reflected | Searched | Binary masks | Weight $h$ |
|---:|---:|---:|---:|---:|---:|
| [53](common-color-five-53.json) | 1,048 | 13 | 1,035 | 4,341,104,640 | 225,675,744 |
| [59](common-color-five-59.json) | 1,470 | 14 | 1,456 | 48,855,252,992 | 1,745,105,770 |

## Distinguishing the two cases

Write $K(Y)=E^*Y-EY^*$ over the integers and $N\subset B$ for the
two negatives. The [common-color equations](four-frontier-shared.md)
give $K(W)=0$. The winding polynomial $D$ of the first row satisfies
$K(\delta)=2D$. The [parity identity](common-color-parity.md) then gives
the following tests, both modulo two.
\[
 \begin{array}{ll}
 B=C:& K(N)=K(B)/2,\\
 B=S:& K(N)=K(B)/2+E^* L .
 \end{array}
\]
The halves exist by the initial binary constraints. For $B=C$ also
check $K(B-2N)=0$ over the integers.

The [enumerator](common-color-five.cpp) accumulates the low two bits
of $B^*E$ at all lags with five shifts. The low bits are symmetric.
Subtracting the reversed counts and dividing by two therefore gives
the exclusive-or of the two high-bit masks modulo two. The sign of
this subtraction is immaterial. For the switch case add $E^*E+E^*B$
modulo two, using $|E|$ even. The ten left sides are pairwise sums of
the single-site skew masks.

## Orienting the large block

Write $V=L-2Q$ for its signed mask. We need $|Q|=h-3$. Let
$Y=B-2N$ and let $J$ be the all-ones list. The real equation is
\[
 3EE^*+YY^*+VV^*=4h+(h-1)J .
\]
At each nonzero lag this implies
\[
 QL^*+LQ^* \equiv
  \big(3EE^*+YY^*+LL^*-(h-1)J\big)/2\pmod2 .
\]
For $B=S$ we also require $K(Q)=K(L)/2\bmod2$. Reject odd numerators.
Solve the binary systems including the first-site and weight parity
conditions. Test every solution of the required size against the
integer equations. An exact survivor requires a direct ternary
difference check at every directed lag and stops the run.

| Period | $B$ | Small-block parity | After $K(W)$ if known | Consistent | Signed assignments | Balanced | Exact |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| 53 | $C$ | 12,756 | 12,542 | 0 | 0 | 0 | 0 |
| 53 | $S$ | 59 | 59 | 31 | 544 | 171 | 0 |
| 59 | $C$ | 26,875 | 26,513 | 17,194 | 692,608 | 192,571 | 0 |
| 59 | $S$ | 71 | 71 | 28 | 960 | 278 | 0 |

## Reproduction

Each record starts with $B$, the dimension of the binary space,
its cardinality and the number at weight $h$. The next two groups
of seven counts follow the last table for $C$ and $S$, with a
separate direct pair counter after each exact count.

The first loop rechecks classes, dimensions, accounting and output
digests. The second repeats the actual enumerations. Each batch of
up to twelve masks is restartable with the same executable. The
hardware flags are optional. The controls at 11 test all six support
classes, including reflections, by direct subsets. At 29 the masks
1,039 and 8,388,747 use the equations on $E$ instead of the quotient
generators. Both controls enumerate signs directly and compare all
counters. At 29 they exercise three passing small switch orientations,
one consistent system and one balanced large filling.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB common-color-five.py "$p" --compare "common-color-five-$p.json"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpclmul -mpopcnt common-color-five.cpp -o "$D/check"
for p in 53 59
do
    python3 -IB common-color-five.py "$p" --work "$D/work" --binary "$D/check" \
        --controls --compare "common-color-five-$p.json"
done
~~~
