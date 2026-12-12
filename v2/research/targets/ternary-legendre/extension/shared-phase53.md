# Shared colors at period 53 with phase order dividing 785 modulo shifts

Suppose a pair shares a color after translation, or after a reflection
followed by conjugation. Align that color and name it 1. Write $E$ for
its positions. The [phase calculation](shared-phase-orbits.md#the-quotient-after-conjugate-reversal)
identifies the odd binary lift $U$ of $E^*/E$ as the operator taking
the first row $X$ to the conjugate reversal of the second. The rows
in this new pair are $X,UX$ and their letter 1 occupies $E,E^*$.
The order $d$ of $U$ modulo shifts divides $5\cdot157\cdot1613$.

**The order must be divisible by 1613.** The searches below exclude every remaining class with order dividing 785. The [order-1613 calculation](shared-phase1613.md) also rules out 1613 itself. Hence the order is a multiple of $5\cdot1613$ or $157\cdot1613$.

## Fifteen remaining operators when 1613 does not divide the order

Assume $d\mid785$. Translating both aligned rows by $t$ multiplies
$U$ by $Z^{-2t}$. There is a unique translation making $U^{785}=1$
because 1570 is invertible modulo 53. The odd binary units form a
cyclic group of order $2^{52}-1$ by evaluation at a primitive root.
The element
\[
 g=(1+Z+Z^3)^{(2^{52}-1)/785}
\]
has order 785. The [checker](shared-phase53.py) tests both maximal
proper divisors of 785 and generates all 785 powers.
A simultaneous dilation by 2 squares the operator. The resulting
orbits break down as follows.

| Order | Number of elements | Orbit size | Classes |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 5 | 4 | 4 | 1 |
| 157 | 156 | 52 | 3 |
| 785 | 624 | 52 | 12 |

The [small-order exclusions](shared-phase-orbits.md#small-orders-modulo-shifts)
handle the first two rows. Choose the least integer bit mask in each
remaining class and sort by order, weight and mask. Bit $i$ marks $Z^i$.

## Searching a class

Use the [fixed-color search](mirror-colors.md) with this operator.
Its elimination needs only the identities $UU^*=1$ and $U(1)=1$
for a binary mask. For $L(A)=(UA)^*$ the fixed equation $L(A)=A$
is $A^*=UA$. Its solutions on the primitive factor form a line
over the subfield of order $2^{26}$ by the
[phase count](shared-phase-orbits.md#affine-action-and-counts),
including zero. The principal bit is free. Hence $K=1+L$ squares
to zero and has rank 26. Its image is the even fixed subspace,
since every output is even and the dimensions agree. Enumerate all
fixed masks $E$ of weight 17 or 18 via the $2^{26}$ even solutions
and their complements. For $F$ the first row's mask of $\omega$, the
second mask is $UF$. Both must avoid the corresponding positions of
1. If $|E|=18$, conjugating both rows simultaneously allows choosing
$\omega$ deficient in both, so the test requires $|F|=|UF|=35-|E|$.

The other agreements in the original aligned rows
have mask $C=KF$. Empty agreement and switch blocks are excluded
by the affine-copy results. The [quadratic residual](mirror-colors.md#the-skew-residual-is-quadratic)
gives a linear system in the preimages of each reachable $C$.
The solver lists all lifts with skew divisible by four. The checker
reconstructs both rows of every lift, tests composition, requires
zero integer skew and checks the actual directed transitions.

## Coverage

| Index | Order | Weight | Mask | Size 17 | Size 18 | Lifts | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [0](shared-phase53-00.json.gz) | 157 | 21 | 27441673511224 | 481,168 | 963,136 | 15,056 | 1,542 | 18 | 0 |
| [1](shared-phase53-01.json.gz) | 157 | 25 | 81208915762245 | 481,832 | 963,536 | 15,588 | 1,582 | 20 | 0 |
| [2](shared-phase53-02.json.gz) | 157 | 33 | 914164432860149 | 481,748 | 962,556 | 15,396 | 1,444 | 0 | 0 |
| [3](shared-phase53-03.json.gz) | 785 | 21 | 12621854464656 | 480,532 | 963,392 | 15,696 | 1,684 | 16 | 0 |
| [4](shared-phase53-04.json.gz) | 785 | 21 | 40424761414988 | 481,148 | 963,080 | 15,544 | 1,624 | 2 | 0 |
| [5](shared-phase53-05.json.gz) | 785 | 21 | 53715755451419 | 481,704 | 962,600 | 16,212 | 1,628 | 38 | 0 |
| [6](shared-phase53-06.json.gz) | 785 | 25 | 167809411084054 | 482,032 | 962,652 | 15,004 | 1,684 | 18 | 0 |
| [7](shared-phase53-07.json.gz) | 785 | 25 | 478992402255971 | 481,356 | 963,252 | 14,996 | 1,570 | 10 | 0 |
| [8](shared-phase53-08.json.gz) | 785 | 29 | 50156273063734 | 482,681 | 958,792 | 69,096 | 7,818 | 6,142 | 0 |
| [9](shared-phase53-09.json.gz) | 785 | 29 | 69372015519656 | 481,764 | 962,464 | 15,172 | 1,534 | 2 | 0 |
| [10](shared-phase53-10.json.gz) | 785 | 29 | 208626885179589 | 480,864 | 962,528 | 15,592 | 1,660 | 4 | 0 |
| [11](shared-phase53-11.json.gz) | 785 | 29 | 242620636584767 | 481,492 | 963,420 | 15,232 | 1,492 | 20 | 0 |
| [12](shared-phase53-12.json.gz) | 785 | 29 | 273215526786838 | 481,152 | 962,544 | 15,424 | 1,560 | 22 | 0 |
| [13](shared-phase53-13.json.gz) | 785 | 29 | 363518959630323 | 481,556 | 962,596 | 15,300 | 1,554 | 10 | 0 |
| [14](shared-phase53-14.json.gz) | 785 | 29 | 659531628080254 | 481,404 | 963,280 | 16,212 | 1,696 | 40 | 0 |

Each receipt stores 64 consecutive ranges of $2^{20}$ indices,
including the weight histograms, restricted dimensions, counts and
the individual lifts. Its seven totals count the disjoint candidate
blocks, reachable blocks, soluble systems, lifts, balanced lifts,
lifts with exact skew and pairs, in that order.

Across all 15 operators the checker examined 285,520 lifts. Of these, 30,072 were balanced and 6,362 also had zero integer skew. None passed all directed transition counts.

## Reproduction

The first loop checks the orbit inventory, coverage and all listed
lifts. The second regenerates the ranges with the [solver](mirror-colors.cpp).
A stored range can be reused with the same executable and sources.
The literal controls compare the solver with direct choices for 5
operators at length 5 and 33 at length 11, covering 20 and 2,860
triples respectively.

~~~sh
set -eu
for i in $(seq 0 14)
do
    f=$(printf "shared-phase53-%02d.json.gz" "$i")
    python3 -IB shared-phase53.py --begin "$i" --end "$((i+1))" --compare "$f"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt mirror-colors.cpp -o "$D/solve"
for i in $(seq 0 14)
do
    f=$(printf "shared-phase53-%02d.json.gz" "$i")
    python3 -IB shared-phase53.py --begin "$i" --end "$((i+1))" --binary "$D/solve" --work "$D/work" --controls --compare "$f"
done
~~~
