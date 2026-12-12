# Identity autocorrelation modulo two at 59

**No such word can occur in a Legendre pair.** This completes the norm-one multiplier restriction at 59. The two words can match up to a common norm-one scale and color permutation only at multipliers $1$ and $-1$.

The test is on individual ternary words with multiplicities $19,20,20$
and autocorrelation $H=1$ in the cyclic ring over $\mathbb F_4$.
Equivalently, at every nonzero shift **all three digit-difference
counts are odd**. Indeed their sum is 59, and vanishing at a
nontrivial cube root in characteristic two requires equal parities.
A Legendre pair would have identical $H$ for its two words and
every nonprincipal Fourier power would have to be at most 120.

## Why this case matters

Consider a comparison by dilation by $u$, reordering the three
masks and multiplying them by a common norm-one element on the
[primitive binary field](color-ratio-multipliers.md). With an odd
winding the multiplier already has to be $1$ or $-1$ at 59.
With only even windings $H$ is binary. The common scale preserves
it and reordering can at most conjugate its coefficients. Thus a
comparison forces invariance of $H$ under dilation by $u$.

For $u\ne 1,-1$, this action is transitive on the 29 lags up to
sign, and $H$ is invariant under reversal. Its central coefficient
is 1. The only choices are the all-ones polynomial and the constant
polynomial 1. The first would vanish on the primitive part,
[already excluded](singular59-census.md). Thus any such multiplier
requires $H=1$.

## The two components

Write $K=\mathbb F_2[Z]/(1+\cdots+Z^{58})$.
A star on this field is reversal, equivalently $2^{29}$-th
power. Put
\[
 M=2^{29}+1=3\cdot59\cdot3033169,\quad
 b=(1+Z+Z^3)^{2^{29}-1},\quad
 L=M/3,\quad Q=M/59.
\]
The [checker](unit-spectrum59.py) verifies that $b$ generates
the norm-one group of order $M$ and $\rho=b^L$ has order three.

Take masks $A,B$ of the colors $1,\omega$. The third color
$\omega^2$ has mask $A+B$ in $K$. Thus the phase word has
primitive value $X=B+\omega A$. Its two evaluations at
$\rho,\rho^2$ are
\[
        X_+=B+\rho A,\qquad X_-=B+\rho^2 A .
\]
Since $\rho^*=\rho^2$, conjugate reversal of $X$ takes each
evaluation to its star. Therefore $H=1$ requires and suffices
for both components to be of norm one, with the principal
component already correct by composition. Write $X_+=U$ and
$X_-=UT$. We recover
\[
           A=U(1+T),\qquad B=U(\rho^2+\rho T).
\]

## Enumerating ratios and shifts

A color rotation multiplies $T$ by $\rho$. Exactly one rotation
makes $T^L=1$ because $3$ and $L$ are coprime. Write $T=b^{3i}$.
The index $i=0$ forces a zero first mask on the primitive part.
Dilating the sites by 2 and conjugating the colors together square
both components, so we use the smallest positive $i$ in each
doubling orbit modulo $L$. All 3,085,465 orbits have size 58,
since 2 has order 58 modulo each prime factor of $L$.

Take the even lifts of all three masks. A word requires these
weights to be $20,20,40$ in some order. The deficient mask is
represented by its complement. These weights also suffice because
the two weight-20 masks have XOR of weight 40 and hence are
disjoint. Multiplication by the odd lift of a norm-one $U$ preserves
the cyclic binary self-overlaps, thus also the weight modulo four
by the [half-lag sum](quartic-spectrum53.md#two-reductions).
Checking $A,B$ for weight divisible by four at $U=1$ retains
771,540 indices. No choice of the deficient label is imposed.

Translate uniquely so $U^Q=1$, since $59$ and $Q$ are coprime.
With $v=b^{59}$ write $U=v^{ci+j}$, where
$118c=-3\bmod Q$ and $c=5629356$. Plain reversal, leaving the
letters unchanged, takes the two components to
$(X_-^*,X_+^*)$. It preserves $T$ and sends $U$ to $(UT)^{-1}$.
Modulo shifts, $T$ equals $v^{-2ci}$ by the definition of $c$.
Thus reversal and a translation send $j$ to $-j\bmod Q$.
Reversal permutes the powers at opposite frequencies. It need not
preserve the directed counts at an individual frequency.
We scan $0\le j\le (Q-1)/2$, including the fixed index, a total of
4,549,754 trials per retained $i$.

## Coverage

| Eligible indices in order | Last $i$ | Trials | First even weight 20 or 40 | Balanced | Fixed by reversal up to shift | Peak at most 120 |
|---:|---:|---:|---:|---:|---:|---:|
| 771,540 | 29,826,161 | 3,510,317,201,160 | 102,103,786,360 | 194,631 | 0 | 0 |

The [receipt](unit-spectrum59.json.gz) records each balanced
$(i,j)$, block counts and SHA-256 digests, both for the raw stream
and for the subset with explicit balanced masks. The checker
reconstructs the masks in $K$ and verifies those latter digests.
For each word it directly counts the differences of the digits at
lags 1 through 29. It verifies the odd parities and uses the
[cosine formula](even-phase59.md#two-power-calculations) with
absolute error at most $1711/2^{36}$ in power. It may stop on a
frequency whose lower bound exceeds the smallest peak upper bound
already seen. The minimum over the full search lies between 129.3132896 and 129.3132898. The best upper bound came from $(i,j)=(580523,2262366)$ at frequency 43 with masks $A=162207200941057670$, $B=413945271523819576$.

## Verification

Both plan generators gave the same ordered list of 771,540 indices.
As a separate check of the stored blocks, the scalar and vector
searches reproduced the raw records at 68 indices byte for byte.
Use the zero-based positions $\lfloor j\cdot771539/63\rfloor$ for
$0\le j\le63$, positions $1,771071,771072$, and the position of
$i=580523$. This includes the transition into the final short block.

The [scanner](unit-spectrum59.cpp) builds the plan by marking
orbits while updating the powers successively. It also checks
minimality by direct doubling and fresh exponentiation. Selected
indices are checked with multiplication by XOR of rotations and an
unreduced sweep over $Q$ shifts of the exponent. The checker tests
that the masks paired by reversal are actual reflections and that
their directed counts interchange.

The first command verifies the stored hits. Reproducing coverage
also requires the scanner. The final command compares any raw blocks
already in the work directory against recomputation. For vector
execution add `-mavx512f -mavx512vpopcntdq -mvpclmulqdq -mavx512vbmi2` on a supporting CPU.

~~~sh
set -eu
python3 -IB unit-spectrum59.py --end 771540 --compare unit-spectrum59.json.gz
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpclmul -mpopcnt unit-spectrum59.cpp -o "$D/scan"
python3 -IB unit-spectrum59.py --binary "$D/scan" --controls
python3 -IB unit-spectrum59.py --binary "$D/scan" --end 771540 \
    --work "$D/work" --compare unit-spectrum59.json.gz
~~~
