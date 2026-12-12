# Seven extra agreements or seven switches

At 53, after aligning a [shared color](one-color-match.md) and naming
it 1, there must be **at least eight additional agreements and at
least eight switches**. When the shared color has size 18, the
switch count is odd, so there are at least nine switches and at
most 26 additional agreements. This uses the [agreement congruence](shared-color-sum.md#consequences)
and the [six-site exclusions](common-color-six.md).

At 59 **at least eight other positions agree and at least eight switch**. With a shared majority their sum is 39, so the odd block has at least nine sites.

## Normalization

Let $p=3h-1$, let $E$ mark the shared color, and let $C,S$ mark
the other agreements and the switches. The signs for the letters
$\omega,\omega^2$ outside $E$ have the form $W+\delta,W-\delta$,
where $W$ is signed on $C$ and $\delta$ on $S$.

Suppose $B=C$ or $B=S$ has size seven. A deficient shared color
would make both sizes even. Thus $|E|=h$ and the remaining block
$L$ has size $2h-8$. The sign sums on $B,L$ are $\pm1,0$ by
the two row compositions. Exchange of the rows and simultaneous
conjugation allow independent sign changes on the blocks. Write the
signed masks as $Y=B-2N$ and $V=L-2Q$. Take $|N|=3$ and choose
the first site of $L$ positive, with $|Q|=h-4$.

For every support the [enumerator](common-color-odd.cpp) solves
$E^*B=EB^*$ modulo two directly on the bits of $E$, with even
weight and zeros on $B$. Traverse the kernel in Gray order and
require weight $h$. The [checker](common-color-odd.py) independently
calculates the dimensions by eliminating the seven zeros in the
[quotient parametrization](common-color-five.md#both-five-site-cases-in-one-traversal).
It normalizes every ordered pair of points of a support to 0 and 1
and sums the affine orbit sizes to recover $\binom p7$.
[Reflected supports](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
are impossible. Every remaining support has trivial stabilizer.

| Period | Classes | Reflected | Searched | Shared size | Binary masks | Of required weight |
|---:|---:|---:|---:|---:|---:|---:|
| [53](common-color-seven-53.json.gz) | 55,980 | 100 | 55,880 | 18 | 58,625,884,160 | 4,697,641,496 |
| [59](common-color-seven-59.json.gz) | 99,756 | 126 | 99,630 | 20 | 836,033,839,104 | 46,787,030,782 |

## The two sign tests

Use $K(A)=E^*A-EA^*$. The [five-site equations](common-color-five.md#distinguishing-the-two-cases)
apply with 35 choices of $N$. First require
\[
 K(N)=K(B)/2+[B=S]E^*L \pmod 2.
\]
The numerator is even by construction. The two low bits of $B^*E$
at all lags suffice to recover $K(B)/2$ modulo two. Each left side
is the sum of three single-site masks. When $B=C$, also require
$K(Y)=0$ over the integers.

Solve for $Q$ with the chosen first sign and weight parity. At
nonzero lags the real equation gives
\[
 QL^*+LQ^*=
 \big(3EE^*+YY^*+LL^*-(h-1)J\big)/2\pmod2 .
\]
Here $J$ is the all-ones list. For $B=S$ impose $K(Q)=K(L)/2$
modulo two as well. Reject odd numerators. From every solution of
the required weight reconstruct both rows and test their ordered
difference counts at every nonzero lag against $(2h-2,2h,2h)$.
An exact pair triggers a second integer equation check and a stop
for review.

| Period | Shared size | Block | Sign parity | Exact skew if known | Consistent | Assignments | Balanced | Pairs |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 53 | 18 | $C$ | 83,341 | 77,354 | 0 | 0 | 0 | 0 |
| 53 | 18 | $S$ | 4,823 | 4,823 | 2,110 | 9,616 | 2,908 | 0 |
| 59 | 20 | $C$ | 175,719 | 165,566 | 130,557 | 1,226,232 | 348,756 | 0 |
| 59 | 20 | $S$ | 6,097 | 6,097 | 2,806 | 24,008 | 6,821 | 0 |

At 53 the lack of consistent systems for $C$ independently checks
the prediction that the number of extra agreements must be even.

## Reproduction and controls

Each compressed receipt contains one row per unreflected support,
starting with its mask, kernel dimension, kernel size and count at
weight $h$. The next two groups of seven fields follow the second
table for $C$ and $S$, with an extra integer check counter after
each pair count. The first loop checks the class list, dimensions,
counters, source hashes and digest of the reconstructed records.
The second reruns the search in restartable batches of 32 supports.
The hardware flags are optional.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB common-color-odd.py "$p" --compare "common-color-seven-$p.json.gz"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpclmul -mpopcnt common-color-odd.cpp -o "$D/odd"
for p in 53 59
do
    python3 -IB common-color-odd.py "$p" --work "$D/work" --binary "$D/odd" \
        --controls --compare "common-color-seven-$p.json.gz"
done
~~~

At 11 the controls compare all four classes including reflected
supports with direct choices of $E$ and both sign lists. They recover
two normalized solutions for $B=S$ with $C$ empty, a possibility
at that small period. At 29 they check supports 191 and 319 by
quotient generators and direct signs. The controls also replay
every [five-site record](common-color-five.md) at each selected
period and compare every counter under the two parametrizations.
