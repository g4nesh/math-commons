# The all-odd quartic exception at 53 fails the power bound

Consider a ternary word with counts $17,18,18$ at period 53.
Suppose all 26 windings up to sign are odd and the fifth cyclic
convolution power of its autocorrelation is binary modulo two.
**No such word occurs in a Legendre pair.** The smallest possible
maximum power at a nonprincipal frequency is between 112.674250127 and 112.674250130.
The pair equations require every such power to be at most 108.

Consequently, for two words in a pair, a comparison of all three
binary color masks by dilation, reordering and a common norm-one
scale on the primitive field **requires multiplier $1$ or $-1$**.
Indeed [the multiplier argument](color-ratio-multipliers.md#norm-one-scale)
would put each word in the family above for any other multiplier.
The argument leaves open comparisons with other scales.
The same exclusion forces [all 104 nonprincipal Fourier powers](power-conjugates.md)
of a pair to be distinct.

## Parametrizing all the words

Use the [field conventions](color-ratio-multipliers.md#a-common-field-element)
of the multiplier argument. Here $K$ has order $2^{52}$, star is
reversal, $F$ is the fixed field of order $2^{26}$ and $J$ is the
all-ones mask. Rotate the colors to make $1$ deficient. Write
$A,B$ for the masks of $1,\omega$, and use the same letters for their
images in $K$. All entries of the winding mask outside 0 are 1,
so its primitive value is $D=1$. The common form of the autocorrelation
modulo two on the primitive part and its quartic condition are
\[
                 H=R+\omega,\qquad R^4+R=1.
\]
All four roots are in one orbit under squaring. Dilation of sites by
2 squares $R$, preserving the peak. Thus we can choose
$R=1115565495788559$ in the degree-below-52 representation with bit
$i$ denoting $Z^i$. Put $\rho=R^2+R$. Then $\rho^2=\rho+1$ and
$\rho\in F$, whereas $R^*=R+1$.

Evaluating $X=B+\omega A$ at $\rho,\rho^2$ gives
$X_+=B+\rho A,\ X_-=B+\rho^2A$. Since
$X_+ X_-^*=R+\rho\ne0$, take
\[
 a=\sqrt{X_+ X_+^*}\in F^\times,\quad U=X_+/a,\quad
 b=(R+\rho^2)/a .
\]
Then $UU^*=1$ and $X_-=bU$. Conversely these choices of $a,U$
give all solutions on the primitive part, with
\[
             A=(a+b)U,\qquad B=(\rho^2 a+\rho b)U.
\]
Lift the masks to binary cyclic polynomials with odd weight for $A$
and even weight for $B$. Each has precisely one such lift because
the two lifts differ by $J$. They give a word exactly when the
weights are 17 and 18 and the masks are disjoint.

## Two reductions

Write $a=\rho^2 g^i$ where $g=Z+Z^{-1}$ has order
$L=2^{26}-1=3\cdot2731\cdot8191$. A dilation by 4 and conjugation
of the colors together fix $R$, preserve the deficiency and send
$X_+$ to $X_-^4$. Since $bb^*=\rho^2/a^2$, the new $a$ is
$(\rho/a)^4=\rho/a^4$. Thus $i$ goes to $-4i$ modulo $L$.
This permutation has 2,581,112 orbits. There is one fixed point
and one orbit of size two. All others have size 26, since the
thirteenth power acts as negation and $\gcd(16-1,L)=3$.

For each smallest $i$, form the lifted masks first with $U=1$.
Multiplication by an odd norm-one lift preserves weight modulo four.
Indeed it preserves augmentation and all autocorrelation parities
in the cyclic ring. Summing the latter over the 26 undirected
nonzero lags gives the parity of $\binom{w}{2}$ for weight $w$.
The two parities determine $w$ modulo four. Requiring residues
$1,2$ for $A,B$ retains 645,256 indices. This screen works also
in the two short orbits.

The norm-one group has order $2^{26}+1=53Q$ with
$Q=1{,}266{,}205=5\cdot157\cdot1613$. Translation multiplies $U$
by a power of $Z$, so exactly one translate has $U^Q=1$.
Use
\[
 U=V^j,\quad 0\le j<Q,\qquad
 V=(1+Z+Z^3)^{(2^{52}-1)/Q}.
\]
The [checker](quartic-spectrum53.py) verifies the orders of $g,V$
by testing every prime divisor and independently recovers normalized
indices for 14 balanced controls by discrete logarithms. They include
the two words underlying the [multiplier-16 example](color-ratio-multipliers.md#a-balanced-example-for-the-reduced-equations).

## Coverage and power certificate

| Indices | Powers of $V$ tested | Weight 17 for $A$ | Balanced disjoint | Peak at most 108 |
|---:|---:|---:|---:|---:|
| 645,256 | 817,026,373,480 | 11,722,704,072 | 94,049 | 0 |

These count parameter choices after the reductions. The [receipt](quartic-spectrum53.json.gz)
records each balanced row, the ranges and SHA-256 digests of the
scanner output, and the weight counters. Each block starts with
its offset in the sorted list of eligible indices. The
[scanner](quartic-spectrum53.cpp) generates that list both by orbit
marking with successive multiplication and by checking minimality
with fresh exponentiation. It uses binary cyclic multiplication
in tiles of 1,024 powers of $V$. Controls compare against sequential
multiplication by XOR of rotations, including the final partial tile.

The checker reconstructs both masks of every balanced hit in $K$.
For a word with digits $c_j$ it sums the roots of order 159 at
indices $3jk+53c_j$ for each frequency $k=1,\ldots,52$. Real and
imaginary parts are [rounded with rational bounds](even-windings53.py)
on the grid of step $2^{-40}$. For squared grid norm $m$ the true
amplitude in grid units is between $\lfloor\sqrt m\rfloor-38$ and
$\lfloor\sqrt m\rfloor+39$, since $53/\sqrt2<38$. A frequency whose
lower bound exceeds the best upper bound so far certifies the
rejection of that word immediately. The smallest upper bound came
from $(i,j)=(5790873,297716)$ at frequency 20, with masks
$A=633516455870466$, $B=3682883530143881$. The minimum over words is bounded using the
smallest lower and smallest upper endpoints, without requiring
uniqueness of the minimizer.

## Replay

The first command checks the stored hits and spectral bounds.
Reproducing the exhaustive count requires running the scanner.
Use an empty directory for a new run. The final command also checks
any existing raw blocks against recomputation. Add `-mavx512f -mavx512vpopcntdq -mvpclmulqdq -mavx512vbmi2`
on CPUs with the corresponding instruction sets.

~~~sh
set -eu
python3 -IB quartic-spectrum53.py --compare quartic-spectrum53.json.gz
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt -mpclmul quartic-spectrum53.cpp -o "$D/scan"
python3 -IB quartic-spectrum53.py --binary "$D/scan" --controls
python3 -IB quartic-spectrum53.py --binary "$D/scan" --work "$D/work" \
    --compare quartic-spectrum53.json.gz
~~~
