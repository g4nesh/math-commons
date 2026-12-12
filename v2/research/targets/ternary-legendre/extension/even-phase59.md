# Even windings at 59 force a large binary phase order

Suppose every winding of one word in a period-59 ternary Legendre
pair is even. The windings of the other word are opposite, so this
covers both, including the case of real autocorrelation.

* Within each word the three binary masks have a common phase whose
  order modulo shifts is **divisible by 3,033,169**.
* All six color masks have trivial affine stabilizers. Across the two
  words there is **at most one affine match**, including the choice of
  multiplier and shift. Any match must use a multiplier other than
  $1,-1$. Thus the six masks occupy at least five affine orbits of
  size 3,422.

The existence of a pair with all windings even remains open.

## Reduction to one cube root

Let $K=\mathbb F_2[Z]/(1+Z+\cdots+Z^{58})$ with $A^*=A^{2^{29}}$
reversing indices. Write $P(A)=A^*/A$ for the phase of a color mask.
The [winding equation](color-ratio53.md) for two masks $A,B$ gives
$A^*B+AB^*=0$ in $K$ exactly when their windings are all even.
Hence $P(A)=P(B)=P(A+B)$, and $A+B$ is the third mask on the
primitive part. The phase has norm one. The norm-one group has order
\[
          2^{29}+1=59\cdot 3\cdot 3033169 .
\]
Write $d$ for the phase order modulo $\langle Z\rangle$. A translation
of the word by $t$ multiplies its phase by $Z^{-2t}$.

If $d=1$ a translation makes the phase 1. All three masks would be
fixed by reversal, since reversal also preserves their principal
bits. Such a [reflected word](replay59.md) is impossible in a pair.
If $d=3$, exactly one translation makes the phase a cube root of
unity, since $6$ is invertible modulo 59. Dilation by 2 squares the
phase and interchanges the two nonidentity cube roots. We can take
\[
       \rho=\sum_{j\ {\rm nonsquare},\ j\ne0} Z^j,
       \qquad \rho^2=\rho^*=1+\rho\quad\text{in }K .
\]
Its mask as written has odd weight 29. The calculation below
excludes phase $\rho$, leaving the prime factor 3,033,169 in $d$.

## Enumerating every partition at phase $\rho$

Name the deficient color 1 and use $A,B$ for the masks of $1,\omega$,
of weights 19 and 20. The equation $M^*=\rho M$ on $K$ holds in the
full binary ring as well since both sides have the same augmentation.
Its even solutions are exactly
\[
            M=\rho\sum_{i=0}^{28} t_i
                    \big(Z^{4^i}+Z^{-4^i}\big),\qquad t_i\in\{0,1\}.
\]
Indeed the sum ranges once over all even symmetric masks.
Multiplication by $\rho$ takes them to solutions. Conversely
$\rho(M+M^*)=M$ for an even solution, first in $K$ and then in the
full ring. The odd solutions are the complements.

The [first program](even-phase59.cpp) runs through the $2^{29}$
vectors in Gray order and takes complements for $A$. Dilation by 4
rotates the vector, so keep the smallest rotation with weight 19 for
$A$. Each orbit here has size 29. A nontrivial stabilizer would force
the 19-set to be a union of orbits of sizes 1 and 29 on the sites.
When computing $B$, require zeros on $A$ and at the first site
outside $A$, using the exchange of the two majority colors. Gaussian
elimination on the even basis gives every such $B$, and we test
weight 20. The remaining mask automatically has the same phase.

The [second program](even-phase59-check.cpp) solves the 59 coefficient
equations and the parity equation on the sites directly. It splits
the even solution basis in two to list the complements for $A$.
It computes the rotation code from $A+A^*$ and solves the equations
again on the available sites for $B$.

| Quantity | Count |
|---|---:|
| Deficient masks before dilations | 1,677,592 |
| Rotation representatives | 57,848 |
| Dimension 10 for the second mask | 57,833 |
| Dimension 11 for the second mask | 15 |
| Assignments in the kernels | 59,251,712 |
| Balanced words | 29,687,952 |
| Retained at the auxiliary ceiling 132 | 97 |
| At or below the required ceiling 120 | 0 |

## Two power calculations

Use $S=2^{36}$. Both programs first allow a larger bound 132 to
compare a nonempty set of survivors. The first forms the complex
transform from $A,B$, omitting the constant $\omega^2$ contribution
at nonzero frequencies. For each of 39 active sites it subtracts two
roots of order 177, rounding each coordinate to the nearest grid point
in units $1/S$. The total vector error is below 78 grid units.
Hence power at most 132 requires squared grid norm at most
$132S^2+2\cdot78\cdot12S+78^2$.

The other calculation counts each digit difference $d$ at lags
$s=1,\ldots,29$. With counts $n_{s,d}$ the power at frequency $k$ is
\[
      59+\sum_{s,d} n_{s,d}\,2\cos(2\pi(3ks+59d)/177).
\]
The [cosine grid](one-split-spectrum.py) bounds the error in each
scaled double cosine by 1, giving error at most $29\cdot59=1711$.

The programs agree on the dimension counts, a sum of mask products
modulo $2^{64}$, the counts by first rejecting frequency and the exact
97 remaining pairs of masks. The [checker](even-phase59.py) recomputes
the powers of those words from literal digit differences. The smallest
peak lies between **121.0302315 and 121.0302316**, at frequency 4 for
$A=72099238384854567$, $B=458481045982445952$. The next smallest
exceeds 121.48. The [receipt](even-phase59.json) includes both masks
of every survivor at 132.

## Affine matches

An affine map with multiplier $2^j$ and shift $t$ sends phase $P$
to $Z^{-2t}P^{2^j}$. If it preserves the phase then $2^j=1$ modulo
$d$. Since 2 has order 58 modulo 3,033,169, the multiplier is 1,
and then $t=0$. Thus each mask has trivial stabilizer, and no two
distinct masks within a word are affinely equivalent.

Two affine maps matching any colors across the rows would take the
same phase to the same phase, hence be identical. If the same map
matches two colors it matches their complementary third color, giving
[affine copies](affine59-search.md). This proves uniqueness. The
[shared-color parity identity](common-color-parity.md) already
excludes translations and reflections.

## Replay

The first command checks the retained words. The rest repeat both
enumerations and compare with the receipt.

~~~sh
set -eu
python3 -IB even-phase59.py --compare even-phase59.json
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt even-phase59.cpp -o "$D/scan"
c++ -std=c++17 -O3 -mpopcnt even-phase59-check.cpp -o "$D/direct"
python3 -IB even-phase59.py --scan "$D/scan" --direct "$D/direct" \
    --compare even-phase59.json
~~~
