# Comparing binary color ratios across the two words

Let $p=53$ or $59$. Choose two distinct colors of a word in a
ternary Legendre pair and call their masks $A,B$. The
[ratio](color-ratio53.md) is $z=B/A$ in the binary primitive field
$K=\mathbb F_2[Z]/(1+Z+\cdots+Z^{p-1})$. A comparison at
multiplier $u$ asks whether dilating the sites of the first word
by $u$ gives the second word's ratio, with any choice of colors in
each word. Equivalently, the triples of primitive mask values agree
after dilation, reordering and multiplication of the whole triple
by a nonzero element of $K$. Translations cancel from the ratios.

Assume some winding is odd. This is automatic at 53, and at 59 it
holds in particular with a [shared color](common-color-parity.md).
Then the following restrictions apply.

* **At 59 only $1,-1$ are possible multipliers.**
* At 53 the same restriction holds unless the fifth convolution
  power of the common autocorrelation modulo two is binary.
  In that case only squares are possible. If a multiplier other
  than $1,-1$ works, it is unique and none of the nine cross-row
  color comparisons has equal primitive norms.
* **At 53 only $1,-1$ are possible if the common scale has norm
  one.** The [all-odd spectral exclusion](quartic-spectrum53.md)
  rules out the remaining case.

The scale restriction in the third statement holds, for example,
when the transformation on the masks is a binary unitary cyclic
convolution. A comparison of ratios alone permits arbitrary nonzero
scale.

**At 59 the restriction to $1,-1$ for norm-one scales holds for
every pair.** If all windings are even, any other multiplier
would require [identity autocorrelation modulo two](unit-spectrum59.md#why-this-case-matters),
excluded by the full enumeration there.

## A common field element

Put $n=(p-1)/2$. Reversal on $K$ acts by $x^*=x^{2^n}$.
Name the colors $1,\omega,\omega^2$ in that order, with $\omega$
a formal generator of the four-element field. In the algebra
$K[\omega]/(\omega^2+\omega+1)$ the three masks are $A,B,A+B$.
The phase word becomes $X=\omega A+B$. Write $H$ for its
autocorrelation with reversal and conjugation of coefficients.
By the pair identity this is the same for both words in
characteristic two. Expanding gives
\[
 D=A^*B+AB^*,\qquad H=AA^*+BB^*+A^*B+\omega D
                    =D(R+\omega),\qquad
 R=\frac{1+zz^*+z}{z+z^*}.
\]
Here $D$ is the binary winding list and is nonzero on the primitive
part by the odd-winding assumption. In particular both $D$ and
$R$ are common to the two words, and $R+R^*=1$.

An even relabeling rotates phases and leaves $R$ unchanged.
An odd relabeling conjugates phases up to rotation and sends $R$
to $R+1=R^*$. A common nonzero scale on the three masks multiplies
$H$ and $D$ by its norm and leaves $R$ unchanged. Because 2 is
primitive, every multiplier is $u=2^j$. It acts by $2^j$-th
power on $K$, so a comparison requires
\[
              R^{2^j}=R\quad\hbox{or}\quad R^{2^j}=R^* .
\]
If $R$ has full binary degree $2n$, these equations force
$j=0$ or $n$ modulo $2n$.

## The possible exception

The degree of $R$ divides $2n$ and cannot divide $n$.
At 59 its only proper possibility is two. In that case $R$ is a
nontrivial cube root of unity. Evaluating $\omega$ at $R$ makes
$H$ zero at a primitive component, impossible since both words are
[units there](singular59-census.md).

At 53 the only proper possibility is degree four, in which case
$R^4=R^*=R+1$. This is exactly the condition that $H^5$ be binary.
Indeed its $\omega$ coefficient on the primitive part is
$D^5(R^4+R+1)$, and the principal component is 1.
The permitted exponents are then $j=0,2$ modulo four, giving
the squares. Even relabelings require $j=0$ modulo four, and odd
ones require $j=2$ modulo four.

## Why an exceptional match is unique

Write $r_A=AA^*/D$ and similarly for $B,L$ with $L=A+B$.
The three normalized norms sum to 1. Their second elementary
symmetric function is also common, since
\[
          v=r_A r_B+r_A r_L+r_B r_L=R^2+R .
\]
For instance $x=A^*B/D$ has $x+x^*=1$ and $xx^*=r_A r_B$,
and $R=r_A+r_B+x$. In the exceptional case $v$ is in the
four-element field. If two norms repeat, say $r_A=r_B$, then
$r_L=1$ and $v=r_A^2$. This puts both $r_A,r_B$ in the four-element
field. That contradicts the [generation result](color-ratio53.md#consequences-for-multiplier-tests)
for two normalized norms. Thus the norms are distinct in each word.

Two matching multipliers would give a self-comparison by their
quotient. For full-degree ratios, a nonidentity self-comparison
requires [a transposition of equal norms](color-ratio53.md#consequences-for-multiplier-tests).
This proves uniqueness in the exceptional case.

If one cross-row norm matches without dilation, then all three
match as a multiset. Indeed the other two are determined by their
sum and product using $v$. After ordering the masks to match, the
ratios in the two rows both solve
\[
                      r_A Z^2+Z+r_B=0.
\]
Its two roots are $z,z^*$. Thus either 1 or $-1$ already gives a
comparison. Conversely either of those comparisons gives the
same three norms since $D$ is common and reversal-fixed. This
also connects the test to the [two-valued quotient criterion](color-quotient.md).

## Norm-one scale

If the scale has norm one, then $D$ must be invariant under the
dilation. The winding list has augmentation zero, so this holds
in the full binary ring. At 53 a square multiplier other than
$1,-1$ generates a subgroup containing the 13 fourth powers.
Reversal preserves $D$ as well. Its nonzero support must therefore
be a union of the two quadratic cosets, since $-1$ is a square
outside the fourth powers. A single coset would give 13 odd
windings up to sign, contrary to [even parity of that number](skew-lags.md).
At least one winding is odd. This leaves all 52 directed nonzero
lags, or $D=1$ on the primitive part.

In this case each nonzero lag has exactly one odd directed count
among the two unequal transitions and the agreement count is even.
The parity pattern of the transitions is constant on fourth-power
cosets. Indeed $H$ is fixed by these dilations on the primitive
part and at 1, and the two possible nonprincipal coefficients are
$\omega,\omega^2$. Opposite lags interchange them. This is precisely the all-odd case
with $H^5$ binary. The [single-word search](quartic-spectrum53.md)
excludes it at the Fourier ceiling, completing the norm-one claim.

## A balanced example for the reduced equations

The exception occurs even for balanced words in distinct affine
orbits under the reduced equations. The following two words at 53
are **not a Legendre pair**. Bit $i$ records site $i$ and the
remaining sites carry $\omega^2$.

| Word | Mask for 1 | Mask for $\omega$ |
|---|---:|---:|
| $X$ | 164928229633248 | 5673815014216454 |
| $Y$ | 1022279576474464 | 6828130085372049 |

They have equal autocorrelations modulo two at every shift. Each
has all winding parities odd and $R=1115565495788559$ in the
degree-below-52 representative of $K$. They have disjoint sets
of primitive color norms. Nevertheless the multiplier **16** carries
the first ratio to the second. In the full cyclic binary ring,
dilating all masks of $X$ by 16 and convolving with the weight-29
mask $7184882142485618$ gives the masks of $Y$. This mask times
its reverse is 1. The agreement and two directed transition totals
at shift 1 are $(44,34,28)$, while the physical equations require
$(34,36,36)$.

One way to find such examples is to fix $R$ with $R^4+R=1$
and normalize $D=1$. Choose a root $\rho$ of $T^2+T+1$ inside
$K$, put $\lambda=(R+\rho)/(R+\rho^2)$ and choose any nonzero
reversal-fixed $f$. Set
\[
 t=(1+\lambda)f,\quad z=\frac{\rho+\rho^2t}{1+t},\quad
 A=(z+z^*)^{-1/2},\quad B=Az .
\]
Here $t/t^*=\lambda$ and $t=(z+\rho)/(z+\rho^2)$, so
$(1+zz^*+z)/(z+z^*)=R$ by substitution. Vary the common norm-one
scale on $A,B$ and use their odd and even binary lifts respectively.
Check disjointness and composition. Two solutions for the same
$z$ allow dilating one by 16, which fixes $R$ and $D$.

Run the [checker](color-ratio-multipliers.py) with
`python3 -IB color-ratio-multipliers.py`. It checks these two
words directly, including all relative affine images of the deficient
color, all multipliers and the integer lag failure. It also checks
the field identities and relabelings on algebraic examples at
both periods.
