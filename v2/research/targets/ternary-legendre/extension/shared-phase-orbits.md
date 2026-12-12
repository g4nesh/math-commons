# Affine orbits forced by a shared color

At either target period, align an entire color by translation and
rotate the two alphabets separately to name it 1. A reflection can
first be converted to a translation by conjugate reversal of the
second row, which preserves its autocorrelations. Write $E$ for the
shared color, $C$ for the additional agreements and $S$ for the
switches. **These three blocks and their three complements must lie
in six different affine orbits, each of size $p(p-1)$.** In
particular the conclusion also separates blocks of equal size.

## The quotient after conjugate reversal

Put $n=(p-1)/2$ and $J=1+Z+\cdots+Z^{p-1}$. In the field
$K=\mathbb F_2[Z]/(J)$, reversal is $x^*=x^{2^n}$ since 2 is
primitive modulo $p$. The phase of a nonempty proper mask $A$ will
mean $A^*/A$, the inverse of the convention in the
[common phase calculation](common-color-phase.md#the-three-blocks-have-the-same-binary-phase).
That calculation gives three nonempty blocks of the same phase $P$.
Taking complements preserves the phase because $J=0$ in $K$.

Write $F,G$ for the positions of $\omega$ in the two aligned rows.
In the algebra $K[\omega]/(1+\omega+\omega^2)$ we have
$X=\omega E+F$, $Y=\omega E+G$ and $G=F+S$. The
[winding parity identity](common-color-parity.md#the-identity) gives
$E^*F+EF^*=EC^*$, hence $PF=F^*+C^*$. Using $S=E+C$ gives
\[
 Y^\dagger=\omega^2 E^*+G^*
           =\omega E^*+F^*+C^*=PX .
\]
This holds on both primitive factors. The physical pair $X,Y^\dagger$
has a reflected color match between the sets $E$ and $E^*$.

## Small orders modulo shifts

The norm-one group containing $P$ is cyclic of order $2^n+1$. Let
$d$ be the order of $P$ modulo the subgroup of shifts $\langle Z\rangle$.

* At 53, $X(1)=Y^\dagger(1)$ in characteristic two. Each principal
  value is the deficient letter. Either the shared color is deficient
  in both rows, or the two aligned rows have [different nonshared
  deficits](shared-color-sum.md), interchanged by conjugation.
  The unique odd binary lift $U$ of $P$ thus satisfies
  $Y^\dagger=UX$ and $UU^*=1$ in the full cyclic ring. If $d$ divides
  five, $U^5$ is a shift by the principal and primitive evaluations.
  A shift for $U$ itself would reflect $E$ onto itself, already
  impossible. Otherwise the [quartic classification](binary-unitary-53-quartic.md#classification-when-the-fifth-power-is-a-monomial)
  gives weight 13, which [excludes the reflected match](mirror-colors.md#period-53)
  between corresponding colors.
* At 59, if $d$ divides three then $P=Z^t V$ with $V^3=1$,
  since cubing permutes the shifts. At a primitive factor $V$ is some
  $\lambda\in\mathbb F_4^\times$. Thus $Y^\dagger-\lambda Z^t X$
  vanishes on that factor. [Such an alignment excludes every
  reflected color match](aligned59.md), again a contradiction.

Now $2^{26}+1=5\cdot53\cdot157\cdot1613$ and
$2^{29}+1=3\cdot59\cdot3033169$. So at 53 the order $d$ has
a factor 157 or 1613, and at 59 it has a factor 3,033,169. In
each case 2 has order $p-1$ modulo that factor. The [period-53 search](shared-phase53.md)
excludes orders 157 and 785 as well. This removes a further 15 phase
orbits or 41,340 phases. The [order-1613 search](shared-phase1613.md)
removes 31 more orbits or $53\cdot1612=85436$ phases. Thus at
period 53 the order must be $5\cdot1613$, $157\cdot1613$ or
$785\cdot1613$.

## Affine action and counts

Every multiplier is $2^j$ modulo $p$. Sending $A$ to
$Z^t A(Z^{2^j})$ changes its phase to $Z^{-2t}P^{2^j}$.
Equality of phases implies $2^j=1$ modulo $d$, hence the multiplier
is 1. Then $2t=0$ modulo $p$. Only the identity maps any such mask
to a mask of the same phase. Disjointness and nonemptiness of the
three blocks make the six masks distinct, proving the claim.

For each norm-one phase, the nonzero elements of $K$ of that phase
form a coset of the multiplicative group of the fixed field. Indeed
$x\mapsto x^{2^n-1}$ has image of order $2^n+1$ and kernel of
order $2^n-1$. Each nonzero element has two complementary binary
lifts. Removing all the excluded orders above gives the following figures. The last column takes the union of all affine
images from one remaining phase.

| Period | Phases left | Phase orbits | Masks per phase | Distinct images |
|---:|---:|---:|---:|---:|
| 53 | 66,981,824 | 24,304 | 134,217,726 | 369,904,052,856 |
| 59 | 536,870,736 | 156,888 | 1,073,741,822 | 3,674,344,514,884 |

For the surviving orders these counts impose no composition or lag
tests. Existence of a pair remains open.

## Checks

Run `python3 -IB shared-phase-orbits.py` to check factorizations,
orders, counts and the quotient identity on the [four relaxed
examples](shared-color-sum.md#checking-the-hypotheses-separately).
As an independent control of the affine count, the script also
takes the order-27 phase $(1+Z+Z^3)^{(2^{18}-1)/27}$ at period
19. It scans all 524,286 nonempty proper masks and checks that the
1,022 of this phase give 349,524 different affine images. This is
a binary control only.
