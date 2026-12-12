# Distinct Fourier powers in a ternary Legendre pair

Let $X,Y$ be the two words of a pair at $p=53$ or $59$. Only
nonprincipal frequencies are counted here.

* **At 53 all 104 powers are distinct.** The 52 from either row are
  the roots of a polynomial in $\mathbb Z[T]$ irreducible modulo two.
  These two polynomials have odd discriminants and the exponent of
  two in their resultant is exactly 52.
* **At 59 the two rows have disjoint sets of powers.** If some
  winding is nonzero there are 116 distinct powers. If all vanish
  there are 58, each occurring twice at opposite frequencies.

In either case two distinct powers can satisfy a rational affine
relation only by adding to $2(p+1)$. These statements give necessary
conditions. Existence of a pair remains open.

## Conjugacy

Fix $\omega=\exp(2\pi i/3)$ and $\zeta=\exp(2\pi i/p)$, and write
\[
 C_X(s)=\sum_j X_{j+s}\overline{X_j},\qquad
 P_X(k)=\left|\sum_j X_j\zeta^{jk}\right|^2
       =\sum_s C_X(s)\zeta^{ks}.
\]
The [pair equations](README.md) give $P_Y(k)=2(p+1)-P_X(k)$ for
$k\ne0$. The maps fixing $\omega$ and taking $\zeta$ to $\zeta^u$
for nonzero $u$ permute the powers in each row transitively. Thus
\[
             F_X(T)=\prod_{k=1}^{p-1}(T-P_X(k))
\]
has algebraic integer coefficients in $\mathbb Q(\omega)$, real
and hence in $\mathbb Z$. The same holds for $F_Y$.
If $P_X(uk)=P_X(k)$ even once, this equality holds for all
frequencies by conjugacy, including the trivial equality at zero.
Fourier inversion gives $C_X(us)=C_X(s)$ for every lag.

## Degree 52 in characteristic two

Take $p=53$. Reduce $\zeta$ to $Z$ in
$K=\mathbb F_2[Z]/(1+\cdots+Z^{52})$ and $\omega$ to a root
$\rho$ of $T^2+T+1$ in $K$. This defines a reduction on
$\mathbb Z[\omega,\zeta]$ since the conductors are coprime.
Write $H$ for the autocorrelation polynomial modulo two with the
coefficient letter still formal, and $h=H(Z,\rho)$ for the reduction
of $P_X(1)$. Star on $K$ is the $2^{26}$-power map. It reverses $Z$
and fixes $\rho$. Since reversal of the autocorrelation conjugates
its coefficients,
\[
      h^*=H(Z,\rho^2),\qquad
      h+h^*=D(Z),
\]
where $D$ is the binary winding mask. The second equality follows
by summing the two evaluations of the directed counts, since their
difference is three times the [signed winding](skew-lags.md#the-parity-and-spectral-restrictions).
The mask has even augmentation and some winding is
[odd](even-windings53.md). Thus $D(Z)\ne0$.

The degree of $h$ divides 52 and cannot divide 26. The only
alternative to degree 52 is degree four. Suppose it has degree four.
Then $h^*=h^4$ and $D(Z)^4=D(Z)$. The mask itself is fixed by
dilation by 4, by its primitive and principal values. The nonzero
sites form two orbits of 26 lags each, each closed under negation.
A single orbit would give 13 odd windings up to sign, contradicting
[even parity](skew-lags.md#the-parity-and-spectral-restrictions).
So all windings are odd. Also
\[
                      h^5=hh^*=(h^*)^5.
\]
The two evaluations of $H^5$ coincide. Its nonbinary part vanishes
on the primitive factor, and also at the principal factor where
$H(1)=1$. The [all-odd quartic exclusion](quartic-spectrum53.md)
now gives a contradiction.

Squaring $H(Z^k,\rho)$ gives $H(Z^{2k},\rho^2)=H(Z^{-2k},\rho)$.
The residue $-2$ generates the units modulo 53, since it is
$2^{27}$ and $\gcd(27,52)=1$. The reductions of the 52 powers
are therefore exactly the distinct Frobenius conjugates of $h$.
This proves irreducibility of $F_X$ modulo two. The reductions
of $F_X,F_Y$ coincide by complementarity and are separable.
Thus both discriminants are odd.

For different frequencies the difference $P_X(k)-P_Y(l)$ has
nonzero reduction. At the same frequency the difference is
$2(P_X(k)-54)$, whose half has nonzero reduction as well. Thus
all 104 values are distinct. In the product of all $52^2$
cross-row differences, divide each diagonal term by two. The
result is a rational integer because it is a rational algebraic
integer. Its reduction is nonzero, proving the resultant assertion.

## The two cases at 59

The agreement counts $M(s)$ determine the real parts by
$2\operatorname{Re} C_X(s)=3M(s)-59$. Any multiplier other than
$1,-1$ is transitive on lags up to sign, since that group has
prime order 29. A repetition within a row at such a multiplier
would force $M$ constant on nonzero lags. The average is 19 from
the composition, and [peak 19 is impossible](affine59-search.md).
Repetition at multiplier $-1$ occurs exactly for an entirely real
autocorrelation, equivalently zero winding throughout.

For a cross-row equality, conjugacy and inversion give
$C_X(us)=C_Y(s)$ at a suitable multiplier $u$. Hence
$M(us)-19=-(M(s)-19)$ for nonzero $s$. But $u^{29}=\pm1$,
so iterating gives the same impossible constant agreement.
This argument works even if all windings are zero.

With all windings even, [the power polynomials at 59](power-valuations59.md) both
reduce to the square of one irreducible polynomial of degree 29. Two
lag minima determine the powers of two in their discriminants and
resultant.

At 59 the [rational rank calculation](power-relations59.md) also classifies all linear relations among the powers. With any odd winding, any 57 of the 58 powers of one word are independent.

## Rational affine relations

Every power in either row has mean over its conjugates equal to
$p+1$ by Parseval and the principal power 1. Thus a rational
affine relation between two powers is a proportionality after
subtracting $p+1$. Each centered value is nonzero by the degree
bounds. Up to sign the two centered values are conjugate, so the
rational ratio has finite multiplicative order. It must be $1$ or
$-1$. The only option for distinct values is the latter.

## Checks

Run `python3 -IB power-conjugates.py`. The [script](power-conjugates.py) tests all 16
quartic residues against winding parity. It also uses single words
as controls, computing the exact power polynomial by cyclic
convolution and Newton identities and checking its reduction by
direct evaluation. In particular the
[balanced quartic example](color-ratio-multipliers.md#a-balanced-example-for-the-reduced-equations)
has 52 distinct powers over the complex numbers but only four
distinct reductions. This is why the spectral exclusion matters for
the modular statement.
