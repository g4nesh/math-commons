# Binary consistency for 19 changes and equal deficits at period 59

The two [projective seeds](primitive-zero-extended19.md) give 40
asymmetric classes after deleting a zero. Sort their canonical mask
pairs lexicographically starting at index 0. The
[replay](asymmetric59-rank19.py) checks the 14,736 orientations per
class by two methods, with the first change positive. Each orientation
allows all three common deficient letters. This gives 589,440
orientations and 1,768,320 choices including the deficit, before
arithmetic tests.

Use the [binary lift](asymmetric59-lift.md#from-the-actual-roots-to-two-finite-fields)
and write $q=2^{29}$, $E=\mathbb F_{q^2}$, $U=\{v\in E:v^{q+1}=1\}$.
For each fixed orientation and deficit, consistency of the linear
system cuts out an affine subspace of **codimension 8, 9 or 10** in
$E$. Its intersection with $U$ always contains at least 477,994 phases.
This concerns linear consistency only. Free letters can still vanish,
their counts can be wrong and the integer lag equations remain to be
tested.

## The cubic trace restriction

Use $D_0,D_1$ for evaluations at the two primitive factors and
$D[j]$ for the coefficient at site $j$, and likewise for $m$.
Write $h$ for the missing letter occurring nine times and define
\[
 L(x)=\operatorname{Tr}_{E/\mathbb F_4}(x\,m(z^{-1})).
\]
For any word $D$ over $\mathbb F_4$, Fourier inversion gives
$L(D_0)=\sum_j D[j] m[j]$. Indeed $m(1)=0$, and $m(z^{-k})$
vanishes for nonsquare $k$ since $-1$ is a nonsquare and $m_0=0$.
The squares are exactly the powers of 4. Thus $L(T_0)=0$ by
disjointness. On a balanced orientation the negative counts for the
three missing letters coincide modulo two, whence
$L(A_0)=\sum_{j\text{ negative}} m[j]^2=0$.

For the half-mask $\mu$, the exact value is $L(\mu)=h^2$.
Use the lifted cube roots and the lifted 59th root in the unramified
ring, and write $M$ for the lifted missing-letter polynomial. Fourier
inversion, pairing the frequencies $k,-k$, gives
\[
 59\sum_j M_j^2=M(1)^2+
       2\sum_{k\ \mathrm{square}} M(z^k)M(z^{-k}).
\]
Here $M(1)=4H$ and $\sum_j M_j^2=4H^2$ for the lift $H$ of $h$.
Divide by four and reduce modulo two. Each $M(z^k)/2$ in the sum
reduces to the corresponding fourth-power conjugate of $\mu$ since
the fourth-power Frobenius lift fixes the coefficients. This proves
the formula. The replay also checks the half-mask independently via
$\mu^2=\sum_{i<j}m_i m_j z^{i+j}$. This follows by squaring $M(z)$
modulo four, using the binary Frobenius lift for the diagonal terms,
then dividing by two.

Consequently $a=\mu+A_0$ is nonzero and any phase in
$T_0=\mu+av$ must satisfy
\[
                      L(av)=h^2.
\]
In every coset of $\mathbb F_4^\times$ in $U$ there is at most one such
phase. A representative $u$ yields none if $L(au)=0$, and otherwise it
yields exactly $u h^2/L(au)$. In the scalar coset the only choice is
$v=1$. This forces $X_0=Y_0=T_0+A_0=0$ and is already excluded
for physical pairs by the [singular-row census](singular59-census.md).

## Ranks and consistency

On the 80 binary coordinates at the 40 free sites, let $C(T)=T_0$,
$B(T)=T_1 m_1^q+T_1^q m_1$ and $P(T)=T(1)$. The replay checks
$\operatorname{rank} C=56$, $\operatorname{rank} B=28$ and
$\operatorname{rank}(B,P)=30$ for each class. For an independent
calculation it replaces $C$ by the polynomial remainder modulo the
chosen primitive factor and $B$ by the entire cyclic polynomial
$Tm^\dagger+mT^\dagger$. Its principal and first evaluations vanish,
so its second evaluation $B(T)$ determines it.

| Indices | Rank of $(C,B)$ | Rank $r$ of $(C,B,P)$ | Codimension | Fillings per consistent phase | Consistent phases |
|---|---:|---:|---:|---:|---:|
| 5, 10, 15 | 78 | 78 | 10 | 4 | 477,994–570,582 |
| 4 | 79 | 79 | 9 | 2 | 1,002,327–1,094,825 |
| 16, 21, 38 | 79 | 80 | 8 | 1 | 2,050,994–2,143,310 |
| Other 33 | 80 | 80 | 8 | 1 | 2,050,994–2,143,310 |

For each possible sign at one change the replay checks that the
associated increment to $B(A)$, with zero principal component, is in
the image of $(B,P)$. It also checks the two principal basis vectors
with zero trace. In particular every orientation and every deficient
letter $d$ allow $(B(T),P(T))=(B(A),d)$. The principal value is $d$
because the extended common counts are all odd and we delete one $d$.
The resulting affine space of fillings has dimension $80-30=50$.
Mapping by $C$ leaves fibers of dimension $80-r$, hence an image of
dimension $r-30$. Translating by $\mu$ and dividing by $a$ gives
codimension $88-r$ in $E$. Only indices 16, 21 and 38 permit a common
phase to be consistent for two distinct deficits at fixed signs, since
only there can $P$ vary on a fiber of $(C,B)$.

## Uniform phase bounds

Let $D$ be any affine subspace of $E$ of binary codimension $c$.
The additive characters of $E$ have the form
$\chi_\beta(x)=(-1)^{\operatorname{Tr}_{E/\mathbb F_2}(\beta x)}$.
Orthogonality on the annihilator of the direction space of $D$ gives
\[
 \left| 2^c |U\cap D|-(q+1)\right|
       \le (2^c-1)\lfloor 2\sqrt q\rfloor .
\]
Here is the character estimate used in this inequality. For
$\beta\ne0$ put $b=\beta^{q+1}\ne0$ and
$\psi(t)=(-1)^{\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(t)}$.
Elements of $\beta U$ have norm $b$. There is one of trace zero.
For trace $t\ne0$ the number is $1-\psi(b/t^2)$, because the roots
of $X^2+tX+b$ must be conjugate over $\mathbb F_q$ and the quadratic
is irreducible exactly when the absolute trace of $b/t^2$ is one.
Thus
\[
 \sum_{u\in U}\chi_\beta(u)=-\sum_{t\ne0}\psi(t+b/t^2).
\]
The projective cubic $y^2+xy=x^3+b$ has one rational point at infinity
$[0:1:0]$, smooth by the derivative in the homogenizing variable.
An affine singularity would require $x=y=0$, impossible since $b\ne0$.
It is a smooth plane cubic with a rational point, hence an elliptic
curve over $\mathbb F_q$. It has one point at $x=0$, and for $x=t\ne0$
division by $t^2$ gives $1+\psi(t+b/t^2)$ points. Hasse's theorem for
elliptic curves over finite fields bounds the deviation of its point
count from $q+1$ by $2\sqrt q$. This proves the estimate. The table uses
integer rounding in the displayed inequality.

## Replay

Run from the extension directory with standard Python.

~~~sh
python3 -IB asymmetric59-rank19.py
~~~
