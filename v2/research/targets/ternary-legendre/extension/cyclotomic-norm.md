# A short vector test for a prescribed cyclic norm

Use $p=53$ or $59$, $s=(p+1)/3$, a primitive $p$th root $\zeta$
and $\omega$ of order three. At this root a ternary row with 1
deficient has value $(\omega-1)V$, with
$V=F+(1+\omega)G$ for the two other letter masks $F,G$ of size $s$.
Write $\sigma$ for the involution conjugating $\omega$ alone.
The relative norm
\[
         W=V V^\sigma=F^2+FG+G^2
\]
lies in $\mathbb Z[\zeta]$. In the residue field at $\zeta=1$ it
reduces to $3s^2=s\bmod p$. If the target power divided by three
is $P=V\overline V$, then
\[
                 W\overline W=H=P P^\sigma.
\]
Here the bar is full complex conjugation. We test this identity for
a given real $H=h(\zeta)$, where $h$ has symmetric integral
coefficients indexed modulo $p$ and $h(1)>0$. Only targets positive
at every primitive embedding enter the test. The check below also
verifies positive definiteness from exact pivots.

## Residue choices

Let $n$ be the product of the 29 conjugates of $H$ up to reversal
at 59, or the corresponding 26 at 53. For the application below
$n$ is square-free, with all factors $q$ prime and $1\bmod p$.
For each $q$ the [checker](cyclotomic-norm.py) enumerates the
primitive $p$th roots in $\mathbb F_q$ and verifies that exactly
one reciprocal pair $u,u^{-1}$ makes $h$ vanish. Because
$W(u)W(u^{-1})=0$, choose a root at which $W$ vanishes. The Chinese
remainder theorem combines the choices into $r\bmod n$. Simultaneous
inversion is redundant since $\overline W$ is also a solution.

## The extra integer coordinate

Let $X$ range over polynomials with integer coefficients of degree
at most $p-2$. Attach an integer $t$ and impose two linear conditions
\[
              X(1)\equiv st\pmod p,\qquad X(r)\equiv0\pmod n.
\]
Evaluation is well-defined modulo $\Phi_p$ since $\Phi_p(1)=p$
and $\Phi_p(r)=0\bmod n$. The congruences have joint index $pn$,
as the constant coefficient sets the second residue and then $t$
sets the first. A basis comes from choosing $X=n$ or
$X=Z^j-(r^j\bmod n)$, $1\le j\le p-2$, lifting $t$ in each case
and adjoining $(p,0)$. After preliminary reduction the checker
verifies the two congruences on every row and the absolute determinant.

Use the quadratic form
\[
      \frac1p\left(t^2+
      \operatorname{Tr}_{\mathbb Q(\zeta)/\mathbb Q}
      \left(\frac{X(\zeta)\overline{X(\zeta)}}{H}\right)\right).
\]
**A solution gives a vector of squared length one** by taking $t=1$
and $X(\zeta)=W$. This is a necessary test on the row alone.

With $C_{ij}=h_{j-i}$ the full circulant matrix of size $p$,
the trace block for the monomials indexed by $0,\ldots,p-2$ is
\[
                   p(C^{-1})_{ij}-1/h(1).
\]
Indeed the circulant eigenvalues are $h(\zeta^k)$, and subtracting
the zero-frequency contribution leaves precisely the trace. Also
$\det C=h(1)n^2$. The checker computes the rational matrix and
verifies on the congruence basis that the Gram matrix is integral
of determinant one. It uses LLL on the primal and dual forms,
checking the basis changes and the final Gram identity exactly.

## Exact enumeration

Let $G$ be the reduced Gram matrix, $d_0=1$ and $d_i$ the leading
minor of size $i$. Fraction-free elimination starts at $A=G$.
At step $i$ (numbering from zero), record $R_{ij}=A_{ij}$ for
$j\ge i$, with $R_{ii}=d_{i+1}$. Update the remaining block by
\[
       A_{jk}\gets
       \frac{d_{i+1}A_{jk}-R_{ij}R_{ik}}{d_i}\qquad (j,k>i).
\]
The unprocessed block is the Schur complement scaled by $d_i$ at
the start of each step. Completing the square gives
\[
       x^TGx=\sum_{i=0}^{p-1}
       \frac{\left(\sum_{j\ge i} R_{ij}x_j\right)^2}{d_i d_{i+1}}.
\]
All pivots are checked positive and $d_p=1$.

Assign the coordinates from last to first. Write the remaining
budget as $b/d_{i+1}$, initially 1. At step $i$, try exactly the
integers $x_i$ with
\[
     |d_{i+1}x_i+\sum_{j>i}R_{ij}x_j|\le\lfloor\sqrt{b d_i}\rfloor .
\]
If the expression inside the absolute value is $u$, the next
budget has numerator $(b d_i-u^2)/d_{i+1}$ over denominator $d_i$.
All divisions are checked exact. A zero final budget gives a unit
vector, checked against $G$. Thus an empty result certifies that
the prescribed norm equation cannot have a solution with these
residues.

## Controls and example

For both periods set $a=s-1$ and $W=a+\zeta$. Then
$H=a^2+1+a(\zeta+\zeta^{-1})$, $n=(a^p+1)/(a+1)$ and
$r=-a\bmod n$. The checker compares the entire output set in the
original coordinates with the $2p$ signed shifts of $W$. The
corresponding extra coordinate is its sign. This controls the
lattice and enumeration without any primality condition on $n$.

The [four-lag calculation](character-four59.md) uses
$H=(20+A)^2-177$. For the negative sign at $(1,2,5,26)$,
the prime factors are
\[
  7789,\quad 166870805350369,\quad
  2286247486562173025031954216836627567865554337043 .
\]
There are four residue choices up to simultaneous inversion. None
of their lattices contains a unit vector. This rules out the
pattern, including the two choices that passed the earlier
quadratic projections.

Run the controls with Python 3.12 and `python-flint==0.9.0`.

~~~sh
python3 -IB cyclotomic-norm.py
~~~
