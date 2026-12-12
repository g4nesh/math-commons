# Quotients for two exceptional alignments at 59

Suppose the [primitive-zero alignment test](primitive-zero-alignments59.md)
gives exactly two relative phase/shift alignments. Both row polynomials
are then units in $R=\mathbb F_4[Z]/(Z^{59}-1)$. After normalization,
their quotient $Q=Y/X$ must be one of 528 explicit operators, all of
weight at least 29. This bound concerns the coefficient support of the
quotient. The distance between the physical words measures the support
of $Y-\lambda Z^aX$.

## Primitive projectors and the normalization

Write $\omega^2+\omega+1=0$. Let $A=\sum_{j\in S}Z^j$ for the nonzero
quadratic residues $S$ modulo 59, $B=\sum_{j\in N} Z^j$ for the
nonresidues, and $J=1+A+B$. Multiplication by 2 interchanges $S,N$,
so $A^2=B$. At any primitive root $z$, $A(z)+B(z)=1$ and hence
$A(z)\in\{\omega,\omega^2\}$. Both values occur since $A(z^2)=B(z)$.
Each is constant on a whole orbit of the fourth-power map. At $1$
both sums take value $1$.

The primitive idempotents are $E=A+J+\omega(1+J)$ and its
coefficientwise conjugate $F$. They vanish at $1$. On the primitive
factors one takes values $(1,0)$ and the other $(0,1)$. Their
coefficients, together with the principal projector, are

| Site | $E$ | $F$ | $J$ |
|---|---|---|---|
| $0$ | $1$ | $1$ | $1$ |
| $S$ | $\omega$ | $\omega^2$ | $1$ |
| $N$ | $\omega^2$ | $\omega$ | $1$ |

The two exceptional alignments give one monomial ratio on each primitive
factor. Multiply $Y$ by the inverse of the monomial for the $E$ factor,
which is a phase rotation and a shift of the physical word. The
normalized quotient then has the unique form

$$
Q=E+uZ^dF+vJ,\qquad u,v\in\mathbb F_4^\times,\quad d\in\mathbb Z/59.
$$

Here $v=Y(1)/X(1)$ uses the normalized words. The case $(u,d)=(1,0)$
would give the same alignment on both factors, already excluded in the
alignment test. With the $E$ factor fixed as above, there are
$(3\cdot59-1)3=528$ distinct quotients. Each is unitary under conjugate
reversal because the monomials and the principal phase have norm one.

## Coefficient profiles

Let $T=E+uZ^dF$. Multiplication of site indices by a square permutes
the coefficients and moves any nonzero $d$ to any other in its square
class. The last four columns give the multiplicities for $T$, before
adding the constant $v$ at every site.

| $d$ | $u$ | $0$ | $1$ | $\omega$ | $\omega^2$ |
|---|---|---:|---:|---:|---:|
| $0$ | $\omega$ | 29 | 0 | 0 | 30 |
| $0$ | $\omega^2$ | 29 | 0 | 30 | 0 |
| $S$ | $1$ | 29 | 28 | 0 | 2 |
| $S$ | $\omega$ | 15 | 14 | 16 | 14 |
| $S$ | $\omega^2$ | 15 | 16 | 14 | 14 |
| $N$ | $1$ | 29 | 28 | 2 | 0 |
| $N$ | $\omega$ | 15 | 16 | 14 | 14 |
| $N$ | $\omega^2$ | 15 | 14 | 14 | 16 |

For example, at $d=1$, the four combinations $(S,S),(S,N),(N,S),(N,N)$
for $(j,j-1)$ occur $14,14,15,14$ times. The other two sites are
$(0,N)$ and $(S,0)$. A nonsquare dilation interchanges $S,N$ for the
$d=2$ count. The coefficient at $j$ is $E_j+uF_{j-d}$, giving
the table directly. The weight of $Q$ is 59 minus the multiplicity of $v$.

| Weight of $Q$ | 29 | 31 | 43 | 45 | 57 | 59 |
|---|---:|---:|---:|---:|---:|---:|
| Normalized parameter choices | 2 | 58 | 116 | 232 | 58 | 62 |

The two minimum-weight quotients have coincident primitive alignment
shifts $d=0$. They are $\omega A$ and $\omega^2 B$. The same shift
also gives four dense quotients by addition of a constant to those
coefficient vectors. For the other 522 choices the shifts differ, so
[no reflected color match](color-norms59.md) is possible across the rows.
The [equal-shift calculation](aligned59.md) excludes such a match for the
other six choices as well. For those six, the [translation search](translated59.md)
and the [multiplier search](multiplier59.md) exclude every remaining
affine color match.

## Two tests on physical rows

For a fixed normalized input $X$ of composition $(19,20,20)$, put
$x=X(1)$, its deficient letter, and $U=TX$. Since $JX=xJ$,
$Y=U+vxJ$ adds the same nonzero field value $vx$ at every site.
The required output composition holds **exactly when** $U$ takes value
zero 19 times, omits the nonzero value $vx$, and takes each other
nonzero value 20 times. Indeed, $Y(1)=vx$ must be its deficient letter,
and zero is forbidden in $Y$. These observations also prove the converse.
Thus at any fixed $(u,d)$ the missing letter determines the sole possible
principal phase. If the histogram fails, all three phases fail.
A word passing composition still needs its original integer correlations checked.

Cubing in the cyclic convolution ring gives a test independent of both
phases. Orthogonality of the three projectors gives

$$
Y^3=(E+Z^{3d}F+J)X^3.
$$

At $d=0$ the multiplier is the identity. For each nonzero $d$ it has
weight 31 by the two $u=1$ profile rows. This is the usual ring cube,
formed with cyclic convolution. The 58 nonidentity cube operators are
distinct by their values on the $F$ factor. With $X$ invertible the
cube comparison therefore determines at most one $d$ after the first
alignment has been fixed.

Run the control from this directory.

~~~sh
python3 -IB primitive-zero-quotients59.py
~~~

The [control](primitive-zero-quotients59.py) checks the idempotent and
unitary identities by cyclic multiplication, enumerates all 528 profiles
and their cubes, and compares the missing-letter test with physical
convolutions on a balanced unit input. Existence of a ternary Legendre
pair in these classes remains open.
