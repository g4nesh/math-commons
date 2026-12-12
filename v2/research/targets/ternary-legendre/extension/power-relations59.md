# Rational linear relations among the powers at 59

In a period-59 ternary Legendre pair choose one row $X$ and write
$P(k)$ for its [Fourier powers](power-conjugates.md#conjugacy),
$1\le k\le58$. Write $\chi$ for the quadratic character modulo 59,
$D_s$ for the [signed winding](skew-lags.md#the-parity-and-spectral-restrictions)
at lag $s$, and
\[
                  B=\sum_{s=1}^{58}\chi(s)D_s .
\]
The 58 powers have the following rational ranks. The rank of the
combined list of both rows is the same.

| Winding condition | Rank | All rational relations $\sum a_kP(k)=0$ |
|---|---:|---|
| $D=0$ | 29 | $a_{-k}=-a_k$ |
| $D=2\chi$ or $-2\chi$ | 30 | $a_{-k}=-a_k$ and $\sum\chi(k)a_k=0$ |
| $D\ne0$ and $B=0$ | 57 | $a$ is a multiple of $\chi$ |
| $B\ne0$ and $D$ is not proportional to $\chi$ | 58 | $a=0$ |

In particular, **if any winding is odd then any 57 of the 58
powers in a row are linearly independent over $\mathbb Q$**.
This follows because $\chi$ is nonzero on every index. In all cases
the 29 opposite-frequency sums $P(k)+P(-k)$, $1\le k\le29$, form a
basis of $\mathbb Q(\zeta_{59}+\zeta_{59}^{-1})$ over $\mathbb Q$.
They lie in this field by the lag formula, and no nonzero symmetric
coefficient list occurs in the relations. Also, any 29 powers with
one index from each opposite pair are independent.

## Multiplicative convolution of the lag lists

Put $\zeta=\exp(2\pi i/59)$ and let $M_s$ count agreements at lag
$s$. Since $\sum_{s\ne0}\zeta^{ks}=-1$, the zero lag can be
distributed over the other 58 lags, giving
\[
      2P(k)=3\sum_{s\ne0}\big((M_s-59)+\sqrt{-3}\,D_s\big)\zeta^{ks}.
\]
The nontrivial powers of $\zeta$ are a basis of
$\mathbb Q(\zeta,\omega)$ over $\mathbb Q(\omega)$, since the
extension degree is 58 and multiplication by $\zeta$ shifts the
usual power basis. Therefore the relation with coefficients $a_k$
is equivalent to two vanishing convolutions on
$G=(\mathbb Z/59)^\times$,
\[
     a*(M-59)=0,\qquad a*D=0,\qquad
     (a*f)(t)=\sum_{k\in G}a_k f(t/k).
\]
The first lag list is even, the second odd.

Even lists descend to $G/\{1,-1\}$ of prime order 29.
Using a generator identifies its rational group algebra with
\[
   \mathbb Q[T]/(T^{29}-1)
        \simeq \mathbb Q\times\mathbb Q[T]/(\Phi_{29}).
\]
The first component of any list vanishes exactly when its sum
vanishes. The second vanishes exactly when the list is constant,
since $\Phi_{29}=1+T+\cdots+T^{28}$ is irreducible. Convolution
on $G$ of two even lists amounts to twice the quotient convolution.

The average of $M$ on $G$ is 19. The
[constant-agreement exclusion](affine59-search.md) makes $M-59$
nonconstant, so both its components are nonzero. The odd part
of $a$ has zero convolution with every even list by cancellation.
The first equation now forces the entire even part of $a$ to vanish.

For odd $a$, twist the second equation by $\chi$. Since $\chi(-1)=-1$,
both lists $\chi a,\chi D$ are even. Multiplicativity gives
$\chi(a*D)=(\chi a)*(\chi D)$. The sum of $\chi D$ is $B$ and
its second component vanishes exactly when $D=c\chi$ for a
constant $c$. Applying the same two-component calculation to
$\chi a$ gives the table, subject to the following bound on $c$.

## The character case

If $D=c\chi$ then $c$ is an integer. Of the 29 lags up to sign,
an [even number](skew-lags.md#the-parity-and-spectral-restrictions)
have odd winding, so $c$ must be even. The quadratic Gauss sum has
absolute value $\sqrt{59}$. Thus
\[
        |P(k)-P(-k)|=3|c|\sqrt{177}\le120
\]
by complementarity. This leaves only $0,2,-2$. In particular a
nonzero character winding requires the powers on opposite sides
to be separated by $6\sqrt{177}$ at every frequency.

In rank 30 all the [nonzero-lag agreements](character-winding59.md)
must lie in $\{15,17,19,21,23\}$. The sum of their squared
deviations from 19 over the 29 lags up to sign is between 16 and 64.

## Both rows and controls

For the two rows $P_Y(k)=120-P_X(k)$ and
$\sum_{k\ne0} P_X(k)=59^2-1=29\cdot120$.
A relation with lists $a,b$ on $X,Y$ is therefore equivalent to
the single-row relation with coefficients
\[
            a_k-b_k+\frac1{29}\sum_{j\ne0}b_j .
\]
The table is conditional on the lag pattern. Existence of a pair
remains open.

The [check](power-relations59.py) uses integer coordinates in the
basis $\zeta^s,\omega\zeta^s$, with $s$ running through $G$.
It computes ranks by integer elimination for three actual single
words and a formal array with $D=2\chi$. For each it constructs
the complementary powers algebraically, with no assertion of a
physical mate. Run `python3 -IB power-relations59.py`.
