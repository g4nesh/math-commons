# Winding and agreement bounds from a shared color

Suppose the rows at period 53 or 59 share a color after translation.
Let $M_j$ count unchanged letters of the first word at lag $j$ and
$D_j$ be its winding. Write $p=3h-1$ and $n=(p-1)/2$. Put
\[
 \mathcal E=\sum_{j=1}^n \big((M_j-h+1)^2+3D_j^2\big).
\]
Then **$\mathcal E\le568$ at 53 and $\mathcal E\le716$ at 59**.
A reflected match gives the same bounds by conjugating and reversing
the second word. Each row gives the same sum because their centered
agreements and windings are opposite. No quotient weight restriction
enters the argument. The [signed overlap calculation](shared-winding-bound.md)
and [large-overlap checks](shared-winding-runs.md) use the same identity
to bound the sums of squared windings by 156 and 194.

## An exact identity

Use the [signed masks](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
for the shared color $E$, extra agreements $C$ and switches $S$.
Let $e,c,s$ be their sizes. The two sign lists outside $E$ are
$W+\delta,W-\delta$, with $W$ supported on $C$ and $\delta$ on $S$.
Write $d=\delta(1)$, so $d^2$ is 0 for even $s$ and 1 for odd $s$.
Use star for reversal and $J$ for the all-ones list.

Define symmetric and skew parts by
\[
 E^*\delta=T+D,\qquad W^*\delta=U+V,\qquad B=\delta\delta^*,
\]
where $T,U$ are symmetric and $D,V$ skew. These lists are integral.
Indeed $E^*S$ and $C^*S$ are symmetric modulo two by the common
binary phase. Except for $B_0=s$, all central coefficients vanish
by disjointness. Since $E^*W$ is symmetric, the skew part $D$ is
exactly the winding from the shared color to $\omega$. Expanding
the other color masks $(J-E\pm(W+\delta))/2$ for the first row and
replacing $\delta$ by $-\delta$ for the second shows the difference
of the two agreement lists is $2U$. Thus $U_j=M_j-h+1$ for $j\ne0$.

Multiply the real equation
\[
 3EE^*+WW^*+B=4h+(2e-h-1)J
\]
by $B$ and read its central coefficient. The first two terms use
the squared norms of $T+D$ and $U+V$, in which the opposite lags
cancel the cross terms. Hence
\[
 2(\mathcal E+L)=4hs-s^2+(2e-h-1)d^2,\qquad
 L=\sum_{j=1}^n(3T_j^2+V_j^2+B_j^2).
\]

## Lower bounds for the remaining squares

The [winding identity](common-color-parity.md) gives $D=E^*C$ modulo
two. In the binary cyclic ring we also have
\[
 T=EE^*+eJ,\qquad V=CC^*+cJ,\qquad B=T+V+sJ,\qquad U=D .
\]
For $T$, reduce $T+D=E^*\delta$ and use $S=J-E-C$. For $V$, first
work modulo $J$. Symmetry of $E^*W$ gives $EV=WD$ even over the
integers by subtracting reversals. In the primitive binary field
$E$ is invertible, so $V=CE^*C/E=CC^*$ by the common phase.
Its augmentation is zero, fixing the multiple of $J$. Expand
$SS^*$ and $C^*S=U+V$ modulo two for the remaining identities.
In particular $T$ is nonzero since $E$ is nonzero at a primitive
binary root. The same symmetry gives $EU=WT$ over the integers,
so $TV=UD$ at every primitive root and also at 1 by skewness.

* If $s$ is even, $d=0$ and $\sum_{j=1}^n T_j=ed/2=0$.
  Thus $\sum T_j^2\ge2$. Also $T_j^2+V_j^2+B_j^2\ge2|B_j|$.
  The square of $B_j$ alone suffices unless $|B_j|=1$, when
  one of $T_j,V_j$ must be odd. Since $\sum B_j=-s/2$ over the
  half list, **$L\ge s+4$**.
* If $s$ is odd, $|d|=1$. At every representative lag,
  $3T_j^2+V_j^2+B_j^2\ge1+2|T_j|$. For $T_j=0$ this uses the
  odd parity of $V_j+B_j$. For $|T_j|\ge1$ it follows from
  the first square alone. Since $|\sum T_j|=e/2$, **$L\ge n+e$**.

## Numerical consequences

Each term in $\mathcal E$ is divisible by four since $U_j,D_j$ have
the same parity. There are at least two odd windings up to sign and
their number is even. Thus $\sum U_j^2\ge2$ and $\sum D_j^2$ is even.
The [seven-site exclusions](common-color-seven.md) give $c\ge8$.
Excluding [eight agreements](common-agree-eight.md) gives $c\ge9$, hence $c\ge10$ when even.
At 53 the [agreement congruence](shared-color-sum.md) forces $c$ even.
A deficient shared color forces both $c,s$ even at either period.

| Period | $e$ | Switch parity | Largest $s$ allowed here | Upper bound on $\mathcal E$ | Upper bound on $\sum D_j^2$ |
|---:|---:|:---|---:|---:|---:|
| 53 | 17 | Even | 26 | 568 | 188 |
| 53 | 18 | Odd | 25 | 552 | 182 |
| 59 | 19 | Even | 30 | 716 | 238 |
| 59 | 20 | Even | 30 | 716 | 238 |
| 59 | 20 | Odd | 29 | 700 | 232 |

The [checker](shared-color-energy.py) maximizes the bounds directly
over switch sizes. It also uses the [four relaxed controls](shared-color-sum.md#checking-the-hypotheses-separately)
to test the identities on literal ordered digit counts. Those rows
have a nonzero real error $R=3EE^*+WW^*+B-4h-(2e-h-1)J$, so the
check adds $(RB)_0$ to the right side of the energy identity.

~~~sh
python3 -IB shared-color-energy.py
~~~
