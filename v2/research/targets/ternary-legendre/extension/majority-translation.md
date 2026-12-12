# Translated majority colors in a single row

At every odd period $n=3h-1$, **neither row of a ternary Legendre pair
can have one majority color equal to a translate of the other**. The
proof only needs the Fourier power bound for one word. It allows
composite periods and arbitrary shifts. In fact, for even periods the
same argument still excludes every shift of odd order.

After rotation of the alphabet, the digit counts of each row are
$(h-1,h,h)$. Indeed the combined periodic autocorrelation is $2n$ at
zero and $-2$ elsewhere. Summing over all lags gives
$|\sum X_j|^2+|\sum Y_j|^2=2$. The squared modulus for counts $a,b,c$
is $((a-b)^2+(b-c)^2+(c-a)^2)/2$, a positive integer since $3\nmid n$.
Thus each equals one, giving the claimed counts. At each nonzero
frequency the same autocorrelation identity gives
\[
  |\widehat X(k)|^2+|\widehat Y(k)|^2=2(n+1)=6h .
\]

## A lower bound for one word

More generally take any ternary word of length $n$, with two nonempty
color masks $E,F$ of the same size $m$. Suppose $F=E+t$ and the order
$d=n/\gcd(n,t)$ is odd. Write $P=\max_{k\ne0}|\widehat X(k)|^2$. We
will show
\[
   P>\frac{12\pi m}{\sqrt3(4+\log 3)-\pi}
    >\frac{11}{10}\cdot6m .
\]
For the majority masks, $m=h$, which contradicts the pair bound.

Use the same letters for the masks and their indicator functions.
Give them values $\omega=e^{2\pi i/3}$ and $\omega^2$ respectively,
and the complement value $1$. This naming is harmless since rotating
or conjugating the alphabet preserves the peak. Use positive
exponentials and no normalization in the forward transform. For
$k\ne0$,
\[
 \widehat X(k)=(\omega-1)
     (1+e^{i\pi/3}e^{2\pi i kt/n})\widehat E(k).
\]
Put $\theta_k=\arccos(\cos(2\pi kt/n))\in[0,\pi]$. The mask is real,
so the two powers at $k$ and $-k$ have the same factor
$3|\widehat E(k)|^2$. Taking the **larger** power gives
\[
 3(2+\cos\theta_k+\sqrt3\sin\theta_k)|\widehat E(k)|^2\le P.
\]
The masks are disjoint, hence $\sum_j|E(j)-F(j)|^2=2m$. Parseval
applied to this difference yields
\[
 nm=\sum_k(1-\cos\theta_k)|\widehat E(k)|^2
    \le \frac P3\sum_k f(\theta_k),\qquad
 f(\theta)=\frac{1-\cos\theta}{2+\cos\theta+\sqrt3\sin\theta}.
\]
The term at zero vanishes before applying the power bound.

## Averaging over the shift

Put $u=\theta/2-\pi/6$ and $z=\tan u$. Then
\[
 f(\theta)=\tfrac18(1+\sqrt3 z)^2,\qquad
 f''(\theta)=\frac{\sqrt3}{16}(1+z^2)
            (\sqrt3+2z+3\sqrt3 z^2)>0.
\]
The quadratic has negative discriminant. Each $d$th root of unity
occurs $n/d$ times among the shift phases. Disjointness rules out
$d=1$. Since $d$ is odd and $f(0)=0$,
\[
 \frac1n\sum_k f(\theta_k)
 =\frac2d\sum_{j=1}^{(d-1)/2}f(2\pi j/d)
 <\frac1\pi\int_0^\pi f(\theta)\,d\theta .
\]
Indeed, intervals of width $2\pi/d$ centered at these points tile
$[\pi/d,\pi]$. Strict convexity puts each midpoint value below its
interval average, and the omitted interval contributes nonnegatively.
This is where the order of the shift enters.

Finally
\[
 \int_0^\pi f(\theta)\,d\theta
 =\frac14[-2u+3\tan u-2\sqrt3\log\cos u]_{-\pi/6}^{\pi/3}
 =\frac{\sqrt3(4+\log 3)-\pi}{4}.
\]
Substitution gives the first lower bound. For the second,
$\sqrt3<26/15$, $\log 3<11/10$ and $\pi>3.14$ give
$11\sqrt3(4+\log 3)<31\pi$. The logarithm estimate follows already
from the degree-five Taylor sum for $\exp(11/10)$, which is
$36015101/12000000>3$.

This leaves [affine maps with other multipliers](inside13.md)
and [translations between rows](translate13.md) as separate questions.
