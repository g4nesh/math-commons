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

## Near translations

There is also a uniform bound on the number of mismatches. For the
two majority masks of a pair and any shift $t$ of odd order, put
\[
 r=h-|F\cap(E+t)|.
\]
Then **$r>h/800$**, so the symmetric difference has more than $h/400$
sites. At 53 and 59 integrality still only gives at least two sites.
The quantitative improvement applies to longer words. At 53 the
[one-replacement calculation](majority-one.md) raises the lower
bound on the symmetric difference to four.

Let $D=E-F$, $R=F-(E+t)$ in indicator notation and $c=e^{i\pi/3}$.
Thus $\sum_j |D(j)|^2=2h$ and $\sum_j |R(j)|^2=2r$. For each
frequency, choose the sign of $k$ so that $w=e^{2\pi i kt/n}$ gives
\[
 |1+cw|^2=A(\theta_k),\qquad
 A(\theta)=2+\cos\theta+\sqrt3\sin\theta.
\]
The magnitudes for $D,R$ are unchanged by this choice since both
are real. Suppressing hats at the selected frequency,
\[
 (1+cw)D=(1-w)(E+cF)-(1+c)R.
\]
For $k\ne0$ the pair ceiling gives $|E+cF|\le\sqrt{2h}$.
Using $|1+c|=\sqrt3$ gives the following inequality, which also
holds at zero since both differences vanish there.
\[
 |\widehat D(k)|\le
 2\sqrt{h f(\theta_k)}+\sqrt{3/A(\theta_k)}\,|\widehat R(k)|.
\]

Let bars denote averages over all $n$ frequencies and put $g=f/A$.
The same midpoint argument as above gives
\[
 \overline f<5/11,\qquad
 \overline g<\frac1\pi\int_0^\pi g(\theta)\,d\theta
 =\frac{4\sqrt3}{9\pi}<\frac14 .
\]
To see the second estimate, write $y=1+\sqrt3 z$ using the previous
substitution. Then $y$ increases from 0 to 4,
$y'=(y^2-2y+4)/(2\sqrt3)$ and $g=y^2(y^2-2y+4)/96$.
This gives the stated integral by cancellation. Also $g(0)=0$
as a function of the angle, and $g''$ has the sign of
\[
 y^2(5y^2-14y+10)+(17y^2-20y+8)>0 .
\]
Both quadratics have negative discriminant.

Square the Fourier inequality and average, using Cauchy–Schwarz
on the cross term and $A\ge1$ on the last term. Parseval gives
$\overline{|\widehat D|^2}=2h$ and
$\overline{|\widehat R|^2}=2r$. Thus with $x=r/h$,
\[
 1\le 2\overline f+2\sqrt{6x\,\overline g}+3x
   <10/11+\sqrt{6x}+3x .
\]
For $x\le1/800$ the right side is below one, since
$6/800<(1/11-3/800)^2$. This proves the bound.

## Containment of the deficient color

At every odd period $n=3h-1\ge335$, no color in a row of a pair can
be translated **into** a different color, even allowing containment.
Only the deficient-to-majority case remains after the equal-size
argument. This result gives a sufficient threshold. It leaves smaller
periods to be checked separately.

Suppose $|E|=h-1$, $|F|=h$ and $F=(E+t)\cup\{0\}$, translating the
extra site to zero. Write $Z^t$ for translation of masks and $\delta_j$
for the indicator at $j$. The shift is nonzero. Consider the real
function
\[
 M=\tfrac12(E+Z^{-t}F)=E+\tfrac12\delta_{-t}.
\]
Here $0,-t\notin E$, and $E$ is disjoint from $E+t$. Consequently
$\|M\|_2^2=h-3/4$ and $\langle M,Z^tM\rangle=[-2t\in E]/2$.
In the frequency average this gives
\[
 \overline{(1-\cos\theta_k)|\widehat M(k)|^2}
   =\|M\|_2^2-\langle M,Z^tM\rangle \ \ge\ h-5/4 .
\]

Choose the sign of each frequency as in the preceding section. Again
suppress hats. The power bound applies to $E+cF$ since the alphabet
may be renamed. Now
\[
 E+cF=(1+cw)M+\tfrac12(c-\bar w).
\]
Multiply by $\sqrt f$, use $fA=1-\cos\theta_k$, and apply the triangle
inequality for the root mean square. With $\mu=\overline f$ this gives
\[
 \sqrt{h-5/4}\le\sqrt{2h\mu}+\sqrt{\mu-1/4}.
\]
Indeed $|c-\bar w|^2=4-A$ and the average of $\cos\theta_k$ is zero.
The zero frequency has $f=0$, and the choice of sign preserves the
magnitude of the transform of $M$.

The integral above gives $\mu<q=4529/10000$. For example use
$\sqrt3<1.7321$, $\log3<1.0987$ and $\pi>3.1415$. The degree-seven
exponential sum at $1.0987$ exceeds 3. The bound on $\pi$ follows
from $\pi=16\arctan(1/5)-4\arctan(1/239)$ using six and five terms
of the alternating series, respectively.

Squaring and dividing by $\sqrt h$ now gives
\[
 (1-2q)\sqrt h-(1+q)/\sqrt h
   <\sqrt{8q(q-1/4)}.
\]
The left side is increasing. At $h=112$, the quantity
$112(1-2q)-1-q$ is positive and its square exceeds
$8\cdot112q(q-1/4)$ by $0.42801089$. This proves the contradiction.

This leaves [affine maps with other multipliers](inside13.md)
and [translations between rows](translate13.md) as separate questions.
