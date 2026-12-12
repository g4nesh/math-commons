# How often must each color change?

In any generating step, each individual color of a ternary Legendre pair at period 53 or 59 has at least **four cyclic runs**. The three-position window bound and [subsequent equality test](run-equality.md) give at least **13 combined runs at 53** or **14 at 59** for any chosen colors in opposite words. Thus a four-run color forces each color in its mate to have at least nine runs at 53 or ten at 59. A separate Fourier argument below gives the sharp coefficient available from a class of line kernels and extends to steps of order at least four. [Three-position window bound](run-bound.md)

These restrictions apply to asymmetric words and arbitrary mates. A further class at 53 can be excluded by solving the winding equations in both rows before filling the words. [Two-anchor winding search](winding-construction-quarter.md)

For unequal letters the [directed transition calculation](transition.md)
limits the number of occurrences of any specified ordered pair to 16 at
53 and 18 at 59 for every nonzero shift.

## A four-term convolution bound for arbitrary length

Let $n=3h-1\ge5$, $X,Y$ a ternary Legendre pair, and $A,C$ indicators of one chosen color in $X,Y$ respectively. Each row has counts $(h-1,h,h)$ in some order. Indeed the principal-frequency equation is $|\sum X|^2+|\sum Y|^2=2$. Each squared Eisenstein norm is positive since $3\nmid n$, so each equals one. Writing the row sum in the basis $1,\omega$ gives the stated counts.

Rotate the phases independently so both chosen colors are 1. Write $J$ for the all-ones indicator and set $x=2B+A-J$ where $B$ denotes the $\omega$-class of $X$. Then $X=(3A-J+i\sqrt3 x)/2$. The analogous formula for $Y$ uses $C$ and a real-valued digit vector $y$. At a nonprincipal frequency $k$, write $a,c$ for the Fourier transforms of the two indicators. Adding the pair equations at $k$ and $-k$ cancels the cross terms and gives
$$
9(|a|^2+|c|^2)+3(|\widehat x|^2+|\widehat y|^2)=8(n+1).
$$
Consequently $|a|^2+|c|^2\le B_0=8(n+1)/9$ at every nonprincipal frequency. Dropping either square yields the single-color bound below.

For a step $t$ of order at least four put $r_S=|S\setminus(S+t)|$ for any indicator set $S$. When $t$ generates the period, $r_S$ counts the cyclic runs of occupied sites in that step. For an integer $j$, the triangle inequality on symmetric differences gives $|S\cap(S+jt)|\ge |S|-|j|r_S$. Choose four nonnegative real weights $v_0,\ldots,v_3$, and put $F(k)=|\sum_{j=0}^3v_j e^{2\pi ikjt/n}|^2$, $L=\sum_{i,j}v_i v_j|i-j|$. Write $s=|A|,\ u=|C|$. Character orthogonality gives
$$
\sum_k (|a(k)|^2+|c(k)|^2)F(k)
 \ge n\big[(s+u)(\textstyle\sum v)^2-(r_A+r_C)L\big].
$$
The principal term is $(s^2+u^2)(\sum v)^2$. The nonprincipal terms sum to at most $B_0[n\sum v^2-(\sum v)^2]$, since the four shifted sites are distinct. For $L>0$, rearranging yields
$$
r_A+r_C\ \ge\
\frac{[s(n-s)+u(n-u)+B_0](\sum v)^2-B_0 n\sum v^2}{nL}.
$$
The minimum over the allowed sizes occurs at $s=u=h-1$, where the square bracket is $4n(n+1)/9$. For $v=(a,b,b,a)$ with $a,b>0$ the resulting bound is $(n+1)16ab/[9(3a^2+6ab+b^2)]$. Taking $b/a=\sqrt3$ maximizes this expression in the indicated family and gives the claimed constant. For a step of smaller order the four-site orthogonality calculation needs modification.

### The best coefficient from nonnegative line kernels

For the two smallest colors, the coefficient of $n+1$ delivered by this argument for any finite nonnegative line kernel $v$ on distinct cyclic sites is
$$
\frac49\,\frac{(\sum v)^2-2\sum v_i^2}{\sum_{i,j}|i-j|v_iv_j}.
$$
The four-term choice already maximizes it. This is an optimality statement for the spectral ceiling combined with the displayed intersection lower bound. The run minimum in an actual pair may be larger.

Normalize $\sum v_i=1$ and put $c=(3-\sqrt3)/3$. It suffices to prove $2\sum v_i^2+c\sum|i-j|v_iv_j\ge1$. Minimize this continuous form on a finite interval containing the support. Removing gaps between positive entries preserves the sum of squares and can only decrease the distance term. Suppose a minimizing block has $m\ge5$ positive entries. Write $Y_0=Y_m=0$ and $Y_i=\sin(\pi i/m)$ in between, and put $y_i=Y_i-Y_{i-1}$. This perturbation has zero sum. Splitting the distance into unit intervals gives $\sum|i-j|y_i y_j=-2\sum_{i=1}^{m-1}Y_i^2$. The Dirichlet discrete Laplacian gives $\sum y_i^2=(2-2\cos(\pi/m))\sum Y_i^2$. Since $2-2\cos(\pi/5)<c$, one of the two small perturbations by $\pm y$ strictly lowers the form while preserving positivity, a contradiction.

We may therefore minimize on four sites, padding shorter vectors by zeros. On sum-zero directions of length four the same difference identity and the lowest Dirichlet eigenvalue $2-\sqrt2>c$ give a positive quadratic form. The minimizer is unique, hence is fixed by reversal. Put it in the form $(a,b,b,a)$ with $2(a+b)=1$. The earlier two-variable optimization shows the form is at least 1, with equality when $b/a=\sqrt3$ (a zero boundary entry also satisfies the inequality). This proves optimality among the stated kernels.

## Complete single-color check up to four runs

Fix step 1 by dilation. An indicator with $r$ runs has alternating positive run lengths summing to $s$ and gap lengths summing to $p-s$. Specifying the first run's start as 0 gives $\binom{s-1}{r-1}\binom{p-s-1}{r-1}$ ordered lists. Each translation orbit gives exactly $r$ such lists because a nontrivial translation cannot fix a proper nonempty subset at prime period.

The enumerator tests the single-color condition $9|\widehat S(k)|^2\le8(p+1)$ at every nonzero frequency. It uses the integer autocorrelations $T_j=|S\cap(S+j)|$ and the exact expression $s+2\sum_{j=1}^{(p-1)/2}T_j\cos(2\pi kj/p)$. The table gives translation orbits for one fixed step. All 49,803 orbits at 53 and 78,576 at 59 through three runs violate this individual bound. The passing four-run masks satisfy this particular bound at every frequency. They still need other colors and a mate.

| Period | Size | Orbits through 3 runs | Four-run orbits | Four-run orbits passing | Passing orbits with a reflection |
|---:|---:|---:|---:|---:|---:|
| 53 | 17 | 24,081 | 916,300 | 2,466 | 0 |
| 53 | 18 | 25,722 | 1,017,280 | 947 | 1 |
| 59 | 19 | 38,143 | 1,864,356 | 396 | 0 |
| 59 | 20 | 40,433 | 2,043,621 | 80 | 0 |

The integers approximating cosine at scales $4096$ and $2^{24}$ are certified within one grid unit using rational Taylor intervals and Machin's formula. At either scale the total unscaled grid error for a squared amplitude is bounded by $2\sum_{j>0}T_j=s(s-1)$. A borderline lower or upper bound at the first scale triggers the fine grid, and any remaining ambiguity raises an error. The symmetry check shifts the support centroid to zero and tests each opposed pair.

## An exact winding construction and its limitation

At $p=53,59$ center two distinct or equal reflection-symmetric color indicators $A,C$ at zero by independent translations. For a cyclic polynomial, $T^*(Z)=T(Z^{-1})$. Put $H=Z-Z^{-1}$ and try to choose the two secondary-color indicators $B,F$ with
$$
B-B^*=HC,\qquad F-F^*=-HA.
$$
Common dilation covers every step in place of 1. Reversing both positions changes the overall sign, and exchanging the rows is also allowed. A split pair of opposite sites has exactly one secondary-color member. The displayed relations fix its orientation and leave the nonsplit pairs free to fill. In particular $A(B-B^*)+C(F-F^*)=0$, so all imaginary correlations cancel for **every** filling.

At a site in $A$ the two neighboring entries of $C$ must agree, and at a site in $C$ the neighboring entries of $A$ must agree. Thus $A_jC_{j+1}=A_jC_{j-1}=A_{j-2}C_{j-1}$. This product is constant on an odd cycle. At a site outside $A$ it vanishes, so no site of $A$ can neighbor a site of $C$. This condition is also sufficient for the prescribed signs to avoid their anchor sets. If both anchors are deficient, both contain 0, and cross-neighbor disjointness gives $C_1=0$. The parity of the number of split pairs in $X$ is $\sum_{j=1}^{(p-1)/2}(C_{j-1}+C_{j+1})=C_0+C_1=1$ modulo two. Neither secondary class can contain the occupied center, yet its size is even. This excludes the two-deficient case directly.

For every other combination, write $U=(x+x^*)/2,\ V=(y+y^*)/2$. Then $x=U+HC,\ y=V-HA$. In Fourier coordinates, $a,c,\widehat U,\widehat V$ are real and $\widehat H=2i\sin(2\pi k/p)$ is imaginary. A genuine pair would therefore satisfy, at every $k\ne0$,
$$
3\left[(5-2\cos(4\pi k/p))(a^2+c^2)+\widehat U^2+\widehat V^2\right]=8(p+1).
$$
The first term alone excludes every eligible choice of anchors in this construction. The search first enumerates the second anchor by its pairs of opposed sites and applies this bound with $a^2$ dropped. It then generates the other anchor from the permitted sites and checks both squared terms, using downward integer bounds. The resulting counts include ordered choices of anchor sizes.

| Period | Second anchors examined | Passed individual test | Compatible anchor combinations reached | Passed the joint test |
|---:|---:|---:|---:|---:|
| 53 | 4,686,825 | 4,677 | 4,843,278 | 0 |
| 59 | 30,045,015 | 12,889 | 33,838,112 | 0 |

The winding cancellation itself is attainable by two words with asymmetric fillings and distinct anchor classes. The verifier includes balanced examples with exact cancellation and nonreal individual correlations at both periods. Their full squared Eisenstein errors are 1,656 and 2,016 respectively. These examples check the algebra. The earlier period-53 construction attained 216. [Earlier near misses and their scope](nonreal53-search.md)

## Replay

From this directory run the following. The first two checks cover the single-derivative construction; the run enumerator considers arbitrary color masks with no reflection requirement. Python verifies the trigonometric enclosures, the exact group-ring identity for the two example constructions and a nonreal physical period-11 pair.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 -Wall -Wextra -pedantic winding-construction.cpp -o "$D/derivative"
c++ -O3 -std=c++17 -Wall -Wextra -pedantic winding-construction-runs.cpp -o "$D/runs"
"$D/derivative" 53 26
"$D/derivative" 59 29
"$D/runs" 53 4
"$D/runs" 59 4
python3 -IB winding-construction.py
~~~
