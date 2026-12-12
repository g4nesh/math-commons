# One nonreal autocorrelation lag in a ternary Legendre pair

<!-- digest -->
At length 53 a pair with just one nonreal lag up to sign is impossible. The [full census](skew-lags53-result.json) contains 60,602 distinct normalized single-lag profiles and zero matches. At length 59 the necessary absolute winding magnitudes are **2, 4, 6, 8 or 10**. Each word's three color transforms must be pairwise coprime in the cyclotomic integer ring, and each must be coprime to its own conjugate. The length-59 case remains open.
<!-- /digest -->

At length 59 the [winding parity identity](common-color-parity.md)
excludes any color match across rows by translation or reflection in
this single-lag case. Independent arguments exclude shared colors at
magnitudes [ten](single-common59.md) and [eight](single-common-eight59.md).

## The parity and spectral restrictions

Let $p=3h-1$ be an odd prime and normalize both words to color-class sizes $(h-1,h,h)$ as in the [pair reduction](README.md#why-reflections-suffice). For a word $w$ with classes $E,F,G$ in that order, let $M(s)$ count agreements at shift $s$. Define
$$
D(s)=\#\{j:j\in E,\ j+s\in F\}-\#\{j:j\in F,\ j+s\in E\}.
$$
The same difference is obtained on the oriented edges $F\to G$ and $G\to E$ since each color has equal incoming and outgoing totals. Therefore the numbers of digit differences $+1,-1\pmod3$ differ by $3D(s)$. If $C(s)=\sum_j\omega^{w_{j+s}-w_j}$ with $\omega=e^{2\pi i/3}$, then
$$
2C(s)=3M(s)-p+3i\sqrt3\,D(s).
$$
In a pair the two windings are opposite at every shift and their agreement counts sum to $2(h-1)$ at every nonzero shift.

There are evenly many odd $D(s)$ among the $(p-1)/2$ undirected lags. Indeed $D(s)$ agrees modulo two with the **sum** of the counts $E\to F$ and $F\to E$ at $s$. Summing over one representative of each $\{s,-s\}$ counts each pair in $E\times F$ once; $|E||F|=(h-1)h$ is even. In particular, if $D$ is supported on $\{t,-t\}$, then $a=D(t)$ is even. Also $M(s)\equiv p-D(s)\pmod2$, so every $M(s)$ is odd in this case.

Write $M(s)=h-1+2b_s$ at undirected nonzero lags, and $U(k)=\sum_s b_s(\zeta^{ks}+\zeta^{-ks})$, $\zeta=e^{2\pi i/p}$. The total-agreement identity gives $\sum_s b_s=0$ and hence $U(0)=0$. The Fourier power of a single-skew word at nonzero $k$ is
$$
3h+3U(k)\ \pm\ 3\sqrt3\,a\sin(2\pi kt/p),
$$
with the opposite sign at $-k$. Each power is nonnegative and the two words' powers sum to $2(p+1)=6h$. Thus
$$
|U(k)|\le h-\sqrt3\,|a\sin(2\pi kt/p)|. \tag{1}
$$
The largest absolute sine on this grid is $\cos(\pi/(2p))$. For $p=53,59$ it exceeds $\cos(\pi/12)$ and $\sqrt3\cos(\pi/12)>5/3$. Indeed squaring the latter inequality reduces to $27\sqrt3>46$. As $h\le20$, (1) excludes $|a|\ge12$. This proves the five possible absolute amplitudes.

## A cyclotomic obstruction at both periods

For an indicator write $E=E(\zeta)$, and likewise for the other classes. They are nonzero and $E+F+G=0$ in $K=\mathbb Q(\zeta)$. The cyclic coefficient identity yields
$$
\bar E F-E\bar F=a(\zeta^t-\zeta^{-t}).
\tag{2}
$$
The same identity holds for the other two cyclic orders. A prime ideal dividing two indicators divides all three. By (2) it lies over $p$ or a rational prime dividing $a$, since $1-\zeta^{2t}$ has norm $p$. The prime over $p$ is impossible because reduction at $\zeta=1$ gives nonzero class sizes modulo $p$. This leaves $2,3,5$.

At 53 each of $2,3,5$ has order 52, so $\Phi_{53}$ is irreducible in each residue characteristic. No proper nonempty binary indicator of degree at most 52 vanishes modulo that polynomial. This excludes all remaining common prime ideals.

At 59, the orders of $2,3,5$ are $58,29,29$. The same inert-prime argument applies to 2. At $q=3$ or 5 there are two primitive factors of degree 29, interchanged by inversion. If all indicators vanish on one factor, each norm product $A\bar A$ vanishes on both. In the cyclic ring modulo $q$ it must equal $cJ$, $J=1+Z+\cdots+Z^{58}$. Its constant coefficient gives $c=|A|$; augmentation then gives $|A|^2\equiv59|A|\pmod q$. At 3 this fails for the class of size 19.

Suppose a common prime lies over 5. Equation (2) forces $|a|=10$. Summing the coefficient congruences for the three norm products gives $M(s)\equiv59\equiv19\pmod5$ at every shift. In fact, the following argument excludes this congruence even without the common-prime hypothesis. Since $M$ is odd, $0\le M(s)\le38$ gives $M(s)\in\{9,19,29\}$ at nonzero shifts. Hence $b_s\in\{-5,0,5\}$. By Parseval and (1),
$$
118\sum_s b_s^2
  \le \sum_{k=1}^{58}\bigl(20-10\sqrt3|\sin(2\pi kt/59)|\bigr)^2
  \le 400\cdot58+(300-400\sqrt3)\cdot59/2 <11800.
$$
Here $\sum\sin^2=59/2$, $|\sin|\ge\sin^2$, and $\sqrt3>19/11$ suffices for the last inequality. With $\sum_s b_s=0$, the only possibilities are all zero or one $+5$ and one $-5$. The [constant-agreement census at 59](hopping-split.md) excludes the all-zero case, which would give constant 19. Dilate the skew lag to 1. For each of the $29\cdot28=812$ ordered locations of the deviations, the [integer quadratic-form test below](#an-exact-certificate-for-a-negative-mate-form) finds a negative form for the proposed mate. This completes the coprimality proof at 59.

Every single class transform $A$ is also coprime to $\bar A$: by (2), any common prime has one of the same rational characteristics. At inert primes the indicator cannot vanish. At a split prime with two conjugate factors at 59, a common divisor would put $A$ in both factors, making its primitive projection zero modulo $q$. Again a proper nonempty binary class cannot be a multiple of $\Phi_{59}$.

There are no individually reflection-centered colors in these single-skew words. At either period 2 is primitive. At a primitive root in characteristic two, all three indicators are nonzero, and evenness of $D$ makes all their ratios invariant under inversion. If one color is invariant under the reflection $x\mapsto c-x$, this gives $A=Z^c\bar A$ for every class at the primitive root. Their differences also have augmentation zero, so the equality lifts to the entire cyclic ring and holds for the binary sets. Such a reflection makes every $D(s)=0$. In particular the exact denominator ideal of each individual phase $A/\bar A$ is $(\bar A)$, with norm $|N_{K/\mathbb Q}(A)|$. These phases are nontorsion: a root of unity is $\pm\zeta^c$, and the negative sign would give $2|A|=0\bmod p$ by reduction at $\zeta=1$; the positive sign would reflect the class.

There is also a direct index interpretation of the amplitude. Over the real integer ring $\mathcal O^+=\mathbb Z[\zeta^t+\zeta^{-t}]$, the pair $1,\zeta^t$ is a basis of $\mathbb Z[\zeta]$ (reduce powers using the monic quadratic for $\zeta^t$). Expressing $E,F$ in this basis, (2) says that their two-by-two coordinate determinant is $a$. Their $\mathcal O^+$-span therefore contains $a\mathbb Z[\zeta]$ by the adjugate identity and has additive index $|a|^{(p-1)/2}$ by taking the real-field norm of the determinant. This applies to any two distinct color classes using $|a|$.

## An exact certificate for a negative mate form

Normalize $t=1$ by replacing $w_i$ with $w_{ti}$. For each $1\le k\le(p-1)/2$ choose the vector $v_j=A_j+i\sqrt3 B_j$ with
$$
T(x)=p-4\min(x\bmod p,(-x)\bmod p),\qquad
 A_j=7T(kj),\qquad B_j=4T(kj-\lfloor p/4\rfloor).
$$
These integer triangular waves give fixed test vectors for a putative mate's Hermitian Gram matrix. Put
$$
L_s=\sum_j(A_j A_{j+s}+3B_j B_{j+s}),\qquad
I_1=\sum_j(B_j A_{j+1}-A_j B_{j+1}).
$$
The mate's Gram form must be nonnegative on both $v$ and $\bar v$. Its diagonal entries are $p$ and twice its off-diagonal real parts are $p-4-3M(s)$. Its only imaginary entries come from the skew lag and its negative. Expanding on the two vectors and taking the smaller value therefore requires
$$
 pL_0+\sum_{s=1}^{(p-1)/2}(p-4-3M(s))L_s-9|aI_1|\ge0. \tag{3}
$$
A single negative integer certifies exclusion. Passing the tests leaves a profile eligible for the exact join. At 59 all 812 ordered nonconstant profiles above violate (3). The period-11 positive pair below passes every probe.

## Fixed-class search at 53

The parity lemma shows that every single-skew word satisfies binary reality. Thus the [all-real binary kernel](real53_all.md#fixing-the-17-element-class) supplies every possible $F$, including both parity classes of spectral energy. The [sibling observer](skew-lags.cpp) keeps weight-18 masks with at most one failed *integer* lag equation. In its first seven lags it compacts two lists: masks with zero and with one failure so far. A second failure discards a mask. It then tests all remaining lags, emitting signed records `word E F t a`. The zero-skew records have $t=a=0$. It skips reflection-symmetric $E$ since those contribute no single-skew words and are covered separately in the real case. Each retained $E$ has trivial affine stabilizer; the exchanged classes $F,G$ occur once.

A complementary pair with one skew lag contributes two records with equal $|a|$. For each record compute $M(tj)$ at $j=1,\ldots,(p-1)/2$. The common dilation normalizes the skew lag to 1. Changing its representative from $t$ to $-t$ preserves all these agreement counts. Two normalized records give a pair exactly when their profiles sum coordinatewise to $2(h-1)$ and their absolute amplitudes coincide. Exchanging $F,G$ as needed gives opposite signs. The [profile join](skew-lags.py) handles using a profile twice and rechecks all shifts of each returned pair directly.

Run the controls in this directory, with POSIX and C++17.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 -Wall -Wextra skew-lags.cpp -o "$D/skew-lags"
"$D/skew-lags" --selftest
python3 -IB skew-lags.py
"$D/skew-lags" --scan --range 7044:7045 --checkpoint "$D/cut.journal" > "$D/cut.words"
python3 -IB skew-lags.py --join "$D/cut.words"
~~~

For a complete run use `--scan --slice j/K --checkpoint FILE --details` as in the [journal instructions](real53_all.md#replay-and-coverage), with new files for the `single-skew-v1` journal. Recover each shard's stdout with `>` when resuming. Require the same 8,799 cuts, 11,723,100,775 inputs, 60,115 reflection skips, orbit sizes and coverage hashes. The binary, balanced and zero counters must agree with the independent all-real scan once both are complete. The total number of word rows must equal `zero + single`. Join the recovered word streams from every shard.

Five fixed-set controls independently traversed all $2^{25}$ raw convolution masks and counted actual ternary differences at all nonzero lags up to sign. The complete accepted lists agreed. Inputs included positive and negative single-skew records, a transformed witness, the 12-completion real control and an unselected negative. Exact small-period enumeration gives no single-skew records at 5, two at 11 and eight at 17 when each $E$ is reduced by affine maps and the two equal classes exchange. Possible residual $E$-stabilizers are not divided out in these small counts. There is one complementary profile at 11, yielding the words `01112012202` and `02221021101`; there are none at 5 or 17.

At 53, $E=4520253034857473$, $F=335144947550684$ has $(t,a)=(12,2)$; $E=319874132884998$, $F=1205075302105256$ has $(20,-2)$. Their normalized negative mate forms are $-160837795$ at $k=7$ and $-73291363$ at $k=13$, respectively. Default-depth cut 7044 covers 2,053,711 input representatives and yields 67 real words and four single-skew words. The latter all violate (3). Its 71-row output SHA-256 is `2e41b0bb00995dc6792d6e58fd0009b9f08139e70b64839cba2a614f5b748f29`, including after journal resumption.

## Full length-53 result

The [complete audit](skew-lags53-result.json) checks 8,799 cuts and 1,585,428,048,970 balanced assignments, without imposing the individual power ceiling. It recovers exactly the same 224,243 real records as the real-word scan. Among single-lag records, 59,417 have absolute winding 2, 1,174 have 4, ten have 6 and one has 8. The resulting 60,602 distinct profiles have no complementary pair under the normalized join. A reflected deficient class gives real correlations if all windings are even, so contributes no single-lag case. The [broader even-winding test](even-windings53.md) independently rules out a mate for every single-lag row passing the Fourier ceiling. The [archived journals](catalog-bundle.md#verify-the-deposited-run) include both calculations.
