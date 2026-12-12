# A length-53 first-row neighborhood with no unrestricted mate

<!-- digest -->
No normalized length-53 word with an asymmetric deficient set at Hamming distance at most four from any of eight specified first-row seeds has a ternary Legendre mate. There are 66 such words passing the individual Fourier ceiling. The three initial norm tests exclude 65. A [cyclotomic norm test](cyclotomic-norm.md) excludes the last. An independent complete deficient-set search for that row leaves 178 masks at the first split prime and zero at the second. The independent characteristic-three reconstruction also gives zero signed orientations. Under affine maps and color permutations preserving the deficient digit, the 66 Fourier-feasible words account for 363,792 labeled first rows. Unrestricted existence at length 53 remains open. [Complete search receipt](fixed-row-mates-53.txt)
<!-- /digest -->

The first rows come from the eight words in the [length-53 constructive search](nonreal53-search.md#words-and-error-certificates). Take every word of composition $(17,18,18)$ at ordinary Hamming distance at most four from either word of any of its four reported pairs. Keep a word if its deficient set is asymmetric under all cyclic reflections and its physical Fourier energy is at most 108 at every nonprincipal frequency. There are exactly **66 distinct words**. Every one has at least two nonreal lag classes and an odd winding at some lag. Their mates can have any deficient set and any arrangement of the other two colors.

On the changed positions, the directed transitions between distinct colors form a balanced directed multigraph. It decomposes into directed cycles of length two or three. At most four changes therefore consist of no change, one transposition, one three-color cycle, or two disjoint transpositions. The neighborhood enumerator tries each of these cases in both cyclic directions where relevant. Six feasible asymmetric words arise from three-color cycles and 60 from two transpositions. Round each real and imaginary part of a 159th root of unity, after scaling by $10^7$, to the nearest integer. A 128-bit Arb interval certifies each rounding. Each component of a length-53 Fourier sum differs from its integral approximation by at most $53/2$ scaled units. A lower bound above 108 therefore suffices to discard a word. For every retained asymmetric word, the checker separately verifies all exact-energy intervals lie strictly between 0 and 108. After translating the deficient sets to centroid zero, the 66 words belong to distinct orbits under dilation and exchange of digits 1 and 2. Each orbit has size 104 before restoring the 53 translations. [Neighborhood enumerator](fixed-row-mates-neighborhood.cpp) · [Candidate words and norm certificates](fixed-row-mates-data.json)

## Unrestricted mate norm

Write $p=53$, $h=18$, $K=\mathbb Q(\zeta_p,\omega)$ and $K^+$ for its maximal real subfield. If $F,G$ are the indicator polynomials of digits 1 and 2 of a physical cube-root word $Y$, put $P_Y=F+(1+\omega)G$, evaluated at $\zeta_p$. Then $Y=(\omega-1)P_Y$ in $K$. For given first row $X$, a true mate satisfies
$$P_Y\overline{P_Y}=T=(108-X\overline X)/3.$$
Its rational norm must be $n=N_{K^+/\mathbb Q}T$. The checker computes $n$ by evaluating the 52 conjugates in several split residue fields and reconstructing their product by the Chinese remainder theorem. The verified Fourier ceiling gives $0<n\le36^{52}$, and each recorded $n$ is coprime to 159. Three tests exclude 65 words.

1. If $q\mid n$, its multiplicity in an absolute norm from $K$ must be divisible by the order of $q$ modulo 159. Thus a factor $d$ coprime to $n/d$ must satisfy $d=1\bmod159$. A recorded violating divisor excludes 47 words. This certificate works even for a composite divisor.
2. Let $A=N_{K/\mathbb Q(\omega)}P_Y$. Its Eisenstein norm is $n$. Reducing modulo the prime over 53 makes every $\zeta_p$ equal to 1, hence $A\equiv[h(2+\omega)]^{52}=-\omega\bmod53$. For the remaining $n$ the full certified factorization enumerates every possible Eisenstein generator, including its units. Thirteen more words have no representative with the required residue.
3. For the rows reaching this test each $n$ is square-free with all $q\mid n$ splitting completely in $K$. Fix a cube root $w$ and a primitive $p$th root $z$ modulo $q$. Exactly one $j\in\{1,\ldots,52\}$ gives $T(z^j,w)=0$. Its two possible primes for $P_Y$ evaluate $(\zeta_p,\omega)$ at $(z^j,w)$ and $(z^{-j},w^{-1})$. The same choice is required in the projections to the Eisenstein field and the imaginary quadratic field of discriminant $-159$. The latter sends $\sqrt{-159}$ to
   $$(2w+1)\sum_{i=1}^{52}\left(\frac{i}{53}\right)z^{ij},$$
   or its negative. The Gauss sum squares to 53, which is checked modulo each prime. Combining the chosen roots by CRT gives a root $r$ of $-159\bmod n$. Taking $r$ odd, the ideal class is represented up to conjugation by $[n,r,(r^2+159)/(4n)]$. The norm of the principal ideal $(P_Y)$ in the quadratic subfield must be principal, so the reduced form must be $[1,1,40]$. Simultaneously $A$ must satisfy the residue at 53 and its residue at $1-\omega$. For the latter, reducing $P_Y$ gives the signed digit sum $y$. At each primitive frequency $yy^*=-xx^*\bmod3$. Multiplying over the 26 pairs of opposite frequencies gives $\operatorname{Res}(\Phi_{53},y)=\operatorname{Res}(\Phi_{53},x)\bmod3$. This pins $A\bmod(1-\omega)$ directly from the first row. Five more rows have no joint choice. For two of them, each quadratic projection has an admissible orientation by itself. These are `00112110211122102202101020220201010021002221120121120` and `00121110211122102200201020220201010201022211120121120`. Their admissible orientations are disjoint across the two fields. [Quadratic form reduction and earlier defect-norm tests](three-changes53.md) · [Characteristic-three signed norm](ternary-lift.md#the-two-equations-on-signed-digits)

## The surviving first row

The sole row passing all three tests is

```text
00121110211122022200101020221201010021022201120121120
```

It has 13 nonreal displacements up to sign and maximum physical energy between 105.96 and 105.98. Its complementary rational norm factors as
$$91937617\cdot224722029255622923139\cdot34010415475753675006791212216209.$$
All three primes are 1 modulo 159. Two conjugate choices pass both quadratic projections. Each orientation determines at most one normalized mate up to translation. Indeed, two candidate algebraic integers $P_Y$ with the same principal ideal and the same $P_Y\overline{P_Y}$ differ by a unit having absolute value one at every complex embedding. Kronecker's theorem makes this unit a root of unity in $K$, of the form $\pm\omega^a\zeta_p^b$. Multiplying the physical rows by $\omega-1$ in the primitive component shows that the two coefficient lists differ by such a shift and phase and an additive constant. The sets of three symbols each sum to zero, forcing that constant to vanish. The deficient-zero normalization then fixes the phase. The conjugate ideal, if realizable, is realized by conjugate reversal up to a unit. Its [reference approximate pair](nonreal53-search.md) supplied the seed for this experiment; the mate search uses no proximity condition.

### Cyclotomic norm exclusion

The [augmented trace form](cyclotomic-norm.md) gives an exclusion
before assigning any sites of the mate. With $P_X=F_X+(1+\omega)G_X$
formed from the digit 1 and 2 masks of $X$
and $T=36-P_X\overline{P_X}$, take $H=T T^\sigma$, where
$\sigma$ conjugates $\omega$ alone. If a mate exists, then
$W=P_Y P_Y^\sigma$ satisfies $W\overline W=H$ and
$W(1)\equiv18\bmod53$. There are four choices of roots modulo
the three primes up to simultaneous inversion. The [new check](fixed-row-cyclotomic.py)
finds zero unit vectors in all four lattices. It first repeats the
original 66-row norm tests, including the two surviving quadratic
orientations. Run with Python 3.12 and `python-flint==0.9.0`.

~~~sh
python3 -IB fixed-row-cyclotomic.py
~~~

### Independent search by deficient sets

For a potential mate let $B$ be its size-17 deficient set and center it by its unique cyclic translation. Let $E$ be the indicator of the complement of $B$, $x$ the signed first row and $D=x^{\circ2}$. A star reverses exponents, $N(v)=vv^*$. The [two signed-digit equations and their discriminant](ternary-lift.md#two-modular-orientations) give
$$
\Delta=(Dx^*-xD^*)^2+4N(E)\left(144-N(x)-3N(D)-3N(E)\right).
$$
For an actual mate $y$, this is the square $(yE^*+Ey^*)^2$ in the real cyclotomic field. At each primitive $53$rd root $z$ in $\mathbb F_{107}$ its evaluation must therefore be a square or zero. There is one test for each of the 26 pairs $z,z^{-1}$. The rational expression requires no division by a mask evaluation. Since $E(z)=-\sum_{i\in B}z^i$, the mask alone determines $N(E)$ for all tests.

Split $B$ at the fixed interval $[0,26)$, letting $d$ of its sites be in the first half. For each $0\le d\le17$, store the smaller collection of ways of selecting the required positions from either half. Bucket by its first and second position-power sums modulo 53. Stream the other half and visit precisely the bucket giving centroid zero and the required second moment. Check the fourth-moment square condition and then every one of the 26 modular discriminants. The sums of positive and negative powers of $z$ come from precomputed byte-sized pieces of each mask. Every centered deficient set with the prescribed moments has a unique split. This accounts for every possible mate up to its independent cyclic translation. A second, independently implemented direct sum tests the surviving masks at the split prime 743, with both signs of every exponent. Independently, for each mask passing the first prime, the [ternary primitive reconstruction](ternary-lift.py) enumerates its full set of physical orientations passing both modular signed-digit equations and can verify the integer target at every cyclic shift. [Half-set enumerator](fixed-row-mates.cpp) · [Norm and receipt checker](fixed-row-mates.py)

All 18 splits finished. Their raw subset products sum to $\binom{53}{17}=32,308,782,859,535$. Precisely 11,501,880,633 centered masks meet the second moment, and 5,859,441,312 meet the fourth as well. Of these, 178 pass all 26 tests modulo 107. None of the 178 passes all 26 tests modulo 743. Independently, equation (2) in characteristic three gives no physical signed orientation on any of the 178 masks. The two stages of the C++ search took 148.48 user CPU seconds in total. SHA-256 of the [archived split counts and masks](fixed-row-mates-53.txt) is `cd9bfef9f0e901ab8493c0a9562b110f81a712b01c6c9368e7dcac1db76bf49d`.

At length 11 the control starts with the nonreal word `00202111221` and uses split primes 23 and 67. The single surviving mask 265 has exactly the two true mates `02201121012` and `01202122011`; direct enumeration agrees over all 1,050 centered balanced words. For another positive control the same search at $p=17$, using the split prime 103, begins with the known first row `01012212002122101`. Exactly one mask, 73747 in little-endian bit positions, passes the finite-field and moment tests. A separate direct count visits every one of the 336,336 centered balanced second rows, without algebraic filtering, and gives the same two exact mates, `00120112222110210` and `00210221111220120`.

## Replay

Use Python 3.12 with python-flint 0.9.0 for the spectral and norm checks. The C++17 searches each use one thread. The receipt checker uses the Python standard library.

```sh
python fixed-row-mates.py
python fixed-row-mates.py --grid > /tmp/mate-grid
c++ -O3 -std=c++17 fixed-row-mates-neighborhood.cpp -o /tmp/mate-seeds
/tmp/mate-seeds < /tmp/mate-grid > /tmp/mate-seeds.txt
python fixed-row-mates.py --neighborhood /tmp/mate-seeds.txt
c++ -O3 -std=c++17 fixed-row-mates.cpp -o /tmp/mate-masks
/tmp/mate-masks 11 > /tmp/mate11
python fixed-row-mates.py --receipt /tmp/mate11 --period 11
/tmp/mate-masks 17 > /tmp/mate17
python fixed-row-mates.py --receipt /tmp/mate17 --period 17
/tmp/mate-masks 53 > /tmp/mate53
python fixed-row-mates.py --receipt /tmp/mate53 --period 53
```

The optional NumPy cross-check `python fixed-row-mates.py --moments --period 53` builds an independent subset-count table indexed by size and the first, second and fourth power sums. It gives 11,501,880,633 centered masks matching the second moment and 5,859,441,312 matching both moments. The enumerator also accepts inclusive first and last split indices. To test a different normalized first row at period 11, 17 or 53, put `--row DIGITS` after the period and pass the same option to the receipt checker. The checker requires every split exactly once in a complete receipt. The optional `--partial` flag checks the supplied splits only.
