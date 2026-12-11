# Binary norm-one quotients at period 59

This census covers binary masks $U$ satisfying $UU^*=1$ in $\mathbb F_2[Z]/(Z^{59}-1)$, where $U^*(Z)=U(Z^{-1})$. The table counts the subgroup complement consisting of elements whose order contains the prime $3{,}033{,}169$. These operators have **13 to 45 nonzero coefficients**, with weight congruent to 1 modulo 4. There are three additional rotation classes, represented by 1 and the two nonzero quadratic period masks.

The [projective census](singular59-census.md) has excluded the singular branch that originally motivated the [binary quotient](primitive-zero-color-quotient59.md). The enumeration also applies to unit rows. The [quaternary search](hermitian59.md) shows that every minimum nonmonomial Hermitian unit at 59 is binary up to a scalar. The [one-alignment calculation](one-alignment59.md) uses the full subgroup complement to specify the other primitive value. Realization by actual pairs remains open.

| Weight | Rotation classes | Affine classes |
|---:|---:|---:|
| 13 | 232 | 4 |
| 17 | 17,690 | 305 |
| 21 | 323,756 | 5,582 |
| 25 | 1,918,756 | 33,082 |
| 29 | 3,731,082 | 64,329 |
| 33 | 2,495,044 | 43,018 |
| 37 | 572,054 | 9,863 |
| 41 | 39,962 | 689 |
| 45 | 928 | 16 |

At the minimum weight there are 13,688 labeled masks in four affine classes. The following support sets use sites 0 through 58. Each representative minimizes the binary mask integer over all shifts and nonzero multipliers. The [complete receipt](binary-unitary-census59.txt) also records the three excluded rotation classes.

| Mask integer | Support |
|---:|---|
| 42147678219 | 0, 1, 3, 11, 15, 17, 20, 21, 28, 30, 31, 32, 35 |
| 152950555145 | 0, 3, 9, 14, 20, 23, 26, 27, 28, 31, 32, 33, 37 |
| 558568772617 | 0, 3, 10, 12, 16, 17, 19, 22, 24, 26, 27, 33, 39 |
| 562658353245 | 0, 2, 3, 4, 6, 13, 16, 18, 19, 24, 32, 33, 39 |

## One representative per rotation

The binary ring is a product of $\mathbb F_2$ and $K=\mathbb F_{2^{58}}$ because 2 has multiplicative order 58 modulo 59. A unitary mask has principal value 1 and primitive value $u$ satisfying $u^{2^{29}+1}=1$. Indeed $2^{29}=-1\bmod 59$, so inversion of the root induces the nontrivial automorphism of $K/\mathbb F_{2^{29}}$. Conversely each such $u$ has a unique binary lift of odd weight. The resulting group is cyclic of order $3\cdot59\cdot3{,}033{,}169$.

Rotations multiply the word by powers of $Z$. They form the subgroup of order 59. Since its order is coprime to $n=3\cdot3{,}033{,}169$, for a generator $g$ the $n$ powers of $g^{59}$ contain each rotation class exactly once. Exactly three have order dividing three. Their rotation classes contain 1 and the indicators of the nonzero quadratic residues and nonresidues. The remaining $9{,}099{,}504$ representatives have order divisible by $3{,}033{,}169$, which is exactly the order condition used in the table. Each has 58 distinct multiplier images modulo rotation: the multipliers are the powers of 2, squaring acts on the subgroup by doubling the exponent, and the order of 2 modulo $3{,}033{,}169$ is 58. This last order divides 58, does not divide 29 since $2^{29}=-1$ there, and exceeds 2. The full affine action therefore has $156{,}888$ eligible classes.

Two simple bounds check the extreme bins. Every nonzero directed difference count within the support is even since $UU^*=1$. Each unordered pair of sites belongs to one of the 29 lag classes modulo sign, so $\binom{|U|}{2}$ is even. The odd weight must be $1\bmod 4$. For the binary complement $C=J+U$, where $J=1+Z+\cdots+Z^{58}$, multiplication gives $CC^*=J+1$. Every nonzero lag now has odd intersection count. Consequently $\binom{|C|}{2}\ge29$ and $|C|=2\bmod4$, giving $|C|\ge10$ and $|U|\le49$.

## An independent check on the total weight

Let $q=2^{29}$ and $T$ be the norm-one subgroup in $K^\times$. Binary Fourier inversion gives the coefficient at site 0 of $U$ as $1+\operatorname{Tr}_{K/\mathbb F_2}(u)$: the 58 nonprincipal Fourier coefficients are the Frobenius conjugates of $u$. Thus the sum of the weights over rotation representatives equals the number of $u\in T$ with absolute trace zero.

Put $\chi(s)=(-1)^{\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(s)}$ and $K_m=\sum_{s\in\mathbb F_q^\times}\chi(s+1/s)$ for $q=2^m$. The map $u\mapsto s=u+u^{-1}$ takes 1 to zero. For $s\ne0$ the polynomial $u^2+su+1$ has its two roots outside $\mathbb F_q$ precisely when $\operatorname{Tr}(1/s)=1$, by the quadratic trace criterion. In that case the roots are conjugate and have norm one. Summing $\chi(s)$ with these multiplicities gives $1+\sum_{s\ne0}\chi(s)(1-\chi(1/s))=-K_m$. The predicted weight sum is $(q+1-K_m)/2$.

The elliptic curve $y^2+xy=x^3+1$ over $\mathbb F_2$ has $q+1+K_m$ points over $\mathbb F_q$: for each nonzero $x$ divide by $x^2$ and use $\operatorname{Tr}(1/x^2)=\operatorname{Tr}(1/x)$; there is one point at $x=0$ and one at infinity. It has four points over $\mathbb F_2$, so its Frobenius polynomial is $t^2+t+2$. The elliptic-curve point-count formula gives $K_0=-2$, $K_1=1$ and $K_m=-K_{m-1}-2K_{m-2}$. At $m=29$ this yields $K_{29}=-40{,}309$ and total weight $268{,}455{,}611$.

## Replay

The [enumerator](binary-unitary-census59.cpp) computes the distribution by two routes. In the cyclic ring it constructs a generator as $v/v^*$ and multiplies by the fixed step using byte tables of rotated masks. In the primitive field it takes a generator of the form $v^{q-1}$ and uses polynomial multiplication modulo $\Phi_{59}$ for each step. Each candidate generator is checked at the full order and the quotient by each distinct prime factor. The field traversal lifts the resulting residue to its odd-weight representative by adding $J$ when necessary.

The [checker](binary-unitary-census59.py) compares the two outputs, including the minimum classes. At 11 and 19 it also checks every binary mask by literal cyclic intersections, forms the rotation and affine classes directly, and compares the full small distributions. At 59 it checks the total group sizes, high-order affine multiplicities, literal autocorrelations and canonicalization of the minimum masks, and the elliptic-curve weight sum.

~~~sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic binary-unitary-census59.cpp -o /tmp/units59
python3 -IB binary-unitary-census59.py /tmp/units59 --compare binary-unitary-census59.txt
~~~
