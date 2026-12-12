# When a color match forces a quotient with two coefficient values

At either **53 or 59**, reduce the two rows modulo two and rotate each alphabet so the deficient letter is 1. Write $X,Y$ for the resulting polynomials in $\mathbb F_4[Z]/(Z^p-1)$. Both are units by the [even-winding exclusion at 53](even-windings53.md) and the [singular-row exclusion at 59](singular59-census.md). Consider both quotients
\[
                 U=Y/X,\qquad W=Y^\dagger/X,
\]
where dagger conjugates and reverses the coefficients. The alignment of the first row stays fixed.

For a binary color mask $A$, compare its overlap parities using $AA^*$ modulo $J=1+Z+\cdots+Z^{p-1}$, where star reverses the sites. For every pair of letters $\lambda$ in the first word and $\mu$ in the second, the corresponding masks have equal primitive norms **if and only if** at least one of the following rules selects the pair. Count zero as a coefficient value if it occurs.

| Quotient | Condition on its coefficients | Selected letter of the second word |
|---|---|---|
| $U$ | Exactly two values $a,b$ | $\mu=(a+b)\lambda$ |
| $W$ | Exactly two values $c,d$ | $\mu=((c+d)\lambda)^2$ |

Every qualifying quotient gives three matches. The two permutations have opposite parity and coincide at exactly one letter. Thus there are zero, three or five matches among the nine comparisons.

Any match forces the [same first exponent](power-orders.md) at which a convolution power uses at most two values in each row. There are five matches exactly when this common exponent is also the first binary power of the reduced autocorrelation.

At **53**, a single match anywhere forces the deficient masks to have the same overlap parities at every lag. Equivalently, at least one of $U,W$ is binary. Every two-valued quotient in the table is binary in this normalization.

At **59**, the reduced equations also allow a two-valued quotient with full support. In that case the rule for that quotient pairs the deficient letter with a majority letter. A single common primitive norm therefore forces at least one of the two orientations to have quotient weight in
\[
                 \{13,17,21,25,29,33,37,41,45,59\}.
\]
The nine sparse weights are from the [binary group enumeration](binary-unitary-census59.md), including weight 29 for the two additional nonmonomial classes of low order. Monomials have weight one and are [excluded](affine59-search.md). Existence of physical Legendre pairs remains open at both lengths.

For ratios of two colors **in the same word**, the [subfield calculation](color-ratio53.md) forces full binary degree at 53 and also at 59 when a winding is odd.

With an odd winding, one primitive norm match is equivalent to a [comparison of color ratios](color-ratio-multipliers.md#why-an-exceptional-match-is-unique) at multiplier $1$ or $-1$.

## Recovering the coefficient values

For any polynomial $Q$, use $\overline Q$ for coefficient conjugation and put $T_Q=QQ^*$. The pair equations give $H=XX^\dagger=YY^\dagger$. The [two-root argument](color-norms59.md#two-roots-determine-the-possibilities) applies without change at a chosen primitive root $z$ at either length. The compared roots for the first color are $\lambda T_X(z)$ and $\lambda^{-1}\overline{T_X}(z)$. For the second they are $\mu T_Y(z)$ and $\mu^{-1}\overline{T_Y}(z)$. Both products are $H(z)\overline H(z)\ne0$ and equality of color norms makes the two sums equal.

There is a useful way to pass from $z$ to the other primitive factor even when $z^{-1}$ is in the same factor. Whichever two roots agree at $z$, their respective partners also agree by cancellation in the common product. Each partner is obtained by conjugating the **coefficients** of its polynomial. Squaring that second equality gives the first equality at $z^2$, since $\overline Q(z)^2=Q(z^2)$. At both target primes 2 generates the nonzero residues, so $z,z^2$ represent the two fourth-power orbits.

Consequently the first matching gives $T_Y=\eta T_X$ at both primitive components with $\eta=\lambda/\mu$. For the other matching replace $Y$ by $Y^\dagger$ and $\mu$ by $\mu^2$. In the first case $UU^*=\eta$ at the primitive components. Since $UU^\dagger=1$, this is equivalent to $U=\eta\overline U$ there. Hence for $V=\eta U$ the polynomial $V+\overline V$ is a constant multiple of $J$. All its coefficients are the same bit. For the bit 0 the coefficients of $V$ lie in $\{0,1\}$, and for the bit 1 they lie in $\{\omega,\omega^2\}$. Both possible values occur, as a constant word is not a unit. Thus the two values of $U$ sum to $1/\eta$.

Conversely, if the values are $a,b$, take $\eta=1/(a+b)$. The two values of $\eta U$ differ by 1 and have the same binary trace. The argument reverses to give $T_Y=\eta T_X$ on the primitive part. The rule for the letters now follows from the equality of both roots. Conjugate reversal gives the second rule.

## Why the deficient mask suffices at 53

Two equal primitive norms differ in the full binary ring by zero or $J$. The latter case occurs exactly for different size parities, by the lag-zero coefficient. With 26 nonzero lags up to sign, either choice leaves the sum of those 26 overlap parities unchanged. But the sum counts the unordered pairs within the color. For sizes 17 and 18 the counts are 136 and 153, of opposite parity. A norm match cannot cross the two sizes.

Any successful rule must therefore send the deficient letter 1 to 1. The two values sum to 1. The principal value of each quotient is 1 since each normalized word has 1 as its sole letter of odd multiplicity. The period is odd, so the principal value is one of the two coefficients. The other coefficient is 0. Conversely a binary quotient selects the deficient mask. Its equal size means the match holds before reducing modulo $J$.

At 59 there are 29 lags up to sign and the same argument permits different sizes. A quotient taking two nonzero values has one value equal to 1 and cannot send 1 to 1 by its own rule. Multiplying by the reciprocal of the sum of the values gives a word with coefficients $\omega,\omega^2$. Adding an appropriate scalar multiple of $J$ makes it binary of odd weight with the same primitive values. This lift is unitary because the primitive norms did not change and the principal value is 1.

## Translated or reflected colors

Across the nine choices of colors, there is [at most one actual match](one-color-match.md) by translation or reflection, even when several pairs have equal primitive norms.

A translation between masks is incompatible with the first rule for that pair of labels. Indeed $V=\eta U$ is binary at the primitive components and carries the chosen first mask there to the chosen second one. This follows directly from the [indicator formula](color-norms59.md#two-roots-determine-the-possibilities), since conjugating the coefficients fixes $V$. A nonempty proper binary mask cannot vanish at a primitive root, because the order of 2 is $p-1$ at both primes. Cancellation would make $V$ a shift on both primitive factors. Lifting to all sites could add only a constant, which must be zero as every nonzero constant would produce a zero letter. The resulting shifted phase copies are impossible. Applying the same argument to the adjoint orientation shows a reflection cannot use the second rule.

In particular, at 53 any translated color match forces $W$ to be binary and any reflected color match forces $U$ to be binary after normalization. The latter must relate corresponding letters. At 59 these implications hold with two coefficient values in place of binary coefficients.

## Direct controls

The [checker](color-quotient.py) computes both quotients by inversion and convolution. It compares the rule against the ordinary binary overlap parities of the nine pairs of masks. At 5 and 11 it centers the deficient mask and compares every pair of balanced unit words with equal autocorrelation modulo two. At 5 the four comparisons each give five matches. At 11 the totals are 520, 1,805 and 240 comparisons giving zero, three and five matches, respectively.

For explicit controls at the target lengths, let $X$ have letter 3 on the marked mask, letter 1 on the deficient mask and letter 2 elsewhere, encoding $\omega,\omega^2$ as 2 and 3. For binary $V$ listed below, form $Y=UX$ by quaternary cyclic convolution.

| Period | Marked mask | Deficient mask | $V$ | $U$ |
|---:|---:|---:|---:|---|
| 53 | 8980810975675902 | 534735361 | 81536280954894 | $V$ |
| 59 | 574773001955313150 | 133078432256 | 42147678219 | $V$ |
| 59 | 574773001955313150 | 64147036673 | 42147678219 | $\omega^2(V+\omega^2 J)$ |

All three examples have the required compositions and equal autocorrelations modulo two. The first two give only the three corresponding matches. In the third $U$ takes values $1,\omega$ and the matches in numerical encoding are $(1,3),(2,1),(3,2)$. Thus the third example has a match but no deficient-to-deficient match. The checker also treats the conjugate reversal of each output. These controls concern the reduced equations only.

~~~sh
python3 -IB color-quotient.py
~~~
