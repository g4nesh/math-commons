# Testing asymmetric primitive-zero differences at length 59

A *difference* here is the sum of the two phase words in characteristic two. Its support is exactly the set of positions where the physical words differ. For a difference vanishing at a primitive 59th root, the [short-code census](primitive-distance-audit.md) and the [reciprocal completion test](reciprocal59-code.md#exact-completion-results) rule out every weight below 15. The catalog contains three asymmetric shapes at weight 15 and five at weight 16, up to affine equivalence, common phase and conjugation. The other primitive factor gives the same tests by dilation.

For each of these eight shapes, fix the orientations of its changes and the deficient letter of the first row. One parameter in a group of order **536,870,913** then leaves at most **eight** possible fillings. The [pilot](asymmetric59-pilot.json) exhausts all phases for one sign assignment per shape and all its compatible deficient letters. The 20 resulting tasks gave 1,187 balanced candidates. All failed at least one original shift equation. The [three complete weight-15 orbits](asymmetric59-results.json) are now excluded. For missing-letter counts 4, 8 and 3, the arithmetic screens exclude 1,407 of 2,184 balanced signs. The remaining 777 tasks covered 417,148,699,401 phases and left 90,279 balanced candidates. For counts 5, 5 and 5, 403 signs each permit three deficient letters. All 1,209 tasks covered 649,076,933,817 phases and left 149,340 balanced candidates. For counts 4, 4 and 7, all 769 remaining tasks covered 412,853,732,097 phases and left 89,292 balanced candidates. Across the three shapes, none of the 328,911 balanced candidates passed the original equations. Together with the reciprocal exclusion, this proves that a nonzero difference vanishing at either primitive factor has at least **16 changed positions**, with no symmetry assumption.

The [first three of five asymmetric weight-16 shapes](asymmetric59-results.json) are excluded as well. Their 2,046, 2,139 and 1,962 tasks leave 79,643, 82,955 and 76,267 balanced candidates respectively. All 238,865 fail an integer lag. The [seven-orbit receipt](asymmetric59-results-through-6.json) also excludes the fourth weight-16 shape, mask index 6. The [migration archive](search-checkpoint.md) supplied 1,190 of its 2,100 tasks. Completing the other 910 and regenerating every input packet gives 1,127,428,917,300 phases across 700 orientations and three deficient letters. Of the 1,197,326 nonzero fillings, 81,515 had the required composition. Each of those failed an integer lag. The final shape, mask index 7, has 757 compatible orientations after the arithmetic screens. Testing all three deficient letters for each orientation gave 2,271 tasks and 1,219,233,843,423 phases. Of 1,295,262 nonzero fillings, 87,926 had the required composition and none passed the shift equations. The [eight-orbit receipt](asymmetric59-results-through-7.json) covers 13,273 tasks across both weights and reproduces the earlier seven orbit digests.

All five asymmetric weight-16 shapes therefore fail after 408,306 balanced candidates in total. The [code census](primitive-distance-audit.md#every-short-primitive-zero-word-up-to-affine-symmetry) lists one further weight-16 shape with conjugate-reflection symmetry, already excluded by the [reciprocal completion](reciprocal59-code.md#exact-completion-results). This excludes every primitive-zero difference through weight 16.

At weight 17 the census gives two reciprocal and 26 asymmetric shapes per primitive factor. The reciprocal completion excludes the first two. Every weight-17 word has [nonzero principal sum](primitive-zero-extension59.md). The [extended weight-18 calculation](primitive-zero-extended18.md) forces 14 common sites of each color, leaving 7,592 orientations per shape and at most two fillings per phase. The [weight-17 screen](asymmetric59-weight17.md) eliminates 126,194 of the resulting 197,392 tasks. The [completed enumeration](asymmetric59-weight17.md#completed-shapes) excludes the remaining 71,198 tasks. This accounts for every weight through 17. The [weight-18 completion](asymmetric59-weight18.md#the-rank-29-bound) and [reciprocal calculation](reciprocal59-code.md#exact-completion-results) raise the minimum to **19 changed positions** for either choice of deficit alignment.

## From the actual roots to two finite fields

When one word is translated and phase-rotated against the other, the resulting difference can have a primitive zero at 0, 1 or 2 alignments. The [projective census](singular59-census.md) excludes all 177 alignments simultaneously giving a primitive zero. The two primitive factors cannot supply the same alignment. [Proof and circulant ranks](primitive-zero-alignments59.md)

Write $X,Y$ for the phase rows, $m$ for the physical missing cube root at each change and zero elsewhere, and $A$ for $m$ restricted to the changes with negative orientation. On a positive change the ordered letters are $(m\omega,m\omega^2)$, and on a negative change they are interchanged. Let $T$ be their common root on each unchanged site, zero elsewhere. Thus $X+Y=2T-m$ and $X-Y=(\omega-\omega^2)(m-2A)$. In the cyclic ring with $J=1+\cdots+Z^{58}$ the ordinary pair equations imply
\[
 (2T-m)(2T-m)^\dagger+3(m-2A)(m-2A)^\dagger=240-4J.
\]
The dagger reverses positions and conjugates the roots. Swapping the rows permits fixing the first sign positive. For each of the three possible deficient letters, the changed letters determine whether completions to the required counts $(19,20,20)$ are possible and the precise common-letter totals.

In $\mathbb F_2[z]/(\Phi_{59})$, put $\theta=\sum_{j\in Q}z^j$, where $Q$ is the set of nonzero squares modulo 59. The order of 2 modulo 59 is 58. We identify $\omega$ modulo two with $\theta$. For a word $U$, write $U_0$ and $U_1$ for its values at $z$ and $z^2$ with this same coefficient embedding. These two evaluations represent the two primitive factors over $\mathbb F_4$. The field involution $\sigma(v)=v^{2^{29}}$ both inverts the positional root and conjugates the coefficients. Our input masks have $m_0=0$ and $m_1\ne0$ in characteristic two.

At the second factor, expand the physical identity through its first nontrivial binary digit. Equivalently, expand $XX^\dagger+YY^\dagger$ modulo two. This gives the linear equation
\[
  T_1\sigma(m_1)+m_1\sigma(T_1)=A_1\sigma(m_1)+m_1\sigma(A_1).
\]
At the first factor, the evaluations of both $2T-m$ and $m-2A$ are divisible by two in the unramified integer ring. Divide the identity there by four before reducing modulo two. With $\mu=(m(z)/2)\bmod 2$ and $a=\mu+A_0$ this gives
\[
 (T_0+\mu)\sigma(T_0+\mu)=a\sigma(a).
\]
Here $240/4=60$ is even and $J(z)=0$. The quadratic period in the integer cyclotomic ring satisfies $\theta^2+\theta+15=0$. Its lift $\theta+2$ solves $u^2+u+1=0\bmod4$ and reduces to the chosen cubic root. Thus $\mu$ can be read by evaluating the actual coefficients modulo four in the basis $1,z,\ldots,z^{57}$, checking every coefficient is even, and dividing by two.

When $a\ne0$ the solutions are $T_0=\mu+a v$, with $v\sigma(v)=1$. This norm-one group has $2^{29}+1=3\cdot59\cdot3{,}033{,}169$ elements. For $a=0$ the only possible value is $T_0=\mu$. On the eight masks here, $\mu$ lies outside the binary span of the supported terms $m_jz^j$. This directly verifies $a\ne0$ for every orientation. All these divisions take place in the indicated field or in its unramified integer lift.

## Recover the fillings for each phase

Each of the $59-w$ free sites supplies two binary coordinates for its four-element-field letter. Impose the equation at $z^2$, the specified value at $z$, and $T(1)$ modulo two from the common-letter totals. All three conditions are binary linear for fixed signs and $v$. Exact elimination gives the following ranks in the [published order of masks](asymmetric59-lift.py).

| Weight | Mask indices | Unknown bits | Ranks | Maximum fillings per phase |
|---:|---|---:|---|---|
| 15 | 0, 1, 2 | 88 | 86, 85, 86 | 4, 8, 4 |
| 16 | 3, 4, 5, 6, 7 | 86 | 84, 83, 85, 84, 84 | 4, 8, 2, 4, 4 |

The [phase enumerator](asymmetric59-lift.cpp) rejects inconsistent right sides, tries every null-space choice, requires nonzero letters and checks their integer composition. It then counts the directed differences at all 58 nonzero shifts. Two independent traversals visit the norm-one group. The first uses a generator whose order and minimal-polynomial basis are checked, updating one phase at a time. The second visits its cosets modulo the order-59 subgroup generated by $z$. For a binary linear functional $\ell$ and a representative $v=\sum_j v_jz^j$, its bits on the entire coset are $\ell(vz^s)=\sum_jv_j\ell(z^{j+s})$. The program computes these as a cyclic polynomial product, in parallel across the 59 positions. The full period-59 pilot produced identical counts in both traversals. The [length-11 controls](asymmetric59-controls.py) enumerate the common letters directly and test the original integer residual modulo four and two at the appropriate roots. They include two genuine pairs.

## Arithmetic screen for every sign

Set $K=\mathbb Q(\zeta_{177})$, $F=K^+$ and $\delta=m-2A$. At a nonprincipal frequency, $\alpha=(X+Y)/(\omega-\omega^2)$ is integral because every letter reduces to 1 modulo $1-\omega$ and $J$ vanishes. Its relative norm must be $h=80-\delta\bar\delta$. Every real conjugate of $h$ must be nonnegative. The [arithmetic verifier](asymmetric59-norm.py) uses rationally certified rounded cosines and an explicit accumulated error bound at all 58 frequencies. It recovers $n=N_{F/\mathbb Q}(h)$ by exact Chinese remaindering. The modulus exceeds twice $\max(80,w^2-80)^{58}$. Each auxiliary prime is checked by trial division and each root by its order.

An actual pair would give $n=N_{K/\mathbb Q}(\alpha)$. For $q\nmid177$, the residue degree of $q$ in $K$ is its order modulo 177 and divides $v_q(n)$. Consequently if $u\mid n$, $\gcd(u,n/u)=\gcd(u,177)=1$, then $u\equiv1\bmod177$. Every archived divisor is checked directly against the recomputed integer. The [receipt](asymmetric59-norm-receipt.json) uses no assumption about unfactored cofactors.

| Weight | Balanced sign assignments up to exchange | Rejected by real power | Additional coprime divisor exclusions | Signs for digit completion |
|---:|---:|---:|---:|---:|
| 15 | 5,494 | 1,074 | 2,471 | 1,949 |
| 16 | 10,920 | 3,219 | 4,195 | 3,506 |

## Replay

Use a C++17 compiler and standard Python for the phase calculation. The batched integer norm verifier additionally uses NumPy for fixed-width matrix arithmetic. All modular products in those matrices fit in signed 64 bits and the final Chinese remainder calculation uses Python integers.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 asymmetric59-lift.cpp -o "$D/phase"
python3 -IB asymmetric59-lift.py
python3 -IB asymmetric59-controls.py "$D/phase" --pilot
python3 -IB asymmetric59-norm.py --frontier "$D/frontier.json"
python3 -IB asymmetric59-sweep.py "$D/phase" "$D/frontier.json" "$D/tasks" --orbits 0 1 2 3 4 5
python3 -IB asymmetric59-receipt.py "$D/frontier.json" "$D/tasks" --compare asymmetric59-results.json --packets
python3 -IB asymmetric59-sweep.py "$D/phase" "$D/frontier.json" "$D/tasks" --orbits 6
python3 -IB asymmetric59-receipt.py "$D/frontier.json" "$D/tasks" --compare asymmetric59-results-through-6.json --packets
python3 -IB asymmetric59-sweep.py "$D/phase" "$D/frontier.json" "$D/tasks" --orbits 7
python3 -IB asymmetric59-receipt.py "$D/frontier.json" "$D/tasks" --compare asymmetric59-results-through-7.json --packets
~~~

The sweep saves one atomic receipt per mask, orientation and compatible deficient letter. Repeating the command validates existing receipts before continuing. Use separate shard indices such as `--shard 0/6` through `--shard 5/6` for parallel coverage. The [receipt checker](asymmetric59-receipt.py) derives every compatible task for each claimed orbit, regenerates the packets with `--packets` and compares the ordered digest of counts and solutions across machines. To regenerate all five asymmetric weight-16 shapes together, select `--orbits 3 4 5 6 7` in the sweep. With python-flint and NumPy installed, add `--resultant-controls` to the norm verifier to compare CRT values with rational polynomial resultants.
