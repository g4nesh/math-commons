# Four exceptional lag pairs in the quadratic-character case at 59

Suppose the winding is twice the quadratic character, up to sign.
In the [notation of the agreement bound](character-winding59.md)
consider $Q=4$, the smallest value left by that bound.
As the 29 entries sum to zero, the only possibility has two $+1$
and two $-1$. This means two pairs of lags with 21 agreements, two
with 17, and all others with 19. The other row exchanges 17 and 21.

**Partial result.** Of 2,457 orbits, 2,292 are excluded and 165 remain open.

## Counting patterns

Write each nonzero lag up to sign as an integer from 1 through 29.
Choose four sites and partition them into two doubletons, without
ordering the doubletons since we can exchange rows. Dilation acts
freely on the resulting $3\binom{29}4=71,253$ patterns. The group
modulo reversal has order 29 and is transitive on the sites, so a
nonidentity element cannot preserve a four-element subset. Thus
there are **2,457** orbits. Sort each doubleton, then the two
doubletons, and take the lexicographically first tuple over all
dilations. Conjugating the alphabet if necessary restores the
winding to $2\chi$ in the tested row.

The [checker](character-four59.py) makes each full orbit and checks
disjointness. For the tuple $(i,j,k,l)$ write
$A=C_i+C_j-C_k-C_l$, where $C_s(Z)=Z^s+Z^{-s}$. Both signs of $A$
must be possible for single rows. The [cosine enclosures](one-split-spectrum.py)
with error below $2^{-36}$ for each of the four terms give strict
comparisons to $20-\sqrt{177}$ for the maximum absolute value on
primitive roots. Failures are independent of sign.

## Replaying each exclusion

For a record with sign $\epsilon$, compute the required norm of
that row by pairing the opposite conjugates,
\[
       n=\prod_{h=1}^{29}\big((20+\epsilon A(\zeta^h))^2-177\big).
\]
The factors come from powers divided by 3, each in $[0,40]$.
The checker works modulo the [split primes](reciprocal59-norm.py)
and verifies that their product exceeds $40^{58}$ before recovering
the nonnegative integer by CRT. For two controls with opposite
signs, the Newton power sums give the same integers.

Each [record](character-four59.json) contains the tuple, the sign,
and either a coprime divisor or split factors with counts of choices
left after the successive [relative norm tests](character-winding59.md#keeping-the-same-prime-choices-in-two-fields).
For the split factors the checker proves primality before using
the listed Eisenstein generators. Only the first failed test is
counted for each orbit. For a record with surviving choices, the
[cyclotomic norm test](cyclotomic-norm.md) checks all reciprocal
choices without using the quadratic-field restrictions.

| Reason for exclusion | Orbits |
|---|---:|
| Power bound | 720 |
| Coprime divisor | 1,322 |
| Eisenstein residue at 59 | 154 |
| Further residue at 3 | 47 |
| Imaginary quadratic lattice | 47 |
| Cyclotomic norm | 2 |

The checker recomputes the complement of these orbits and compares
it to the sorted list in the records. Run with Python 3.12 and
`python-flint==0.9.0`.

~~~sh
python3 -IB character-four59.py --controls
~~~
