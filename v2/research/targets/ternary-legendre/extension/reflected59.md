# Reflected color classes for minimum-weight quotients at period 59

The [minimum quotient calculation](hermitian59.md) supplies four binary masks up to shifts, dilations and scalar multiplication. Here a reflection means a symmetry **within a single color of one row**. A [reflection taking a color to the other row](color-norms59.md) is a separate condition.

**If the quotient has weight 13, every color of either row has trivial affine stabilizer.** The [19-site inventory](reflected59-inventory-19.json) gives 197,336 cases after the input and output checks. All have been tested. The [20-site inventory](reflected59-inventory-20.json) gives 1,551,823 majority-color cases. The [majority-color results](#majority-color-results) exclude all of them.

## Marking a color

Remove the shift and phase of the quotient from the second row, and dilate both rows to select a binary mask $U$. In the characteristic-two cyclic ring $Y=UX$. Binary convolution by $U$ maps each color indicator to the corresponding indicator. Indeed the three image masks sum to $J$, since $U$ has odd weight. If they were all present at a site, their three field letters would sum to zero. Physicality therefore forces the three masks to be disjoint. Their weight parities are preserved, and the unique odd class has size 19 in each row.

It suffices to mark the first row. Interchanging the rows replaces $U$ by $U^*$, in the same affine orbit. Simultaneous phase rotations and conjugation give all letter permutations and preserve the binary quotient. Give the marked letter digit 0. When it has size 20, name the deficient letter 1. When it has size 19, the other letters can still be exchanged.

A common translation puts the reflection center at zero. The marked mask $A$ is then a union of antipodal pairs from the 29 available, plus zero exactly when its size $k$ is odd. Require the binary convolution $B=UA$ to have size $k$. When $k=19$ also require the negative sum of the [centered position-square sums](ternary-lift.md#centered-moments-of-the-deficient-masks) of $A,B$ to be zero or a square modulo 59. Centering the masks independently is used only to compute this moment.

| $U$ | 19-site images of size 19 | After moment test | Dimension 21 | 20-site images of size 20 | Dimension 20 in this family |
|---:|---:|---:|---:|---:|---:|
| 42147678219 | 97,283 | 49,332 | 1 | 387,416 | 3 |
| 152950555145 | 97,161 | 49,436 | 0 | 387,872 | 6 |
| 558568772617 | 96,767 | 49,213 | 1 | 387,547 | 7 |
| 562658353245 | 97,513 | 49,355 | 0 | 388,988 | 9 |

Each support starts with $\binom{29}{9}=10{,}015{,}005$ deficient masks and $\binom{29}{10}=20{,}030{,}010$ majority masks. The [solver](reflected59.cpp) generates fixed-weight subsets in increasing binary order. A [second implementation](reflected59-audit.cpp) takes all subsets of two intervals of 14 and 15 pairs, joining complementary sizes. They agree on all admitted masks, their images and the moment for each deficient case.

## Physical completion

Write $F$ for the digit-1 mask and $G=UF$. Require $F$ to avoid $A$, $G$ to avoid $B$, and both second colors to have size $39-k$. The two digit-2 masks are then their respective complements outside the marked colors. When $k=19$, exchange digits 1 and 2 to make $F$ omit the first site outside $A$. Thus exactly 39 sites remain available for $F$ in either family.

Project each column $Z^jU$ at an available site onto $B$. Appending a parity bit of 1 to each column accounts for the required parity of $39-k$. The target is zero on $B$ and $39-k\bmod2$ on the parity coordinate. Since $UU^*=1$, the sum of the $k$ projected rows is zero by $\langle UF,B\rangle=\langle F,A\rangle=0$ modulo two. The resulting dimension is at least $39-k$. Column elimination and independent row elimination agree on the dimension and consistency of each system. Every system is consistent. The table lists the only cases above the lower bound. The two families respectively require 206,923,890,688 and 813,615,284,224 assignments.

For each kernel translate, check the sizes of $F,G$ and then the directed lag counts. The target at every nonzero shift is $(38,40,40)$. To count disagreements, take the union of the changes in membership of the first and second masks. For the skew check, count transitions $0\to1$ minus $1\to0$ across the two rows. The difference is the same for each cyclically consecutive pair of digits because the transition table has equal row and column marginals. Thus zero skew and 80 disagreements suffice. Negating a shift interchanges the two directed counts, so 29 tests suffice. The worker checks any exact witness literally at all 58 shifts and pauses for review.

## Complete deficient-color result

The [completion receipt](reflected59-19.json) covers all four support classes. Each of the 197,336 systems contributes exactly the number of assignments predicted by its dimension. The following columns count assignments surviving the indicated tests in order.

| Support | Assignments | Correct sizes in both rows | Through lag 8 | Through lag 9 | Through lag 10 |
|---:|---:|---:|---:|---:|---:|
| 42147678219 | 51,729,399,808 | 6,504,780,362 | 9 | 1 | 0 |
| 152950555145 | 51,837,403,136 | 6,518,579,414 | 7 | 0 | 0 |
| 558568772617 | 51,604,619,264 | 6,489,051,927 | 10 | 0 | 0 |
| 562658353245 | 51,752,468,480 | 6,507,513,270 | 7 | 0 | 0 |
| **Total** | **206,923,890,688** | **26,019,924,973** | **33** | **1** | **0** |

The [finalist checker](reflected59-finalists.py) reads each ordered stream, checks it against the inventory, recomputes all totals and digests, then selects every mask with any filling through lag 8. It repeats these systems by joining two lists of unrestricted assignments. The [selected cases](reflected59-19-finalists.json) permit this second check without the large work directory. The one filling that passed the first nine lags failed at lag 10. A pair would pass all 29, so the deficient-color exclusion follows. This applies to either row by the normalization above.

## Majority-color results

The [majority receipt](reflected59-20.json) covers all 1,551,823 systems. The independent join checks all [97 masks](reflected59-20-finalists.json) with a filling through lag 8. The seven fillings reaching lag 9 fail at lag 10. This excludes a reflected majority color for every representative.

| Support | Assignments | Correct sizes in both rows | Through lag 8 | Through lag 9 | Through lag 10 |
|---:|---:|---:|---:|---:|---:|
| 42147678219 | 203,119,132,672 | 25,539,051,964 | 22 | 2 | 0 |
| 152950555145 | 203,359,780,864 | 25,570,578,356 | 23 | 1 | 0 |
| 558568772617 | 203,189,911,552 | 25,547,754,044 | 30 | 4 | 0 |
| 562658353245 | 203,946,459,136 | 25,642,322,798 | 22 | 0 | 0 |
| **Total** | **813,615,284,224** | **102,299,707,162** | **97** | **7** | **0** |

## Affine stabilizers

A nontrivial translation has a single orbit, so it cannot preserve a color of size 19 or 20. Any affine map with multiplier different from 1 has a unique fixed point. With that point as origin it acts by multiplication. A multiplier of even order has a power equal to $-1$, which would give a reflection preserving the same color. The only remaining nontrivial order divides 58 and is odd, hence is 29. Its orbits have sizes 1, 29 and 29, and no union has size 19 or 20. This proves the stabilizer claim.

## Checks and reproduction

The [expanded control](reflected59-control.py) takes the first and last eight masks per list and every excess-dimension system. It splits the 39 positions into sets of 19 and 20, matches all pairs of subsets by the forbidden output positions and counts digit transitions directly. All 32 counters agree with the kernel method on each of [155 cases](reflected59-control.json). Among 131,072,000 assignments, 16,478,296 have the right sizes in both rows. Fourteen pass the first five lags and none passes the sixth. These samples are included in full runs.

The [short checker](reflected59-check.py) checks source digests, inventory totals, sampled images, dimensions and the implied assignment totals. The following commands regenerate the inventories and controls from this directory.

~~~sh
set -eu
python3 -IB reflected59-check.py
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt reflected59.cpp -o "$D/solve"
c++ -O3 -std=c++17 -mpopcnt reflected59-audit.cpp -o "$D/check"
for k in 19 20
do
    python3 -IB reflected59.py "$D/cases" "$k" --solver "$D/solve" --audit "$D/check" \
        --prepare --compare "reflected59-inventory-$k.json"
done
python3 -IB reflected59-control.py "$D/cases" "$D/solve" "$D/check" --compare reflected59-control.json
~~~

To check the deficient-color result and rejoin the selected masks, use the checker and the binary built above. The last two commands run the full enumeration and repeat the selection directly from it.

~~~sh
python3 -IB reflected59-check.py reflected59-19.json
python3 -IB reflected59-finalists.py reflected59-19.json "$D/check" --compare reflected59-19-finalists.json
python3 -IB reflected59.py "$D/cases" 19 --solver "$D/solve" --audit "$D/check" --compare reflected59-19.json
python3 -IB reflected59-finalists.py reflected59-19.json "$D/check" --work "$D/cases" --compare reflected59-19-finalists.json
~~~

To replay all majority-color systems, use the same directory.

~~~sh
python3 -IB reflected59-check.py reflected59-19.json reflected59-20.json
python3 -IB reflected59.py "$D/cases" 20 \
    --solver "$D/solve" --audit "$D/check" --compare reflected59-20.json
python3 -IB reflected59-finalists.py reflected59-20.json "$D/check" --work "$D/cases" --compare reflected59-20-finalists.json
~~~

For physical completion, the [driver](reflected59.py) pins sources and binaries, saves compressed blocks of 256 cases, and checks the full ordered stream on resumption. Each raw line lists the marked masks, dimension, assignment count, two successive weight counts and 29 successive shift counts. A completed support receipt includes a digest of these lines. For example, the following selects one support. Without the support selector it covers the entire marked size. Omitting the binaries checks existing blocks without running missing cases.

~~~sh
python3 -IB reflected59.py "$D/cases" 19 --supports 42147678219 \
    --solver "$D/solve" --audit "$D/check" --write "$D/first.json"
python3 -IB reflected59.py "$D/cases" 19 --supports 42147678219 --compare "$D/first.json"
python3 -IB reflected59-check.py "$D/first.json"
~~~
