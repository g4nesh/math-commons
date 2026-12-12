# Sparse Hermitian units at period 59

The first nonmonomial weight in $\mathbb F_4[Z]/(Z^{59}-1)$ for $UU^\dagger=1$ is **13**. There are **41,064 labeled units** at that weight, in **four classes** under shifts, nonzero dilations and multiplication by a nonzero scalar. In each class the nonzero coefficients are all equal. Here $U^\dagger$ conjugates the coefficients and reverses the sites.

After the [singular-row exclusion](singular59-census.md), both polynomials of a physical pair are units. Their autocorrelations coincide modulo two, so the quotient $Y/X$ satisfies this equation. A monomial would make the rows shifted phase copies, [already excluded](affine59-search.md). Consequently the quotient has weight at least 13. At equality there are no exceptional phase/shift alignments, by the bounds [25 for one](one-alignment59.md) and [29 for two](primitive-zero-quotients59.md). At equality, [every color class of each row has trivial affine stabilizer](reflected59.md#affine-stabilizers). Existence of physical pairs at this or any other quotient weight remains open.

## Support coverage

At lag zero the Hermitian product is the parity of the weight. At any nonzero lag represented by exactly one pair of sites the product coefficient cannot vanish. These two constraints leave the following [complete cut counts](hermitian59-results.json).

| Weight | Centered, containing 1 | After singleton exclusion | Affine orbits retained | Labeled supports retained | Labeled units |
|---:|---:|---:|---:|---:|---:|
| 3 | 28 | 0 | 0 | 0 | 0 |
| 5 | 7,191 | 0 | 0 | 0 | 0 |
| 7 | 686,023 | 0 | 0 | 0 | 0 |
| 9 | 32,488,090 | 0 | 0 | 0 | 0 |
| 11 | 884,398,006 | 6,856 | 683 | 2,179,814 | 0 |
| 13 | 15,115,165,921 | 67,751,212 | 5,302,316 | 18,141,294,984 | 41,064 |

For weight $k$, translate the centroid to zero, then dilate by the inverse of any nonzero site. The [anchored count](binary-unitary-audit.md#counting-centered-supports) is $(\binom{58}{k-1}-1)/59$. The cut index counts the selected sites in $\{0,\ldots,28\}$ other than 1. The [enumerator](hermitian59-filter.cpp) visits subsets of each half in increasing mask order, checking both binomial counts. It joins complementary partial sums modulo 59 with target $-1$, keeping the smaller list in memory. An independent subset-sum calculation checks every cut separately.

Every dilation preserving the anchor condition is the inverse of a nonzero site. The least integer mask among these images represents the orbit. A dilation fixing a centered mask is an affine symmetry, and any affine stabilizer of that mask fixes its centroid. Thus if $b$ dilations fix it, the affine orbit has $59\cdot58/b$ supports. The number of anchored masks in the orbit is either $k/b$ or $(k-1)/b$ depending on membership of zero. This also bounds the total number of retained anchors using the labeled support count.

## Solving the label equations

On the ordered sites $s_i$ write the labels as $\omega^{x_i}$ with $x_i\in\mathbb F_3$, fixing $x_0=0$ to remove the scalar. A directed edge with $s_i-s_j=d$ contributes $\omega^{x_i-x_j}$ to lag $d$. Negation conjugates the lag coefficient, so one lag per sign suffices.

* For two edges, the two contributions must agree. Subtract the edge exponents to get a linear equation.
* For three edges, the three contributions must be distinct. Their exponents must therefore sum to zero. This linear condition alone permits equal labels, so the actual field sum is still tested.

The solver pivots on the largest variable index in each independent equation. In ascending index order it tries all three values for every free coordinate and the unique forced value for each pivot. At the last endpoint of each occupied lag it checks the sum in the four-element field. All lag sums have closed when a solution is recorded. The [original solver](binary-unitary-filter.cpp) uses recursive support generation and direct partial field sums without the linear equations. A second complete run with this solver reproduced every cut counter and successful support, including the witness labels. All 48 period-59 output files agreed byte for byte. The 20 small controls also agreed after sorting witnesses within each cut. Only the order of the period-11 weight-7 witnesses in cut 2 differed.

| Cut | Centered mask | Least affine image | Rank using only two-edge equations | Normalized labelings |
|---:|---:|---:|---:|---:|
| 6 | 3025861452431938 | 562658353245 | 12 | 1 |
| 7 | 216071227506731 | 558568772617 | 12 | 1 |
| 8 | 11260133024286734 | 42147678219 | 12 | 1 |
| 9 | 281784458846338 | 152950555145 | 12 | 1 |

On all four successful supports, [separate row reduction](binary-unitary-labels.py) on the two-edge equations alone has rank 12 before fixing the first digit. Constants belong to the kernel, so they exhaust it. The full products of the four binary representatives are checked directly. They give exactly the four minimum orbits from the [binary group enumeration](binary-unitary-census59.md), each with trivial stabilizer. Restoring the scalar and the site actions yields $4\cdot3\cdot59\cdot58=41{,}064$.

## Reproduction

The [checker](hermitian59-audit.py) verifies source digests, coverage counts, witnesses, orbit sizes, successful labels and the binary census comparison. At 7 and 11 it enumerates the labeled words directly. To repeat the searches for excluded supports, generate the cut outputs as in the second block. The compact receipt alone does not replay those searches.

For either run, order all 68 files by ASCII filename. For each file append its basename and newline, its witness lines in ASCII order and the final cut line, with a newline after each line. Both streams have SHA-256 digest `d6f560103f41e436121a47c77ae7539aa2cf8ef4c4990406c970b333c14ac3fa`.

~~~sh
python3 -IB hermitian59-audit.py hermitian59-results.json
~~~

~~~sh
set -eu
D=$(mktemp -d)
mkdir "$D/linear" "$D/original"
c++ -O3 -std=c++17 -mpopcnt hermitian59-filter.cpp -o "$D/fast"
c++ -O3 -std=c++17 -mpopcnt binary-unitary-filter.cpp -o "$D/direct"
for p in 7 11 59
do
    case "$p" in
        7) weights="3 5" ;;
        11) weights="5 7" ;;
        59) weights="3 5 7 9 11 13" ;;
    esac
    for k in $weights
    do
        i=0
        while [ "$i" -lt "$k" ]
        do
            "$D/fast" "$p" "$k" "$i" > "$D/linear/$p-$k-$i.txt"
            "$D/direct" "$p" "$k" "$i" > "$D/original/$p-$k-$i.txt"
            i=$((i+1))
        done
    done
done
python3 -IB hermitian59-audit.py hermitian59-results.json --linear "$D/linear" --original "$D/original"
~~~
