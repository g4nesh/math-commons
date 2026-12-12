# Forward rotations at nine changes

For pairs at 53 and 59 with quotient weight 13, the [six relative
comparisons](relabel13.md) all have distance at least nine. Equality
requires translation and a nonidentity alphabet rotation with both
words read in the same direction. Here we test that case. The search
is incomplete.

## Counting labelings

Use the [trace conditions and involution](rotation8.md) with $d=9$.
Each centered support has $(3^9+1)/4=4,921$ admissible assignments.
The edge bit at each end of an edge is the same. Thus eight of the
nine endpoint constraints suffice. The [enumerator](rotation9.cpp)
splits the other eight sites at each endpoint into groups of three,
three and two. For each group there are $4^3,4^3,4^2$ possible rows
of coefficients, respectively. Precompute bit sets of assignments
giving even parity for the first group and odd parity for the other
two. Their exclusive-or tests even total parity.

The support involution has $\binom{(p-1)/2}{4}$ fixed supports.
Each consists of zero and four opposite pairs. For a nonfixed orbit
search one representative and recover both balanced words. The
[driver](rotation9.py) checks the inverse, all directed counts and
closure under the involution using the [distance-eight verifier](rotation8.py).
It repeats the distance-eight search on every included operator and
compares all counters and balanced lists.

## Coverage

| Period | Operators | Supports | Labeled | Representatives | Fixed | Trace passes | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](rotation9-53.json.gz) | 268 of 323 | 22,408,913,800 | 110,274,264,809,800 | 11,206,460,200 | 4,006,600 | 430,765,853,635 | 1,390,756 | 43,662 | 0 | 0 |

At 53 the 268 operators represent 316 shifts before quotienting by dilation. No period-59 operator is included yet.

The operator list follows the [shift plan](translate13.md#the-shifted-operators).
At 53 the support with five representative shifts comes first, then
the other six supports in catalog order. At 59 the order is unchanged.
The range begins at zero and excludes its upper endpoint. Each row of
a receipt identifies the support, shift, multiplicity and shifted binary
mask. Its statistics start with the two planes of the inverse and then
the nine counts from the [earlier table](rotation8.md#coverage).
The balanced list records the two planes of the difference followed by
the two planes of the first word.

## Replay

The first commands check the saved balanced records. The second
group repeats the enumeration, including distance eight and the
period-11 controls. For the latter, direct enumeration of all
nonzero-letter first words with principal value 1 gives 31 invertible
operators among the 33 binary unitary masks. At distance nine the
totals are 8,140 jointly nonzero results, 1,700 balanced words and
20 pairs. At distance eight the corresponding counts are 11,420,
2,560 and 80. The controls compare every balanced word.

~~~sh
set -eu
python3 -IB rotation9.py 53 --end 268 --compare rotation9-53.json.gz
D=$(mktemp -d)
c++ -O3 -std=c++17 -mavx512f -mavx512vpopcntdq -mbmi2 -mpopcnt rotation9.cpp -o "$D/check"
python3 -IB rotation9.py 53 --end 268 --binary "$D/check" --controls --work "$D/work" --compare rotation9-53.json.gz
~~~

The hardware flags are optional on machines without the corresponding
instructions. To resume, keep the same executable and work tree. An
exact pair at a target period stops the driver for verification.
