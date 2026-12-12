# Four cosets at a time in the weight-17 search

The [period-59 worker](asymmetric59-run17.py) has 71,198 inputs on the
[weight-17 frontier](asymmetric59-weight17.md). Each input requires
$2^{29}+1$ phases. The [vector traversal](asymmetric59-vector17.cpp)
evaluates four groups of 59 phases together. The [comparison](asymmetric59-vector17-audit.json)
checks this traversal against the [reference](asymmetric59-lift.cpp)
for every shape. The comparison is a test of the program. Only completed
shapes count toward the [physical results](asymmetric59-weight17.md#completed-shapes).

## Traversal

The cyclic packet represents the order-59 subgroup by the 59 rotations
of a binary polynomial modulo $Z^{59}-1$. Write $g$ for the packet's
inverse generator and $N=(2^{29}+1)/59$. The reference visits
$1,g,\ldots,g^{N-1}$ in order. Start four lanes at $1,g,g^2,g^3$
and multiply all four by $g^4$ after every group, so lane $j$ in
iteration $i$ holds $g^{4i+j}$. Finish any remaining one to three
cosets with the reference routine.

A carryless multiplication of two 59-bit operands yields a polynomial
of degree at most 116. If the low and high 64-bit halves are $l,h$,
the remainder is the low 59 bits of
\[
    l\mathbin{\mathrm{xor}}(l\gg59)\mathbin{\mathrm{xor}}(h\ll5).
\]
The instruction for four 128-bit lanes computes the four products.
Only the low 59 bits in each lane are used as flags, one per rotation.
The generator update masks the product before the next multiplication.

Intersect the valid flags for all syndrome rows and count the resulting
consistent phases. The ranks 84 and 83 give one and two choices of
kernel offset respectively. Keep a separate set of flags for each
choice. At every one of the 42 free positions, add the affine constant
and the kernel offset to both binary forms by exclusive or. Intersect
the flags with the union of the two resulting planes, so a zero field
letter removes that rotation for that choice. Stop a group early only
if all four lanes are empty for every choice.

For each surviving rotation evaluate the packet again at that single
point. Check that no letter vanishes and use the reference composition
and directed lag checks. The original pointwise traversal is also
available to the worker for its first-input scalar control.

## Comparison

The [driver](asymmetric59-vector17.py) builds a header from the exact
prefix of the reference source preceding its main function. This shares
the packet reader and final physical tests. It compares the two cyclic
implementations byte for byte on the first input of every orbit.
The totals below cover 26 full inputs, one per shape.

| Choices | Inputs | Phases | Consistent | Nonzero | Balanced | Pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14 | 7,516,192,782 | 469,804,677 | 2,781 | 224 | 0 |
| 2 | 12 | 6,442,450,956 | 201,333,774 | 2,146 | 174 | 0 |

On each last input it also checks 14 prefixes of the coset list, from
the empty prefix through 65,539 cosets. They exercise each possible
remainder modulo four. The receipt binds both packet hashes, all full
counts and a digest of the ordered prefix outputs. Replaying these
checks does not require the unpublished working directories.

## Reproduction

Use a host supporting AVX-512F, AVX-512BW, AVX-512VPOPCNTDQ and
VPCLMULQDQ as well as POPCNT and PCLMULQDQ. The original
[scalar and cyclic commands](asymmetric59-weight17.md#controls-and-replay)
remain available on other hosts. Use a fresh directory for a different
build because a working directory pins the executable digest.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt primitive-distance-audit.cpp -o "$D/catalog"
"$D/catalog" --orbit59 > "$D/c59"
python3 -IB asymmetric59-weight17.py "$D/c59" "$D/tasks"
c++ -O3 -std=c++17 -mpopcnt -mpclmul asymmetric59-lift.cpp -o "$D/phase"
python3 -IB asymmetric59-vector17.py "$D/tasks" "$D/phase" "$D/vector" \
    --build --compare asymmetric59-vector17-audit.json
~~~

The resulting vector executable accepts the same arguments as the
reference. In the [restartable run](asymmetric59-weight17.md#controls-and-replay)
use `"$D/vector"` in the worker's run command. Its verification command
and the portable checkpoint format are unchanged.
