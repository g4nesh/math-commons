# Forward transpositions at distance nine

Take a pair at period 53 or 59 with quotient of weight 13, in its
binary normalization. **After a relative translation and an exchange
of two letters, at least ten sites differ** when the reading directions
are the same. The [previous bound](distance-eight.md#transposition-without-reversal)
leaves distance nine to check. This statement does not cover cyclic
permutations of all three letters or opposite reading directions.

## Reduction

Use the [same notation and marking equations](distance-eight.md#transposition-without-reversal).
The fixed color still has difference mask $D=E+B$ of even width at
least six. Thus $w=6$ or $8$. Each marking is obtained by the same
centered subset calculation. With $K=E\cup B$, $C=K^c$ and the original
masks $F,G$ of the second letter, we need
\[
 F+G=(C\setminus R)\cup T,\qquad R\subset C,\quad T\subseteq D,\quad
 |R|=9-w .
\]
Here the plus signs denote binary addition. The choices for $R$ are
singletons at width eight and triples at width six.

The [enumerator](exchange9.cpp) uses the binary basis and subset
tables from the [distance-eight implementation](exchange8.cpp).
Reduce each input column and track the combination of basis columns
used. Both the resulting residue and this combination are linear in
the input, since a pivot test adds a fixed vector times a single bit.
The starting column has upper part $(MC+(s\bmod 2)J)\cap K$ and parity
$|C|\bmod 2$. For each $i\in C$ the correction has upper part
$(M\{i\})\cap K$ and parity one. Reduce these $1+|C|$ columns just once
per marking. For $R=\{i,j,k\}$ with $i>j>k$, the starting residue plus
the first two correction residues must equal the third. For a singleton
the correction residue must equal the starting residue. In either case
the corresponding combination gives a particular $T$. Add all kernel
sums in Gray order, then check sizes, images and lags.

## Results

The [driver](exchange9.py) checks all balanced words with literal
ternary differences in the original reading directions. It also
compares every distance-eight counter and balanced list from a
separate traversal using the new column reduction against the earlier
results. There are 323 shifted operators at 53 and 236 at 59.

| Period | Width | Centered masks | Markings | Choices | Even | Disjoint | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](exchange9-53.json.gz) | 6 | 139,910,680 | 1,392,587 | 456,171,342,848 | 228,085,671,424 | 300,230 | 60,708 | 3,042 | 0 |
| 53 | 8 | 5,401,551,610 | 40,423,920 | 323,950,702,848 | 161,975,351,424 | 106,190 | 25,307 | 1,933 | 0 |
| [59](exchange9-59.json.gz) | 6 | 180,229,896 | 1,211,900 | 569,471,280,000 | 284,735,640,000 | 94,288 | 18,092 | 1,434 | 0 |
| 59 | 8 | 8,869,885,596 | 44,855,907 | 405,440,329,984 | 202,720,164,992 | 33,602 | 7,757 | 889 | 0 |

The [independent mask check](exchange9-check.py) finds a unique
simultaneous reflection taking the original first row to the original
second row for each of the 7,298 exact skew survivors. Their first
failed agreement equations are as follows.

| Period | Width | Lag 1 | Lag 2 | Lag 3 | Lag 4 | Lag 5 |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 6 | 2,480 | 464 | 80 | 14 | 4 |
| 53 | 8 | 1,564 | 294 | 59 | 14 | 2 |
| 59 | 6 | 1,186 | 196 | 36 | 12 | 4 |
| 59 | 8 | 746 | 121 | 19 | 2 | 1 |

## Reproduction

The first loop checks the saved records. For a full replay extract
the shared declarations up to the old main function, compile, then
run from fresh storage. Resume with the same binary and work tree.
A physical pair at either target period stops the search.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB exchange9.py "$p" --compare "exchange9-$p.json.gz"
done
python3 -IB exchange9-check.py
D=$(mktemp -d)
sed '/^int main(/,$d' exchange8.cpp > "$D/exchange8-base.hpp"
c++ -O3 -std=c++17 -mpopcnt -I"$D" exchange9.cpp -o "$D/exchange9"
for p in 53 59
do
    python3 -IB exchange9.py "$p" --work "$D/work" --binary "$D/exchange9" \
        --controls --compare "exchange9-$p.json.gz"
done
~~~

Direct controls take all nonidentity binary unitary operators at 5
and 11. They try every positive even width up to eight smaller than
the period, adding zero to three changes up to the smaller of nine
and the period. All balanced lists agree with direct enumeration of
the color masks. The 24 and 448 tests give 48 and 21,040 balanced
records, with 16 and 330 pairs respectively. At 11 the distance-nine
subset has 3,520 records and 90 pairs.
