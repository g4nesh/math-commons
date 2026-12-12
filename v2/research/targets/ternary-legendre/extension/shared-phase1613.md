# Shared colors at 53 with phase order 1613

**Order 1613 is excluded.** A shared color requires phase order divisible by $5\cdot1613$ or $157\cdot1613$ modulo shifts.

Align the shared color in the two words and write $E$ for its
mask. After the [order-785 exclusion](shared-phase53.md), the
order of $U=E^*/E$ modulo shifts must be divisible by 1613.
Here we test **exact order 1613** in that quotient. Orders
$5\cdot1613$, $157\cdot1613$ and $785\cdot1613$ are outside this
calculation.

## The 31 operators

Use the odd binary lift of $U$. Translating both rows by $t$
scales it by $Z^{-2t}$, so for this order there is a unique
translation with $U^{1613}=1$. The [checker](shared-phase1613.py)
verifies that
\[
       g=(1+Z+Z^3)^{(2^{52}-1)/1613}
\]
has order 1613. It encodes $Z^i$ by bit $i$, giving
$g=1489129381058730$. Its 1,612 nontrivial powers give all
normalized operators. Doubling the sites squares the operator.
All orbits have length 52. In each choose the smallest integer
mask, then sort the representatives by weight and mask. There
are 3 of weight 21, 9 of weight 25, 16 of weight 29, 2 of weight
33 and 1 of weight 37.

## What a completed operator covers

Use the [fixed-color search](shared-phase53.md#searching-a-class)
with no further restriction on the shared color. For each $U$
the solver enumerates all $2^{26}$ even solutions to $E^*=UE$
and their complements. It keeps the masks of sizes 17 and 18.
Each record contains 64 consecutive ranges of $2^{20}$ indices,
the counts by dimension and the surviving lifts. The
[checker for each lift](mirror-colors.py) reconstructs both rows,
checks their balance, then tests vanishing of the skew and the
actual directed counts. Exact skew alone is insufficient for
a pair.

| Index | Weight | Mask | Size 17 | Size 18 | Lifts | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [0](shared-phase1613-00.json.gz) | 21 | 24218566464883 | 481,148 | 963,232 | 15,608 | 1,674 | 8 | 0 |
| [1](shared-phase1613-01.json.gz) | 21 | 38629069326686 | 481,524 | 963,084 | 15,040 | 1,538 | 2 | 0 |
| [2](shared-phase1613-02.json.gz) | 21 | 51471003602076 | 481,412 | 962,360 | 15,668 | 1,630 | 24 | 0 |
| [3](shared-phase1613-03.json.gz) | 25 | 38745374764011 | 481,408 | 962,668 | 15,128 | 1,596 | 14 | 0 |
| [4](shared-phase1613-04.json.gz) | 25 | 48922177243414 | 481,504 | 963,028 | 15,432 | 1,642 | 8 | 0 |
| [5](shared-phase1613-05.json.gz) | 25 | 84246376459720 | 481,224 | 963,156 | 15,404 | 1,556 | 6 | 0 |
| [6](shared-phase1613-06.json.gz) | 25 | 95345377545018 | 481,164 | 962,988 | 15,104 | 1,518 | 10 | 0 |
| [7](shared-phase1613-07.json.gz) | 25 | 133167023844614 | 481,376 | 962,548 | 15,772 | 1,458 | 18 | 0 |
| [8](shared-phase1613-08.json.gz) | 25 | 237608132396893 | 481,884 | 962,724 | 15,680 | 1,558 | 6 | 0 |
| [9](shared-phase1613-09.json.gz) | 25 | 259607881116951 | 480,644 | 964,116 | 15,304 | 1,672 | 16 | 0 |
| [10](shared-phase1613-10.json.gz) | 25 | 339318711744771 | 481,116 | 963,644 | 15,216 | 1,634 | 6 | 0 |
| [11](shared-phase1613-11.json.gz) | 25 | 425867054611875 | 481,580 | 962,800 | 15,252 | 1,650 | 8 | 0 |
| [12](shared-phase1613-12.json.gz) | 29 | 54646949176739 | 481,716 | 963,272 | 14,976 | 1,666 | 10 | 0 |
| [13](shared-phase1613-13.json.gz) | 29 | 56070352895554 | 481,220 | 963,008 | 15,052 | 1,590 | 6 | 0 |
| [14](shared-phase1613-14.json.gz) | 29 | 58541166975903 | 481,460 | 962,616 | 15,528 | 1,704 | 8 | 0 |
| [15](shared-phase1613-15.json.gz) | 29 | 123098832910647 | 481,164 | 962,988 | 15,312 | 1,508 | 4 | 0 |
| [16](shared-phase1613-16.json.gz) | 29 | 130050534200540 | 481,688 | 962,540 | 15,400 | 1,542 | 0 | 0 |
| [17](shared-phase1613-17.json.gz) | 29 | 138913394448884 | 481,540 | 962,612 | 15,108 | 1,522 | 6 | 0 |
| [18](shared-phase1613-18.json.gz) | 29 | 153715914373863 | 481,792 | 962,968 | 15,808 | 1,562 | 10 | 0 |
| [19](shared-phase1613-19.json.gz) | 29 | 182325109576444 | 481,396 | 962,604 | 15,756 | 1,532 | 18 | 0 |
| [20](shared-phase1613-20.json.gz) | 29 | 205002643283865 | 481,468 | 963,216 | 15,176 | 1,654 | 20 | 0 |
| [21](shared-phase1613-21.json.gz) | 29 | 206351466048474 | 481,844 | 962,764 | 15,168 | 1,664 | 0 | 0 |
| [22](shared-phase1613-22.json.gz) | 29 | 245524216850997 | 481,556 | 962,444 | 15,068 | 1,734 | 16 | 0 |
| [23](shared-phase1613-23.json.gz) | 29 | 255137112776538 | 481,488 | 962,284 | 15,440 | 1,690 | 14 | 0 |
| [24](shared-phase1613-24.json.gz) | 29 | 294537767075796 | 481,332 | 962,972 | 15,304 | 1,598 | 8 | 0 |
| [25](shared-phase1613-25.json.gz) | 29 | 314574224489947 | 481,668 | 962,408 | 14,996 | 1,598 | 0 | 0 |
| [26](shared-phase1613-26.json.gz) | 29 | 538481921664807 | 481,860 | 962,520 | 15,316 | 1,634 | 2 | 0 |
| [27](shared-phase1613-27.json.gz) | 29 | 791018411112531 | 481,540 | 962,612 | 14,772 | 1,460 | 16 | 0 |
| [28](shared-phase1613-28.json.gz) | 33 | 415062666710971 | 481,624 | 963,440 | 14,968 | 1,474 | 4 | 0 |
| [29](shared-phase1613-29.json.gz) | 33 | 684837440544735 | 481,660 | 963,328 | 15,132 | 1,528 | 16 | 0 |
| [30](shared-phase1613-30.json.gz) | 37 | 2056634167446511 | 481,372 | 962,704 | 15,216 | 1,540 | 2 | 0 |

## Replay

The first loop checks the stored records. The second recomputes
the ranges in a fresh directory and checks them against the same
records. The controls use literal enumeration at 5 and 11.

~~~sh
set -eu
for i in $(seq 0 30)
do
    f=$(printf "shared-phase1613-%02d.json.gz" "$i")
    python3 -IB shared-phase1613.py --begin "$i" --end "$((i+1))" --compare "$f"
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt mirror-colors.cpp -o "$D/solve"
for i in $(seq 0 30)
do
    f=$(printf "shared-phase1613-%02d.json.gz" "$i")
    python3 -IB shared-phase1613.py --begin "$i" --end "$((i+1))" --binary "$D/solve" --work "$D/work" --controls --compare "$f"
done
~~~
