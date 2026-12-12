# Period-59 completion at weight 17

The [extended-code calculation](primitive-zero-extended18.md) gives
7,592 balanced orientations up to row exchange for each asymmetric
shape. Every one fixes both deficient letters and requires exactly
14 common copies of each letter. The [screen receipt](asymmetric59-weight17-screen.json)
leaves 71,198 tasks across all 26 shapes. **All 26 asymmetric shapes
are excluded.** Together with the [two reciprocal shapes](reciprocal59-code.md#exact-completion-results)
and [lower weights](asymmetric59-lift.md), this gives **at least 18
changed positions** in any period-59 alignment whose difference over
the four-element field vanishes at a primitive root.

| Binary rank | Shapes | Balanced orientations | Power exclusions | Additional divisor exclusions | Tasks for completion |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 83 | 12 | 91,104 | 35,352 | 22,544 | 33,208 |
| 84 | 14 | 106,288 | 41,944 | 26,354 | 37,990 |
| **Total** | **26** | **197,392** | **77,296** | **48,898** | **71,198** |

## Completed shapes

The [physical receipt](asymmetric59-weight17-results.json) covers all
71,198 tasks, each with 536,870,913 phases. Across 38,224,135,263,774
phases, 1,046,986 fillings had the required letter counts. Every one
failed a directed lag equation. Orbit numbers follow the catalog order
and start at zero.

The [vector worker](asymmetric59-vector17.md) produced the results for
orbits 0, 1, 2, 4, 5, 6, 7, 10, 11, 12, 13, 15, 17, 19, 20, 22, 23, 24. The remaining rows used the reference worker.
The two builds ran with separate plans and the same input catalog.
For each vector orbit the original driver verified all transferred
checkpoints and gave the same receipt as the vector run. This checks
packet identities and counters. The [comparison](asymmetric59-vector17-audit.json)
also repeats the first task of every shape with both executables.

| Orbit | Tasks | Phases | Consistent | Nonzero fillings | Balanced fillings | Exact pairs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2,816 | 1,511,828,491,008 | 47,244,794,788 | 534,670 | 41,342 | 0 |
| 1 | 2,769 | 1,486,595,558,097 | 46,455,951,205 | 524,930 | 41,113 | 0 |
| 2 | 2,828 | 1,518,270,941,964 | 47,445,756,650 | 536,321 | 41,594 | 0 |
| 3 | 2,685 | 1,441,498,401,405 | 90,093,281,402 | 510,256 | 39,541 | 0 |
| 4 | 2,726 | 1,463,510,108,838 | 45,734,705,720 | 516,921 | 39,936 | 0 |
| 5 | 2,742 | 1,472,100,043,446 | 92,006,097,936 | 521,086 | 40,553 | 0 |
| 6 | 2,756 | 1,479,616,236,228 | 46,238,171,823 | 522,642 | 40,344 | 0 |
| 7 | 2,777 | 1,490,890,525,401 | 46,590,499,011 | 528,429 | 41,027 | 0 |
| 8 | 2,660 | 1,428,076,628,580 | 89,255,103,704 | 504,732 | 39,315 | 0 |
| 9 | 2,721 | 1,460,825,754,273 | 91,301,492,024 | 517,053 | 39,796 | 0 |
| 10 | 2,768 | 1,486,058,687,184 | 92,878,809,125 | 525,563 | 40,612 | 0 |
| 11 | 2,734 | 1,467,805,076,142 | 45,868,991,859 | 518,748 | 40,281 | 0 |
| 12 | 2,731 | 1,466,194,463,403 | 91,636,763,604 | 517,975 | 40,078 | 0 |
| 13 | 2,726 | 1,463,510,108,838 | 91,469,466,062 | 516,142 | 39,761 | 0 |
| 14 | 2,686 | 1,442,035,272,318 | 90,127,499,940 | 509,504 | 39,865 | 0 |
| 15 | 2,726 | 1,463,510,108,838 | 91,469,629,774 | 516,640 | 39,870 | 0 |
| 16 | 2,681 | 1,439,350,917,753 | 89,960,002,466 | 508,547 | 39,673 | 0 |
| 17 | 2,754 | 1,478,542,494,402 | 92,408,990,220 | 522,057 | 40,282 | 0 |
| 18 | 2,645 | 1,420,023,564,885 | 88,751,102,509 | 502,262 | 38,918 | 0 |
| 19 | 2,843 | 1,526,324,005,659 | 47,697,912,379 | 539,081 | 41,819 | 0 |
| 20 | 2,727 | 1,464,046,979,751 | 91,502,819,222 | 517,752 | 40,143 | 0 |
| 21 | 2,709 | 1,454,383,303,317 | 45,449,607,533 | 514,866 | 39,862 | 0 |
| 22 | 2,738 | 1,469,952,559,794 | 91,872,323,765 | 518,672 | 40,317 | 0 |
| 23 | 2,773 | 1,488,743,041,749 | 46,523,299,997 | 525,897 | 40,721 | 0 |
| 24 | 2,760 | 1,481,763,719,880 | 46,305,089,625 | 523,944 | 40,712 | 0 |
| 25 | 2,717 | 1,458,678,270,621 | 45,583,433,102 | 515,345 | 39,511 | 0 |
| Total | 71,198 | 38,224,135,263,774 | 1,831,871,595,445 | 13,510,035 | 1,046,986 | 0 |

For orbit 18, the masks are 314682385512 and 9324137784848480.
The arithmetic tests remove 3,062 orientations by power and 1,885 more
by divisor. These and the 2,645 physical tasks exhaust all 7,592
orientations. The rank is 84, giving one filling per consistent phase.
Every balanced filling failed at least one directed lag.

## Verification of the screen

The [driver](asymmetric59-weight17.py) checks the SHA-256 of the full
radius-seven catalog and verifies its orbit records by polynomial
division. It compares all 96 classes in the extended weight-18 layer
with the six projective seeds. The 26 asymmetric weight-17 classes are
numbered from zero by increasing pair of bit masks. For each shape,
the balanced orientations computed by array arithmetic agree with the
list obtained by testing all $2^{16}$ choices with the first change
positive.

The [arithmetic tests](asymmetric59-lift.md#arithmetic-screen-for-every-sign)
use the same certified cosine intervals and exact reconstruction of
$n$ as at weights 15 and 16. The first test rejects a real conjugate
where $80-\delta\bar\delta$ is negative. For a surviving positive norm
$n$ the second test looks for a divisor $u$ satisfying
\[
 u>1,\quad \gcd(u,n/u)=\gcd(u,177)=1,\quad u\not\equiv1\pmod{177}.
\]
First strip factors of 3 and 59 and test the entire remaining part.
Then try the full powers of prime divisors of the form $354i-1$ for
$1\le i\le10{,}000$. This finite list only affects the number of
rejections. Each rejection checks the actual divisor conditions.
The receipt binds the sorted orientations, power witnesses, signed
norms and divisors to one digest per orbit. Regenerating the screen
also recovers the list of signs for each worker.

A [portable checkpoint](search-checkpoint.md#portable-weight-17-tasks)
restores the saved task outputs and regenerates their packet hashes without
repeating the full phase traversal. The steps below give a fresh replay.

## Controls and replay

The two pilot inputs use the first surviving orientation of orbits
0 and 3. A scalar traversal and a separate traversal in cosets of
order 59 each tested 536,870,913 phases per input. The two traversals
agree on all counters. Orbit 0 gave 15 balanced fillings on that input
and orbit 3 gave 14. None passed every directed shift. The pilots are
part of the frontier and are counted again in any full replay.

A [four-coset traversal](asymmetric59-vector17.md) uses the same packets
and physical checks. It agrees with the original cyclic traversal on one
full input and 14 prefixes of another for each of the 26 shapes.

The following commands use Python with NumPy and a C++17 compiler.
The two compiler flags for hardware instructions are optional on
other architectures. The [checker](asymmetric59-check17.py) compares
the arithmetic results and regenerates the pilot packets. With the
binary supplied it also repeats both traversals.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt primitive-distance-audit.cpp -o "$D/catalog"
"$D/catalog" --orbit59 > "$D/c59"
python3 -IB asymmetric59-weight17.py "$D/c59" "$D/tasks"
c++ -O3 -std=c++17 -mpopcnt -mpclmul asymmetric59-lift.cpp -o "$D/phase"
python3 -IB asymmetric59-controls.py "$D/phase"
python3 -IB asymmetric59-check17.py "$D/tasks" --binary "$D/phase"
~~~

Use the [restartable worker](asymmetric59-run17.py) with the same
frontier. The following selects all orbits in the physical receipt.
The worker stores one receipt per input, compares both traversals for
the first input, and checks any reported pair against all 58 directed
lags. A witness pauses the run. Verification rebuilds every packet
and checks exact coverage and all recorded counters.

~~~sh
python3 -IB asymmetric59-run17.py "$D/tasks" --orbits 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 --run "$D/phase"
python3 -IB asymmetric59-run17.py "$D/tasks" --orbits 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 --verify "$D/verified.json"
python3 -IB asymmetric59-results17.py "$D/verified.json" --compare asymmetric59-weight17-results.json
~~~

The [receipt checker](asymmetric59-results17.py) accepts one or more
disjoint verification outputs. With just the committed receipt as an
argument it checks source and frontier hashes, task totals and counter
bounds. Comparing a fresh traversal also checks the digest of the ordered
task keys, packet hashes, individual counters and witness lists.
