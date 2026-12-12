# Testing primitive-zero differences of weight 18 at period 59

Consider an alignment whose difference vanishes at one primitive
factor over the four-element field. The [code catalog](primitive-distance-audit.md)
gives 88 classes at weight 18 for one such factor, up to affine
equivalence and alphabet symmetries. The [reciprocal calculation](reciprocal59-code.md#exact-completion-results)
already excludes the twelve reciprocal classes. Here we work on
the 76 asymmetric classes. Conjugation handles the other factor.

## Two types of input

The [principal value](primitive-zero-alignments59.md#ranks-and-agreements)
distinguishes two cases. In both cases append the deficient symbols at
infinity, and mark the missing letter at each changed site.

* **Distinct deficits, rank 30.** The [extended weight-19
  calculation](primitive-zero-extended19.md) gives counts 5, 5 and 9.
  The rows agree on 13, 13 and 15 copies of the respective letters.
  Each shape has 14,736 orientations up to exchange. The change at
  infinity fixes both deficits. There are 18 asymmetric shapes.
* **Matching deficits, rank 29.** At [extended weight 18](primitive-zero-extended18.md)
  each missing count is six. There are 7,592 orientations up to
  exchange. Any of the three letters may be deficient, with 13 common
  sites for that letter and 14 for each other letter. There are
  58 asymmetric shapes.

The [screen](asymmetric59-weight18.py) orders the distinct-deficit
shapes first. Within each group it sorts the pairs of binary masks.
Indices start at zero. For each shape the first finite change is
positive. The program generates the sign lists twice. It takes all
choices of negative sites by missing symbol with $2k_i-n_i$ independent
of $i$, where $k_i$ counts negative changes among the $n_i$ changes
missing $i$. It independently tests all $2^{17}$ finite sign patterns
with the fixed first sign against both physical compositions. The lists
and the possible first deficits must agree.

## Arithmetic screen

Apply the [power and norm tests](asymmetric59-lift.md#arithmetic-screen-for-every-sign)
to each orientation before selecting a common deficit. The corresponding
[receipt](asymmetric59-weight18-screen.json) records a digest per shape
over all orientations. The ordered fields are the negative-site bitmap,
the first excessive frequency or zero, the signed norm and an obstructing
divisor when found. The last column counts tasks after expanding the
allowed deficits. A surviving norm is a necessary condition only.

| Circulant rank | Binary rank | Shapes | Orientations | Power exclusions | Further divisor exclusions | Retained signs | Tasks |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 81 | 2 | 29,472 | 14,680 | 6,083 | 8,709 | 8,709 |
| 30 | 82 | 16 | 235,776 | 117,204 | 48,409 | 70,163 | 70,163 |
| 29 | 80 | 4 | 30,368 | 15,196 | 6,275 | 8,897 | 26,691 |
| 29 | 81 | 2 | 15,184 | 7,708 | 3,022 | 4,454 | 13,362 |
| 29 | 82 | 52 | 394,784 | 199,241 | 79,385 | 116,158 | 348,474 |
| Total |  | 76 | 705,584 | 354,029 | 143,174 | 208,381 | 467,399 |

The [determinant check](asymmetric59-determinant18.py) recomputes three
signed norms per shape without modular reconstruction. Write
$y=\zeta_{177}+\zeta_{177}^{-1}$ and use the recurrence
$P_0=2$, $P_1=y$, $P_{j+1}=yP_j-P_{j-1}$. Then
$P_{59}(y)+1=0$, and the other root coming from order three is $-1$.
Dividing the monic polynomial by $y+1$ gives the minimal polynomial,
since the real field has degree 58. For the signed mask $\delta$ form
$80-\delta\bar\delta$ by pairing opposite exponents. Multiply each
power basis element by this polynomial and reduce. The determinant
of this multiplication map is the desired norm. Fraction-free
elimination checks every division. The samples use all signs positive
and the first and last surviving signs. The all-positive test is
arithmetic only, regardless of whether the signs admit the required
compositions. The 228 tests agree, with 33 negative and 195 positive
norms.

## Binary lifts

Use the [two primitive evaluations](asymmetric59-lift.md#from-the-actual-roots-to-two-finite-fields).
The half-mask lies outside the binary span of all 18 supported terms
on every shape. Thus no orientation gives a zero norm source. The 41
unmarked sites supply 82 binary coordinates. The matrix ranks in the
table allow at most four fillings per consistent phase. Each remaining
task requires a sweep of $2^{29}+1$ phases.

The [worker](asymmetric59-run18.py) generates a packet for each task,
checks its expected common counts and verifies any reported pair on
all original directed lags. The first task of each shape has an
additional scalar control. A positive pair stops the run for review.

The [vector implementation](asymmetric59-vector18.cpp) extends the
[four-coset traversal](asymmetric59-vector17.md) to 41 common sites and
one, two or four kernel choices. It tracks one bit set per choice,
applies the syndrome conditions once and requires each free digit to
be nonzero for that same choice. The [audit](asymmetric59-vector18.py)
compares a full first packet and 14 prefixes of a last packet with the
reference executable on each of the 76 shapes. The [audit receipt](asymmetric59-vector18-audit.json)
records the packet digests, full counters and prefix digest. These tests
check the worker. They do not exhaust any shape.

## The rank 30 bound

**At a primitive-zero alignment with different deficient letters,
at least 19 positions must change.** The [lower weights](primitive-zero-alignments59.md#ranks-and-agreements)
through 17 and the [reciprocal classes](reciprocal59-code.md#exact-completion-results)
at weight 18 are already excluded. For different deficits, the
[receipt](asymmetric59-weight18-results.json) covers every one of the
78,872 surviving tasks on asymmetric shapes 0 through 17. They gave
360,945 balanced fillings in 42,344,082,650,136 phases and no exact pair.

## The rank 29 bound

With matching deficient letters, the other 58 asymmetric shapes
give 388,527 tasks. They produced 1,907,632 balanced fillings in
208,588,845,215,151 phases and no pair. Together with the reciprocal
classes and the rank 30 result, this proves **at least 19 positions
must change at every primitive-zero alignment at period 59**.

For exactly 19 changes with equal deficits, the
[extended weight-19 classification](primitive-zero-extended19.md)
forces missing-letter counts 5, 5 and 9. This calculation leaves
the existence of such an alignment open.

## Physical results

The [frontier](asymmetric59-checkpoint18/frontier.json.gz) contains
78,872 tasks with different deficits and 388,527 with matching deficits.
The 76 full audit packets gave 4,844 nonzero fillings, including 371
balanced ones and no pair.

The [physical receipt](asymmetric59-weight18-results.json) covers **all 76 asymmetric shapes**
and **all 467,399 tasks**. Of the 2,268,577 balanced fillings,
none gives an exact pair. The counts below include the audit packets.

| Shape | Tasks | Phases | Consistent | Nonzero | Balanced | Pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4,204 | 2,257,005,318,252 | 35,265,595,094 | 266,713 | 19,096 | 0 |
| 1 | 4,319 | 2,318,745,473,247 | 36,230,071,777 | 273,616 | 19,920 | 0 |
| 2 | 4,436 | 2,381,559,370,068 | 37,211,846,336 | 280,203 | 20,171 | 0 |
| 3 | 4,452 | 2,390,149,304,676 | 37,345,870,091 | 281,721 | 20,574 | 0 |
| 4 | 4,469 | 2,399,276,110,197 | 37,488,705,327 | 283,127 | 20,724 | 0 |
| 5 | 4,356 | 2,338,609,697,028 | 36,541,114,622 | 275,551 | 19,808 | 0 |
| 6 | 4,363 | 2,342,367,793,419 | 36,599,410,334 | 276,615 | 19,940 | 0 |
| 7 | 4,430 | 2,378,338,144,590 | 37,161,657,166 | 280,910 | 20,116 | 0 |
| 8 | 4,315 | 2,316,597,989,595 | 18,098,540,498 | 273,054 | 19,725 | 0 |
| 9 | 4,376 | 2,349,347,115,288 | 36,708,338,053 | 276,413 | 19,921 | 0 |
| 10 | 4,328 | 2,323,577,311,464 | 36,305,951,512 | 273,163 | 19,788 | 0 |
| 11 | 4,562 | 2,449,205,105,106 | 38,268,864,975 | 288,709 | 21,032 | 0 |
| 12 | 4,324 | 2,321,429,827,812 | 36,272,234,597 | 273,690 | 20,001 | 0 |
| 13 | 4,462 | 2,395,518,013,806 | 37,429,859,250 | 280,730 | 20,187 | 0 |
| 14 | 4,374 | 2,348,273,373,462 | 36,691,823,075 | 276,834 | 19,929 | 0 |
| 15 | 4,379 | 2,350,957,728,027 | 36,733,627,465 | 277,499 | 20,307 | 0 |
| 16 | 4,329 | 2,324,114,182,377 | 36,314,432,651 | 274,072 | 19,546 | 0 |
| 17 | 4,394 | 2,359,010,791,722 | 18,429,912,670 | 277,770 | 20,160 | 0 |
| 18 | 6,810 | 3,656,090,917,530 | 57,126,427,138 | 430,014 | 33,479 | 0 |
| 19 | 6,594 | 3,540,126,800,322 | 13,828,614,885 | 417,276 | 31,957 | 0 |
| 20 | 6,768 | 3,633,542,339,184 | 56,774,345,765 | 427,886 | 33,194 | 0 |
| 21 | 6,657 | 3,573,949,667,841 | 55,843,387,966 | 421,480 | 32,478 | 0 |
| 22 | 6,711 | 3,602,940,697,143 | 56,296,018,527 | 424,043 | 32,766 | 0 |
| 23 | 6,489 | 3,483,755,354,457 | 54,433,367,951 | 411,366 | 31,723 | 0 |
| 24 | 6,819 | 3,660,922,755,747 | 57,201,901,222 | 430,745 | 33,513 | 0 |
| 25 | 6,813 | 3,657,701,530,269 | 57,151,322,720 | 431,070 | 33,563 | 0 |
| 26 | 6,948 | 3,730,179,103,524 | 58,283,934,890 | 438,796 | 34,170 | 0 |
| 27 | 6,816 | 3,659,312,143,008 | 57,176,411,467 | 432,027 | 33,750 | 0 |
| 28 | 6,918 | 3,714,072,976,134 | 58,032,037,432 | 435,763 | 33,864 | 0 |
| 29 | 6,615 | 3,551,401,089,495 | 55,491,024,109 | 418,883 | 32,456 | 0 |
| 30 | 6,861 | 3,683,471,334,093 | 57,554,278,368 | 432,917 | 33,559 | 0 |
| 31 | 6,606 | 3,546,569,251,278 | 55,415,255,256 | 418,846 | 32,402 | 0 |
| 32 | 6,462 | 3,469,259,839,806 | 54,206,976,296 | 408,586 | 31,642 | 0 |
| 33 | 6,564 | 3,524,020,672,932 | 55,062,967,991 | 415,409 | 32,245 | 0 |
| 34 | 6,627 | 3,557,843,540,451 | 55,591,005,661 | 419,837 | 32,423 | 0 |
| 35 | 6,705 | 3,599,719,471,665 | 28,122,722,368 | 423,882 | 32,764 | 0 |
| 36 | 6,486 | 3,482,144,741,718 | 54,408,862,399 | 410,187 | 31,919 | 0 |
| 37 | 6,870 | 3,688,303,172,310 | 57,628,973,214 | 434,956 | 34,026 | 0 |
| 38 | 6,459 | 3,467,649,227,067 | 54,182,386,730 | 408,089 | 31,447 | 0 |
| 39 | 6,681 | 3,586,834,569,753 | 56,044,835,356 | 423,204 | 32,909 | 0 |
| 40 | 6,828 | 3,665,754,593,964 | 57,277,709,494 | 431,662 | 33,020 | 0 |
| 41 | 6,807 | 3,654,480,304,791 | 14,275,096,706 | 430,828 | 33,550 | 0 |
| 42 | 6,681 | 3,586,834,569,753 | 56,044,477,041 | 423,481 | 33,072 | 0 |
| 43 | 6,648 | 3,569,117,829,624 | 55,767,612,423 | 420,597 | 32,751 | 0 |
| 44 | 6,612 | 3,549,790,476,756 | 55,465,686,310 | 419,401 | 32,600 | 0 |
| 45 | 6,711 | 3,602,940,697,143 | 56,296,195,612 | 424,612 | 32,808 | 0 |
| 46 | 6,678 | 3,585,223,957,014 | 56,019,192,156 | 422,190 | 32,815 | 0 |
| 47 | 6,777 | 3,638,374,177,401 | 56,849,363,033 | 428,592 | 33,403 | 0 |
| 48 | 6,732 | 3,614,214,986,316 | 56,472,008,982 | 426,388 | 33,262 | 0 |
| 49 | 6,594 | 3,540,126,800,322 | 55,314,462,418 | 417,952 | 32,466 | 0 |
| 50 | 6,780 | 3,639,984,790,140 | 56,874,381,123 | 429,878 | 33,232 | 0 |
| 51 | 6,915 | 3,712,462,363,395 | 58,007,335,632 | 437,885 | 33,890 | 0 |
| 52 | 6,708 | 3,601,330,084,404 | 56,270,840,984 | 425,947 | 33,302 | 0 |
| 53 | 6,750 | 3,623,878,662,750 | 56,623,005,211 | 427,178 | 33,171 | 0 |
| 54 | 6,651 | 3,570,728,442,363 | 55,792,626,537 | 419,791 | 32,566 | 0 |
| 55 | 6,678 | 3,585,223,957,014 | 56,018,895,655 | 423,814 | 33,009 | 0 |
| 56 | 6,363 | 3,416,109,619,419 | 53,376,824,159 | 401,718 | 31,113 | 0 |
| 57 | 6,540 | 3,511,135,771,020 | 54,861,861,099 | 414,440 | 31,918 | 0 |
| 58 | 6,870 | 3,688,303,172,310 | 57,629,945,510 | 433,831 | 33,997 | 0 |
| 59 | 6,453 | 3,464,428,001,589 | 54,131,496,582 | 408,419 | 31,722 | 0 |
| 60 | 6,621 | 3,554,622,314,973 | 55,540,751,888 | 418,145 | 32,631 | 0 |
| 61 | 6,720 | 3,607,772,535,360 | 56,371,521,331 | 426,105 | 33,237 | 0 |
| 62 | 6,468 | 3,472,481,065,284 | 13,564,096,607 | 409,145 | 31,368 | 0 |
| 63 | 6,657 | 3,573,949,667,841 | 55,843,232,201 | 420,141 | 32,704 | 0 |
| 64 | 6,837 | 3,670,586,432,181 | 57,352,754,953 | 433,075 | 33,226 | 0 |
| 65 | 6,822 | 3,662,533,368,486 | 14,306,602,943 | 431,583 | 33,625 | 0 |
| 66 | 6,837 | 3,670,586,432,181 | 57,352,947,699 | 432,121 | 33,572 | 0 |
| 67 | 6,804 | 3,652,869,692,052 | 57,076,039,770 | 430,108 | 33,337 | 0 |
| 68 | 7,008 | 3,762,391,358,304 | 58,787,532,016 | 442,387 | 34,232 | 0 |
| 69 | 6,372 | 3,420,941,457,636 | 53,452,334,413 | 402,169 | 31,190 | 0 |
| 70 | 6,657 | 3,573,949,667,841 | 27,921,480,854 | 421,800 | 32,918 | 0 |
| 71 | 6,684 | 3,588,445,182,492 | 56,069,707,946 | 423,089 | 33,108 | 0 |
| 72 | 6,507 | 3,493,419,030,891 | 54,584,634,099 | 411,795 | 32,060 | 0 |
| 73 | 6,915 | 3,712,462,363,395 | 58,007,274,552 | 437,437 | 34,129 | 0 |
| 74 | 6,813 | 3,657,701,530,269 | 57,151,621,080 | 430,723 | 33,371 | 0 |
| 75 | 6,750 | 3,623,878,662,750 | 56,622,655,502 | 426,553 | 33,008 | 0 |
| Total | 467,399 | 250,932,927,865,287 | 3,660,329,117,725 | 29,570,632 | 2,268,577 | 0 |

## Reproduction

Use Python with NumPy and a C++17 compiler. Start in a fresh directory
for a new arithmetic replay. The screen command can resume a partially
written work tree by loading its completed per-shape files.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt primitive-distance-audit.cpp -o "$D/catalog"
"$D/catalog" --orbit59 > "$D/c59"
python3 -IB asymmetric59-weight18.py "$D/c59" "$D/work" \
    --compare asymmetric59-weight18-screen.json
python3 -IB asymmetric59-determinant18.py "$D/work"
c++ -O3 -std=c++17 -mpopcnt -mpclmul asymmetric59-lift.cpp -o "$D/reference"
python3 -IB asymmetric59-controls.py "$D/reference"
~~~

The reference build may omit the hardware flags. To repeat the vector
audit on a machine supporting AVX-512 with vector carryless multiply
and population count, use the following.

~~~sh
python3 -IB asymmetric59-vector18.py "$D/work" "$D/reference" "$D/vector" \
    --build --compare asymmetric59-vector18-audit.json
python3 -IB asymmetric59-controls.py "$D/vector"
~~~

For a fresh physical replay of orbit 0, continue with the work tree
from the arithmetic replay. The vector executable can replace the
reference executable on a supported machine.

~~~sh
python3 -IB asymmetric59-run18.py "$D/work" --orbits 0 --run "$D/reference"
python3 -IB asymmetric59-run18.py "$D/work" --orbits 0 --verify "$D/v0"
~~~

The run command resumes from checked task records. For independent
workers add `--shard j/n` with each $0\le j<n$ on the same tree. Keep
the executable and shard count fixed. Run verification once after all
shards finish. It regenerates every packet and checks its digest, task
order and saved output. Only the run on fresh inputs repeats the phase
traversal.

The [checkpoint tool](asymmetric59-checkpoint18.py) checks the
arithmetic frontier and all [compressed task arrays](asymmetric59-checkpoint18).
The restore command regenerates each packet and installs the saved
outputs in a fresh tree without a machine-specific plan. The final
command verifies the restored records of shape 0.

~~~sh
python3 -IB asymmetric59-checkpoint18.py check --compare asymmetric59-weight18-results.json
python3 -IB asymmetric59-checkpoint18.py restore --work "$D/restored" --packets \
    --compare asymmetric59-weight18-results.json
python3 -IB asymmetric59-run18.py "$D/restored" --orbits 0 --verify "$D/v0"
~~~
