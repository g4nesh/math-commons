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

Consequently an alignment with exactly 18 changes must have rank 29.
Its deficient letters must agree, with 13 common copies of that
letter and 14 of each other letter. The rank 30 calculation leaves
the 58 asymmetric shapes with matching deficits for separate testing.

## Physical results

The [frontier](asymmetric59-checkpoint18/frontier.json.gz) contains
78,872 tasks with different deficits and 388,527 with matching deficits.
The 76 full audit packets gave 4,844 nonzero fillings, including 371
balanced ones and no pair.

The [physical receipt](asymmetric59-weight18-results.json) covers
**40 of 76 shapes** and **222,917 of 467,399 tasks**. It includes
18 of 18 shapes with distinct deficits and 22 of 58 with matching
deficits. Only completed shapes appear here. The other 244,482 tasks
are outside this receipt. The weight-18 search remains open.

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
| 19 | 6,594 | 3,540,126,800,322 | 13,828,614,885 | 417,276 | 31,957 | 0 |
| 21 | 6,657 | 3,573,949,667,841 | 55,843,387,966 | 421,480 | 32,478 | 0 |
| 23 | 6,489 | 3,483,755,354,457 | 54,433,367,951 | 411,366 | 31,723 | 0 |
| 29 | 6,615 | 3,551,401,089,495 | 55,491,024,109 | 418,883 | 32,456 | 0 |
| 31 | 6,606 | 3,546,569,251,278 | 55,415,255,256 | 418,846 | 32,402 | 0 |
| 32 | 6,462 | 3,469,259,839,806 | 54,206,976,296 | 408,586 | 31,642 | 0 |
| 33 | 6,564 | 3,524,020,672,932 | 55,062,967,991 | 415,409 | 32,245 | 0 |
| 34 | 6,627 | 3,557,843,540,451 | 55,591,005,661 | 419,837 | 32,423 | 0 |
| 36 | 6,486 | 3,482,144,741,718 | 54,408,862,399 | 410,187 | 31,919 | 0 |
| 38 | 6,459 | 3,467,649,227,067 | 54,182,386,730 | 408,089 | 31,447 | 0 |
| 43 | 6,648 | 3,569,117,829,624 | 55,767,612,423 | 420,597 | 32,751 | 0 |
| 44 | 6,612 | 3,549,790,476,756 | 55,465,686,310 | 419,401 | 32,600 | 0 |
| 49 | 6,594 | 3,540,126,800,322 | 55,314,462,418 | 417,952 | 32,466 | 0 |
| 54 | 6,651 | 3,570,728,442,363 | 55,792,626,537 | 419,791 | 32,566 | 0 |
| 56 | 6,363 | 3,416,109,619,419 | 53,376,824,159 | 401,718 | 31,113 | 0 |
| 57 | 6,540 | 3,511,135,771,020 | 54,861,861,099 | 414,440 | 31,918 | 0 |
| 59 | 6,453 | 3,464,428,001,589 | 54,131,496,582 | 408,419 | 31,722 | 0 |
| 60 | 6,621 | 3,554,622,314,973 | 55,540,751,888 | 418,145 | 32,631 | 0 |
| 62 | 6,468 | 3,472,481,065,284 | 13,564,096,607 | 409,145 | 31,368 | 0 |
| 63 | 6,657 | 3,573,949,667,841 | 55,843,232,201 | 420,141 | 32,704 | 0 |
| 69 | 6,372 | 3,420,941,457,636 | 53,452,334,413 | 402,169 | 31,190 | 0 |
| 72 | 6,507 | 3,493,419,030,891 | 54,584,634,099 | 411,795 | 32,060 | 0 |
| Total | 222,917 | 119,677,653,313,221 | 1,751,257,323,473 | 14,104,062 | 1,066,726 | 0 |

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
