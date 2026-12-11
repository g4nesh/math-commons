# Testing arbitrary mates at the six-lag reflection boundary

At period 53, a component of a ternary Legendre pair with exactly one unequal opposed pair about an ordinary reflection center must have **at least eight and at most sixteen nonreal lags up to sign**, always an even number. Here a lag is nonreal when the periodic autocorrelation has a nonzero imaginary part. The other component has the opposite imaginary part at each lag and is otherwise unrestricted. The earlier [one-split enumeration](one-split-spectrum.md) left 427 possible words at six lags. The arithmetic and physical checks below exclude a mate for every one of them.

At period 59 the same arithmetic excludes 213 of the 251 words on the six-lag boundary. The [complete physical search](one-split-six-physical59.md) excludes all 38 remaining words with an unrestricted mate. The number of nonreal lags up to sign is thus **even and between eight and eighteen**. Neither period has a known pair from these calculations.

## The norm that a mate would supply

Write \(p=3h-1\), \(J=\sum Z^j\), and rotate the first and second alphabets to put their deficient color at digit zero. Let \(X,Y\) be their words in cube roots at \(Z=\zeta_p\). In \(K=\mathbb Q(\omega,\zeta_p)\) with real subfield \(F=K^+\), an actual mate yields the algebraic integer
\[
 P=(Y-J)/(\omega-1)=\mathbf1_{y=1}-\omega^2\mathbf1_{y=2},
 \qquad P\bar P=H=(2(p+1)-X\bar X)/3 .
\]
Consequently \(n=N_{F/\mathbb Q}H=N_{K/\mathbb Q}P\). The checker obtains \(n\) as an integer resultant in the real field. A second computation partitions the evaluations of \(H\) at split primes by the quadratic character of the frequency. These two products reconstruct \(T=N_{F/\mathbb Q(R)}H=(u+vR)/2\) and its conjugate by CRT. The sign of \(R\) is fixed by the quadratic Gauss sum. The second computation checks \(u^2-R^2v^2=4n\). The elementary bound \(|X|\le p\) bounds the absolute values of both embeddings of \(T\) before signed CRT recovery. For all 678 rows \(n>0\) and \(\gcd(n,3p)=1\). [Arithmetic checker](one-split-six.py) · [Exact norms and projections](fixed-row-projections.py)

The following tests rule out integral norms. Each table row records the first successful exclusion. A unitary divisor means a divisor coprime to its complementary factor.

1. For a rational prime \(q\nmid 3p\), all primes of \(K\) above it have residue degree \(\operatorname{ord}_{3p}(q)\). The exponent of \(q\) in \(n\) must be a multiple of that degree. Hence every unitary divisor of \(n\) is \(1\bmod 3p\). A single certified counterexample suffices without factoring the rest.
2. Write \(A=1+2\omega\), \(g^2=(-1)^{(p-1)/2}p\) with \(g\) the oriented positional Gauss sum. In \(K_0=\mathbb Q(A,g)\), take \((B,R)=(Ag,g)\) at 53 and \((B,R)=(g,Ag)\) at 59. Put \(\Gamma=N_{K/K_0}P\). Its three quadratic projections are \(M=N_{K/\mathbb Q(\omega)}P\), \(\beta=N_{K/\mathbb Q(B)}P\) and \(T\). At the positional prime, \(P\) specializes to \(h(2+\omega)\). Thus \(M\equiv-\omega\bmod p\). At a split Eisenstein prime over \(q\), its exponent in \(M\) must be divisible by \(\operatorname{ord}_p(q)\). Reduction at \(1-\omega\) gives the signed row \(y\). For the similarly signed first row \(x\), the [digit norm equation](ternary-lift.md) gives \(yy^*=2h-xx^*\bmod3\). The product over opposite frequencies determines \(M\bmod(1-\omega)\) from \(x\) alone.
3. The conjugates of \(P\) in the norm defining \(\beta\) reduce at the positional prime to equal numbers of \(h(2+\omega)\) and its conjugate. Hence the residue of \(\beta\) is \(3^{(p-1)/2}\bmod p\). At 53, the norm defining \(\beta\) uses each nonzero positional frequency once. Modulo the prime above 3 the two choices of \(\omega\) coincide, so its residue agrees with that of \(M\). At 59, each frequency in the subgroup is paired with both choices of \(\omega\). The two reductions of \(\beta\) at the split prime 3 must therefore be squares in \(\mathbb F_3\). Using the exact factorization, enumerate the quadratic integers of norm \(n\) meeting these conditions.
4. The [biquadratic reconstruction](four-frontier-quartic.md) enumerates the possible integral \(\Gamma\) with the prescribed projections. It checks the positional residue \([h(2+\omega)]^{(p-1)/2}\). At a totally split rational prime occurring simply in \(n\), the zero of \(H\) selects two conjugate places for \(P\). At least one of their restrictions must annihilate \(\Gamma\). Every arithmetic classification can be checked from the [ordered factor and divisor records](one-split-six-data.json). A composite cofactor or a surviving algebraic generator leaves the physical word undecided.

| First decisive test | 53 | 59 |
|---|---:|---:|
| Unitary divisor | 296 | 149 |
| Eisenstein projection | 67 | 55 |
| Other imaginary quadratic projection | 17 | 6 |
| Biquadratic projection | 4 | 3 |
| Residual with incomplete factorization | 36 | 32 |
| Residual with complete factorization | 7 | 6 |
| Total | 427 | 251 |

The arithmetic verifier regenerates the six-lag catalog, checks the normalized digit masks, each divisor or factorization, and the two norm computations. Four physical rows from genuine pairs at periods 11 and 17 pass the projection tests.

## Searching every mate of a residual word

A candidate second row is uniquely translated so that the centroid of its deficient color is zero. For a fixed first row, the [second moment of this mask is fixed](ternary-lift.md#centered-moments-of-the-deficient-masks), and the fourth moment must pass an explicit square test. A common dilation groups first rows by second moment into zero, squares and nonsquares. Write the two mask halves at the positive and negative radii separately. Matching their first moments and complementary second moments enumerates all possibilities. A mask and its reversal are equivalent because conjugating and reversing the second word preserves its autocorrelation. At equal half sizes use the lower radius mask first, including equality once.

For every surviving deficient mask and every pair of opposite frequencies, the [fixed-row discriminant](fixed-row-mates.md) must be square at each chosen split prime. The batch program tests up to 64 different first rows on the same candidate mask. The Python replay independently reconstructs the dilation and the number of joins for each cut by subset dynamic programming, verifies every emitted mask against the stored moments and first split prime, and retests it at a second prime. Any mask surviving both is sent to the exact characteristic-three two-orientation reconstruction, followed by literal integer correlations. The small controls independently recover all mates in four fixed-row tests at 11 and 17. [Search](fixed-row-batch.cpp) · [Mask and count verifier](fixed-row-batch.py)

At 53, the search ran on 55 distinct rows selected before the last arithmetic refinements. They include all 43 arithmetic residuals. The batch emitted 4,212 first-row/mask entries and the seven single-row replays emitted 1,330. Every entry failed at the second prime. Both searches use 107 followed by 743. The [compressed search receipt](one-split-six-physical53.json.gz) includes the inputs and output for every cut, and a [short summary](one-split-six-physical53.json) gives coverage of the arithmetic residuals. As with any exhaustive run, a full regeneration checks that the search emitted every survivor. The portable receipt replay checks its recorded coverage, counts, emitted candidates and source pins.

## Reproduce from this directory

The arithmetic scripts use Python FLINT. The physical replay uses standard Python. A fresh batch can use the exported arithmetic residuals alone, whereas the archived 53 campaign also tested twelve rows later excluded arithmetically.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 one-split-spectrum.cpp -o "$D/spectra"
c++ -O3 -std=c++17 fixed-row-batch.cpp -o "$D/batch"
python3 -B fixed-row-projections.py
python3 -B one-split-six.py "$D/spectra" --p 53 --export "$D/rows.json"
python3 -B one-split-six.py "$D/spectra" --p 59
python3 -IB fixed-row-batch.py controls "$D/batch"
python3 -IB fixed-row-evidence.py replay one-split-six-physical53.json.gz --complete
python3 -IB fixed-row-evidence.py replay one-split-six-physical59.json.gz --complete
python3 -IB one-split-six-59-mask-count.py
python3 -IB fixed-row-batch.py prepare "$D/rows.json" "$D/new"
~~~

For each group key in the generated manifest, run the search with the binary path and all declared cuts. At 53 these are cuts 0 through 17, and at 59 cuts 0 through 19. For example the following reruns the complete fresh 53 batch from the preceding block.

~~~sh
for packet in "$D"/new/*.packet; do
  group=$(basename "$packet" .packet)
  for cut in $(seq 0 17); do
    python3 -IB fixed-row-batch.py run "$D/new" "$group" "$D/batch" --slices 1 --slice 0 --cut "$cut"
  done
  python3 -IB fixed-row-batch.py audit "$D/new" "$group" --slices 1
done
python3 -IB fixed-row-evidence.py pack "$D/new" "$D/rebuilt.json.gz" --slices 1 --complete
~~~
