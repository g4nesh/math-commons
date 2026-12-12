# How much can happen outside an entire common color?

At length 53 or 59, suppose a color in each word occupies exactly the same sites \(E\). After separate phase rotations name this color 1 in both words. On the other sites the remaining two letters either agree (set \(C\)) or are interchanged (set \(S\)). Then:

* At 53 [at least ten sites belong to \(C\)](common-agree-eight.md) and [at least nine to \(S\)](common-switch-eight.md). A shared deficient color at 53 requires at least ten switches. At 59 [at least eight sites switch](common-color-seven.md) and at least nine agree outside the shared color, since [eight extra agreements are excluded](common-agree-eight.md). A shared deficient color forces both counts to be even.
* None of \(E,S,C\) admits an ordinary reflection about any center. These three sets and their complements have [six distinct affine orbits of full size](shared-phase-orbits.md).
* After fixing \(E\), the Hamming distances from the first row to the second row and to its entrywise conjugate are \(|S|\) and \(|C|\). The bounds hold simultaneously at any alignment preserving the original pair equations.

The existing [three-change](three-mixed.md) and [two-letter four-change](four-frontier-shared.md) exclusions give the initial lower bound of five for \(S\). This note proves the initial bound of five for \(C\), which can count different positions. It also gives the reflection obstruction at every distance.

At both periods the [winding parity identity](common-color-parity.md)
requires at least two odd windings up to sign and determines the
second word from the first and the normalized shared set.

## The three blocks have the same binary phase

Let \(W\) take values \(+1,-1\) on \(C\) according as the common letter is \(\omega,\omega^2\), and vanish elsewhere. Let \(\delta\) take values \(+1,-1\) on \(S\) according to the orientation of the switch. Use \(Z\) for the cyclic shift, star for reversal, and \(J\) for the all-ones element. Put \(p=3h-1\), \(e=|E|\). As in the [common-color equations](four-frontier-shared.md), the two ordinary complex words are
\[
 (3E-J+i\sqrt3(W+\delta))/2,\qquad
 (3E-J+i\sqrt3(W-\delta))/2 .
\]
Their target cyclic correlation gives the exact equations
\[
 EW^*=WE^*,\qquad
 3EE^*+WW^*+\delta\delta^*=4h+(2e-h-1)J. \tag{1}
\]
These equations allow any size for \(S\). Each row has letter counts \(h-1,h,h\). If \(S\) is empty, the words are equal, and if \(C\) is empty, they are conjugates. The complete affine-copy exclusions at [53](affine53-words.md) and [59](affine59-search.md) rule out both possibilities.

At either target, 2 generates the nonzero residues modulo \(p\). Every nonempty proper binary indicator is consequently invertible at a primitive binary root: the minimal polynomial there is \(\Phi_p\), of degree \(p-1\), and its only nonzero binary multiple of degree at most \(p-1\) is \(J\). Write \(r(F)=F/F^*\) in this field. From \(W=C\bmod2\) and (1) we have \(r(E)=r(C)\). Since \(S=E+C\) at the primitive binary root, \(r(S)\) is the same. A set \(F\) has reflection \(i\mapsto a-i\) exactly when \(r(F)=Z^a\). Indeed the difference \(F-Z^aF^*\) already vanishes at 1, so vanishing at a primitive root forces the entire coefficient list to vanish. Thus a reflection center of any one block reflects all three.

Translate a common center to 0. Now \(E=E^*\) over the integers, and (1) gives \(W=W^*\) because \(E\) is nonzero at a primitive complex root and the difference has zero augmentation. The common nonreal labels therefore agree at \(i\) and \(-i\) on \(C\). On the other hand, reduce the two phase words \(X,Y\) modulo 2. Their characteristic-two difference is the binary mask \(S\), and its conjugate reversal is itself. The [binary pair identity](two-changes.md) yields \(S(Y-X^\dagger)=0\). The mask is invertible at both primitive factors over the four-element field: a primitive root has the same degree \(p-1\) over the binary field and \(S\) has binary coefficients. Therefore \(Y=X^\dagger+cJ\). All three nonzero field elements occur in each word, so any nonzero \(c\) would create a zero symbol. Hence \(Y=X^\dagger\), also in physical digits. At a site in \(C\), its common label would then equal its own conjugate, which is impossible for \(\omega,\omega^2\). This proves the reflection obstruction for any proper three-block arrangement with 2 primitive.

A nontrivial affine symmetry of the common color at a target prime would have one fixed point and other cycles of equal length \(m\mid p-1\). Translations cannot fix a nonempty proper set. An even \(m\) gives a reflection by taking a power. At 53 the only possible nontrivial odd \(m\) is 13, whereas neither 17 nor 18 is 0 or 1 modulo 13. At 59 the only such \(m\) is 29, incompatible with \(e=19,20\).

## Up to four further agreements

A one- or two-site set is always reflected. When \(|C|\) is even, the two common nonreal letter counts must be equal. Indeed their difference is the average of the two rows' differences between their \(\omega\) and \(\omega^2\) counts. It lies between \(-1\) and \(1\), and it has the parity of \(|C|\). Thus \(W(1)=0\). Differentiating \(EW^*=WE^*\) at \(Z=1\) modulo \(p\) gives \(e\sum_i iW_i=W(1)\sum_i iE_i\). This derivative is well-defined in the cyclic ring in characteristic \(p\). For \(|C|=4\), the sum of the two positive positions must equal the sum of the two negative positions modulo \(p\). The four points have a common reflection, already excluded.

For \(|C|=3\), the common color must have size \(h\): if \(e=h-1\), the other two letters occur equally often in both rows, forcing equal counts of the two switch directions and even \(|S|,|C|\). Conjugating both rows permits taking \(W\) positive at two sites and negative at one. Translate the negative site to 0, dilate one positive site to 1, and call the other \(t\). Exchanging the positive sites identifies \(t\) with \(t^{-1}\). Removing reflected three-site supports leaves exactly 24 templates at 53 and 27 at 59.

In the binary primitive field \(E/C\) is fixed by reversal. Its unique lift of augmentation zero is a sum of \(Z^j+Z^{-j}\), \(1\le j\le(p-1)/2\). As \(|E|=h\) is even, every admissible binary mask \(E\) is a sum of \(C(Z^j+Z^{-j})\) in the full cyclic ring. Impose zeros at \(0,1,t\) by linear elimination and enumerate the resulting space. Require weight \(h\). Over the integers the list \(E(s+1)+E(s+t)-E(s)\) must be symmetric. Its parity is already symmetric. Checking its \(-1\) and \(2\) level sets verifies the remaining information exactly.

For each surviving \(E\), write \(\delta=S-2F\) for \(F\subset S\). The two compositions now require \(|F|=h-2\). Interchanging the rows lets us exclude the first switch from \(F\). At nonzero lag \(j\) the second equation of (1), reduced modulo four, is the binary linear equation
\[
 (FS^*+SF^*)_j=
 [3EE^*+WW^*+SS^*-(h-1)J]_j/2\bmod2.
\]
Reject an odd numerator. Enumerate every solution and require its physical weight and the full integer equation.

| Period | Binary masks | Of weight \(h\) | Exact skew | Soluble systems | Balanced signed fills | Exact pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 402,653,184 | 12,841,464 | 2,973 | 0 | 0 | 0 |
| 59 | 3,623,878,656 | 78,875,661 | 7,664 | 4,103 | 194,036 | 0 |

The [53 receipt](common-color-three53.json) and [59 receipt](common-color-three59.json) list every orientation. The small checker compares the full physical search at period 11 to direct subset choices and recovers a planted pair with a nonconstant prescribed correlation. It also checks the common-phase and reflection statements on all nonempty ordered three-block partitions at 5 and 11.

~~~sh
D=$(mktemp -d)
c++ -O3 -std=c++17 common-color-three.cpp -o "$D/common"
python3 -IB common-color-phase.py --controls "$D/common"
python3 -IB common-color-phase.py --p 53 --binary "$D/common" --compare common-color-three53.json
python3 -IB common-color-phase.py --p 59 --binary "$D/common" --compare common-color-three59.json
~~~

The [enumerator](common-color-three.cpp) takes one normalized \(t\) at a time. The [checker](common-color-phase.py) independently derives the orbit list, binary dimensions and the original transition counts of every reported pair.
