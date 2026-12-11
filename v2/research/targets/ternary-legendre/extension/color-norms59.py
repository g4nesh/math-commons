"""Check color norm matching on all balanced rows at 11 and the 528 operators at 59."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
G = runpy.run_path(str(HERE/"primitive-zero-quotients59.py"))
mul = runpy.run_path(str(HERE/"one-alignment59.py"))["multiply"]
require, table = G["require"], G["MUL"]
colors = (1, 2, 3)


def primitive(word):
    """The kernel of both primitive projections consists of constant words."""
    return bytes(x ^ word[0] for x in word)


def reverse(word):
    return word[:1] + word[:0:-1]


def bar(word):
    return bytes(table[x][x] for x in word)


def scale(word, phase):
    return bytes(table[phase][x] for x in word)


def period11():
    p = 11
    squares = {j*j % p for j in range(1, p)}
    e = bytes(1 if i == 0 else 2 if i in squares else 3 for i in range(p))
    require(mul(e,e) == e and not any(mul(e, bar(e))), "projectors")
    groups = defaultdict(list)
    singular = 0
    for a in combinations(range(p), 3):
        if sum(a) % p:
            continue
        for b in combinations([j for j in range(p) if j not in a], 4):
            word = bytes(1 if j in a else 2 if j in b else 3 for j in range(p))
            if not all(any(mul(f, word)) for f in (e, bar(e))):
                singular += 1
                continue
            masks = {v: bytes(int(x == v) for x in word) for v in colors}
            signatures = {v: primitive(mul(m, reverse(m))) for v, m in masks.items()}
            require(len(set(signatures.values())) >= 2, "three equal norms")
            prod = primitive(mul(word, reverse(word)))
            profile = mul(word, bar(reverse(word)))
            groups[profile].append((word, masks, signatures, prod))
    total = sum(map(len, groups.values()))
    require(total + singular == 1050, "normalized rows")
    counts, orientations = Counter(), Counter()
    for rows in groups.values():
        for (x, a, h, s), (y, b, k, t) in combinations_with_replacement(rows, 2):
            matches = {(i,j) for i in colors for j in colors if h[i] == k[j]}
            same = {(i,j) for i in colors for j in colors if scale(s,i) == scale(t,j)}
            opposite = {(i,j) for i in colors for j in colors
                        if scale(s,i) == scale(bar(t), table[j][j])}
            require(matches == same | opposite and len(matches) in (0, 3, 5), "norm matches")
            require(len(same) in (0,3) and len(opposite) in (0,3), "permutation")
            counts[len(matches)] += 1
            if x == y or x == bar(reverse(y)):
                continue
            for i,j in matches:
                for shift in range(p):
                    m = a[i][shift:] + a[i][:shift]
                    if m == b[j]:
                        require((i,j) in opposite and (i,j) not in same, "translated color")
                        orientations["translated"] += 1
                    if reverse(m) == b[j]:
                        require((i,j) in same and (i,j) not in opposite, "reflected color")
                        orientations["reflected"] += 1
    require((total,singular,len(groups)) == (1040,10,340), "unit rows and profiles")
    require(counts == {0:520,3:1805,5:240}, "comparison counts")
    require(orientations == {"reflected":250,"translated":250}, "orientation counts")
    print("11 rows", total, "singular", singular, "profiles", len(groups))
    print("unordered comparisons including self", dict(sorted(counts.items())))
    print("individual matches outside phase shifts and adjoints", dict(orientations))


def period59():
    e, f, j, one = (G[key] for key in ("E", "F", "J", "ONE"))
    scalars = {primitive(scale(one,v)) for v in colors}
    profile = Counter()
    for d in range(59):
        for phase in colors:
            if (d,phase) == (0,1):
                continue
            t = G["add"](e, G["monomial"](f,phase,d))
            for v in colors:
                u = G["add"](t,scale(j,v))
                require(mul(u,bar(reverse(u))) == one, "operator norm")
                test = primitive(mul(u,reverse(u))) in scalars
                require(test == (d == 0), "scalar on the primitive part")
                profile[test] += 1
    require(profile == {True:6,False:522}, "operator coverage")
    print("59 operators", sum(profile.values()), "scalar", profile[True],
          "nonscalar", profile[False])


if __name__ == "__main__":
    period11()
    period59()
