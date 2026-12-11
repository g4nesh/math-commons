"""Compare primitive overlap parities with both quotient alphabets in characteristic two."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import runpy

C = runpy.run_path(str(Path(__file__).with_name("color-norms59.py")))
mul, bar, reverse = C["mul"], C["bar"], C["reverse"]
colors, table, need = C["colors"], C["table"], C["require"]


def dagger(x):
    return reverse(bar(x))


def inverse(x):
    p = len(x)
    # Both primitive factors have degree (p-1)/2 over the four-element field.
    # Multiply the powers x^(2^i) for 1 <= i <= p-2.
    unit = bytes([1]+[0]*(p-1))
    acc, y = unit, x
    for _ in range(p-2):
        y = mul(y,y)
        acc = mul(acc,y)
    return acc if mul(x,acc) == unit else None


def signatures(x):
    out = {}
    for color in colors:
        mask = bytes(int(v==color) for v in x)
        out[color] = C["primitive"](mul(mask,reverse(mask)))
    return out


def predicted(u, adjoint):
    letters = set(u)
    need(len(letters)>1, "constant quotient")
    if len(letters)>2:
        return set()
    a,b = letters
    mapping = set()
    for c in colors:
        d = table[a^b][c]
        mapping.add((c, table[d][d] if adjoint else d))
    return mapping


def compare(x, inv, sx, y, sy):
    u, w = mul(y,inv), mul(dagger(y),inv)
    direct = {(a,b) for a in colors for b in colors if sx[a]==sy[b]}
    expected = predicted(u,False) | predicted(w,True)
    need(direct==expected and len(direct) in (0,3,5), "quotient comparison")
    if len(x) in (5,53):
        need(bool(direct)==((1,1) in direct)==(set(u)=={0,1} or set(w)=={0,1}),
             "deficient masks")
        need(all((a==1)==(b==1) for a,b in direct), "unequal weights")
    return u,w,direct


def small(p):
    h = (p+1)//3
    groups = defaultdict(list)
    for a in combinations(range(p),h-1):
        if sum(a)%p:
            continue
        for b in combinations([i for i in range(p) if i not in a],h):
            word = bytes(1 if i in a else 2 if i in b else 3 for i in range(p))
            inv = inverse(word)
            if inv is not None:
                groups[mul(word,dagger(word))].append((word,inv,signatures(word)))
    counts = Counter()
    for rows in groups.values():
        for (x,inv,sx),(y,_,sy) in combinations_with_replacement(rows,2):
            _,_,matches = compare(x,inv,sx,y,sy)
            counts[len(matches)] += 1
    print(p, "unit rows", sum(map(len,groups.values())), "equal-norm comparisons",dict(counts))
    return counts


def example(p, support, marked, deficient, dense):
    # Balanced words with equal reduced autocorrelations. Positions of letters
    # 3 and 1 are prescribed, and the output is formed by direct convolution.
    h = (p+1)//3
    need(not (marked&deficient) and marked.bit_count()==h and deficient.bit_count()==h-1,
         "input composition")
    x = bytes(3 if marked>>i&1 else 1 if deficient>>i&1 else 2 for i in range(p))
    v = bytes((support>>i)&1 for i in range(p))
    op = bytes(table[3][t^3] for t in v) if dense else v
    y = mul(op,x)
    inv = inverse(x)
    need(inv is not None and inverse(y) is not None and mul(x,dagger(x))==mul(y,dagger(y)),
         "unit or profile")
    need([y.count(t) for t in colors]==[h-1,h,h], "output composition")
    for adjoint,partner in enumerate((y,dagger(y))):
        u,w,match = compare(x,inv,signatures(x),partner,signatures(partner))
        expected = {(1,3),(2,1),(3,2)} if dense else {(1,1),(2,2),(3,3)}
        if adjoint:
            expected = {(i,table[j][j]) for i,j in expected}
        need(op == (w if adjoint else u) and match == expected, "example quotient")
        print(p, "alphabets", sorted(set(u)), sorted(set(w)), "matches",sorted(match))


if __name__ == "__main__":
    need(small(5)=={5:4}, "period-5 totals")
    need(small(11)=={0:520,3:1805,5:240}, "period-11 totals")
    example(53,81536280954894,8980810975675902,534735361,False)
    example(59,42147678219,574773001955313150,133078432256,False)
    example(59,42147678219,574773001955313150,64147036673,True)
