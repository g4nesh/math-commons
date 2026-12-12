"""Cross-check coverage of the five-edit receipts, without importing the solver."""
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def need(cond):
    if not cond:
        raise ValueError("coverage mismatch")


def normalized(p,s):
    for j,k in permutations(s,2):
        a = pow(k-j,-1,p)
        yield tuple(sorted(a*(x-j)%p for x in s))


def shapes(p,max_width):
    # Enumerate every subset of an interval. The first occurrence
    # of a normalized class is in its least possible diameter.
    seen = {}
    for w in range(4,max_width+1):
        for s in combinations(range(w+1),5):
            seen.setdefault(min(normalized(p,s)),w)
    return seen


def changes():
    arrows = list(permutations(range(3),2))
    out = set()
    for word in product(arrows,repeat=5):
        a,b = zip(*word)
        delta = sorted(a.count(i)-b.count(i) for i in range(3))
        if delta in ([0,0,0],[-1,0,1]):
            out.add(word)
    need(len(out)==2400)
    return out


def expand(p,sites,cases,expected):
    arrows = ((0,1),(2,1),(2,0),(1,0),(1,2),(0,2))
    # Recover every affine symmetry using the image of the first point.
    perms = []
    for a in range(1,p):
        for b in sites:
            image = [(a*j+b)%p for j in sites]
            if set(image)==set(sites):
                perms.append([sites.index(i) for i in image])
    seen = set()
    for k,*_ in cases:
        edits = [arrows[int(c)] for c in k]
        orbit = set()
        for g in permutations(range(3)):
            for perm in perms:
                word = tuple((g[edits[i][0]],g[edits[i][1]]) for i in perm)
                orbit.add(word)
                orbit.add(tuple((b,a) for a,b in word))
        need(seen.isdisjoint(orbit))
        seen.update(orbit)
    need(seen==expected)
    return p*(p-1)//len(perms)


def audit(p,receipts):
    expected = changes()
    remaining = shapes(p,len(receipts)+3)
    total = 0
    for w,data in enumerate(receipts,4):
        need(data["diameter"]==w)
        covered = []
        for row in data["rows"]:
            if row["period"]!=p:
                continue
            sites = tuple(map(int,row["shape"]))
            need(len(set(sites))==5 and sites[0]==0 and sites[-1]==w)
            need(remaining.pop(min(normalized(p,sites)))==w)
            covered.append(expand(p,sites,row["cases"],expected))
        total += sum(covered)
        print(p,w,len(covered),sum(covered),total)
    need(not remaining)


if __name__=="__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("diameter",type=int,choices=range(4,10))
    a = ap.parse_args()
    receipts = [json.loads((HERE/f"five-progressions-{w}.json").read_bytes())
                for w in range(4,a.diameter+1)]
    for p in (53,59):
        audit(p,receipts)
