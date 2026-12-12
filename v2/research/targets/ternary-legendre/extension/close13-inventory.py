"""Recover a color from a small symmetric difference with a translated mate."""
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TRANS = runpy.run_path(str(HERE/"translate13.py"))
SHORT, Ring = TRANS["SHORT"],TRANS["Ring"]
need, bits = TRANS["need"],TRANS["bits"]


def inverse(r,v):
    # The exponent is 2^(p-1)-2. At the trivial root take zero.
    base = v^1
    def times(x,y):
        z = 0
        for j in bits(x):
            z ^= r.rot(y,j)
        return z
    m = 1
    b = base
    for _ in range(r.p-2):
        b = times(b,b)
        m = times(m,b)
    need(times(base,m)==r.all^1 and not m.bit_count()%2 and m^r.star(m)==r.all^1,
         "inverse at primitive roots")
    return m


def centered(p,w):
    from math import comb
    rows = []
    for prefix in combinations(range(p),w-1):
        j = (-sum(prefix))%p
        if j>prefix[-1]:
            sites = (*prefix,j)
            rows.append((sum(1<<i for i in sites),sites))
    need(len(rows)*p==comb(p,w),"centered count")
    return rows


def recover(r,v,words):
    m = inverse(r,v)
    columns = [r.rot(m,j) for j in range(r.p)]
    masks = []
    for delta,sites in words:
        a = 0
        for i in sites:
            a ^= columns[i]
        if a.bit_count()==r.p-r.h+1:
            a ^= r.all
        elif a.bit_count()!=r.h:
            continue
        b = a^delta
        if a.bit_count()==b.bit_count():
            masks.append((delta,a))
    return m,masks


if __name__=="__main__":
    for p in (53,59):
        words = {w:centered(p,w) for w in (2,4)}
        for support in SHORT["masks"](p):
            counts = [0]*4
            ring = Ring(p,support)
            classes = TRANS["plan"](p,support)
            for v,shifts in classes:
                for j,w in enumerate((2,4)):
                    m,items = recover(ring,v,words[w])
                    for delta,a in items:
                        need(ring.rot(ring.image(a),shifts[0])==a^delta,"image")
                        counts[2*j+int(a.bit_count()==ring.h)]+=1
            print(p,support,len(classes),counts,flush=True)
