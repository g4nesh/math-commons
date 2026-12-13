from itertools import combinations,product
from runpy import run_path
from pathlib import Path
P=run_path(str(Path(__file__).with_name("rows.py")))
if not __debug__:raise SystemExit("Enable assertions")
V=range(5)
G=P['modes']
allsets=[set(t) for size in range(3) for t in combinations(V,size) if size!=2 or (t[1]-t[0]) in (1,4)]
def support(g):
    return tuple(frozenset(i for i,z in enumerate(g) if z&m) for m in (1,2))
def maps(g):
    for d,r in product((1,-1),V):
        t=tuple(frozenset((d*i+r)%5 for i in v) for v in support(g))
        yield t,d,r
allmodes={(frozenset(x),frozenset(y)) for x,y in product(allsets,repeat=2)}
seen=set()
for j,g in enumerate(G()):
    orbit={z for t,d,r in maps(g) for z in (t,t[::-1])}
    assert not seen&orbit
    seen|=orbit
    sizes=set()
    for H,p in P['columns'](g):
        assert H not in sizes
        for t,d,r in maps(g):
            if t in (support(g),support(g)[::-1]):
                sizes.add(tuple(H[(d*i+r+(d==-1))%5] for i in V))
    assert sizes=={H for H in product(range(3,7),repeat=5) if sum(H)>=22 and sum(h in (3,6) for h in H)<=1}
assert seen==allmodes
print("Ordered intersection patterns, orbit count, unquotiented column lists",len(seen),len(list(G())),len(sizes))
R=P["rows"]
ordinary=R((0,)*5)
assert {r for r in ordinary if sum(r[2])==2}==set(P['TYPES'])
special=(0,(0,0,1,1,1),(0,-1,1,1,1))
assert special in R((3,3,0,0,0)) and special not in R((1,1,0,0,0))
print("Ordinary cost-two types and shared signed row control passed")
for n in range(3,7):
    even=[q for q in combinations(combinations(range(7),2),n) if all(sum(i in e for e in q)%2==0 for i in range(7))]
    assert even and all(len(set().union(*q))>=3 for q in even)
    if n<6:assert all(len(set().union(*q))==n for q in even)
    print("Simple even links on seven labels",n,len(even))
