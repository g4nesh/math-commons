"""Small independent checks for the two-label deletion and its sharp cutoff."""
from itertools import combinations
from pathlib import Path
from runpy import run_path
from collections import Counter

def bounds(entries):
    # row = (membership, flag, weights, half-degrees)
    W={i for i,(_,_,w,_) in enumerate(entries) if w[4]}
    U=set(range(len(entries)))-W
    assert all(not m and not x[1] and not x[2] for i,(m,k,x,l) in enumerate(entries) if i in W)
    assert all(not k for m,k,x,l in entries)
    used=sum(sum(x) for m,k,x,l in entries)+5
    for group in (W,U):
        for i,j in combinations(group,2):
            assert any(u==v==0 for u,v in zip(entries[i][2],entries[j][2]))
            used+=1
    return len(W),len(U),70-used

raw=run_path('rows.py')
G=list(raw['modes']())[3]
assert G==(3,0,0,0,0)
# Reconstruct row IDs using the same input order, not C++ state.
index={}
for H,p in raw['columns'](G):
    for m in range(4):
        for r,t in raw['info'](G,H,p,m):
            index.setdefault((r,m),len(index))
rows=[(m,*r) for r,m in index]
seen=0
for line in Path('32.log').read_text().splitlines():
    if not line.startswith('cut '):continue
    ids=list(map(int,line.split(' rows ')[1].split()))
    assert len(ids)==11
    table=[rows[i] for i in ids]
    assert bounds(table)==(5,6,5)
    assert sorted(Counter(t[0] for t in table).items())==[(0,6),(1,2),(2,2),(3,1)]
    assert tuple(sum(t[3][i] for t in table) for i in range(5))==(5,5,4,5,5)
    seen+=1
assert seen==2
print('Residual tables reconstructed',seen)
# Up to independently permuting the two sides, a 3-matching is diagonal.
diag={(i,i) for i in range(3)}
rest=sorted({(i,j) for i in range(5) for j in range(6)}-diag)
def admissible(E):
    degrees=[sum(i==a for i,j in E)+sum(j==a for i,j in E) for a in range(3)]
    return min(degrees)>=3 and sum(x<4 for x in degrees)<=1
trials=0
for count in range(3):
    for more in combinations(rest,count):
        trials+=1
        assert not admissible(diag|set(more))
assert admissible(diag|{(0,1),(1,2),(2,0)})
print('At most five crossings rejected',trials,'six-edge control retained')
# A simple triangle is possible only with a +1 pair at unit weight.
for n in (3,4):
    edges=list(combinations(range(n),2))
    even=set()
    for m in range(1,1<<len(edges)):
        D=Counter(i for j,e in enumerate(edges) if m>>j&1 for i in e)
        if all(x%2==0 for x in D.values()):even.add(sum(D.values())//2)
    assert even==set(range(3,n+1))
print('Three- and four-vertex link bounds checked')
