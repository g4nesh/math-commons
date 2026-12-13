"""Small independent controls. Local examples do not assert a global gate."""
from itertools import combinations,product
from collections import Counter
import runpy

def subsets(U,k):
    return map(frozenset,combinations(sorted(U),k))

def boundary(U):
    return set(subsets(U,4))

def val(A,S):
    return sum(a for X,a in A.items() if S<=X)

def even(A):
    D=Counter()
    for X,a in A.items():
        for t in subsets(X,3): D[t]+=a
    return all(v%2==0 for v in D.values())

T=frozenset(range(3))
Q=T|{3}
P=T|{4}
for b,length in ((1,1),(-2,4)):
    # Start with K5 in dimension three. Subdivide one edge of each
    # selected pair link by toggling five-label boundaries.
    family=boundary(range(5))
    r=5
    for e,n in zip(subsets(T,2),(length,2,2)):
        last=3
        for _ in range(n-1):
            family^=boundary(e|{last,4,r})
            last=r
            r+=1
    A={X:(-1 if X in (P,Q) else 1) for X in family}
    assert r<=16 and even(A) and A[P]==A[Q]==-1 and val(A,T)==-2
    assert tuple(-val(A,e) for e in subsets(T,2))==(b,0,0)
    assert 1-len(T)-val(A,T)//2==-1
    assert not even({X:a for X,a in A.items() if X!=P})
    print("Zero triangle retained, pair coefficient",b,"half-degree",-1,"damaged parity rejected")

A={X:(-1 if X==Q else 1) for X in boundary(Q|{5})}
A[P]=2
assert even(A) and val(A,T)==2
assert [a for X,a in A.items() if {0,4}<=X]==[2]
assert not even({**A,P:1})
print("Mixed shared triple half-degree 1, isolated double allowed, lost copy rejected")

# Local pair-link control. The edge 23 is negative, the double 45
# is omitted. Two triangles sharing vertex 4 give signed half-degree
# three at 4 for a unit pair with coefficient -2.
L={(2,3):-1,(2,4):1,(3,4):1,(4,6):1,(4,7):1,(6,7):1,(4,5):2}
assert sum(L.values())==6 and sum(v for e,v in L.items() if 4 in e)==6
assert all(sum(v for e,v in L.items() if i in e)%2==0 for i in range(2,8))
print("Mixed unit link retained at signed half-degree 3")

count=0
for (minus,double),w,b in product(((0,0),(1,0),(2,0),(0,1),(1,1)),range(3),range(-2,2)):
    n=4*w-b+2*minus-2*double
    if n<minus:continue
    L=n-2*minus+2*double
    assert (L+1)//4==w and 4*w-L==b
    count+=1
assert 4*2+2+2*2==14
print("Pair inversions",count,"largest residual 14")
D=runpy.run_path("sources/bipartite.py")["deg"]
for args,out in [((0,0,0,0),[12]),((1,0,0,0),[12,13,14,15]),
                 ((0,1,0,0),[]),((0,0,1,0),[11,12,13]),((0,0,0,1),[10,11,12,13])]:
    assert D(*args)==set(out)
print("Light vertex degree domains reproduced")
rows=runpy.run_path("mixed/rows.py")
reps=set(rows["modes"]())
assert len(reps)==10
def image(S,a,h):
    return frozenset((a+h*i)%5 for i in S)
cycle=rows["C"]
choices=[frozenset()]+[frozenset({i}) for i in range(5)]+list(map(frozenset,cycle))
def canonical(U,W):
    return { (len(U),(-1 if len(W)<2 else next(j for j,e in enumerate(cycle) if frozenset(e)==image(W,a,h))))
             for a,h in product(range(5),(-1,1))
             if image(U,a,h)==frozenset(range(len(U))) }
for U,W in product(choices,repeat=2):
    assert len(canonical(U,W)&reps)==1
print("Mixed placements checked",len(choices)**2,"representatives",len(reps))
