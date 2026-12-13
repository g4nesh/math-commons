from itertools import combinations
from collections import Counter
def pairs(S):return set(combinations(sorted(S),2))
def subsets(E):
    for n in range(5,len(E)+1):
        for F in combinations(sorted(E),n):yield set(F)
def cost(F,Q,P):
 def bound(Q,P,M):
    return sum(sum(i in e for e in pairs(Q)&M)>=2 for i in Q-P)
 z=len(F)
 best=99
 for marked in [None,*F]:
    M=F-{marked}
    x,y=bound(Q,P,M),bound(P,Q,M)
    best=min(best,x+y-int(x*y>0)-int(marked is None))
 return max(best,0)
def records():
 for t in range(4):
    Q=set(range(4));P=set(range(t))|set(range(4,8-t))
    for F in subsets(pairs(Q)|pairs(P)):
        z=len(F)
        if any(pairs(T)<=F and not set(T)<=Q&P for T in combinations(Q|P,3)):continue
        if any(pairs(T)<=F for T in combinations(Q&P,3)):
            assert z<=5
            continue
        yield t,z,z-cost(F,Q,P),Q,P,F
from itertools import combinations,product,permutations
from collections import Counter
def matrices(a,b,g):
    for m in range(g+1):
        for E in combinations(range(a*b),m):
            rows=[tuple(x for x in range(b) if i*b+x in E) for i in range(a)]
            cols=[tuple(i for i in range(a) if i*b+x in E) for x in range(b)]
            if rows!=sorted(rows) or cols!=sorted(cols):continue
            yield rows+cols,m
def valid(H):
    for i,row in enumerate(H):
        seen=0
        for j in range(len(H)):
            if row>>j&1:
                n=H[j]
                if row&n:return False
                seen|=n
        for j in range(len(H)):
            if seen>>j&1 and H[j]&seen:return False
    return True
def bits(i):return 1<<(i%7)
W=[bits(i-1)|bits(i+1) for i in range(7)]+[bits(i) for i in range(7)]+[0]
def perm(m,i,s):
    return sum(bits(s*j+i) for j in range(7) if m>>j&1)
trans=[{x:perm(x,i,s) for x in W} for i in range(7) for s in [1,-1]]
def graphs(k):
    n=16-k
    t=n-7
    goal=44-4*k
    for a in range(1,t//2+1):
        b=t-a
        for M,holes in matrices(a,b,a*b+7+2*t-goal):
            H=W[:7]
            for i in range(t):
                z=(range(a,t) if i<a else range(a))
                H.append(sum(1<<(7+j) for j in z if ((j-a) if i<a else j) not in M[i]))
            def go(i,L,g):
                if i==t:
                    yield H[:]
                    return
                maxdeg=min(2,8-H[7+i].bit_count())
                for x in W:
                    w=x.bit_count()
                    if w>maxdeg or 2-w>g:continue
                    if i and i!=a and M[i]==M[i-1] and x<L[-1]:continue
                    Y=L+(x,)
                    if any(tuple(p[u] for u in Y)<Y for p in trans):continue
                    H[7+i]|=x
                    for j in range(7):
                        if x>>j&1:H[j]|=1<<(7+i)
                    if max(map(int.bit_count,H))<=8 and valid(H):yield from go(i+1,Y,g-2+w)
                    H[7+i]^=x
                    for j in range(7):
                        if x>>j&1:H[j]^=1<<(7+i)
            yield from go(0,(),a*b+7+2*t-goal-holes)
def info(k,H):
    h=sum(v.bit_count() for v in H)//2
    delta=50-4*k-h
    N=len(H)
    H=H+[0]*k
    V=range(16)
    F=[]
    weak=[]
    pos=[]
    forced=[]
    for i,j in combinations(V,2):
        if H[i]>>j&1:continue
        n=14-(H[i]|H[j]).bit_count()
        if n<3:return None
        if n==3:weak.append((i,j))
        if not H[i]&H[j] and j<N:F.append((i,j))
    if len(F)<delta:return None
    return delta,F,weak
def sel(H):
    V=range(16)
    n=tuple(65535^H[i]^(1<<i) for i in V)
    pairs=[e for e in combinations(V,2) if e[1] in V and n[e[0]]>>e[1]&1]
    size={}
    for i,j in pairs:
        common=n[i]&n[j]
        while True:
            k=sum(1<<t for t in V if common>>t&1 and (common&n[t]).bit_count()>=2)
            if k==common:break
            common=k
        size[i,j]=common.bit_count()
    if min(size.values())<3:return
    if sum(d==3 and H[i]&H[j]!=0 for (i,j),d in size.items())>1:return
    for i in V:
        deficit=n[i].bit_count()+sum(h<=4 for e,h in size.items() if i in e)-12
        if deficit>1+3*sum(not H[j]&H[i] for j in V if n[i]>>j&1):return
    return size

def placements(H,C):
 if not info(0,H):return
 d,F0,_=info(0,H)
 F0=set(F0)
 size=sel(H)
 if not size:return
 C['graphs']+=1
 W={e for e,h in size.items() if h<=4}
 E={e for e,h in size.items() if h==3}
 deficit=[sum(i in e for e in size)+sum(i in e for e in W)-12 for i in range(16)]
 groups=[set(q) for q in combinations(range(16),4) if pairs(q)<=size.keys() and not (pairs(q)&W)-F0 and F0&pairs(q)]
 for Q,P in combinations(groups,2):
    domain=pairs(Q)|pairs(P)
    available=domain&F0
    if len(available)<d or len(E-available)>1:continue
    req=domain&W
    for F in subsets(available):
        if len(F)<d or not req<=F or len(E-F)>1:continue
        if any(pairs(T)<=F and not set(T)<=Q&P for T in combinations(Q|P,3)):continue
        if len(F)-cost(F,Q,P)<d:continue
        C['masks']+=1
        shared=F&pairs(Q&P)
        if len((E-F)|(E&shared))>1:continue
        def n(x):return sum(x in e for e in F)
        debt=[max(0,u-2*n(i)-sum(i in e for e in W&F)) for i,u in enumerate(deficit)]
        if max(debt)>1 or sum(debt)>2:continue
        C['deficit']+=1
        if any(len(pairs(T)&F)>1 and not pairs(T)<=size.keys() for T in combinations(Q|P,3)):continue
        if ((E-F)|(E&shared)) and sum(debt):continue
        if len(E-F)>0 and any(any(x in e for e in E-F) and u-2*n(x)-sum(x in e for e in W&F)>=0 for x,u in enumerate(deficit)):continue
        C['triangle']+=1
        for G in (Q,P):
            ext=[x for x in range(16) if x not in G and pairs(G|{x})<=size.keys()]
            if not ext and len((pairs(G)&F)-shared)>=2:break
        else:
            C['witness']+=1
            yield Q,P,F
def check(H,Q,P,F,C):
    assert len(Q&P)<=1
    d=info(0,H)[0]
    cap=len(F)-d
    assert cap<=1
    size=sel(H)
    incidence=Counter(i for e in size for i in e)
    missing=Counter(i for e in F for i in e)
    Gs={e:Q if e in pairs(Q) else P for e in F}
    V=set(range(16))
    def link(e,square):
        R=Gs[e];x,y=sorted(R-set(e))
        others=V-R
        for z in others:
            if not square:
                if pairs(R|{z})<=size.keys():yield frozenset(tuple(sorted((*e,j,z))) for j in (x,y))
            else:
                for t in others-{z}:
                    L=[tuple(sorted((*e,r,s))) for r,s in [(x,z),(z,t),(t,y)]]
                    if all(pairs(q)<=size.keys() for q in L):yield frozenset(L)
    neg={tuple(sorted(Q)),tuple(sorted(P))}
    for square in [None,*sorted(F)]:
        req=[list(link(e,e==square)) for e in sorted(F)]
        if any(not x for x in req):continue
        for blocks in product(*req):
            Z=set().union(*blocks)
            if Z&neg or any({q for q in Z if set(e)<=set(q)}!=L for e,L in zip(sorted(F),blocks)):continue
            C['consistent']+=1
            forced=Z|neg
            domains={}
            needed=0;marked=0;bad=False
            for e,h in size.items():
                i,j=e
                if e in F:
                    continue
                sub=[q for q in forced if set(e)<=set(q)]
                odd=sum(v%2 for v in Counter(t for q in sub for t in q if t not in e).values())
                n=sum(q in neg for q in sub)
                options=[]
                for w,bval in product(range(1,2+cap),[-2,-1,0,1] if not square else [-1,0]):
                    tot=4*w-bval+2*n;remain=tot-len(sub)
                    if tot>h*((h-1)//2) or 2*remain<odd or (not odd and remain in (1,2)):continue
                    options.append((w-1,bval in (-2,1),2*w+bval-1))
                if not options:bad=True;break
                domains[e]=options
                needed+=min(v[0] for v in options)
                marked+=min(v[1] for v in options)
            if bad or needed>cap or marked>int(not square):continue
            C['support']+=1

            for j in ([None] if square else [e for e in domains if any(v[1] for v in domains[e])]):
                required=0
                forcedinc=[]
                crit=[]
                paid=Counter()
                for e in domains:
                    choices=[(w,y) for w,m,y in domains[e] if (j==e)==m]
                    if not choices:break
                    low=min(x for x,y in choices)
                    required+=low
                    if low:forcedinc.append(e)
                    if required>cap:break
                    for i in e:paid[i]+=min(y for x,y in choices)
                else:
                    if any(incidence[i]+paid[i]-2*missing[i]-int(bool(square) and i in square)>12 for i in V):continue
                    C["pass"]+=1
                    print(d,Q,P,F,j,forcedinc)
if not __debug__:raise SystemExit("Enable assertions")
r=list(records())
print("Overlap, masks, maximum z minus required increments")
for t in range(4):
    L=[d for u,z,d,Q,P,F in r if u==t]
    print(t,len(L),max(L))
    assert max(L)<=6
C=Counter()
for H in graphs(0):
 C["input"]+=1
 for Q,P,F in placements(H,C):check(H,Q,P,F,C)
print(sorted(C.items()))
assert not C["pass"]
