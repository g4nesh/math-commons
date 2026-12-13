from itertools import combinations,combinations_with_replacement,product
from functools import cache
from collections import Counter
V=range(5)
C=tuple(((i-1)%5,i) for i in V)
D=tuple((i-1,(i+1)%5) for i in V)
sets=[(tuple(i for i in V if mask>>i&1),tuple(i for i,(x,y) in enumerate(C) if mask>>x&mask>>y&1)) for mask in range(32)]
def typed(i):
    return (0,tuple(int((j-i)%5 in (0,1,4)) for j in V),tuple(int((j-i)%5 in (0,1)) for j in V))
TYPES=tuple(map(typed,V))
def modes():
    choices=[0]+[1<<i for i in V]+[(1<<i)|(1<<j) for i,j in C]
    def trans(x,d,r):
        return sum(1<<((i*d+r)%5) for i in V if x>>i&1)
    for A,B in combinations_with_replacement(sorted(choices),2):
        if min(tuple(sorted((trans(A,d,r),trans(B,d,r)))) for d in (1,-1) for r in V)==(A,B):
            yield tuple((A>>i&1)+2*(B>>i&1) for i in V)
def columns(G):
    for H in product(range(3,7),repeat=5):
        s=sum(x in (3,6) for x in H)
        if s>1 or sum(H)<22:continue
        for d in [1,-1]:
            for r in V:
                g=tuple(G[(d*i+r)%5] for i in V)
                if g!=G and tuple((x//2)+2*(x%2) for x in g)!=G:continue
                if tuple(H[(d*i+r+int(d==-1))%5] for i in V)<H:break
            else:continue
            break
        else:yield H,1-s
def groups(G):
    a,b=(sum(i&m!=0 for i in G) for m in (1,2))
    n1=4-a if a else 0
    n2=4-b if b else 0
    for t in range(min(n1,n2)+1):
        if t+G.count(3)<=3:
            yield (3,)*t+(1,)*(n1-t)+(2,)*(n2-t)
def count(m):return m.bit_count()
@cache
def rows(g):
    R=[]
    for k in (0,1):
        for w in product(range(k,k+3),repeat=5):
            if any(w[i]==w[i-2]==0 for i in V):continue
            levels=[]
            for i in V:
                n=count(g[i]&g[i-1])
                cap=3-n
                for j in C[i]:
                    if w[j]==0 and g[j]==0:cap=0
                    else:cap=min(cap,(4*w[j]+2+2*count(g[j]))//3-n)
                z=w[i]+w[i-1]-1-k
                levels.append(tuple(l for l in range(-int(n==2),cap+1) if abs(z-l)<=1))
            for l in product(*levels):
                if sum(l)>6:continue
                if all(abs(-k+sum(w[i]-1 for i in S)+sum(1-l[i] for i in E))<=1 for S,E in sets):
                    R.append((k,w,l))
    return tuple(R)
@cache
def need(G,H,m,R):
    k,w,l=R
    g=tuple(z&m for z in G)
    force=set()
    for i in V:
        n=count(G[i]&G[i-1]);t=count(g[i]&g[i-1])
        if 3*(l[i]+t)>H[i]+2*n:return 99
        for j in C[i]:
            r=4*w[j]+2*count(g[j])
            if 3*(l[i]+t)>1+r:force.add(j)
            if w[j]==0 and count(g[j])==1 and l[i]>0:
                other=next(x for x in C[i] if x!=j)
                if g[(2*j-other)%5]&g[j]:force.add(j)
    for j in V:
        if not w[j] and count(g[j])==1 and l[j]+l[(j+1)%5]>1:return 99
    cost=len(force)
    seen=[w[i] or g[i] for i in V]
    for i in V:
        if seen[i-1] and seen[(i+1)%5] and not seen[i-2] and not seen[(i+2)%5]:
            penalty=sum(H[x] in (3,6) for x in (i,(i+1)%5))
            d=sum(count(G[j]&G[i])-count(G[j]&m) for j in D[i])
            if d>0 or (d==0 and 1 in [z&1 for z in G] and count(m)<count(G[i])):penalty+=1
            cost=max(cost,len(force-{(i-1)%5,(i+1)%5})+penalty)
    return cost
def info(G,H,p,m):
    return [(R,need(G,H,m,R)) for R in rows(tuple(z&m for z in G)) if sum(R[2])<=sum(H)-20 and need(G,H,m,R)<=p]
import sys
if __name__=="__main__":
    for h,G in enumerate(modes()):
        if h not in map(int,sys.argv[1:]):continue
        print("G",h,*G)
        X=list(groups(G))
        print("M",len(X),*(v for gp in X for v in [len(gp),*gp]))
        ids={}
        for H,p in columns(G):
            codes=[]
            for m in range(4):
                if m and not any(m in t for t in X):continue
                for R,t in info(G,H,p,m):
                    k,w,l=R
                    if (R,m) not in ids:
                        ids[R,m]=len(ids)
                        print("R",m,k,*w,*l)
                    codes.append((ids[R,m],t))
            print("H",p,*H,len(codes),*(v for e in codes for v in e))
        print("Z")
