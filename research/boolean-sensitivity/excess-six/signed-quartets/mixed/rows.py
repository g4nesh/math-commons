"""Induced pentagon tests. All indices modulo five."""
from itertools import combinations, combinations_with_replacement, product, permutations
from functools import cache
from collections import Counter
V=range(5)
C=tuple(((i-1)%5,i) for i in V)
sets=[(tuple(i for i in V if mask>>i&1),
       tuple(i for i,(x,y) in enumerate(C) if mask>>x&mask>>y&1)) for mask in range(32)]

def typed(i):
    return (0,tuple(int((j-i)%5 in (0,1,4)) for j in V),
              tuple(int((j-i)%5 in (0,1)) for j in V))


def column(m):
    return (m>>2)-1 if 1<=m>>2<=5 else -1
def contact(m,i):
    d=column(m)
    return (d>=0 and i in C[d]) or (m>>2)==6+i
def neg(m,i):return i<(m&3)

@cache
def raw(q,d):
    rows=[]
    for k in (0,1):
        for w in product(range(k,k+3),repeat=5):
            if any(not w[i] and not w[i-2] for i in V):continue
            levels=[]
            for i in V:
                pos=int(i==d)
                minus=int(q==2 and i==1)
                if not w[i]*w[i-1]:
                    levels.append((1,) if pos else (0,1) if q else (0,))
                else:
                    levels.append(range(pos,3+int(i==1==d)))
            for l in product(*levels):
                if all(abs(-k+sum(w[t]-1 for t in S)+sum(1-l[t] for t in E))<=1 for S,E in sets):
                    rows.append((k,w,l))
    return rows

TYPES=tuple(map(typed,V))
def configurations(q,d,p):
    r=4-q if q else 0
    if d<0:
        yield (q,)*r
        if p:
            for i in V:
                yield (q,)*r+(4*(i+6),)
                if r and i>=q:yield (q,)*(r-1)+(q+4*(i+6),)
    else:
        D=4*(1+d)
        for v in range(min(r,2)+1):
            if d==1 and q==2 and v==2:continue
            yield (q+D,)*v+(q,)*(r-v)+(D,)*(2-v)
def columns(q,d):
    for H in product(range(3,7),repeat=5):
        s=sum(h in (3,6) for h in H)
        if s>1 or sum(H)<22:continue
        if d>=0 and not (d==1 and q==2) and H[d]<5:continue
        if (d<0 or d==(q-d)%5) and tuple(H[(q-i)%5] for i in V)<H:continue
        if not q and d<0 and any(H[i:]+H[:i]<H for i in V):continue
        yield H,1-s

@cache
def choices(q,d,H,m):
    p=1-sum(x in (3,6) for x in H)
    M=m&3
    R=[]
    for k,w,l in raw(M,column(m)):
        if sum(l)>sum(H)-20:continue
        if m>>2>=6 and w[(m>>2)-6]:continue
        if any(neg(m,i) and contact(m,i) and not w[i] for i in V):continue
        g=[w[i] or neg(m,i) or contact(m,i) for i in V]
        tags={i for i in V if not w[i] and contact(m,i)}
        for i in V:
            a=int(M==2 and i==1)
            b=int(q==2 and i==1)
            v=int(i==column(m))
            h=H[i]+2*b-2*int(i==d)
            if not (0<=l[i]+a-v<=h//3):break
            if l[i] and not(g[i] and g[i-1]):break
            if a and l[i] and not w[i]*w[i-1]:break
            if l[i]>=2 and not v:
                tags.update(j for j in C[i] if w[j]==1 and j>=M)
        else:
            if M==1 and not w[0] and l[0]+l[1]>1:continue
            if M==2:
                if not w[0] and l[0]:tags.add(0)
                if not w[1] and l[2]:tags.add(1)
            if any(not w[t] and contact(m,t) and l[t]+l[(t+1)%5]!=int(column(m)>=0) for t in V):continue
            cost=len(tags)
            for i in V:
                if g[i-1] and g[(i+1)%5] and not g[i-2] and not g[(i+2)%5]:
                    req=int(H[i] in (3,6))+int(H[(i+1)%5] in (3,6))+int(i<q and not M)
                    if q and d>=0 and i in C[d] and not column(m)>=0 and int(i<q)==int(bool(M)):
                        req+=1
                    cost=max(cost,req+len(tags-{(i-1)%5,(i+1)%5}))
            assert sum(l)>=2
            if not m and sum(l)==2:assert (k,w,l) in TYPES
            if cost<=p:R.append((sum(l)-2,cost,(m,k,w,l)))
    return sorted(R)

from functools import lru_cache
@cache
def grouped(q,d,H,m):
    out={}
    for c,r,u in choices(q,d,H,m):
        if not c and not m:continue
        out.setdefault((c,r,u[1],u[3]),[]).append(u)
    return sorted(out.items())

@lru_cache(20000)
def fit(q,d,H,M,need,budget,p,k=0,start=0):
    if not M:return ((),) if not any(need) else ()
    if max(need)>3*len(M) or min(need)<0:return ()
    m=M[0]
    n=M.count(0)
    if budget<n:return ()
    L=grouped(q,d,H,m)
    ans=[]
    for j in range(start,len(L)):
        (c,r,f,l),rows=L[j]
        if c>budget-n+int(not m):break
        if k+f>1 or r>p:continue
        nxt=tuple(a-b for a,b in zip(need,l))
        if min(nxt)<0:continue
        for A in fit(q,d,H,M[1:],nxt,budget-c,p-r,k+f,j if M[1:2]==(m,) else 0):
            ans.append((j,)+A)
    return ans
def assign(q,d,H,M,need,budget,p):
    for ids in fit(q,d,H,M,need,budget,p):
        G=Counter(zip(M,ids))
        U=[combinations_with_replacement(grouped(q,d,H,m)[j][1],count) for (m,j),count in G.items()]
        for A in product(*U):yield sum(A,())
@cache
def multisets(r):
    return [n for n in product(range(7),repeat=5) if 0<=11-r-sum(n)<=4]
def profiles(q,d,H,p):
    for A in configurations(q,d,p):
        r=len(A)
        for n in multisets(r):
            v=11-r-sum(n)
            if v>sum(H)-22:continue
            t=sum(n[i]*(int(H[i] in (3,6))+int(H[(i+1)%5] in (3,6))+int(i<q or (q and d>=0 and i in C[d]))) for i in V)
            if t>p:continue
            if any(n[i]*n[i-1] and (max(n[i],n[i-1])>2 or
                    n[i]==n[i-1]==2 and H[i]!=4 and not(i==1 and q==2)) for i in V):continue
            need=tuple(H[i]-n[i]-n[i-1] for i in V)
            if any(need[i]<2*(i==d) or need[i]>v+r+2*(i==d)+int(H[i]==6)+2*(q==2 and i==1) for i in V):continue
            tail=tuple((0,*TYPES[i]) for i in V for _ in range(n[i]))
            for Z in assign(q,d,H,A+(0,)*v,need,sum(H)-22,p-t):yield Z+tail

def charged(q,d,H,p):
    for T in profiles(q,d,H,p):
        if d>=0:
            bad=0
            for i in C[d]:
                if i<q:continue
                D=2+sum(w[i]>0 or contact(m,i) for m,k,w,l in T)
                if not any(w[i]>1 for m,k,w,l in T):
                    if D<10:bad=2;break
                    if D!=12 and H[i] not in (3,6) and H[(i+1)%5] not in (3,6):bad+=1
            if bad>p:continue
        if d<0:
            single=next(((m>>2)-6 for m,_,_,_ in T if m>>2>=6),-1)
            if single>=q and not any(w[single]>1 for m,k,w,l in T) and sum(w[single]>0 for m,k,w,l in T)<9:continue
        B=tuple(2*sum(w[i] for m,k,w,l in T)-H[i]-H[(i+1)%5] for i in V)
        missed=tuple(sum(not w[i] and neg(m,i) for m,k,w,l in T) for i in V)
        forced=tuple(sum(not w[i] and contact(m,i) for m,k,w,l in T) for i in V)
        positive=tuple(sum(w[i]>0 for m,k,w,l in T) for i in V)
        if sum(max(0,missed[i]+2*forced[i]-B[i],B[i]-positive[i]-missed[i]-2*forced[i]) for i in V)>p-sum(forced):continue
        fixed=tuple(sum(w[i]==1 and contact(m,i) and not neg(m,i) for m,k,w,l in T) for i in V)
        if any(B[i]<2*forced[i]+missed[i]+fixed[i]-p for i in V):continue
        yield T,B
def modes():
    for q in range(3):
        for d in range(-1,5):
            if d>=0 and (d>(q-d)%5 or (not q and d)):continue
            yield q,d

@cache
def options(q,u,v):
    m,k,x,l=u
    n,h,y,r=v
    both=min(m&3,n&3)
    d=column(m) if column(m)==column(n) else -1
    if k+h>1:return ()
    ret=[]
    for w in range(k+h,k+h+3):
        D=[]
        for i in V:
            z=w-2-k-h+x[i]+y[i]
            cap=4
            # A unit in both quartets can support 3 on a P-only triple.
            # Allow this whenever membership in both is still possible.
            for val,inside,shared in (
                (x[i],neg(m,i) or contact(m,i),neg(m,i) and (column(m)==-1 or contact(m,i))),
                (y[i],neg(n,i) or contact(n,i),neg(n,i) and (column(n)==-1 or contact(n,i))),
                (w,True,both or not q)):
                if val==0:cap=min(cap,int(bool(inside) and i>=both))
                if val==1:cap=min(cap,3 if shared else 2)
            if w==0 and d>=0 and not both and i not in C[d]:cap=0
            lo=int(d>=0 and i in C[d])
            D.append(range(max(lo,z-1),min(cap,z+1)+1))
        F=[]
        for i in V:
            if i==1 and both==2:F.append((-1,))
            elif i==d:F.append((2,))
            else:
                a=l[i]+int(i==1 and (m&3)==2)
                b=r[i]+int(i==1 and (n&3)==2)
                F.append((0,1) if (w or both or not q) and a*b else (0,))
        for M in product(*D):
            base=w-1-k-h
            z=[-1+x[i]+y[i]-M[i] for i in V]
            if any(abs(base+z[i]+z[i-2])>1 for i in V):continue
            for f in product(*F):
                if any(f[i]+f[(i+1)%5]>2*M[i]+2*int(i<both) for i in V):continue
                b=[1-l[i]-r[i]+f[i] for i in V]
                if all(abs(base+sum(z[i] for i in S)+sum(b[i] for i in E))<=1 for S,E in sets):
                    ret.append(M+f+(w,))
    return tuple(ret)
def stream(q,d):
    pairs=tuple(combinations(range(11),2))
    types={}
    seen={}
    stats=Counter()
    for H,p in columns(q,d):
        for T,B in charged(q,d,H,p):
            stats['tables']+=1
            ids=[]
            for u in T:
                if u not in types:
                    m,k,w,l=u
                    types[u]=len(types)
                    print('R',m,k,*w,*l)
                ids.append(types[u])
            for i,j in pairs:
                x,y=ids[i],ids[j]
                if x>y:x,y=y,x
                if (x,y) not in seen:
                    P=options(q,T[i],T[j])
                    seen[x,y]=bool(P)
                    print('P',x,y,len(P),*(v for t in P for v in t))
                if not seen[x,y]:break
            else:
                stats['pairs']+=1
                print('T',q,p,*H,*B,*ids)
    print('Z',q,d,stats['tables'],stats['pairs'])

if __name__=='__main__':
    import sys
    stream(int(sys.argv[1]),int(sys.argv[2]))
