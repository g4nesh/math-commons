"""Bipartite complement, one double and two exceptional pairs. See proof.md."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
from math import comb
from functools import cache

@cache
def components(v):
    out=[]
    for a in range(v+1):
        for b in range(v-a+1):
            for c in range(v-a-b+1):
                d=v-a-b-c
                seq=(3,)*a+(4,)*b+(5,)*c+(6,)*d
                if max(seq)>=v or sum(seq)%6 or v-sum(seq)//6>2 or v==6 and a==1:continue
                out.append((a,b,c,d))
    return out

@cache
def legal(V,z,T,S,tetra):
    """Component partition for V vertices, Euler sum z, T threes and S sixes."""
    if V==0:return z==0 and T==0 and S==0
    for size in range(4,V+1):
        if size==4 and not tetra:continue
        for a,b,c,d in components(size):
            h=size-(3*a+4*b+5*c+6*d)//6
            if a<=T and d<=S and legal(V-size,z-h,T-a,S-d,tetra):return True
    return False

@cache
def deg(f,p,m,x):
    """Degree domain of an unflagged light member of Q."""
    ans=set()
    for D in range(5,min(15,12+3*f-2*p+m+x)+1):
        for s in range(x+1):
            if legal(D-f+s,3+s,3-f-m+p+2*s,x-s,p+s>=2):ans.add(D)
    return ans

V=range(4)
pairs=tuple(combinations(V,2))
special=tuple((i,-1) for i in V)+((-1,-1),)

def cases():
    for k,f,p in product(range(2),range(3),range(3)):
        if f+p>2:continue
        m=5-k
        n=16-k
        for a in range(4,n//2+1):
            b=n-a
            h=70+4*k+f-15*k-comb(a,2)-comb(b,2)
            for c in range((m*(6-k)-p-2*f+1)//2,h+1):
                for u in range(k+1):
                    for r in range(5-u):
                        if a==b and r>4-u-r:continue
                        g=(0,)*r+(1,)*(4-u-r)+(2,)*u
                        yield k,f,p,a,b,c,h-c,g

def placements(k,f,p,a,b,c,h,g):
    """Assign Q slots only. An anonymous outside endpoint is denoted -1."""
    m=5-k
    F=range(4-(2 in g))
    for miss in combinations(pairs,f):
        if any(g[i]==2 or g[j]==2 for i,j in miss):continue
        cross=sum(g[i]!=g[j] for i,j in miss)
        if 2*c+2*cross+p<m*(6-k):continue
        if any(g[i]==g[j] and [b,a][g[i]]>m+(2*c+2*cross+p-m*(6-k)) for i,j in miss):continue
        for plus in combinations_with_replacement(pairs+special,p):
            for minus in combinations_with_replacement(pairs+special,2-f-p):
                fixed=[e for e in miss+plus+minus if e in pairs]
                if len(set(fixed))!=len(fixed):continue
                px=sum(e not in pairs or len({g[i] for i in e})==2 and 2 not in [g[i] for i in e] for e in plus)
                if 2*c+2*cross+px<m*(6-k):continue
                for ninc in range(h+1):
                    for inc in combinations_with_replacement(pairs+special[:4],ninc):
                        if any(e not in inc for e in plus if e in pairs):continue
                        if any(e in inc for e in miss):continue
                        w={e:1+inc.count(e)-int(e in miss) for e in pairs}
                        if any(not int(2 in (g[i],g[j]))<=w[i,j]<=2+int(2 in (g[i],g[j])) for i,j in pairs):continue
                        if any(sum(w[e] for e in combinations(T,2))<2+int(any(g[i]==2 for i in T)) for T in combinations(V,3)):continue
                        domains=[]
                        for i in V:
                            fi=sum(i in e for e in miss)
                            pi=sum(i in e for e in plus)
                            mi=sum(i in e for e in minus if e in pairs)
                            xi=sum(i in e for e in minus if e not in pairs)
                            inc_i=sum(i in e for e in inc)
                            if g[i]==2:
                                if not inc_i and f:break
                                domains.append([0])
                                continue
                            u=12+3*fi-2*pi-2*inc_i+mi+xi
                            qq=[a,b][g[i]]
                            D=range(5,u+1) if inc_i else sorted(deg(fi,pi,mi,xi))
                            need=g.count(1-g[i])
                            X=[d-(qq-1+k) for d in D if need<=d-(qq-1+k)<=16-k-qq and d<=u]
                            if not X:break
                            domains.append(X)
                        if len(domains)<4:continue
                        for X in product(*domains):
                            if any(sum(x for i,x in enumerate(X) if g[i]==t)+max(0,m-g.count(t))>c for t in (0,1)):continue
                            if sum(X)-g.count(0)*g.count(1)+max(0,m-len(F))>c:continue
                            if sum(max(0,x-m) for x in X)>2*c+2*cross+px-m*(6-k):continue
                            if any(X[i]+X[j]-g.count(1-g[i])<[b,a][g[i]] for i,j in miss if g[i]==g[j]):continue
                            for i,j in pairs:
                                if (g[i],g[j])!=(0,1):continue
                                if (i,j) in miss:continue
                                h0=X[i]+X[j]-2+k
                                lost=sum((min(i,v),max(i,v)) in miss or (min(j,v),max(j,v)) in miss for v in V if v not in (i,j))
                                simple=4*w[i,j]-2+(-1 if (i,j) in plus else 2 if (i,j) in minus else int(w[i,j]==1))
                                if h0<4 or h0-lost<3 or (h0-lost)*((h0-lost-1)//2)<simple:break
                            else:yield miss,plus,minus,inc,X

@cache
def roles(g):
    edge=[(i,j) for i,j in pairs if g[i]==0 and g[j]==1]
    S=[]
    for m in range(3):
        for subset in combinations(edge,m):
            used=set(v for e in subset for v in e)
            if len(used)<2*m:continue
            avail=[i for i in V if g[i]!=2 and i not in used]
            for n in range(len(avail)+1):
                for ext in combinations(avail,n):S.append((subset,ext,tuple(i for i in avail if i not in ext)))
    return S

def matching(case,position):
    """Rough matching bounds before generating degrees outside Q."""
    k,f,p,a,b,c,h,g=case
    miss,plus,minus,inc,X=position
    m=5-k
    extplus=plus.count((-1,-1))
    Y={}
    for i,x in enumerate(X):
        if g[i]==2:continue
        pi=sum(i in e for e in plus)
        mi=sum(i in e for e in minus)
        fi=sum(i in e for e in miss)
        ii=sum(i in e for e in inc)
        cap=12+3*fi-2*pi+mi-2*ii-([a,b][g[i]]-1+k+x)
        low=5-k if (i,-1) in plus else 6-k if cap>=1 else 7-k
        Y[i]=max(1,low-x+sum(i in e and g[e[0]]!=g[e[1]] for e in miss))
    for subset,ext,unused in roles(g):
        other=m-len(subset)-len(ext)
        if any(X[i]==g.count(1-g[i]) for i in ext):continue
        if sum(X)+sum(Y[i] for i in ext)+other*(6-k)-min(other,extplus)>2*c:continue
        if any(sum(X[i] for i in V if g[i]==t)+sum(Y[i] for i in ext if g[i]!=t)+other>c for t in (0,1)):continue
        yield subset,ext,unused

@cache
def split(total,maxlen):
    if total==0:return ((),)
    return tuple(t for n in range(1,min(total,maxlen)+1) for t in combinations_with_replacement(range(1,total+1),n) if sum(t)==total)

def pair(i,j):
    return (i,j) if i<j else (j,i)

def generate(case,position,role,Z):
    """Order the matched labels first, then unused Q and anonymous labels."""
    k,f,p,a,b,c,h,g=case
    miss,plus,minus,inc,X=position
    m=5-k
    subset,ext,unused=role
    left=list(i for i,j in subset)
    right=list(j for i,j in subset)
    for i in ext:
        left.append(i if g[i]==0 else -1)
        right.append(i if g[i]==1 else -1)
    other=m-len(left)
    for u in (left,right):u.extend([-1]*other)
    left.extend(i for i in unused if g[i]==0)
    right.extend(i for i in unused if g[i]==1)
    def sides(A,size):
        for Y in product(range(1, min(16-k-size,13-k-size+len(minus))+1), repeat=A.count(-1)):
            need=c-sum(Y)-sum(X[i] for i in A if i!=-1)
            if need<0:continue
            it=iter(Y)
            T=tuple(next(it) if i==-1 else X[i] for i in A)
            for P in split(need,size-len(A)):
                yield T+P
    def bound(i,j):
        if min(i,j)>=0:return 0
        e=(max(i,j),-1)
        lost=sum(i in t or j in t for t in miss if g[t[0]]!=g[t[1]])
        return 6-k-int(e in plus)+lost
    for U,W in product(sides(left,a),sides(right,b)):
        if any(U[i]+W[i]<bound(left[i],right[i]) for i in range(m)):continue
        if any((U[i],W[i])>(U[i+1],W[i+1]) for i in range(m-other,m-1)):continue
        Z['degrees']+=1
        A=left+[-1]*(len(U)-len(left))
        B=right+[-1]*(len(W)-len(right))
        def visit(i,rem,O):
            if i==len(U):
                if not any(rem):yield O
                return
            R=[j for j,v in enumerate(rem) if v and U[i]+W[j]>=bound(A[i],B[j])]
            required={j for j,q in enumerate(B) if q>=0 and A[i]>=0}
            if i<m:required.add(i)
            for S in combinations(R,U[i]):
                if not required.issubset(S):continue
                if i>len(left) and U[i]==U[i-1] and S<O[-1]:continue
                v=tuple(t-int(j in S) for j,t in enumerate(rem))
                if max(v)>len(U)-i-1:continue
                yield from visit(i+1,v,O+(S,))
        for O in visit(0,W,()):
            Z["matrix"]+=1
            yield U,W,A,B,O

def propagate(case,position,M,Z):
    """Mixed cliques other than Q, even triple sums, crossing sizes and charges."""
    k,f,p,a,b,c,h,g=case
    assert k==1 and a==7 and b==8
    miss,plus,minus,inc,X=position
    U,W,A,B,O=M
    cols=A+[-1]*(a-len(A))+B+[-1]*(b-len(B))+([3] if g[-1]==2 else [-1])
    A=range(a); B=range(a,a+b)
    E={(i,j+a) for i,L in enumerate(O) for j in L}
    ALL=E|set(combinations(A,2))|set(combinations(B,2))|{(i,15) for i in range(15)}
    def slot(e):
        i,j=e
        x,y=cols[i],cols[j]
        return pair(x,y) if min(x,y)>=0 else (max(x,y),-1)
    D=Counter(i for e in ALL for i in e)
    def domain(e):
        s=slot(e)
        if s in miss:return {(0,-2)}
        if -1 not in s:
            vals=(1,) if s in plus else (-2,) if s in minus else (-1,0)
            return {(1+inc.count(s),j) for j in vals if 4*(1+inc.count(s))-j>=5}
        high=h-len(inc) if s[0]==-1 else inc.count(s)
        return {(w,b) for w in range(1,2+min(1,high)) for b in (-2,-1,0,1) if b==-1 or b==0 or b==1 and s in plus or b==-2 and s in minus}
    T=sorted(set(tuple(sorted(e+t)) for e in E for t in combinations([i for i in range(16) if i not in e],2) if all(p in ALL and slot(p) not in miss for p in combinations(sorted(e+t),2)) and any(cols[i]==-1 for i in e+t)))
    constraints=[]
    for e in sorted(E):
        L=[i for i,q in enumerate(T) if set(e)<=set(q)]
        counts={4*w-b-(2 if slot(e) in pairs else 0) for w,b in domain(e)}
        constraints.append((L,counts))
        for x in sorted({x for i in L for x in T[i] if x not in e}):
            constraints.append(([i for i in L if x in T[i]],range(0,15,2)))
    def test(R):
        Z['nodes']+=1
        while True:
            initial=len(R)
            for members,values in constraints:
                known=sum(R.get(i,0) for i in members)
                unknown=[i for i in members if i not in R]
                possible=[v for v in values if known<=v<=known+len(unknown)]
                if not possible:return False
                if max(possible)==known:R.update((i,0) for i in unknown)
                elif min(possible)==known+len(unknown):R.update((i,1) for i in unknown)
            if len(R)==initial:break
        if len(R)==len(T):
            Z["mixed"]+=1
            L=Counter(e for i,q in enumerate(T) if R[i] for e in combinations(q,2) if e in E)
            L.update({e:2 for e in E if slot(e) in pairs})
            w={e: (L[e]+1)//4 for e in E}
            b={e:4*w[e]-L[e] for e in E}
            assert all((w[e],b[e]) in domain(e) for e in E)
            if any(Counter(slot(e) for e in E if b[e]==x)-Counter(S) for x,S in ((1,plus),(-2,miss+minus))):return False
            I=Counter(slot(e) for e in E if w[e]>1)
            if any(I[s]>inc.count(s) for s in I if s!=(-1,-1)) or I[-1,-1]>h-len(inc):return False
            Z['charges']+=1
            C=Counter()
            for e in sorted(E):
                for i in e:C[i]+=2*w[e]+b[e]-1
            for i in range(15):
                j=cols[i]
                if j==-1:continue
                t=D[i]+C[i]
                t+=sum(2 for e in plus if j in e)-sum(1 for e in minus if j in e)-sum(3 for e in miss if j in e)+2*sum(1 for e in inc if j in e)
                t-=sum(2*max(0,w[e]-1)+{1:2,-2:-3 if w[e]==0 else -1}.get(b[e],0) for e in E if i in e)
                if t>12:return False
            minusfree=len(minus)-sum(b[e]==-2 and w[e]>0 for e in E)
            debts=[max(0,D[i]+C[i]-12) for i in range(15) if cols[i]==-1]
            if max(debts)>minusfree or sum(debts)>2*minusfree:return False
            # Every remaining support must exhibit one of the two flag obstructions.
            Z['after']+=1
            assert h==len(inc) and all(-1 not in s for s in inc)
            assert p==0
            assert f==1 and 2 not in g or f==2 and 2 in g
            U=[set(q)-{15} for i,q in enumerate(T) if 15 in q and R[i]]
            seen=[U.pop()]
            while U:
                q=next((t for t in U if any(len(t&j)==2 for j in seen)),None)
                assert q is not None
                seen.append(q)
                U.remove(q)
            group=set.union(*seen)
            na=sum(i<a for i in group)
            nb=len(group)-na
            Z[f,na,nb]+=1
            if f==1:
                assert max(a-na,15-a-nb)<6
            else:
                assert all(x==2 for x in Counter(t for q in seen for t in combinations(sorted(q),2)).values())
                assert len(group)==6 and na==nb==3
                center=next(i for i in V if all(i in t for t in miss))
                assert inc.count((center,3))==1 and all((3 not in s or center in s) for s in inc)
                assert next(i for i in range(16) if cols[i]==center) not in group
            return
        U=min(([i for i in m if i not in R] for m,v in constraints if any(i not in R for i in m)),key=len)
        for v in (0,1):test({**R,U[0]:v})
    test({})

def records(Z):
    for case in cases():
        Z["cases"]+=1
        for position in placements(*case):
            Z["positions"]+=1
            for role in matching(case,position):
                Z["matched"]+=1
                for M in generate(case,position,role,Z):
                    yield case,position,M

def checks():
    Z=Counter()
    R=Counter()
    for case,P,M in records(Z):
        R[case[:3]+(case[5],)]+=1
        propagate(case,P,M,Z)
    print("Case counts by (k, missing, plus, crossings)",sorted(R.items()))
    print("Counts", sorted((k,v) for k,v in Z.items() if isinstance(k,str)))
    print("Flag groups by (missing, A, B)",sorted((k,v) for k,v in Z.items() if isinstance(k,tuple)))
    assert Z['matrix']==462 and Z['mixed']==366 and Z['after']==34
    assert Z[1,3,4]==18 and Z[2,3,3]==16

if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    checks()
