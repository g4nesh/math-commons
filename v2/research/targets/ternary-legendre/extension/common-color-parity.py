"""Test the shared-color winding parity identity on small cyclic words."""
from collections import Counter,defaultdict
from itertools import combinations


def need(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def parity(n,a,b):
    # Coefficient at j counts positions i in a with i+j in b, modulo two.
    return sum((((a&((b>>j)|(b<<(n-j)))).bit_count())&1)<<j for j in range(n))


def literal(word):
    n=len(word)
    d=0
    signature=[]
    for j in range(n):
        a=b=c=t=0
        for i,x in enumerate(word):
            y=word[(i+j)%n]
            a+=(y-x)%3==0
            b+=(y-x)%3==1
            c+=(y-x)%3==2
            t+=(x==0 and y==1)-(x==1 and y==0)
        need(b-c==3*t,"directed winding")
        d|=(t%2)<<j
        # 1, omega, omega^2=1+omega in characteristic two.
        signature.append(((a+c)%2,(b+c)%2))
    return tuple(signature),d


def test(n):
    h=(n+1)//3
    full=(1<<n)-1
    total=Counter()
    for size in (h-1,h):
        for es in combinations(range(n),size):
            e=sum(1<<i for i in es)
            other=[i for i in range(n) if not (e>>i&1)]
            # Distinct disjoint lifts must give distinct parity masks.
            lifts={}
            mask=full^e
            c=mask
            while True:
                overlap=parity(n,e,c)
                need(overlap not in lifts,"ambiguous lift")
                lifts[overlap]=c
                if c==0:
                    break
                c=(c-1)&mask
            groups=defaultdict(list)
            for nf in ([h] if size==h-1 else [h-1,h]):
                for fs in combinations(other,nf):
                    f=sum(1<<i for i in fs)
                    word=[0 if e>>i&1 else 1 if f>>i&1 else 2 for i in range(n)]
                    key,d=literal(word)
                    groups[key].append((f,d))
                    total["rows"]+=1
            for group in groups.values():
                for (f,d),(g,d2) in combinations(group,2):
                    switch=f^g
                    common=full^e^switch
                    need(d==d2 and lifts[d]==common,"common parity and reconstruction")
                    if not common:
                        need(d==0,"conjugate row")
                        total["conjugate"]+=1
                        continue
                    r=parity(n,e,common)
                    need(d==r==parity(n,common,e),"parity identity")
                    need(r and r.bit_count()%4==0,"odd winding support")
                    total["proper"]+=1
                    total["minimum"]=min(total.get("minimum",n),r.bit_count()//2)
    print(n,dict(total))


if __name__=="__main__":
    for p in (5,11):
        test(p)
