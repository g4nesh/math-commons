"""Agreement lists at 59 with at most four exceptional sites and an entry of magnitude two."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import json
import runpy

HERE=Path(__file__).resolve().parent
four=runpy.run_path(str(HERE/"character-four59.py"))
core=four["core"]
need=core["need"]
S=four["S"]


def cases():
    for i,j in combinations(range(2,30),2):
        yield ((1,2),(i,-1),(j,-1))
    # Interchanging the two rows inverts the position of -2 modulo sign.
    for i in range(2,30):
        v=pow(i,-1,59)
        u=min(v,59-v)
        need(i!=u)
        if i<u:
            for j,k in permutations([x for x in range(2,30) if x!=i],2):
                yield ((1,2),(i,-2),(j,1),(k,-1))


def norm(s,sign,tables):
    n,m=0,1
    for q,waves in tables:
        r=1
        for k in range(1,30):
            t=sign*sum(x*waves[k*i%59] for i,x in s)
            r=r*((20+t)**2-177)%q
        n+=m*((r-n)*pow(m,-1,q)%q)
        m*=q
    need(m>40**58 and 0<n<=40**58)
    return n


def check():
    data=json.loads((HERE/"character-sparse59.json").read_text())
    certs={tuple(s):(sign,proof) for s,sign,proof in data}
    need(len(data)==len(certs))
    grid=four["spec"]["physical_grid"](59)[::3]
    need(four["spec"]["SCALE"]==S)
    tables=list(four["moduli"]())
    stats={3:Counter(),4:Counter()}
    for s in cases():
        c=stats[len(s)]
        d=sum(abs(x) for i,x in s)
        need(d in (4,6) and sum(x for i,x in s)==0)
        t=max(abs(sum(x*grid[k*i%59] for i,x in s)) for k in range(1,30))
        need(t<13*S)
        if (20*S-t+d)**2<177*S*S:
            c["power"]+=1
            continue
        need((20*S-t-d)**2>177*S*S)
        sign,proof=certs.pop(tuple(i for i,x in s))
        need(sign in (-1,1))
        a=[0]*59
        for i,x in s:
            a[i]=a[-i]=sign*x
        n=norm(s,sign,tables)
        if isinstance(proof,int):
            need(four["crt"]["impossibility"](n,proof))
            c["divisor"]+=1
        else:
            factors,counts=proof
            need(core["split"](a,n,factors)==counts and counts[-1]==0)
            c["split"]+=1
    need(not certs and sum(stats[3].values())==378 and sum(stats[4].values())==9828)
    for k,c in stats.items():
        print(k,dict(c))


if __name__=="__main__":
    check()
