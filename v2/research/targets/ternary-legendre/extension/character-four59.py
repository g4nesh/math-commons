"""The Q=4 agreement lists for quadratic-character winding in period 59."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
core=runpy.run_path(str(HERE/"character-winding59.py"))
spec=runpy.run_path(str(HERE/"one-split-spectrum.py"))
crt=runpy.run_path(str(HERE/"reciprocal59-norm.py"))
S=1<<36
need=core["need"]


def shapes():
    def site(x):
        return min(x%59,-x%59)
    # Use unordered pairs of disjoint doubletons, then quotient by dilation.
    pairs=list(combinations(range(1,30),2))
    seen=set()
    for u,v in combinations(pairs,2):
        if not set(u).isdisjoint(v) or (u,v) in seen:
            continue
        orbit=set()
        for h in range(1,30):
            positive=tuple(sorted(site(j*h) for j in u))
            negative=tuple(sorted(site(j*h) for j in v))
            orbit.add(tuple(sorted((positive,negative))))
        need(len(orbit)==29 and seen.isdisjoint(orbit))
        seen.update(orbit)
        a,b=min(orbit)
        need(a[0]==1)
        yield a+b
    need(len(seen)==71253)


def peak(shape,grid):
    i,j,k,l=shape
    return max(abs(grid[h*i%59]+grid[h*j%59]-grid[h*k%59]-grid[h*l%59])
               for h in range(1,30))


def moduli():
    for q,g in crt["split_moduli"]():
        z=pow(g,3,q)
        need(z!=1 and pow(z,59,q)==1)
        yield q,[(pow(z,i,q)+pow(z,-i,q))%q for i in range(59)]


def norm(shape,sign,tables):
    i,j,k,l=shape
    n,m=0,1
    for q,w in tables:
        r=1
        for h in range(1,30):
            t=sign*(w[i*h%59]+w[j*h%59]-w[k*h%59]-w[l*h%59])
            r=r*((20+t)**2-177)%q
        n+=m*((r-n)*pow(m,-1,q)%q)
        m*=q
    need(m>40**58 and 0<n<=40**58)
    return n


def values(shape,sign):
    a=[0]*59
    for i in shape[:2]:
        a[i]=a[-i]=sign
    for i in shape[2:]:
        a[i]=a[-i]=-sign
    return a


def check(data,controls):
    stats=Counter()
    all_shapes=set(shapes())
    need(len(all_shapes)==2457)
    grid=spec["physical_grid"](59)[::3]
    need(spec["SCALE"]==S)
    left=set()
    for s in all_shapes:
        t=peak(s,grid)
        need(t<9*S)
        if (20*S-t+4)**2<177*S*S:
            stats["power"]+=1
        else:
            need((20*S-t-4)**2>177*S*S)
            left.add(s)
    tables=list(moduli())
    checked=set()
    for s,sign,proof in data["rows"]:
        s=tuple(s)
        need(s in left and sign in (1,-1))
        left.remove(s)
        n=norm(s,sign,tables)
        a=values(s,sign)
        if controls and sign not in checked:
            need(core["norm"](a)==n)
            checked.add(sign)
        if isinstance(proof,int):
            need(crt["impossibility"](n,proof))
            stats["divisor"]+=1
        elif isinstance(proof,dict):
            factors,counts=proof["split"],proof["passes"]
            need(counts[-1]>0 and core["split"](a,n,factors)==counts)
            h=[sum(a[i]*a[(j-i)%59] for i in range(59))+40*a[j]+223*(j==0)
               for j in range(59)]
            cy=runpy.run_path(str(HERE/"cyclotomic-norm.py"))
            need(cy["excludes"](h,n,[q for q,_,_ in factors]))
            stats["cyclotomic"]+=1
        else:
            factors,counts=proof
            need(core["split"](a,n,factors)==counts and counts[-1]==0)
            stats[("at59","at3","lattice")[counts.index(0)]]+=1
    if controls:
        need(checked=={-1,1})
    need([list(s) for s in sorted(left)]==data["remaining"])
    need(sum(stats.values())+len(left)==len(all_shapes))
    need(stats==data["counts"])
    print("verified",sum(stats.values()),len(all_shapes),dict(stats),"remaining",len(left))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls",action="store_true")
    opts=parser.parse_args()
    check(json.loads((HERE/"character-four59.json").read_text()),opts.controls)
