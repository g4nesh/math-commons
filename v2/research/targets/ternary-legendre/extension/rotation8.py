"""Audit same-direction color rotations at eight changes, with distance-seven controls."""
from argparse import ArgumentParser
from itertools import product
from math import comb
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE/"rotate13.py"))
need,store,dump,digest,Ring,bits = [OLD[k] for k in ("need","store","dump","digest","Ring","bits")]


def config():
    return dict(schema=1,sources={**OLD["config"]()["sources"],
        **{f:digest(HERE/f) for f in ("rotation8.cpp","rotation8.py","rotate13-53-7.json","rotate13-59-7.json")}})


def parse(raw,r,d):
    *lines,last = raw.splitlines()
    tag,*values = last.split()
    p,v,t,a,b,*counts = map(int,values)
    need(tag=="done" and (p,v,t)==(r.p,r.u,d),"case identity")
    need(0<=a<=r.all and 0<=b<=r.all and a^r.image(b)==1 and b==r.image(a^b),"inverse")
    need(a^r.star(a^b)==1 and b==r.star(b),"adjoint")
    sets,labeled,reps,sym,traces,both,balanced,skew,pairs = counts
    need(sets*p==comb(p,d) and labeled==sets*((3**d-(-1)**d)//4) and
         sets==2*reps-sym and sym==comb(p//2,d//2) and
         labeled>=traces>=both>=balanced>=skew>=pairs>=0,"coverage")
    words,hits,exact = set(),set(),set()
    found = 0
    for line in lines:
        name,*fields = line.split()
        word = tuple(map(int,fields))
        if name=="pair":
            need(word not in hits,"duplicate hit")
            hits.add(word)
            continue
        need(name=="word" and word not in words and (word[0]|word[1]).bit_count()==d,"word")
        ok,hit = OLD["assess"](r,word)
        found += ok
        if hit:
            exact.add(word)
        words.add(word)
    for m,n,x,y in words:
        need((r.star(n),r.star(m),r.star(n^y),r.star(m^x)) in words,"reflection partner")
    need(len(words)==balanced and found==skew and hits==exact and len(hits)==pairs,"pair counts")
    return [a,b,*counts],sorted(words)


def controls(binary):
    # Enumerate all ternary X with trivial value 1 and compute P directly.
    p = 11
    inputs = []
    for row in product((1,2,3),repeat=p):
        x,y = (sum(1<<i for i,c in enumerate(row) if c&b) for b in (1,2))
        if x.bit_count()%2 and not y.bit_count()%2:
            inputs.append((x,y))
    centered = {s:s.bit_count() for s in range(1,1<<p)
                if s.bit_count() in (7,8) and sum(bits(s))%p==0}
    operators = singular = 0
    totals = {7:[0,0,0],8:[0,0,0]}
    for u in range(1,1<<p):
        if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
            continue
        r = Ring(p,u)
        if 1^u^r.image(u)==r.all:
            singular += 1
            continue
        cols = [r.image(x) for x in range(r.all+1)]
        both = {7:0,8:0}
        expected = {7:set(),8:set()}
        for x,y in inputs:
            z,w = cols[y],cols[x^y]
            a,b = x^z,y^w
            d = centered.get(a|b)
            if not d or z|w!=r.all:
                continue
            both[d] += 1
            if (x.bit_count(),y.bit_count(),z.bit_count(),w.bit_count())==(7,8,8,7):
                expected[d].add((a,b,x,y))
        for d in (7,8):
            stats,words = parse(OLD["run"](binary,r,d),r,d)
            need(stats[-4]==both[d] and set(words)==expected[d],"period 11")
            for i,count in enumerate((both[d],len(words),stats[-1])):
                totals[d][i] += count
        operators += 1
    need(operators==31 and singular==2,"unitary operators")
    print("direct controls",operators,"singular",singular,totals,flush=True)


def solve(root,binary,r,d):
    path = root/f"{r.p}-{d}-{r.u}.txt"
    need(not (root/"witness.txt").exists(),"pending witness")
    if path.exists():
        raw = path.read_text()
    else:
        need(binary,"missing checkpoint")
        try:
            raw = OLD["run"](binary,r,d)
        except subprocess.CalledProcessError as exc:
            if "pair " in exc.stdout:
                store(root/"witness.txt",f"{r.p} {r.u} {d}\n"+exc.stdout)
            raise
    stats,words = parse(raw,r,d)
    if stats[-1]:
        store(root/"witness.txt",raw)
        raise ValueError("positive result requires review")
    store(path,raw)
    return stats,words


def group(p,u,d,root,binary,receipt):
    plan = OLD["T"]["plan"](p,u)
    cases,finals = [],[]
    if d==7:
        data = json.loads((HERE/f"rotate13-{p}-7.json").read_bytes())
        need(data["config"]==OLD["config"]() and data["period"]==p and data["distance"]==7,"reference")
        old, = [row for row in data["rows"] if row["support"]==u]
        need(len(old["cases"])==len(plan),"reference plan")
    for i,(v,shifts) in enumerate(plan):
        q = shifts[0]
        r = Ring(p,v)
        if root:
            stats,words = solve(root,binary,r,d)
        else:
            spec = receipt["cases"][i]
            entries = [w for j,*w in receipt["balanced"] if j==q]
            raw = "".join("word "+" ".join(map(str,w))+"\n" for w in entries)
            raw += "done "+" ".join(map(str,[p,v,d,*spec[2:]]))+"\n"
            stats,words = parse(raw,r,d)
        case = [q,len(shifts),*stats]
        if d==7:
            ref = old["cases"][i]
            need(case[:6]==ref[:6] and case[-4:]==ref[-4:],"distance seven counts")
        cases.append(case)
        finals.extend([q,*word] for word in words)
        if binary and i%10==0:
            print("progress",p,d,u,i,len(plan),stats[-4:],flush=True)
    if d==7:
        need(finals==old["balanced"],"distance seven words")
    totals = [sum(col) for col in zip(*(c[4:] for c in cases))]
    print("verified",p,d,u,len(cases),totals,flush=True)
    return dict(support=u,cases=cases,totals=totals,balanced=finals)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--distance",type=int,choices=(7,8),default=8)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    root,p,d = args.work,args.period,args.distance
    binary = args.binary.resolve() if args.binary else None
    need(root or (args.compare and not binary),"work directory required")
    need(not args.controls or binary,"controls require binary")
    supports = OLD["SHORT"]["masks"](p)
    chosen = args.supports or supports
    need(chosen==[u for u in supports if u in chosen],"support selection")
    pins = config()
    if root:
        root.mkdir(exist_ok=True,parents=True)
        guard = (root/"search.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        manifest = root/"manifest.json"
        if binary:
            store(manifest,dump(dict(config=pins,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==pins,"input configuration")
    if args.controls:
        controls(binary)
    expected = json.loads(args.compare.read_bytes()) if args.compare else None
    rows = [group(p,u,d,root,binary,None if root else expected["rows"][i]) for i,u in enumerate(chosen)]
    totals = [sum(col) for col in zip(*(r["totals"] for r in rows))]
    print("total",p,d,totals,flush=True)
    data = dict(config=pins,period=p,distance=d,rows=rows,totals=totals)
    if args.write:
        store(args.write,dump(data))
    else:
        need(data==expected,"receipt mismatch")


if __name__=="__main__":
    main()
