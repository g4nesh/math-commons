"""Repeat distance seven and test distance eight for a rotated reversal."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"relabel13.py"))
Ring,bits,need,digest,dump,store = [R[k] for k in ("Ring","bits","need","digest","dump","store")]


def parse(p,u,d,raw):
    r=Ring(p,u)
    rows=[]
    pairs=set()
    hits=set()
    skew=0
    lines=raw.splitlines()
    for line in lines[:-1]:
        kind,*fields=line.split()
        row=tuple(map(int,fields))
        if kind=="pair":
            need(row in pairs and row not in hits,"pair output")
            hits.add(row)
            continue
        need(kind=="word" and len(row)==4,"output")
        ok,hit=R["test"](r,(d,*row),0,0)
        if hit:
            pairs.add(row)
        skew+=ok
        rows.append(row)
    key,*values=lines[-1].split()
    n,v,k,*c=map(int,values)
    need(key=="done" and [n,v,k]==[p,u,d] and len(c)==7,"summary")
    need(c[0]==comb(p,d) and 0<=c[1]<=c[0] and
         c[2]==c[1]*((3**d-(-1)**d)//4) and c[2]>=c[3]>=c[4],"coverage")
    need(len(rows)==len(set(rows)) and c[4:]==[len(rows),skew,len(hits)] and
         hits==pairs and (p<53 or not hits),"lag counts or possible witness")
    return dict(support=u,distance=d,counts=c,words=[list(r) for r in rows],
                sha256=sha256(raw.encode()).hexdigest())


def small(binary):
    for p in (5,11):
        d=min(p,8)
        n=words=pairs=0
        for u in range(1,1<<p):
            if any(((u&((u<<j)|(u>>(p-j)))).bit_count()&1)!=(j==0) for j in range(p)):
                continue
            n+=1
            r=Ring(p,u)
            images=[r.image(x) for x in range(1<<p)]
            h=r.h
            ref=set()
            for e0 in combinations(range(p),h-1):
                e=sum(1<<i for i in e0)
                a=images[e]
                if a.bit_count()!=h-1:
                    continue
                for f0 in combinations(bits(r.all^e),h):
                    f=sum(1<<i for i in f0)
                    c=images[f]
                    if a&c or c.bit_count()!=h:
                        continue
                    b,g=r.star(r.all^a^c),r.star(a)
                    if ((e^b)|(f^g)).bit_count()==d:
                        ref.add((e,f,b,g))
            record=parse(p,u,d,subprocess.check_output(
                [binary,str(p),str(u),str(d)],text=True))
            need(set(map(tuple,record["words"]))==ref,"all small rows")
            words+=len(ref)
            pairs+=record["counts"][-1]
        print("control",p,d,n,words,pairs,flush=True)


def rebuild(p,record):
    u,d=record["support"],record["distance"]
    raw="".join("word "+" ".join(map(str,row))+"\n" for row in record["words"])
    return raw+"done "+" ".join(map(str,[p,u,d,*record["counts"]]))+"\n"


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    parser.add_argument("--write",type=Path)
    parser.add_argument("--compare",type=Path)
    args=parser.parse_args()
    p=args.period
    work=args.work
    exe=args.binary.resolve() if args.binary else None
    need(not args.controls or exe,"controls require an executable")
    need((not exe or work) and (work or args.compare),"work directory or receipt")
    earlier=HERE/f"relabel13-{p}-R.json"
    prev=json.loads(earlier.read_bytes())
    pins=R["config"]()
    need(pins==prev["config"] and prev["period"]==p and prev["mode"]=="R",
         "prior inputs")
    sources={f:digest(HERE/f) for f in ("reversal8.cpp","reversal8.py",earlier.name)}
    if work:
        work.mkdir(exist_ok=True,parents=True)
        plan=work/f"plan-{p}.json"
        if exe:
            store(plan,dump(dict(binary=digest(exe),sources=sources)))
        need(json.loads(plan.read_bytes())["sources"]==sources,"changed source")
    if args.controls:
        small(exe)
    saved=json.loads(args.compare.read_bytes()) if args.compare else None
    rows=[]
    for i,u in enumerate(R["I"]["SHORT"]["masks"](p)):
        old=prev["rows"][i]
        need(old["support"]==u,"operator order")
        for d in (7,8):
            if work:
                need(not (work/"witness.txt").exists(),"pending witness")
                f=work/f"{p}-{u}-{d}.txt"
                if not f.exists():
                    need(exe,"incomplete")
                    cmd=[exe,str(p),str(u),str(d)]
                    out=subprocess.run(cmd,text=True,stdout=subprocess.PIPE)
                    if "pair " in out.stdout:
                        store(work/"witness.txt",out.stdout)
                        raise ArithmeticError("candidate needs review")
                    out.check_returncode()
                    parse(p,u,d,out.stdout)
                    store(f,out.stdout)
                raw=f.read_text()
            else:
                raw=rebuild(p,saved["rows"][len(rows)])
            record=parse(p,u,d,raw)
            need(rebuild(p,record)==raw,"row order")
            if d==7:
                ref=old["cases"][0]
                counts=ref["counts"][6]
                need(record["counts"]==counts[:3]+counts[4:] and
                     sorted(record["words"])==sorted(row[1:] for row in ref["words"] if row[0]==7),
                     "distance seven regression")
            rows.append(record)
            print("checked",p,u,d,record["counts"],flush=True)
    result=dict(period=p,sources=sources,rows=rows)
    if args.write:
        store(args.write,dump(result))
    if saved:
        need(result==saved,"receipt mismatch")
    print("complete",p,[sum(t) for t in zip(*(s["counts"] for s in rows[1::2]))],flush=True)


if __name__=="__main__":
    main()
