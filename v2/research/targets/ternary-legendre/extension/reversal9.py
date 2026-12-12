"""Repeat distance eight and test distance nine for a rotated reversal."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
E = runpy.run_path(str(HERE/"reversal8.py"))
R,parse,rebuild = E["R"],E["parse"],E["rebuild"]
Ring,bits,need,digest,dump,store = [R[k] for k in ("Ring","bits","need","digest","dump","store")]


def small(binary):
    for p in (5,11):
        d=min(p,9)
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
                [binary,str(p),str(u),str(d)],text=True,close_fds=False))
            need(set(map(tuple,record["words"]))==ref,"all small rows")
            words+=len(ref)
            pairs+=record["counts"][-1]
        print("control",p,d,n,words,pairs,flush=True)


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
    earlier=HERE/f"reversal8-{p}.json"
    prev=json.loads(earlier.read_bytes())
    prior=f"relabel13-{p}-R.json"
    need(prev["period"]==p and prev["sources"]==
         {x:digest(HERE/x) for x in ("reversal8.cpp","reversal8.py",prior)}
         and json.loads((HERE/prior).read_bytes())["config"]==R["config"](),"prior computation")
    sources={f:digest(HERE/f) for f in ("reversal9.cpp","reversal9.py",earlier.name)}
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"queue.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (work/"witness.txt").exists(),"witness pending")
        plan=work/f"plan-{p}.json"
        if exe:
            store(plan,dump(dict(binary=digest(exe),sources=sources)))
        need(json.loads(plan.read_bytes())["sources"]==sources,"changed source")
    if args.controls:
        small(exe)
    saved=json.loads(gzip.decompress(args.compare.read_bytes())) if args.compare else None
    rows=[]
    for i,u in enumerate(R["I"]["SHORT"]["masks"](p)):
        old=prev["rows"][2*i+1]
        need((old["support"],old["distance"])==(u,8),"operator order")
        for d in (8,9):
            if work:
                need(not (work/"witness.txt").exists(),"pending witness")
                f=work/f"{p}-{u}-{d}.txt"
                if f.exists():
                    raw=f.read_text()
                else:
                    need(exe,"incomplete")
                    cmd=[exe,str(p),str(u),str(d)]
                    out=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,close_fds=False)
                    if "pair " in out.stdout:
                        store(work/"witness.txt",f"{p} {u} {d}\n"+out.stdout)
                        raise ArithmeticError("candidate needs review")
                    out.check_returncode()
                    raw=out.stdout
            else:
                raw=rebuild(p,saved["rows"][len(rows)])
            record=parse(p,u,d,raw)
            need(rebuild(p,record)==raw,"row order")
            if d==8:
                need(record["counts"]==old["counts"] and
                     sorted(record["words"])==sorted(old["words"]),"distance eight regression")
            if work and not f.exists():
                store(f,raw)
            rows.append(record)
            print("checked",p,u,d,record["counts"],flush=True)
    result=dict(period=p,sources=sources,rows=rows)
    if saved is not None:
        need(result==saved,"receipt mismatch")
    if args.write:
        raw=json.dumps(result,separators=(",",":"),sort_keys=True).encode()
        if args.write.exists():
            need(gzip.decompress(args.write.read_bytes())==raw,"conflicting receipt")
        else:
            tmp=args.write.with_suffix(".pending")
            tmp.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            tmp.replace(args.write)
    print("complete",p,[sum(t) for t in zip(*(s["counts"] for s in rows[1::2]))],flush=True)


if __name__=="__main__":
    main()
