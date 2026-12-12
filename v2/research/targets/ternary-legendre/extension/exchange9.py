"""Distance-nine forward transpositions. Replay all distance-eight controls."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import gzip
import json
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
E=runpy.run_path(str(HERE/"exchange8.py"))
R,I,T,bits,Ring,need,digest,dump,store=[E[k] for k in
    ("R","I","T","bits","Ring","need","digest","dump","store")]


def parse(op,m,w,d,raw):
    p=op.p
    rows=[]
    pairs=set()
    tags=set()
    skew=0
    counts=None
    for line in raw.splitlines():
        kind,*fields=line.split()
        a=tuple(map(int,fields))
        need(counts is None,"extra lines")
        if kind=="word":
            need(len(a)==4,"word format")
            ok,hit=R["test"](op,(d,*a),m,w)
            rows.append(a)
            skew+=ok
            if hit:
                pairs.add(a)
        elif kind=="pair":
            need(a in pairs and a not in tags,"pair mismatch")
            tags.add(a)
        else:
            n,v,k,r,marked,*counts=a
            need(kind=="done" and (n,v,k,r)==(p,op.u,w,d-w) and len(counts)==8,"summary")
            need(counts[0]*p==comb(p,w) and 0<=marked<=counts[1]<=counts[0],"marks")
            z=p-op.h-w//2
            total=(counts[1]-marked)*comb(z,r)+marked*comb(z+1,r)
            need(counts[2]==total<<w and counts[3]*2==counts[2]
                 and counts[3:]==sorted(counts[3:],reverse=True)
                 and counts[5:]==[len(rows),skew,len(pairs)],"totals")
    need(counts is not None and tags==pairs and len(set(rows))==len(rows) and
         (p<53 or not tags),"incomplete, duplicate or positive result")
    return dict(width=w,deficient=marked,counts=counts,words=[list(x) for x in rows])


def build(op,d,record):
    w=record["width"]
    lines=["word "+" ".join(map(str,row)) for row in record["words"]]
    nums=[op.p,op.u,w,d-w,record["deficient"],*record["counts"]]
    lines.append("done "+" ".join(map(str,nums)))
    return "\n".join(lines)+"\n"


def execute(exe,op,m,w,d,root=None):
    args=[exe,*map(str,(op.p,op.u,m,w,d-w))]
    run=subprocess.run(args,stdout=subprocess.PIPE,text=True,close_fds=False)
    if op.p>=53 and "pair " in run.stdout:
        store(root/"witness.txt"," ".join(args[1:])+"\n"+run.stdout)
        raise ArithmeticError("candidate for review")
    run.check_returncode()
    return run.stdout


def small(exe):
    for p in (5,11):
        c=Counter()
        for u in range(2,1<<p):
            if any(((u&((u<<j)|(u>>(p-j)))).bit_count()&1)!=(j==0) for j in range(p)):
                continue
            op=Ring(p,u)
            m=I["inverse"](op,u)
            expected={(w,w+r):set() for w in range(2,min(9,p),2)
                      for r in range(1+min(3,p-w,9-w))}
            im=[op.image(a) for a in range(1<<p)]
            h=op.h
            for k in (h-1,h):
                for pos in combinations(range(p),k):
                    e=sum(1<<i for i in pos)
                    b=im[e]
                    w=(e^b).bit_count()
                    if b.bit_count()!=k or sum(bits(e^b))%p:
                        continue
                    size=2*h-1-k
                    for other in combinations(bits(op.all^e),size):
                        f=sum(1<<i for i in other)
                        g=im[f]
                        if b&g or g.bit_count()!=size:
                            continue
                        t=op.all^b^g
                        d=((e^b)|(f^t)).bit_count()
                        if (w,d) in expected:
                            expected[w,d].add((e,f,b,t))
            for (w,d),ref in expected.items():
                data=parse(op,m,w,d,execute(exe,op,m,w,d))
                need(set(map(tuple,data["words"]))==ref,"small words")
                c.update(cases=1,words=len(ref),pairs=data["counts"][-1])
                if d==9:
                    c.update(nine=len(ref),pairs9=data["counts"][-1])
        print("direct",p,dict(c),flush=True)


def block(root,exe,op,m,w,q,u,prior,saved):
    need(prior["width"]==w,"control width")
    control=dict(width=w,deficient=prior["deficient"],counts=prior["counts"][-1],
                 words=[x[1:] for x in prior["words"] if x[0]==8])
    for d,expected in ((8,control),(9,saved)):
        if root:
            need(not (root/"witness.txt").exists(),"pending witness")
            path=root/f"{op.p}-{u}-{q:02d}-{w}-{d}.txt"
            if path.exists():
                raw=path.read_text()
            else:
                need(exe,"missing checkpoint")
                raw=execute(exe,op,m,w,d,root)
        else:
            raw=build(op,d,expected)
        result=parse(op,m,w,d,raw)
        need(build(op,d,result)==raw,"noncanonical output")
        if d==8:
            need(result["counts"]==control["counts"] and result["deficient"]==control["deficient"]
                 and sorted(result["words"])==sorted(control["words"]),"distance-eight control")
        else:
            need(result["counts"][:2]==control["counts"][:2] and
                 result["deficient"]==control["deficient"],"common marks")
        if root and not path.exists():
            store(path,raw)
    return result,raw


def group(p,u,old,root,exe,saved):
    base=Ring(p,u)
    cases=[]
    stream=sha256()
    plan=T["plan"](p,u)
    need(old["support"]==u and len(plan)==len(old["cases"]),"shape")
    for i,(v,shifts) in enumerate(plan):
        q=shifts[0]
        op=Ring(p,v)
        m=I["inverse"](base,v)
        control=old["cases"][i]
        need((control["shift"],control["multiplicity"],control["inverse"])==(q,len(shifts),m),
             "operator mismatch")
        blocks=[]
        for j,w in enumerate((6,8)):
            data=saved["cases"][i]["blocks"][j] if saved else None
            result,raw=block(root,exe,op,m,w,q,u,control["blocks"][j],data)
            stream.update(raw.encode())
            blocks.append(result)
        cases.append(dict(shift=q,multiplicity=len(shifts),inverse=m,blocks=blocks))
    totals=[]
    for j in range(2):
        totals.append([sum(s) for s in zip(*(case["blocks"][j]["counts"] for case in cases))])
    print("verified",p,u,len(cases),[t[5:] for t in totals],flush=True)
    return dict(support=u,cases=cases,totals=totals,sha256=stream.hexdigest())


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--write",type=Path)
    parser.add_argument("--compare",type=Path)
    parser.add_argument("--controls",action="store_true")
    a=parser.parse_args()
    p,root=a.period,a.work
    exe=a.binary.resolve() if a.binary else None
    need((not exe or root) and (root or a.compare) and (not a.controls or exe),"options")
    previous=HERE/f"exchange8-{p}.json"
    reference=json.loads(previous.read_bytes())
    prior=f"relabel13-{p}-C.json"
    need(reference["period"]==p and reference["sources"]==
         {x:digest(HERE/x) for x in ("exchange8.cpp","exchange8.py",prior)}
         and json.loads((HERE/prior).read_bytes())["config"]==R["config"](),"earlier sources")
    sources={x:digest(HERE/x) for x in ("exchange9.cpp","exchange9.py",previous.name)}
    if root:
        root.mkdir(parents=True,exist_ok=True)
        guard=(root/"worker.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        plan=root/f"plan-{p}.json"
        need(not (root/"witness.txt").exists(),"witness pending")
        if exe:
            store(plan,dump(dict(binary=digest(exe),sources=sources)))
        need(json.loads(plan.read_bytes())["sources"]==sources,"work pins")
    if a.controls:
        small(exe)
    saved=json.loads(gzip.decompress(a.compare.read_bytes())) if a.compare else None
    rows=[]
    supports=I["SHORT"]["masks"](p)
    need(len(supports)==len(reference["rows"]),"support count")
    for i,u in enumerate(supports):
        rows.append(group(p,u,reference["rows"][i],root,exe,saved["rows"][i] if saved else None))
    result=dict(period=p,sources=sources,rows=rows)
    if saved is not None:
        need(result==saved,"receipt mismatch")
    if a.write:
        raw=json.dumps(result,separators=(",",":"),sort_keys=True).encode()
        if a.write.exists():
            need(gzip.decompress(a.write.read_bytes())==raw,"conflicting receipt")
        else:
            tmp=a.write.with_suffix(".pending")
            tmp.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            tmp.replace(a.write)
    for j,w in enumerate((6,8)):
        print("complete",p,w,[sum(x) for x in zip(*(r["totals"][j] for r in rows))],flush=True)


if __name__=="__main__":
    main()
