"""Check distance eight after exchanging two letters of a translated row."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
R=runpy.run_path(str(HERE/"relabel13.py"))
I,T,bits,Ring,need,digest,dump,store=[R[k] for k in
    ("I","T","bits","Ring","need","digest","dump","store")]


def check(op,m,w,raw):
    p,h=op.p,op.h
    rows=[]
    pairs=set()
    tagged=set()
    lags=[0,0,0]
    matches=[0,0,0]
    counts=[]
    deficient=None
    for line in raw.splitlines():
        key,*fields=line.split()
        row=tuple(map(int,fields))
        if key=="word":
            d=row[0]
            need(len(row)==5 and 0<=d-w<=min(2,p-w,8-w) and not counts,"word format")
            skew,hit=R["test"](op,row,m,w)
            lags[d-w]+=skew
            matches[d-w]+=1
            rows.append(row)
            if hit:
                pairs.add(row)
        elif key=="pair":
            need(row in pairs and row not in tagged,"physical candidate")
            tagged.add(row)
        else:
            n,v,size,r,marked,*c=row
            need(key=="done" and (p,op.u,w,len(counts))==(n,v,size,r) and len(c)==8,"summary")
            if r==0:
                deficient=marked
            length=p-h-w//2
            need(marked==deficient and 0<=marked<=c[1]<=c[0] and
                 c[0]*p==comb(p,w) and (not r or c[:2]==counts[0][:2]),"markings")
            expected=(c[1]-marked)*comb(length,r)+marked*comb(length+1,r)
            need(c[2]==expected<<w and c[3]*2==c[2] and
                 c[3:]==sorted(c[3:],reverse=True) and c[5:]==[
                 matches[r],lags[r],sum(x[0]==w+r for x in pairs)],"counts")
            counts.append(c)
    need(len(counts)==1+min(2,p-w,8-w) and len(rows)==len(set(rows))
         and tagged==pairs and (p<53 or not pairs),"completeness or witness")
    return dict(width=w,deficient=deficient,counts=counts,words=[list(x) for x in rows])


def reconstruct(op,record):
    w=record["width"]
    lines=["word "+" ".join(map(str,row))+"\n" for row in record["words"]]
    for r,c in enumerate(record["counts"]):
        nums=[op.p,op.u,w,r,record["deficient"],*c]
        lines.append("done "+" ".join(map(str,nums))+"\n")
    return "".join(lines)


def execute(exe,op,m,w,work=None):
    args=[exe,str(op.p),str(op.u),str(m),str(w)]
    result=subprocess.run(args,text=True,stdout=subprocess.PIPE)
    if op.p>=53 and "pair " in result.stdout:
        store(work/"witness.txt",result.stdout)
        raise ArithmeticError("candidate for review")
    result.check_returncode()
    return result.stdout


def small(exe):
    for p in (5,11):
        cases=words=hits=0
        for u in range(2,1<<p):
            if any(((u&((u<<j)|(u>>(p-j)))).bit_count()&1)!=(j==0) for j in range(p)):
                continue
            op=Ring(p,u)
            m=I["inverse"](op,u)
            expected={w:set() for w in range(2,min(9,p),2)}
            im=[op.image(a) for a in range(1<<p)]
            h=op.h
            for k in (h-1,h):
                for positions in combinations(range(p),k):
                    e=sum(1<<i for i in positions)
                    b=im[e]
                    w=(e^b).bit_count()
                    if b.bit_count()!=k or w not in expected or sum(bits(e^b))%p:
                        continue
                    size=2*h-1-k
                    for other in combinations(bits(op.all^e),size):
                        f=sum(1<<i for i in other)
                        g=im[f]
                        if b&g or g.bit_count()!=size:
                            continue
                        target=op.all^b^g
                        d=((e^b)|(f^target)).bit_count()
                        if d<=min(8,w+2):
                            expected[w].add((d,e,f,b,target))
            for w,ref in expected.items():
                data=check(op,m,w,execute(exe,op,m,w))
                need(set(map(tuple,data["words"]))==ref,"direct controls")
                cases+=1
                words+=len(ref)
                hits+=sum(c[-1] for c in data["counts"])
        print("controls",p,cases,words,hits,flush=True)


def group(p,u,old,root,exe,saved):
    base=Ring(p,u)
    cases=[]
    stream=sha256()
    originals=old["cases"]
    plan=T["plan"](p,u)
    need(len(originals)==len(plan) and old["support"]==u,"previous group")
    for i,(v,shifts) in enumerate(plan):
        q=shifts[0]
        op=Ring(p,v)
        m=I["inverse"](base,v)
        first=originals[i]
        need((first["shift"],first["multiplicity"],first["inverse"])==(q,len(shifts),m),
             "prior shifted operators")
        blocks=[]
        for j,w in enumerate((6,8)):
            if root:
                need(not (root/"witness.txt").exists(),"pending witness")
                path=root/f"{p}-{u}-{q:02d}-{w}.txt"
                if path.exists():
                    raw=path.read_text()
                else:
                    need(exe,"incomplete checkpoint")
                    raw=execute(exe,op,m,w,root)
            else:
                raw=reconstruct(op,saved["cases"][i]["blocks"][j])
            result=check(op,m,w,raw)
            need(reconstruct(op,result)==raw,"output order")
            if w==6:
                need(result["counts"][:2]==first["counts"] and
                     sorted(x for x in result["words"] if x[0]<8)==sorted(first["words"]),
                     "distances six and seven")
            stream.update(raw.encode())
            if root and not path.exists():
                store(path,raw)
            blocks.append(result)
        cases.append(dict(shift=q,multiplicity=len(shifts),inverse=m,blocks=blocks))
    totals=[]
    for j in range(2):
        sums=zip(*(case["blocks"][j]["counts"][-1] for case in cases))
        totals.append([sum(s) for s in sums])
    print("verified",p,u,len(cases),[t[5:] for t in totals],flush=True)
    return dict(support=u,cases=cases,totals=totals,sha256=stream.hexdigest())


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    parser.add_argument("--write",type=Path)
    parser.add_argument("--compare",type=Path)
    args=parser.parse_args()
    p,work=args.period,args.work
    exe=args.binary.resolve() if args.binary else None
    need((not args.controls or exe) and (not exe or work) and (work or args.compare),"options")
    old=HERE/f"relabel13-{p}-C.json"
    reference=json.loads(old.read_bytes())
    need(reference["period"]==p and reference["mode"]=="C"
         and reference["config"]==R["config"](),"earlier receipt or source mismatch")
    sources={f:digest(HERE/f) for f in ("exchange8.cpp","exchange8.py",old.name)}
    if work:
        work.mkdir(parents=True,exist_ok=True)
        plan=work/f"plan-{p}.json"
        if exe:
            store(plan,dump(dict(binary=digest(exe),sources=sources)))
        need(json.loads(plan.read_bytes())["sources"]==sources,"work pins")
    if args.controls:
        small(exe)
    saved=json.loads(args.compare.read_bytes()) if args.compare else None
    rows=[]
    for i,u in enumerate(I["SHORT"]["masks"](p)):
        prior=reference["rows"][i]
        rows.append(group(p,u,prior,work,exe,saved["rows"][i] if saved else None))
    receipt=dict(period=p,sources=sources,rows=rows)
    if args.write:
        store(args.write,dump(receipt))
    if args.compare:
        need(saved==receipt,"receipt mismatch")
    for j,w in enumerate((6,8)):
        print("complete",p,w,[sum(x) for x in zip(*(r["totals"][j] for r in rows))],flush=True)


if __name__=="__main__":
    main()
