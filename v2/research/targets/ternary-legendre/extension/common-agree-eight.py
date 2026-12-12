"""Test eight extra agreements after aligning a whole color at 53 or 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
REF=runpy.run_path(str(HERE/"common-color-six.py"))
need,bits,mask,digest,store,encode=(REF[k] for k in
                                   ("need","bits","mask","digest","store","encode"))
STEP=256


def centered(p):
    # Translate the two four-sets to put their common centroid at zero.
    sets={}
    intersections=[Counter() for _ in range(5)]
    for three in combinations(range(p),3):
        last=-sum(three)%p
        if last<=three[-1]:
            continue
        sites=three+(last,)
        sets[mask(sites)]=sites
        for k,row in enumerate(intersections):
            row.update(combinations(sites,k))
    need(p*len(sets)==comb(p,4),"centering count")
    ordered=sum((-1)**k*sum(v*v for v in row.values()) for k,row in enumerate(intersections))
    return sets,ordered


def plan(p):
    sets,total=centered(p)
    def image(a,u):
        return mask(i*u%p for i in sets[a])
    rev={a:image(a,-1) for a in sets}
    canon={}
    to_min={}
    sizes={}
    for a in sorted(sets):
        if a in canon:
            continue
        powers={}
        for u in range(1,p):
            b=image(a,u)
            powers.setdefault(b,[]).append(pow(u,-1,p))
        need(min(powers)==a and set(powers)<=sets.keys(),"dilations")
        sizes[a]=len(powers)
        for b,units in powers.items():
            need(b not in canon and all(image(b,u)==a for u in units),"canonical maps")
            canon[b]=a
            to_min[b]=units
    kept=[]
    omitted=tried=0
    for a,m in sizes.items():
        for b in sorted(sets):
            if a&b:
                continue
            tried+=m
            # Any reflection of the union fixes its centroid zero.
            if a|b==rev[a]|rev[b]:
                omitted+=m
                continue
            if canon[b]<a:
                continue
            others=[image(b,u) for u in to_min[a]]
            if canon[b]==a:
                others.extend(image(a,u) for u in to_min[b])
            need(len(others)==len(set(others)),"stabilizer")
            if b==min(others):
                kept.append((a,b))
    need(tried==total==omitted+2*(p-1)*len(kept),"ordered pair coverage")
    return kept,total,omitted


def dimension(p,b):
    # E = constant J + B times a symmetric element of augmentation zero.
    sites=bits(b)
    pivots={}
    for i in sites:
        v=1
        for t in sites:
            d=(t-i)%p
            if d:
                v^=1<<min(d,p-d)
        while v:
            k=v.bit_length()
            if k not in pivots:
                pivots[k]=v
                break
            v^=pivots[k]
    return p//2+1-len(pivots)


def render(p,row):
    return "done "+" ".join(map(str,[p,*row]))+"\n"


def parse(p,pos,neg,line):
    kind,*vals=line.split()
    period,a,b,dim,n,x,y,*counts=map(int,vals)
    need(kind=="done" and (period,a,b)==(p,pos,neg) and len(counts)==14,"key")
    need(dim==dimension(p,a|b) and 1<=n<=1<<dim and not x&(a|b)
         and 0<=x<1<<p and 0<=y<1<<64,"binary space")
    need(counts[0]+counts[7]<n,"zero mask")
    for i in (0,7):
        r,s,t,u,v,w,z=counts[i:i+7]
        need(r>=s>=t>=0 and t<=u and u>=v>=w==z==0
             and bool(t)==bool(u),"solution counts or witness")
    row=[a,b,dim,n,x,y,*counts]
    need(line==render(p,row),"line format")
    return row


def compute(exe,p,keys,work,direct=False):
    need(not (work/"witness.txt").exists(),"pending witness")
    cmd=[exe,str(-p if direct else p),*[str(v) for ab in keys for v in ab]]
    out=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,close_fds=False)
    if p>=53 and "pair " in out.stdout:
        store(work/"witness.txt",out.stdout)
        raise ArithmeticError("physical witness")
    out.check_returncode()
    return out.stdout


def six_keys(p):
    prior=json.loads(gzip.decompress((HERE/f"common-color-six-{p}.json.gz").read_bytes()))
    want={}
    for row in prior["rows"]:
        b,e=row[:2]
        want[b,e]=row[6:12] # exact skew, system and all following counters
    keys=[]
    for b in sorted({b for b,e in want}):
        sites=bits(b)
        for t in combinations(sites[1:],3):
            if (sum(sites)-2*sum(t))%p==0:
                keys.append((b^mask(t),mask(t)))
    return keys,want


def six_control(exe,p,work):
    keys,goal=six_keys(p)
    counts={k:[0]*6 for k in goal}
    h=(p+1)//3
    stream=sha256()
    for start in range(0,len(keys),STEP):
        need(not (work/"witness.txt").exists(),"pending witness")
        f=work/f"control-{p}-{start:06d}.txt"
        batch=keys[start:start+STEP]
        raw=f.read_text() if f.exists() else compute(exe,p,batch,work)
        lines=raw.splitlines(keepends=True)
        need(len(batch)==len(lines),"control batch")
        for (a,b),line in zip(batch,lines):
            row=parse(p,a,b,line)
            for i in (0,1):
                additions=row[7+7*i:13+7*i]
                acc=counts[a|b,h-1+i]
                for j,v in enumerate(additions):
                    acc[j]+=v
        stream.update(raw.encode())
        if not f.exists():
            store(f,raw)
    need(goal==counts,"six-site agreement counters")
    print("six",p,len(keys),len(goal),stream.hexdigest(),flush=True)


def literal(p,pos,neg):
    # Use independent positions of E and try the signs on S directly.
    h=(p+1)//3
    b=pos|neg
    full=(1<<p)-1
    answers=set()
    counts=[[0]*7,[0]*7]
    possible=hits=x=y=0
    def signed(a,k=0):
        return [((a>>i)&1)*(1-2*((k>>i)&1)) for i in range(p)]
    def corr(a,b):
        return [sum(a[i]*b[(i+j)%p] for i in range(p)) for j in range(p)]
    def norm(a):
        return corr(a,a)
    W=signed(b,neg)
    for r in (0,1):
        for e in REF["small_masks"](p,b,r):
            E=signed(e)
            z=corr(E,W)
            if any((v-z[-i])%2 for i,v in enumerate(z)):
                continue
            possible+=1
            if any((v-z[-i])%4 for i,v in enumerate(z)):
                continue
            hits+=1
            x^=e
            y+=e
            size=e.bit_count()
            if size not in (h-1,h):
                continue
            row=counts[size-h+1]
            row[0]+=1
            if any(v!=z[-i] for i,v in enumerate(z)):
                continue
            row[1]+=1
            s=full^b^e
            sites=bits(s)
            w=len(sites)//2
            good=0
            for i in range(1<<len(sites)):
                if i.bit_count()%2!=w%2 or (len(sites)%2==0 and i%2):
                    continue
                q=mask(sites[j] for j in bits(i))
                err=[3*r+t+v-(2*size-h-1) for r,t,v in zip(norm(E),norm(W),norm(signed(s,q)))][1:]
                if any(v%4 for v in err):
                    continue
                good=1
                row[3]+=1
                if i.bit_count()!=w:
                    continue
                row[4]+=1
                if any(err):
                    continue
                row[5]+=1
                f,g=pos|(s^q),pos|q
                words=[[0 if e>>j&1 else 1 if a>>j&1 else 2 for j in range(p)] for a in (f,g)]
                for j in range(1,p):
                    t=Counter((a[(k+j)%p]-a[k])%3 for k in range(p) for a in words)
                    need([t[k] for k in range(3)]==[2*h-2,2*h,2*h],"pair")
                row[6]+=1
                answers.add((p,e,f,g))
            row[2]+=good
    d=dimension(p,b)
    need(possible==1<<d,"literal dimension")
    return [pos,neg,d,hits,x,y%(1<<64),*counts[0],*counts[1]],answers


def controls(exe,work):
    a=sorted(centered(11)[0])
    cases={11:[(x,y) for x,y in combinations(a,2) if not x&y],
           29:[(928,j) for j in (24581,3276801,5259268,10493954)]}
    for p,keys in cases.items():
        raw=compute(exe,p,keys,work)
        need(raw==compute(exe,p,keys,work,True),"direct traversal")
        lines=raw.splitlines(keepends=True)
        got=set(tuple(map(int,l.split()[1:])) for l in lines if l.startswith("pair "))
        want=set()
        records=[]
        for x,y in keys:
            row,answers=literal(p,x,y)
            records.append(row)
            want.update(answers)
        done="".join(l for l in lines if l.startswith("done "))
        need(got==want and len(lines)==len(got)+len(keys)
             and done=="".join(render(p,r) for r in records),"literal counters")
        print("literal",p,len(keys),[sum(v) for v in zip(*(r[6:] for r in records))],flush=True)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=(53,59))
    ap.add_argument("--work",type=Path)
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--controls",action="store_true")
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--write",type=Path)
    group.add_argument("--compare",type=Path)
    args=ap.parse_args()
    p,work=args.period,args.work
    exe=args.binary.resolve() if args.binary else None
    need((not exe or work) and (not args.controls or exe) and (work or args.compare),"options")
    pins={name:digest(HERE/name) for name in ("common-agree-eight.py","common-agree-eight.cpp",
          "common-color-five.py","common-color-six.py",f"common-color-six-{p}.json.gz")}
    saved=json.loads(gzip.decompress(args.compare.read_bytes())) if args.compare else None
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"queue.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        config=work/f"plan-{p}.json"
        need(not (work/"witness.txt").exists(),"pending witness")
        if exe:
            store(config,encode(dict(sources=pins,binary=digest(exe))))
        need(json.loads(config.read_bytes())["sources"]==pins,"source drift")
    if args.controls:
        controls(exe,work)
        six_control(exe,p,work)
    keys,total,omit=plan(p)
    print("classes",p,len(keys),total,omit,flush=True)
    if args.controls:
        control=[keys[i] for i in (0,1,len(keys)//3,len(keys)//2,-1)]
        need(compute(exe,p,control,work)==compute(exe,p,control,work,True),"direct masks")
    rows=[]
    stream=sha256()
    dims=Counter()
    for start in range(0,len(keys),STEP):
        batch=keys[start:start+STEP]
        if work:
            need(not (work/"witness.txt").exists(),"pending witness")
            path=work/f"{p}-{start:06d}.txt"
            if path.exists():
                raw=path.read_text()
            else:
                need(exe,"missing checkpoint")
                raw=compute(exe,p,batch,work)
        else:
            chunk=saved["rows"][start:start+len(batch)]
            raw="".join(render(p,[*key,*r]) for key,r in zip(batch,chunk))
        lines=raw.splitlines(keepends=True)
        need(len(lines)==len(batch),"batch size")
        for (a,b),line in zip(batch,lines):
            row=parse(p,a,b,line)
            dims[row[2]]+=1
            rows.append(row[2:])
        stream.update(raw.encode())
        if work and not path.exists():
            store(path,raw)
        if start%(64*STEP)==0:
            print("progress",p,len(rows),len(keys),flush=True)
    totals=[sum(1<<r[0] for r in rows),sum(r[1] for r in rows)]
    totals.extend(sum(r[j] for r in rows) for j in range(4,18))
    result=dict(period=p,sources=pins,ordered=total,reflected=omit,rows=rows,
                dimensions=sorted(map(list,dims.items())),totals=totals,sha256=stream.hexdigest())
    if args.compare:
        need(result==saved,"receipt mismatch")
    else:
        data=encode(result).encode()
        if args.write.exists():
            need(gzip.decompress(args.write.read_bytes())==data,"conflicting results")
        else:
            f=args.write.with_suffix(f".{os.getpid()}.pending")
            f.write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
            f.replace(args.write)
    print("complete",p,len(rows),totals,flush=True)


if __name__=="__main__":
    main()
