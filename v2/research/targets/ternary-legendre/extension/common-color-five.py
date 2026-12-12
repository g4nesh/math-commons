"""Check five additional agreements and five switches outside a shared color."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import json
import os
import subprocess

HERE=Path(__file__).resolve().parent


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


def bits(a):
    return [i for i in range(a.bit_length()) if a>>i&1]


def mask(pos):
    return sum(1<<i for i in pos)


def plans(p):
    # Each ordered pair of distinct sites has a unique image (0,1).
    done=set()
    rows=[]
    for triple in combinations(range(2,p),3):
        sites=(0,1,*triple)
        if sites in done:
            continue
        images=Counter()
        for a in sites:
            for b in sites:
                if a==b:
                    continue
                u=pow(b-a,-1,p)
                images[tuple(sorted((i-a)*u%p for i in sites))]+=1
        need(min(images)==sites and not done.intersection(images),"canonical support")
        done.update(images)
        stabilizer=images[sites]
        need(all(n==stabilizer for n in images.values()),"stabilizer")
        twice=2*sum(sites)*pow(5,-1,p)%p
        reflected=all((twice-i)%p in sites for i in sites)
        need(reflected==(stabilizer%2==0),"reflection")
        rows.append((mask(sites),p*(p-1)//stabilizer,reflected))
    need(len(done)==comb(p-2,3) and sum(n for _,n,_ in rows)==comb(p,5),"coverage")
    return rows


def reduce_rows(p,b):
    # Rank of the disjointness and symmetric parity constraints directly on E.
    full=(1<<p)-1
    pivots={}
    for x in [full]+[1<<i for i in bits(b)]+[
        mask((i+j)%p for i in bits(b))^mask((i-j)%p for i in bits(b)) for j in range(1,p//2+1)]:
        while x:
            k=x.bit_length()
            if k not in pivots:
                pivots[k]=x
                break
            x^=pivots[k]
    return pivots


def dimension(p,b):
    return p-len(reduce_rows(p,b))


def small_masks(p,b):
    if p==11:
        for size in range(0,p-4,2):
            for sites in combinations(bits(((1<<p)-1)^b),size):
                yield mask(sites)
        return
    pivots=reduce_rows(p,b)
    free=[i for i in range(p) if i+1 not in pivots]
    for j in range(1<<len(free)):
        e=mask(free[i] for i in bits(j))
        for k in sorted(pivots):
            if (pivots[k]&e).bit_count()%2:
                e|=1<<(k-1)
        yield e


CONTROL=[1039,8388747]


def direct(b,p):
    # All E by direct subsets at 11 and by the defining equations at 29.
    h=(p+1)//3
    full=(1<<p)-1
    def signed(s,f=0):
        return [(1 if s>>i&1 else 0)*(-1 if f>>i&1 else 1) for i in range(p)]
    def dot(v,w):
        return [sum(v[i]*w[(i+j)%p] for i in range(p)) for j in range(p)]
    def skew(v,w):
        a=dot(v,w)
        return [a[j]-a[-j] for j in range(p)]
    def norm(v):
        return dot(v,v)
    rows=[[0]*7 for _ in (0,1)]
    hits=set()
    total=weighted=0
    for e in small_masks(p,b):
        E=signed(e)
        if any(t%2 for t in skew(E,signed(b))):
            continue
        total+=1
        if e.bit_count()!=h:
            continue
        weighted+=1
        large=full^b^e
        parity=dot(E,signed(large))
        for which in combinations(bits(b),2):
            m=mask(which)
            B=signed(b,m)
            delta=skew(E,B)
            for mode,r in enumerate(rows):
                if any((x-2*mode*y)%4 for x,y in zip(delta,parity)):
                    continue
                r[0]+=1
                if not mode and any(delta):
                    continue
                r[1]+=1
                count=0
                for j in range(1<<large.bit_count()):
                    q=mask(t for k,t in enumerate(bits(large)) if j>>k&1)
                    if (j&1) or q.bit_count()%2!=(h-3)%2:
                        continue
                    L=signed(large,q)
                    skew_large=skew(E,L)
                    test=[3*a+d+c-(h-1) for a,d,c in zip(norm(E),norm(B),norm(L))][1:]
                    if any(v%4 for v in test) or (mode and any(v%4 for v in skew_large)):
                        continue
                    count+=1
                    r[3]+=1
                    if q.bit_count()!=h-3:
                        continue
                    r[4]+=1
                    if any(test) or (mode and any(skew_large)):
                        continue
                    r[5]+=1
                    a=(b^m)|(large^q)
                    c=(m|(large^q)) if mode else ((b^m)|q)
                    words=[[0 if e>>i&1 else 1 if f>>i&1 else 2 for i in range(p)] for f in (a,c)]
                    for s in range(1,p):
                        t=Counter((x[(i+s)%p]-x[i])%3 for x in words for i in range(p))
                        need([t[i] for i in range(3)]==[2*h-2,2*h,2*h],"lag test")
                    r[6]+=1
                    hits.add((mode,e,a,c))
                r[2]+=bool(count)
    return [total,weighted,*rows[0],*rows[1]],hits


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def encode(x):
    return json.dumps(x,separators=(",",":"),sort_keys=True)+"\n"


def store(path,text):
    if path.exists():
        need(path.read_text()==text,"checkpoint differs")
        return
    f=path.with_suffix(".pending")
    f.write_text(text)
    f.replace(path)


def execute(exe,p,keys,work=None):
    out=subprocess.run([exe,str(p),*map(str,keys)],text=True,stdout=subprocess.PIPE,close_fds=False)
    if p>=53 and "pair " in out.stdout:
        store(work/"witness.txt",out.stdout)
        raise ArithmeticError("physical witness")
    out.check_returncode()
    return out.stdout


def controls(exe):
    for p,keys in [(11,[b for b,_,_ in plans(11)]),(29,CONTROL)]:
        total=Counter()
        for b in keys:
            counts,hits=direct(b,p)
            got=set()
            lines=execute(exe,p,[b]).splitlines()
            for line in lines[:-1]:
                key,*args=line.split()
                need(key=="pair","witness format")
                got.add(tuple(map(int,args)))
            key,*args=lines[-1].split()
            need(key=="done" and list(map(int,args))==[p,b,dimension(p,b),*counts]
                 and got==hits and len(got)==len(lines)-1,"direct control")
            total.update(dict(enumerate(counts)))
        print("controls",p,len(keys),[total[j] for j in range(16)],flush=True)


def render(p,b,row):
    return "done "+" ".join(map(str,[p,b,*row]))+"\n"


def parse(p,b,line):
    key,*v=line.split()
    period,support,d,n,w,*c=map(int,v)
    need(key=="done" and (period,support)==(p,b) and d==dimension(p,b)
         and n==1<<d and 0<=w<=n and len(c)==14,"support space")
    for j in (0,7):
        a,t,r,q,u,v,h=c[j:j+7]
        need(10*w>=a>=t>=r>=0 and q>=r and q>=u>=v==h==0,"counters or pair")
        need((j==0 or a==t) and bool(r)==bool(q),"system control")
    row=[d,n,w,*c]
    need(line==render(p,b,row),"record format")
    return row


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=(53,59))
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--controls",action="store_true")
    ap.add_argument("--write",type=Path)
    ap.add_argument("--compare",type=Path)
    a=ap.parse_args()
    p,work=a.period,a.work
    exe=a.binary.resolve() if a.binary else None
    need((not exe or work) and (not a.controls or exe) and (work or a.compare),"options")
    pins={f:digest(HERE/f) for f in ("common-color-five.cpp","common-color-five.py")}
    saved=json.loads(a.compare.read_bytes()) if a.compare else None
    if work:
        work.mkdir(exist_ok=True,parents=True)
        guard=(work/"queue.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        plan=work/"plan.json"
        need(not (work/"witness.txt").exists(),"pending witness")
        if exe:
            store(plan,encode(dict(binary=digest(exe),sources=pins)))
        need(json.loads(plan.read_bytes())["sources"]==pins,"source pins")
    if a.controls:
        controls(exe)
    records=plans(p)
    keep=[(b,n) for b,n,r in records if not r]
    omit=[(b,n) for b,n,r in records if r]
    need(all(n==p*(p-1) for _,n in keep),"free supports")
    print("classes",p,len(records),len(omit),len(keep),flush=True)
    rows=[]
    stream=sha256()
    for start in range(0,len(keep),12):
        keys=[b for b,_ in keep[start:start+12]]
        if work:
            need(not (work/"witness.txt").exists(),"pending witness")
            path=work/f"{p}-{start:04d}.txt"
            if path.exists():
                raw=path.read_text()
            else:
                need(exe,"missing batch")
                raw=execute(exe,p,keys,work)
        else:
            raw="".join(render(p,t[0],t[1:]) for t in saved["rows"][start:start+12])
        lines=raw.splitlines(keepends=True)
        need(len(lines)==len(keys),"batch coverage")
        for b,line in zip(keys,lines):
            rows.append([b,*parse(p,b,line)])
        stream.update(raw.encode())
        if work and not path.exists():
            store(path,raw)
        if start%120==0:
            print("progress",p,len(rows),len(keep),flush=True)
    totals=[sum(v) for v in zip(*(r[2:] for r in rows))]
    result=dict(period=p,sources=pins,reflections=[list(t) for t in omit],rows=rows,
                totals=totals,sha256=stream.hexdigest())
    if a.compare:
        need(result==saved,"receipt mismatch")
    if a.write:
        text=json.dumps(result,sort_keys=True,indent=2)
        for row in result["rows"]:
            multiline=json.dumps(row,indent=2).replace("\n","\n    ")
            text=text.replace(multiline,json.dumps(row))
        need(json.loads(text)==result,"serialization")
        store(a.write,text+"\n")
    print("complete",p,len(rows),totals,flush=True)


if __name__=="__main__":
    main()
