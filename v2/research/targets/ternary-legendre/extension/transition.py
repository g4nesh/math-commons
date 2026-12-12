"""Check directed transitions between two colors in a single row."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json
import subprocess

HERE=Path(__file__).resolve().parent
Q=1<<22


def need(flag,message):
    if not flag:
        raise ValueError(message)


def pi_bound():
    def atan(d):
        terms=[Fraction((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(18)]
        return sum(terms),sum(terms[:-1])
    a,b=atan(5)
    u,v=atan(239)
    lo=Fraction(314159265358979323846,10**20)
    need(lo<16*a-4*v<16*b-4*u<lo+Fraction(1,10**20),"Machin bounds")
    return lo


@cache
def coordinates(p,scale=Q):
    pi=pi_bound()
    # On [-pi,pi], degree 32 suffices for both coordinates.
    error=Fraction(1,10**20)+Fraction(4**33,factorial(33))
    need(scale*error<Fraction(1,2),"precision")
    def at(j):
        x=pi*((j+3*p)%(6*p)-3*p)/(3*p)
        a,b=x.numerator,x.denominator
        # Exact numerators with common denominator b^32 * 32!.
        den=b**32*factorial(32)
        acc=[0,0]
        for k in range(33):
            acc[k%2]+=(-1)**(k//2)*a**k*(den//(b**k*factorial(k)))
        return tuple((2*t*scale+den)//(2*den) for t in acc)
    return [at(6*i)+at(6*i+p) for i in range(p)]


def parameters(p):
    return "".join(" ".join(map(str,row))+"\n" for row in coordinates(p)).encode()


def jobs(p):
    h=(p+1)//3
    cut=(p-h)//2
    count=marked=0
    for a in range(h):
        left=comb(cut,a)
        right=comb(p-h-cut,h-1-a)
        # Subsets without the first position appear first.
        initial=comb(cut-1,a)
        step=max(1,2_000_000_000//right)
        for start in range(0,left,step):
            end=min(left,start+step)
            size=(end-start)*right
            zero=max(0,end-max(start,initial))*right
            count+=size
            marked+=zero
            yield [p,a,start,end,left,right,size,zero]
    need(count==comb(p-h,h-1) and marked==comb(p-h-1,h-2),"compressed counts")

def power(p,e,f):
    h=(p+1)//3
    need(len(e) in (h-1,h) and len(f)==h and not e&f,"mask sizes")
    scale=1<<40
    w=coordinates(p,scale)
    upper=0
    for k in range(1,p):
        x,y=(sum(w[i*k%p][t] for i in e)+sum(w[i*k%p][t+2] for i in f)
             for t in (0,1))
        if sum(max(0,abs(v)-2*h)**2 for v in (x,y))>2*h*scale**2:
            return False
        upper=max(upper,sum((abs(v)+2*h)**2 for v in (x,y)))
    need(upper<=2*h*scale**2,"unresolved boundary")
    return True


def read(job,raw):
    p,a,start,end,left,right,total,marked=job
    h=(p+1)//3
    lines=raw.decode("ascii").splitlines()
    title,*values=lines[-1].split()
    counts=list(map(int,values))
    need(title=="complete" and len(counts)==11 and counts[:8]==job,"block")
    broad,inc,sub=counts[8:]
    need(0<=inc<=broad<=total and 0<=sub<=h*broad,"count order")
    found=[0,0]
    passing=[]
    seen=set()
    for line in lines[:-1]:
        label,*v=line.split()
        mask,flag,extra=map(int,v)
        need(label=="pass" and 0<mask<(1<<(p-2)) and not mask&(mask<<1)
             and mask.bit_count()==h-1 and mask not in seen,"base mask")
        need(flag in (0,1) and 0<=extra<1<<(p-1) and not extra&(1|mask|(mask<<1)),
             "extension sites")
        seen.add(mask)
        e={i for i in range(p) if mask>>i&1}
        indices=[j-i for i,j in enumerate(sorted(e))]
        need(sum(t<(p-h)//2 for t in indices)==a,"compressed size")
        f={i+1 for i in e}
        found[0]+=flag
        found[1]+=extra.bit_count()
        if flag and power(p,e,f|{p-1}):
            passing.append([mask,0])
        for j in range(1,p-1):
            if (extra>>j)&1 and power(p,e|{p-1},f|{j}):
                passing.append([mask,j])
    need(found==[inc,sub],"filter counts")
    return dict(job=job,broad=broad,inc=inc,sub=sub,passing=sorted(passing),
                sha256=sha256(raw).hexdigest())


def direct(p):
    # Use ordinary positions with no split or compressed coordinates.
    h=(p+1)//3
    expected=[]
    inc=sub=0
    for subset in combinations(range(p-2),h-1):
        e=set(subset)
        f={i+1 for i in e}
        if e&f:
            continue
        mask=sum(1<<i for i in e)
        inc+=1
        if power(p,e,f|{p-1}):
            expected.append([mask,0])
        for j in range(1,p-1):
            if j in e or j in f:
                continue
            sub+=1
            if power(p,e|{p-1},f|{j}):
                expected.append([mask,j])
    return inc,sub,sorted(expected)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path,raw):
    if path.exists():
        need(path.read_bytes()==raw,"content mismatch")
    else:
        tmp=path.with_suffix(".pending")
        tmp.write_bytes(raw)
        tmp.replace(path)


def dump(data):
    return (json.dumps(data,sort_keys=True,indent=2)+"\n").encode()


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(5,11,17,53,59))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--compare",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    p=args.period
    h=(p+1)//3
    plan=list(jobs(p))
    params=parameters(p)
    sources={f:digest(HERE/f) for f in ("transition.cpp","transition.py")}
    meta=dict(period=p,sources=sources,parameters=sha256(params).hexdigest())
    need(args.compare or (args.work and args.binary),"specify a receipt or a full run")
    if args.binary:
        need(args.work,"specify a checkpoint directory")
        folder=args.work/str(p)
        folder.mkdir(exist_ok=True,parents=True)
        save(folder/"plan.json",dump(dict(meta,binary=digest(args.binary))))
    receipt=json.loads(args.compare.read_bytes()) if args.compare else None
    blocks=[]
    for i,job in enumerate(plan):
        if args.binary:
            path=folder/f"{i:03d}.txt"
            if not path.exists():
                raw=subprocess.check_output([args.binary.resolve(),*map(str,job[:4])],input=params)
                read(job,raw)
                save(path,raw)
            rec=read(job,path.read_bytes())
            print("verified",p,i+1,len(plan),job[6],rec["broad"],rec["inc"],rec["sub"],
                  len(rec["passing"]),flush=True)
        else:
            rec=receipt["blocks"][i]
            need(job==rec["job"] and 0<=rec["inc"]<=rec["broad"]<=job[6] and
                 0<=rec["sub"]<=h*rec["broad"] and len(rec["sha256"])==64
                 and int(rec["sha256"],16)>=0,"receipt")
            need(not rec["passing"] or p<53,"power survivors need a full replay")
        blocks.append(rec)
    inc=sum(j[6] for j in plan)
    sub=inc*(h-1)+sum(j[7] for j in plan)
    passing=sorted(row for b in blocks for row in b["passing"])
    if p<53:
        need((inc,sub,passing)==direct(p),"direct small check")
    through_inc=sum(v==0 for _,v in passing)
    counts=[inc,sub]+[sum(b[key] for b in blocks) for key in ("broad","inc","sub")]
    counts.extend([through_inc,len(passing)-through_inc])
    data=dict(meta,blocks=blocks,counts=counts)
    if args.compare:
        need(data==receipt,"mismatched results")
    if args.output:
        save(args.output,dump(data))
    print("checked",p,counts,flush=True)


if __name__=="__main__":
    main()
