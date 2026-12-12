"""Check a scan for a one-site replacement between the two majority masks."""
from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
import json
import runpy
import subprocess

HERE=Path(__file__).resolve().parent
TRIG=runpy.run_path(str(HERE/"conjugate.py"))
Q=1<<20


def require(condition,reason):
    if not condition:
        raise ValueError(reason)


@cache
def coordinates(n,scale=Q):
    # C and S are 2 cos and 2 sqrt(3) sin, within 1/(2*A).
    A=TRIG["SCALE"]
    cs,ss=TRIG["weights"](n)
    a=isqrt(3*A*A)
    def nearest(x,d):
        return (2*x*scale+d)//(2*d)
    require(16*scale<A,"precision")
    return [(nearest(c,2*A),nearest(s,2*a),
             nearest(c-s,4*A),nearest(3*c+s,4*a)) for c,s in zip(cs,ss)]


def inputs(n):
    return "".join(" ".join(map(str,row))+"\n" for row in coordinates(n)).encode()


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def groups(n):
    h=(n+1)//3
    l=(n-2)//2
    r=n-2-l
    count=0
    for a in range(h):
        for d in (0,1):
            b=h-1-a
            x=choose(l-a,a-d)
            y=choose(r-d-b+1,b)
            if not x*y:
                continue
            count+=x*y
            yield a,d,x,y
    require(count==comb(n-h,h-1),"half counts")


def jobs(n):
    # Blocks are intervals in the lexicographically ordered left list.
    h=(n+1)//3
    l=(n-2)//2
    rows=choices=0
    for a,d,x,y in groups(n):
        first=choose(l-a-1,a-d-1)
        if l==1 and d:
            first=1
        step=max(1,500_000_000//y)
        for i in range(0,x,step):
            j=min(i+step,x)
            length=(j-i)*y
            sites=(h-1)*length+max(0,min(j,first)-i)*y
            rows+=length
            choices+=sites
            yield (n,a,d,i,j,x,y,length,sites)
    require(rows==comb(n-h,h-1) and
            choices==(h-1)*rows+comb(n-h-1,h-2),"job coverage")


def positions(s):
    while s:
        t=s&-s
        yield t.bit_length()-1
        s-=t


def power(n,e,v,scale=1<<38):
    h=(n+1)//3
    f=((e<<1)&((1<<n)-1))|(1<<v)
    require(0<v<n and 0<e<1<<n and e>>(n-1)==1 and e.bit_count()==h and
            f.bit_count()==h and e&f==0,"invalid row")
    w=coordinates(n,scale)
    limit=2*h*scale**2
    error=2*h
    upper=0
    # Independently sum the two masks without deleting a special term.
    for k in range(1,n):
        x,y=(sum(w[(k*i)%n][s] for i in positions(e))+
             sum(w[(k*i)%n][s+2] for i in positions(f)) for s in (0,1))
        if sum(max(0,abs(t)-error)**2 for t in (x,y))>limit:
            return False
        upper=max(upper,(abs(x)+error)**2+(abs(y)+error)**2)
    require(upper<=limit,"undecided rounded power")
    return True


def parse(job,raw):
    n,a,d,begin,end,*_=job
    lines=raw.decode("ascii").splitlines()
    fields=lines[-1].split()
    require(fields[0]=="complete" and len(fields)==12,"incomplete block")
    counts=list(map(int,fields[1:]))
    require(tuple(counts[:9])==job,"block dimensions")
    boxes,refined=counts[9:]
    require(0<=refined<=boxes<=job[-1],"filter counts")
    l=(n-2)//2
    passed=[]
    seen=set()
    total=0
    for line in lines[:-1]:
        key,e,v=line.split()
        e,v=int(e),int(v)
        left=e&((1<<l)-1)
        require(key=="row" and e not in seen and left.bit_count()==a and
                left>>(l-1)==d and 0<v<1<<n,"row record")
        seen.add(e)
        for site in positions(v):
            total+=1
            if power(n,e,site):
                passed.append([e,site])
    require(total==refined,"refinement count")
    return dict(job=list(job),boxes=boxes,refined=refined,passed=sorted(passed),
                sha256=sha256(raw).hexdigest())


def controls(n,records):
    h=(n+1)//3
    expected=[]
    choices=0
    for subset in combinations(range(n-1),h-1):
        e=(1<<(n-1))|sum(1<<i for i in subset)
        for v in range(1,n):
            f={(i+1)%n for i in positions(e)}-{0}
            f.add(v)
            if len(f)==h and not f.intersection(positions(e)):
                choices+=1
                if power(n,e,v):
                    expected.append([e,v])
    actual=sorted(row for r in records for row in r["passed"])
    require(sorted(expected)==actual and choices==sum(r["job"][-1] for r in records),
            "small-period control")
    return choices,len(actual)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def encode(data):
    return json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"


def save(path,content):
    if path.exists():
        require(path.read_bytes()==content,"changed checkpoint")
    else:
        tmp=path.with_suffix(".pending")
        tmp.write_bytes(content)
        tmp.replace(path)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(5,11,17,53,59))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--compare",type=Path)
    args=parser.parse_args()
    n=args.period
    plan=list(jobs(n))
    sources={f:digest(HERE/f) for f in ("majority-one.cpp","majority-one.py","conjugate.py")}
    header=dict(period=n,sources=sources,coordinate_sha256=sha256(inputs(n)).hexdigest())
    require(args.binary or args.compare,"specify executable or comparison")
    if args.binary:
        require(args.work,"worker needs checkpoint directory")
        work=args.work/str(n)
        work.mkdir(parents=True,exist_ok=True)
        save(work/"plan.json",encode(dict(header,binary=digest(args.binary))).encode())
    data=json.loads(args.compare.read_bytes()) if args.compare else None
    records=[]
    for index,job in enumerate(plan):
        if args.binary:
            path=work/f"{index:04d}.txt"
            if not path.exists():
                raw=subprocess.check_output([args.binary.resolve(),*map(str,job[:5])],
                                            input=inputs(n))
                parse(job,raw)
                save(path,raw)
            record=parse(job,path.read_bytes())
            print("checked",n,index+1,len(plan),job[1:5],job[-2:],
                  record["boxes"],record["refined"],len(record["passed"]),flush=True)
        else:
            record=data["blocks"][index]
            lines=record["sha256"]
            require(tuple(record["job"])==job and len(lines)==64 and int(lines,16)>=0
                    and 0<=len(record["passed"])<=record["refined"]<=record["boxes"]<=job[-1],
                    "receipt block")
            for e,v in record["passed"]:
                require(power(n,e,v),"failed power check")
        records.append(record)
    if n<53:
        print("control",n,*controls(n,records),flush=True)
    totals=[sum(j[t] for j in plan) for t in (-2,-1)]
    totals.extend(sum(r[k] for r in records) for k in ("boxes","refined"))
    survivors=sorted(row for r in records for row in r["passed"])
    require(len(set(map(tuple,survivors)))==len(survivors),"duplicate row")
    totals.append(len(survivors))
    receipt=dict(header,blocks=records,totals=totals)
    if data is not None:
        require(receipt==data,"receipt mismatch")
    if args.output:
        save(args.output,(json.dumps(receipt,sort_keys=True,indent=2)+"\n").encode())
    print("complete",n,totals,flush=True)


if __name__=="__main__":
    main()
