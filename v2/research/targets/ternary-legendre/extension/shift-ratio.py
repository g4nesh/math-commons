"""Phase-shift alignments of conjugate words in a primitive factor at 53 and 59."""
from pathlib import Path
from functools import cache, lru_cache
from math import comb, gcd, prod, isqrt
import runpy
import json
import argparse
import subprocess

HERE=Path(__file__).resolve().parent
lib=runpy.run_path(str(HERE/"even-windings53.py"))
spec=runpy.run_path(str(HERE/"one-split-spectrum.py"))
SCALE=1<<36


def configure(period,graphs=None,weight=None):
    global P,W,J,RHO,GRAPHS,CUTS,TRACE_ONE
    P=period
    W=P//3
    TRACE_ONE=(period==53 or weight is not None)
    J=(1<<P)-1
    if P==53:
        RHO=3697175711994157
        GRAPHS=(6887180205622392,1183040520326390,8981981161183744,
                3350153753536010,2526864980240442)
        CUTS=((16,22),(17,22))
    else:
        RHO=420134283961986372
        GRAPHS=(539929810981275630,385659912259913130,128469691799003448)
        CUTS=((18,24),(17,24))
    if graphs is not None:
        if weight is not None:
            need(P==59 and weight in (19,20))
            W=weight
        else:
            need(P==53)
        GRAPHS=tuple(graphs)
    roots.cache_clear()
    complement_norm.cache_clear()
    plan.cache_clear()


def need(x):
    if not x:
        raise ArithmeticError("shift-ratio validation")


@cache
def roots():
    if P==53:
        return lib["root_table"](36)
    # Round each coordinate using rational Taylor intervals.
    lo,hi=lib["pi_interval"](56)
    table=[]
    for j in range(89):
        theta=j*(lo+hi)/177
        eps=j*(hi-lo)/177
        values=[]
        for s in (False,True):
            a,b=lib["taylor"](theta,s,56)
            x=round((a-eps)*SCALE)
            need(round((b+eps)*SCALE)==x)
            values.append(x)
        table.append(tuple(values))
    return table+[(x,-y) for x,y in table[:0:-1]]


def grid():
    return "".join(f"{x} {y}\n" for x,y in roots()).encode()

def ratios():
    factors=(5,157,1613,2731,8191) if P==53 else (233,1103,2089,3033169)
    need(3*P*prod(factors)==(1<<(P-1))-1)
    need(all(all(q%j for j in range(2,isqrt(q)+1)) for q in factors))
    need(len({pow(2,j,P) for j in range(P-1)})==P-1)
    k=runpy.run_path(str(HERE/"color-ratio-multipliers.py"))["Field"](P)
    rho=k.mul(RHO,1)
    need(k.mul(rho,rho)==rho^1 and k.star(rho)==(rho if P==53 else rho^1))
    gen=k.power(11,((1<<52)-1)//5) if P==53 else rho
    need(gen!=1 and k.power(gen,len(GRAPHS))==1)
    for mode,graph in enumerate(GRAPHS):
        t=k.mul(2,k.power(gen,mode))
        z=rho^k.div(1,1^t)
        need(k.star(z)==(z^int(P==53)) and z==k.mul(1,graph))
        need(k.norm(t)==1 and graph.bit_count()%2==graph%2==0)


def peak(mode,A,B):
    need(0<A<J and 0<B<J and not A&B and A.bit_count()==W and B.bit_count()==P//3+1)
    expected=0
    for j in range(P):
        if (A>>j)&1:
            g=GRAPHS[mode]
            expected^=((g<<j)&J)^(g>>(P-j))
        need(j==(P-1) or P*(A&((1<<(j+1))-1)).bit_count()>W*(j+1))
    need(B==expected)
    word=tuple(0 if A>>j&1 else 1 if B>>j&1 else 2 for j in range(P))
    pos=spec["directed"](P,word)
    if not TRACE_ONE:
        need(all(m%2==1 and (f-g)%6==0 for m,f,g in pos))
    else:
        for s,(m,f,g) in enumerate(pos,1):
            rot=((A<<s)&J)^(A>>(P-s))
            need((f-g)%3==0 and ((A&rot).bit_count()+W+1)%2==m%2)
    scale=spec["SCALE"]
    table=spec["physical_grid"](P)
    vals=[P*scale+sum(q*table[(3*k*s+P*d)%(3*P)]
          for s,row in enumerate(pos,1) for d,q in enumerate(row)) for k in range(1,P)]
    peak=max(vals)
    lo=(peak-(P*(P-1)//2))*10**7//scale
    hi=(peak+(P*(P-1)//2))*10**7//scale+1
    k=vals.index(peak)+1
    if hi<2*(P+1)*10**7:
        for j,val in enumerate(vals,1):
            if j!=k and peak-val<=P*(P-1):
                need(j==P-k and all(f==g for _,f,g in pos))
    return [lo,hi,k,A,B]

def paths(n,start=0,sign=1):
    slope=sign*P
    step=sign*W
    ways=[1]+[0]*n
    for i in range(1,n+1):
        ways=[(ways[j]+(ways[j-1] if j else 0)) if start+slope*j>step*i else 0
              for j in range(n+1)]
    return ways


@lru_cache(None)
def plan(h,r):
    prefix=paths(h)
    tail=paths(r,0,-1)
    data={}
    for m,num in enumerate(prefix):
        if not num:
            continue
        left=paths(P-h-r,P*m-W*h)
        per=sum(t*left[W-m-k] for k,t in enumerate(tail) if 0<=W-m-k<len(left))
        if per:
            data[m]=(num,per)
    need(sum(n*x for n,x in data.values())==comb(P,W)//P)
    return data


def parse(raw,mode,h,r,m):
    lines=raw.splitlines()
    reject=list(map(int,lines[-2].split()[1:]))
    info=list(map(int,lines[-1].split()[1:]))
    need(lines[-2].startswith(b"R ") and lines[-1].startswith(b"S "))
    n,per=plan(h,r)[m]
    need(info[:7]==[mode,h,r,m,0,n,n])
    visits,projected,disjoint,balanced,checksum,hits=info[7:]
    need(n*per==visits>=projected>=disjoint>=balanced>=hits)
    need(len(reject)==P and reject[0]==0 and min(reject)>=0)
    need(sum(reject)+hits==balanced and 0<=checksum<1<<64)
    rows=[]
    for line in lines[:-2]:
        marker,a,b=line.split()
        need(marker==b"H")
        A,B=int(a),int(b)
        need((A&((1<<h)-1)).bit_count()==m)
        rows.append((A,B))
    need(hits==len(set(rows))==len(rows))
    return info,reject,sorted(rows)


def run(binary,mode,h,r,m,fds=()):
    n,_=plan(h,r)[m]
    return subprocess.check_output([str(binary.resolve()),*map(str,[mode,h,r,m,0,n])],
                                   input=grid(),pass_fds=fds)

def controls(binary):
    from itertools import combinations
    ratios()
    for h,r in CUTS:
        for mode in range(len(GRAPHS)):
            for m in range(W-2,h+1):
                if m not in plan(h,r):
                    continue
                info,_,_=parse(run(binary,mode,h,r,m),mode,h,r,m)
                count=0
                for head in combinations(range(h),m):
                    for rest in combinations(range(h,P),W-m):
                        sites=head+rest
                        # Check the equivalent prefix condition at each successive one.
                        if any(P*i<=W*j for i,j in enumerate(sites) if i or j):
                            continue
                        count+=1
                need(count==info[7])
    h,r=CUTS[0]
    row=(35884276388681,257573814457843732) if P==59 else (75867137844501,8453849630118560)
    info,_,retained=parse(run(binary,0,h,r,6),0,h,r,6)
    need(row in retained and peak(0,*row)[1]<(2*(P+1)+12)*10**7)
    print("direct counts and positive control",info,flush=True)


@cache
def complement_norm(a,b):
    # Exact product of the conjugates of (2(P+1)-power)/3.
    lib=runpy.run_path(str(HERE/"power-conjugates.py"))
    profile=lib["profile"](P,a,b)
    coeff=lib["polynomial"](profile)
    n,r=divmod(sum(x*(2*(P+1))**i for i,x in enumerate(coeff)),3**(P-1))
    need(r==0 and n>0)
    return n,all(f==g for _,f,g in profile)


def check_prime(q,cert):
    need(isinstance(q,int) and q>=2)
    if q<1000:
        need(all(q%j for j in range(2,isqrt(q)+1)))
        return
    g,factors=cert[str(q)]
    need(all(2<=p<q and e>=1 for p,e in factors))
    need(prod(p**e for p,e in factors)==q-1)
    need(pow(g,q-1,q)==1)
    for p,e in factors:
        check_prime(p,cert)
        need(pow(g,(q-1)//p,q)!=1)


def eisen(data):
    n=data["n"]
    need(P==59)
    factors=data["factors"]
    need(all(q>1 and e>=1 for q,e,x,y in factors))
    need(n==prod(q**e for q,e,x,y in factors))
    def mul(z,w):
        x,y=z
        u,v=w
        return ((x*u-y*v)%59,(x*v+y*u-y*v)%59)
    states={(1,0),(0,1),(58,58),(58,0),(0,58),(1,1)}
    for q,e,x,y in factors:
        check_prime(q,data["cert"])
        need(q%3==1 and q==x*x-x*y+y*y)
        for _ in range(e):
            states={mul(u,v) for u in states for v in ((x,y),(x-y,-y))}
    want=(1,0)
    for _ in range(58):
        want=mul(want,(40,20))
    need(want==(0,58) and want not in states)
    return len(states)


def quadratic(data):
    need(P==53)
    shortest=runpy.run_path(str(HERE/"quadratic-norm.py"))["shortest"]
    n=1
    roots=[0]
    for q,t in data["quadratic"]:
        check_prime(q,data["cert"])
        need(q%159==1 and gcd(q,n)==1 and (t*t+159)%q==0)
        roots=[r+n*((u-r)*pow(n,-1,q)%q) for r in roots for u in (t,-t)]
        n*=q
    need(n==data["n"] and len(set(roots))==len(roots))
    return [shortest(159,n,r) for r in roots]


def joint53(a,b,data):
    # Keep the same prime choice for the two imaginary quadratic norms.
    need(P==53)
    shortest=runpy.run_path(str(HERE/"quadratic-norm.py"))["shortest"]
    digits=[0 if a>>i&1 else 1 if b>>i&1 else -1 for i in range(P)]

    # Product of signed digits at all primitive roots, mod (3, Phi_53).
    v=[1]+[0]*(P-1)
    for k in range(1,P):
        t=[0]*P
        for j,d in enumerate(digits):
            for i,c in enumerate(v):
                t[(i+j*k)%P]+=c*d
        v=[(c-t[-1])%3 for c in t]
    need(not any(v[1:]) and v[0]!=0)

    def prime_root(q,p):
        for i in range(2,q):
            z=pow(i,(q-1)//p,q)
            if z!=1:
                need(pow(z,p,q)==1)
                return z
        raise ArithmeticError("missing root")

    n=1
    states=[(1,0,0)]
    for q,x,y in data["joint"]:
        check_prime(q,data["cert"])
        need(q%159==1 and gcd(n,q)==1 and q==x*x-x*y+y*y)
        w=prime_root(q,3)
        z=prime_root(q,53)
        if (x+y*w)%q:
            x,y=x-y,-y
        need((x+y*w)%q==0)
        f=[pow(w,d,q) for d in digits]
        g=[pow(w,-d,q) for d in digits]
        Z=[pow(z,i,q) for i in range(P)]
        where=[]
        for k in range(1,P):
            r=sum(u*Z[j*k%P] for j,u in enumerate(f))%q
            s=sum(u*Z[-j*k%P] for j,u in enumerate(g))%q
            if (108-r*s)%q==0:
                where.append(k)
        need(len(where)==1)
        k=where[0]
        G=sum((1 if pow(i,26,P)==1 else -1)*Z[k*i%P] for i in range(1,P))%q
        root=(1+2*w)*G%q
        need((root*root+159)%q==0)
        out=[]
        for u,vv,r in states:
            for h,j,t in ((x,y,root),(x-y,-y,-root)):
                out.append(((u*h-vv*j)%159,(u*j+vv*h-vv*j)%159,
                            r+n*((t-r)*pow(n,-1,q)%q)))
        n*=q
        states=out
    need(n==data["n"])
    passes=[0,0,0,0]
    for x,y,r in states:
        residues={(x,y),(-x,-y),(-y,x-y),(y,y-x),(y-x,-x),(x-y,x)}
        valid=[(i,j) for i,j in residues if i%53==0 and j%53==52]
        need(len(valid)<=1)
        at_three=any((i+j)%3==v[0] for i,j in valid)
        principal=shortest(159,n,r)==1
        passes[0]+=bool(valid)
        passes[1]+=at_three
        passes[2]+=principal
        passes[3]+=at_three and principal
    return passes


def exclusion(mode,a,b,certs):
    n,real=complement_norm(a,b)
    if n not in certs:
        raise ArithmeticError(f"review {mode} {a} {b} norm {n}")
    record=certs[n]
    if "divisor" in record:
        d=record["divisor"]
        need(d>1 and n%d==0 and gcd(n//d,d)==gcd(d,3*P)==1 and d%(3*P)!=1)
    elif "joint" in record:
        passes=joint53(a,b,record)
        need(passes[-1]==0 and passes==record["passes"])
    elif "quadratic" in record:
        need(min(quadratic(record))>1)
    elif "inert" in record:
        q=record["inert"]
        need(real and q>1 and q%(3*P)==3*P-1)
        need(all(q%j for j in range(2,isqrt(q)+1)))
        need(n%(q*q)==0 and n%(q*q*q)!=0 and isqrt(n)**2==n)
    else:
        need(eisen(record)==record["residues"])
    return n


def collect(binary,work,ref):
    ratios()
    rows=[]
    summaries=[]
    records=json.loads((HERE/f"shift-ratio{P}-mates.json").read_text())
    certs={x["n"]:x for x in records}
    need(len(certs)==len(records))
    under=[]
    for mode in range(len(GRAPHS)):
        expected=None
        for h,r in CUTS:
            full=checks=hash_sum=total=slots=0
            rejections=[0]*P
            good=[]
            for m in plan(h,r):
                path=work/f"{mode}-{h}-{r}-{m:02}.txt" if work else None
                if binary:
                    raw=run(binary,mode,h,r,m)
                    if path:
                        if path.exists():
                            need(path.read_bytes()==raw)
                        else:
                            tmp=path.with_suffix(".pending")
                            tmp.write_bytes(raw)
                            tmp.replace(path)
                elif path:
                    raw=path.read_bytes()
                else:
                    raw=ref["blocks"][len(rows)].encode("ascii")
                info,discard,hits=parse(raw,mode,h,r,m)
                for a,b in hits:
                    low,high,k,*_=peak(mode,a,b)
                    if low<=2*(P+1)*10**7:
                        need(high<2*(P+1)*10**7)
                        n=exclusion(mode,a,b,certs)
                        if (h,r)==CUTS[0]:
                            under.append([mode,a,b,low,high,k,n])
                    need(high<=(2*(P+1)+12)*10**7)
                    good.append([low,high,k,a,b])
                full+=info[7]
                slots+=info[8]
                checks+=info[9]
                total+=info[10]
                hash_sum=(hash_sum+info[11])%(1<<64)
                rejections=[x+y for x,y in zip(rejections,discard)]
                rows.append(raw.decode("ascii"))
            need(full==comb(P,W)//P and sum(rejections)+len(good)==total)
            common=(checks,total,hash_sum,rejections,sorted(good))
            if expected is None:
                expected=common
            else:
                need(expected==common)
            summaries.append(dict(mode=mode,head=h,tail=r,visits=full,after_projection=slots,
                                  disjoint=checks,balanced=total,retained=len(good),
                                  minimum=min(good) if good else None))
    need({x[-1] for x in under}==set(certs))
    return dict(summary=summaries,blocks=rows,exclusions=sorted(under))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=[53,59])
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--controls",action="store_true")
    ap.add_argument("--write",type=Path)
    ap.add_argument("--compare",type=Path)
    opts=ap.parse_args()
    configure(opts.period)
    if opts.controls:
        need(opts.binary)
        controls(opts.binary)
    if opts.compare or opts.write or opts.work or not opts.controls:
        ref=json.loads(opts.compare.read_text()) if opts.compare else None
        need(opts.binary or opts.work or ref)
        if opts.work:
            opts.work.mkdir(parents=True,exist_ok=True)
        data=collect(opts.binary,opts.work,ref)
        if ref:
            need(ref==data)
        if opts.write:
            opts.write.write_text(json.dumps(data,sort_keys=True,indent=2)+"\n")
        for row in data["summary"]:
            print(row)
