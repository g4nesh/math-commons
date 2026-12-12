"""Check rank-two reflected differences by two joins and independent binary reductions."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
INV = runpy.run_path(str(HERE/"mirror-distance-inventory.py"))
SHORT, Ring, need = INV["SHORT"], INV["Ring"], INV["need"]
store, dump, digest = SHORT["store"], SHORT["dump"], SHORT["digest"]
subsets, bits = SHORT["M"]["subsets"], SHORT["M"]["bits"]
FILENAME = "mirror-distance-inventory.json"


def sources():
    names = ["mirror-distance.cpp","mirror-distance.py",FILENAME]
    return {name:digest(HERE/name) for name in names}


def sizes(x,k):
    for c in combinations(bits(x),k):
        yield sum(1<<i for i in c)


def independent(r,x,y):
    # Use high pivots, keeping the syndromes in the quotient by K on the common sites.
    rest = r.all^(x|y)
    basis = {}
    def residue(v):
        for i in sorted(basis,reverse=True):
            if v>>i&1:
                v ^= basis[i]
        return v
    for i in bits(rest):
        v = residue(r.k[i])
        if v:
            basis[v.bit_length()-1] = v
    dim = rest.bit_count()-len(basis)
    need(dim==r.dim(rest),"dimension")
    def valid(mask):
        return residue(mask^r.star(r.image(mask)))
    targets = [residue(z) for z in (x,y)]
    # On x and y the two masks partition their intersection. Their other
    # positions can be assigned independently once that partition is fixed.
    def dist(z,other,target):
        counter = Counter()
        for a in sizes(z,z.bit_count()//2):
            counter[a&other,valid(a)==target] += 1
        return counter
    a,b = dist(x,y,targets[0]),dist(y,x,targets[1])
    both = x&y
    balanced = soluble = 0
    for v in subsets(both):
        w = v^both
        balanced += (a[v,False]+a[v,True])*(b[w,False]+b[w,True])
        soluble += a[v,True]*b[w,True]
    return dim,[1<<(x|y).bit_count(),balanced,soluble,soluble<<dim]


def literal(r,x,y,f,g):
    """Read the two original words as digits and compare every directed lag."""
    t,u = r.image(f),r.image(g)
    need(0<=f<=r.all and 0<=g<=r.all and not (f&g or t&u),"overlap")
    need((f^r.star(t),g^r.star(u))==(x,y),"differences")
    def digits(a,b):
        out = [0 if a>>i&1 else 1 if b>>i&1 else 2 for i in range(r.p)]
        need(sorted(Counter(out).values())==[r.h-1,r.h,r.h],"sizes")
        return out
    pair = digits(f,g),digits(t,u)
    need(Counter(pair[0])==Counter(pair[1]),"corresponding sizes")
    physical = True
    for j in range(1,r.p):
        cnt = [0,0,0]
        for word in pair:
            for i,c in enumerate(word):
                cnt[(word[(i+j)%r.p]-c)%3] += 1
        if cnt[1]!=cnt[2]:
            return False,False
        physical &= cnt==[2*r.h-2,2*r.h,2*r.h]
    return True,physical


def run(binary,r,mode,planes):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(mode)],text=True,
             input="".join(f"{x} {y}\n" for x,y in planes),close_fds=False)


def parse(r,raw,planes):
    done,skew,physical = {},defaultdict(set),defaultdict(set)
    for line in raw.splitlines():
        label,*fields = line.split()
        x,y,*items = map(int,fields)
        key = (x,y)
        need(key in planes and key not in done,"unknown or duplicate plane")
        if label=="done":
            dim,*stats = items
            need(len(stats)==9 and all(n>=0 for n in stats),"bad counters")
            need(max(stats[4:6])<=stats[3] and stats[6]>=stats[7]>=stats[8],"counter order")
            need([len(skew[key]),len(physical[key])]==stats[-2:],"survivor count")
            need(physical[key]<=skew[key],"unexpected pair")
            if r.p<=11:
                need(stats[6]==stats[7],"small lag check")
            done[key] = dim,stats,sorted(skew[key]),sorted(physical[key])
        else:
            need(label in ("skew","pair") and len(items)==2,"format")
            accepted = skew if label=="skew" else physical
            need(tuple(items) not in accepted[key],"duplicate word")
            accepted[key].add(tuple(items))
    need(list(done)==planes,"incomplete output")
    return done


def verified(r,x,y,one,two):
    dim,stats,skew,physical = one
    d2,other,s2,p2 = two
    need((dim,stats[:4])==independent(r,x,y),"different binary counts")
    need((dim,stats[:6],skew,physical)==(d2,other[:6],s2,p2),"joins disagree")
    for f,g in skew:
        need(literal(r,x,y,f,g)==(True,(f,g) in physical),"literal lag check")
    return [dim,*stats[:7],other[6],*stats[7:]]


def small(binary):
    for p in (5,11):
        units = tested = exact = pairs = 0
        for u in range(1,1<<p):
            if u.bit_count()%2==0 or any((u & (((u<<j)|(u>>(p-j)))&((1<<p)-1))).bit_count()%2
                                         for j in range(1,p)):
                continue
            r = Ring(p,u)
            words = INV["lists"](r)
            need(set(words)=={x for x in range(1,r.all) if x.bit_count()%2==0 and r.fixed(x)},
                 "small even code")
            planes = [(x,y) for d,x,y,z in INV["planes"](r,words)]
            runs = [parse(r,run(binary,r,m,planes),planes) for m in (0,1)]
            # All balanced words, with no projection, elimination or skew join.
            expected = {key:[] for key in planes}
            image = [r.image(i) for i in range(r.all+1)]
            diff = [i^r.star(t) for i,t in enumerate(image)]
            for a,b in ((r.h-1,r.h),(r.h,r.h-1),(r.h,r.h)):
                for f in sizes(r.all,a):
                    t = image[f]
                    if t.bit_count()!=a:
                        continue
                    for g in sizes(r.all^f,b):
                        v = image[g]
                        if t&v or v.bit_count()!=b:
                            continue
                        x,y = diff[f],diff[g]
                        if not x or not y or x==y:
                            continue
                        order = sorted((x,y,x^y),key=lambda z:(z.bit_count(),z))
                        need(tuple(order[:2]) in expected,"missing plane")
                        if order[:2]!=[x,y]:
                            continue
                        ok,hit = literal(r,x,y,f,g)
                        if ok:
                            expected[x,y].append((f,g,hit))
            for key in planes:
                left,right = [result[key] for result in runs]
                verified(r,*key,left,right)
                need(left[2]==sorted((f,g) for f,g,_ in expected[key]) and
                     left[3]==sorted((f,g) for f,g,hit in expected[key] if hit),"small word mismatch")
                exact += len(left[2])
                pairs += len(left[3])
            units += 1
            tested += len(planes)
        need(units=={5:5,11:33}[p],"control operators")
        print("literal",p,units,tested,exact,pairs,flush=True)


def group(root,p,row,distance,binary):
    u = row["support"]
    r = Ring(p,u)
    stream = sha256()
    counts = [0]*10
    dims = Counter()
    finals = []
    keys = [(x,y) for d,x,y,z in row["planes"] if d==distance]
    for i,key in enumerate(keys):
        need(not (root/"witness.txt").exists(),"pending witness")
        records = []
        for mode in (0,1):
            file = root/f"{p}-{distance}-{u}-{i:04d}-{mode}.txt"
            if file.exists():
                raw = file.read_text()
            else:
                need(binary,"missing checkpoint")
                try:
                    raw = run(binary,r,mode,[key])
                except subprocess.CalledProcessError as e:
                    if "pair " in e.stdout:
                        store(root/"witness.txt",f"{p} {u} {mode}\n"+e.stdout)
                    raise
            need("pair " not in raw,"positive result requires review")
            records.append(parse(r,raw,[key])[key])
            if not file.exists():
                store(file,raw)
            stream.update(raw.encode())
        dim,*values = verified(r,*key,*records)
        dims[str(dim)] += 1
        counts = [a+b for a,b in zip(counts,values,strict=True)]
        finals.extend([*key,f,g] for f,g in records[0][2])
        if binary and i%32==0:
            print("progress",p,u,distance,i+1,len(keys),counts,flush=True)
    need(len(list(root.glob(f"{p}-{distance}-{u}-*.txt")))==2*len(keys),"extra outputs")
    print("verified",p,u,distance,len(keys),counts,flush=True)
    return dict(support=u,planes=len(keys),dimensions=dict(dims),counts=counts,
                survivors=finals,raw_sha256=stream.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("distance",type=int,choices=(12,14))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    need(not args.controls or args.binary,"controls require an executable")
    root,p,d = args.work,args.period,args.distance
    root.mkdir(exist_ok=True,parents=True)
    binary = args.binary.resolve() if args.binary else None
    inv = json.loads((HERE/FILENAME).read_bytes())
    need(inv["schema"]==1 and all(digest(HERE/name)==sha for name,sha in inv["sources"].items()),
         "inventory source")
    need([row["support"] for row in inv[str(p)]]==SHORT["masks"](p),"support list")
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        manifest = root/"manifest.json"
        config = dict(schema=1,sources=sources())
        if binary:
            store(manifest,dump(dict(config=config,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==config,"manifest")
        if args.controls:
            small(binary)
        rows = [group(root,p,row,d,binary) for row in inv[str(p)]]
        data = dict(config=config,period=p,distance=d,rows=rows)
        print("total",p,d,sum(r["planes"] for r in rows),
              [sum(col) for col in zip(*(r["counts"] for r in rows))],flush=True)
        if args.write:
            store(args.write,dump(data))
        else:
            need(args.compare.read_text()==dump(data),"different results")


if __name__=="__main__":
    main()
