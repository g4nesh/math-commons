"""Five prescribed edits on short progressions. Verify by direct modular joins."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
MOD = runpy.run_path(str(HERE/"four-frontier-mod4.py"))
OLD = MOD["short"]
need = MOD["require"]


def build(dest, fast):
    # Preserve the exact sources in the published four-edit replay.
    name = "four-progressions.cpp"
    src = (HERE/name).read_bytes()
    need(sha256(src).hexdigest()=="6c4e13a5850916270c5c5c18834872b050bed8e02171ac1feba628e9f2de7cba",
         "four-edit solver source")
    text = src.decode().split("// Quadratic norm obstruction")[0]
    for a,b,n in (("array<int,4> sites","array<int,5> sites",1),
                  ("phases.size()!=4","phases.size()!=5",1),
                  ("pattern.size()!=4","pattern.size()!=5",1),
                  ("k<4;k++","k<5;k++",2),("j<4;j++","j<5;j++",1),
                  ("(k==3)","(k==4)",1),("width=sites[3]","width=sites[4]",1)):
        need(text.count(a)==n,"unexpected solver layout")
        text = text.replace(a,b)
    with TemporaryDirectory() as d:
        root = Path(d)
        (root/name).write_text(text)
        target = "four-frontier-mod4.cpp"
        (root/target).write_bytes((HERE/target).read_bytes())
        if fast:
            target = "four-frontier-mod4-fast.cpp"
            (root/target).write_bytes((HERE/target).read_bytes())
        subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",
                        root/target,"-o",dest],check=True)


def keys(p,s):
    points = OLD["positions"](s)
    need(len(points)==5 and points[0]==0 and points[-1]<p and
         tuple(sorted(set(points)))==points,"five increasing sites")
    perms = []
    for j,k in permutations(points,2):
        a = (k-j)*pow(points[1],-1,p)%p
        images = [(j+a*i)%p for i in points]
        if set(images)==set(points):
            perms.append([points.index(i) for i in images])
    out = set()
    for tail in product(range(6),repeat=4):
        e = (0,*tail)
        if OLD["balanced"](p,e):
            out.add(min(tuple(sign*(e[j]-e[perm[0]])%6 for j in perm)
                        for sign in (1,-1) for perm in perms))
    return sorted(OLD["packed_key"](key) for key in out)


def mixed(k):
    return any(int(x)%3 for x in k)


def partition(p,s):
    points = OLD["positions"](s)
    width = points[-1]
    free = [i for i in range(p) if i not in points]
    def dist(i):
        return min(abs(2*i-width),abs(2*(i-p)-width))
    # Keep tied distances in the same half.
    return sum(1<<i for i in free if dist(i)<=p//2)


def shapes(p,w):
    result = set()
    for middle in combinations(range(1,w),3):
        sites = (0,*middle,w)
        can = min((tuple(sorted(a*(x-j)%p for x in sites))
                   for j in sites for a in range(1,p)),key=lambda t:(t[-1],t))
        if can[-1]==w:
            result.add(OLD["shape_label"](can))
    return sorted(result)


def controls(exes):
    counts = [0,0,0,0]
    for p,s in ((5,"01234"),(11,"01234"),(11,"01235")):
        positions = OLD["positions"](s)
        for k in (keys(p,s) if s=="01234" else ["01254"]):
            a,b,hits = MOD["direct"](p,s,k)
            counts = [x+y for x,y in zip(counts,(1,a,b,len(hits)))]
            masks = {sum(1<<i for i in range(p) if i not in positions and i%step==0)
                     for step in (2,3)}
            for mask in masks:
                for exe in exes:
                    stats,words = MOD["run"](exe,p,s,k,mask)
                    need((stats[-3],stats[-2],words)==(a,b,hits),"direct control failed")
    need(counts==[118,5,5,5],"short controls")
    print("direct controls",*counts,flush=True)


def encode(value):
    return (json.dumps(value,sort_keys=True,separators=(",",":"))+"\n").encode()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def publish(path,data):
    payload = encode(data)
    if path.exists():
        need(path.read_bytes()==payload,"conflicting file "+str(path))
        return
    pending = path.with_name(path.name+f".{os.getpid()}.pending")
    with pending.open("wb") as f:
        f.write(payload)
        f.flush()
        os.fsync(f.fileno())
    pending.replace(path)


def check_pair(p,s,k,masks):
    a,b = masks
    need(0<=a<1<<p and 0<=b<1<<p and not a&b,"invalid masks")
    x = [0 if a>>i&1 else 1 if b>>i&1 else 2 for i in range(p)]
    y = x.copy()
    for i,e in zip(OLD["positions"](s),map(int,k)):
        u,y[i] = OLD["ARROWS"][e]
        need(x[i]==u,"invalid edit")
    h = (p+1)//3
    for w in x,y:
        need(sorted(w.count(j) for j in range(3))==[h-1,h,h],"unbalanced hit")
    for lag in range(1,p):
        c = [0,0,0]
        for w in x,y:
            for i in range(p):
                c[(w[(i+lag)%p]-w[i])%3] += 1
        need(c==[2*h-2,2*h,2*h],"incorrect pair")
    return [x,y]


def solve(root,exes,p,s,k,mask):
    path = root/f"{p}-{s}-{k}.json"
    key = [p,s,k,mask]
    if not path.exists():
        values = []
        for exe in exes:
            stats,words = MOD["run"](exe,p,s,k,mask)
            if words:
                publish(root/"witness.json",dict(key=key,masks=sorted(words)))
                print("verify pair",key,check_pair(p,s,k,min(words)),flush=True)
                raise SystemExit("stopped on an exact pair")
            values.append(stats)
        need(values[0]==values[1],"single-site and block counts disagree")
        value = [key,values[0]]
        publish(path,[value,sha256(encode(value)).hexdigest()])
    value,stamp = json.loads(path.read_bytes())
    need(value[0]==key and stamp==sha256(encode(value)).hexdigest(),"bad checkpoint")
    return value[1]


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("diameter",type=int,choices=range(4,10))
    ap.add_argument("--work",type=Path,help="enumerate or resume every template in this directory")
    ap.add_argument("--controls",action="store_true")
    action = ap.add_mutually_exclusive_group(required=True)
    action.add_argument("--write",type=Path)
    action.add_argument("--compare",type=Path)
    a = ap.parse_args()
    root,w = a.work,a.diameter
    need(root or (a.compare and not a.controls),"enumeration needs --work")
    sources = {n:digest(HERE/n) for n in
               ("five-progressions.py","four-progressions.py","four-progressions.cpp",
                "four-frontier-mod4.py","four-frontier-mod4.cpp","four-frontier-mod4-fast.cpp")}
    if root:
        root.mkdir(parents=True,exist_ok=True)
        guard = (root/"worker.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        need(not (root/"witness.json").exists(),"witness pending review")
        exes = [(root/name).resolve() for name in ("single","block")]
        manifest = root/"manifest.json"
        if not manifest.exists():
            need(not list(root.glob("*.json")),"missing manifest")
            for i,exe in enumerate(exes):
                build(exe,bool(i))
        publish(manifest,dict(sources=sources,binaries=[digest(x) for x in exes]))
        if a.controls:
            controls(exes)
    saved = json.loads(a.compare.read_bytes()) if a.compare else None
    rows = []
    for p in (53,59):
        for s in shapes(p,w):
            mask = partition(p,s)
            phases = keys(p,s)
            cases = []
            for k in phases:
                if root:
                    counts = solve(root,exes,p,s,k,mask)
                else:
                    counts = saved["rows"][len(rows)]["cases"][len(cases)][1:]
                need(len(counts)==9 and all(type(v) is int and v>=0 for v in counts),"bad counts")
                m,r,nl,nr,ll,lr,joins,bal,hits = counts
                need(m==mask and 0<r<=2*p and ll<=nl and lr<=nr and
                     hits==0 and hits<=bal<=joins<=ll*lr,"inconsistent exclusion")
                cases.append([k,*counts])
            rows.append(dict(period=p,shape=s,cases=cases))
            print("checked",p,s,len(cases),sum(map(mixed,phases)),flush=True)
    need(rows,"empty tier")
    for p in (53,59):
        cases = [c for g in rows if g["period"]==p for c in g["cases"]]
        print("period",p,"cases",len(cases),"mixed",sum(mixed(c[0]) for c in cases),
              "totals",list(map(sum,zip(*(c[3:] for c in cases)))),flush=True)
    result = dict(schema=1,sources=sources,diameter=w,rows=rows)
    if a.compare:
        need(saved==result,"receipt mismatch")
    else:
        publish(a.write,result)


if __name__=="__main__":
    main()
