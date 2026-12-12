"""Screen every asymmetric primitive-zero shape of weight 18 at length 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import math
import os
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE/"asymmetric59-weight17.py"))
L, S = OLD["L"], OLD["SWEEP"]
require, digest, canonical = OLD["require"], OLD["digest"], OLD["canonical"]
NAMES = ("primitive-distance-audit.cpp","primitive-distance-audit.py","primitive-zero-extension59.py",
         "primitive-zero-extended18.py","even-windings53.py","reciprocal59-norm.py","asymmetric59-norm.py","asymmetric59-lift.py",
         "asymmetric59-sweep.py","asymmetric59-weight17.py","asymmetric59-weight18.py")


def config():
    return dict(catalog=OLD["CATALOG"],sources={n:digest(HERE/n) for n in NAMES})


def principal(mask):
    a,b = mask
    return (a.bit_count()&1)+2*(b.bit_count()&1)


def catalog(path):
    OLD["catalog"](path)
    ext = runpy.run_path(str(HERE/"primitive-zero-extension59.py"))
    masks = []
    census = Counter()
    for line in path.read_text().splitlines():
        if not line.startswith("orbit "):
            continue
        r = {k:int(v) for k,v in (t.split("=") for t in line.split()[1:])}
        if r["weight"]!=18:
            continue
        mask = (r["a"],r["b"])
        word = ext["extend"]([c+1 for c in L["digits"](mask,59)])
        last = principal(mask)
        require(word[-1]==last and word.count(0)==42-bool(last),"puncturing")
        profile = sorted(word.count(c) for c in (1,2,3))
        require(profile==([5,5,9] if last else [6,6,6]),"extended profile")
        require(r["size"]==10266//(1+r["reciprocal"]),"stabilizer")
        census[bool(last),r["reciprocal"]] += 1
        if not r["reciprocal"]:
            masks.append(mask)
    require(len(set(masks))==len(masks)==76 and
            census=={(True,0):18,(True,1):2,(False,0):58,(False,1):10},"catalog counts")
    print("classes by nonzero principal value and reciprocity",dict(census),flush=True)
    return sorted(masks,key=lambda x:(not principal(x),x))


def layout_check(field,mask):
    layout = L["Layout"](field,mask)
    require(len(layout.support)==18 and len(layout.columns)==82,"weight")
    supported = [field.evaluate(L["planes"]([c if i==j else -1 for i in range(59)]),1)
                 for j,c in enumerate(layout.m) if c>=0]
    require(L["LinearMap"](supported).reduce(layout.half)[1]!=0,"possible zero norm source")
    require(len(layout.system.kernel)<=2,"kernel size")
    return layout


def signs_from_counts(colors,last):
    # Site 0 in the list is the first finite change. Make it positive by row exchange.
    extended = list(colors)+([last-1] if last else [])
    sizes = [extended.count(i) for i in range(3)]
    positions = [[j for j,c in enumerate(extended) if j and c==i] for i in range(3)]
    out = {}
    for t in range(-min(sizes),min(sizes)+1,2):
        choices = [combinations(pos,(n+t)//2) for pos,n in zip(positions,sizes)]
        for parts in product(*choices):
            value = sum(1<<j for part in parts for j in part)
            mask = value&((1<<18)-1)
            require(mask not in out,"duplicate orientation")
            out[mask] = [(last+(value>>18))%3] if last else [0,1,2]
    require(len(out)==(14736 if last else 7592),"sign count")
    return out


def screen(arith,field,index,mask):
    layout = layout_check(field,mask)
    last = principal(mask)
    sites,colors = arith["support"](*mask)
    expected = signs_from_counts(colors,last)
    masks,signs = arith["orientations"](colors)
    negs = list(map(int,masks))
    require(sorted(expected)==negs,"orientation coverage")
    require(all(list(S["legal_deficits"](layout,m))==expected[m] for m in negs),"deficits")
    peaks = arith["power_witnesses"](sites,colors,signs)
    norms = arith["integer_norms"](sites,colors,signs)
    require(len(peaks)==len(norms)==len(negs),"screen length")
    kept = []
    records = sha256()
    power = divisors = 0
    for neg,k,n in zip(negs,peaks,norms):
        d = None
        if k:
            power += 1
        else:
            d = OLD["divisor"](n)
            if d is None:
                kept.append(neg)
            else:
                require(1<d<=n and n%d==0 and math.gcd(d,n//d)==math.gcd(d,177)==1
                        and d%177!=1,"divisor witness")
                divisors += 1
        records.update(canonical([neg,int(k),n,d]))
    require(power+divisors+len(kept)==len(negs),"accounting")
    return dict(index=index,planes=list(mask),principal=last,rank=len(layout.system.pivots),
                orientations=len(negs),power=power,divisors=divisors,remaining=len(kept),
                tasks=sum(len(expected[n]) for n in kept),records_sha256=records.hexdigest(),signs=kept)


def summary(front):
    keys = ("orientations","power","divisors","remaining","tasks")
    def totals(selected):
        return {k:sum(r[k] for r in selected) for k in keys}
    return dict(config=config(),frontier_sha256=sha256(canonical(front)).hexdigest(),
                totals=totals(front),different=totals(front[:18]),same=totals(front[18:]),
                orbits=[{k:v for k,v in r.items() if k!="signs"} for r in front])


def store(path,data):
    raw = canonical(data)
    if path.exists():
        require(path.read_bytes()==raw,"conflicting checkpoint")
    else:
        tmp = path.with_suffix(f".{os.getpid()}.part")
        tmp.write_bytes(raw)
        tmp.replace(path)


def rebuild(path,work):
    arith = runpy.run_path(str(HERE/"asymmetric59-norm.py"))
    masks = catalog(path)
    field = L["Field"](59)
    work.mkdir(parents=True,exist_ok=True)
    store(work/"inputs.json",config())
    front = []
    for i,mask in enumerate(masks):
        target = work/f"screen-{i:02d}.json"
        if not target.exists():
            store(target,screen(arith,field,i,mask))
        entry = json.loads(target.read_bytes())
        require(entry["index"]==i and entry["planes"]==list(mask),"screen identity")
        front.append(entry)
        print(i, {k:entry[k] for k in ("principal","rank","orientations","power","divisors","tasks")},flush=True)
    result = summary(front)
    store(work/"frontier.json",front)
    store(work/"screen.json",result)
    for label in ("different","same","totals"):
        print(label,result[label],flush=True)
    return result


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("catalog",type=Path)
    parser.add_argument("work",type=Path)
    parser.add_argument("--compare",type=Path)
    args = parser.parse_args()
    data = rebuild(args.catalog,args.work)
    if args.compare:
        require(json.loads(args.compare.read_bytes())==data,"screen mismatch")
