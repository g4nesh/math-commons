"""Projective orbits of the period-59 extended quaternary code at weight 19."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import comb, prod
from pathlib import Path
import runpy

SHORT = runpy.run_path(str(Path(__file__).with_name("primitive-zero-extended18.py")))
P, EXT, AUDIT = SHORT["P"], SHORT["EXT"], SHORT["AUDIT"]
need, digits, puncture = SHORT["require"], SHORT["digits"], SHORT["puncture"]
SEEDS = ((570469776,291543287095440),(8625606758,172289074599559214))
TARGETS = {(18,5133):1,(18,10266):9,(19,5133):1,(19,10266):20}


def orbit(seed,defining):
    d = digits(*seed)
    need(not AUDIT["remainder"](d,defining),"primitive factor")
    word = EXT["extend"](d)
    need(word[-1] and word.count(0)==41 and sorted(word.count(j) for j in (1,2,3))==[5,5,9],
         "seed profile")
    classes,seen = {},Counter()
    distribution = Counter()
    for t in range(60):
        u = puncture(word,t)
        need(not AUDIT["remainder"](u,defining) and EXT["extend"](u)[-1]==word[t],"puncture")
        support = [(j,c) for j,c in enumerate(u) if c]
        w = len(support)
        need(w==19-bool(word[t]),"finite weight")
        center = sum(i for i,c in support)*pow(w,-1,P)%P
        centered = [((i-center)%P,c) for i,c in support]
        images = AUDIT["images"](centered,P,SHORT["SQUARES"])
        size,key = P*len(images),min(images)
        shape = (w,size)
        need(classes.setdefault(key,shape)==shape,"class identity")
        seen[key] += 1
        if seen[key]==1:
            distribution[word.count(word[t]),size] += 1
    mass = sum(size for _,size in classes.values())
    need(Counter(classes.values())==TARGETS and mass==307980,"orbit counts")
    need(all(seen[k]*mass==60*size for k,(w,size) in classes.items()),"puncture multiplicity")
    need(distribution=={(41,5133):1,(41,10266):20,(9,5133):1,(9,10266):4,(5,10266):5},
         "deleted color")
    need(seed==min(k for k,(w,size) in classes.items() if w==18),"seed order")
    print("seed",seed,"size",mass,"classes",dict(Counter(classes.values())))
    return classes


def recover():
    defining = AUDIT["factor"](P)
    classes = {}
    for seed in SEEDS:
        values = orbit(seed,defining)
        need(classes.keys().isdisjoint(values),"intersecting orbits")
        classes.update(values)
    totals = Counter()
    for w,n in classes.values():
        totals[w] += n
    zero = EXT["totals"]()
    need(totals=={18:sum(EXT["BINS"][18])-zero[18],19:zero[19]},"total mass")
    print("weight 18 with unequal deficits",totals[18],"weight 19 with equal deficits",totals[19])
    return classes


def compare(path,classes):
    need(__debug__,"enable the catalog checks")
    with path.open() as f:
        AUDIT["verify_catalog"](f,P)
    actual = {}
    for line in path.read_text().splitlines():
        if not line.startswith("orbit "):
            continue
        entry = {k:int(v) for k,v in (s.split("=") for s in line.split()[1:])}
        key = entry["a"],entry["b"]
        last = EXT["extend"](digits(*key))[-1]
        if entry["weight"]+bool(last)!=19:
            continue
        need(key not in actual and entry["size"]==10266//(1+entry["reciprocal"]),"catalog class")
        actual[key] = (entry["weight"],entry["size"])
    need(classes==actual,"different canonical representatives")
    print("all",len(actual),"finite classes agree with the catalog")


def orientations():
    n = (5,5,9)
    valid = {}
    for k in product(*(range(m+1) for m in n)):
        # Negative changes missing i start at i+2. The remaining ones start at i+1.
        x = [n[i-1]-k[i-1]+k[i-2] for i in range(3)]
        y = [n[i-2]-k[i-2]+k[i-1] for i in range(3)]
        if x==y:
            need(x==[7,7,5],"changed counts")
            valid[k] = prod(comb(m,l) for m,l in zip(n,k))
    need(set(valid)=={tuple((m+t)//2 for m in n) for t in range(-5,6,2)},"offsets")
    need(sum(valid.values())==2*14736,"orientation count")
    print("orientations up to exchange",sum(valid.values())//2)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--catalog",type=Path)
    args = parser.parse_args()
    data = recover()
    orientations()
    if args.catalog:
        compare(args.catalog,data)
