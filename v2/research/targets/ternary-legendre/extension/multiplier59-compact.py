"""Restore the balanced lists from E alone and check even moments of the six masks."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"multiplier59.py"))
need = M["need"]
P = 59
SQUARES = {j*j%P for j in range(1,P)}


def positions(bits):
    while bits:
        t = bits&-bits
        yield t.bit_length()-1
        bits -= t


def operator(sites,sign):
    return M["tables"]([sum(1<<((j+sign*i)%P) for i in sites) for j in range(P)])


def reconstruct(key,e,forward,inverse):
    n,a,b,sign,zero = key[2:]
    s = key[1]
    need(0<e<1<<P and e.bit_count()==n and (e&1)==zero, "matched color")
    y = sum(1<<(i*s%P) for i in positions(e))
    all_sites = (1<<P)-1
    d = M["apply"](inverse,y)^(all_sites if a else 0)
    g = M["apply"](forward,e)^(all_sites if b else 0)
    need(not (e&d or y&g) and d.bit_count()==(20-a if n==20 else 20)
         and g.bit_count()==(20-b if n==20 else 20), "disjoint sets or sizes")
    # Check the rotation choice as a strict bound at every proper prefix.
    k = sum(1 for j in positions(e) if j in SQUARES)
    l = n-zero-k
    need(sign==(1 if k>=l else -1), "leading coset")
    step = s if s in SQUARES else (s*s)%P
    site = sign%P
    weight = 0
    for j in range(1,29):
        weight += e>>site&1
        need(weight*29>j*max(k,l),"prefix")
        site = site*step%P
    return e,d,y,g


def failure(triple):
    e,d,y,g = triple
    all_sites = (1<<P)-1
    rows = (e,d,all_sites^e^d,y,g,all_sites^y^g)
    masks = [list(positions(row)) for row in rows]
    sums = [[len(sites)] for sites in masks]
    for degree in range(1,P-1):
        for v,sites in zip(sums,masks):
            v.append(sum(pow(i,degree,P) for i in sites)%P)
        if degree%2:
            continue
        value = sum((-1)**j*comb(degree,j)*sum(v[j]*v[degree-j] for v in sums)
                    for j in range(degree+1))
        if value%P:
            return degree
    raise ValueError("all moment tests passed, inspect transition counts")


def read(work,s,parts):
    folder = work/f"{s:02d}"
    for i in range(parts):
        lines = (folder/f"{i:02d}.txt").read_text().splitlines()
        yield [int(line.split()[1]) for line in lines if line.startswith("triple ")]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--work",type=Path)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = json.loads(args.receipt.read_bytes())
    need(data["config"]==M["config"]() and data["rows"], "worker inputs")
    selected = [r["multiplier"] for r in data["rows"]]
    need(selected==[s for s in M["reps"](P) if s in selected], "repeated or unordered group")
    if args.write:
        need(args.work and not args.archive.exists(), "write requires raw cases and a fresh path")
        content = [list(read(args.work,r["multiplier"],len(r["cases"]))) for r in data["rows"]]
    else:
        content = json.loads(gzip.decompress(args.archive.read_bytes()))
    need(len(content)==len(selected), "archive length")
    forward,inverse = (operator(SQUARES,sign) for sign in (1,-1))
    histogram = Counter()
    total = 0
    for row,lists in zip(data["rows"],content):
        s = row["multiplier"]
        expected = list(M["cases"](P,s))
        need(row["inverse"]==pow(s,-1,P) and row["square"]==(s in SQUARES)
             and len(expected)==len(row["cases"])==len(lists), "scope")
        if args.work and not args.write:
            need(lists==list(read(args.work,s,len(expected))), "changed raw cases")
        stream = sha256()
        local = Counter()
        for key,case,masks in zip(expected,row["cases"],lists):
            need(list(key[2:])==case[:5],"case order")
            nodes,leaves,visits,disjoint,sizes,count,real,pairs = case[5:]
            need(nodes>=leaves>=0 and leaves<=visits<=leaves<<7 and
                 visits>=disjoint>=sizes>=count==len(masks)==len(set(masks)) and
                 real==pairs==0, "case counts")
            for e in masks:
                triple = reconstruct(key,e,forward,inverse)
                local[failure(triple)] += 1
                stream.update(("triple "+" ".join(map(str,triple))+"\n").encode())
            stream.update(("done "+" ".join(map(str,(*key,7,*case[5:])))+"\n").encode())
        need(row["totals"]==[sum(local.values()),0,0] and
             stream.hexdigest()==row["sha256"],"ordered stream or moments")
        print(s,row["inverse"],row["totals"][0],dict(sorted(local.items())),flush=True)
        histogram.update(local)
        total += len(expected)
    if args.write:
        raw = (json.dumps(content,separators=(",",":"))+"\n").encode()
        with args.archive.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    print("multipliers",len(selected)*2,"cases",total,"balanced",sum(histogram.values()),
          "first failures",dict(sorted(histogram.items())),flush=True)


if __name__=="__main__":
    main()
