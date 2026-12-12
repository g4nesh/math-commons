"""Verify rotation representatives of the reflection equation for a residue mask."""
from argparse import ArgumentParser
from hashlib import sha256
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def positions(mask):
    while mask:
        x = mask&-mask
        yield x.bit_length()-1
        mask -= x


def tables(cols):
    out = []
    for start in range(0,len(cols),8):
        block = [0]
        for c in cols[start:start+8]:
            block += [k^c for k in block]
        out.append(block)
    return out


def apply(blocks,m):
    v = 0
    for b in blocks:
        v ^= b[m&255]
        m >>= 8
    return v


def inventory(path,p):
    need(p in (11,59),"prime")
    m,h = p//2,(p+1)//3
    all_sites = (1<<p)-1
    squares = sorted({i*i%p for i in range(1,p)})
    u = sum(1<<x for x in squares)
    columns = [1<<i ^ sum(1<<((-i-j)%p) for j in squares) for i in range(p)]
    v = [2*pow(4,j,p)%p for j in range(m)]
    need(set(v)==set(range(1,p))-set(squares), "orbit")
    seed_map = tables([columns[i] for i in reversed(v)])
    check = tables(columns)
    span = {}
    for j in v:
        x = columns[j]
        need(not x.bit_count()%2 and not apply(check,x), "kernel")
        while x:
            low = x&-x
            if low not in span:
                span[low] = x
                break
            x ^= span[low]
        need(x, "independent columns")
    need(len(span)==m,"basis")
    by_size = {h-1:0,h:0}
    masks = []
    dist = None
    last = 0
    with path.open() as f:
        for line in f:
            need(dist is None, "data after histogram")
            tag,*s = line.split()
            if tag=="inventory":
                n,operator,count,*dist = map(int,s)
                need((n,operator,count)==(p,u,2+((1<<m)-2)//m),"necklace counts")
                continue
            seed,e = map(int,s)
            need(tag=="color" and last<seed<(1<<m)-1 and 0<e<all_sites and
                 e.bit_count() in by_size,"mask record")
            last = seed
            doubled = seed | seed<<m
            need(all(seed<((doubled>>j)&((1<<m)-1)) for j in range(1,m)),
                 "noncanonical rotation")
            even = e if not e.bit_count()%2 else all_sites^e
            need(apply(seed_map,seed)==even and not apply(check,e),"fixed color")
            masks.append(e)
            by_size[e.bit_count()] += 1
    need(dist and dist[0]==1 and min(dist)>=0 and len(dist)==p+1 and
         dist[::-1]==dist and sum(dist)==1<<(m+1), "weight distribution")
    for w in range(p+1):
        coeff = sum(n*(-1)**j*comb(i,j)*comb(p-i,w-j)
                    for i,n in enumerate(dist) for j in range(max(0,w+i-p),min(i,w)+1))
        need(coeff==(0 if w%2 else dist[w]<<(m+1)), "MacWilliams")
    need(all(count*m==dist[e] for e,count in by_size.items()), "mask counts")
    if p==11:
        literal = {e for e in range(1<<p) if e.bit_count() in by_size and not apply(check,e)}
        expanded = {sum(1<<(i*j%p) for i in positions(e)) for e in masks for j in squares}
        need(literal==expanded,"powerset")
    summary = dict(period=p,unit=u,necklaces=2+((1<<m)-2)//m,weights=dist,
                   colors={str(e):n for e,n in by_size.items()},sha256=digest(path))
    return summary,masks


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("small",type=Path)
    parser.add_argument("target",type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    data = dict(schema=1,sources={f:digest(HERE/f) for f in
                ("aligned59-inventory.cpp","aligned59-inventory.py")},rows=[])
    for p,path in [(11,args.small),(59,args.target)]:
        row,_ = inventory(path,p)
        data["rows"].append(row)
        print(p,row["unit"],row["necklaces"],row["colors"],flush=True)
    if args.write:
        raw = json.dumps(data,sort_keys=True,indent=2)+"\n"
        need(not args.write.exists() or args.write.read_text()==raw, "existing receipt")
        args.write.write_text(raw)
    else:
        need(data==json.loads(args.compare.read_bytes()),"inventory mismatch")


if __name__=="__main__":
    main()
