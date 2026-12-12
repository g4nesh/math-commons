"""Verify selected matched colors by solving all original binary equations at once."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
FULL = runpy.run_path(str(HERE/"mirror-colors.py"))
Ring = FULL["M"]["Ring"]
need, dump, store = (FULL[k] for k in ("need","dump","store"))


def solve(allowed, equations):
    """Eliminate rows with low pivots. Return None or all solutions by substitution."""
    pivots = {}
    free = allowed
    for row,rhs in equations:
        row &= allowed
        while row:
            low = row&-row
            if low not in pivots:
                pivots[low] = row,rhs
                free ^= low
                break
            r,v = pivots[low]
            row ^= r
            rhs ^= v
        else:
            if rhs:
                return None
    def solutions():
        desc = sorted(pivots.items(),reverse=True)
        for t in FULL["M"]["subsets"](free):
            x = t
            for low,(row,rhs) in desc:
                if rhs ^ ((x&row).bit_count()%2):
                    x |= low
            yield x
    return solutions()


def direct(ring,e):
    p = ring.p
    other = ring.all^e
    need(e.bit_count() in (ring.h,ring.h-1) and ring.fixed(e),"inadmissible E")
    # Position j of K F equals F_j plus the convolution (U F)_{-j}.
    matrix = [sum(1<<k for k in range(p) if (k==j) ^ bool(ring.u>>((-j-k)%p)&1))
              for j in range(p)]
    fixed = solve(other,((row,0) for row in matrix))
    totals = [0]*7
    found = set()
    shifts = [(ring.rot(e,j),ring.rot(e,p-j)) for j in range(1,p//2+1)]
    for c in fixed:
        if not c or c==other or c.bit_count()%2:
            continue
        totals[0] += 1
        equations = [(row,c>>j&1) for j,row in enumerate(matrix)]
        if solve(other,equations) is None:
            continue
        totals[1] += 1
        for x,y in shifts:
            delta = (c&x).bit_count()-(c&y).bit_count()
            need(not delta%2, "integer skew parity")
            equations.append((c&(x^y),delta//2%2))
        fills = solve(other,equations)
        if fills is None:
            continue
        totals[2] += 1
        for f in fills:
            found.add((c,f))
            ring.fill(totals,e,f,c)
    return totals,found


def verify(work,p,u):
    ring = Ring(p,u)
    audit = FULL["Audit"](p,u)
    # For each size, choose the first E with a lift outside the short search.
    # A matched E is unique to one interval of the even-code traversal.
    chosen = {}
    folder = work/f"{p}-{u}"
    for start in range(0,1<<(p//2),FULL["STEP"]):
        path = folder/f"{start:09d}.txt"
        if not path.exists():
            break
        raw = path.read_text()
        _,_,_,lifts = audit.parse(raw,start,start+FULL["STEP"])
        local = defaultdict(set)
        for e,c,f in lifts:
            local[e].add((c,f))
        for e in sorted(local,key=audit.index):
            n = e.bit_count()
            if n in chosen or not any(min(c.bit_count(),p-n-c.bit_count())>12 for c,_ in local[e]):
                continue
            totals,found = direct(ring,e)
            need(found==local[e],"full direct elimination disagrees")
            chosen[n] = dict(color=e,index=audit.index(e),counts=totals,
                             sha256=sha256(dump(sorted(found)).encode()).hexdigest())
        if len(chosen)==2:
            break
    need(set(chosen)=={ring.h-1,ring.h}, "controls require both color sizes")
    print(p,u,[(n,chosen[n]["counts"]) for n in sorted(chosen)],flush=True)
    return dict(support=u,controls=[chosen[n] for n in sorted(chosen)])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--supports",type=int,nargs="+")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    available = [r["support"] for r in FULL["inventory"](args.period)]
    operators = args.supports or available
    need(operators==[u for u in available if u in operators],"support list")
    data = dict(schema=1,sources={**FULL["sources"](),"mirror-colors-audit.py":FULL["digest"](Path(__file__))},
                period=args.period,rows=[verify(args.work,args.period,u) for u in operators])
    if args.write:
        store(args.write,dump(data))
    else:
        need(data==json.loads(args.compare.read_bytes()),"audit receipt")


if __name__=="__main__":
    main()
