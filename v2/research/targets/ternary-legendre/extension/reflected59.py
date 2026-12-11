"""Replay reflection cases for the four minimum binary quotient classes at period 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import fcntl
import gzip
import json
import os
import subprocess

HERE = Path(__file__).resolve().parent
NAMES = ("reflected59.cpp", "reflected59-audit.cpp", "reflected59.py",
         "binary-unitary-census59.txt")
SUPPORTS = [int(line.split()[3]) for line in (HERE/"binary-unitary-census59.txt").read_text().splitlines()
            if line.startswith("minimum 13 ")]
CHUNK = 256


def need(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def store(path, data):
    if path.exists():
        need(path.read_bytes() == data, f"conflicting checkpoint {path}")
        return
    tmp = path.with_suffix(f".{os.getpid()}.partial")
    tmp.write_bytes(data)
    tmp.replace(path)


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",",":"))+"\n").encode()


def pins():
    return {n: digest(HERE/n) for n in NAMES}


def run(binary, action, u, k, values=()):
    inputs = "".join(f"{v}\n" for v in values).encode()
    return subprocess.check_output([binary, action, str(u), str(k)], input=inputs, close_fds=False)


def inventory(folder, solver, audit, u, k):
    table = folder/"cases.txt"
    if not table.exists():
        need(solver and audit, "missing inventory")
        primary = run(solver,"list",u,k)
        independent = run(audit,"list",u,k)
        lines = independent.splitlines()
        same = b"".join(b" ".join(s.split()[:3])+b"\n" for s in lines[:-1])+lines[-1]+b"\n"
        need(primary == same, "inventory disagreement")
        store(table, independent)
    lines = table.read_bytes().splitlines()
    tag, *values = lines.pop().split()
    raw, correct, admitted = map(int, values)
    need(tag == b"inventory" and raw == comb(29, k//2) and
         raw >= correct >= admitted == len(lines) > 0, "mask counts")
    cases = []
    previous = 0
    for line in lines:
        a,b,t,d,possible = map(int, line.split())
        key = a & ((1<<30)-1)
        need(key > previous and a.bit_count() == b.bit_count() == k and
             0 < a < 1<<59 and 0 < b < 1<<59 and (a&1) == k%2, "mask order or weight")
        previous = key
        need((k == 20 and t == -1) or (k == 19 and 0 <= t < 59 and pow(t,29,59) in (0,1)),
             "moment test")
        need(39-k <= d <= 39 and possible in (0,1), "system size")
        cases.append((a,b,d,possible))
    return (raw,correct,admitted), cases


def read(raw, cases):
    rows = raw.splitlines()
    need(len(rows) == len(cases), "missing cases")
    totals = [0]*32
    for row, (a,b,d,possible) in zip(rows,cases):
        label,*values = row.split()
        values = list(map(int,values))
        need(label == b"case" and values[:3] == [a,b,d] and len(values) == 35, "case identity")
        counts = values[3:]
        need(counts[0] == (possible << d) and counts == sorted(counts,reverse=True)
             and counts[-1] == 0, "kernel size or lag counts")
        for i,n in enumerate(counts):
            totals[i] += n
    return totals


def solve(folder, solver, u, k, cases):
    raw = run(solver,"solve",u,k,[c[0] for c in cases])
    if b"pair " in raw:
        store(folder.parent/"witness.txt",f"{u} {k}\n".encode()+raw)
        raise ValueError("witness in solver, pause for review")
    return raw


def check_group(work, solver, audit, u, k, prepare):
    folder = work/f"{u}-{k}"
    folder.mkdir(exist_ok=True)
    (raw,correct,admitted), cases = inventory(folder,solver,audit,u,k)
    sample = [cases[0],cases[-1]]
    dimensions = Counter()
    inconsistent = 0
    for item in cases:
        d,possible = item[2:]
        if d not in dimensions and item not in sample:
            sample.append(item)
        dimensions[d] += 1
        inconsistent += 1-possible
    ctrl = folder/"control.txt"
    if not ctrl.exists():
        need(solver and audit, "missing controls")
        data = solve(folder,solver,u,k,sample)
        other = run(audit,"join",u,k,[c[0] for c in sample])
        need(data == other, "direct powerset join disagreement")
        store(ctrl, data)
    controls = ctrl.read_bytes()
    read(controls, sample)
    expected = {row[0]: line for row,line in zip(sample,controls.splitlines())}
    out = dict(support=u, weight=k, centered=raw, output_weight=correct, admitted=admitted,
               dimensions={str(d):n for d,n in sorted(dimensions.items())}, inconsistent=inconsistent,
               inventory_sha256=digest(folder/"cases.txt"), controls_sha256=digest(ctrl),
               controls=controls.decode().splitlines())
    print("inventory", u, k, raw, correct, admitted, sorted(dimensions.items()), inconsistent, flush=True)
    if prepare:
        return out
    stream = sha256()
    totals = [0]*32
    for i in range(0,len(cases),CHUNK):
        need(not (work/"witness.txt").exists(), "pending witness")
        path = folder/f"block-{i:06d}.txt.gz"
        part = cases[i:i+CHUNK]
        if path.exists():
            part_raw = gzip.decompress(path.read_bytes())
        else:
            need(solver, "missing block")
            part_raw = solve(folder,solver,u,k,part)
        counts = read(part_raw,part)
        for c,line in zip(part,part_raw.splitlines()):
            if c[0] in expected:
                need(line == expected.pop(c[0]), "control replay")
        if not path.exists():
            store(path, gzip.compress(part_raw, compresslevel=3, mtime=0))
        stream.update(part_raw)
        totals = [x+y for x,y in zip(totals,counts)]
        if not (i//CHUNK)%16:
            print("progress", u, k, i+len(part), "/", len(cases), totals[:4], flush=True)
    need(not expected, "missing control")
    need(len(list(folder.glob("block-*.txt.gz"))) == (len(cases)+CHUNK-1)//CHUNK,"extra block")
    out.update(counters=totals, cases_sha256=stream.hexdigest())
    print("complete",u,k,totals,flush=True)
    return out


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("weight",type=int,choices=(19,20))
    parser.add_argument("--solver",type=Path)
    parser.add_argument("--audit",type=Path)
    parser.add_argument("--supports",type=int,nargs="+",default=SUPPORTS)
    parser.add_argument("--prepare",action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    need(len(SUPPORTS)==4 and args.supports==sorted(set(args.supports)) and
         set(args.supports)<=set(SUPPORTS), "operator set")
    need(bool(args.solver)==bool(args.audit), "supply both binaries or neither")
    work = args.work
    work.mkdir(exist_ok=True,parents=True)
    solver = args.solver.resolve() if args.solver else None
    audit = args.audit.resolve() if args.audit else None
    with (work/"lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (work/"witness.txt").exists(), "review pending witness")
        meta = work/"manifest.json"
        if solver:
            store(meta, encode(dict(sources=pins(), solver=digest(solver), audit=digest(audit))))
        need(json.loads(meta.read_bytes())["sources"] == pins(), "changed sources")
        rows = [check_group(work,solver,audit,u,args.weight,args.prepare) for u in args.supports]
        data = dict(schema=1,sources=pins(),stage="inventory" if args.prepare else "complete",
                    groups=rows)
        if args.compare:
            need(data==json.loads(args.compare.read_bytes()), "archived results differ")
        else:
            store(args.write, (json.dumps(data,sort_keys=True,indent=2)+"\n").encode())


if __name__ == "__main__":
    main()
