"""Resume, verify or summarize physical weight-18 lifts at period 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
W = runpy.run_path(str(HERE/"asymmetric59-weight18.py"))
R = runpy.run_path(str(HERE/"asymmetric59-run17.py"))
L, S, require = W["L"], W["S"], W["require"]
canonical, digest, store = W["canonical"], W["digest"], W["store"]
KEYS, read = R["KEYS"], R["read"]


def load(work):
    front = json.loads((work/"frontier.json").read_bytes())
    summary = W["summary"](front)
    require(summary==json.loads((work/"screen.json").read_bytes()),"screen digest")
    require([r["index"] for r in front]==list(range(76)) and
            all((i<18)==bool(r["principal"]) for i,r in enumerate(front)),"orbit order")
    pins = {name:digest(HERE/name) for name in
            ("asymmetric59-lift.cpp","asymmetric59-run17.py","asymmetric59-run18.py")}
    pins["screen"] = digest(work/"screen.json")
    pins["frontier"] = summary["frontier_sha256"]
    return front,pins


def tasks(entry,field):
    i = entry["index"]
    mask = tuple(entry["planes"])
    layout = W["layout_check"](field,mask)
    last = W["principal"](mask)
    require(last==entry["principal"] and len(layout.system.pivots)==entry["rank"],"shape metadata")
    signs = entry["signs"]
    require(signs==sorted(set(signs)) and all(0<=n<1<<18 and n%2==0 for n in signs),
            "negative sites")
    keys = [[i,n,d] for n in signs for d in S["legal_deficits"](layout,n)]
    require(len(keys)==entry["tasks"]==len(signs)*(1 if last else 3) and
            len({n for _,n,_ in keys})==entry["remaining"]==len(signs),"deficits")
    return layout,keys


def packet(layout,key,path):
    _,neg,d = key
    data = layout.prepare(neg,d)
    last = W["principal"](layout.mask)
    if last:
        counts = [layout.m.count(j)+(j+1==last) for j in range(3)]
        common = [20-(19-n)//2 for n in counts]
        require(sorted(common)==[13,13,15] and d+1!=last,"distinct deficits")
    else:
        common = [14-(j==d) for j in range(3)]
    require(not data["zero"] and data["common"]==common,"norm source and common sites")
    L["save_packet"](data,path,cyclic=True)
    return digest(path)


def clear(work):
    require(not any((work/f).exists() for f in ("witness.json","vector-review.json")),
            "pending witness")


def orbit(work,entry,field,binary,pins,slot,workers):
    i = entry["index"]
    root = work/f"orbit-{i:02d}"
    if binary:
        root.mkdir(exist_ok=True)
    layout,keys = tasks(entry,field)
    totals,stream = Counter(),sha256()
    done = 0
    with TemporaryDirectory() as tmp:
        scratch = Path(tmp)/"job.txt"
        for j in range(slot,len(keys),workers):
            clear(work)
            path = root/f"{j:05d}.json"
            key = keys[j]
            coded = packet(layout,key,scratch)
            control = j==0
            signature = dict(key=key,pins=pins,packet=coded,scalar_control=control)
            cached = path.exists()
            if cached:
                job = json.loads(path.read_bytes())
                raw = job.pop("stdout")
                require(job==signature,"stale task")
            else:
                require(binary,"missing task")
                raw = subprocess.check_output([binary,scratch,"--cyclic"],text=True,close_fds=False)
            stats,pairs = read(raw,layout,*key[1:])
            if pairs:
                store(work/"witness.json",dict(key=key,pairs=pairs,stats=stats))
                raise ValueError("exact pair verified, pause for review")
            if not cached:
                if control:
                    other = subprocess.check_output([binary,scratch],text=True,close_fds=False)
                    control_stats,hits = read(other,layout,*key[1:])
                    if hits:
                        store(work/"witness.json",dict(key=key,pairs=hits,stats=control_stats))
                        raise ValueError("scalar witness, pause for review")
                    require(control_stats==stats,"traversal mismatch")
                store(path,dict(**signature,stdout=raw))
            done += 1
            totals.update({k:stats[k] for k in KEYS})
            stream.update(canonical([key,coded,stats,pairs]))
            if binary and done%128==0:
                print("orbit",i,"shard",slot,workers,"done",done,dict(totals),flush=True)
    if not binary:
        require(done==len(keys) and {f.name for f in root.glob("*.json")}==
                {f"{j:05d}.json" for j in range(done)},"task list")
    row = dict(index=i,tasks=done,counts=dict(totals),task_sha256=stream.hexdigest())
    print("finished",slot,workers,row,flush=True)
    return row


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--orbits",nargs="+",type=int,required=True)
    parser.add_argument("--shard",default="0/1")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run",type=Path)
    mode.add_argument("--verify",type=Path)
    a = parser.parse_args()
    slot,workers = map(int,a.shard.split("/"))
    require(0<=slot<workers and (a.run or workers==1),"invalid shard")
    require(a.orbits==sorted(set(a.orbits)) and all(0<=i<76 for i in a.orbits),"orbit set")
    clear(a.work)
    front,pins = load(a.work)
    field = L["Field"](59)
    binary = a.run.resolve() if a.run else None
    with (a.work/f"shard-{slot}.lock").open("a") as handle:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(handle.fileno(),True)
        if binary:
            with (a.work/"plan.lock").open("a") as guard:
                fcntl.flock(guard,fcntl.LOCK_EX)
                store(a.work/"plan.json",dict(shards=workers,binary=digest(binary),pins=pins))
        rows = [orbit(a.work,front[i],field,binary,pins,slot,workers) for i in a.orbits]
        if a.verify:
            store(a.verify,dict(pins=pins,orbits=rows))


if __name__=="__main__":
    main()
