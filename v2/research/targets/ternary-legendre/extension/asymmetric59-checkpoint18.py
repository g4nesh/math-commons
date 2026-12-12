"""Pack, check or restore complete weight-18 orbits with their ordered task digests."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import re
import runpy

HERE = Path(__file__).resolve().parent
RUN = runpy.run_path(str(HERE/"asymmetric59-run18.py"))
need,canonical = RUN["require"],RUN["canonical"]
DEFAULT = HERE/"asymmetric59-checkpoint18"
FRONT = "frontier.json.gz"


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def write(path,data):
    raw = canonical(data)
    if path.exists():
        need(gzip.decompress(path.read_bytes())==raw,"conflicting archive")
        return
    with path.open("xb") as f:
        f.write(gzip.compress(raw,compresslevel=9,mtime=0))


def validate(field,entry,rows):
    i = entry["index"]
    layout,keys = RUN["tasks"](entry,field)
    need(len(rows)==len(keys),"missing or extra tasks")
    h,totals = sha256(),Counter()
    for j,(row,key) in enumerate(zip(rows,keys)):
        packet,output = row
        need(re.fullmatch("[0-9a-f]{64}",packet),"packet digest")
        stats,pairs = RUN["read"](output,layout,*key[1:])
        need(not pairs and 0<=stats["consistent"],"counter or positive result")
        h.update(canonical([key,packet,stats,pairs]))
        totals.update({k:stats[k] for k in RUN["KEYS"]})
    record = dict(index=i,tasks=len(keys),counts=dict(totals),task_sha256=h.hexdigest())
    return keys,record


def pack(work,archive,indices,results):
    RUN["clear"](work)
    front,pins = RUN["load"](work)
    field = RUN["L"]["Field"](59)
    need([r["index"] for r in front]==list(range(76)),"shape order")
    verified = {}
    for path in results:
        data = json.loads(path.read_bytes())
        need(data["pins"]==pins,"different worker")
        for item in data["orbits"]:
            i = item["index"]
            need(i not in verified,"duplicate receipt")
            verified[i] = item
    need(sorted(verified)==indices,"input set")
    archive.mkdir(parents=True,exist_ok=True)
    write(archive/FRONT,front)
    for i in indices:
        rows,actual = [],[]
        for j,path in enumerate(sorted((work/f"orbit-{i:02d}").glob("*.json"))):
            job = json.loads(path.read_bytes())
            need(path.name==f"{j:05d}.json" and job["pins"]==pins and
                 job["scalar_control"] is (j==0) and
                 set(job)=={"key","packet","pins","stdout","scalar_control"} and
                 canonical(job)==path.read_bytes(),"noncanonical task")
            actual.append(job["key"])
            rows.append([job["packet"],job["stdout"]])
        keys,record = validate(field,front[i],rows)
        need(actual==keys and record==verified[i],"task order, digest or totals")
        write(archive/f"orbit-{i:02d}.json.gz",dict(pins=pins,receipt=record,rows=rows))
        print("packed",i,len(rows),record["task_sha256"],flush=True)


def replay(archive,work,packets,screen,indices):
    restore = work is not None
    if restore:
        need(not work.exists() and work.parent.is_dir(),"supply a fresh directory")
    with TemporaryDirectory(dir=work.parent if restore else None) as folder:
        stage = Path(folder)/"tasks"
        stage.mkdir()
        front = read(archive/FRONT)
        (stage/"frontier.json").write_bytes(canonical(front))
        (stage/"screen.json").write_bytes(canonical(json.loads(screen.read_bytes())))
        _,pins = RUN["load"](stage)
        field = RUN["L"]["Field"](59)
        paths = sorted(archive.glob("orbit-*.json.gz"))
        indexed = {}
        for path in paths:
            match = re.fullmatch(r"orbit-(\d\d)\.json\.gz",path.name)
            need(match and int(match[1])<76,"unexpected orbit file")
            indexed[int(match[1])] = path
        selected = indices or sorted(indexed)
        need(all(i in indexed for i in selected),"missing orbit")
        records = []
        for i in selected:
            data = read(indexed[i])
            need(data["pins"]==pins,"source or frontier")
            rows = data["rows"]
            keys,record = validate(field,front[i],rows)
            need(record==data["receipt"],"orbit receipt")
            if restore or packets:
                root = stage/f"orbit-{i:02d}"
                root.mkdir()
                for j,(key,(packet,output)) in enumerate(zip(keys,rows)):
                    job = dict(key=key,packet=packet,pins=pins,stdout=output,scalar_control=(j==0))
                    (root/f"{j:05d}.json").write_bytes(canonical(job))
                if packets:
                    replayed = RUN["orbit"](stage,front[i],field,None,pins,0,1)
                    need(replayed==record,"regenerated packets")
            records.append(record)
            print("checked",i,len(rows),record["task_sha256"],flush=True)
        if restore:
            need(not work.exists(),"destination appeared")
            stage.rename(work)
    totals = Counter()
    for record in records:
        totals.update(record["counts"])
    done = sum(row["tasks"] for row in records)
    total = sum(row["tasks"] for row in front)
    print("coverage",len(records),"of 76 shapes",done,"of",total,"tasks",dict(totals))
    return dict(orbits=records,pins=pins)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("pack","check","restore"))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--archive",type=Path,default=DEFAULT)
    parser.add_argument("--orbits",nargs="+",type=int)
    parser.add_argument("--receipts",nargs="+",type=Path)
    parser.add_argument("--packets",action="store_true")
    parser.add_argument("--screen",type=Path,default=HERE/"asymmetric59-weight18-screen.json")
    g = parser.add_mutually_exclusive_group()
    g.add_argument("--write",type=Path)
    g.add_argument("--compare",type=Path)
    a = parser.parse_args()
    if a.orbits:
        need(a.orbits==sorted(set(a.orbits)) and all(0<=i<76 for i in a.orbits),"orbit selection")
    if a.mode=="pack":
        need(a.work and a.orbits and a.receipts and not (a.write or a.compare or a.packets),"pack arguments")
        pack(a.work,a.archive,a.orbits,a.receipts)
    else:
        need(bool(a.work)==(a.mode=="restore") and not a.receipts,"replay arguments")
        result = replay(a.archive,a.work,a.packets,a.screen,a.orbits)
        if a.compare:
            need(result==json.loads(a.compare.read_bytes()),"receipt mismatch")
        if a.write:
            with a.write.open("x") as f:
                json.dump(result,f,indent=2,sort_keys=True)
                f.write("\n")


if __name__=="__main__":
    main()
