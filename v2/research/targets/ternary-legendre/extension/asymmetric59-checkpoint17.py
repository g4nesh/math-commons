"""Pack and restore completed weight-17 inputs against their ordered task digests."""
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
RUN = runpy.run_path(str(HERE/"asymmetric59-run17.py"))
CHECK = runpy.run_path(str(HERE/"asymmetric59-results17.py"))
need, canonical = CHECK["require"], RUN["canonical"]
FRONT = "frontier.json.gz"
# The published screen also includes pilot runs. The worker input is the
# unaugmented arithmetic screen checked by asymmetric59-run17.load.
WORKER_SCREEN = {k:v for k,v in CHECK["SCREEN"].items() if k!="pilots"}


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def write(path,data):
    raw = canonical(data)
    if path.exists():
        need(gzip.decompress(path.read_bytes())==raw, "conflicting archive")
        return
    with path.open("xb") as f:
        f.write(gzip.compress(raw,compresslevel=9,mtime=0))


def validate(entry,record,field,rows):
    index = entry["index"]
    layout,keys = RUN["tasks"](entry,field)
    need(len(rows)==len(keys)==record["tasks"],"missing tasks")
    h = sha256()
    totals = Counter()
    for i,(row,key) in enumerate(zip(rows,keys)):
        saved,packet,control,output = row
        need(key==saved and re.fullmatch("[0-9a-f]{64}",packet) and control is (i==0),
             "task order or scalar control")
        stats,pairs = RUN["read"](output,layout,key[1],key[2])
        need(not pairs,"positive result requires review")
        h.update(canonical([key,packet,stats,pairs]))
        totals.update({k:stats[k] for k in RUN["KEYS"]})
    need(h.hexdigest()==record["task_sha256"] and totals==record["counts"],
         "task digest or totals")
    print("checked",index,len(rows),h.hexdigest(),flush=True)


def pack(work,archive,indices,records):
    need(not (work/"witness.json").exists(),"pending witness")
    front,pins = RUN["load"](work)
    need(pins==CHECK["PINS"], "worker inputs")
    field = RUN["L"]["Field"](59)
    content = {}
    for index in indices:
        root = work/f"orbit-{index:02d}"
        paths = sorted(root.glob("*.json"))
        rows = []
        for i,path in enumerate(paths):
            job = json.loads(path.read_bytes())
            need(path.name==f"{i:05d}.json" and job["pins"]==pins and
                 job.keys()=={"key","packet","pins","stdout","scalar_control"}
                 and canonical(job)==path.read_bytes(),"noncanonical task")
            rows.append([job[k] for k in ("key","packet","scalar_control","stdout")])
        validate(front[index],records[index],field,rows)
        content[f"orbit-{index:02d}.json.gz"] = rows
    archive.mkdir(parents=True,exist_ok=True)
    write(archive/FRONT,front)
    for name,rows in content.items():
        write(archive/name,rows)


def check(archive,records):
    front = read(archive/FRONT)
    need(RUN["W"]["summary"](front)==WORKER_SCREEN, "frontier mismatch")
    files = sorted(archive.glob("orbit-*.json.gz"))
    need(files,"empty archive")
    content = {}
    field = RUN["L"]["Field"](59)
    for path in files:
        match = re.fullmatch(r"orbit-(\d\d)\.json\.gz",path.name)
        need(match,"unexpected file")
        index = int(match[1])
        need(index in records, "orbit not covered by physical receipt")
        rows = read(path)
        validate(front[index],records[index],field,rows)
        content[index] = rows
    return front, content


def restore(work,front,content,records,packets):
    need(not work.exists() and work.parent.is_dir(),"supply an unused directory in an existing parent")
    with TemporaryDirectory(dir=work.parent) as temp:
        stage = Path(temp)/"fresh"
        stage.mkdir()
        (stage/"frontier.json").write_bytes(canonical(front))
        (stage/"screen.json").write_bytes(canonical(WORKER_SCREEN))
        data,pins = RUN["load"](stage)
        need(data==front and pins==CHECK["PINS"], "restored inputs")
        field = RUN["L"]["Field"](59)
        for index,rows in content.items():
            root = stage/f"orbit-{index:02d}"
            root.mkdir()
            for i,(key,packet,control,output) in enumerate(rows):
                job = dict(key=key,packet=packet,pins=pins,scalar_control=control,stdout=output)
                (root/f"{i:05d}.json").write_bytes(canonical(job))
            if packets:
                replay = RUN["orbit"](stage,front[index],field,None,pins,0,1)
                need(replay==records[index],"regenerated inputs")
        need(not work.exists(),"destination appeared")
        stage.rename(work)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("pack","check","restore"))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--archive",type=Path,default=HERE/"asymmetric59-checkpoint17")
    parser.add_argument("--orbits",type=int,nargs="+")
    parser.add_argument("--packets",action="store_true")
    args = parser.parse_args()
    need((args.mode=="check")==bool(args.work is None) and
         (args.mode=="pack" or not args.orbits) and (args.mode=="restore" or not args.packets),
         "wrong arguments for mode")
    data = CHECK["merge"]([HERE/"asymmetric59-weight17-results.json"])
    records = {row["index"]:row for row in data["orbits"]}
    if args.mode=="pack":
        selected = args.orbits or sorted(records)
        need(selected==sorted(set(selected)) and set(selected)<=records.keys(),"unverified orbit")
        pack(args.work,args.archive,selected,records)
    else:
        front,content = check(args.archive,records)
        if args.mode=="restore":
            restore(args.work,front,content,records,args.packets)
        print("checkpoint orbits",sorted(content),"tasks",sum(map(len,content.values())))


if __name__=="__main__":
    main()
