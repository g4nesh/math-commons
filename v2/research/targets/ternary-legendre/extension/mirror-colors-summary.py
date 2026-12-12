"""Check a period receipt, optionally resolving the direct witness-free controls."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
AUDIT = runpy.run_path(str(HERE/"mirror-colors-audit.py"))
FULL = AUDIT["FULL"]
need, dump = FULL["need"], FULL["dump"]


def check(receipt, audit=None, replay=False):
    data = json.loads(receipt.read_bytes())
    p, records = data["period"], data["rows"]
    config = dict(schema=1,step=FULL["STEP"],sources=FULL["sources"]())
    need(data["config"]==config and records, "receipt configuration")
    rows = FULL["inventory"](p)
    supports = [r["support"] for r in records]
    need(supports==[r["support"] for r in rows if r["support"] in supports], "support order")
    if audit:
        controls = json.loads(audit.read_bytes())
        pins = {**FULL["sources"](),"mirror-colors-audit.py":FULL["digest"](HERE/"mirror-colors-audit.py")}
        need(controls["schema"]==1 and controls["period"]==p and controls["sources"]==pins and
             [r["support"] for r in controls["rows"]]==supports, "direct controls")
    else:
        need(not replay, "direct control receipt needed")
    totals = []
    colors = 0
    h = (p+1)//3
    for i,record in enumerate(records):
        u = record["support"]
        row = next(r for r in rows if r["support"]==u)
        totals.append(FULL["validate"](p,row,record))
        colors += sum(row["weights"][h-1:h+1])
        if audit:
            direct = controls["rows"][i]["controls"]
            need([x["color"].bit_count() for x in direct]==[h-1,h], "sample sizes")
            checker = FULL["Audit"](p,u)
            for obj in direct:
                e = obj["color"]
                need(0<e<checker.ring.all and checker.ring.fixed(e) and
                     checker.index(e)==obj["index"] and obj["counts"][3]>0, "sample masks")
                if replay:
                    counts,lifts = AUDIT["direct"](checker.ring,e)
                    need(any(min(c.bit_count(),p-e.bit_count()-c.bit_count())>12 for c,_ in lifts),
                         "no large-block control")
                    need(counts==obj["counts"] and obj["sha256"]==
                         sha256(dump(sorted(lifts)).encode()).hexdigest(), "joint elimination")
        print(p,u,*totals[-1],flush=True)
    print(p,"supports",len(records),"of",len(rows),"fixed colors",colors,
          "totals",*(sum(col) for col in zip(*totals)),flush=True)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("--audit",type=Path)
    parser.add_argument("--replay",action="store_true")
    args = parser.parse_args()
    check(args.receipt,args.audit,args.replay)
