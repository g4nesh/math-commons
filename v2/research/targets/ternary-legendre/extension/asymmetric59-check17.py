"""Check the weight-17 screen and two full phase controls against the archived receipt."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"asymmetric59-run17.py"))
W, L, require = R["W"], R["L"], R["require"]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path,help="freshly regenerated frontier and screen directory")
    parser.add_argument("--binary",type=Path,help="also rerun the scalar and cyclic phase enumerations")
    args = parser.parse_args()
    data = json.loads((HERE/"asymmetric59-weight17-screen.json").read_text())
    pilots = data.pop("pilots")
    frontier,_ = R["load"](args.work)
    require(W["summary"](frontier) == data, "arithmetic screen or per-orientation digest")
    projected = runpy.run_path(str(HERE/"primitive-zero-extended18.py"))
    masks = sorted(k for k,v in projected["recover"]().items() if v == (17,10266))
    field = L["Field"](59)
    totals = Counter()
    for i,entry in enumerate(frontier):
        require(tuple(entry["planes"]) == masks[i] and entry["index"] == i, "catalog order")
        require(entry["orientations"] == 7592 and
                entry["power"] + entry["divisors"] + entry["tasks"] == 7592, "screen counts")
        require(entry["remaining"] == len(entry["signs"]) == entry["tasks"], "one deficit per sign")
        require(entry["signs"] == sorted(set(entry["signs"])), "repeated sign")
        totals[entry["rank"]] += entry["tasks"]
    require(totals == {83:33208,84:37990}, "rank totals")
    require([r["key"][0] for r in pilots] == [0,3], "both traversal controls")
    with TemporaryDirectory() as d:
        packet = Path(d)/"packet"
        for record in pilots:
            i,sign,deficit = record["key"]
            layout = W["layout_check"](field,masks[i])
            require(record["pins"] == {"catalog":W["CATALOG"]} and record["scalar_control"],
                    "control inputs")
            require(sign == frontier[i]["signs"][0] and
                    list(R["S"]["legal_deficits"](layout,sign)) == [deficit], "pilot orientation")
            prepared = layout.prepare(sign,deficit)
            require(prepared["common"] == [14]*3 and not prepared["zero"], "pilot source")
            L["save_packet"](prepared,packet,cyclic=True)
            require(W["digest"](packet) == record["packet"], "changed pilot packet")
            result = R["read"](record["stdout"],layout,sign,deficit)
            require(not result[1], "review exact pair")
            if args.binary:
                for extra in ([],["--cyclic"]):
                    stdout = subprocess.check_output([args.binary.resolve(),packet,*extra],text=True)
                    require(R["read"](stdout,layout,sign,deficit) == result, "phase traversal mismatch")
            print("pilot",record["key"],result[0])
    print("arithmetic counts",data["totals"])


if __name__ == "__main__":
    main()
