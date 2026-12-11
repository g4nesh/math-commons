"""Check completed weight-17 orbit receipts and merge disjoint runs for comparison."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import re

HERE = Path(__file__).resolve().parent
SCREEN = json.loads((HERE/"asymmetric59-weight17-screen.json").read_bytes())
SOURCES = ["asymmetric59-"+suffix for suffix in
           ("lift.cpp", "lift.py", "sweep.py", "weight17.py", "run17.py")]
PINS = {name: sha256((HERE/name).read_bytes()).hexdigest() for name in SOURCES}
PINS["frontier"] = SCREEN["frontier_sha256"]


def require(value, why):
    if not value:
        raise ValueError(why)


def merge(paths):
    tasks = {}
    totals = Counter()
    for path in paths:
        data = json.loads(path.read_bytes())
        require(data.keys() == {"pins", "orbits"} and data["pins"] == PINS, "worker or frontier")
        indices = [r["index"] for r in data["orbits"]]
        require(indices and indices == sorted(set(indices)), "orbit ordering")
        for row in data["orbits"]:
            require(row.keys() == {"index", "tasks", "counts", "task_sha256"} and
                    re.fullmatch("[a-f0-9]{64}", row["task_sha256"]), "orbit record")
            i = row["index"]
            require(type(i) is int and 0 <= i < 26 and i not in tasks, "orbit index")
            spec = SCREEN["orbits"][i]
            require(i == spec["index"] and row["tasks"] == spec["tasks"] == spec["remaining"]
                    and spec["power"] + spec["divisors"] + row["tasks"] == 7592, "task coverage")
            counts = row["counts"]
            require(counts.keys() == {"phases", "consistent", "nonzero", "balanced", "exact"}
                    and all(type(v) is int for v in counts.values()), "counter fields")
            kernel = 1 << (84-spec["rank"])
            require(counts["phases"] == ((1 << 29)+1)*row["tasks"] and
                    0 == counts["exact"] <= counts["balanced"] <= counts["nonzero"] <=
                    kernel*counts["consistent"] <= kernel*counts["phases"], "incomplete or positive run")
            totals.update(counts)
            tasks[i] = row
    done = sum(r["tasks"] for r in tasks.values())
    require(len(tasks) < 26 or done == 71198, "full task total")
    print("orbits", sorted(tasks))
    print(f"{done}/71198 tasks verified in complete orbits. {71198-done} outside this receipt.")
    print(dict(sorted(totals.items())))
    return {"pins": PINS, "orbits": [tasks[i] for i in sorted(tasks)]}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", nargs="+", type=Path, help="one or more worker --verify outputs")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--write", type=Path)
    output.add_argument("--compare", type=Path)
    args = parser.parse_args()
    combined = merge(args.results)
    if args.compare:
        require(combined == json.loads(args.compare.read_bytes()), "replayed task digests or totals")
    if args.write:
        with args.write.open("x") as f:
            json.dump(combined, f, indent=2, sort_keys=True)
            f.write("\n")


if __name__ == "__main__":
    main()
