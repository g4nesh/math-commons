"""Audit the sparse Hermitian-unit census at 59 and both sets of small controls."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import runpy

HERE = Path(__file__).resolve().parent
GROUPS = [(7, (3, 5)), (11, (5, 7)), (59, (3, 5, 7, 9, 11, 13))]
SOURCES = ("binary-unitary-filter.cpp", "hermitian59-filter.cpp", "binary-unitary-audit.py",
           "binary-unitary-labels.py", "binary-unitary-census59.txt")
AUDIT = runpy.run_path(str(HERE / "binary-unitary-audit.py"))
recover = runpy.run_path(str(HERE / "binary-unitary-labels.py"))["recover"]
check = AUDIT["check"]


def normalized(value):
    lines = value.splitlines()
    return "\n".join(sorted(lines[:-1]) + [lines[-1]]) + "\n"


def compare(path, value):
    check(normalized(path.read_text(encoding="ascii")) == value, f"replay changed {path.name}")


def audit_labels(root, k):
    p = 59
    seen = set()
    binary = {}
    mass = retained = labeled = 0
    for cut in range(k):
        rows = (root / f"{p}-{k}-{cut}.txt").read_text().splitlines()
        fields = list(map(int, rows.pop().split()[4:]))
        _, feasible, orbits, weighted, successes, solutions, words = fields
        check(orbits*p <= weighted <= orbits*p*(p-1) and weighted % p == 0, "orbit sizes")
        mass += weighted
        retained += feasible
        found = total = 0
        for line in rows:
            _, _, _, mask, digits = line.split()
            mask = int(mask)
            sites = [x for x in range(p) if mask >> x & 1]
            dilates = {sum(1 << (i*a % p) for i in sites) for a in range(1, p)}
            check(mask == min(m for m in dilates if m & 2) and seen.isdisjoint(dilates),
                  "noncanonical or duplicate support")
            seen.update(dilates)
            rank, attempts, labels = recover(sites, AUDIT["is_unit"], p)
            check(digits in labels, "witness not recovered")
            found += len(labels)
            total += 3 * p * len(dilates) * len(labels)
            if "0"*k in labels:
                full = (1 << p) - 1
                representative = min(((m << b) & full) | (m >> (p-b))
                                     for m in dilates for b in range(p))
                binary[representative] = len(dilates)
            print(f"cut={cut} mask={mask} rank={rank} candidates={attempts} labels={sorted(labels)}")
        check((len(rows), found, total) == (successes, solutions, words), "label counts")
        labeled += total
    # Each centered support has either k or k-1 nonzero sites available as anchors.
    check((k-1)*mass <= p*(p-1)*retained <= k*mass, "anchor multiplicities")
    census = (HERE / "binary-unitary-census59.txt").read_text().splitlines()
    expected = {int(r[3]): int(r[5]) for r in map(str.split, census)
                if r[:2] == ["minimum", str(k)]}
    check(binary == expected, "binary census disagreement")
    check(labeled == 3*p*sum(binary.values()) == (41064 if k == 13 else 0),
          "expected only the binary classes and their scalar multiples")
    print(f"k={k} retained={retained} labeled supports after singleton filter={mass} "
          f"units={labeled} binary up to scalar={3*p*sum(binary.values())}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--linear", type=Path, help="outputs from hermitian59-filter.cpp")
    parser.add_argument("--original", type=Path, help="outputs from binary-unitary-filter.cpp")
    parser.add_argument("--write", action="store_true", help="create receipt from linear outputs")
    args = parser.parse_args()
    if args.write and not args.linear:
        parser.error("--write requires --linear")
    pins = {f: sha256((HERE / f).read_bytes()).hexdigest() for f in SOURCES}
    data = {"schema": 1, "sha256": pins, "cuts": {}}
    if not args.write:
        saved = json.loads(args.receipt.read_bytes())
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for p, weights in GROUPS:
            for k in weights:
                for cut in range(k):
                    name = f"{p}-{k}-{cut}.txt"
                    value = (normalized((args.linear / name).read_text(encoding="ascii"))
                             if args.write else saved["cuts"][name])
                    check(value == normalized(value), "noncanonical cut")
                    if args.linear and not args.write:
                        compare(args.linear / name, value)
                    if args.original:
                        compare(args.original / name, value)
                    data["cuts"][name] = value
                    (root / name).write_text(value, encoding="ascii")
                AUDIT["audit_group"](root, p, k, True)
                if p == 59:
                    audit_labels(root, k)
    stream = sha256()
    for name, value in sorted(data["cuts"].items()):
        stream.update((name+"\n"+value).encode("ascii"))
    check(len(data["cuts"]) == 68 and
          stream.hexdigest() == "d6f560103f41e436121a47c77ae7539aa2cf8ef4c4990406c970b333c14ac3fa",
          "full cut stream from the two traversals")
    if args.write:
        with args.receipt.open("x") as f:
            json.dump(data, f, indent=2)
            f.write("\n")
    else:
        check(saved == data, "incorrect source digest, schema or cut set")


if __name__ == "__main__":
    main()
