"""Test all phases v^177=1 for equal deficits and 19 asymmetric changes at 59."""
from argparse import ArgumentParser
from collections import Counter
from functools import reduce
from math import gcd
from operator import xor
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "asymmetric59-rank19.py"))
need = R["need"]
KEYS = ("tasks", "consistent", "nonzero", "balanced")
EXPECTED = {1:(1768320,25821,1,1), 3:(3536640,0,0,0),
            59:(102562560,373274,4,0), 177:(205125120,744935,9,0)}


def positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def bitplanes(signs):
    # Parallelism across signs, one bit per orientation.
    data = [bytearray((len(signs)+7)//8) for _ in range(19)]
    for i, n in enumerate(signs):
        for j in positions(n):
            data[j][i//8] |= 1 << (i%8)
    return [int.from_bytes(b, "little") for b in data]


def torsion(f):
    phases = []
    for k in range(3):
        rot = f.power(f.omega, k)
        for j in range(59):
            u = f.mul(rot, 1 << j)
            order = 177 // gcd(177, 3*j + 59*k)
            need(f.power(u, order) == 1 and
                 all(order % p or f.power(u, order//p) != 1 for p in (3,59)), "phase order")
            phases.append((u,order))
    need(len(set(v for v,_ in phases)) == 177, "torsion coverage")
    return phases


def physical(lay, lift, neg, deficit, v, bits):
    t = [-1]*59
    for k, i in enumerate(lay.outside):
        t[i] = ((bits >> (2*k)) & 3)-1
        need(t[i] >= 0, "nonzero filter")
    x, y, a = t[:], t[:], [-1]*59
    for k, i in enumerate(lay.support):
        n = (neg >> k) & 1
        x[i], y[i] = (lay.m[i]+1+n)%3, (lay.m[i]+2-n)%3
        if n:
            a[i] = lay.m[i]
    f, planes = lay.f, lift["planes"]
    source = lay.half ^ f.evaluate(planes(a), 1)
    need(source and f.evaluate(planes(t), 1) == lay.half ^ f.mul(source, v), "first equation")
    need(lay.trace(f.evaluate(planes(t), 2) ^ f.evaluate(planes(a), 2)) == 0, "second equation")
    need(reduce(xor, (z+1 for z in t)) == deficit+1, "principal equation")
    if any(row.count(c) != 20 - (c == deficit) for row in (x,y) for c in range(3)):
        return False
    lags = [Counter((row[(j+s)%59]-row[j])%3 for row in (x,y) for j in range(59))
            for s in range(1,59)]
    if all(counts == {0:38,1:40,2:40} for counts in lags):
        raise RuntimeError(("pair for review", lay.mask, neg, deficit, v, x, y))
    need((lay.mask, neg, deficit, v, bits) ==
         ((34777074320,147563428620543000),481076,1,1,724108345968564322871663),
         "balanced control")
    need(lags[0] == {0:46,1:36,2:36} and not any(f.evaluate(planes(w),1) for w in (x,y)),
         "singular lag control")
    return True


def reference(packet, phase, basis):
    # Re-evaluate a single packet in the phase generator basis.
    index, rem = basis.reduce(phase)
    need(not rem, "phase coordinates")
    x, y = packet["table"][0]
    for i in positions(index):
        a, b = packet["table"][i+1]
        x ^= a
        y ^= b
    if x >> 40:
        return False, False
    choices = [(x,y)]
    for a, b in packet["kernel"]:
        choices += [(u^a,w^b) for u,w in choices]
    return True, any((u|w) == (1 << 40)-1 for u,w in choices)


def check(lay, lift, phases, basis):
    f = lay.f
    signs = R["orientations"]([lay.m[j] for j in lay.support])
    allbits = (1 << len(signs))-1
    inputs = bitplanes(signs)
    supported = [(lay.mask[0] & (1 << i), lay.mask[1] & (1 << i)) for i in lay.support]
    first = [f.evaluate(t, 1) for t in supported]
    trace = [lay.trace(f.evaluate(t, 2)) << 58 for t in supported]
    need(R["rank"](first + [lay.half]) == 19, "half outside supported span")
    options = [0]
    for k in lay.system.kernel:
        options += [w^k for w in options]
    controls = {(j,d): lay.prepare(signs[j], d) for j in (0,len(signs)-1) for d in range(3)}
    total = {k:Counter() for k in (1,3,59,177)}
    for phase,order in phases:
        # Each column is the packed solution and residual for one sign variable.
        def solve(rhs):
            w, r = lay.system.reduce(rhs)
            need(r < 1 << 58, "incompatible offsets")
            return w | (r << 80)
        columns = [solve(f.mul(phase, x) ^ y) for x,y in zip(first, trace)]
        output = [0]*138
        for mask, col in zip(inputs,columns):
            for i in positions(col):
                output[i] ^= mask
        for d in range(3):
            row = total[order]
            row["tasks"] += len(signs)
            base = solve(lay.half ^ f.mul(phase, lay.half) ^ ((d+1) << 116))
            ok = allbits
            for i in range(80,138):
                ok &= output[i] if base & (1 << i) else ~output[i]
            row["consistent"] += ok.bit_count()
            alive = 0
            for choice in options:
                offset = base ^ choice
                flags = ok
                for j in range(0,80,2):
                    if not flags:
                        break
                    a = ~output[j] if offset & (1 << j) else output[j]
                    b = ~output[j+1] if offset & (2 << j) else output[j+1]
                    flags &= a | b
                alive |= flags
                row["nonzero"] += flags.bit_count()
                for i in positions(flags):
                    t = reduce(xor, (columns[j] for j in positions(signs[i])), offset)
                    need(t < 1 << 80, "residual")
                    row["balanced"] += physical(lay, lift, signs[i], d, phase, t)
            for i in (0,len(signs)-1):
                result = bool(ok & (1 << i)), bool(alive & (1 << i))
                need(reference(controls[i,d], phase, basis) == result, "packet control")
    return total


def main(folder):
    masks, _, lift = R["inputs"](folder)
    f = lift["Field"](59)
    basis = lift["LinearMap"](f.powers[:-1])
    phases = torsion(f)
    total = {k:Counter() for k in (1,3,59,177)}
    for i,m in enumerate(masks):
        row = check(lift["Layout"](f,m), lift, phases, basis)
        for k, counts in row.items():
            total[k].update(counts)
        print(i, *[sum(r[key] for r in row.values()) for key in ("consistent","nonzero","balanced")],
              flush=True)
    for k,row in total.items():
        need(tuple(row[key] for key in KEYS) == EXPECTED[k], "unexpected counts")
        print("order", k, *[row[key] for key in KEYS], flush=True)
    need(f.order == 177 * 3033169, "order factorization")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extension", type=Path, default=HERE)
    main(parser.parse_args().extension)
