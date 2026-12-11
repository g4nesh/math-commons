"""Recover all Hermitian-unit labelings on each reported weight-13 support."""
import argparse
from itertools import product
import json
from pathlib import Path
import runpy


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def echelon(rows, n):
    """Reduced row echelon form over F_3; also record pivot coordinates."""
    rows = [[x % 3 for x in row] for row in rows]
    pivots = []
    for col in range(n):
        i = len(pivots)
        selected = next((j for j in range(i, len(rows)) if rows[j][col]), None)
        if selected is None:
            continue
        rows[i], rows[selected] = rows[selected], rows[i]
        scale = rows[i][col]
        rows[i] = [(x * scale) % 3 for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[col]:
                rows[j] = [(x - row[col] * y) % 3 for x, y in zip(row, rows[i])]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def recover(sites, is_unit, p=53):
    k = len(sites)
    pairs = [[] for _ in range(p)]
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            pairs[(x - y) % p].append((i, j))
    equations = []
    for edges in pairs[1:]:
        if len(edges) == 2:
            (i, j), (a, b) = edges
            row = [0] * k
            for t, change in ((i, 1), (j, -1), (a, -1), (b, 1)):
                row[t] += change
            equations.append(row)
    # The constant vectors solve all lag equations. Fix the first digit to 0.
    rows, pivots = echelon([*equations, [1] + [0] * (k - 1)], k)
    free = sorted(set(range(k)).difference(pivots))
    solutions = set()
    for values in product(range(3), repeat=len(free)):
        phase = [0] * k
        for j, value in zip(free, values):
            phase[j] = value
        for col, row in zip(pivots, rows):
            phase[col] = -sum(row[j] * phase[j] for j in free) % 3
        word = [0] * p
        for s, digit in zip(sites, phase):
            word[s] = 1 + digit
        if is_unit(word):
            solutions.add(''.join(map(str, phase)))
    return len(pivots) - 1, 3**len(free), solutions


def raw_cuts(path, ext):
    if path.is_dir():
        return {f.name: f.read_text(encoding='ascii') for f in path.glob('53-13-*.txt')}
    portable = runpy.run_path(str(ext / 'binary-unitary-receipt.py'))
    rows, pin = portable['base_files'](ext)
    obj = json.loads(path.read_bytes())
    new = obj.pop('cuts')
    need(obj == {'schema': 1, 'base_sha256': portable['BASE'], 'producer_sha256': pin} and
         set(new) == set(portable['NEW']), 'continuation identity or cut set')
    return {**rows, **new}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cuts', type=Path, help='restored unit-filters directory or full portable receipt')
    parser.add_argument('--require-complete', action='store_true')
    parser.add_argument('--audit', type=Path,
                        default=Path(__file__).resolve().with_name('binary-unitary-audit.py'))
    args = parser.parse_args()
    is_unit = runpy.run_path(str(args.audit))['is_unit']
    seen = set()
    evidence = set()
    total_words = 0
    total_supports = 0
    data = raw_cuts(args.cuts, args.audit.resolve().parent)
    for cut in range(13):
        name = f'53-13-{cut}.txt'
        if name not in data:
            need(not args.require_complete, f'missing cut {cut}')
            continue
        seen.add(cut)
        lines = data[name].splitlines()
        summary = lines.pop().split()
        need(len(summary) == 11 and summary[:4] == ['cut', '53', '13', str(cut)],
             f'cut {cut} header')
        count, expected_normalized, expected_words = map(int, summary[-3:])
        need(count == len(lines), 'number of successful supports')
        normalized = words = 0
        for line in lines:
            tag, p, k, mask, witness = line.split()
            mask = int(mask)
            need((tag, p, k) == ('unit', '53', '13') and 0 < mask < 2**53,
                 'unit header')
            sites = tuple(j for j in range(53) if (mask >> j) & 1)
            need(len(sites) == 13 and 1 in sites and sum(sites) % 53 == 0 and
                 sum(i < 26 and i != 1 for i in sites) == cut, 'centered anchored cut')
            dilates = {tuple(sorted(x * a % 53 for x in sites)) for a in range(1, 53)}
            need(evidence.isdisjoint(dilates), 'repeated affine support orbit')
            evidence.update(dilates)
            rank, candidates, found = recover(sites, is_unit)
            need(witness in found, 'producer witness failed direct verification')
            normalized += len(found)
            words += 3 * 53 * len(dilates) * len(found)
            total_supports += 1
            print(f'cut={cut} mask={mask} rank={rank} candidates={candidates} '
                  f'stabilizer={52 // len(dilates)} solutions={sorted(found)}')
        need((normalized, words) == (expected_normalized, expected_words),
             f'normalized or labeled count mismatch in cut {cut}')
        total_words += words
    need(seen, 'no completed cuts')
    print(f'{len(seen)}/13 cuts, {total_supports} support orbits, {total_words} labeled units')


if __name__ == '__main__':
    main()
