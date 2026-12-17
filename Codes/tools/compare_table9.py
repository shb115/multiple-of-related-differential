#!/usr/bin/env python3
"""Validate the 5-round Table 9 replay, compare with the original three
pairings trial for trial, and report measured and predicted success rates,
estimated costs and random-permutation false-positive probabilities as CSV.

Inputs are separate from combined/. A replay file can contain any number
of complete chunks. An incomplete, duplicate, or mismatched run is rejected.
"""
import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from aggregate_combined import read_chunk

ROOT = Path(__file__).resolve().parents[2] / 'Results' / '5r_AES_distinguishers'
GROUPS = ('s2605','s2633','s2671','s2702','s2720','s2760','s2780','s2800','s2830')
HEADER = re.compile(
    r'# cp_table9_four (s\d+) s0=(\d+) s1=(\d+) s2=(\d+) '
    r'rounds=5 seed=42 t_start=(\d+) trials=(\d+)')
COLUMNS = ('group','trials','nz1_0_10','nz1_5_15','nz0','nz2','union3',
           'overlap_with_nz2','added','union4','p_nz2','p_union3','p_union4','gain_pp',
           'plaintexts','log2_time_E','fp3_est','fp4_est','log2_fp3','log2_fp4',
           'expected_extra_partner_checks','pred_nz1_0_10','pred_nz1_5_15',
           'pred_nz0','pred_nz2','pred_union3','pred_union4')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def baseline():
    """Check the original chunks, including completed prefixes of resumed jobs."""
    old, grids = {}, {}
    for group in GROUPS:
        n = 1000 if group == 's2633' else 300
        for path in sorted((ROOT/'combined').glob(group+'_t*.txt')):
            first = int(path.stem.split('_t')[-1])
            hdr, trials, _ = read_chunk(str(path), first)
            args = hdr[1]
            grid = tuple(map(int, args[1:4]))
            require(args[6]=='5' and args[8]=='42' and grid == grids.setdefault(group, grid),
                    str(path)+': unexpected grid, seed or round count')
            for t,row in trials.items():
                key = group,t
                require(key not in old and 0 <= t < n, f'{key}: duplicate or out of range')
                old[key] = row
        require(all((group,t) in old for t in range(n)), group+': incomplete baseline')
    return old,grids


def match(files, complete=True, reference=None):
    old, grids = baseline() if reference is None else reference
    replay = {}
    for path in files:
        with Path(path).open(encoding='ascii') as f:
            for line in f:
                h = HEADER.fullmatch(line.strip())
                require(h is not None, f'{path}: invalid header {line!r}')
                g = h[1]
                grid = tuple(map(int,h.groups()[1:4]))
                start, n = int(h[5]),int(h[6])
                require(g in grids and grid==grids[g] and n>0, f'{path}: invalid run {g}')
                for t in range(start,start+n):
                    key = g,t
                    fields = f.readline().split()
                    require(len(fields)==14 and fields[0]=='T' and int(fields[1])==t,
                            f'{path}: expected {key} and 12 counters')
                    row = tuple(map(int,fields[2:]))
                    require(key not in replay and key in old, f'{key}: duplicate or unknown trial')
                    require(row[:10]==old[key], f'{key}: original counters differ {row[:10]} vs {old[key]}')
                    require(min(row)>=0 and row[11]==2*row[10], f'{key}: bad count')
                    replay[key]=row
    if complete:
        require(old.keys()==replay.keys(), f'Expected all {len(old)} trials, got {len(replay)}')
    return replay


def estimates(grid):
    """Tables 1 and 9. These estimates use the grid, not measured success rates."""
    joint, s5, s15 = grid
    n = joint * s5 * s15
    # Each choice of two values per factor gives two candidates for n_z=0.
    nz0 = 2 * math.comb(joint, 2) * math.comb(s5, 2) * math.comb(s15, 2)
    # For either n_z=1 test and for n_z=2, both joint cells must differ.
    eligible = nz0 * (255 ** 2 / (2 ** 16 - 1))
    # Four possible inverse diagonals. Each of two pairs must collide.
    fp3 = -math.expm1(-(nz0 + 2 * eligible) * 2 ** -62)
    fp4 = -math.expm1(-(nz0 + 3 * eligible) * 2 ** -62)
    # Section 4.1 counts encryption and table construction for both unions.
    # A full scan also checks each eligible colliding pair against its partner.
    # Either pair can come first on each of the four inverse diagonals.
    extra = 2 * 4 * eligible * 2 ** -32
    return (n, f'{math.log2(1.8 * n):.9f}', f'{fp3:.12f}', f'{fp4:.12f}',
            f'{math.log2(fp3):.9f}', f'{math.log2(fp4):.9f}', f'{extra:.3f}')


def table9_predictions():
    """Use the same product sampling and Case 2 grouping as cpoisson_model.py."""
    path = Path(__file__).resolve().parents[1] / 'model' / 'data' / 'cpoisson_results.json'
    model = json.loads(path.read_text(encoding='utf8'))
    nz2 = model['constants']['2']
    by_grid = {}
    for row in model['configs']:
        grid = tuple(row['grid'])
        # Cells 5 and 15 are sampled independently in Table 9, including n_z=2.
        q = math.prod(math.comb(s, 2) / math.comb(n, 2)
                      for s, n in zip(grid, (65536, 256, 256)))
        require(len(grid) == 3 and math.isclose(q, row['q'], rel_tol=1e-12),
                f'{grid}: unexpected retention probability')
        rate = nz2['mu_b'] * -math.expm1(-nz2['k'] * q)
        for weight, mean in nz2['eps_by_m'].items():
            m = int(weight)
            size = 2 ** (m - 1) * 256 ** (4 - m)
            rate += mean / size * -math.expm1(-size * q)
        fourth = -math.expm1(-rate)
        three = row['P_abc']
        # The independence assumption is used only for the predicted unions.
        four = 1 - (1 - three) * (1 - fourth)
        values = (row['P_a'], row['P_c'], row['P_b'], fourth, three, four)
        require(grid not in by_grid and all(0 <= p <= 1 for p in values),
                f'{grid}: duplicate grid or invalid probability')
        by_grid[grid] = tuple(f'{p:.12f}' for p in values)
    return by_grid


def summarize(replay, grids=None):
    predictions = table9_predictions()
    if grids is None:
        grids = baseline()[1]
    for g in GROUPS:
        rows = [v for (group,t),v in replay.items() if group==g]
        if not rows:
            continue
        n = len(rows)
        a,c,b,d = (sum(row[i]>0 for row in rows) for i in (0,2,1,10))
        three = sum(any(row[:3]) for row in rows)
        both = sum(any(row[:3]) and row[10]>0 for row in rows)
        added = sum(not any(row[:3]) and row[10]>0 for row in rows)
        four = sum(any(row[:3]) or row[10]>0 for row in rows)
        require(three+added==four and both+added==d, g+': inconsistent union')
        yield (g,n,a,c,b,d,three,both,added,four, f'{d/n:.6f}',
               f'{three/n:.6f}',f'{four/n:.6f}',f'{100*added/n:.6f}', *estimates(grids[g]),
               *predictions[grids[g]])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',nargs='?',type=Path,default=ROOT/'combined_four')
    args = parser.parse_args()
    reference = baseline()
    matched = match(sorted(args.directory.glob('*.txt')), reference=reference)
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(COLUMNS)
    writer.writerows(summarize(matched, reference[1]))
