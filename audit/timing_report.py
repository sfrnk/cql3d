#!/usr/bin/env python3
"""Summarize <mnemonic>_timing.csv files written by timers.f.

usage: timing_report.py FILE.csv [FILE2.csv ...] [--min PERCENT]

For each timer: calls, exclusive seconds (min / mean / max over ranks),
share of the run, flops and GF/s of the ranks that did the work, and the
peak memory per rank. The last lines check that exclusive times add up to the run time on every rank.
"""
import argparse, csv
from collections import defaultdict

p = argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('files', nargs='+')
p.add_argument('--min', type=float, default=0.1,
               help='hide timers below this %% of the run on every rank')
a = p.parse_args()

for name in a.files:
    rows = defaultdict(dict)
    bad, mem = {}, {}
    with open(name) as f:
        for r in csv.DictReader(f):
            rank = int(r['rank'])
            rows[r['timer']][rank] = [float(r[c]) for c in
                                      ('calls', 'inclusive_s', 'exclusive_s', 'flops')]
            bad[rank] = int(r['mismatches'])
            mem[rank] = float(r.get('peak_gb') or 0)
    ranks = sorted(rows['total'])
    total = {k: rows['total'][k][1] for k in ranks}
    wall = max(total.values())
    print(f'\n{name}: {len(ranks)} rank(s), {wall:.3f} s, '
          f'peak memory per rank {min(mem.values()):.2f}-{max(mem.values()):.2f} GB, '
          f'sum {sum(mem.values()):.2f} GB')
    print(f'{"timer":10s} {"calls":>9s} {"min s":>9s} {"mean s":>9s} {"max s":>9s}'
          f' {"% mean":>7s} {"Gflop":>9s} {"GF/s":>7s}')
    table = []
    for t, d in rows.items():
        ex = [d.get(k, [0, 0, 0, 0])[2] for k in ranks]
        fl = sum(v[3] for v in d.values())
        busy = sum(v[2] for v in d.values() if v[3] > 0)
        table.append((sum(ex)/len(ex), t, max(v[0] for v in d.values()), min(ex), max(ex), fl, busy))
    for mean, t, calls, lo, hi, fl, busy in sorted(table, reverse=True):
        if 100*hi/wall < a.min:
            continue
        rate = f'{fl/busy/1e9:7.2f}' if fl and busy else ' '*7
        gf = f'{fl/1e9:9.2f}' if fl else ' '*9
        print(f'{t:10s} {calls:9.0f} {lo:9.3f} {mean:9.3f} {hi:9.3f} {100*mean/wall:7.2f} {gf} {rate}')
    err = max(abs(sum(d[k][2] for d in rows.values() if k in d)/total[k] - 1) for k in ranks)
    print(f'exclusive times add up to the total within {100*err:.4f}%;'
          f' start/stop mismatches: {sum(bad.values())}')
