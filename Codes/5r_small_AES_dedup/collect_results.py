"""Convert six instrumented stdout logs to per-trial and summary CSVs."""

from collections import Counter
from pathlib import Path
import csv
import re
import sys

def main(log_dir: Path, results_dir: Path) -> None:
    results_dir.mkdir(parents=True, exist_ok=True)
    rows, summaries = [], []
    for rounds in (5, 10):
        for nz in (2, 1, 0):
            path = log_dir / f'{rounds}r_nz{nz}.txt'
            lines = path.read_text().splitlines()
            trial_rows = []
            for line in lines:
                if line.startswith('TRIAL,'):
                    values = line.split(',')
                    assert len(values) == 6, line
                    _, trial, mq, nq, correction, raw_hits = values
                    trial, mq, nq, correction, raw_hits = map(int, (trial, mq, nq, correction, raw_hits))
                    assert mq - nq == correction and raw_hits == 2 * mq
                    trial_rows.append((rounds, nz, trial, mq, nq, correction, raw_hits))
            assert len(trial_rows) == 1000
            assert [row[2] for row in trial_rows] == list(range(1000))
            original = path.parents[1] / '5r_small_AES' / f'{rounds}r_nz{nz}.txt'
            if original.exists():
                stored = {int(k): int(v) for k, v in re.findall(
                    r'Count\s+(\d+)\s+:\s+(\d+)\s+times', original.read_text())}
                assert Counter(row[3] for row in trial_rows) == stored
            rows.extend(trial_rows)
            summaries.append((rounds, nz, 1000,
                              sum(row[3] for row in trial_rows),
                              sum(row[4] for row in trial_rows),
                              sum(row[5] for row in trial_rows),
                              sum(row[5] > 0 for row in trial_rows)))

    with (results_dir / 'trial_counts.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['rounds', 'n_z', 'trial', 'M_q', 'N_q', 'M_q_minus_N_q', 'raw_hits'])
        writer.writerows(rows)
    with (results_dir / 'summary.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['rounds', 'n_z', 'trials', 'sum_M_q', 'sum_N_q',
                         'sum_correction', 'positive_correction_trials'])
        writer.writerows(summaries)

if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
