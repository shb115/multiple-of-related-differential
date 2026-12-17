# Small-AES quartet deduplication check

These three programs are copies of `../5r_small_AES/count_quartets_nz{2,1,0}.c` with scratch instrumentation. Their original count `M_q` counts a quartet once for each inverse diagonal on which both pairs collide, after dividing the raw count by two for the base/partner pair roles. For every hit, the added code sorts the four plaintext indices, packs them as one 64-bit key, and counts distinct keys across all four inverse diagonals as `N_q`. Output lines have the form `TRIAL,index,M_q,N_q,M_q_minus_N_q,raw_hits`.

The unchanged `small_aes.c` and `small_aes.h` are copied here so the check compiles independently. The shared RNG header is `../common/rmd_random.h`. The original programs and stored results were not overwritten.

On Linux or WSL, from this directory:

```sh
make
mkdir -p ../../Results/5r_small_AES_dedup/logs
for r in 5 10; do
  for z in 2 1 0; do
    ./count_quartets_nz${z} "$r" 1000 42 \
      > "../../Results/5r_small_AES_dedup/logs/${r}r_nz${z}.txt"
  done
done
python3 collect_results.py ../../Results/5r_small_AES_dedup/logs ../../Results/5r_small_AES_dedup
```

The parser checks 1000 consecutive trial indices, `raw_hits = 2 M_q`, and the original frequency histograms. Its `trial_counts.csv` has all 6000 trials; `summary.csv` reports totals. In the seed-42 experiments for 5 and 10 rounds, each of the six `(rounds, n_z)` settings had `M_q-N_q = 0` in all 1000 trials. This equality is an empirical observation for these runs, not a general proof that a quartet can never satisfy more than one inverse diagonal.
