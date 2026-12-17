# Exact quartet and Case-1 bundle counts for the 700 full-structure AES trials

The original `count_quartets_nz2.c` output is a **collision count over inverse diagonals**
`M_q`: it sums over four ciphertext inverse diagonals and divides by two for
the two enumerations of each pairing. A quartet satisfying more than one
inverse-diagonal condition contributes more than once. Thus `M_q >= N_q`,
where `N_q` is the distinct valid-quartet count in the paper.

For the 5-round raw file, exactly six structures have `M_q >= 65,536`.
The other 694 have `M_q < 65,536`, so none can contain a Case-1 bundle. The
six larger values are all below `131,072`, so each can contain at most one
Case-1 bundle. The separate witness search found one verified Case-1 quartet
in each of these six structures. Therefore the **exact** bundle count is
`A=1` in the six trials below, `A=0` in each of the other 694, and
`sum(A)=6` across all 700 structures.

| Zero-based trial | Raw `M_q` | Inverse diagonal | Witness indices `(P0,P1,P2,P3)` | Exact `A` |
| ---: | ---: | ---: | --- | ---: |
| 195 | 65,536 | 2 | `a921214b,26ea83f1,a92183f1,26ea214b` | 1 |
| 330 | 65,536 | 0 | `c973d54c,f2bad452,c973d452,f2bad54c` | 1 |
| 344 | 65,536 | 0 | `fc9cab57,4f22be7e,fc9cbe7e,4f22ab57` | 1 |
| 354 | 65,544 | 0 | `914ec687,f67105d9,914e05d9,f671c687` | 1 |
| 618 | 65,536 | 2 | `aa728e2f,18bbd050,aa72d050,18bb8e2f` | 1 |
| 660 | 65,536 | 2 | `e72740a2,bfe15d48,e7275d48,bfe140a2` | 1 |

Each witness log line gives four 32-bit plaintext indices, the two ciphertext
pair collision values on the indicated inverse diagonal, and the number of
inactive bytes in column 0 at the second-round input `X2`. The program
recreates the key and base plaintext from the original trial seed and checks
the bytewise mixture condition at `X2`. The full indices and trial keys are
in [the run log](../../Codes/5r_AES_N32/case1_witness_nz2_2p25.log).
The base and partner pair values may differ from each other; within each
pair, the two ciphertexts have the same value on that inverse diagonal.

To reproduce from `Codes/5r_AES_N32` on a CPU supporting AES-NI:

```sh
gcc -O3 -maes -msse2 -fopenmp find_case1_witness_nz2.c -o find_case1_witness_nz2.exe
./find_case1_witness_nz2.exe 25 195 330 344 354 618 660
```

This samples `2^25` distinct indices per trial via a documented 32-bit
permutation and uses about 1.125 GiB of array memory. Sampling only finds a
witness; the exact value of `A` follows from each verified witness and the
full-structure upper bound `M_q < 2*65,536`. The logged run found all six
witnesses in about ten seconds on the verification machine.

For the five trials with `M_q=65,536`, the witness also forces
`N_q=M_q=65,536` and `B=0`. For trial 354, the Case-1 bundle contributes
exactly 65,536 collisions: a base pair with two active bytes at `X2` can
collide on at most one inverse diagonal, because each output column of the
two-active-byte MixColumns transition has at most one zero byte by the
AES MDS branch number. The remaining eight collisions therefore belong
to Case 2. Any Case-2 group contains at least eight **distinct** quartets,
so all eight residual collisions are distinct. Thus trial 354 has
`N_q=M_q=65,544`, `A=1`, and `B=1`.

## Full-structure audit of trial 478

Among the remaining structures, 627 have `M_q=0` and 66 have `M_q=8`.
The Case-2 multiple-of-eight theorem gives `N_q>=8` for any nonempty
structure without a Case-1 bundle, so these 66 also have `N_q=M_q=8`.
Trial 478 (zero-based) is the only structure with `M_q=16`; this value alone
does not determine whether two inverse diagonals counted the same quartets.

The [full-structure audit output](audit_trial_478.tsv), produced by
[`count_quartets_nz2_audit.c`](../../Codes/5r_AES_N32/count_quartets_nz2_audit.c),
reports `M_q=16`, `N_q=16`, zero Case-1 quartets, 16 Case-2 quartets,
`A=0`, `B=2`, and `M_q-N_q=0`. The audit compares all four inverse diagonals
for each hit before counting a distinct quartet, and checks the Case-1
condition at `X2`. Its `M_q=16` matches the original raw count.

This audit ran on a server (Ubuntu 22.04, GCC 11.4.0, 2.0 TiB RAM,
104 logical CPUs) with one OpenMP thread. The original full-structure arrays
need about 128 GiB. Compilation and execution in an isolated copy of the
source tree used:

```sh
gcc -std=c11 -O3 -maes -msse2 -fopenmp -Wall -Wextra count_quartets_nz2_audit.c -o count_quartets_nz2_audit
env OMP_NUM_THREADS=1 ./count_quartets_nz2_audit 478 42 > audit_trial_478.tsv 2> audit_trial_478.stderr
```

The audit took about 94 minutes. The [stderr file](audit_trial_478.stderr)
is empty. The copied TSV's SHA-256 is
`8b4b4e6d3692bf8604006158deb9f1111f3e55be55f527fad79aef7645cfd5b8`,
matching the server output.

Together with the six Case-1 witnesses and the `M_q=8` argument, this
establishes **`N_q=M_q` in all 700 structures**, `sum(A)=6`, and
`sum(B)=69`. Here `B` is the coefficient in `N_q=65,536 A+8B`; it is not
asserted to count distinct Case-2 groups.
