"""Independent scalar AES check of the six sampled n_z=2 witnesses.

Run with ``py -3 verify_case1_witness_independent.py`` from this directory,
or pass its path from any working directory. Requires only Python 3's standard
library and the committed witness log and raw-count file in this artifact.
"""

from pathlib import Path
import re

ART = Path(__file__).resolve().parents[2]
LOG = Path(__file__).with_name("case1_witness_nz2_2p25.log")
RAW = ART / "Results/5r_AES_N32/raw_nz2_5r.txt"
MASK = 0xFFFFFFFF
INV = ((0, 13, 10, 7), (4, 1, 14, 11), (8, 5, 2, 15), (12, 9, 6, 3))


def mul(a, b):
    z = 0
    for _ in range(8):
        if b & 1:
            z ^= a
        a = ((a << 1) ^ (0x1B if a & 0x80 else 0)) & 255
        b >>= 1
    return z


def sbox(x):
    y = next((z for z in range(1, 256) if mul(x, z) == 1), 0)
    return (y ^ ((y << 1) | (y >> 7)) ^ ((y << 2) | (y >> 6)) ^
            ((y << 3) | (y >> 5)) ^ ((y << 4) | (y >> 4)) ^ 0x63) & 255


S = tuple(sbox(x) for x in range(256))


def keys(master):
    words = [list(master[i:i + 4]) for i in range(0, 16, 4)]
    rc = 1
    for i in range(4, 44):
        t = words[-1].copy()
        if i % 4 == 0:
            t = [S[x] for x in t[1:] + t[:1]]
            t[0] ^= rc
            rc = mul(rc, 2)
        words.append([a ^ b for a, b in zip(words[-4], t)])
    return [sum((words[4 * r + j] for j in range(4)), []) for r in range(11)]


def round_step(state, key, final=False):
    sub = [S[x] for x in state]
    shifted = [sub[r + 4 * ((c + r) % 4)] for c in range(4) for r in range(4)]
    if not final:
        for c in range(4):
            a, b, d, e = shifted[4 * c:4 * c + 4]
            shifted[4 * c:4 * c + 4] = [
                mul(a, 2) ^ mul(b, 3) ^ d ^ e,
                a ^ mul(b, 2) ^ mul(d, 3) ^ e,
                a ^ b ^ mul(d, 2) ^ mul(e, 3),
                mul(a, 3) ^ b ^ d ^ mul(e, 2),
            ]
    return [a ^ b for a, b in zip(shifted, key)]


def enc(pt, rk, rounds):
    x = [a ^ b for a, b in zip(pt, rk[0])]
    x2 = round_step(x, rk[1])
    x = x2
    for r in range(2, rounds):
        x = round_step(x, rk[r])
    return x2, round_step(x, rk[rounds], final=True)


def trial_material(trial):
    seed = (42 * 0x9E3779B1 + trial * 0xBF58476D + 5 * 0x94D049BB) & MASK
    seed ^= seed >> 16
    seed = seed * 0x7FEB352D & MASK
    seed ^= seed >> 15
    seed |= 1
    start = seed
    out = []
    for _ in range(32):
        seed = (seed * 1103515245 + 12345) & MASK
        out.append((seed >> 16) & 255)
    return start, out[:16], out[16:]


def pt_for(base, idx):
    pt = base.copy()
    for pos, shift in ((0, 0), (10, 8), (5, 16), (15, 24)):
        pt[pos] = (idx >> shift) & 255
    return pt


def diag(ct, d):
    out = 0
    for j in INV[d]:
        out = (out << 8) | ct[j]
    return out


assert bytes(enc(list(bytes.fromhex("00112233445566778899aabbccddeeff")),
                 keys(bytes.fromhex("000102030405060708090a0b0c0d0e0f")), 10)[1]).hex() == \
       "69c4e0d86a7b0430d8cdb78070b4c55a"

lines = LOG.read_text().splitlines()
headers = {}
for line in lines:
    m = re.match(r"TRIAL (\d+) seed=(\d+) samples=2\^\d+ mk=([0-9a-f]+) base_pt=([0-9a-f]+)", line)
    if m:
        headers[int(m[1])] = (int(m[2]), m[3], m[4])
witnesses = [line for line in lines if line.startswith("WITNESS ")]
raw = [int(x) for x in RAW.read_text().split()]
assert len(witnesses) == 6 and len(raw) == 700
assert {int(re.search(r"trial=(\d+)", line)[1]) for line in witnesses} == \
       {195, 330, 344, 354, 618, 660}

for line in witnesses:
    m = re.match(r"WITNESS trial=(\d+) d=(\d+) indices=([0-9a-f,]+) base_diag=([0-9a-f]+) partner_diag=([0-9a-f]+) X2_inactive=(\d+)", line)
    assert m, line
    trial, d = int(m[1]), int(m[2])
    ids = [int(s, 16) for s in m[3].split(",")]
    assert len(set(ids)) == 4
    assert ids[2] == ((ids[1] & 0xFFFF) | (ids[0] & 0xFFFF0000))
    assert ids[3] == ((ids[0] & 0xFFFF) | (ids[1] & 0xFFFF0000))
    assert all(((ids[0] ^ ids[1]) >> shift) & 255 for shift in (0, 8, 16, 24))
    seed, master, base = trial_material(trial)
    assert (seed, bytes(master).hex(), bytes(base).hex()) == headers[trial]
    rk = keys(master)
    four = [enc(pt_for(base, idx), rk, 5) for idx in ids]
    x2 = [v[0] for v in four]
    ct = [v[1] for v in four]
    assert diag(ct[0], d) == diag(ct[1], d) == int(m[4], 16)
    assert diag(ct[2], d) == diag(ct[3], d) == int(m[5], 16)
    assert all((x2[0][j] == x2[1][j] and x2[2][j] == x2[3][j]) or
               (x2[0][j] == x2[2][j] and x2[1][j] == x2[3][j]) or
               (x2[0][j] == x2[3][j] and x2[1][j] == x2[2][j])
               for j in range(16))
    assert sum(x2[0][j] == x2[1][j] for j in range(4)) == int(m[6]) == 2
    assert all(x2[0][j] == x2[1][j] for j in range(4, 16))
    assert 65536 <= raw[trial] < 2 * 65536
    print(f"trial={trial} raw_M={raw[trial]} d={d} base_diag={diag(ct[0], d):08x} "
          f"partner_diag={diag(ct[2], d):08x} case1=YES A=1")
