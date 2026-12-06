# SPDX-License-Identifier: GPL-3.0-only
"""Twin-prime members fed into the H_hat_RB recursion machine, one member arriving at a time.

    run: ValaQuenta/.venv/bin/python -B twin_recursion.py      out: results/hhat_recursion/twin_*.csv

Twin code: rhp.wrap's AND of the sieve with itself shifted by the gap (copied; gap generalised for the controls).
Map B (ASSIGNED closing rule, hhat_recursion.py), real line: x' = x*C(x), C(x) = sum r^-x.
Period-2 onset: the fixed point C(x*) = 1 has multiplier 1 - x* sum r^-x* ln r; onset = first N where it is < -1 (no classifier).
CONTROL: random primes. Same smallest member, same count; each later member r is replaced by an unused prime in [r/1.5, 1.5r].
IF PAIRING MEANS NOTHING TO THE MAP, the twin onset falls inside the spread of its control, as the gap 4 and gap 6 sets do.
"""
import numpy as np
from hhat_recursion import save

LIM = 200000
S = np.ones(LIM, bool); S[:2] = False
for i in range(2, int(LIM ** .5) + 1):
    if S[i]: S[i * i::i] = False
P = np.flatnonzero(S)


def members(gap):
    low = np.flatnonzero(S[:-gap] & S[gap:])
    return np.unique(np.concatenate([low, low + gap]))


def multiplier(lr):
    lo, hi = 1e-9, 80.0                                   # C is decreasing; bisect C(x) = 1
    for _ in range(60):
        mid = .5 * (lo + hi)
        lo, hi = (mid, hi) if np.exp(-mid * lr).sum() > 1 else (lo, mid)
    return 1 - lo * float((np.exp(-lo * lr) * lr).sum())


def onset(R, level=-1.0):
    lr = np.log(np.asarray(R, float))
    for n in range(2, len(R) + 1):
        if multiplier(lr[:n]) < level:
            return n
    return 0


def jitter(R, rng):
    out, used = [int(R[0])], {int(R[0])}
    for r in R[1:]:
        pool = [int(q) for q in P[np.searchsorted(P, r / 1.5):np.searchsorted(P, r * 1.5)] if int(q) not in used and q >= R[0]]
        q = int(rng.choice(pool)); out.append(q); used.add(q)
    return out                                            # arrival order = order of the member replaced


M = 200
twins = members(2)
fam = {"all primes": P[:M], "twin members (gap 2)": twins[:M], "gap 4 members": members(4)[:M], "gap 6 members": members(6)[:M],
       "lone primes (no twin)": P[~np.isin(P, twins)][:M]}
rng, rows, draws = np.random.default_rng(1), [], 300
for name, R in fam.items():
    n = onset(R)
    ctl = np.array([onset(jitter(R[:80], rng)) for _ in range(draws)])
    ok = ctl[ctl > 0]
    rows.append({"set": name, "smallest": int(R[0]), "period2_onset_N": n, "onset_member": int(R[n - 1]) if n else "",
                 "control_median": float(np.median(ok)), "control_p2.5": float(np.percentile(ok, 2.5)), "control_p97.5": float(np.percentile(ok, 97.5)),
                 "share_control_le_observed": float((ok <= n).mean()), "control_no_onset": int((ctl == 0).sum()), "draws": draws})
    print(rows[-1], flush=True)
save("twin_onset.csv", rows)
