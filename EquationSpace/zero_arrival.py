# SPDX-License-Identifier: GPL-3.0-only
"""Order in which integers come into focus along the zeta zeros, then that order fed to the recursion (map B).

    run: ValaQuenta/.venv/bin/python -B zero_arrival.py      out: results/hhat_recursion/zero_arrival*.csv

psi_K(x) = x - sum_{k<=K} 2 Re(x^rho_k / rho_k) - ln 2pi - 0.5 ln(1 - x^-2),  rho_k = 1/2 + i gamma_k
gamma_k: INPUT, read from RiemannHypothesisProof/data/zeros_25000_hp.tsv (CITED file).
ARRIVAL (ASSIGNED): D_K(n) = psi_K(n+0.5) - psi_K(n-0.5); n arrives at the first K from which D_K(n) >= f ln n through K = 25000.
Every integer gets the same test; primality is used only afterwards to label rows. f = 0.4, 0.5, 0.6 are all run.
IF THE ZEROS DID NOT PICK OUT PRIMES, composites would arrive about as often as primes (false arrivals are counted).
"""
import numpy as np
from hhat_recursion import save
from twin_recursion import S, onset

NMAX, FS = 3000, (0.4, 0.5, 0.6)
g = np.array([float(l.split()[1]) for l in open("../../RiemannHypothesisProof/data/zeros_25000_hp.tsv") if l[0].isdigit()])
assert len(g) == 25000 and np.all(np.diff(g) > 0)
rho = 0.5 + 1j * g


def psi_k(x):
    """psi_K(x) for K = 1..25000"""
    return x - np.cumsum(2 * (np.exp(rho * np.log(x)) / rho).real) - np.log(2 * np.pi) - 0.5 * np.log(1 - x ** -2.0)


rows = []
upper = psi_k(1.5)
for n in range(2, NMAX + 1):
    lower, upper = upper, psi_k(n + 0.5)
    D = upper - lower
    row = {"n": n, "prime": int(S[n]), "twin": int(S[n] and (S[n + 2] or S[n - 2])), "step_at_25000": round(float(D[-1]), 4)}
    for f in FS:
        bad = np.flatnonzero(D < f * np.log(n))
        K = 1 if not len(bad) else int(bad[-1]) + 2
        row[f"K_f{f}"] = K if K <= 25000 else ""
    rows.append(row)
save("zero_arrival.csv", rows)

summary = []
primes = [r for r in rows if r["prime"]]
for f in FS:
    key = f"K_f{f}"
    got = [r for r in primes if r[key] != ""]
    order = [r["n"] for r in sorted(got, key=lambda r: (r[key], r["n"]))]
    first_missing = next((r["n"] for r in primes if r[key] == ""), "")
    prefix = [n for n in order if first_missing == "" or n < first_missing]
    inversions = sum(a > b for i, a in enumerate(prefix) for b in prefix[i + 1:])
    summary.append({"f": f, "primes_tested": len(primes), "primes_arrived": len(got), "first_prime_not_arrived": first_missing,
                    "composites_arrived": sum(r[key] != "" for r in rows if not r["prime"]),
                    "inverted_pairs_share": inversions / (len(prefix) * (len(prefix) - 1) / 2),
                    "first_20_in_arrival_order": " ".join(map(str, order[:20])),
                    "period2_onset_arrival_order": onset(order[:200]), "period2_onset_ordinal": onset([r["n"] for r in primes][:200])})
    print(summary[-1])
    # twins against lone primes of the same size: K per unit n, in blocks
    for lo, hi in ((2, 100), (100, 500), (500, 1500), (1500, 3000)):
        for t in (1, 0):
            v = [r[key] / r["n"] for r in got if lo <= r["n"] < hi and r["twin"] == t]
            tot = sum(lo <= r["n"] < hi and r["twin"] == t for r in primes)
            print(f"  f={f} n in [{lo},{hi}) {'twin' if t else 'lone'}: arrived {len(v)}/{tot}, median K/n {np.median(v) if v else float('nan'):.3f}")
save("zero_arrival_summary.csv", summary)
