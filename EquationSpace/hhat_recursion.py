# SPDX-License-Identifier: GPL-3.0-only
"""Recursion machine for H_hat_RB: feed the output back as the next input.

    run:  ValaQuenta/.venv/bin/python -B hhat_recursion.py [verify|seeds16|real|primes|arrival|grid|audit|cascade|all]
    out:  results/hhat_recursion/

MAPS (every map is a choice of how H_hat_RB's evaluation is closed into input -> output)
  A      lift A (ValaQuenta h_rb_hat/sigma16.py):  S' = A * sum_{r in R} r^(-S),   S a sedenion
  B      lift B applied to its own input (ASSIGNED closing rule):  S' = C(S)*S,   C(S) = sum_{r in R} r^(-S)
  srb    documented sigma_rb map:  psi'[k] = psi[k] * conj(psi[k^4])   (no primes, no energies)
  arrive lift A with the set growing by one prime per step (ASSIGNED reading of "order of arrival")

INPUT / ASSIGNED (not derived):
  x = p_momentum = 1, so A = E_red + E_blue = 2.55083... with the code's truncated Weierstrass series.  ASSIGNED.
  Summation set R: first 20 (as coded), 65 (r <= 313), 49999 (r <= 611951) primes.  INPUT.
  Thresholds: escape Re z < -ESC, overflow, phase-unresolved |Im z|*ln r_max > PHASE.  ASSIGNED.

IF THE PRIMES CARRY NO PATTERN OF THEIR OWN the same classes appear, in about the same proportions, when R is replaced by
the integers 2..N+1 or by random integers in the same range.  Both controls are run beside every prime run.

All failures (overflow, unresolved phase, no period found) are counted and written out, never dropped.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))          # ThePlace, for ValaQuenta
from ValaQuenta.engines.operators.h_rb_hat import maths as H        # noqa: E402
from ValaQuenta.engines.operators.h_rb_hat import sigma16 as S16    # noqa: E402
from ValaQuenta.engines.operators.h_rb_hat.oblique_sigma_rb import sigma_rb_map  # noqa: E402

OUT = os.path.join(HERE, "results", "hhat_recursion")
AMP = H.red_energy(1.0, 1.0) + H.blue_energy(1.0, 1.0)
ESC, PHASE, TOL, MAXPER = 100.0, 1e12, 1e-9, 64
SIZES = (20, 65, 49999)


def first_primes(n):
    lim = 700000
    s = np.ones(lim, bool)
    s[:2] = False
    for i in range(2, int(lim ** .5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s)[:n]


def sets(n):
    """the prime set of size n and its two controls"""
    p = first_primes(n)
    rnd = np.sort(np.random.default_rng(n).choice(np.arange(2, p[-1] + 1), n, replace=False))
    return {"primes": p, "integers": np.arange(2, n + 2), "random": rnd}


def F(z, lr, kind="A"):
    """one application to an array of complex states; lr = ln r.  inf/nan are returned as such."""
    z = np.atleast_1d(np.asarray(z, complex))
    out = np.empty_like(z)
    step = max(1, 2_000_000 // len(lr))
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        for i in range(0, len(z), step):
            out[i:i + step] = np.exp(-np.outer(z[i:i + step], lr)).sum(axis=1)
        return AMP * out if kind == "A" else out * z


# ── orbit classification ─────────────────────────────────────────────────────
OPEN, FIXED, PERIODIC, ESCAPE, OVERFLOW, UNRESOLVED = 0, 1, 2, 3, 4, 5
NAMES = ["no period <= 64 found", "fixed point", "cycle (period >= 2)", "escape Re < -ESC", "overflow", "phase unresolved"]


def classify(z0, R, kind="A", steps=300, esc=ESC):
    """returns (class, period, step of decision, last state) for every seed"""
    lr = np.log(R.astype(float))
    z = np.array(z0, complex).ravel()
    n = len(z)
    cls, per, when, last = np.zeros(n, int), np.zeros(n, int), np.full(n, steps), z.copy()
    live = np.arange(n)
    hist = []
    for k in range(steps):
        z = F(z, lr, kind)
        bad = ~np.isfinite(z)
        e = ~bad & (z.real < -esc)
        u = ~bad & ~e & (np.abs(z.imag) * lr[-1] > PHASE)
        done = bad | e | u
        code = np.where(bad, OVERFLOW, np.where(e, ESCAPE, UNRESOLVED))
        pr = np.zeros(len(z), int)
        for m, old in enumerate(reversed(hist), 1):          # smallest period first
            hit = ~done & (pr == 0) & (np.abs(z - old) <= TOL * (1 + np.abs(z)))
            pr[hit] = m
        # a period counts only after the burn-in, so slow approach is not read as a cycle
        if k < MAXPER:
            pr[:] = 0
        found = pr > 0
        code = np.where(found, np.where(pr == 1, FIXED, PERIODIC), code)
        done |= found
        cls[live[done]], per[live[done]], when[live[done]] = code[done], pr[done], k + 1
        last[live] = z
        keep = ~done
        live, z = live[keep], z[keep]
        hist = [h[keep] for h in hist[-(MAXPER - 1):]] + [z]
        if not len(live):
            break
    return cls, per, when, last


# ── 1. is the 16D recursion really the 2D one? ───────────────────────────────
def split(S):
    u = S[1:]
    b = np.linalg.norm(u)
    uh = u / b if b else np.eye(15)[0]
    return complex(S[0], b), uh


def join(z, uh):
    S = np.zeros(16)
    S[0] = z.real
    S[1:] = z.imag * uh
    return S


def verify():
    """brute-force 16D (coupling built from sigma16.sed_exp and sedenion products) against the complex reduction"""
    R = first_primes(20)
    lr = np.log(R.astype(float))
    rng = np.random.default_rng(0)
    seeds = {"all 1": np.ones(16), "all 2": np.full(16, 2.0), **{f"random {i}": rng.normal(size=16) * .4 + .5 for i in range(6)}}
    rows = []
    for kind in ("A", "B"):
        for name, S in seeds.items():
            z, uh = split(S)
            worst, n = 0.0, 0
            for _ in range(5):
                C = S16.coupling(S, 20)
                S = AMP * C if kind == "A" else S16.mul(C, S)
                z = complex(F(z, lr, kind)[0])
                if not (np.all(np.isfinite(S)) and np.isfinite(z)) or abs(z) > 1e6:
                    break
                worst = max(worst, np.linalg.norm(S - join(z, uh)) / (1 + np.linalg.norm(S)))
                n += 1
            rows.append({"map": kind, "seed": name, "steps_compared": n, "max_rel_difference": worst})
    psi = rng.normal(size=16) + 1j * rng.normal(size=16)           # sigma_rb: after step 1 it is plain squaring
    s1 = np.array(sigma_rb_map(psi))
    w, sq = s1.copy(), s1.copy()
    for _ in range(4):
        w, sq = np.array(sigma_rb_map(w)), sq * sq
    rows.append({"map": "srb", "seed": "random complex: s_n vs s_1^(2^(n-1))", "steps_compared": 4,
                 "max_rel_difference": float(np.max(np.abs(w - sq) / (1 + np.abs(w))))})
    save("verify_16d.csv", rows)


# ── 2. sedenion seeds with all 16 values equal ───────────────────────────────
def seeds16():
    rows, orb = [], []
    values = [-2, -1, -0.5, 0, 0.25, 0.5, 1, 2, 3, 4, 5, 7, 11, 13] + [int(q) for q in first_primes(65)[6:]]
    for kind in ("A", "B"):
        for N in SIZES:
            for sname, R in sets(N).items():
                lr = np.log(R.astype(float))
                z0 = np.array([c * complex(1, math.sqrt(15)) for c in values])
                cls, per, when, last = classify(z0, R, kind, steps=300 if N < 1000 else 150)
                for c, k, m, w, zl in zip(values, cls, per, when, last):
                    rows.append({"map": kind, "N": N, "set": sname, "all16": c, "class": NAMES[k], "period": m,
                                 "decided_at_step": w, "last_e0": zl.real, "last_imag_norm_signed": zl.imag})
                for c in (1, 2):
                    z = c * complex(1, math.sqrt(15))
                    for k in range(1, 41):
                        z = complex(F(z, lr, kind)[0])
                        orb.append({"map": kind, "N": N, "set": sname, "all16": c, "step": k, "e0": z.real,
                                    "each_imag_component": z.imag / math.sqrt(15)})
                        if not np.isfinite(z) or abs(z.imag) * lr[-1] > PHASE or z.real < -ESC:
                            break
    for c in (1, 2):                                               # sigma_rb on all-1 / all-2
        psi = [complex(c)] * 16
        for k in range(1, 7):
            psi = sigma_rb_map(psi)
            orb.append({"map": "srb", "N": 0, "set": "-", "all16": c, "step": k, "e0": psi[0].real,
                        "each_imag_component": psi[1].real})
    save("seeds16_class.csv", rows)
    save("seeds16_orbits_1_and_2.csv", orb)


# ── 3. the real line: fixed point, multiplier, the two-value cycle ───────────
def real():
    from mpmath import mp, mpf, log, exp, fsum, nstr, findroot
    mp.dps = 40
    rows = []
    for N in SIZES:
        for sname, R in sets(N).items():
            L = [log(int(r)) for r in R]
            f = lambda s: mpf(AMP) * fsum(exp(-s * l) for l in L)
            lo, hi = mpf(0), mpf(60)
            for _ in range(60):
                m = (lo + hi) / 2
                lo, hi = (m, hi) if f(m) > m else (lo, m)
            fp = lo
            mult = -mpf(AMP) * fsum(l * exp(-fp * l) for l in L)
            z = mpf(2)
            for _ in range(12):
                z = f(z)
            a, b = z, f(z)
            rows.append({"N": N, "set": sname, "r_max": int(R[-1]), "fixed_point": nstr(fp, 25), "multiplier": nstr(mult, 15),
                         "cycle_low": nstr(min(a, b), 15), "cycle_high": nstr(max(a, b), 25),
                         "A_times_N": nstr(mpf(AMP) * N, 25), "return_error_after_2": nstr(abs(f(f(a)) - a) / (abs(a) or 1), 5)})
    save("real_axis.csv", rows)


# ── 4. prime seeds, four recursion counters ──────────────────────────────────
def primes():
    qs = first_primes(49999)
    rows = []
    for N in SIZES:
        lr = np.log(first_primes(N).astype(float))
        seeds = qs[:65] if N != 49999 else qs
        K = 12                                                     # states are stored up to step K; later steps repeat by parity (checked)
        z = seeds.astype(complex)
        hist = [z]
        for _ in range(K):                                         # distinct seeds converge to few values: evaluate each once
            u, inv = np.unique(z.real, return_inverse=True)
            z = F(u.astype(complex), lr)[inv]
            hist.append(z)
        H_ = np.array(hist).real
        drift = float(np.max(np.abs(H_[K] - H_[K - 2]) / (1 + np.abs(H_[K]))))
        for i, q in enumerate(seeds):
            n = i + 1
            row = {"N": N, "prime": int(q), "index_n": n, "step1": H_[1, i], "step2": H_[2, i], "step3": H_[3, i]}
            for cname, k in (("count_q", int(q)), ("count_q_plus_1", int(q) + 1), ("count_n", n), ("count_n_plus_1", n + 1)):
                j = k if k <= K else K - ((k - K) % 2)
                row[cname] = k
                row[cname + "_value"] = H_[j, i]
            row["parity_extrapolation_drift"] = drift
            rows.append(row)
    save("prime_seeds.csv", rows)


# ── 5. order of arrival: one more prime at every step ────────────────────────
def arrival():
    rows = []
    for sname, R in sets(49999).items():
        for seed in (complex(1, math.sqrt(15)), complex(2, 2 * math.sqrt(15)), 2 + 0j):
            z = seed
            lr = np.log(R.astype(float))
            for k in range(1, 49999 + 1):
                with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                    z = complex(AMP * np.exp(-z * lr[:k]).sum())
                if k <= 400 or k % 250 in (0, 1) or k == 49999:
                    rows.append({"set": sname, "seed": str(seed), "step": k, "arrived": int(R[k - 1]), "re": z.real, "im": z.imag})
                if not np.isfinite(z) or z.real < -ESC or abs(z.imag) * lr[k - 1] > PHASE:
                    rows.append({"set": sname, "seed": str(seed), "step": k, "arrived": int(R[k - 1]), "re": z.real, "im": z.imag})
                    break
    save("arrival.csv", rows)


# ── 6. the seed plane (Julia-style) ──────────────────────────────────────────
def _job(a):
    z, R, kind, steps, esc = a
    return classify(z, R, kind, steps, esc)


def grid():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#808080", "#1f4e9c", "#e8b84a", "#111111", "#b03030", "#8040a0"])
    summary = []
    window = (-4.0, 6.0, -8.0, 8.0)
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for kind in ("A", "B"):
            for N, res, steps in ((20, 500, 300), (65, 400, 300), (49999, 80, 100)):
                x = np.linspace(window[0], window[1], res)
                y = np.linspace(window[2], window[3], res)
                z0 = (x[None, :] + 1j * y[:, None]).ravel()
                S = sets(N)
                fig, ax = plt.subplots(1, 3, figsize=(15, 6.5))
                for a, (sname, R) in zip(ax, S.items()):
                    parts = pool.map(_job, [(c, R, kind, steps, ESC) for c in np.array_split(z0, 64)])
                    cls, per, when, last = (np.concatenate([p[i] for p in parts]) for i in range(4))
                    tag = f"{kind}_N{N}_{sname}"
                    np.savez_compressed(os.path.join(OUT, f"grid_{tag}.npz"), cls=cls.reshape(res, res).astype(np.int8),
                                        period=per.reshape(res, res).astype(np.int16), step=when.reshape(res, res).astype(np.int16), window=window)
                    pv, pc = np.unique(per[cls == PERIODIC], return_counts=True)
                    row = {"map": kind, "N": N, "set": sname, "resolution": res, "steps": steps}
                    row.update({NAMES[k]: float(np.mean(cls == k)) for k in range(6)})
                    row["periods(count)"] = json.dumps({int(v): int(c) for v, c in zip(pv, pc)})
                    summary.append(row)
                    a.imshow(cls.reshape(res, res), origin="lower", extent=window, cmap=cmap, vmin=-.5, vmax=5.5, interpolation="nearest", aspect="auto")
                    a.set_title(f"{sname}, N={N}")
                    a.set_xlabel("Re seed (e0)")
                    print(tag, flush=True)
                ax[0].set_ylabel("Im seed (signed norm of e1..e15)")
                fig.suptitle(f"map {kind}: grey open, blue fixed, gold cycle, black escape, red overflow, purple unresolved")
                fig.tight_layout()
                fig.savefig(os.path.join(OUT, f"grid_{kind}_N{N}.png"), dpi=130)
                plt.close(fig)
                save("grid_summary.csv", summary)
        # does "escape" depend on where the threshold is put?
        z0 = (np.linspace(-4, 6, 200)[None, :] + 1j * np.linspace(-8, 8, 200)[:, None]).ravel()
        rows = []
        for kind in ("A", "B"):
            for esc in (30, 100, 300):
                cls = classify(z0, first_primes(20), kind, 300, esc)[0]
                rows.append({"map": kind, "ESC": esc, **{NAMES[k]: float(np.mean(cls == k)) for k in range(6)}})
        save("escape_threshold.csv", rows)


# ── 7. map B: is the blue "fixed point" class real, and how does the real-line period change as primes arrive? ───
def audit():
    """DIAGNOSIS of grid_summary.csv, map B: 0 is a REPELLING fixed point (z' ~ N*z), so an orbit reported fixed at 0 is
    float underflow of a tiny non-zero value.  The first-run files are kept as they are; this measures the share."""
    rows = []
    z0 = (np.linspace(-4, 6, 200)[None, :] + 1j * np.linspace(-8, 8, 200)[:, None]).ravel()
    for N in (20, 65):
        for sname, R in sets(N).items():
            cls, per, when, last = classify(z0, R, "B", 300)
            fx = cls == FIXED
            zero = fx & (np.abs(last) < 1e-6)
            rows.append({"N": N, "set": sname, "reported_fixed": float(fx.mean()), "of_which_at_zero_artefact": float(zero.mean())})
    save("audit_B_fixed.csv", rows)


def cascade():
    """map B on the positive real line, x' = x*C(x), carried as ln x so that underflow cannot occur"""
    rows = []
    allp, rng = first_primes(400), np.random.default_rng(1)
    for N in range(1, 401):
        ctl = {"primes": allp[:N], "integers": np.arange(2, N + 2),
               "random": np.sort(rng.choice(np.arange(2, allp[N - 1] + 3), N, replace=False))}
        for sname, R in ctl.items():
            lr = np.log(R.astype(float))
            lx, tail = 0.0, []
            for k in range(6000):
                x = math.exp(lx) if lx < 700 else float("inf")
                t = -x * lr
                m = t.max()
                lx += m + math.log(np.exp(t - m).sum()) if math.isfinite(m) else -float("inf")
                if not math.isfinite(lx):
                    break
                if k >= 5700:
                    tail.append(lx)
            per = 0
            for q in range(1, 129):
                if len(tail) > 2 * q and max(abs(tail[-i] - tail[-i - q]) for i in range(1, q + 1)) < 1e-7 * (1 + abs(tail[-1])):
                    per = q
                    break
            rows.append({"N": N, "set": sname, "period": per, "stopped_nonfinite_at": "" if math.isfinite(lx) else k,
                         "min_ln_x": min(tail, default=""), "max_ln_x": max(tail, default="")})
    save("cascade_B_real.csv", rows)


def save(name, rows):
    os.makedirs(OUT, exist_ok=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)
    print("wrote", name, len(rows), flush=True)


STAGES = {"verify": verify, "real": real, "seeds16": seeds16, "primes": primes, "arrival": arrival, "grid": grid, "audit": audit, "cascade": cascade}

if __name__ == "__main__":
    want = sys.argv[1:] or ["all"]
    for key, fn in STAGES.items():
        if "all" in want or key in want:
            fn()
