"""Operating characteristics of the registered §2 rule (registration v2.1 §7). SYNTHETIC ONLY.

Gene-level simulation through the real scoring path: coupling_v6.flight_scores (leave-one-animal-out, K = 200)
-> the merge-aware block_matrix -> the confirm.py pooled tests, with the §5.3 weights (planning ICC 0.3).
v2.1: every cohort uses its REAL member tissues and animal lists (eligibility_meta/membership.json, public
metadata), so merged blocks with missing members (RR-1 EYE/MUSCLE, RR-3 EYE, RR-10 BRAIN) are exercised.

Animal i, member tissue t, along the flight-response genes `eff_t` (latent factors shared by all tissues of an animal):
  flight:  x = base + (1 + b (sqrt(rF) lat_i + sqrt(1 - rF) u_it)) eff + a_i L_t + noise
  control: x = base + (    b (sqrt(rC) lat_i + sqrt(1 - rC) u_it)) eff + a_i L_t + noise
rF / rC set the cross-organ share of between-animal variation along the flight axis in each group.
a_i L_t is a generic animal factor (scenario e): a_i ~ N(0,1) per animal, L_t ~ N(0, gsd) per gene and tissue,
present in both groups and unrelated to the flight axis.

Usage: uv run -q --no-project --with pandas --with scipy python ocsim.py [--reps 1000] [--nperm 1000] [--nrand 100] [--workers 20]
"""
import argparse, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import confirm as C  # noqa: E402  (checks the v6 hash)
cv = C.cv

MEM = json.loads((HERE / "eligibility_meta" / "membership.json").read_text())
DESIGNS = [("RR-1", 6, 5, 4, True), ("RR-3", 5, 4, 3, True), ("RR-10 WT", 5, 5, 3, False), ("MHU-3 Nrf2KO", 6, 6, 7, False)]
# (label, rF, rC, effect SD, generic-factor SD)
SCEN = [("a null", 0.0, 0.0, 0.8, 0), ("b equal 0.3", 0.3, 0.3, 0.8, 0), ("b equal 0.6", 0.6, 0.6, 0.8, 0),
        ("c flight 0.2", 0.2, 0.0, 0.8, 0), ("d flight 0.3", 0.3, 0.0, 0.8, 0), ("d flight 0.4", 0.4, 0.0, 0.8, 0),
        ("d flight 0.6", 0.6, 0.0, 0.8, 0), ("e generic, strong effect", 0.0, 0.0, 0.8, 0.3),
        ("e generic, weak effect", 0.0, 0.0, 0.15, 0.3), ("e generic, no effect", 0.0, 0.0, 0.0, 0.3)]
G, NG, B, K = 2000, 300, 0.6, 200


def cohort(rng, mem, rF, rC, esd, gsd, nrand):
    animals = {g: sorted({x for v in mem.values() for x in v[g]}) for g in ("FLT", "GC")}
    lat = {x: rng.normal() for g in animals for x in animals[g]}; gen = {x: rng.normal() for g in animals for x in animals[g]}
    tissues, merge = {}, {}
    for t, v in mem.items():
        base = rng.normal(8, 2, G); eff = np.zeros(G)
        if esd > 0:
            eff[:NG] = rng.normal(0, esd, NG)
        L = rng.normal(0, gsd, G) if gsd > 0 else np.zeros(G); cols = {}
        for x in v["FLT"]:
            s = 1 + B * (np.sqrt(rF) * lat[x] + np.sqrt(1 - rF) * rng.normal())
            cols[("FLT", x)] = base + s * eff + gen[x] * L + rng.normal(0, 0.5, G)
        for x in v["GC"]:
            s = B * (np.sqrt(rC) * lat[x] + np.sqrt(1 - rC) * rng.normal())
            cols[("GC", x)] = base + s * eff + gen[x] * L + rng.normal(0, 0.5, G)
        tissues[t] = pd.DataFrame(cols); merge[t] = v["block"]
    bm = C.make_block_matrix(merge); tl = list(tissues)
    sc = {t: cv.flight_scores(X, K, "FLT", "GC") for t, X in tissues.items()}
    MF, MC = bm(sc, "FLT", tl), bm(sc, "GC", tl); cols = sorted(MF.columns); MF, MC = MF[cols], MC[cols]
    rand = []
    for _ in range(nrand):
        rsc = {}
        for t, X in tissues.items():
            Xp = cv._prep(X); idx = rng.choice(len(Xp), K, replace=False); sgn = rng.choice([-1.0, 1.0], K)
            rsc[t] = cv.flight_scores(X, K, "FLT", "GC", rand_idx=idx, rand_sgn=sgn)
        rand.append(cv.icc1(bm(rsc, "FLT", tl).loc[MF.index, cols].values))
    return MF.values, MC.values, rand


def one(args):
    seed, rF, rC, esd, gsd, nperm, nrand, c_crit = args; rng = np.random.default_rng(seed); P = []
    for name, nF, nC, k, ind in DESIGNS:
        MF, MC, rand = cohort(rng, MEM[name], rF, rC, esd, gsd, nrand)
        assert MF.shape == (nF, k) and MC.shape == (nC, k), (name, MF.shape, MC.shape)
        P.append(C.PoolCohort(name, MF, MC, *C.design_weights(nF, nC, k), ind, rand))
    r = C.decide(P, rng, c_crit, nperm)
    stat = (lambda S: C.pooled_delta(S, rng)) if r["outcome"] == "H1a" else C.pooled_flight
    ind = [c for c in P if c.independent]; nko = [c for c in P if c.name != "MHU-3 Nrf2KO"]
    return (r["outcome"], r["flight"], C.pooled_delta(P, rng), float(np.mean([cv.icc1(c.MC) for c in P])),
            stat(ind) <= 0, stat(nko) <= 0, r["flight"] > r["q95_random"])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--nrand", type=int, default=50); ap.add_argument("--only", default="")
    a = ap.parse_args()
    c_crit = C.h2_critical([(nF, k, C.design_weights(nF, nC, k)[0]) for _, nF, nC, k, _ in DESIGNS],
                           np.random.default_rng([C.SEED, 20]))
    out = [f"ocsim v2.1: reps={a.reps} nperm={a.nperm} nrand={a.nrand} G={G} K={K} rho_w={C.RHO_W}; "
           f"real memberships; H2 critical c={c_crit:.4f}"]
    print(out[0]); t0 = time.time()
    with Pool(a.workers) as pool:
        for si, (lab, rF, rC, esd, gsd) in enumerate(SCEN):
            if a.only and a.only not in lab:
                continue
            res = pool.map(one, [(1000 * si + r, rF, rC, esd, gsd, a.nperm, a.nrand, c_crit) for r in range(a.reps)])
            oc = pd.Series([x[0] for x in res]).value_counts().reindex(["H1a", "H1b", "H2", "H3"]).fillna(0) / a.reps
            h1 = [x for x in res if x[0] in ("H1a", "H1b")]
            line = (f"{lab:26s} rF={rF} rC={rC} eff={esd} gen={gsd}: " + " ".join(f"{k}={v:.3f}" for k, v in oc.items()) +
                    f" | pooled flight ICC={np.mean([x[1] for x in res]):.3f} control ICC={np.mean([x[3] for x in res]):.3f}"
                    f" pooled Delta={np.mean([x[2] for x in res]):.3f} | given H1: indep<=0 {np.mean([x[4] for x in h1]) if h1 else np.nan:.2f}"
                    f" noKO<=0 {np.mean([x[5] for x in h1]) if h1 else np.nan:.2f} | flight>random q95 {np.mean([x[6] for x in res]):.2f}"
                    f"  ({time.time() - t0:.0f}s)")
            print(line, flush=True); out.append(line)
    (HERE / "selftest").mkdir(exist_ok=True)
    lp = HERE / "selftest" / (f"ocsim_v21_reps{a.reps}" + (f"_only_{a.only.replace(' ', '_')}" if a.only else "") + "_log.txt")
    if lp.exists():                     # the registered §7 log is never overwritten
        lp = lp.with_name(lp.stem + time.strftime("_%Y%m%d_%H%M%S") + ".txt")
    lp.write_text("\n".join(out) + "\n"); print(f"written {lp}")


if __name__ == "__main__":
    main()
