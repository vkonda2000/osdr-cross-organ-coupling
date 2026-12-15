"""Cross-organ coupling pilot (LOCAL ONLY): RR-23 discovery + RR-6 replication (two arms).

Question: within flight mice, is an animal's response along the flight axis in one organ
coupled to its response in other organs (per-animal ICC across organ blocks), beyond
(a) the same statistic in control animals (ground control, vivarium/baseline) and
(b) random gene axes in flight animals (guards against a per-animal technical factor)?

Data: GeneLab processed VST counts from public OSDR, downloaded into ./data (never uploaded anywhere).

Usage (WSL):
  ~/.local/bin/uv run --no-project --with pandas --with scipy python rr23_icc.py            # real data
  ~/.local/bin/uv run --no-project --with pandas --with scipy python rr23_icc.py --selftest # synthetic
Stdout prints only sample counts and verdict lines; full numbers go to results/coupling_results.txt.
"""
import argparse, json, re, sys, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RES = HERE / "results"
MUSCLES = {"R-TA", "R-EDL", "R-Quad", "R-SLS"}


def parse_rr23(name):  # RR23_LVR_FLT_F1[_techrep2] -> (tissue, group, animal)
    m = re.match(r"^RR23_([^_]+)_([A-Z]+)_([A-Z]+\d+)(?:_techrep\d+)?$", name)
    return (m[1], m[2], m[3]) if m else None


def parse_rr6(arm):  # Mmus_C57-6T_LVR_FLT_ISS-T_Rep1_B1 -> (tissue, group, animal) for one arm
    def f(name):
        t = name.split("_")
        if len(t) < 7 or t[4] != arm:
            return None
        return (t[2], t[3], t[-1])
    return f


COHORTS = [  # name, {osd: tissue}, parser, flight group, reference group, control groups
    ("RR-23 (discovery)", {463: "LVR", 464: "LNG", 506: "SPL", 512: "ADR", 513: "KDN", 515: "TMS",
                           525: "Cb", 576: "R-TA", 665: "R-EDL", 666: "R-Quad", 770: "R-SLS"},
     parse_rr23, "FLT", "GC", ["GC", "VIV"]),
    ("RR-6 ISS-terminal (replication)", {243: "DSKN", 244: "TMS", 245: "LVR", 246: "SPL", 247: "CLN", 248: "LNG"},
     parse_rr6("ISS-T"), "FLT", "GC", ["GC", "BSL"]),
    ("RR-6 live-return (replication)", {243: "DSKN", 244: "TMS", 245: "LVR", 246: "SPL", 247: "CLN", 248: "LNG"},
     parse_rr6("LAR"), "FLT", "GC", ["GC", "BSL"]),
]


# ---------------------------------------------------------------- data access
def _get(url, dest=None):
    req = urllib.request.Request(url, headers={"User-Agent": "osdr-pilot/0.2"})
    with urllib.request.urlopen(req, timeout=600) as r:
        b = r.read()
    if dest:
        dest.write_bytes(b)
    return b


def fetch_vst(osd):
    DATA.mkdir(exist_ok=True)
    cached = sorted(DATA.glob(f"GLDS-{osd}_*VST_Counts*.csv"))
    if cached:
        return cached[0]
    files = json.loads(_get(f"https://osdr.nasa.gov/osdr/data/osd/files/{osd}"))
    names = [f["file_name"] for f in files["studies"][f"OSD-{osd}"]["study_files"]]
    vst = [n for n in names if "VST_Counts" in n and n.endswith(".csv")]
    if not vst:
        return None
    pick = ([n for n in vst if "rRNArm" in n] or vst)[0]
    dest = DATA / pick
    _get(f"https://osdr.nasa.gov/geode-py/ws/studies/OSD-{osd}/download?source=datamanager&file={pick}", dest)
    return dest


def fetch_meta(osd):
    """Per-sample metadata (library batch, body weight) from the public OSDR biodata API; cached locally."""
    DATA.mkdir(exist_ok=True)
    dest = DATA / f"meta_OSD-{osd}.csv"
    if not dest.exists():
        _get(f"https://visualization.osdr.nasa.gov/biodata/api/v2/query/metadata/?id.accession=OSD-{osd}&study&assay&format=csv", dest)
    df = pd.read_csv(dest, dtype=str).set_index("id.sample name")
    pick = lambda pat: next((c for c in df.columns if pat in c.lower()), None)
    out = pd.DataFrame(index=df.index)
    b, w = pick("library batch"), pick("body weight")
    out["batch"] = df[b] if b else "NA"
    out["weight"] = pd.to_numeric(df[w].str.extract(r"([0-9.]+)")[0], errors="coerce") if w else np.nan
    return out


def load_tissue(path, parser, meta=None):
    df = pd.read_csv(path, index_col=0)
    df = df[~df.index.astype(str).str.startswith("ERCC")].select_dtypes("number")
    cols = {}
    for c in df.columns:
        k = parser(str(c))
        if k:
            cols.setdefault((k[1], k[2]), []).append(c)
    X = pd.DataFrame({ga: df[cs].mean(axis=1) for ga, cs in cols.items()})  # collapse technical replicates
    info = {}
    if meta is not None:
        for ga, cs in cols.items():
            m = meta.reindex(cs)
            info[ga] = (m["batch"].mode().iloc[0] if m["batch"].notna().any() else "NA", m["weight"].mean())
    return X, info


# ---------------------------------------------------------------- analysis
def flight_scores(X, K, flt, ref, rng=None, random_axis=False):
    """Leave-one-animal-out flight-axis score for every animal in one tissue."""
    X = X.loc[X.mean(axis=1) > np.percentile(X.mean(axis=1), 40)]
    X = X.loc[X.var(axis=1) > 0]
    vals = X.values
    grp = np.array([g for g, _ in X.columns])
    out = {}
    for j, key in enumerate(X.columns):
        keep = np.ones(len(grp), bool); keep[j] = False
        f = vals[:, keep & (grp == flt)]; c = vals[:, keep & (grp == ref)]
        mf, mc = f.mean(1), c.mean(1)
        vf, vc = f.var(1, ddof=1), c.var(1, ddof=1)
        sd = np.sqrt((vf + vc) / 2) + 1e-6
        t = (mf - mc) / np.sqrt(vf / f.shape[1] + vc / c.shape[1] + 1e-12)
        if random_axis:
            idx = rng.choice(len(t), K, replace=False); sgn = rng.choice([-1.0, 1.0], K)
        else:
            idx = np.argsort(-np.abs(t))[:K]; sgn = np.sign(t[idx])
        out[key] = float(np.mean(sgn * (vals[idx, j] - mc[idx]) / sd[idx]))
    return pd.Series(out)


def block_matrix(scores, group, infos=None):
    cols, mus = {}, []
    for tis, s in scores.items():
        s = s[[k for k in s.index if k[0] == group]]
        if len(s) < 3:
            continue
        if infos and tis in infos:  # remove library-batch mean shift within this group, if the group spans batches
            bt = pd.Series({k: infos[tis].get(k, ("NA", np.nan))[0] for k in s.index})
            if bt.nunique() > 1 and bt.value_counts().min() >= 2:
                s = s - s.groupby(bt).transform("mean") + s.mean()
        s.index = [a for _, a in s.index]
        z = (s - s.mean()) / (s.std(ddof=1) + 1e-12)
        if tis in MUSCLES:
            mus.append(z)
        else:
            cols[tis] = z
    if mus:
        m = pd.concat(mus, axis=1).mean(axis=1)
        cols["MUSCLE"] = (m - m.mean()) / (m.std(ddof=1) + 1e-12)
    return pd.DataFrame(cols).dropna()


def icc1(M):
    A = np.asarray(M, float); n, k = A.shape
    gm = A.mean()
    msr = k * ((A.mean(1) - gm) ** 2).sum() / (n - 1)
    msw = ((A - A.mean(1, keepdims=True)) ** 2).sum() / (n * (k - 1))
    return (msr - msw) / (msr + (k - 1) * msw)


def perm_p(M, rng, nperm):
    A = np.asarray(M, float); obs = icc1(A); ge = 0
    for _ in range(nperm):
        P = np.column_stack([rng.permutation(A[:, b]) for b in range(A.shape[1])])
        ge += icc1(P) >= obs
    return obs, (ge + 1) / (nperm + 1)


def analyse(tissues, K, flt, ref, controls, rng, nperm, nrand, log, infos=None, weights=None):
    scores = {t: flight_scores(X, K, flt, ref) for t, X in tissues.items()}
    res = {}
    for g in [flt] + controls:
        M = block_matrix(scores, g, infos)
        if len(M) < 4 or M.shape[1] < 3:
            log(f"K={K} {g}: only {len(M)} complete animals / {M.shape[1]} blocks, skipped"); continue
        icc, p = perm_p(M, rng, nperm)
        res[g] = (icc, p, len(M), M.shape[1])
        log(f"K={K} {g}: n_animals={len(M)} blocks={M.shape[1]} ICC={icc:.3f} perm_p={p:.4f}")
        log(f"   block corr, {g}:\n" + M.corr().round(2).to_string())
        if weights:  # exploratory physiology anchor: animal mean score vs body weight
            w = pd.Series({a: weights.get((g, a), np.nan) for a in M.index}).dropna()
            if len(w) >= 5:
                from scipy.stats import spearmanr
                rho, pw = spearmanr(M.loc[w.index].mean(axis=1), w)
                log(f"   {g}: animal mean score vs body weight Spearman rho={rho:.2f} p={pw:.3f} (n={len(w)})")
    rand = []
    for _ in range(nrand):
        rs = {t: flight_scores(X, K, flt, ref, rng, random_axis=True) for t, X in tissues.items()}
        M = block_matrix(rs, flt, infos)
        if len(M) >= 4:
            rand.append(icc1(M))
    rand = np.array(rand)
    q95 = float(np.quantile(rand, 0.95)) if len(rand) else float("inf")
    log(f"K={K} random-axis {flt} ICC: mean={rand.mean() if len(rand) else float('nan'):.3f} q95={q95:.3f}")
    return res, q95


def verdict(res, q95, flt, controls):
    if flt not in res:
        return "FAIL", {"flight matrix": False}
    icc, p = res[flt][:2]
    checks = {"flight_perm_p<0.05": p < 0.05}
    for g in controls:
        checks[f"flight>{g}"] = icc > res.get(g, (-9,))[0]
    checks["flight>random_q95"] = icc > q95
    checks = {k: bool(v) for k, v in checks.items()}
    if all(checks.values()):
        return "PASS", checks
    return ("WEAK" if checks["flight_perm_p<0.05"] else "FAIL"), checks


# ---------------------------------------------------------------- self-test
def synthetic(rng, coupled, groups=("FLT", "GC", "VIV")):
    tissues = {}
    latent = rng.normal(size=9)
    for t in ["LVR", "LNG", "SPL", "ADR", "KDN", "TMS", "Cb", "R-TA", "R-EDL", "R-Quad", "R-SLS"]:
        base = rng.normal(8, 2, 3000); eff = np.zeros(3000); eff[:300] = rng.normal(0, 0.8, 300)
        cols = {}
        for g in groups:
            for i in range(9):
                s = (1.0 + 0.6 * (latent[i] if coupled else rng.normal())) if g == "FLT" else 0.0
                cols[(g, f"{g[0]}{i+1}")] = base + s * eff + rng.normal(0, 0.5, 3000)
        tissues[t] = pd.DataFrame(cols)
    return tissues


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--nperm", type=int, default=5000)
    ap.add_argument("--nrand", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261212)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    RES.mkdir(exist_ok=True)
    lines = []; log = lines.append

    if a.selftest:
        for coupled in (True, False):
            res, q95 = analyse(synthetic(rng, coupled), 200, "FLT", "GC", ["GC", "VIV"], rng, 1000, 50, log)
            v = verdict(res, q95, "FLT", ["GC", "VIV"])
            print(f"selftest coupled={coupled}: {v[0]} {v[1]}")
        (RES / "selftest_log.txt").write_text("\n".join(lines))
        return

    for name, studies, parser, flt, ref, controls in COHORTS:
        log(f"\n######## {name}")
        tissues, infos, weights = {}, {}, {}
        for osd, tis in studies.items():
            path = fetch_vst(osd)
            if path is None:
                print(f"{name} OSD-{osd} {tis}: no VST file, skipped"); continue
            try:
                meta = fetch_meta(osd)
            except Exception as e:
                meta = None; print(f"{name} OSD-{osd}: metadata unavailable ({type(e).__name__})")
            X, info = load_tissue(path, parser, meta)
            infos[tis] = info
            for ga, (_, wt) in info.items():
                if not np.isnan(wt):
                    weights.setdefault(ga, wt)
            counts = {g: sum(1 for k in X.columns if k[0] == g) for g in [flt] + controls}
            nb = len({v[0] for v in info.values()})
            print(f"{name} OSD-{osd} {tis}: animals per group {counts}; library batches {nb}")  # metadata only
            if counts[flt] >= 3 and counts[ref] >= 3:
                tissues[tis] = X
        verdicts = {}
        for K in (100, 200, 500):
            res, q95 = analyse(tissues, K, flt, ref, controls, rng, a.nperm, a.nrand, log, infos, weights)
            verdicts[K] = verdict(res, q95, flt, controls)
            log(f"K={K} VERDICT {verdicts[K]}")
        primary = verdicts[200][0]
        robust = all(v[0] == primary for v in verdicts.values())
        print(f"VERDICT {name} (primary K=200): {primary}; same at K=100/500: {robust}")
    (RES / "coupling_results.txt").write_text("\n".join(lines))
    print(f"Details written locally to {RES / 'coupling_results.txt'}")


if __name__ == "__main__":
    main()
