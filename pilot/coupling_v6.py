"""Cross-organ coupling pilot v6 (LOCAL ONLY). v6 (2026-12-13): generic-factor adjustment adj_genpc1 = within-group
PC1 of each tissue's NON-axis genes (top 2K |t| genes and IEG/clock removed), regressed out like any covariate -- tests
whether coupling is just a whole-transcriptome animal factor; --K sets the axis size for every check (run 100/200/500);
self-test adds a generic-factor artefact case. FREEZE edits (Fable/Neon path review): adj_genpc1 read ONE WAY only
(survives_generic flag; never feeds confound flags); within-group PC1 + quick-K blocks removed; two descriptive
generic diagnostics logged; floored-control CI logged only; --rsem normalisation parity; --power uses K + exclusion and
adds broad-coupled + generic cases. v5 (Neon review 2026-12-13): random-axis null samples genes AFTER the
IEG/clock exclusion (no index wrap); library-batch covariate (adj_batch); MHU-3 Nrf2KO arm defined but run only with --confirmatory.
v4 fixes from Fable review 2026-12-13 (FABLE_REVIEW_v3.md):
  - PASS requires the bootstrap CI of the flight-minus-control difference > 0 for every control
  - an adjustment that cannot be fitted in some (group, tissue) makes the variant N/E -- never a silent no-op
  - calibration permutes the REAL covariate across flight animals, same permutation in every tissue
  - columns standardised on the complete animals used, and re-standardised inside each bootstrap draw
  - flight vs control ICC compared at equal n (subsampling); bootstrap resamples both at the smaller n
  - random-axis null excludes IEG/clock genes like the real axis
v3 fixes from Fable review 2026-12-12:
  - a missing control group is a FAILED check, never a pass
  - random-axis null uses ONE random gene set per tissue per replicate (same genes for every animal)
  - pre-specified block rule: drop a tissue if its flight-group n < 80% of the best tissue's (keeps more complete animals)
  - bootstrap 90% CI for ICC(flight) - ICC(control), resampling animals within group
  - covariate adjustment within group per tissue: body/carcass weight, RNA integrity (QA score), IEG score, clock-gene score
  - MHU-3 (OSD-457, one file, 7 tissues, WT only) added as an untouched HELD-OUT cohort
Outputs: stdout = sample counts + categorical verdicts only; numbers -> results/coupling_v6_K<K>_results.txt

Usage (WSL):
  ~/.local/bin/uv run -q --no-project --with pandas --with scipy python coupling_v6.py
  ~/.local/bin/uv run -q --no-project --with pandas --with scipy python coupling_v6.py --selftest
  ... python coupling_v6.py --K 100      (and --K 500; default 200 = primary, see STEP2_READING_RULES.md)
  ... python coupling_v6.py --only RR-23 --rsem   (normalisation parity check)
  ... python coupling_v6.py --selftest --power 20
"""
import argparse, json, re, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RES = HERE / "results"
MUSCLES = {"R-TA", "R-EDL", "R-Quad", "R-SLS"}
IEG = ["ENSMUSG00000021250", "ENSMUSG00000003545", "ENSMUSG00000052684", "ENSMUSG00000052837", "ENSMUSG00000038418",
       "ENSMUSG00000037868", "ENSMUSG00000026628", "ENSMUSG00000091971", "ENSMUSG00000090877", "ENSMUSG00000024190",
       "ENSMUSG00000053560", "ENSMUSG00000003541", "ENSMUSG00000023034", "ENSMUSG00000044786", "ENSMUSG00000020423",
       "ENSMUSG00000003032"]
CLOCK = {"ENSMUSG00000055116": "Arntl", "ENSMUSG00000020893": "Per1", "ENSMUSG00000055866": "Per2",
         "ENSMUSG00000020889": "Nr1d1", "ENSMUSG00000021775": "Nr1d2", "ENSMUSG00000059824": "Dbp",
         "ENSMUSG00000020038": "Cry1", "ENSMUSG00000022389": "Tef"}


# ---------------------------------------------------------------- sample mappers: (name, meta row) -> (tissue, group, animal)
def map_rr23(name, row):
    m = re.match(r"^RR23_([^_]+)_([A-Z]+)_([A-Z]+\d+)(?:_techrep\d+)?$", name)
    return (m[1], m[2], m[3]) if m else None


def map_rr6(arm):
    def f(name, row):
        t = name.split("_")
        return (t[2], t[3], t[-1]) if len(t) >= 7 and t[4] == arm else None
    return f


def map_mhu3(genotype_word):
    def f(name, row):
        if row is None:
            return None
        g = str(row.get("study.factor value.genotype", "")).lower()
        if genotype_word not in g:
            return None
        fl = str(row.get("study.factor value.spaceflight", "")).lower()
        grp = "FLT" if "space" in fl else "GC" if "ground" in fl else None
        tis = str(row.get("study.factor value.tissue", ""))
        src = str(row.get("study.source name", ""))
        return (tis, grp, src) if grp and tis and src else None
    return f


COHORTS = [  # name, [osd...], mapper, flight, reference, controls, role
    ("RR-23", [463, 464, 506, 512, 513, 515, 525, 576, 665, 666, 770], map_rr23, "FLT", "GC", ["GC", "VIV"], "discovery"),
    ("RR-6 ISS-T", [243, 244, 245, 246, 247, 248], map_rr6("ISS-T"), "FLT", "GC", ["GC", "BSL"], "replication"),
    ("RR-6 LAR", [243, 244, 245, 246, 247, 248], map_rr6("LAR"), "FLT", "GC", ["GC", "BSL"], "replication"),
    ("MHU-3 WT", [457], map_mhu3("wild"), "FLT", "GC", ["GC"], "held-out"),
]
# CONFIRMATORY cohorts: do NOT run before the analysis plan is registered (--confirmatory). Running them now spends them.
CONFIRMATORY = [
    ("MHU-3 Nrf2KO", [457], map_mhu3("nrf2ko"), "FLT", "GC", ["GC"], "confirmatory"),
]


# ---------------------------------------------------------------- data access (public OSDR; cached in ./data)
def _get(url, dest=None):
    req = urllib.request.Request(url, headers={"User-Agent": "osdr-pilot/0.3"})
    with urllib.request.urlopen(req, timeout=600) as r:
        b = r.read()
    if dest:
        dest.write_bytes(b)
    return b


RSEM_MODE = False   # --rsem: use RSEM raw counts + per-tissue median-of-ratios for every cohort (normalisation parity check)


def fetch_vst(osd):
    DATA.mkdir(exist_ok=True)
    kinds = ["RSEM_Unnormalized_Counts"] if RSEM_MODE else ["VST_Counts", "RSEM_Unnormalized_Counts"]
    cached = [p for k in kinds for p in sorted(DATA.glob(f"GLDS-{osd}_*{k}*.csv"))]
    if cached:
        return cached[0]
    meta_path = DATA / f"meta3_OSD-{osd}.csv"
    if meta_path.exists():
        snames = set(pd.read_csv(meta_path, dtype=str)["id.sample name"].dropna())
        for p in [q for k in kinds for q in sorted(DATA.glob(f"GLDS-*_{k}*.csv"))]:
            if snames & set(pd.read_csv(p, nrows=0).columns[1:]):
                return p
    files = json.loads(_get(f"https://osdr.nasa.gov/osdr/data/osd/files/{osd}"))
    names = [f["file_name"] for f in files["studies"][f"OSD-{osd}"]["study_files"]]
    vst = [] if RSEM_MODE else [n for n in names if "VST_Counts" in n and n.endswith(".csv")]
    if not vst:  # fallback: raw RSEM counts, normalised per tissue in load_cohort (flagged RAW)
        vst = [n for n in names if "RSEM_Unnormalized_Counts" in n and n.endswith(".csv")]
        if not vst:
            return None
    pick = ([n for n in vst if "rRNArm" in n] or vst)[0]
    _get(f"https://osdr.nasa.gov/geode-py/ws/studies/OSD-{osd}/download?source=datamanager&file={pick}", DATA / pick)
    return DATA / pick


def fetch_meta(osd):
    DATA.mkdir(exist_ok=True)
    dest = DATA / f"meta3_OSD-{osd}.csv"
    if not dest.exists():
        _get(f"https://visualization.osdr.nasa.gov/biodata/api/v2/query/metadata/?id.accession=OSD-{osd}&study&assay&format=csv", dest)
    df = pd.read_csv(dest, dtype=str)
    df = df.drop_duplicates("id.sample name").set_index("id.sample name")
    return df


def num_col(df, *pats):
    for c in df.columns:
        if all(p in c.lower() for p in pats):
            return pd.to_numeric(df[c].str.extract(r"([0-9.]+)")[0], errors="coerce")
    return pd.Series(np.nan, index=df.index)


def load_cohort(osds, mapper):
    """-> tissues {tis: DataFrame genes x (grp, animal)}, cov {tis: DataFrame (grp, animal) x [weight, rin, batch]}"""
    tissues, cov = {}, {}
    for osd in osds:
        path = fetch_vst(osd)
        if path is None:
            print(f"  OSD-{osd}: no VST file"); continue
        meta = fetch_meta(osd)
        w, rin = num_col(meta, "weight"), num_col(meta, "qa score")
        bcol = next((c for c in meta.columns if "library batch" in c.lower()), None)
        df = pd.read_csv(path, index_col=0)
        df = df[~df.index.astype(str).str.startswith("ERCC")].select_dtypes("number")
        groups = {}
        for c in df.columns:
            row = meta.loc[c] if c in meta.index else None
            k = mapper(str(c), row)
            if k:
                groups.setdefault(k[0], {}).setdefault((k[1], k[2]), []).append(c)
        raw = "Unnormalized" in path.name
        if raw:
            print(f"  OSD-{osd}: {'RSEM mode' if RSEM_MODE else 'no VST table'}; using raw RSEM counts, median-of-ratios + log2 per tissue")
        for tis, ga in groups.items():
            if raw:
                cols = [c for cs in ga.values() for c in cs]
                R = df[cols]; R = R.loc[(R > 0).all(axis=1)]
                lg = np.log(R); sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))
                N = np.log2(df[cols].div(sf, axis=1) + 1)
                tissues[tis] = pd.DataFrame({k: N[cs].mean(axis=1) for k, cs in ga.items()})
            else:
                tissues[tis] = pd.DataFrame({k: df[cs].mean(axis=1) for k, cs in ga.items()})
            cov[tis] = pd.DataFrame({k: {"weight": w.reindex(cs).mean(), "rin": rin.reindex(cs).mean(),
                                         "batch": (meta.loc[[x for x in cs if x in meta.index], bcol].mode().iloc[0]
                                                   if bcol and any(x in meta.index for x in cs) else "NA")}
                                     for k, cs in ga.items()}).T
    return tissues, cov


# ---------------------------------------------------------------- scores
def _prep(X):
    X = X.loc[X.mean(axis=1) > np.percentile(X.mean(axis=1), 40)]
    return X.loc[X.var(axis=1) > 0]


def _prep_ex(X, exclude=()):
    X = _prep(X)
    if exclude:
        X = X.loc[~pd.Index([str(i).split(".")[0] for i in X.index]).isin(list(exclude))]
    return X


def flight_scores(X, K, flt, ref, rand_idx=None, rand_sgn=None, exclude=()):
    X = _prep_ex(X, exclude)
    vals = X.values; grp = np.array([g for g, _ in X.columns]); out = {}
    for j, key in enumerate(X.columns):
        keep = np.ones(len(grp), bool); keep[j] = False
        f = vals[:, keep & (grp == flt)]; c = vals[:, keep & (grp == ref)]
        mf, mc = f.mean(1), c.mean(1); vf, vc = f.var(1, ddof=1), c.var(1, ddof=1)
        sd = np.sqrt((vf + vc) / 2) + 1e-6
        if rand_idx is not None:
            idx, sgn = rand_idx, rand_sgn                     # SAME random genes for every animal (sampled after exclusion)
        else:
            t = (mf - mc) / np.sqrt(vf / f.shape[1] + vc / c.shape[1] + 1e-12)
            idx = np.argsort(-np.abs(t))[:K]; sgn = np.sign(t[idx])
        out[key] = float(np.mean(sgn * (vals[idx, j] - mc[idx]) / sd[idx]))
    return pd.Series(out)


def generic_pc1(X, flt, ref, K, exclude=(), diag=None):
    """per-animal generic factor: within-group PC1 score of genes OUTSIDE the flight axis. Axis genes = top 2K by
    full-data |Welch t| (a superset of every leave-one-out axis), plus IEG/clock removed. Sign is irrelevant (used
    only as a regression covariate). Returns Series indexed by (group, animal)."""
    Xp = _prep_ex(X, exclude); grp = np.array([g for g, _ in Xp.columns]); v = Xp.values
    f, c = v[:, grp == flt], v[:, grp == ref]
    t = (f.mean(1) - c.mean(1)) / np.sqrt(f.var(1, ddof=1) / f.shape[1] + c.var(1, ddof=1) / c.shape[1] + 1e-12)
    keep = np.ones(len(v), bool); keep[np.argsort(-np.abs(t))[:2 * K]] = False
    out = []
    for g in sorted(set(grp)):
        cols = [col for col, gg in zip(Xp.columns, grp) if gg == g]
        if len(cols) < 3:
            continue
        G = Xp.loc[keep, cols].values; G = G - G.mean(1, keepdims=True)
        G = G / (G.std(1, ddof=1, keepdims=True) + 1e-6)           # gene-standardised: no single high-variance gene dominates
        U, S, Vt = np.linalg.svd(G, full_matrices=False)
        out.append(pd.Series(Vt[0] * S[0], index=cols))
        if diag is not None and g == flt:
            dif = (f.mean(1) - c.mean(1))[keep]
            diag["absr_load_vs_flightdiff"] = float(abs(np.corrcoef(U[:, 0], dif)[0, 1]))
    return pd.concat(out) if out else None


def gene_set_score(X, ref, ids):
    idx = pd.Index([str(i).split(".")[0] for i in X.index]); V = X.loc[idx.isin(list(ids))]
    if len(V) == 0:
        return None, 0
    grp = np.array([g for g, _ in X.columns])
    mu = V.loc[:, grp == ref].mean(axis=1); sd = V.std(axis=1, ddof=1) + 1e-6
    return V.sub(mu, axis=0).div(sd, axis=0).mean(axis=0), len(V)


# ---------------------------------------------------------------- matrix, adjustment, statistics
def choose_blocks(tissues, flt):
    n = {t: sum(1 for g, _ in X.columns if g == flt) for t, X in tissues.items()}
    best = max(n.values())
    return [t for t in tissues if n[t] >= 0.8 * best]


def adjust(scores, covs, group, skipped=None, applied=None):
    """regress per-animal covariates out of each tissue's scores, within group. covs: {tis: DataFrame (g,a) x cols}.
    A covariate that is absent for the whole tissue (e.g. no weight field) is not a covariate. Any other reason
    the model cannot be fitted (partial NaN, too few animals for the covariates) is recorded in `skipped`
    -- never silently ignored."""
    out = {}
    for t, s in scores.items():
        s2 = s.copy(); k = [i for i in s.index if i[0] == group]
        C = covs.get(t)
        if C is not None:
            Ck = C.reindex(k).astype(float)
            Ck = Ck.loc[:, Ck.notna().any()]
            Ck = Ck.loc[:, ~(Ck.notna().all() & (Ck.std() == 0))]   # constant column carries no information
            # indicator (0/1) columns with <2 animals on either side would fit single animals exactly: drop them
            ind = [c for c in Ck.columns if Ck[c].dropna().isin([0.0, 1.0]).all()]
            Ck = Ck.drop(columns=[c for c in ind if min((Ck[c] == 1).sum(), (Ck[c] == 0).sum()) < 2])
            if Ck.shape[1]:
                if len(k) >= 5 and Ck.notna().all().all() and len(k) - Ck.shape[1] >= 4:
                    A = np.column_stack([np.ones(len(k)), Ck.values]); y = s.loc[k].values
                    beta = np.linalg.lstsq(A, y, rcond=None)[0]; s2.loc[k] = y - A[:, 1:] @ beta[1:]
                    if applied is not None:
                        applied.append((group, t))
                elif skipped is not None:
                    skipped.append((group, t, len(k), Ck.shape[1]))
        out[t] = s2
    return out


def zcols(A):
    A = np.asarray(A, float)
    return (A - A.mean(0)) / (A.std(0, ddof=1) + 1e-12)


def block_matrix(scores, group, blocks):
    """animals x organ-blocks; columns standardised on the COMPLETE animals actually used"""
    cols, mus = {}, []
    for tis in blocks:
        s = scores[tis]; s = s[[k for k in s.index if k[0] == group]]
        if len(s) < 3:
            continue
        s.index = [a for _, a in s.index]
        z = (s - s.mean()) / (s.std(ddof=1) + 1e-12)
        (mus.append(z) if tis in MUSCLES else cols.__setitem__(tis, z))
    if mus:
        cols["MUSCLE"] = pd.concat(mus, axis=1).mean(axis=1)
    M = pd.DataFrame(cols).dropna()
    return (M - M.mean()) / (M.std(ddof=1) + 1e-12) if len(M) > 1 else M


def icc1(A):
    A = np.asarray(A, float); n, k = A.shape; gm = A.mean()
    msr = k * ((A.mean(1) - gm) ** 2).sum() / (n - 1)
    msw = ((A - A.mean(1, keepdims=True)) ** 2).sum() / (n * (k - 1))
    return (msr - msw) / (msr + (k - 1) * msw)


def perm_p(M, rng, nperm):
    A = np.asarray(M, float); obs = icc1(A); ge = 0
    for _ in range(nperm):
        ge += icc1(np.column_stack([rng.permutation(A[:, b]) for b in range(A.shape[1])])) >= obs
    return obs, (ge + 1) / (nperm + 1)


def icc_at(M, m, rng, ns=500):
    """ICC at sample size m: exact if len(M)==m, else mean over subsets of m animals (equal-n comparison)"""
    A = np.asarray(M, float)
    if len(A) == m:
        return icc1(zcols(A))
    return float(np.mean([icc1(zcols(A[rng.choice(len(A), m, replace=False)])) for _ in range(ns)]))


def boot_diff(Mf, Mc, rng, nb=2000):
    """approximate 90% CI of ICC(flight)-ICC(control); both resampled at the SMALLER n; re-standardised per draw"""
    A, B = np.asarray(Mf, float), np.asarray(Mc, float); m = min(len(A), len(B)); d = []; dfl = []
    for _ in range(nb):
        a = A[rng.integers(0, len(A), m)]; b = B[rng.integers(0, len(B), m)]
        if np.all(a.std(0) > 0) and np.all(b.std(0) > 0):
            ia, ib = icc1(zcols(a)), icc1(zcols(b)); d.append(ia - ib); dfl.append(ia - max(0.0, ib))
    if not d:
        return np.nan, np.nan, np.nan, np.nan
    lo, hi = np.quantile(d, [0.05, 0.95]); flo, fhi = np.quantile(dfl, [0.05, 0.95])
    return lo, hi, flo, fhi


def evaluate(tissues, covs_by_variant, flt, ref, controls, blocks, rng, nperm, nrand, log, K=200, exclude=()):
    """returns {variant: (verdict, checks, icc_flight)}. PASS needs ALL of: permutation p, flight > every control at
    equal n, bootstrap CI of the difference > 0 for every control, flight > random-axis q95.
    A variant whose adjustment could not be fitted in some (group, tissue) is N/E (not estimable), not PASS/FAIL."""
    scores = {t: flight_scores(tissues[t], K, flt, ref, exclude=exclude) for t in blocks}
    out = {}
    for var, covs in covs_by_variant.items():
        Ms, skipped, applied = {}, [], []
        for g in [flt] + controls:
            sc = adjust(scores, covs, g, skipped, applied) if covs else scores
            M = block_matrix(sc, g, blocks)
            if len(M) >= 4 and M.shape[1] >= 3:
                Ms[g] = M
        if skipped:
            for g, t, n, c in skipped:
                log(f"[{var}] NOT ESTIMABLE: group {g} tissue {t} n={n} covariates={c}")
            out[var] = ("N/E", {"not_estimable": sorted({f"{g}:{t}" for g, t, _, _ in skipped})}, np.nan); continue
        if covs and not any(g == flt for g, _ in applied):
            log(f"[{var}] NO COVARIATE AVAILABLE in any block"); out[var] = ("N/A", {"no_covariate": True}, np.nan); continue
        checks = {}
        if flt not in Ms:
            out[var] = ("FAIL", {"flight matrix": False}, np.nan); log(f"[{var}] flight matrix unavailable"); continue
        icc, p = perm_p(Ms[flt], rng, nperm); checks["flight_perm_p<0.05"] = p < 0.05
        log(f"[{var}] {flt}: n={len(Ms[flt])} blocks={Ms[flt].shape[1]} ICC={icc:.3f} p={p:.4f}")
        for g in controls:
            if g not in Ms:
                checks[f"flight>{g}"] = False; checks[f"diffCI>0 vs {g}"] = False
                log(f"[{var}] {g}: MISSING (counted as failed check)"); continue
            m = min(len(Ms[flt]), len(Ms[g]))
            fi, gi = icc_at(Ms[flt], m, rng), icc_at(Ms[g], m, rng); lo, hi, flo, fhi = boot_diff(Ms[flt], Ms[g], rng)
            checks[f"flight>{g}"] = fi > gi; checks[f"diffCI>0 vs {g}"] = bool(lo > 0)
            log(f"[{var}] {g}: n={len(Ms[g])} at m={m}: ICC flight={fi:.3f} {g}={gi:.3f}; diff ~90% CI [{lo:.3f},{hi:.3f}] (floored-control CI [{flo:.3f},{fhi:.3f}], log only)")
        rand = []
        for _ in range(nrand):
            rsc = {}
            for t in blocks:
                Xp = _prep_ex(tissues[t], exclude); idx = rng.choice(len(Xp), K, replace=False); sgn = rng.choice([-1.0, 1.0], K)
                rsc[t] = flight_scores(tissues[t], K, flt, ref, rand_idx=idx, rand_sgn=sgn, exclude=exclude)
            rsc = adjust(rsc, covs, flt) if covs else rsc
            M = block_matrix(rsc, flt, blocks)
            if len(M) >= 4 and M.shape[1] >= 3:
                rand.append(icc1(M))
        q95 = float(np.quantile(rand, 0.95)) if rand else np.inf
        checks["flight>random_q95"] = icc > q95
        log(f"[{var}] random-axis ICC mean={np.mean(rand) if rand else np.nan:.3f} q95={q95:.3f}")
        core = [checks["flight_perm_p<0.05"], checks["flight>random_q95"]] + \
               [checks[f"flight>{g}"] for g in controls] + [checks[f"diffCI>0 vs {g}"] for g in controls]
        v = "PASS" if all(core) else "WEAK" if checks["flight_perm_p<0.05"] else "FAIL"
        out[var] = (v, {k: bool(x) for k, x in checks.items()}, icc)
    return out


def permute_covs(covs, flt, animals, rng):
    """same permutation of complete flight animals applied in EVERY tissue (keeps cross-tissue covariate structure)"""
    pm = dict(zip(animals, rng.permutation(animals)))
    out = {}
    for t, C in covs.items():
        C2 = C.copy(); rows = [i for i in C.index if i[0] == flt and i[1] in pm]
        C2.loc[rows] = C.reindex([(flt, pm[a]) for _, a in rows]).values
        out[t] = C2
    return out


def calib_pct(sc0, covs, flt, blocks, icc_real, rng, ncalib):
    """share of within-flight covariate permutations that leave LESS coupling than the real covariate does"""
    animals = list(block_matrix(sc0, flt, blocks).index); vals = []
    for _ in range(ncalib):
        M = block_matrix(adjust(sc0, permute_covs(covs, flt, animals, rng), flt), flt, blocks)
        if len(M) >= 4:
            vals.append(icc1(M))
    return float((np.array(vals) <= icc_real).mean()) if vals else np.nan


def cat(frac):
    return "n/a" if not np.isfinite(frac) else (">=75%" if frac >= 0.75 else "50-75%" if frac >= 0.5 else "<50%")


QC = {}  # {tis: DataFrame index (grp, animal) cols PC1, PC2}; filled by load_cohort when qc files exist


def load_qc(osds, mapper):
    import qc_check
    out = {}
    for osd in osds:
        try:
            q = qc_check.fetch_qc(osd)
        except Exception:
            q = None
        if q is None:
            continue
        meta = fetch_meta(osd)
        def parser(name):
            row = meta.loc[name] if name in meta.index else None
            return mapper(name, row)
        df = pd.read_csv(q)
        col = max(df.columns, key=lambda c: sum(parser(str(v)) is not None for v in df[c]))
        df = df[[parser(str(v)) is not None for v in df[col]]]
        if len(df) < 6:
            continue
        keys = [parser(str(v)) for v in df[col]]
        num = df.select_dtypes("number"); num = num.loc[:, num.std() > 0]
        num.index = pd.MultiIndex.from_tuples(keys)
        for tis in sorted({k[0] for k in keys}):
            sub = num.xs(tis, level=0).groupby(level=[0, 1]).mean()
            Z = ((sub - sub.mean()) / sub.std()).fillna(0)
            U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
            out[tis] = pd.DataFrame(U[:, :2] * S[:2], index=list(Z.index), columns=["PC1", "PC2"])
    return out


def run_cohort(name, tissues, cov, flt, ref, controls, rng, a, log):
    blocks = choose_blocks(tissues, flt)
    animals = {g: len(set.intersection(*[{x for gg, x in tissues[t].columns if gg == g} for t in blocks])) for g in [flt] + controls}
    print(f"{name}: blocks used {len(blocks)}/{len(tissues)}; complete animals {animals}")
    iegs = {t: gene_set_score(tissues[t], ref, IEG)[0] for t in blocks}
    clk = {t: gene_set_score(tissues[t], ref, CLOCK)[0] for t in blocks}
    K = a.K; excl = set(IEG) | set(CLOCK)
    gpc = {t: generic_pc1(tissues[t], flt, ref, K, excl) for t in blocks}
    def covset(cols):
        d = {}
        for t in blocks:
            C = pd.DataFrame(index=tissues[t].columns)
            if "weight" in cols: C["weight"] = cov[t]["weight"].reindex(C.index).astype(float)
            if "rin" in cols: C["rin"] = cov[t]["rin"].reindex(C.index).astype(float)
            if "batch" in cols:
                b = cov[t]["batch"].reindex(C.index).astype(str)
                if b.nunique() > 1 and not b.isin(["NA", "nan"]).all():
                    for lev in sorted(b.unique())[1:]:
                        C[f"batch_{lev}"] = (b == lev).astype(float)
            if "ieg" in cols and iegs[t] is not None: C["ieg"] = iegs[t].reindex(C.index)
            if "clock" in cols and clk[t] is not None: C["clock"] = clk[t].reindex(C.index)
            if "genpc1" in cols and gpc[t] is not None: C["genpc1"] = gpc[t].reindex(C.index)
            for pc in ("PC1", "PC2"):
                if f"qc{pc}" in cols and t in QC: C[f"qc{pc}"] = QC[t][pc].reindex(C.index)
            for r in range(cols.count("rand")):
                C[f"rand{r}"] = rng.normal(size=len(C))
            d[t] = C
        return d
    variants = {"base": None, "adj_weight": covset(["weight"]), "adj_rin": covset(["rin"]), "adj_batch": covset(["batch"]),
                "adj_ieg": covset(["ieg"]), "adj_clock": covset(["clock"]), "adj_ieg_clock": covset(["ieg", "clock"]), "adj_qc1": covset(["qcPC1"]), "adj_qc2": covset(["qcPC1", "qcPC2"]),
                "adj_genpc1": covset(["genpc1"]),
                "adj_all": covset(["weight", "rin", "ieg", "clock", "qcPC1"])}
    avail = {c: int(sum(cov[t][c].astype(float).notna().sum() > 0 for t in blocks)) for c in ["weight", "rin"]}
    print(f"{name}: tissues with weight={avail['weight']} rin={avail['rin']} qc={sum(t in QC for t in blocks)} of {len(blocks)}")
    res = evaluate(tissues, variants, flt, ref, controls, blocks, rng, a.nperm, a.nrand, log, K=K,
                   exclude=excl)
    base = res["base"][2]
    # calibration: permute the REAL covariates across complete flight animals (same permutation in every tissue),
    # ncalib draws; flag if the real covariate leaves less coupling than 95% of permuted ones
    sc0 = {t: flight_scores(tissues[t], K, flt, ref, exclude=excl) for t in blocks}
    for var, (v, checks, icc) in res.items():
        if var == "base" or v in ("N/E", "N/A") or not np.isfinite(icc):
            continue
        if var == "adj_genpc1":   # ONE-WAY reading (STEP2_READING_RULES.md s2): loss = "not separable", never a confound
            checks["survives_generic(one-way)"] = bool(checks["flight_perm_p<0.05"] and checks["flight>random_q95"])
            continue
        pct = calib_pct(sc0, variants[var], flt, blocks, icc, rng, a.ncalib)
        frac = icc / base if np.isfinite(base) and base > 0 else np.nan
        checks["drop_beyond_chance(p<0.05)"] = bool(pct < 0.05)
        checks["material_confound(beyond_chance&retained<75%)"] = bool(pct < 0.05 and frac < 0.75)
        log(f"[{var}] permutation-calibration percentile={pct:.3f}")
    for var, (v, checks, icc) in res.items():
        frac = icc / base if np.isfinite(base) and base > 0 and np.isfinite(icc) else np.nan
        print(f"  {name} [{var}] {v} retained {cat(frac) if var != 'base' else '-'} {checks}")
        log(f"[{var}] verdict {v} retained={frac:.2f} {checks}")
    # Generic-factor diagnostics (descriptive only; STEP2_READING_RULES.md s3)
    for t in blocks:
        dg = {}; generic_pc1(tissues[t], flt, ref, K, excl, diag=dg)
        if dg:
            log(f"[genpc1_diag] {t}: |corr(flight PC1 loadings, non-axis flight-minus-{ref} diff)|={dg['absr_load_vs_flightdiff']:.3f}")
    for g in [flt] + controls:
        M = pd.DataFrame({t: gpc[t][[k for k in gpc[t].index if k[0] == g]].set_axis(
            [a2 for _, a2 in [k for k in gpc[t].index if k[0] == g]]) for t in blocks if gpc[t] is not None}).dropna()
        if len(M) >= 4 and M.shape[1] >= 3:
            R = np.corrcoef(M.values.T); iu = np.triu_indices(M.shape[1], 1)
            log(f"[genpc1_diag] {g}: cross-organ mean r^2 of generic PC1={np.mean(R[iu] ** 2):.3f} n={len(M)} "
                f"blocks={M.shape[1]} (null ~{1 / (len(M) - 1):.3f})")
    return res


# ---------------------------------------------------------------- self-test (synthetic)
def synthetic(rng, coupled, artefact=False, n=9, generic=False, broad=False):
    """generic=True: a flight-only animal factor (e.g. dissection-day stress / RNA state) that moves ALL genes in every
    organ, with loadings partly aligned to the flight axis -> fake coupling that adj_genpc1 should remove"""
    tissues, cov = {}, {}
    lat = rng.normal(size=n); wt = rng.normal(30, 2, n); gen = rng.normal(size=n)
    for t in ["LVR", "LNG", "SPL", "ADR", "KDN", "TMS"]:
        base = rng.normal(8, 2, 3000); ng = 1500 if broad else 300
        eff = np.zeros(3000); eff[:ng] = rng.normal(0, 0.8, ng)
        load = rng.normal(0, 1, 3000); load[:ng] += 0.8 * np.sign(eff[:ng])
        cols, cv = {}, {}
        for g in ("FLT", "GC", "VIV"):
            for i in range(n):
                drive = (wt[i] - 30) / 2 if artefact else lat[i]
                s = (1 + 0.6 * (drive if (coupled or artefact) else rng.normal())) if g == "FLT" else 0
                gx = 0.3 * gen[i] * load if (generic and g == "FLT") else 0
                cols[(g, f"A{i}")] = base + s * eff + gx + rng.normal(0, 0.5, 3000)
                cv[(g, f"A{i}")] = {"weight": wt[i] if g == "FLT" else rng.normal(30, 2), "rin": rng.normal(8, .5), "batch": "NA"}
        tissues[t] = pd.DataFrame(cols); cov[t] = pd.DataFrame(cv).T
    return tissues, cov


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--nperm", type=int, default=5000)
    ap.add_argument("--nrand", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--ncalib", type=int, default=200)
    ap.add_argument("--power", type=int, default=0, help="selftest: N synthetic reps per n for calibration power")
    ap.add_argument("--confirmatory", action="store_true", help="run CONFIRMATORY cohorts (only after registration)")
    ap.add_argument("--only", default="", help="run only cohorts whose name contains this text")
    ap.add_argument("--K", type=int, default=200, help="flight-axis size (genes) for every check")
    ap.add_argument("--rsem", action="store_true", help="RSEM raw counts + per-tissue median-of-ratios for every cohort")
    a = ap.parse_args(); global RSEM_MODE; RSEM_MODE = a.rsem; rng = np.random.default_rng(a.seed); RES.mkdir(exist_ok=True)
    lines = []; log = lines.append
    if a.selftest:
        a.nperm, a.nrand = 500, 30
        for lab, kw in [("coupled", dict(coupled=True)), ("null", dict(coupled=False)), ("weight-artefact", dict(coupled=False, artefact=True)),
                        ("generic-artefact", dict(coupled=False, generic=True))]:
            t, c = synthetic(rng, **kw); print(f"== selftest {lab}")
            run_cohort("synthetic", t, c, "FLT", "GC", ["GC", "VIV"], rng, a, log)
        ex = set(IEG) | set(CLOCK)
        for n in (6, 9) if a.power else ():
            hit = {"weight-artefact": 0, "coupled": 0}
            surv = {"coupled": 0, "broad-coupled": 0, "generic-artefact": 0}
            for _ in range(a.power):
                for lab, kw in [("weight-artefact", dict(coupled=False, artefact=True)), ("coupled", dict(coupled=True)),
                                ("broad-coupled", dict(coupled=True, broad=True)), ("generic-artefact", dict(coupled=False, generic=True))]:
                    t, c = synthetic(rng, n=n, **kw); blocks = list(t)
                    sc = {b: flight_scores(t[b], a.K, "FLT", "GC", exclude=ex) for b in blocks}
                    if lab in hit:
                        covs = {b: pd.DataFrame({"weight": c[b]["weight"].astype(float)}) for b in blocks}
                        icc = icc1(block_matrix(adjust(sc, covs, "FLT"), "FLT", blocks))
                        hit[lab] += calib_pct(sc, covs, "FLT", blocks, icc, rng, 200) < 0.05
                    if lab in surv:   # adj_genpc1 one-way check: coupling survives = perm p < 0.05 after adjustment
                        gc = {b: pd.DataFrame({"genpc1": generic_pc1(t[b], "FLT", "GC", a.K, ex)}) for b in blocks}
                        surv[lab] += perm_p(block_matrix(adjust(sc, gc, "FLT"), "FLT", blocks), rng, 500)[1] < 0.05
            print(f"== power n={n} K={a.K}: weight flag fires {hit['weight-artefact']}/{a.power} (true weight artefact), "
                  f"{hit['coupled']}/{a.power} (genuine coupling, false alarm)")
            print(f"== power n={n} K={a.K}: coupling survives adj_genpc1 in {surv['coupled']}/{a.power} coupled, "
                  f"{surv['broad-coupled']}/{a.power} broad-coupled, {surv['generic-artefact']}/{a.power} generic-artefact")
        ST = HERE / "selftest"; ST.mkdir(exist_ok=True)
        (ST / f"selftest_v6_K{a.K}{'_power' if a.power else ''}_log.txt").write_text("\n".join(lines)); return
    for name, osds, mapper, flt, ref, controls, role in (CONFIRMATORY if a.confirmatory else COHORTS):
        if a.only and a.only not in name:
            continue
        log(f"\n######## {name} ({role})"); print(f"== {name} ({role})")
        tissues, cov = load_cohort(osds, mapper)
        QC.clear(); QC.update(load_qc(osds, mapper))
        for t, X in tissues.items():
            print(f"  {t}: animals per group {dict(pd.Series([g for g, _ in X.columns]).value_counts())}")
        if len(tissues) < 3:
            print("  too few tissues"); continue
        run_cohort(name, tissues, cov, flt, ref, controls, rng, a, log)
    out = RES / f"coupling_v6_K{a.K}{'_rsem' if a.rsem else ''}_results{'_' + a.only.replace(' ', '_') if a.only else ''}.txt"
    out.write_text("\n".join(lines))
    print(f"Details written locally to {out}")


if __name__ == "__main__":
    main()
