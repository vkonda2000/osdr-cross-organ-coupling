"""Cross-organ coupling pilot v3 (LOCAL ONLY). Fixes from Fable review 2026-12-12:
  - a missing control group is a FAILED check, never a pass
  - random-axis null uses ONE random gene set per tissue per replicate (same genes for every animal)
  - pre-specified block rule: drop a tissue if its flight-group n < 80% of the best tissue's (keeps more complete animals)
  - bootstrap 90% CI for ICC(flight) - ICC(control), resampling animals within group
  - covariate adjustment within group per tissue: body/carcass weight, RNA integrity (QA score), IEG score, clock-gene score
  - MHU-3 (OSD-457, one file, 7 tissues, WT only) added as an untouched HELD-OUT cohort
Outputs: stdout = sample counts + categorical verdicts only; numbers -> results/coupling_v3_results.txt

Usage (WSL):
  ~/.local/bin/uv run -q --no-project --with pandas --with scipy python coupling_v3.py
  ~/.local/bin/uv run -q --no-project --with pandas --with scipy python coupling_v3.py --selftest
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


# ---------------------------------------------------------------- data access (public OSDR; cached in ./data)
def _get(url, dest=None):
    req = urllib.request.Request(url, headers={"User-Agent": "osdr-pilot/0.3"})
    with urllib.request.urlopen(req, timeout=600) as r:
        b = r.read()
    if dest:
        dest.write_bytes(b)
    return b


def fetch_vst(osd):
    DATA.mkdir(exist_ok=True)
    cached = sorted(DATA.glob(f"GLDS-{osd}_*VST_Counts*.csv")) or sorted(DATA.glob(f"GLDS-{osd}_*RSEM_Unnormalized_Counts*.csv"))
    if cached:
        return cached[0]
    files = json.loads(_get(f"https://osdr.nasa.gov/osdr/data/osd/files/{osd}"))
    names = [f["file_name"] for f in files["studies"][f"OSD-{osd}"]["study_files"]]
    vst = [n for n in names if "VST_Counts" in n and n.endswith(".csv")]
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
            print(f"  OSD-{osd}: no VST table; using raw RSEM counts, median-of-ratios + log2 per tissue")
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


def flight_scores(X, K, flt, ref, rand_idx=None, rand_sgn=None, exclude=()):
    X = _prep(X)
    if exclude:
        X = X.loc[~pd.Index([str(i).split(".")[0] for i in X.index]).isin(list(exclude))]
    vals = X.values; grp = np.array([g for g, _ in X.columns]); out = {}
    for j, key in enumerate(X.columns):
        keep = np.ones(len(grp), bool); keep[j] = False
        f = vals[:, keep & (grp == flt)]; c = vals[:, keep & (grp == ref)]
        mf, mc = f.mean(1), c.mean(1); vf, vc = f.var(1, ddof=1), c.var(1, ddof=1)
        sd = np.sqrt((vf + vc) / 2) + 1e-6
        if rand_idx is not None:
            idx, sgn = rand_idx % len(mf), rand_sgn           # SAME random genes for every animal
        else:
            t = (mf - mc) / np.sqrt(vf / f.shape[1] + vc / c.shape[1] + 1e-12)
            idx = np.argsort(-np.abs(t))[:K]; sgn = np.sign(t[idx])
        out[key] = float(np.mean(sgn * (vals[idx, j] - mc[idx]) / sd[idx]))
    return pd.Series(out)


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


def adjust(scores, covs, group):
    """regress per-animal covariates out of each tissue's scores, within group. covs: {tis: DataFrame (g,a) x cols}"""
    out = {}
    for t, s in scores.items():
        s2 = s.copy(); k = [i for i in s.index if i[0] == group]
        C = covs.get(t)
        if C is not None and len(k) >= 5:
            Ck = C.reindex(k).astype(float)
            Ck = Ck.loc[:, Ck.notna().all() & (Ck.std() > 0)]
            if Ck.shape[1] and len(k) - Ck.shape[1] >= 4:
                A = np.column_stack([np.ones(len(k)), Ck.values]); y = s.loc[k].values
                beta = np.linalg.lstsq(A, y, rcond=None)[0]; s2.loc[k] = y - A[:, 1:] @ beta[1:]
        out[t] = s2
    return out


def block_matrix(scores, group, blocks):
    cols, mus = {}, []
    for tis in blocks:
        s = scores[tis]; s = s[[k for k in s.index if k[0] == group]]
        if len(s) < 3:
            continue
        s.index = [a for _, a in s.index]
        z = (s - s.mean()) / (s.std(ddof=1) + 1e-12)
        (mus.append(z) if tis in MUSCLES else cols.__setitem__(tis, z))
    if mus:
        mm = pd.concat(mus, axis=1).mean(axis=1); cols["MUSCLE"] = (mm - mm.mean()) / (mm.std(ddof=1) + 1e-12)
    return pd.DataFrame(cols).dropna()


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


def boot_diff(Mf, Mc, rng, nb=2000):
    A, B = np.asarray(Mf, float), np.asarray(Mc, float); d = []
    for _ in range(nb):
        a = A[rng.integers(0, len(A), len(A))]; b = B[rng.integers(0, len(B), len(B))]
        if np.all(a.std(0) > 0) and np.all(b.std(0) > 0):
            d.append(icc1(a) - icc1(b))
    return np.quantile(d, [0.05, 0.95]) if d else (np.nan, np.nan)


def evaluate(tissues, covs_by_variant, flt, ref, controls, blocks, rng, nperm, nrand, log, K=200, exclude=()):
    """returns {variant: (verdict, checks, icc_flight)} — variant 'base' plus covariate-adjusted ones"""
    scores = {t: flight_scores(tissues[t], K, flt, ref, exclude=exclude) for t in blocks}
    out = {}
    for var, covs in covs_by_variant.items():
        Ms = {}
        for g in [flt] + controls:
            sc = adjust(scores, covs, g) if covs else scores
            M = block_matrix(sc, g, blocks)
            if len(M) >= 4 and M.shape[1] >= 3:
                Ms[g] = M
        checks = {}
        if flt not in Ms:
            out[var] = ("FAIL", {"flight matrix": False}, np.nan); log(f"[{var}] flight matrix unavailable"); continue
        icc, p = perm_p(Ms[flt], rng, nperm); checks["flight_perm_p<0.05"] = p < 0.05
        log(f"[{var}] {flt}: n={len(Ms[flt])} blocks={Ms[flt].shape[1]} ICC={icc:.3f} p={p:.4f}")
        for g in controls:
            if g not in Ms:
                checks[f"flight>{g}"] = False; log(f"[{var}] {g}: MISSING (counted as failed check)"); continue
            ig = icc1(Ms[g]); lo, hi = boot_diff(Ms[flt], Ms[g], rng)
            checks[f"flight>{g}"] = icc > ig; checks[f"diffCI>0 vs {g}"] = bool(lo > 0)
            log(f"[{var}] {g}: n={len(Ms[g])} ICC={ig:.3f}; diff 90% CI [{lo:.3f},{hi:.3f}]")
        rand = []
        for _ in range(nrand):
            rsc = {}
            for t in blocks:
                Xp = _prep(tissues[t]); idx = rng.choice(len(Xp), K, replace=False); sgn = rng.choice([-1.0, 1.0], K)
                rsc[t] = flight_scores(tissues[t], K, flt, ref, rand_idx=idx, rand_sgn=sgn)
            rsc = adjust(rsc, covs, flt) if covs else rsc
            M = block_matrix(rsc, flt, blocks)
            if len(M) >= 4 and M.shape[1] >= 3:
                rand.append(icc1(M))
        q95 = float(np.quantile(rand, 0.95)) if rand else np.inf
        checks["flight>random_q95"] = icc > q95
        log(f"[{var}] random-axis ICC mean={np.mean(rand) if rand else np.nan:.3f} q95={q95:.3f}")
        core = [checks["flight_perm_p<0.05"], checks["flight>random_q95"]] + [checks[f"flight>{g}"] for g in controls]
        v = "PASS" if all(core) else "WEAK" if checks["flight_perm_p<0.05"] else "FAIL"
        out[var] = (v, {k: bool(x) for k, x in checks.items()}, icc)
    return out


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
    def covset(cols):
        d = {}
        for t in blocks:
            C = pd.DataFrame(index=tissues[t].columns)
            if "weight" in cols: C["weight"] = cov[t]["weight"].reindex(C.index).astype(float)
            if "rin" in cols: C["rin"] = cov[t]["rin"].reindex(C.index).astype(float)
            if "ieg" in cols and iegs[t] is not None: C["ieg"] = iegs[t].reindex(C.index)
            if "clock" in cols and clk[t] is not None: C["clock"] = clk[t].reindex(C.index)
            for pc in ("PC1", "PC2"):
                if f"qc{pc}" in cols and t in QC: C[f"qc{pc}"] = QC[t][pc].reindex(C.index)
            for r in range(cols.count("rand")):
                C[f"rand{r}"] = rng.normal(size=len(C))
            d[t] = C
        return d
    variants = {"base": None, "adj_weight": covset(["weight"]), "adj_rin": covset(["rin"]),
                "adj_ieg": covset(["ieg"]), "adj_clock": covset(["clock"]), "adj_ieg_clock": covset(["ieg", "clock"]), "adj_qc1": covset(["qcPC1"]), "adj_qc2": covset(["qcPC1", "qcPC2"]),
                "adj_all": covset(["weight", "rin", "ieg", "clock", "qcPC1"])}
    avail = {c: int(sum(cov[t][c].astype(float).notna().sum() > 0 for t in blocks)) for c in ["weight", "rin"]}
    print(f"{name}: tissues with weight={avail['weight']} rin={avail['rin']} qc={sum(t in QC for t in blocks)} of {len(blocks)}")
    res = evaluate(tissues, variants, flt, ref, controls, blocks, rng, a.nperm, a.nrand, log,
                   exclude=set(IEG) | set(CLOCK))
    base = res["base"][2]
    # calibration: distribution of flight ICC after regressing out k RANDOM covariates (k = 1, 2, 5), 200 draws each
    ncov = {"adj_weight": 1, "adj_rin": 1, "adj_ieg": 1, "adj_clock": 1, "adj_ieg_clock": 2, "adj_qc1": 1, "adj_qc2": 2, "adj_all": 5}
    sc0 = {t: flight_scores(tissues[t], 200, flt, ref, exclude=set(IEG) | set(CLOCK)) for t in blocks}
    null = {}
    for k in sorted(set(ncov.values())):
        vals = []
        for _ in range(a.ncalib):
            covs = {t: pd.DataFrame(rng.normal(size=(len(tissues[t].columns), k)), index=tissues[t].columns) for t in blocks}
            M = block_matrix(adjust(sc0, covs, flt), flt, blocks)
            if len(M) >= 4:
                vals.append(icc1(M))
        null[k] = np.array(vals)
        log(f"calibration k={k}: ICC after random adj median={np.median(vals):.3f} q05={np.quantile(vals, .05):.3f}")
    for var, (v, checks, icc) in res.items():
        if var in ncov and len(null[ncov[var]]):
            pct = float((null[ncov[var]] <= icc).mean())   # share of random adjustments leaving LESS coupling
            checks["drop_beyond_chance(p<0.05)"] = bool(pct < 0.05)
            log(f"[{var}] calibration percentile={pct:.3f}")
    for var, (v, checks, icc) in res.items():
        frac = icc / base if np.isfinite(base) and base > 0 else np.nan
        print(f"  {name} [{var}] {v} retained {cat(frac) if var != 'base' else '-'} {checks}")
        log(f"[{var}] verdict {v} retained={frac:.2f} {checks}")
    return res


# ---------------------------------------------------------------- self-test (synthetic)
def synthetic(rng, coupled, artefact=False):
    tissues, cov = {}, {}
    lat = rng.normal(size=9); wt = rng.normal(30, 2, 9)
    for t in ["LVR", "LNG", "SPL", "ADR", "KDN", "TMS"]:
        base = rng.normal(8, 2, 3000); eff = np.zeros(3000); eff[:300] = rng.normal(0, 0.8, 300)
        cols, cv = {}, {}
        for g in ("FLT", "GC", "VIV"):
            for i in range(9):
                drive = (wt[i] - 30) / 2 if artefact else lat[i]
                s = (1 + 0.6 * (drive if (coupled or artefact) else rng.normal())) if g == "FLT" else 0
                cols[(g, f"A{i}")] = base + s * eff + rng.normal(0, 0.5, 3000)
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
    ap.add_argument("--only", default="", help="run only cohorts whose name contains this text")
    a = ap.parse_args(); rng = np.random.default_rng(a.seed); RES.mkdir(exist_ok=True)
    lines = []; log = lines.append
    if a.selftest:
        a.nperm, a.nrand = 500, 30
        for lab, kw in [("coupled", dict(coupled=True)), ("null", dict(coupled=False)), ("weight-artefact", dict(coupled=False, artefact=True))]:
            t, c = synthetic(rng, **kw); print(f"== selftest {lab}")
            run_cohort("synthetic", t, c, "FLT", "GC", ["GC", "VIV"], rng, a, log)
        (RES / "selftest_v3_log.txt").write_text("\n".join(lines)); return
    for name, osds, mapper, flt, ref, controls, role in COHORTS:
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
    (RES / f"coupling_v3_results{'_' + a.only.replace(' ', '_') if a.only else ''}.txt").write_text("\n".join(lines))
    print(f"Details written locally to {RES / 'coupling_v3_results.txt'}")


if __name__ == "__main__":
    main()
