"""Confirmatory pipeline for OSF registration v2 (LOCAL ONLY).

The analysis functions come from coupling_v6.py, which is NOT edited: its sha256 is checked at import. Two v6
functions are replaced at run time, per cohort, as the registration states (§3.3):
  - block_matrix -> the same code with a tissue -> organ-block merge map (generalises the MUSCLES constant);
    `--selftest` checks that it reproduces v6 exactly under the v6 MUSCLES map;
  - choose_blocks -> returns the block list fixed in the eligibility log (the overlap rule), not the 80% rule.

Modes:
  --selftest                 synthetic checks only (no OSDR data)
  --check-metadata           applies the §3.3 rule to OSDR METADATA only; prints MATCH/MISMATCH vs §3.1
  --eligibility --doi D      Step 1: downloads count tables, reads HEADERS only, writes results/eligibility_log.json
  --analyse --doi D          Step 2: the registered run (seed 20261213); needs the Step-1 log
  sensitivity: --analyse --doi D --K 100|500, or --vst (reported; cannot change the outcome)
  --mirna TSV --doi D        secondary miRNA stratum (GSE294046), after Step 1 / Step 2

stdout carries counts, categorical verdicts and the outcome label only; numbers go to results/ (local).
Usage (WSL): ~/.local/bin/uv run -q --no-project --with pandas --with scipy python confirm.py --selftest
"""
import argparse, csv, gzip, hashlib, io, itertools, json, math, re, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
V6_SHA = "a54e6ffa8b6ce56b6d830679214f17806e3276bd7fa2139339814caca06f3164"
_v6 = HERE / "coupling_v6.py"
if hashlib.sha256(_v6.read_bytes()).hexdigest() != V6_SHA:
    sys.exit("coupling_v6.py does not match the registered hash; refusing to run")
import coupling_v6 as cv  # noqa: E402

SEED = 20261213
FLOOR = 4            # §3.3: >= 4 complete animals in flight and in the primary control
NPERM_POOL = 10000
NBOOT = 2000
NRAND = 200
NSIM_C = 10000
RHO_H2 = 0.20
_V6_BM, _V6_CB = cv.block_matrix, cv.choose_blocks
EXCL = set(cv.IEG) | set(cv.CLOCK)

# ---------------------------------------------------------------- §6 loader fix (after registration 10.17605/OSF.IO/684TA)
# Step 1 with the frozen confirm.py (e5c384c3...) found that OSD-462 (RR-10 kidney) count-table headers carry the
# library tag "_totRNA" that its OSDR sample names lack: header RR10_KDN_WT_BSL_B1_totRNA_techrep1 is sample
# RR10_KDN_WT_BSL_B1_techrep1, header RR10_KDN_WT_FLT_F3_totRNA is sample RR10_KDN_WT_FLT_F3. All 49 columns were
# unmatched. This is a sample-name mapping error in a loader (§3.3 header check, §6 permitted fixes). The wrapper
# below gives every sample row a second index entry under its tagged name, so a tagged header finds its own row.
# It changes name lookup only (load_cohort, load_qc, Step-1 header check); no value, row, rule or §4-§5 function.
# meta_rows_rnaseq (--check-metadata) reads the CSV directly and is unaffected.
LIB_TAG = "_totRNA"
_V6_FM = cv.fetch_meta


def header_alias(name):
    """sample name -> the same name with the library tag before any _techrepN suffix"""
    m = re.match(r"^(.*?)(_techrep\d+)?$", str(name))
    return m.group(1) + LIB_TAG + (m.group(2) or "")


def fetch_meta_aliased(osd):
    meta = _V6_FM(osd)
    # second §6 loader fix (file format): OSDR lists several assays per sample and v6 keeps the first-listed row,
    # which for some samples (OSD-352, OSD-462) is a non-sequencing assay with an empty library-batch field. v6
    # load_cohort then takes .mode().iloc[0] of an all-empty series and crashes (Step 2, 2026-12-14, before any
    # statistic). An empty batch is written as "NA", the value v6 itself uses when there is no batch column. v6
    # treats "NA" as missing only when the whole tissue is NA; in OSD-462 (26 of 41 NA) it becomes an indicator
    # level, so RR-10 adj_batch is reported N/E under §6 (STEP1_LOADER_FIX.md). No other value, row or column
    # changes; animals with a recorded batch keep it.
    bcol = next((c for c in meta.columns if "library batch" in c.lower()), None)
    if bcol is not None and meta[bcol].isna().any():
        meta = meta.copy(); meta[bcol] = meta[bcol].fillna("NA")
    add = {header_alias(s): s for s in meta.index if header_alias(s) not in meta.index}
    if not add:
        return meta
    extra = meta.loc[list(add.values())].copy()
    extra.index = pd.Index(list(add.keys()), name=meta.index.name)
    extra["_alias_of"] = list(add.values())
    out = pd.concat([meta, extra])
    assert out.index.is_unique
    return out


cv.fetch_meta = fetch_meta_aliased

# ---------------------------------------------------------------- cohorts (§3.1; order = run order)
MUSCLE_RR1 = {"99", "101", "103", "104", "105", "419"}
RR1_TIS = {"48": "LIVER", "98": "ADRENAL", "100": "EYE", "397": "EYE", "102": "KIDNEY", **{m: "MUSCLE" for m in MUSCLE_RR1}}
COHORTS = [
    dict(name="RR-1", osds=[48, 98, 99, 100, 101, 102, 103, 104, 105, 397, 419], block_of_acc=RR1_TIS,
         filt={"48": ("study.factor value.dissection condition", "Carcass")}, genotype=None,
         controls=["GC"], independent=True, K=200, pinned=(["ADRENAL", "EYE", "KIDNEY", "MUSCLE"], 6, 5)),
    dict(name="RR-3", osds=[137, 161, 162, 163, 194, 270, 352],
         block_of_acc={"137": "LIVER", "161": "ADRENAL", "162": "EYE", "194": "EYE", "163": "KIDNEY", "270": "HEART", "352": "BRAIN"},
         filt={}, genotype=None, controls=["GC", "BSL"], independent=True, K=200, pinned=(["EYE", "KIDNEY", "LIVER"], 5, 4)),
    dict(name="RR-10 WT", osds=[462, 563, 564, 612, 667, 899, 900],
         block_of_acc={"462": "KIDNEY", "563": "BRAIN", "564": "BRAIN", "612": "BRAIN", "667": "COLON", "899": "CECUM", "900": "LUNG"},
         filt={}, genotype="Wild Type", controls=["GC", "VIV", "BSL"], independent=False, K=200,
         pinned=(["BRAIN", "KIDNEY", "LUNG"], 5, 5)),
    dict(name="MHU-3 Nrf2KO", osds=[457], block_of_acc=None, filt={}, genotype="Nrf2KO", controls=["GC"],
         independent=False, K=200,
         pinned=(["Cerebrum", "Liver", "Spleen", "Temporal Bone", "brown adipose tissue", "thymus", "white adipose tissue"], 6, 6)),
]
GROUPS = {"space flight": "FLT", "ground control": "GC", "basal control": "BSL", "vivarium control": "VIV"}


def tissue_key(acc, row, block_of_acc):
    """tissue key used by load_cohort; unique per accession so that tissues of one organ from different studies
    stay separate until the merge."""
    if block_of_acc is None:
        t = str(row.get("study.factor value.tissue", "")).strip()
        return t or None
    return f"OSD-{acc}" if acc in block_of_acc else None


def merge_map(c, tissue_keys):
    if c["block_of_acc"] is None:
        return {t: t for t in tissue_keys}
    return {t: c["block_of_acc"][t.split("-")[1]] for t in tissue_keys}


def map_osdr(c, groups):
    """(sample name, metadata row) -> (tissue key, group, animal) for the cohort; None drops the sample."""
    def f(name, row):
        if row is None:
            return None
        acc = str(row.get("id.accession", "")).replace("OSD-", "").strip()
        src = str(row.get("study.source name", "")).strip()
        if not src or src.lower() == "nan" or "pool" in src.lower():
            return None
        g = GROUPS.get(str(row.get("study.factor value.spaceflight", "")).strip().lower())
        if g not in groups:
            return None
        if c["genotype"]:
            gv = [str(v).strip().lower() for k, v in row.items() if "genotype" in str(k).lower()]
            if c["genotype"].lower() not in gv:
                return None
        if acc in c["filt"]:
            col, val = c["filt"][acc]
            if str(row.get(col, "")).strip() != val:
                return None
        t = tissue_key(acc, row, c["block_of_acc"])
        return (t, g, src) if t else None
    return f


# ---------------------------------------------------------------- merge-aware block matrix (replaces v6 at run time)
def make_block_matrix(merge):
    """identical to coupling_v6.block_matrix except that tissues are merged by `merge` (tissue -> block) instead
    of the fixed MUSCLES set. An animal is in a merged block if it is in >= 1 member tissue (pandas mean skips NaN),
    exactly as v6 does for MUSCLE."""
    def block_matrix(scores, group, blocks):
        members = {}
        for tis in blocks:
            s = scores[tis]; s = s[[k for k in s.index if k[0] == group]]
            if len(s) < 3:
                continue
            s.index = [a for _, a in s.index]
            z = (s - s.mean()) / (s.std(ddof=1) + 1e-12)
            members.setdefault(merge.get(tis, tis), []).append(z)
        cols = {b: (zs[0] if len(zs) == 1 else pd.concat(zs, axis=1).mean(axis=1)) for b, zs in members.items()}
        M = pd.DataFrame(cols).dropna()
        return (M - M.mean()) / (M.std(ddof=1) + 1e-12) if len(M) > 1 else M
    return block_matrix


def install(merge, kept_tissues):
    cv.block_matrix = make_block_matrix(merge)
    cv.choose_blocks = lambda tissues, flt: [t for t in kept_tissues if t in tissues]


def uninstall():
    cv.block_matrix, cv.choose_blocks = _V6_BM, _V6_CB


# ---------------------------------------------------------------- §3.3 overlap rule
def overlap_rule(mem, floor=FLOOR):
    """mem: block -> group -> set(animals). Largest k >= 3 with complete n >= floor in FLT and GC; ties: larger
    min, larger sum, alphabetical. Returns (blocks, nF, nC) or None."""
    B = sorted(mem); best = None
    def comp(bl, g):
        s = None
        for b in bl:
            s = set(mem[b].get(g, set())) if s is None else s & mem[b].get(g, set())
        return s or set()
    for k in range(len(B), 2, -1):
        for bl in itertools.combinations(B, k):
            f, g = len(comp(bl, "FLT")), len(comp(bl, "GC"))
            if min(f, g) < floor:
                continue
            key = (-min(f, g), -(f + g), bl)
            if best is None or key < best[0]:
                best = (key, list(bl), f, g, sorted(comp(bl, "FLT")), sorted(comp(bl, "GC")))
        if best:
            return best[1:]
    return None


def membership_from_keys(keys, merge):
    """keys: iterable of (tissue, group, animal) -> block -> group -> animals; tissue -> group -> animals"""
    mem, tis = {}, {}
    for t, g, a in keys:
        mem.setdefault(merge[t], {}).setdefault(g, set()).add(a)
        tis.setdefault(t, {}).setdefault(g, set()).add(a)
    return mem, tis


RHO_W = 0.30        # §5.3: planning ICC for the inverse-variance design weights (v2.1; was 0)


def icc_var(rho, k, m):
    """large-sample variance of ICC(1) with k blocks and m animals at true ICC rho"""
    return 2 * (1 - rho) ** 2 * (1 + (k - 1) * rho) ** 2 / (k * (k - 1) * (m - 1))


def design_weights(nF, nC, k, rho=RHO_W):
    """§5.3 fixed weights: inverse variance at the planning ICC; flight uses m_F, Delta uses min(m_F, m_C)"""
    return 1 / icc_var(rho, k, nF), 1 / icc_var(rho, k, min(nF, nC))


def h2_critical(designs, rng, rho=RHO_H2, nsim=NSIM_C):
    """5th percentile of the weighted mean flight ICC when the true block-score ICC is rho. designs: [(m, k, w)]"""
    W = np.array([w for _, _, w in designs], float); out = np.empty(nsim)
    for i in range(nsim):
        v = []
        for m, k, _ in designs:
            A = np.sqrt(rho) * rng.normal(size=(m, 1)) + np.sqrt(1 - rho) * rng.normal(size=(m, k))
            v.append(cv.icc1(cv.zcols(A)))
        out[i] = np.dot(W, v) / W.sum()
    return float(np.quantile(out, 0.05))


def pool_key(names):
    return "|".join(sorted(names))


# ---------------------------------------------------------------- pooled statistics (§5.3)
class NonFinite(RuntimeError):
    pass


def finite(x, what):
    """§6: a non-finite statistic stops the run; nothing is ever compared against NaN."""
    if not np.all(np.isfinite(np.asarray(x, float))):
        raise NonFinite(f"non-finite {what}; stop (loader/input error, §6)")
    return x


def icc_eq(A, m, rng, max_sub=500):
    """ICC at n = m: exact mean over all m-subsets when there are <= max_sub of them (true for every §3.1 cohort)."""
    n = len(A)
    if n == m:
        return cv.icc1(cv.zcols(A))
    combs = list(itertools.combinations(range(n), m)) if math.comb(n, m) <= max_sub else \
        [tuple(rng.choice(n, m, replace=False)) for _ in range(max_sub)]
    return float(np.mean([cv.icc1(cv.zcols(A[list(c)])) for c in combs]))


class PoolCohort:
    """per-cohort inputs to the pooled tests: the §5.1 block matrices (merge-aware block_matrix output: per-tissue
    standardised over all of the group's animals in that tissue, merged, restricted to complete animals, blocks
    re-standardised). Rows = complete animals, columns = blocks."""
    def __init__(self, name, MF, MC, wF, wD, independent, rand_iccs=None):
        self.name, self.wF, self.wD, self.independent = name, float(wF), float(wD), independent
        self.MF = finite(cv.zcols(np.asarray(MF, float)), f"{name} flight block matrix")
        self.MC = finite(cv.zcols(np.asarray(MC, float)), f"{name} control block matrix")
        if self.MF.shape[1] != self.MC.shape[1] or self.MF.shape[1] < 3:
            raise NonFinite(f"{name}: block matrices have {self.MF.shape[1]} / {self.MC.shape[1]} columns")
        self.m = min(len(self.MF), len(self.MC)); self.rand = rand_iccs

    def flight_icc(self):
        return finite(cv.icc1(self.MF), f"{self.name} flight ICC")

    def delta(self, rng, MF=None, MC=None):
        MF = self.MF if MF is None else MF; MC = self.MC if MC is None else MC
        return finite(icc_eq(MF, self.m, rng) - icc_eq(MC, self.m, rng), f"{self.name} Delta")


def pooled_flight(P):
    W = np.array([c.wF for c in P], float)
    return float(np.dot(W, [c.flight_icc() for c in P]) / W.sum())


def pooled_delta(P, rng):
    W = np.array([c.wD for c in P], float)
    return float(np.dot(W, [c.delta(rng) for c in P]) / W.sum())


def perm_flight(P, rng, nperm=NPERM_POOL):
    """stratified within-block permutation: each block column permuted independently within cohort"""
    obs = pooled_flight(P); W = np.array([c.wF for c in P], float); ge = 0
    for _ in range(nperm):
        v = [cv.icc1(np.column_stack([rng.permutation(c.MF[:, b]) for b in range(c.MF.shape[1])])) for c in P]
        ge += finite(np.dot(W, v) / W.sum(), "permuted pooled flight ICC") >= obs
    return obs, (ge + 1) / (nperm + 1)


def perm_delta(P, rng, nperm=NPERM_POOL):
    """group-label permutation: rows of the stacked flight and control block matrices are reassigned with group
    sizes fixed, columns re-standardised within the permuted groups, and Delta recomputed at equal n."""
    obs = pooled_delta(P, rng); W = np.array([c.wD for c in P], float); ge = 0
    for _ in range(nperm):
        v = []
        for c in P:
            Z = np.vstack([c.MF, c.MC]); idx = rng.permutation(len(Z)); nf = len(c.MF)
            v.append(c.delta(rng, cv.zcols(Z[idx[:nf]]), cv.zcols(Z[idx[nf:]])))
        ge += finite(np.dot(W, v) / W.sum(), "permuted pooled Delta") >= obs
    return obs, (ge + 1) / (nperm + 1)


def pooled_random_q95(P):
    W = np.array([c.wF for c in P], float); R = min(len(c.rand) for c in P)
    vals = [np.dot(W, [c.rand[r] for c in P]) / W.sum() for r in range(R)]
    return float(np.quantile(finite(vals, "random-set ICCs"), 0.95))


def boot_intervals(P, rng, nb=NBOOT):
    """descriptive stratified bootstrap (complete animals resampled within cohort and group); enters no decision"""
    WF = np.array([c.wF for c in P], float); WD = np.array([c.wD for c in P], float); f, d = [], []
    se = {c.name: [[], []] for c in P}
    for _ in range(nb):
        vf, vd = [], []
        for c in P:
            MF = cv.zcols(c.MF[rng.integers(0, len(c.MF), len(c.MF))]); MC = cv.zcols(c.MC[rng.integers(0, len(c.MC), len(c.MC))])
            if not (np.isfinite(MF).all() and np.isfinite(MC).all()):
                vf.append(np.nan); vd.append(np.nan); continue
            with np.errstate(invalid="ignore", divide="ignore"):     # degenerate resamples are skipped and counted
                x = cv.icc1(MF); y = icc_eq(MF, c.m, rng) - icc_eq(MC, c.m, rng)
            vf.append(x); vd.append(y)
            if np.isfinite(x) and np.isfinite(y):
                se[c.name][0].append(x); se[c.name][1].append(y)
        if np.isfinite(vf).all() and np.isfinite(vd).all():
            f.append(np.dot(WF, vf) / WF.sum()); d.append(np.dot(WD, vd) / WD.sum())
    ses = {k: (float(np.std(v[0], ddof=1)), float(np.std(v[1], ddof=1))) for k, v in se.items()}
    return np.quantile(f, [0.05, 0.95]), np.quantile(d, [0.05, 0.95]), ses, nb - len(f)


def hksj(y, v):
    """Hartung-Knapp-Sidik-Jonkman random-effects mean and 90% CI (DerSimonian-Laird tau^2)"""
    from scipy import stats
    y, v = np.asarray(y, float), np.asarray(v, float); k = len(y)
    if k < 2:
        return np.nan, (np.nan, np.nan)
    w = 1 / v; mu = np.dot(w, y) / w.sum(); Q = np.dot(w, (y - mu) ** 2)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (v + tau2); mus = np.dot(ws, y) / ws.sum()
    q = np.dot(ws, (y - mus) ** 2) / (k - 1); se = np.sqrt(q / ws.sum()); t = stats.t.ppf(0.95, k - 1)
    return mus, (mus - t * se, mus + t * se)


def decide(P, rng, c_crit, nperm=NPERM_POOL):
    """§2 decision (v2.1: H1b and H1c merged). c_crit None -> descriptive run, H2 not available.
    Returns dict with the outcome label and the statistics it used; the random-set q95 is descriptive."""
    r = {}
    r["flight"], r["p_flight"] = perm_flight(P, rng, nperm)
    r["q95_random"] = pooled_random_q95(P) if all(c.rand is not None for c in P) else np.nan
    if r["p_flight"] < 0.05:
        r["delta"], r["p_delta"] = perm_delta(P, rng, nperm)
        r["outcome"] = "H1a" if r["p_delta"] < 0.05 else "H1b"
    else:
        r["delta"], r["p_delta"] = np.nan, np.nan
        r["outcome"] = "H2" if (c_crit is not None and np.isfinite(c_crit) and r["flight"] < c_crit) else "H3"
    return r


def fewer_cohort_rule(P):
    return len(P) >= 3 and any(c.independent for c in P)


# ---------------------------------------------------------------- data helpers (headers / metadata only)
def meta_rows_rnaseq(osd):
    """all metadata rows of RNA-seq (or miRNA-seq) assays; fetch_meta caches the CSV."""
    cv.fetch_meta(osd)
    txt = (cv.DATA / f"meta3_OSD-{osd}.csv").read_text(encoding="utf-8", errors="replace")
    r = list(csv.reader(io.StringIO(txt))); h = r[0]
    return [dict(zip(h, x)) for x in r[1:] if len(x) == len(h) and
            ("rna-sequencing" in x[h.index("id.assay name")] or "mirna-sequencing" in x[h.index("id.assay name")])]


def keys_from_metadata(c):
    f = map_osdr(c, {"FLT", "GC"}); out = []
    for osd in c["osds"]:
        for row in meta_rows_rnaseq(osd):
            k = f(row["id.sample name"], row)
            if k:
                out.append(k)
    return out


def keys_from_headers(c):
    """Step 1: count-table column headers only (no values read). Per accession it logs the columns, how many
    matched the metadata index, the unmatched names (a loader error, §3.3/§6) and how many were kept."""
    f = map_osdr(c, {"FLT", "GC"}); out = []; files = {}
    for osd in c["osds"]:
        p = cv.fetch_vst(osd)
        if p is None:
            files[str(osd)] = {"file": None}; continue
        meta = cv.fetch_meta(osd); cols = list(pd.read_csv(p, nrows=0).columns[1:]); unmatched, kept, alias = [], 0, 0
        for col in cols:
            if col not in meta.index:
                unmatched.append(str(col)); continue
            if "_alias_of" in meta.columns and isinstance(meta.loc[col, "_alias_of"], str):
                alias += 1
            k = f(str(col), meta.loc[col])
            if k:
                out.append(k); kept += 1
        files[str(osd)] = {"file": p.name, "sha256": file_sha(p), "n_columns": len(cols),
                           "n_matched_metadata": len(cols) - len(unmatched), "n_matched_via_lib_tag": alias,
                           "unmatched": unmatched, "n_kept": kept}
    return out, files


def eligibility(c, keys):
    tk = sorted({t for t, _, _ in keys}); merge = merge_map(c, tk)
    mem, _ = membership_from_keys(keys, merge)
    r = overlap_rule(mem)
    if r is None:
        return dict(eligible=False, merge=merge)
    blocks, nF, nC, aF, aC = r
    wF, wD = design_weights(nF, nC, len(blocks))
    kept = [t for t in tk if merge[t] in blocks]
    return dict(eligible=True, blocks=blocks, nF=nF, nC=nC, animals_FLT=aF, animals_GC=aC, wF=wF, wD=wD,
                kept_tissues=kept, merge=merge)


def file_sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def require_doi(a):
    if not a.doi or not re.match(r"^10\.\d{4,9}/\S+$", a.doi):
        sys.exit("confirmatory modes need --doi <registration DOI> (the plan must be filed first)")


# ---------------------------------------------------------------- miRNA stratum (GSE294046; secondary, §3.2)
MIRNA_K = 50
MIRNA_MIN_FEATURES = 50
MIRNA_OSDS = list(range(904, 917))
MIRNA_GROUPS = {"FL": "FLT", "HGC": "GC", "VGC": "VIV"}


def parse_series_matrix(path):
    """GEO series matrix -> DataFrame indexed by GSM: title, library, tissue, mouse, age, group, arm"""
    op = gzip.open if str(path).endswith(".gz") else open
    rows = {}
    with op(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            k, *v = line.rstrip("\n").split("\t"); v = [x.strip('"') for x in v]
            if k == "!Sample_characteristics_ch1":
                lab = v[0].split(":")[0].strip().lower() if v else ""
                rows[lab] = [x.split(":", 1)[1].strip() if ":" in x else x for x in v]
            else:
                rows.setdefault(k, v)
    df = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"],
                       "library": [x.replace("Library name:", "").strip() for x in rows.get("!Sample_description", [""] * len(rows["!Sample_title"]))],
                       "tissue": rows["tissue"], "mouse": rows["mouse id"], "age": rows["age"],
                       "egroup": rows["experiment group"]}).set_index("gsm")
    df["grp"] = df["egroup"].str.split("-").str[0]; df["arm"] = df["egroup"].str.split("-").str[1]
    df["key"] = df["grp"] + "-" + df["arm"] + "-" + df["age"].str.replace(" ", "") + "-" + df["mouse"]
    return df


def mirna_osdr_check(sm):
    """§3.2: every GEO sample must map to exactly one OSDR source name, and each GEO key to one source name."""
    src = {}
    for osd in MIRNA_OSDS:
        try:
            rows = meta_rows_rnaseq(osd)
        except Exception as e:      # a fetch failure is a loader error (§6), never a reason to drop the stratum
            sys.exit(f"miRNA key check: OSD-{osd} metadata could not be read ({type(e).__name__}); fix and rerun")
        for row in rows:
            src[row["id.sample name"].strip()] = row["study.source name"].strip()
    miss = [g for g in sm.index if g not in src]
    if len(miss) == len(sm):        # OSDR sample names for OSD-904..916 are the GSM ids; none matching = loader error
        sys.exit("miRNA key check: no GEO sample id found among OSDR sample names; loader error (§6), not a key failure")
    k2s = sm.assign(src=[src.get(g) for g in sm.index]).dropna(subset=["src"]).groupby("key")["src"].nunique()
    s2k = sm.assign(src=[src.get(g) for g in sm.index]).dropna(subset=["src"]).groupby("src")["key"].nunique()
    return dict(missing=len(miss), key_to_many_sources=int((k2s > 1).sum()), source_to_many_keys=int((s2k > 1).sum()))


def mirna_columns(header, sm):
    """match count-table columns to GSM ids, titles or library names; must cover >= 90% of numeric columns"""
    lut = {}
    for g, r in sm.iterrows():
        for v in (g, r["title"], r["library"]):
            lut[str(v).strip()] = g
    cols = [c for c in header if str(c).strip() in lut]
    if len(cols) < 0.9 * max(1, len(header) - 1):
        sys.exit(f"miRNA table: only {len(cols)} of {len(header) - 1} columns match GEO samples; fix the mapping (§6)")
    return {c: lut[str(c).strip()] for c in cols}


def median_of_ratios_log2(df, cols):
    """same arithmetic as coupling_v6.load_cohort's raw-count path; None if < MIRNA_MIN_FEATURES all-non-zero rows"""
    R = df[cols]; R = R.loc[(R > 0).all(axis=1)]
    if len(R) < MIRNA_MIN_FEATURES:
        return None
    lg = np.log(R); sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))
    return np.log2(df[cols].div(sf, axis=1) + 1)


def mirna_strata(header, sm):
    """-> {stratum: [(tissue, group, animal)]} from headers + series matrix only"""
    cmap = mirna_columns(header, sm); out = {}
    for c, g in cmap.items():
        r = sm.loc[g]; grp = MIRNA_GROUPS.get(r["grp"])
        if grp:
            out.setdefault(f"{r['arm']}-{r['age'].replace(' ', '')}", []).append((r["tissue"], grp, r["key"]))
    return out


def load_mirna(tsv, sm, stratum, kept_tissues):
    df = pd.read_csv(tsv, sep="\t", index_col=0); df = df.select_dtypes("number"); cmap = mirna_columns(list(df.columns) + ["_"], sm)
    tissues = {}
    for t in kept_tissues:
        ga = {}
        for c, g in cmap.items():
            r = sm.loc[g]; grp = MIRNA_GROUPS.get(r["grp"])
            if grp and r["tissue"] == t and f"{r['arm']}-{r['age'].replace(' ', '')}" == stratum:
                ga.setdefault((grp, r["key"]), []).append(c)
        N = median_of_ratios_log2(df, [c for cs in ga.values() for c in cs])
        if N is not None:
            tissues[t] = pd.DataFrame({k: N[cs].mean(axis=1) for k, cs in ga.items()})
    return tissues


def run_mirna(a, tsv, smp):
    """step 1 (--step 1): headers + series matrix + OSDR key check -> results/mirna_eligibility.json.
    step 2: descriptive battery and the §5.3 tests within the miRNA strata (secondary; no §2 outcome)."""
    sm = parse_series_matrix(smp); logp = cv.RES / "mirna_eligibility.json"
    if a.step == 1:
        chk = mirna_osdr_check(sm); ok = chk["missing"] == 0 and chk["key_to_many_sources"] == 0 and chk["source_to_many_keys"] == 0
        print(f"miRNA key check vs OSD-904..916: {chk} -> {'OK' if ok else 'DROP STRATUM (§3.2)'}")
        header = list(pd.read_csv(tsv, sep="\t", nrows=0).columns)
        E = {"doi": a.doi, "confirm_sha256": file_sha(__file__), "key_check": chk, "key_ok": ok,
             "tsv_sha256": file_sha(tsv), "sm_sha256": file_sha(smp), "strata": {}}
        for s, keys in sorted(mirna_strata(header, sm).items()):
            merge = {t: t for t in {t for t, _, _ in keys}}; mem, _ = membership_from_keys(keys, merge); r = overlap_rule(mem)
            if r is None:
                E["strata"][s] = {"eligible": False}; print(f"  {s}: not eligible"); continue
            bl, nF, nC, aF, aC = r; wF, wD = design_weights(nF, nC, len(bl))
            E["strata"][s] = dict(eligible=True, blocks=bl, nF=nF, nC=nC, animals_FLT=aF, animals_GC=aC, wF=wF, wD=wD,
                                  kept_tissues=bl, merge={b: b for b in bl})
            print(f"  {s}: k={len(bl)} complete {nF}/{nC}")
        logp.write_text(json.dumps(E, indent=1, default=list)); print(f"written {logp}; commit before --step 2"); return
    E = json.loads(logp.read_text())
    if E["doi"] != a.doi or E.get("confirm_sha256") != file_sha(__file__) or E["tsv_sha256"] != file_sha(tsv) \
            or E.get("sm_sha256") != file_sha(smp):
        sys.exit("miRNA step 2: log made with another DOI, confirm.py, count table or series matrix; stop (§6)")
    if not E["key_ok"]:
        sys.exit("miRNA stratum dropped by the §3.2 key check")
    rng = np.random.default_rng(SEED); lines = []; log = lines.append; P = []
    a2 = argparse.Namespace(**{**vars(a), "K": MIRNA_K})
    for s, S in sorted(E["strata"].items()):
        if not S["eligible"]:
            continue
        tissues = load_mirna(tsv, sm, s, S["kept_tissues"])
        if sorted(tissues) != sorted(S["kept_tissues"]):
            print(f"  {s}: a tissue failed the {MIRNA_MIN_FEATURES}-feature size-factor rule; stratum skipped"); continue
        cov = {t: pd.DataFrame({"weight": np.nan, "rin": np.nan, "batch": "NA"}, index=X.columns) for t, X in tissues.items()}
        install(S["merge"], S["kept_tissues"])
        try:
            cv.QC.clear(); log(f"\n######## miRNA {s}")
            cv.run_cohort(f"miRNA {s}", tissues, cov, "FLT", "GC", ["GC", "VIV"], rng, a2, log)
            sc = {t: cv.flight_scores(tissues[t], MIRNA_K, "FLT", "GC") for t in tissues}; tl = list(tissues)
            MF = cv.block_matrix(sc, "FLT", tl).loc[sorted(S["animals_FLT"]), sorted(S["blocks"])]
            MC = cv.block_matrix(sc, "GC", tl).loc[sorted(S["animals_GC"]), sorted(S["blocks"])]
            P.append(PoolCohort(s, MF.values, MC.values, S["wF"], S["wD"], True, None))
        finally:
            uninstall()
    if P:
        r = decide(P, np.random.default_rng([SEED, 1]), None, a.nperm_pool)
        log(f"[miRNA pooled, descriptive] flight={r['flight']:.3f} p={r['p_flight']:.4f} Delta={r['delta']:.3f} p={r['p_delta']:.4f}"
            f" label {r['outcome']} (descriptive; H2 not available)")
        print(f"== miRNA stratum (secondary, descriptive): pooled flight p<0.05={r['p_flight'] < 0.05}")
    out = cv.RES / "confirm_mirna.txt"; out.write_text("\n".join(lines)); print(f"Details written locally to {out}")


# ---------------------------------------------------------------- Step 2 per cohort
def check_files(c, E, vst):
    """§6 data version: the count files read in Step 2 are the ones whose headers were read in Step 1"""
    if vst:
        return
    for osd, info in E.get("files", {}).items():
        if not info.get("file"):
            continue
        p = cv.fetch_vst(int(osd))
        if p is None or p.name != info["file"] or file_sha(p) != info["sha256"]:
            sys.exit(f"{c['name']}: OSD-{osd} count file differs from the eligibility log (name or sha256); stop (§6)")


def cohort_prepare(c, E, a):
    """phase 1 (no verdicts printed): file checksums, loading, scores and the design check against the log"""
    check_files(c, E, a.vst)
    tissues, cov = cv.load_cohort(c["osds"], map_osdr(c, {"FLT"} | set(c["controls"])))
    tissues = {t: X for t, X in tissues.items() if t in E["kept_tissues"]}; cov = {t: cov[t] for t in tissues}
    if sorted(tissues) != sorted(E["kept_tissues"]):
        sys.exit(f"{c['name']}: loaded tissues {sorted(tissues)} differ from the eligibility log; stop (§6)")
    install(E["merge"], E["kept_tissues"])
    try:
        K = a.K or c["K"]
        sc = {t: cv.flight_scores(tissues[t], K, "FLT", "GC", exclude=EXCL) for t in tissues}; tl = list(tissues)
        MF = cv.block_matrix(sc, "FLT", tl); MC = cv.block_matrix(sc, "GC", tl)
    finally:
        uninstall()
    if sorted(MF.index) != E["animals_FLT"] or sorted(MC.index) != E["animals_GC"] or sorted(MF.columns) != E["blocks"] \
            or sorted(MC.columns) != E["blocks"]:
        sys.exit(f"{c['name']}: complete animals or blocks differ from the eligibility log; stop (see §6)")
    print(f"{c['name']}: blocks {len(E['blocks'])}, complete FLT {E['nF']} / GC {E['nC']} (matches eligibility log)")
    return dict(tissues=tissues, cov=cov, K=K, tl=tl, MF=MF.loc[E["animals_FLT"], E["blocks"]].values,
                MC=MC.loc[E["animals_GC"], E["blocks"]].values)


def cohort_inputs(c, E, S, rng, rng_rand, a, log):
    """phase 2: the v6 descriptive battery (§5.1-5.2) with the merge map (rng), random-set ICCs (rng_rand), and the
    PoolCohort built from the phase-1 block matrices."""
    tissues, K, tl = S["tissues"], S["K"], S["tl"]
    install(E["merge"], E["kept_tissues"])
    try:
        cv.QC.clear(); cv.QC.update(cv.load_qc(c["osds"], map_osdr(c, {"FLT"} | set(c["controls"]))))
        a2 = argparse.Namespace(**{**vars(a), "K": K})
        cv.run_cohort(c["name"], tissues, S["cov"], "FLT", "GC", c["controls"], rng, a2, log)     # descriptive only
        rand = []
        for _ in range(a.nrand):
            rsc = {}
            for t in tl:
                Xp = cv._prep_ex(tissues[t], EXCL); idx = rng_rand.choice(len(Xp), K, replace=False)
                sgn = rng_rand.choice([-1.0, 1.0], K)
                rsc[t] = cv.flight_scores(tissues[t], K, "FLT", "GC", rand_idx=idx, rand_sgn=sgn, exclude=EXCL)
            R = cv.block_matrix(rsc, "FLT", tl).loc[E["animals_FLT"], E["blocks"]].values
            rand.append(finite(cv.icc1(R), f"{c['name']} random-set ICC"))
        return PoolCohort(c["name"], S["MF"], S["MC"], E["wF"], E["wD"], c["independent"], rand)
    finally:
        uninstall()


def analyse(a, P, c_crit, rng_dec, rng_boot, log, tag):
    if not fewer_cohort_rule(P):
        print(f"[{tag}] fewer-cohort rule: {len(P)} eligible, independent={any(c.independent for c in P)} -> "
              "no outcome declared (H3, per-cohort estimates)")
        log(f"[{tag}] fewer-cohort rule triggered"); return None
    r = decide(P, rng_dec, c_crit, a.nperm_pool)
    (flo, fhi), (dlo, dhi), ses, nskip = boot_intervals(P, rng_boot, a.nboot)
    dD = pooled_delta(P, rng_boot)
    log(f"[{tag}] pooled flight ICC={r['flight']:.3f} p={r['p_flight']:.4f} 90% boot [{flo:.3f},{fhi:.3f}]; "
        f"random-set q95={r['q95_random']:.3f} (descriptive); pooled Delta={dD:.3f} p={r['p_delta']:.4f} "
        f"90% boot [{dlo:.3f},{dhi:.3f}] ({nskip} degenerate resamples skipped); c={c_crit:.4f}; outcome {r['outcome']}")
    for c in P:
        log(f"[{tag}] {c.name}: n {len(c.MF)}/{len(c.MC)} k {c.MF.shape[1]} flight ICC={c.flight_icc():.3f} "
            f"Delta={c.delta(rng_boot):.3f} wF={c.wF:.2f} wD={c.wD:.2f} boot SE flight={ses[c.name][0]:.3f} Delta={ses[c.name][1]:.3f}")
    for lab, i, fn in [("flight", 0, lambda c: c.flight_icc()), ("Delta", 1, lambda c: c.delta(rng_boot))]:
        mu, (lo, hi) = hksj([fn(c) for c in P], [ses[c.name][i] ** 2 for c in P])
        log(f"[{tag}] sensitivity HKSJ {lab}: {mu:.3f} [{lo:.3f},{hi:.3f}]")
    return r


def subpools(names):
    """§5.3 sensitivity pools whose H2 critical values are fixed in Step 1"""
    ind = {c["name"] for c in COHORTS if c["independent"]}
    out = {"all": list(names), "independent": [n for n in names if n in ind],
           "without MHU-3 Nrf2KO": [n for n in names if n != "MHU-3 Nrf2KO"]}
    for n in names:
        out[f"leave out {n}"] = [m for m in names if m != n]
    return out


def critical_values(el, nsim=NSIM_C):
    """Step 1: H2 critical value for the primary pool, each sensitivity pool and the equal-weight pool.
    el: {cohort name: eligibility entry}"""
    out = {}
    for i, (lab, names) in enumerate(subpools(list(el)).items()):
        if names:
            out[pool_key(names)] = h2_critical([(el[n]["nF"], len(el[n]["blocks"]), el[n]["wF"]) for n in names],
                                               np.random.default_rng([SEED, 20 + i]), nsim=nsim)
    if el:
        out["equal weights|" + pool_key(el)] = h2_critical([(E["nF"], len(E["blocks"]), 1.0) for E in el.values()],
                                                         np.random.default_rng([SEED, 19]), nsim=nsim)
    return out


def step2_report(a, P, C, tag, log):
    """Step 2 after the cohorts are loaded: §2 decision, sensitivity pools and the dependence label.
    Returns the primary decision dict (or None under the fewer-cohort rule)."""
    names = [c.name for c in P]
    r = analyse(a, P, C[pool_key(names)], np.random.default_rng([SEED, 1]), np.random.default_rng([SEED, 3]), log, tag)
    if r is not None:
        stat = "delta" if r["outcome"] == "H1a" else "flight"
        def est(sub, rr):
            return pooled_delta(sub, rr) if stat == "delta" else pooled_flight(sub)
        sens = {}
        for i, (lab, sub_names) in enumerate(subpools(names).items()):
            if lab == "all" or not sub_names:
                continue
            sub = [c for c in P if c.name in sub_names]; rr = np.random.default_rng([SEED, 10 + i])
            d = decide(sub, rr, C[pool_key(sub_names)], a.nperm_pool)
            if not np.isfinite(d["p_delta"]):        # §5.3: sensitivity pools report both tests
                d["delta"], d["p_delta"] = perm_delta(sub, rr, a.nperm_pool)
            if lab != "independent" and not fewer_cohort_rule(sub):
                d["outcome"] = "none (fewer-cohort rule)"
            d["est"] = est(sub, rr); sens[lab] = d
            log(f"[{tag}] {lab}: flight={d['flight']:.3f} p={d['p_flight']:.4f} Delta={d['delta']:.3f} p={d['p_delta']:.4f} "
                f"{stat} estimate={d['est']:.3f} outcome {d['outcome']}" + (" (equivalent to floor 5)" if lab == "leave out RR-3" else ""))
        EQ = [PoolCohort(c.name, c.MF, c.MC, 1.0, 1.0, c.independent, c.rand) for c in P]
        d = decide(EQ, np.random.default_rng([SEED, 9]), C["equal weights|" + pool_key(names)], a.nperm_pool)
        log(f"[{tag}] equal weights: flight={d['flight']:.3f} p={d['p_flight']:.4f} Delta p={d['p_delta']:.4f} "
            f"outcome {d['outcome']}")
        ind = sens.get("independent"); nko = sens.get("without MHU-3 Nrf2KO")
        dep = r["outcome"] in ("H1a", "H1b") and ((ind is None or ind["est"] <= 0) or (nko is None or nko["est"] <= 0))
        log(f"[{tag}] dependence label={dep} (H1 outcomes only: independent-pool {stat} <= 0, or {stat} without "
            "MHU-3 Nrf2KO <= 0)")
        print(f"== {tag} OUTCOME: {r['outcome']}" + (" (dependent on cohorts that share a mission with the pilot)" if dep else ""))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--check-metadata", action="store_true")
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--analyse", action="store_true")
    ap.add_argument("--doi", default="")
    ap.add_argument("--K", type=int, default=0, help="sensitivity only: 100 or 500 (default and 200 = registered)")
    ap.add_argument("--vst", action="store_true", help="sensitivity only: VST tables where they exist")
    ap.add_argument("--nperm", type=int, default=5000); ap.add_argument("--nrand", type=int, default=NRAND)
    ap.add_argument("--ncalib", type=int, default=200); ap.add_argument("--nperm-pool", type=int, default=NPERM_POOL)
    ap.add_argument("--nboot", type=int, default=NBOOT)
    ap.add_argument("--accept-header-blocks", action="store_true",
                    help="run although Step 1 blocks differ from §3.1 (only after a §6 decision; recorded in the output)")
    ap.add_argument("--mirna", default="", help="GSE294046 raw-count TSV (secondary stratum)")
    ap.add_argument("--sm", default="", help="GSE294046 series matrix (.txt or .txt.gz)")
    ap.add_argument("--step", type=int, default=0, choices=[0, 1, 2])
    a = ap.parse_args(); cv.RSEM_MODE = not a.vst; cv.RES.mkdir(exist_ok=True)
    if a.selftest:
        return selftest()
    if a.mirna:
        require_doi(a)
        if a.step not in (1, 2) or not a.sm:
            sys.exit("--mirna needs --sm and --step 1 (eligibility) or --step 2 (analysis)")
        return run_mirna(a, a.mirna, a.sm)
    if a.check_metadata:
        for c in COHORTS:
            E = eligibility(c, keys_from_metadata(c)); bl, nF, nC = c["pinned"]
            ok = E["eligible"] and E["blocks"] == sorted(bl) and (E["nF"], E["nC"]) == (nF, nC)
            print(f"{c['name']}: {'MATCH' if ok else 'MISMATCH'} (k={len(E.get('blocks', []))}, "
                  f"complete {E.get('nF')}/{E.get('nC')}; registered k={len(bl)}, {nF}/{nC})")
        return
    require_doi(a)
    logp = cv.RES / "eligibility_log.json"
    if a.eligibility:
        if logp.exists():
            sys.exit(f"{logp} exists; Step 1 is run once per confirm.py version (§6: keep the old log, move it aside)")
        log = {"doi": a.doi, "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "v6_sha256": V6_SHA,
               "confirm_sha256": file_sha(__file__), "floor": FLOOR, "rho_weights": RHO_W, "cohorts": {}}
        for c in COHORTS:
            keys, files = keys_from_headers(c); E = eligibility(c, keys); E["files"] = files
            bl, nF, nC = c["pinned"]
            E["matches_registration"] = bool(E["eligible"] and E["blocks"] == sorted(bl) and (E["nF"], E["nC"]) == (nF, nC))
            log["cohorts"][c["name"]] = E
            nun = sum(len(v.get("unmatched", [])) for v in files.values())
            print(f"{c['name']}: eligible={E['eligible']} k={len(E.get('blocks', []))} complete {E.get('nF')}/{E.get('nC')} "
                  f"matches §3.1={E['matches_registration']}; unmatched column names={nun}")
        el = {c["name"]: log["cohorts"][c["name"]] for c in COHORTS if log["cohorts"][c["name"]]["eligible"]}
        log["h2_critical"] = critical_values(el)
        logp.write_text(json.dumps(log, indent=1, default=list))
        print(f"eligibility log written: {logp}  -- commit it before running --analyse")
        return
    if a.analyse:
        L = json.loads(logp.read_text())
        if L["doi"] != a.doi or L["confirm_sha256"] != file_sha(__file__):
            sys.exit("eligibility log was made with another DOI or another confirm.py; stop (§6: rerun Step 1, keep both logs)")
        bad = [n for n, E in L["cohorts"].items() if not E.get("matches_registration")
               or any(f.get("unmatched") for f in E.get("files", {}).values())]
        if bad and not a.accept_header_blocks:
            sys.exit(f"Step 1 blocks differ from §3.1, or count-table columns are unmatched, for {bad}. A naming failure is "
                     "a loader fix (§6). Re-run with --accept-header-blocks only if the animals truly differ.")
        counts_default = (a.nperm, a.nrand, a.ncalib, a.nperm_pool, a.nboot) == (5000, NRAND, 200, NPERM_POOL, NBOOT)
        if a.K not in (0, 200) or a.vst:
            tag = f"SENSITIVITY K={a.K or 200} {'VST' if a.vst else 'RSEM'}"
        elif not counts_default:
            tag = "NON-REGISTERED (changed simulation counts)"
        else:
            tag = "PRIMARY"
        if bad:
            tag += f" [accept-header-blocks: {bad}]"
        out = cv.RES / ("confirm_primary.txt" if tag == "PRIMARY" else
                        f"confirm_{re.sub(r'[^A-Za-z0-9]+', '_', tag).strip('_')}.txt")
        if tag.startswith("PRIMARY") and out.exists():
            sys.exit(f"{out} exists: the registered run is made once (§5.3). Move it aside only to report a §6 fix.")
        rng = np.random.default_rng(SEED)               # descriptive battery (v6 run_cohort)
        rng_rand = np.random.default_rng([SEED, 2])     # random gene sets
        lines = [f"doi {a.doi}; {tag}; rho_weights {L['rho_weights']}"]; log = lines.append; P = []
        ready = []
        for c in COHORTS:                       # phase 1 for every cohort before any descriptive verdict (§6)
            E = L["cohorts"][c["name"]]
            if not E["eligible"]:
                print(f"{c['name']}: excluded (§3.3)"); log(f"{c['name']}: excluded"); continue
            E["animals_FLT"], E["animals_GC"] = sorted(E["animals_FLT"]), sorted(E["animals_GC"])
            ready.append((c, E, cohort_prepare(c, E, a)))
        for c, E, S in ready:
            log(f"\n######## {c['name']}"); P.append(cohort_inputs(c, E, S, rng, rng_rand, a, log))
        step2_report(a, P, L["h2_critical"], tag, log)
        out.write_text("\n".join(lines)); print(f"Details written locally to {out}")
        return
    ap.print_help()


def membership_blocks(mem, rng, score=None):
    """synthetic per-tissue scores on a real membership table {acc:BLOCK: {block, FLT, GC}} -> merge-aware block
    matrices (complete animals x blocks) for FLT and GC. score(tissue, group, animal) -> float; default N(0,1)."""
    score = score or (lambda t, g, x: rng.normal())
    sc, merge = {}, {}
    for t, v in mem.items():
        idx = [(g, x) for g in ("FLT", "GC") for x in v[g]]
        sc[t] = pd.Series([score(t, g, x) for g, x in idx], index=pd.MultiIndex.from_tuples(idx)); merge[t] = v["block"]
    bm = make_block_matrix(merge); tl = list(mem)
    MF, MC = bm(sc, "FLT", tl), bm(sc, "GC", tl)
    return MF[sorted(MF.columns)], MC[sorted(MC.columns)], merge


# ---------------------------------------------------------------- self-test (synthetic only)
def selftest():
    rng = np.random.default_rng(SEED); ok = True
    def check(name, cond):
        nonlocal ok; ok &= bool(cond); print(f"  [{'ok' if cond else 'FAIL'}] {name}")
    print("== merge-aware block_matrix reproduces v6 under the v6 MUSCLES map")
    for rep in range(20):
        tis = ["LVR", "KDN", "R-TA", "R-EDL", "ADR", "R-Quad"]; sc = {}
        for t in tis:
            idx = [(g, f"A{i}") for g in ("FLT", "GC") for i in range(8) if rng.random() > 0.15]
            sc[t] = pd.Series(rng.normal(size=len(idx)), index=pd.MultiIndex.from_tuples(idx))
        mm = {t: ("MUSCLE" if t in cv.MUSCLES else t) for t in tis}
        for g in ("FLT", "GC"):
            A = _V6_BM(sc, g, tis); B = make_block_matrix(mm)(sc, g, tis)
            same = sorted(A.columns) == sorted(B.columns) and A.index.equals(B.index) and \
                np.allclose(A[sorted(A.columns)].values, B[sorted(A.columns)].values)
            if not same:
                check(f"rep {rep} group {g}", False)
    check("20 random designs, both groups: identical matrices", ok)
    print("== mapper")
    c = COHORTS[0]; f = map_osdr(c, {"FLT", "GC"})
    row = {"id.accession": "OSD-48", "study.source name": "RR1_FLT_M23", "study.factor value.spaceflight": "Space Flight",
           "study.factor value.dissection condition": "Carcass"}
    check("RR-1 liver carcass kept", f("s", row) == ("OSD-48", "FLT", "RR1_FLT_M23"))
    check("RR-1 liver upon-euthanasia dropped", f("s", {**row, "study.factor value.dissection condition": "Upon euthanasia"}) is None)
    check("pool dropped", f("s", {**row, "study.source name": "Pool of all FLT samples"}) is None)
    check("basal control not in FLT/GC set", f("s", {**row, "study.factor value.spaceflight": "Basal Control"}) is None)
    fk = map_osdr(COHORTS[3], {"FLT", "GC"})
    r3 = {"id.accession": "OSD-457", "study.source name": "MHU3_FL01", "study.factor value.spaceflight": "Space Flight",
          "study.factor value.genotype": "Nrf2KO", "study.factor value.tissue": "Liver"}
    check("MHU-3 KO kept", fk("s", r3) == ("Liver", "FLT", "MHU3_FL01"))
    check("MHU-3 WT dropped", fk("s", {**r3, "study.factor value.genotype": "Wild Type"}) is None)
    f10 = map_osdr(COHORTS[2], {"FLT", "GC"})
    r10 = {"id.accession": "OSD-900", "study.source name": "RR-10_FL-01", "study.factor value.spaceflight": "Space Flight",
           "study.factor value.genotype": "p21-null"}
    check("RR-10 p21-null dropped", f10("s", r10) is None)
    check("RR-10 WT kept (characteristics column)", f10("s", {**r10, "study.factor value.genotype": "", "study.characteristics.genotype": "Wild Type"}) == ("OSD-900", "FLT", "RR-10_FL-01"))
    print("== overlap rule on the RR-3 animal table (from ELIGIBILITY_METADATA.md)")
    T = {"LIVER": ("F1 F2 F3 F4 F5 F6", "G1 G2 G3 G5 G6 G7"), "ADRENAL": ("F1 F3 F4 F7 F8", "G1 G3 G4 G7 G8"),
         "EYE": ("F1 F2 F3 F4 F5 F6 F7 F8 F9 F10", "G1 G2 G4 G5 G7 G10 G6 G8 G9"), "KIDNEY": ("F2 F3 F4 F5 F6 F7", "G1 G2 G3 G4 G5 G6"),
         "HEART": ("F1 F2 F9", "G7 G8"), "BRAIN": ("F1 F2 F7", "G7 G8 G9")}
    mem = {b: {"FLT": set(x.split()), "GC": set(y.split())} for b, (x, y) in T.items()}
    r = overlap_rule(mem); check(f"RR-3 -> {r[:3]}", r[:3] == (["EYE", "KIDNEY", "LIVER"], 5, 4))
    check("RR-3 ineligible at floor 5", overlap_rule(mem, 5) is None)
    print("== RSEM loader path on a fake OSD (temp DATA dir): load_cohort + map_osdr + merge")
    import tempfile
    old = cv.DATA
    with tempfile.TemporaryDirectory() as td:
        cv.DATA = Path(td); cv.RSEM_MODE = True
        genes = [f"ENSMUSG{i:011d}" for i in range(400)]
        for acc, tisname in [(9001, "a"), (9002, "b")]:
            snames = [f"S{acc}_{g}{i}" for g in ("F", "G") for i in range(5)] + [f"S{acc}_pool"]
            df = pd.DataFrame(rng.poisson(50, (400, len(snames))), index=genes, columns=snames)
            df.to_csv(cv.DATA / f"GLDS-{acc}_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv")
            meta = pd.DataFrame({"id.sample name": snames, "id.accession": f"OSD-{acc}",
                                 "study.source name": [s.split("_")[1] for s in snames[:-1]] + ["Pool of all"],
                                 "study.factor value.spaceflight": ["Space Flight"] * 5 + ["Ground Control"] * 5 + ["Space Flight"]})
            meta.to_csv(cv.DATA / f"meta3_OSD-{acc}.csv", index=False)
        fake = dict(name="fake", osds=[9001, 9002], block_of_acc={"9001": "EYE", "9002": "EYE"}, filt={}, genotype=None,
                    controls=["GC"], independent=True, K=50)
        with __import__("contextlib").redirect_stdout(io.StringIO()):
            tis, _ = cv.load_cohort(fake["osds"], map_osdr(fake, {"FLT", "GC"}))
        check("two tissue keys, 5+5 animals each, pool excluded",
              sorted(tis) == ["OSD-9001", "OSD-9002"] and all(X.shape[1] == 10 for X in tis.values()))
        check("merge map sends both to EYE", merge_map(fake, list(tis)) == {"OSD-9001": "EYE", "OSD-9002": "EYE"})
        raw = pd.read_csv(cv.DATA / "GLDS-9001_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
        N = median_of_ratios_log2(raw, [c for c in raw.columns if "pool" not in c])
        same = np.allclose(N.values, tis["OSD-9001"].values)
        check("miRNA normaliser = v6 load_cohort normalisation", same)
        print("== §6 loader fix: '_totRNA' header tag (OSD-462 naming) maps to the untagged sample name")
        check("header_alias", header_alias("R_KDN_F3") == "R_KDN_F3_totRNA"
              and header_alias("R_KDN_F1_techrep2") == "R_KDN_F1_totRNA_techrep2")
        acc = 9003; snames = [f"S{acc}_{g}{i}" for g in ("F", "G") for i in range(5)]
        hdr = [header_alias(s) for s in snames]
        pd.DataFrame(rng.poisson(50, (400, 10)), index=genes, columns=hdr).to_csv(
            cv.DATA / f"GLDS-{acc}_rna_seq_RSEM_Unnormalized_Counts_rRNArm_totRNA_GLbulkRNAseq.csv")
        pd.DataFrame({"id.sample name": snames, "id.accession": f"OSD-{acc}",
                      "study.source name": [s.split("_")[1] for s in snames],
                      "study.factor value.spaceflight": ["Space Flight"] * 5 + ["Ground Control"] * 5}
                     ).to_csv(cv.DATA / f"meta3_OSD-{acc}.csv", index=False)
        fk = dict(fake, osds=[acc], block_of_acc={str(acc): "KIDNEY"})
        _fv = cv.fetch_vst; cv.fetch_vst = lambda o: cv.DATA / f"GLDS-{o}_rna_seq_RSEM_Unnormalized_Counts_rRNArm_totRNA_GLbulkRNAseq.csv"
        try:
            keys, files = keys_from_headers(fk)
            with __import__("contextlib").redirect_stdout(io.StringIO()):
                tis3, _ = cv.load_cohort([acc], map_osdr(fk, {"FLT", "GC"}))
        finally:
            cv.fetch_vst = _fv
        fl = files[str(acc)]
        check(f"tagged headers: 10/10 matched via tag, 0 unmatched, 10 kept ({fl['n_matched_via_lib_tag']}/{len(fl['unmatched'])}/{fl['n_kept']})",
              fl["n_matched_via_lib_tag"] == 10 and not fl["unmatched"] and fl["n_kept"] == 10 and len(keys) == 10)
        check("load_cohort reads tagged headers: 5 FLT + 5 GC animals",
              list(tis3) == [f"OSD-{acc}"] and tis3[f"OSD-{acc}"].shape[1] == 10)
        # OSD-462 shape: animal F0 has untagged X plus X_techrep1..3 in the metadata; headers are the tagged techreps
        acc = 9004; base = [f"S{acc}_{g}{i}" for g in ("F", "G") for i in range(5)]
        snames = base + [f"{base[0]}_techrep{j}" for j in (1, 2, 3)]
        hdr = [header_alias(s) for s in snames[1:]]
        pd.DataFrame(rng.poisson(50, (400, len(hdr))), index=genes, columns=hdr).to_csv(
            cv.DATA / f"GLDS-{acc}_rna_seq_RSEM_Unnormalized_Counts_rRNArm_totRNA_GLbulkRNAseq.csv")
        pd.DataFrame({"id.sample name": snames, "id.accession": f"OSD-{acc}",
                      "study.source name": [s.split("_")[1] for s in snames],
                      "study.factor value.spaceflight": ["Space Flight"] * 5 + ["Ground Control"] * 5 + ["Space Flight"] * 3}
                     ).to_csv(cv.DATA / f"meta3_OSD-{acc}.csv", index=False)
        fk4 = dict(fake, osds=[acc], block_of_acc={str(acc): "KIDNEY"})
        cv.fetch_vst = lambda o: cv.DATA / f"GLDS-{o}_rna_seq_RSEM_Unnormalized_Counts_rRNArm_totRNA_GLbulkRNAseq.csv"
        try:
            keys4, files4 = keys_from_headers(fk4)
            with __import__("contextlib").redirect_stdout(io.StringIO()):
                tis4, _ = cv.load_cohort([acc], map_osdr(fk4, {"FLT", "GC"}))
        finally:
            cv.fetch_vst = _fv
        X4 = tis4[f"OSD-{acc}"]
        check("techrep headers map to their own rows; F0 = one animal from 3 averaged columns; 5 FLT + 5 GC",
              files4[str(acc)]["n_matched_via_lib_tag"] == 12 and not files4[str(acc)]["unmatched"]
              and X4.shape[1] == 10 and sum(1 for g, s in X4.columns if s == "F0") == 1)
        pd.DataFrame({"id.sample name": ["A", "A_totRNA"], "id.accession": "OSD-9005", "study.source name": ["a", "b"]}
                     ).to_csv(cv.DATA / "meta3_OSD-9005.csv", index=False)
        m5 = cv.fetch_meta(9005)
        check("alias skipped when the tagged name already exists (real row kept, not overwritten)",
              m5.index.is_unique and m5.loc["A_totRNA", "study.source name"] == "b"
              and not isinstance(m5.loc["A_totRNA", "_alias_of"], str))
        print("== §6 loader fix 2: empty library batch (multi-assay metadata) -> 'NA', no crash")
        acc = 9006; snames = [f"S{acc}_{g}{i}" for g in ("F", "G") for i in range(5)]
        pd.DataFrame(rng.poisson(50, (400, 10)), index=genes, columns=snames).to_csv(
            cv.DATA / f"GLDS-{acc}_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv")
        pd.DataFrame({"id.sample name": snames, "id.accession": f"OSD-{acc}",
                      "study.source name": [s.split("_")[1] for s in snames],
                      "study.factor value.spaceflight": ["Space Flight"] * 5 + ["Ground Control"] * 5,
                      "assay.parameter value.library batch number": [np.nan] * 3 + ["2"] * 7}
                     ).to_csv(cv.DATA / f"meta3_OSD-{acc}.csv", index=False)
        cv.fetch_vst = lambda o: cv.DATA / f"GLDS-{o}_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv"
        try:
            with __import__("contextlib").redirect_stdout(io.StringIO()):
                tis6, cov6 = cv.load_cohort([acc], map_osdr(dict(fake, osds=[acc], block_of_acc={str(acc): "LIVER"}), {"FLT", "GC"}))
        finally:
            cv.fetch_vst = _fv
        b6 = cov6[f"OSD-{acc}"]["batch"].astype(str)
        check("load_cohort runs; empty batch -> 'NA' (3 animals), recorded batch kept (7 animals)",
              (b6 == "NA").sum() == 3 and (b6 == "2").sum() == 7)
        m9 = cv.fetch_meta(9001)
        check("untagged OSDs unchanged: original rows and names intact",
              set(_V6_FM(9001).index) <= set(m9.index) and m9["_alias_of"].notna().sum() == len(_V6_FM(9001)))
        print("== miRNA series-matrix parser and strata (fake GEO files)")
        smp = Path(td) / "sm.txt"
        gs = [f"GSM{i}" for i in range(12)]; tl = ["Liver", "Spleen", "Brain"]
        lines = ["!Sample_title\t" + "\t".join(f'"{t}, X, TERM, Mouse {i}"' for i, t in zip(range(12), tl * 4)),
                 "!Sample_geo_accession\t" + "\t".join(f'"{g}"' for g in gs),
                 "!Sample_characteristics_ch1\t" + "\t".join(f'"tissue: {t}"' for t in tl * 4),
                 "!Sample_characteristics_ch1\t" + "\t".join(f'"mouse id: {i // 3}"' for i in range(12)),
                 "!Sample_characteristics_ch1\t" + "\t".join('"age: 3 months"' for _ in gs),
                 "!Sample_characteristics_ch1\t" + "\t".join(f'"experiment group: {"FL" if i < 6 else "HGC"}-TERM"' for i in range(12)),
                 "!Sample_description\t" + "\t".join(f'"Library name: L{i}"' for i in range(12))]
        smp.write_text("\n".join(lines) + "\n")
        sm = parse_series_matrix(smp)
        check("parser: 12 samples, keys FL-TERM-3months-0", len(sm) == 12 and sm.loc["GSM0", "key"] == "FL-TERM-3months-0")
        st = mirna_strata(["id"] + [f"L{i}" for i in range(12)], sm)
        check("strata from library-name headers", list(st) == ["TERM-3months"] and len(st["TERM-3months"]) == 12)
    cv.DATA = old
    print("== pooled tests on block-level synthetic data (quick: 300 reps, 500 perms)")
    designs = [(6, 5, 4), (5, 4, 3), (5, 5, 3), (6, 6, 7)]
    def sim(rhoF, rhoC):
        P = []
        for nF, nC, k in designs:
            SF = np.sqrt(rhoF) * rng.normal(size=(nF, 1)) + np.sqrt(1 - rhoF) * rng.normal(size=(nF, k))
            SC = np.sqrt(rhoC) * rng.normal(size=(nC, 1)) + np.sqrt(1 - rhoC) * rng.normal(size=(nC, k))
            wF, wD = design_weights(nF, nC, k)
            P.append(PoolCohort("s", SF, SC, wF, wD, True))
        return P
    fp_f = np.mean([perm_flight(sim(0, 0), rng, 500)[1] < 0.05 for _ in range(300)])
    fp_d = np.mean([perm_delta(sim(0.4, 0.4), rng, 500)[1] < 0.05 for _ in range(300)])
    pw = np.mean([perm_flight(sim(0.3, 0), rng, 500)[1] < 0.05 for _ in range(300)])
    check(f"flight test size under null = {fp_f:.3f} (<= 0.08)", fp_f <= 0.08)
    check(f"Delta test size under equal coupling 0.4 = {fp_d:.3f} (<= 0.08; block level only, see ocsim.py)", fp_d <= 0.08)
    print(f"  [info] flight test power at block-score ICC 0.3 = {pw:.2f}")
    W = {n: design_weights(nF, nC, k) for n, (nF, nC, k) in zip(["RR-1", "RR-3", "RR-10 WT", "MHU-3 Nrf2KO"], designs)}
    sf = sum(w[0] for w in W.values()); sd = sum(w[1] for w in W.values())
    print("  [info] weight shares at rho_w=%.2f: " % RHO_W + ", ".join(f"{n} {w[0] / sf:.2f}/{w[1] / sd:.2f}" for n, w in W.items()))
    cc = h2_critical([(n, k, design_weights(n, m, k)[0]) for n, m, k in designs], np.random.default_rng([SEED, 20]))
    check(f"H2 critical value at the §3.1 design, Step-1 seed and nsim = {cc:.4f} (registered 0.0342)", abs(cc - 0.0342) < 5e-5)
    print("== NaN guard: a non-finite block matrix stops the run (v2 bug: NaN was read as H1a)")
    bad = np.ones((5, 3)); bad[0, 0] = np.nan
    try:
        PoolCohort("bad", bad, np.random.default_rng(1).normal(size=(4, 3)), 1, 1, True); raised = False
    except NonFinite:
        raised = True
    check("PoolCohort raises NonFinite on NaN input", raised)
    print("== merged blocks with the REAL missing-member patterns (public metadata; random scores)")
    MEM = json.loads((HERE / "eligibility_meta" / "membership.json").read_text())
    fins, rej = True, []
    for rep in range(200):
        P = []
        for name, (nF, nC, k) in zip(["RR-1", "RR-3", "RR-10 WT", "MHU-3 Nrf2KO"], designs):
            MF, MC, _ = membership_blocks(MEM[name], rng)
            if (len(MF), len(MC), MF.shape[1]) != (nF, nC, k):
                check(f"{name}: membership gives {len(MF)}/{len(MC)} k={MF.shape[1]}, registered {nF}/{nC} k={k}", False)
            P.append(PoolCohort(name, MF.values, MC.values, *design_weights(nF, nC, k), True))
        r = decide(P, rng, cc, 200); fins &= bool(np.isfinite(r["flight"]))
        rej.append(r["outcome"] in ("H1a", "H1b"))
    check("200 null replicates on real memberships: all statistics finite", fins)
    check(f"null H1 rate on real memberships = {np.mean(rej):.3f} (<= 0.09)", np.mean(rej) <= 0.09)
    print("== Step-1 critical values and Step-2 report on synthetic cohorts (real memberships; quick counts)")
    el, P = {}, []
    for name, (nF, nC, k) in zip(["RR-1", "RR-3", "RR-10 WT", "MHU-3 Nrf2KO"], designs):
        MF, MC, _ = membership_blocks(MEM[name], rng); wF, wD = design_weights(nF, nC, k)
        el[name] = dict(nF=nF, nC=nC, blocks=list(MF.columns), wF=wF, wD=wD)
        P.append(PoolCohort(name, MF.values, MC.values, wF, wD, name in ("RR-1", "RR-3"), list(rng.normal(0, 0.1, 50))))
    Cv = critical_values(el, nsim=500)
    check(f"critical values for {len(Cv)} pools (primary, independent, 4 leave-outs incl. without KO, equal weights)", len(Cv) == 7)
    lines = []; a = argparse.Namespace(nperm_pool=200, nboot=100)
    with __import__("contextlib").redirect_stdout(io.StringIO()) as so:
        r = step2_report(a, P, Cv, "SELFTEST", lines.append)
    txt = "\n".join(lines)
    check(f"step2_report ran: outcome {r['outcome']}, {len(lines)} log lines, dependence line present",
          r["outcome"] in ("H1a", "H1b", "H2", "H3") and "dependence label" in txt and "equal weights" in txt
          and "leave out RR-3" in txt and "OUTCOME" in so.getvalue())
    print("== guard"); check("--doi pattern rejects empty", re.match(r"^10\.\d{4,9}/\S+$", "") is None)
    print("SELFTEST", "PASSED" if ok else "FAILED")


if __name__ == "__main__":
    main()
