"""RNA-quality / technical-QC artefact check (LOCAL ONLY).

On-orbit (ISS-terminal) carcasses are frozen in space and dissected later; per-animal freeze/thaw or RNA degradation
would hit every organ of that animal. GeneLab publishes per-sample QC metrics (alignment, gene-body coverage, strandedness,
rRNA, etc.). For each tissue we take all numeric QC columns, z-score them, and use the top principal components as a
per-animal "technical state" score. Tests per cohort:
  Q1  Is technical state (QC PC1) itself coupled across organs (flight / ground)?
  Q2  How much flight-axis coupling is retained after regressing the top-2 QC PCs out of each tissue's flight score?
Stdout: availability counts, categories and pass/fail lines only. Details -> results/qc_results.txt
Usage (WSL): ~/.local/bin/uv run -q --no-project --with pandas --with scipy python qc_check.py
"""
import json
import numpy as np, pandas as pd
import rr23_icc as m


def fetch_qc(osd):
    cached = sorted(m.DATA.glob(f"GLDS-{osd}_*qc_metrics*.csv"))
    if cached:
        return cached[0]
    files = json.loads(m._get(f"https://osdr.nasa.gov/osdr/data/osd/files/{osd}"))
    names = [f["file_name"] for f in files["studies"][f"OSD-{osd}"]["study_files"]]
    qc = [n for n in names if "qc_metrics" in n and n.endswith(".csv")]
    if not qc:
        return None
    dest = m.DATA / qc[0]
    m._get(f"https://osdr.nasa.gov/geode-py/ws/studies/OSD-{osd}/download?source=datamanager&file={qc[0]}", dest)
    return dest


def qc_pcs(path, parser, npc=2):
    df = pd.read_csv(path)
    # sample-name column = the one whose values parse as samples of this cohort
    col = max(df.columns, key=lambda c: sum(parser(str(v)) is not None for v in df[c]))
    df = df[[parser(str(v)) is not None for v in df[col]]]
    keys = [parser(str(v))[1:] for v in df[col]]
    num = df.select_dtypes("number")
    num = num.loc[:, num.std() > 0]
    if num.shape[1] < 2 or len(num) < 6:
        return None, 0
    num.index = pd.MultiIndex.from_tuples(keys)
    num = num.groupby(level=[0, 1]).mean()  # collapse technical replicates
    Z = (num - num.mean()) / num.std()
    Z = Z.fillna(0)
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
    pcs = pd.DataFrame(U[:, :npc] * S[:npc], index=Z.index, columns=[f"PC{i+1}" for i in range(npc)])
    pcs.index = list(pcs.index)
    return pcs, num.shape[1]


def residualize(scores, pcs, group):
    out = {}
    for t, s in scores.items():
        s2 = s.copy()
        if t in pcs:
            k = [i for i in s.index if i[0] == group and i in pcs[t].index]
            if len(k) >= 5:
                A = np.column_stack([np.ones(len(k)), pcs[t].loc[k].values])
                y = s.loc[k].values; beta = np.linalg.lstsq(A, y, rcond=None)[0]
                s2.loc[k] = y - A[:, 1:] @ beta[1:]
        out[t] = s2
    return out


def main():
    rng = np.random.default_rng(11)
    lines = []; log = lines.append
    for name, studies, parser, flt, ref, controls in m.COHORTS:
        log(f"\n######## {name}")
        tissues, infos, pcs = {}, {}, {}
        for osd, tis in studies.items():
            path = m.fetch_vst(osd)
            if path is None:
                continue
            X, info = m.load_tissue(path, parser, m.fetch_meta(osd))
            grp = [g for g, _ in X.columns]
            if grp.count(flt) < 3 or grp.count(ref) < 3:
                continue
            tissues[tis] = X; infos[tis] = info
            q = fetch_qc(osd)
            if q is None:
                print(f"{name} OSD-{osd} {tis}: no QC metrics file"); continue
            p, ncol = qc_pcs(q, parser)
            print(f"{name} OSD-{osd} {tis}: QC numeric columns {ncol}, samples matched {0 if p is None else len(p)}")
            if p is not None:
                pcs[tis] = p
        if len(pcs) < 3:
            print(f"{name}: too few tissues with QC metrics, skipped"); continue
        # Q1: technical state coupling
        q1 = {}
        for g in [flt, ref]:
            sc = {t: p["PC1"] for t, p in pcs.items()}
            M = m.block_matrix(sc, g, infos)
            if len(M) >= 4 and M.shape[1] >= 3:
                icc, pv = m.perm_p(M, rng, 5000); q1[g] = pv < 0.05; log(f"Q1 QC-PC1 {g}: n={len(M)} ICC={icc:.3f} p={pv:.4f}")
        # Q2: retained coupling after QC regression
        scores = {t: m.flight_scores(X, 200, flt, ref) for t, X in tissues.items()}
        M0 = m.block_matrix(scores, flt, infos); icc0 = m.icc1(M0) if len(M0) >= 4 else float("nan")
        res = {}
        for g in [flt] + controls:
            M = m.block_matrix(residualize(scores, pcs, g), g, infos)
            if len(M) >= 4 and M.shape[1] >= 3:
                icc, pv = m.perm_p(M, rng, 5000); res[g] = (icc, pv); log(f"Q2 flight-axis(QC removed) {g}: n={len(M)} ICC={icc:.3f} p={pv:.4f}")
        rand = []
        for _ in range(100):
            rsc = {t: m.flight_scores(X, 200, flt, ref, rng, random_axis=True) for t, X in tissues.items()}
            M = m.block_matrix(residualize(rsc, pcs, flt), flt, infos)
            if len(M) >= 4:
                rand.append(m.icc1(M))
        q95 = float(np.quantile(rand, 0.95)) if rand else float("inf")
        v = m.verdict(res, q95, flt, controls)
        icc1_ = res.get(flt, (float("nan"),))[0]
        frac = icc1_ / icc0 if icc0 and icc0 > 0 else float("nan")
        cat = "n/a" if np.isnan(frac) else (">=75%" if frac >= 0.75 else "50-75%" if frac >= 0.5 else "<50%")
        log(f"flight ICC before={icc0:.3f} after={icc1_:.3f} retained={frac:.2f}; verdict {v}")
        print(f"{name}: Q1 QC-coupled flight={q1.get(flt)} ground={q1.get(ref)} | coupling retained after QC removal {cat} | Q2: {v[0]} {v[1]}")
    (m.RES / "qc_results.txt").write_text("\n".join(lines))
    print(f"Details written locally to {m.RES / 'qc_results.txt'}")


if __name__ == "__main__":
    main()
