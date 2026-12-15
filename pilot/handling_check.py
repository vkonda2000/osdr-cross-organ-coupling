"""Handling-artefact check for the cross-organ coupling pilot (LOCAL ONLY; reuses cached data in ./data).

Per-animal handling / time-to-freeze / cold-ischaemia differences hit every organ of that animal and induce
immediate-early and heat-shock genes. Two tests per cohort:
  H1  Are immediate-early-gene (IEG) scores themselves coupled across organs in flight animals?
  H2  Does flight-axis coupling survive when IEG genes are excluded from the axis AND each tissue's
      IEG score is regressed out of the flight score (within group)?
Note: regressing out a noisy proxy leaves residual confounding, so H2 alone cannot clear an artefact;
read it together with H1 and the retained fraction (a large drop means the coupling tracks handling).
Stdout: gene-match counts, categories and pass/fail lines only. Details -> results/handling_results.txt
Usage (WSL): ~/.local/bin/uv run -q --no-project --with pandas --with scipy python handling_check.py
"""
import numpy as np, pandas as pd
import rr23_icc as m

IEG = {  # mouse Ensembl gene ids (symbol for readability); count of matches is printed as a sanity check
    "ENSMUSG00000021250": "Fos", "ENSMUSG00000003545": "Fosb", "ENSMUSG00000052684": "Jun",
    "ENSMUSG00000052837": "Junb", "ENSMUSG00000038418": "Egr1", "ENSMUSG00000037868": "Egr2",
    "ENSMUSG00000026628": "Atf3", "ENSMUSG00000091971": "Hspa1a", "ENSMUSG00000090877": "Hspa1b",
    "ENSMUSG00000024190": "Dusp1", "ENSMUSG00000053560": "Ier2", "ENSMUSG00000003541": "Ier3",
    "ENSMUSG00000023034": "Nr4a1", "ENSMUSG00000044786": "Zfp36", "ENSMUSG00000020423": "Btg2",
    "ENSMUSG00000003032": "Klf4",
}


def ieg_rows(X):
    idx = pd.Index([str(i).split(".")[0] for i in X.index])
    hit = idx.isin(list(IEG)) | idx.isin(list(IEG.values()))
    return hit


def ieg_score(X, ref):
    hit = ieg_rows(X)
    V = X.loc[hit]
    grp = np.array([g for g, _ in X.columns])
    mu = V.loc[:, grp == ref].mean(axis=1); sd = V.std(axis=1, ddof=1) + 1e-6
    return ((V.sub(mu, axis=0)).div(sd, axis=0)).mean(axis=0), int(hit.sum())


def residualize(scores, iegs, group):
    out = {}
    for t, s in scores.items():
        s2 = s.copy()
        k = [i for i in s.index if i[0] == group]
        if len(k) >= 4:
            y = s.loc[k].values; x = iegs[t].loc[k].values
            A = np.column_stack([np.ones(len(x)), x]); beta = np.linalg.lstsq(A, y, rcond=None)[0]
            s2.loc[k] = y - A[:, 1] * beta[1]
        out[t] = s2
    return out


def main():
    rng = np.random.default_rng(7)
    lines = []; log = lines.append
    for name, studies, parser, flt, ref, controls in m.COHORTS:
        log(f"\n######## {name}")
        tissues, infos, iegs = {}, {}, {}
        for osd, tis in studies.items():
            path = m.fetch_vst(osd)
            if path is None:
                continue
            X, info = m.load_tissue(path, parser, m.fetch_meta(osd))
            grp = [g for g, _ in X.columns]
            if grp.count(flt) < 3 or grp.count(ref) < 3:
                continue
            sc, n = ieg_score(X, ref)
            print(f"{name} OSD-{osd} {tis}: IEG genes matched {n}/{len(IEG)}")
            tissues[tis] = X.loc[~ieg_rows(X)]; infos[tis] = info; iegs[tis] = sc
        # H1: IEG coupling
        h1 = {}
        for g in [flt, ref]:
            M = m.block_matrix(iegs, g, infos)
            if len(M) >= 4 and M.shape[1] >= 3:
                icc, p = m.perm_p(M, rng, 5000); h1[g] = (icc, p); log(f"H1 IEG {g}: n={len(M)} ICC={icc:.3f} p={p:.4f}")
        # H2: flight coupling without IEG genes and with IEG score regressed out
        scores = {t: m.flight_scores(X, 200, flt, ref) for t, X in tissues.items()}
        res = {}
        M0 = m.block_matrix(scores, flt, infos)
        icc0 = m.icc1(M0) if len(M0) >= 4 else float("nan")
        for g in [flt] + controls:
            rs = residualize(scores, iegs, g)
            M = m.block_matrix(rs, g, infos)
            if len(M) >= 4 and M.shape[1] >= 3:
                icc, p = m.perm_p(M, rng, 5000); res[g] = (icc, p); log(f"H2 flight-axis(IEG removed) {g}: n={len(M)} ICC={icc:.3f} p={p:.4f}")
        rand = []
        for _ in range(100):
            rsc = {t: m.flight_scores(X, 200, flt, ref, rng, random_axis=True) for t, X in tissues.items()}
            M = m.block_matrix(residualize(rsc, iegs, flt), flt, infos)
            if len(M) >= 4:
                rand.append(m.icc1(M))
        q95 = float(np.quantile(rand, 0.95)) if rand else float("inf")
        v = m.verdict(res, q95, flt, controls)
        h1flag = bool(flt in h1 and h1[flt][1] < 0.05)
        icc1_ = res.get(flt, (float("nan"),))[0]
        frac = icc1_ / icc0 if icc0 and icc0 > 0 else float("nan")
        cat = "n/a" if np.isnan(frac) else (">=75%" if frac >= 0.75 else "50-75%" if frac >= 0.5 else "<50%")
        h1gc = bool(ref in h1 and h1[ref][1] < 0.05)
        log(f"H1 IEG coupled in {flt}: {h1flag}, in {ref}: {h1gc}; flight ICC before={icc0:.3f} after={icc1_:.3f} retained={frac:.2f}; H2 verdict {v}")
        print(f"{name}: H1 IEG-coupled flight={h1flag} ground={h1gc} | coupling retained after IEG removal {cat} | H2: {v[0]} {v[1]}")
    (m.RES / "handling_results.txt").write_text("\n".join(lines))
    print(f"Details written locally to {m.RES / 'handling_results.txt'}")


if __name__ == "__main__":
    main()
