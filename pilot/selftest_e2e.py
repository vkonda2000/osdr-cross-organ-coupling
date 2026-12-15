"""End-to-end CLI dry run of confirm.py (Step 1 -> Step 2) on FAKE cohorts in a temp dir. SYNTHETIC ONLY:
network blocked, cv.DATA / cv.RES redirected, COHORTS replaced. Checks the guards of §3.3 / §5.3 / §6.
Usage: uv run -q --no-project --with pandas --with scipy python selftest_e2e.py"""
import sys, io, json, tempfile, contextlib, shutil, atexit
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import confirm as C  # noqa: E402
cv = C.cv
import qc_check  # noqa: E402
qc_check.fetch_qc = lambda osd: None
def _noget(*a, **k):
    raise RuntimeError("network blocked in test")
cv._get = _noget
rng = np.random.default_rng(7); ok = True
genes = [f"ENSMUSG{i:011d}" for i in range(1500)]
F = [f"F{i}" for i in range(1, 11)]; G = [f"G{i}" for i in range(1, 11)]


def check(name, cond):
    global ok; ok &= bool(cond); print(f"  [{'ok' if cond else 'FAIL'}] {name}")


def mk(acc, flt, gc, extra=()):
    sn = [f"S{acc}_{a}" for a in flt + gc]; mu = rng.gamma(2, 100, len(genes))
    df = pd.DataFrame(rng.poisson(mu[:, None], (len(genes), len(sn))), index=genes, columns=sn)
    for e in extra:
        df[e] = rng.poisson(mu)
    df.to_csv(cv.DATA / f"GLDS-{acc}_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv")
    pd.DataFrame({"id.sample name": sn, "id.accession": f"OSD-{acc}", "study.source name": flt + gc,
                  "study.factor value.spaceflight": ["Space Flight"] * len(flt) + ["Ground Control"] * len(gc)}
                 ).to_csv(cv.DATA / f"meta3_OSD-{acc}.csv", index=False)


def setup(extra_col=False):
    td = Path(tempfile.mkdtemp(prefix="confirm_e2e_")); atexit.register(shutil.rmtree, td, True); cv.DATA = td / "data"; cv.RES = td / "res"; cv.DATA.mkdir(); cv.RES.mkdir()
    cohorts = []
    for ci in range(3):
        b = 9000 + 10 * ci
        mk(b + 1, F[:6], G[:6]); mk(b + 2, F[:5], G[:5], ["weird_col"] if (extra_col and ci == 0) else [])
        mk(b + 3, F[5:10], G[5:9]); mk(b + 4, F[1:7], G[:6])
        cohorts.append(dict(name=f"fake{ci}", osds=[b + 1, b + 2, b + 3, b + 4],
                            block_of_acc={str(b + 1): "LIVER", str(b + 2): "EYE", str(b + 3): "EYE", str(b + 4): "KIDNEY"},
                            filt={}, genotype=None, controls=["GC"], independent=ci < 2, K=200,
                            pinned=(["EYE", "KIDNEY", "LIVER"], 5, 6)))
    C.COHORTS[:] = cohorts


def run(*args):
    sys.argv = ["confirm.py", *args, "--doi", "10.17605/OSF.IO/TEST1"]; buf = io.StringIO(); code = 0
    with contextlib.redirect_stdout(buf):
        try:
            C.main()
        except SystemExit as e:
            code = e.code if e.code is not None else 0
    return buf.getvalue(), code


QUICK = ["--nperm", "50", "--nrand", "5", "--ncalib", "5", "--nperm-pool", "100", "--nboot", "50"]
print("== clean fake design: Step 1 then Step 2 (quick counts)")
setup()
o, code = run("--eligibility"); check("Step 1 ran; all fake cohorts match their pinned design", code == 0 and o.count("matches §3.1=True") == 3)
L = json.loads((cv.RES / "eligibility_log.json").read_text())
check(f"critical values logged for {len(L['h2_critical'])} pools", len(L["h2_critical"]) >= 5)
o2, code = run("--eligibility"); check("Step 1 refuses to overwrite its log", code != 0 and "exists" in str(code))
o, code = run("--analyse", *QUICK)
check("Step 2 ran end to end and printed an outcome", code == 0 and "OUTCOME:" in o)
check("changed counts are tagged NON-REGISTERED", "NON-REGISTERED" in o)
outs = list(cv.RES.glob("confirm_NON*.txt")); txt = outs[0].read_text() if outs else ""
check("detail file has pooled line, independent pool, equal weights, leave-outs, dependence label",
      all(k in txt for k in ("pooled flight ICC", "] independent:", "equal weights", "leave out fake0", "dependence label")))
pos = [o.find(f"fake{i}: blocks") for i in range(3)]
check("all design checks print before any descriptive output", all(p >= 0 for p in pos) and max(pos) < o.find("OUTCOME"))
(cv.RES / "confirm_primary.txt").write_text("x")
o, code = run("--analyse"); check("PRIMARY run refuses to overwrite an existing primary result", code != 0 and "exists" in str(code))
(cv.RES / "confirm_primary.txt").unlink()
p = next(cv.DATA.glob("GLDS-9001_*")); p.write_text(p.read_text() + "\n")
o, code = run("--analyse", *QUICK); check("a changed count file stops Step 2", code != 0 and "sha256" in str(code))
print("== unmatched count-table column")
setup(extra_col=True)
o, code = run("--eligibility"); check("Step 1 logs one unmatched column name", "unmatched column names=1" in o)
o, code = run("--analyse", *QUICK); check("Step 2 stops on an unmatched column", code != 0 and "unmatched" in str(code))
o, code = run("--analyse", *QUICK, "--accept-header-blocks"); check("explicit flag lets it run and is recorded in the tag",
                                                                       code == 0 and "accept-header-blocks" in o)
print("E2E SELFTEST", "PASSED" if ok else "FAILED")
