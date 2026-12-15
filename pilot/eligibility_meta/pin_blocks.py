"""Pin confirmatory block lists from OSDR public metadata only (no expression data).
Rule (registered): RNA-seq samples with processed RSEM counts; pools excluded; one row per animal (source name).
Tissues of one organ are merged into one block first (membership = present in >=1 member tissue).
A block is kept if its flight n >= 80% of the best block's flight n. Complete = present in every kept block.
If complete n < 5 in flight or primary control, drop the block whose removal maximises min(complete FLT, GC)
(ties: larger sum, then alphabetical), repeat until both >= 5 or < 3 blocks remain (then ineligible)."""
import csv, io, sys, collections, pathlib, itertools
DL = pathlib.Path(sys.argv[1])
FLT, GC = "Space Flight", "Ground Control"
C = {
 "RR-1": dict(tis={"48": "LIVER", "98": "ADRENAL", "99": "MUSCLE", "100": "EYE", "101": "MUSCLE", "102": "KIDNEY",
                   "103": "MUSCLE", "104": "MUSCLE", "105": "MUSCLE", "397": "EYE", "419": "MUSCLE"},
              filt={"48": ("study.factor value.dissection condition", "Carcass")}),
 "RR-3": dict(tis={"137": "LIVER", "161": "ADRENAL", "162": "EYE", "163": "KIDNEY", "194": "EYE", "270": "HEART",
                   "352": "BRAIN"}),
 "RR-10 WT": dict(tis={"462": "KIDNEY", "563": "BRAIN", "564": "BRAIN", "612": "BRAIN", "667": "COLON", "899": "CECUM",
                       "900": "LUNG"}, geno="Wild Type"),
 "MHU-3 Nrf2KO": dict(tis={"457": None}, geno="Nrf2KO", gc="Ground control"),
}
def rows(acc):
    r = list(csv.reader(io.StringIO((DL / f"meta_OSD-{acc}.csv").read_text(encoding="utf-8", errors="replace"))))
    h = r[0]; return h, [dict(zip(h, x)) for x in r[1:] if len(x) == len(h)]
def members(name, cfg, split_tissue=False):
    mem = collections.defaultdict(lambda: collections.defaultdict(set))   # block -> group -> animals
    raw = collections.defaultdict(lambda: collections.defaultdict(set))   # accession/tissue -> group -> animals
    gcl = cfg.get("gc", GC)
    for acc, blk in cfg["tis"].items():
        h, R = rows(acc)
        for x in R:
            if "rna-sequencing" not in x["id.assay name"]: continue
            src = x["study.source name"].strip()
            if not src or "pool" in src.lower(): continue
            g = next((x[k] for k in x if k.startswith("study.factor value.spaceflight")), "")
            g = {FLT: "FLT", gcl: "GC"}.get(g)
            if g is None: continue
            gk = [k for k in x if "genotype" in k]
            if cfg.get("geno") and not any(x[k] == cfg["geno"] for k in gk): continue
            f = cfg.get("filt", {}).get(acc)
            if f and x.get(f[0]) != f[1]: continue
            b = blk or x["study.factor value.tissue"].upper()
            mem[b][g].add(src); raw[f"OSD-{acc}:{b}"][g].add(src)
    return mem, raw
def complete(mem, bl, g):
    s = None
    for b in bl: s = set(mem[b][g]) if s is None else s & mem[b][g]
    return s or set()
out = {}
for name, cfg in C.items():
    mem, raw = members(name, cfg)
    print(f"\n=== {name}")
    for k, v in sorted(raw.items()): print(f"   {k:28s} FLT {len(v['FLT']):2d}  GC {len(v['GC']):2d}")
    best = max(len(mem[b]["FLT"]) for b in mem)
    kept = sorted(b for b in mem if len(mem[b]["FLT"]) >= 0.8 * best)
    print(f"   blocks (merged): " + ", ".join(f"{b}={len(mem[b]['FLT'])}/{len(mem[b]['GC'])}" for b in sorted(mem)))
    print(f"   80% rule (best flight n {best}): kept {kept}")
    log = []
    while True:
        nf, ng = len(complete(mem, kept, "FLT")), len(complete(mem, kept, "GC"))
        log.append((list(kept), nf, ng))
        if min(nf, ng) >= 5 or len(kept) < 3: break
        cand = []
        for b in kept:
            r = [x for x in kept if x != b]
            a, c = len(complete(mem, r, "FLT")), len(complete(mem, r, "GC"))
            cand.append((-min(a, c), -(a + c), b))
        kept = [x for x in kept if x != sorted(cand)[0][2]]
    for bl, nf, ng in log: print(f"   {bl} -> complete FLT {nf} / GC {ng}")
    ok = len(kept) >= 3 and min(nf, ng) >= 5
    m = min(nf, ng); w = (nf - 1) * len(kept) * (len(kept) - 1); wd = (m - 1) * len(kept) * (len(kept) - 1)
    print(f"   ELIGIBLE={ok}  k={len(kept)}  w_flight={w}  w_delta={wd}")
    print(f"   complete FLT: {sorted(complete(mem, kept, 'FLT'))}")
    print(f"   complete GC : {sorted(complete(mem, kept, 'GC'))}")
    out[name] = (ok, w, wd)
for i, lab in [(1, "flight"), (2, "delta")]:
    tot = sum(v[i] for v in out.values() if v[0])
    print(f"\nweight shares ({lab}):", {k: round(v[i] / tot, 3) for k, v in out.items() if v[0]})
# RR-10 vs RR-23 shared animals
def srcs(accs):
    s = set()
    for a in accs:
        f = DL / f"meta_OSD-{a}.csv"
        if f.exists(): s |= {x["study.source name"].strip() for x in rows(a)[1]}
    return s
rr23 = srcs("463 464 506 512 513 515 525 576 665 666 770".split()); rr10 = srcs("462 563 564 612 667 899 900".split())
print("\nRR-23 vs RR-10 shared source names:", sorted(rr23 & rr10)[:10], "| prefixes RR-23:", sorted({x.split('_')[0] for x in rr23})[:6], "RR-10:", sorted({x.split('_')[0] for x in rr10})[:6])
