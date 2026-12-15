"""Alternative registered rule: among block subsets (k>=3), choose the largest k with complete n >= 5 in FLT and GC;
ties -> larger min(complete), then larger sum, then alphabetical. Also report what happens without the eye merge."""
import sys, itertools, importlib.util, io, contextlib
spec = importlib.util.spec_from_file_location("pb", sys.argv[2]); pb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(pb)
def pick(mem, floor=5):
    B = sorted(mem); best = None
    for k in range(len(B), 2, -1):
        for bl in itertools.combinations(B, k):
            f, g = len(pb.complete(mem, bl, "FLT")), len(pb.complete(mem, bl, "GC"))
            if min(f, g) < floor: continue
            key = (-min(f, g), -(f + g), bl)
            if best is None or key < best[0]: best = (key, bl, f, g)
        if best: return best[1:]
    return None
res = {}
for variant in ["merged", "eye_split"]:
    print(f"\n##### {variant}")
    for name, cfg in pb.C.items():
        cfg = dict(cfg); tis = dict(cfg["tis"])
        if variant == "eye_split":
            tis = {a: ("RETINA" if a in ("397", "194") else b) for a, b in tis.items()}
        cfg["tis"] = tis; mem, _ = pb.members(name, cfg)
        for floor in (5, 4):
            r = pick(mem, floor)
            if r: bl, f, g = r; w = (f - 1) * len(bl) * (len(bl) - 1); wd = (min(f, g) - 1) * len(bl) * (len(bl) - 1)
            print(f"  {name:13s} floor {floor}: " + (f"k={len(bl)} {list(bl)} complete {f}/{g} w={w} wd={wd}" if r else "none"))
            if floor == 5 and variant == "merged": res[name] = (w, wd) if r else (0, 0)
for i, lab in [(0, "flight"), (1, "delta")]:
    t = sum(v[i] for v in res.values()); print(lab, {k: round(v[i] / t, 3) for k, v in res.items()})
