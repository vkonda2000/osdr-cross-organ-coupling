"""Export per-member-tissue animal lists (public OSDR metadata only) for the blocks pinned in registration §3.1.
Used by ocsim.py and confirm.py --selftest to reproduce the real missing-member patterns of merged blocks.
Usage: python -I export_membership.py <metadata_dir> pin_blocks.py > membership.json"""
import sys, json, io, contextlib, importlib.util
spec = importlib.util.spec_from_file_location("pb", sys.argv[2]); pb = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    sys.argv = [sys.argv[0], sys.argv[1]] + sys.argv[2:]; spec.loader.exec_module(pb)
PINNED = {"RR-1": ["ADRENAL", "EYE", "KIDNEY", "MUSCLE"], "RR-3": ["EYE", "KIDNEY", "LIVER"],
          "RR-10 WT": ["BRAIN", "KIDNEY", "LUNG"],
          "MHU-3 Nrf2KO": ["BROWN ADIPOSE TISSUE", "CEREBRUM", "LIVER", "SPLEEN", "TEMPORAL BONE", "THYMUS", "WHITE ADIPOSE TISSUE"]}
out = {}
for name, cfg in pb.C.items():
    _, raw = pb.members(name, cfg)
    out[name] = {k: {"block": k.split(":", 1)[1], "FLT": sorted(v["FLT"]), "GC": sorted(v["GC"])}
                 for k, v in sorted(raw.items()) if k.split(":", 1)[1] in PINNED[name]}
print(json.dumps(out, indent=1))
