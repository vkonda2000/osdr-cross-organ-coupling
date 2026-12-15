# Step 2 outcome (2026-12-14), read against STEP2_READING_RULES.md (unchanged since written)

Runs: coupling_v6.py --K 200 (primary), --K 100, --K 500, --only RR-23 --rsem. ~30-35 min each, one CPU.

## s1 K stability -> STABLE, no STOP
| Cohort | K100 | K200 | K500 |
|---|---|---|---|
| RR-23 | WEAK | WEAK | WEAK |
| RR-6 ISS-T | WEAK | WEAK | WEAK |
| RR-6 LAR | FAIL | FAIL | FAIL |
| MHU-3 WT | WEAK (diffCI vs GC lost) | PASS | PASS |
MHU-3 PASS holds at K 200/500, not 100: disclose as fragile.

## s2 adj_genpc1 (one-way)
Survives: RR-23 (all K), MHU-3 (all K). RR-6 ISS-T: survives at K100/500, lost at K200 (primary) -> "not separable".

## s3 diagnostics (K200)
Leakage |r|>0.3: RR-23 0/10, ISS-T 1/5 (TMS), LAR 2/4, MHU-3 0/7 -> generic factor mostly NOT flight leakage.
Generic cross-organ r^2 vs null: RR-23 flight at null; ISS-T flight ~ GC, both above null (not flight-specific);
MHU-3 flight 0.55 and GC 0.34 vs null 0.20 (body-wide animal factor in both groups; no interval, so not called
"clearly above"). LAR at/below null.

## s4 RSEM vs VST (RR-23) -> same base verdict (WEAK); normalisation not driving verdicts; MHU-3 PASS citable
as exploratory. RSEM tables keep more samples (11/11 blocks; complete GC 8, VIV 8 vs VST 7, 6) -> register RSEM
raw counts + per-tissue median-of-ratios as the single rule.

## Sensitivity notes for the draft
- K100: RR-6 ISS-T adj_qc2 = material_confound (beyond chance, <50% retained). First material flag anywhere;
  non-primary K; disclose.
- Individual adjustment cells move by about one step across K (e.g. MHU-3 adj_clock PASS at K200, FAIL at K500).
  Report the K200 grid, with one line on sensitivity.

## s5 floored CI: pending (lines are in results files only).
