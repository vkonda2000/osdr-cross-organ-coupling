# Fable review — coupling_v3 pilot (2026-12-13)

**VERDICT: GO-WITH-FIXES for drafting. Use framing (B). Framing (A) is not supported.**

Method: read `coupling_v3.py`, the earlier review, `LIT_CHECK.md` and `CANDIDATES_v1.md`; skimmed the structure of `qc_check.py`. I did not open `pilot/data` or `pilot/results` and did not run the selftest (it writes into `results`). Code findings are from reading, not from execution.

## 1. Framing

**Why not (A).** The two cohorts that pass at base fail under different adjustments: RR-6 ISS-T under QC PCs, MHU-3 under IEG+clock. That is two couplings of possibly different origin, not one replicated effect. The discovery cohort (RR-23) is still not above ground control, and LAR is null. MHU-3 is n=6 vs 6 on a different normalisation.

**Recommend (B):** lead with the question; present coupling as preliminary and the confound map as the pilot's main product.

**Title.** "Systemic or organ-autonomous? A pre-registered, confound-mapped test of same-animal cross-organ coupling of spaceflight responses in four rodent missions."

**Aims.**
1. Estimate flight-minus-control cross-organ coupling per mission with one frozen statistic, then pool by random-effects meta-analysis.
2. Attribute the shared axis: body condition, tissue-quality/degradation, acute stress, circadian phase, or residual. Report each as a candidate mediator or artefact, not as a pass/fail filter.
3. Exploratory: sampling context (on-orbit terminal vs live return; single vs group housing) and which accessible tissue reports the shared axis.

## 2. Reading the flags

**RR-6 ISS-T QC PC2.** Treat it as a lead, not a finding. Roughly 32 calibration tests were run at 0.05, so 1-2 flags are expected by chance; two appeared, one in a cohort with no coupling to remove. It does fit the prior concern: frozen-carcass dissection gives a per-animal, body-wide quality factor, and only this cohort has it. Write: "in the on-orbit-terminal cohort, coupling is not separable from a sample-quality axis."

**ISS-T vs LAR.** Uninterpretable as biology. It is confounded with duration, anaesthetic and carcass handling, and the difference between arms was never tested. MHU-3 (live return, fresh dissection) passing at base argues against "on-orbit only".

**Power of the calibration.** The 200 draws are not the limit (Monte Carlo SE about 0.015 at p=0.05). The limit is n. At n=6-9, one or two random covariates remove 1-2 of 5-8 degrees of freedom per tissue, so the null ICC distribution is wide. A real covariate must carry most of the shared variance to be flagged. "Not beyond chance" is therefore uninformative, not exoneration. Retention below 50% without a flag (RR-23 adj_all) is what five random covariates would also do. Run the selftest weight-artefact case at n=6 and n=9 and report how often the flag fires.

## 3. Must-fix in `coupling_v3.py`

1. **PASS does not require the bootstrap CI.** `core` in `evaluate` omits `diffCI>0`. Your stated rule includes it. Under that rule RR-23 adj_clock and adj_ieg_clock are not PASS, and neither is ISS-T adj_rin. Fix the rule or stop citing PASS.
2. **Adjustment is silently skipped.** `adjust` needs `len(k) >= 5` and `len(k) - ncov >= 4`. At n=6, any model with 3+ covariates is a no-op. This is the likely reason MHU-3 adj_all is PASS with >=75% retained while adj_ieg_clock is FAIL with <50%. With n=8, adj_all (5 covariates) is skipped; with n=9 it runs. Small control groups (BSL) are skipped while flight is adjusted, which biases `flight>control`. Log every (variant, group, tissue) that was actually adjusted; mark the rest "not estimable".
3. **One NaN drops a whole covariate** for that tissue (`Ck.notna().all()`), also silently. The `ncov` table then compares against the wrong null (MHU-3 adj_all is 3 covariates at most, compared with k=5).
4. **The calibration null is mis-specified.** Random covariates are drawn independently per tissue. Weight is one value per animal across tissues, and IEG, clock and QC are plausibly correlated across tissues. Independent draws remove less shared variance than a shared random covariate would, so the test is anti-conservative for exactly those covariates. Replace with: permute the real covariate across animals within group, using the same permutation in every tissue.
5. **Z-scoring happens before the complete-animal filter**, so columns are not standardised on the animals used. Standardise after `dropna`, and again inside each bootstrap draw.
6. **ICC is compared across groups of different n** (9 vs 6, 8 vs 5). ICC(1) on centred columns has n-dependent bias and much larger variance at small n. Subsample flight to the control n, or report the pooled difference only.
7. **Percentile bootstrap at n=6-9 under-covers.** Call the interval approximate; make the meta-analysis the inferential test.
8. **The random-axis null still uses random signs** and does not exclude IEG/clock genes as the real axis does. Where it fails (ISS-T adj_ieg, MHU-3 adj_clock), read it as "a generic per-animal factor is as coupled as the flight axis". Add the within-group PC1 coupling test from the earlier review.
9. **Over-adjustment.** QC PCs come from all numeric QC columns, some of which track biology (genes detected, composition). IEG and clock scores come from the same library as the flight score, so they share sample-level noise. Weight, stress and circadian state may be the trait itself. Treat "retained" as attribution, not as an artefact test.
10. Minor: `num_col(meta, "weight")` takes the first column containing "weight"; confirm it is the intended field in each OSD.

Items 1-4 change cited verdicts. Re-run before citing any adjusted result.

## 4. Claims the proposal must NOT make

- "Flight-specific coupling, replicated in a held-out mission."
- "Susceptibility is a body-wide individual trait" as a result.
- "Coupling is robust to weight, RNA quality, stress and circadian adjustment", or "confounds ruled out". Several adjustments did not run.
- "Present on orbit, lost after return."
- "The coupling is a tissue-quality artefact." One flag among about 32 tests does not show that either.
- Any PASS count, or n given as 7-10. State complete animals: 6-9 per group.
- "MHU-3 confirms RR-6." It passes at base and fails under different covariates.

**Safe sentence.** "In three of four cohorts, per-animal flight-axis scores were correlated across organs beyond permutation; coupling exceeded ground control with a bootstrap interval excluding zero in two (RR-6 ISS-T, MHU-3; n=6-9), not in the discovery cohort, and was absent in RR-6 live return. Its specificity and origin are unresolved."
