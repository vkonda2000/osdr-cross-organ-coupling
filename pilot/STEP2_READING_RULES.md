# Step 2 reading rules (written 2026-12-13 BEFORE the final pilot batch; do not edit after the runs)

Scope: coupling_v6.py final pilot batch = K 100/200/500 on the 4 exploratory cohorts, RSEM-vs-VST on RR-23,
generic-factor diagnostics, floored-vs-unfloored interval. All pilot cohorts stay EXPLORATORY whatever happens.
MHU-3 Nrf2KO is not run in this batch.

## 1. Primary K
- K = 200 is primary (fixed before seeing 100/500). 100 and 500 are sensitivity only.
- STABLE = each cohort's base verdict (PASS/WEAK/FAIL) is the same at all three K, or differs by one step
  (PASS<->WEAK, WEAK<->FAIL) at only one of K 100/500.
- UNSTABLE = a cohort moves PASS<->FAIL, or MHU-3 is PASS only at K = 200.
  -> Fable STOP rule: the draft drops all pilot claims and becomes the estimation + sampling-design proposal.

## 2. adj_genpc1 (generic factor from non-axis genes), one-way reading only
- Coupling survives (flight perm p < 0.05 AND flight > random q95 after adjustment): cite as evidence the coupling is
  not just a transcriptome-wide animal factor.
- Coupling lost: report "not separable from a transcriptome-wide animal factor". Never "confound", never a
  material_confound flag. Synthetic tests show it removes genuine broad coupling (Fable 20/20; ours 9/20).

## 3. Generic-factor diagnostics (descriptive, never change a verdict)
- (i) |corr| between flight-group generic-PC1 gene loadings and the non-axis flight-minus-ground mean difference, per
  tissue. High (> 0.3 in most tissues) = the "generic" factor is largely the flight response leaking past the axis
  -> supports reading any loss under adj_genpc1 as uninformative.
- (ii) cross-organ mean r^2 of generic-PC1 scores, flight vs each control, at reported n. Expected under no coupling
  ~ 1/(n-1). Flight clearly above controls = a body-wide generic state specific to flight (a finding to describe,
  not a confound). Similar in flight and controls = generic animal factor not flight-specific.

## 4. RSEM-vs-VST on RR-23 (same per-tissue median-of-ratios + log2 path MHU-3 uses)
- Same base verdict as VST -> normalisation is not driving verdicts; MHU-3 PASS may be cited as exploratory.
- RR-23 changes verdict under RSEM (either direction) -> stop citing the MHU-3 PASS as support; state the
  normalisation dependence. NOT a STOP.
- Either way: the OSF registration fixes ONE normalisation rule for all confirmatory cohorts (RSEM raw counts ->
  per-tissue median-of-ratios + log2, since every candidate cohort has RSEM tables and not all have VST).

## 5. Floored vs unfloored difference interval
- Unfloored is the reported statistic regardless of result. The floored line is logged only to answer Neon's
  claim that floored bounds "would almost certainly fail". The "floored at zero" sentence is deleted from the draft
  either way.

## 6. --power synthetic cases (run before the real batch)
- adj_genpc1 survival rates for coupled / broad-coupled / generic-artefact are reported in the methods as the
  operating characteristics of that check. No threshold is tuned on them.
