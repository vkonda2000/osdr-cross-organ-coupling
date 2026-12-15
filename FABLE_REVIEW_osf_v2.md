# Fable review: OSF_REGISTRATION_v2.md and pilot/confirm.py (2026-12-14)

**VERDICT: FIX-FIRST.**

The design, the decision table and the disclosures are now fileable in substance, and v1's M1–M6 were all acted on. Filing is blocked by one code bug that makes the registered run return "H1a" on pure noise, by two missing guards, and by one decision-table reading that my simulation shows is not supported. All fixes are code, text or synthetic work. None needs confirmatory data. Estimated effort: 1–2 days including the simulation rerun.

**What I did.**
- Read the registration, the v1 review, `confirm.py`, `ocsim.py`, the 400-replicate log, `ELIGIBILITY_METADATA.md` and the `pin_blocks` log, and the parts of `coupling_v6.py` that `confirm.py` calls.
- Verified the `coupling_v6.py` hash (`a54e6ffa…`, unchanged).
- Ran four synthetic checks that import `confirm.py` (results below). The scripts are temporary, in `C:\Users\vijay\AppData\Local\Temp\claude\8c44da0554515667\0c7e9f99-5fd3-433f-b65f-e421d7af3875\scratchpad\` (`t1.py`, `t3.py`, `oc2.py`); the designs are described here so they can be rebuilt.
- Opened nothing under `pilot/data` or `pilot/results`, downloaded nothing, ran no confirmatory mode, and edited no file other than this one.

**Not checked:** the miRNA GEO-to-OSDR key check against real metadata (see S6), and the count-table headers (Step 1 has not been run, correctly).

---

## Must-fix

### M1. The pooled tests return NaN for RR-3, and NaN is reported as H1a (blocker)

**Where.** `confirm.py:207-208` (`PoolCohort.__init__`), `182-190` (`nanz`, `to_blocks`), `229-248` (`perm_flight`, `perm_delta`), `289-305` (`decide`), `527-534` (random-set ICCs).

**What happens.**
- `PoolCohort` standardises each member tissue among the complete animals only.
- In RR-3 the EYE block is whole eye (OSD-162: F1–F5) plus retina (OSD-194: F6–F10). The complete flight animals are F2–F6, so F6 is the only complete animal in the retina column. The same holds for G6 in ground control.
- A standard deviation of one value is NaN. F6's EYE value is NaN, `zcols` spreads it to the whole EYE column, and the RR-3 flight ICC is NaN. So is the pooled statistic.
- In both permutation tests the comparison `value >= NaN` is always false, so the p-value is 1/(nperm + 1). `decide` then declares **H1a**.

**Evidence.** I gave `PoolCohort` random scores with the RR-3 membership table from `ELIGIBILITY_METADATA.md`, and pure noise for the other three cohorts. Output: `flight: nan, p_flight: 0.0033, delta: nan, p_delta: 0.0033, outcome: 'H1a'` (300 permutations).

**Why nothing caught it.** `ocsim.py:5` assumes every animal is complete and every block is one tissue. The self-test pooled checks do the same. The merged path with missing members has never been exercised.

**Fix.**
1. Build the pooled inputs from the merge-aware `cv.block_matrix` output that `cohort_inputs` already computes at `confirm.py:519`. That standardises each tissue over all of the group's animals in that tissue, merges, keeps complete animals and re-standardises. It is finite for RR-3 and it makes §5.1 and §5.3 use the same matrices.
2. Run the label permutation on the stacked block matrices, with columns re-standardised within the permuted groups. For one-tissue blocks with complete animals this is numerically the same as the current code, so the existing OC table stays valid for that case.
3. Build the random-set ICCs and the bootstrap the same way.
4. In `decide`, stop with an error if any observed statistic, any per-cohort ICC or any permuted value is not finite. Never compare against NaN.
5. Add a self-test that runs `decide` on the real RR-1, RR-3 and RR-10 membership tables (public metadata) with random scores, and checks finite output and a null rejection rate near 5%.
6. Rerun `ocsim.py` with those membership patterns, not the complete-animal simplification. Replace the §7 table.
7. Replace the §5.3 "Inputs" paragraph with:
   > Per-tissue scores are standardised within group over all of the group's animals in that tissue, merged into blocks, restricted to complete animals, and the blocks re-standardised. These are the same matrices as in §5.1. The label permutation reassigns rows of the stacked block matrices and re-standardises within the permuted groups.

### M2. The H1b / H1c split does not separate a flight-axis effect from a generic animal factor

**Where.** Registration §2 (table rows H1b, H1c), §7 (table and "Reading").

**Evidence.** I added a scenario that `ocsim.py` lacks: a generic animal factor shared across tissues in both groups (random gene loadings, SD 0.3 against noise SD 0.5), with no cross-organ coupling along the flight axis. 200 replicates, 500 permutations, 100 random sets.

| Generic factor only | H1a | H1b | H1c | H2 | H3 |
|---|---|---|---|---|---|
| strong flight effect (as `ocsim.py`) | 0.045 | **0.785** | 0.020 | 0.005 | 0.145 |
| weak flight effect (effect SD 0.15) | 0.075 | **0.925** | 0 | 0 | 0 |
| no flight effect | 0.050 | **0.950** | 0 | 0 | 0 |

- H1a holds its level. That is the good news.
- H1b fires 79–95% of the time when the truth is H1c's reading. H1c is close to unreachable.
- Cause: at n = 5–6 the top-|t| genes are partly chosen by the chance group difference in the generic factor, and that difference has the same sign in every tissue. Random-sign gene sets do not share a sign across tissues, so they understate what a generic factor does to the real axis.

**Fix (choose one, state it in §2 and §7).**
- **Preferred:** merge H1b and H1c into one outcome, "cross-organ coupling present; not shown to be specific to flight". Report the random-gene comparison as a descriptive line. This removes a claim the design cannot support.
- **Or:** keep both rows, change the H1b reading to "exceeds random gene sets; this does not exclude a transcriptome-wide animal factor", and add the generic scenario to the §7 table.

Either way, add the generic scenario to `ocsim.py`.

### M3. The primary run is not locked to one random stream

**Where.** `confirm.py:568-570` (`--nperm`, `--nrand`, `--ncalib`, `--nperm-pool`, `--nboot`), `611-612`, `633-634`.

**Problem.**
- These options change the random stream, and the run is still tagged PRIMARY. A pooled p-value near 0.05 can be moved by rerunning with `--nperm 4999`. §5.3 promises "one run".
- The pooled tests share one generator with the descriptive battery (`cv.run_cohort`), so the primary p-values depend on every descriptive draw before them.
- A second PRIMARY run overwrites `confirm_primary.txt` without warning.

**Fix.**
1. Give `decide` its own generator, for example `np.random.default_rng([SEED, 1])`, and the random-set draws another.
2. In `--analyse`, tag the run PRIMARY only if every option above is at its default. Otherwise tag it "NON-REGISTERED".
3. Refuse to overwrite an existing `confirm_primary.txt`.
4. State the fixed counts in §5.3 (they are there for permutations; add "200 random sets" as fixed in code).

### M4. Step 2 runs on a changed design without anyone deciding to

**Where.** `confirm.py:332-346` (`keys_from_headers`), `594-600`, `607-618`.

**Problem.**
- A count-table column that is not found in the metadata index is dropped silently (`row = None`).
- If one accession uses different column names, the overlap rule quietly picks other blocks, or marks the cohort ineligible. The log records `matches_registration: false`, but `--analyse` never reads that field.
- §3.3 allows re-applying the rule when headers show "different animals". A name-mapping failure is not that case; §6 treats it as a loader fix.

**Fix.**
1. In Step 1, log per accession: columns in the table, columns matched to metadata, and the unmatched names.
2. In `--analyse`, stop if any cohort has `matches_registration: false`, unless a flag such as `--accept-header-blocks` is given. Record the flag in the output.
3. Add to §3.3: "Unmatched column names are a loader error (§6) and are fixed before the rule is re-applied. The rule is re-applied only when the matched animals differ from the metadata."
4. In `--analyse`, check each count file's sha256 against the eligibility log (§6 "Data version").

### M5. Text corrections that change what a reader concludes

1. **§7, H2 sentence.** "Above the nominal 5%, because c is set by a block-level simulation" is the wrong explanation. See answer 1. Replace with the wording given there.
2. **§7, MDE.** The "ΔICC" column in the OC table is the unweighted mean over cohorts (`ocsim.py:61`), not the pooled statistic. Use `C.pooled_delta`, or relabel the column. State the MDE in true-share terms as well: 80% power needs a flight share of about 0.6 with none in controls.
3. **§2 / title framing.** Add the sentences in answer 2.
4. **§1.** Disclose that the eye-plus-retina merge, fixed after reading metadata, is what makes RR-3 eligible. `ELIGIBILITY_METADATA.md` says so; the registration does not.
5. **§5.3 dependence label.** Replace the second trigger (see answer 3). As written it fires in about 63% of runs when coupling is real and the same in all four cohorts.

---

## Should-fix

- **S1. Critical value in sub-pools.** `confirm.py:625` and `630` use the four-cohort c for the leave-one-out pools. Compute c per sub-pool in Step 1 and store it in the eligibility log.
- **S2. Independent-mission pool.** §5.3 lists it as a sensitivity pool. The code logs only one point estimate (`confirm.py:621-623`). Log the flight and Δ estimates and both permutation p-values.
- **S3. Small-sample offset.** The pooled statistic is not centred on the true ICC. At the registered designs my block-level simulation (20,000 draws) gives a mean of 0.034 at a true ICC of 0, and 0.227 at 0.20. Say this in §2 next to "lower bound", and in the "below 0.20 is small" rule.
- **S4. OC precision.** With 400 replicates, 5.8% has a 95% interval of about 3.7–8.1%. Say so beside "below the 7% limit", or run 1,000 replicates for the two equal-coupling rows.
- **S5. Loader fix invalidates the log.** A permitted loader fix (§6) changes the `confirm.py` hash, so `--analyse` then demands a new Step 1 log. Say in §6 that Step 1 is rerun and both logs are kept.
- **S6. miRNA key check is probably broken.** `mirna_osdr_check` (`confirm.py:401-413`) looks up GEO GSM ids in a table keyed by OSDR sample names. Unless the two coincide, every sample is "missing" and the stratum is dropped. It also swallows fetch errors (`except Exception: continue`), so a network failure drops the stratum. Test it on metadata before filing, and fail loudly on fetch errors.
- **S7. §9 wording.** The guard is `--doi`, not `--confirmatory`.
- **S8. `--K 200`** is tagged as a sensitivity run. Treat it as the default.
- **S9. Front matter.** The `confirm.py` hash placeholder and the function-level diff are still open (v1 should-fix 11). The proposal update is still open (v1 should-fix 12).

---

## Answers to the four questions

### 1. H2 at 8.7%: keep c, register it as a number, and correct the explanation

**Do not recalibrate to the gene-level simulation.**

- H2's registered claim is about the observed-score ICC ("observed-score ICC below 0.20"). For that claim the block-level calibration is the right one, and it holds its level: P(statistic < 0.0258) = 0.051 at a block-score ICC of 0.20 (20,000 draws).
- The 8.7% arises because scoring attenuates a true share of 0.20 to an observed-score ICC of about 0.16. The gene-level mean pooled ICC in scenario (c) is 0.191. The block-level mean is 0.191 at ICC 0.16, where P(statistic < c) = 0.088. The two agree.
- So H2 does not over-fire for the claim it makes. It would over-fire only if read as a bound on the true share, which §2 already rules out.
- Recalibrating to the gene-level simulation would tie c to arbitrary settings (effect SD 0.8, noise SD 0.5, 300 of 2,000 genes). The real attenuation is unknown, so the result would look more exact than it is.

**What to change.**
- Register c as a fixed number for the pinned design, with the rule kept for the case where the header check changes the design. If M1 or the weights change, recompute it once and state the new value.
- Replace the §7 sentence with:
  > H2 is declared 8.7% of the time when the true flight share is 0.20. Scoring attenuates that share to an observed-score ICC of about 0.16, and H2 bounds the observed-score ICC, for which the error rate is 5%. H2 says nothing about a true share below 0.20.

**Legitimacy.** Changing c now would be legitimate if disclosed: no confirmatory statistic exists, and the OC results are synthetic. It is simply not needed.

### 2. MDE of about 0.4: keep the hypotheses, change the framing

- The decision rules are valid and their error rates hold. No hypothesis needs to change, apart from M2.
- The design answers one question with fair power: is there cross-organ coupling in flight animals? The gate passes about 68–75% of the time at a share of 0.3 and about 85% at 0.4.
- It does not answer the title question. H1a reaches 80% power only at a flight share of about 0.6 with none in controls. At 0.3 against none, power is 0.32.

**Add to §2:**
> Only H1a supports the statement that spaceflight induces a body-wide state. The test of flight specificity has 80% power only for a flight share near 0.6 with no coupling in controls. Failure to reach H1a is therefore not evidence against flight specificity, and outcomes other than H1a are not described as a body-wide spaceflight state in the title, abstract or conclusions.

- Make the pooled ΔICC estimate, its interval and the n × k design table the headline deliverable. §7 nearly says this; say it in §2.
- Optional and larger: the complete-animal rule discards animals (RR-10 kidney has 10 per group, 5 are used). A pairwise estimator would use them. That is a redesign and I do not ask for it.

### 3. MHU-3 Nrf2KO weight: do not equal-weight, do not cap; consider weights at a planning value

My gene-level simulation (150 replicates, 300 permutations; standard error about 0.04):

| Scenario (flight / control share) | Gate, registered weights | Gate, equal weights | Gate, weights at ICC 0.3 | H1a registered / equal / at 0.3 |
|---|---|---|---|---|
| 0.4 / none | 0.853 | 0.700 | 0.853 | 0.460 / 0.367 / 0.460 |
| 0.3 / none | 0.693 | 0.493 | 0.673 | 0.320 / 0.213 / 0.347 |
| 0.3 / 0.3 | 0.747 | 0.547 | 0.747 | 0.080 / 0.080 / 0.073 |

- **Equal weights** cost 15–20 points of gate power. Keep them as a named sensitivity pool only.
- **A cap** is an arbitrary number chosen after seeing the weights. Avoid it.
- **Weights at a planning value.** The registered weights are the inverse variance at a true ICC of 0. They overstate what a seven-block cohort contributes once coupling exists. The inverse large-sample variance at ICC 0.3 is 1/v with v = 2(1 − ρ)²(1 + (k − 1)ρ)² / (k(k − 1)(m − 1)). That gives MHU-3 Nrf2KO about 43% (flight) and 47% (Δ), and RR-1 plus RR-3 about 42% and 36%. Power is the same within simulation error.

**Recommendation.** Switch the primary weights to the ICC 0.3 version, since the OC table must be rerun for M1 anyway. Disclose in §1 that the weights were changed before any confirmatory data, and why. Keeping the registered weights is also defensible, because the test is valid under any fixed weights. In that case add the equal-weight pool and state plainly that the pooled estimate is mostly a statement about Nrf2-knockout mice on MHU-3.

**Dependence label.** The second trigger ("removing MHU-3 Nrf2KO changes the outcome") fires in 61–65% of all runs, and in 66–70% of runs with an H1 outcome, when coupling is real and equal in every cohort. It reflects lost power, not dependence. Replace it with: "the pooled estimate of the deciding statistic without MHU-3 Nrf2KO is at or below zero". That fires in 3–9% of such runs. The first trigger (independent pool at or below zero) fires in 9–13%; keep it and quote that rate.

**Knockout.** Add one sentence to §1: Nrf2 regulates the oxidative-stress response, so the knockout may respond differently, and the leave-one-out result without it is reported beside the primary result.

### 4. Floor: keep 4

- The permutation tests are valid at n = 4, and the weights already shrink RR-3 to 6–8%.
- RR-3 is one of only two missions independent of the pilot. Dropping it leaves RR-1 alone.
- The choice was made from metadata only and is disclosed. Leave-one-cohort-out already gives the floor-5 result; label that line "equivalent to floor 5".
- The cost is that RR-3 contributes almost nothing to ΔICC (m = 4, k = 3) and all its adjustments are N/E. That is acceptable.
- The floor matters less than M1: RR-3 is the cohort the NaN bug hits.

---

## v1 must-fixes: status

| v1 item | Status |
|---|---|
| M1 pooling | Text done. Code has the NaN bug (M1 above). |
| M2 blocks pinned | Done. Floor kept at 4 with a stated reason; accepted. |
| M3 decision table | Done. H1b / H1c split needs M2 above. |
| M4 disclosures | Done. Add the merge-rule and knockout sentences. |
| M5 dispersion statistic | Dropped, with reasons. Fine. |
| M6 deviations and stopping | Done. Add S5. |

## Checked and found correct

- Decision order in `decide` matches §2, and ΔICC is tested only after the gate.
- `overlap_rule` and its tie-breaks match §3.3. The RR-3 self-test reproduces 5 / 4 and ineligibility at floor 5.
- `design_weights`, `h2_critical` (10,000 draws, seeded) and c = 0.0258 match §5.3 and §7.
- Exact equal-n subsets: at most 6 per cohort, as stated.
- `fewer_cohort_rule` matches §6.
- Step 1 reads headers only (`nrows=0`); the checksum reads bytes but parses no values.
- The guard in `cohort_inputs` (`confirm.py:520-521`) stops on any difference in animals or blocks from the log.
- The merge-aware `block_matrix` is the v6 code with a map; the self-test covers it.
- The label-permutation test holds its level under equal coupling in the complete-animal case (4.8–5.8%; my rerun 8.0% at 150 replicates, within error) and under a generic factor (4.5–7.5%).
