# Fable review: OSF_REGISTRATION_v1.md (2026-12-14)

**VERDICT: FIX-FIRST.**

The structure is right and matches what was agreed in `FABLE_REVIEW_path_v6.md` (K = 200, one normalisation, H1–H3, two pools with one primary, one-way `adj_genpc1`, narrow dispersion statistic, "state" wording). It is not fileable yet because the primary inference is not specified tightly enough to survive a methods reviewer, and three rules can change the cohort set or the outcome after unblinding. All fixes are text, metadata or synthetic work; none needs confirmatory data. Estimated effort: 3–5 working days.

**What I did.** Read the registration, `coupling_v6.py` (hash verified: matches `a54e6ffa…`), both STEP2 files, the path review and the cohort screen, and scanned `PROPOSAL_DRAFT_v3.md` for consistency. Nothing under `pilot/data` or `pilot/results` was opened. Nothing was run, downloaded or edited. No web lookups. The variance figures below are my own arithmetic from the large-sample ICC variance formula at ρ = 0, using the n and k in the cohort screen; they are indicative, not simulated.

---

## Must-fix (ranked)

### M1. §5.3 – replace Wald pooling on per-cohort bootstrap SEs

**Problem.**
- At n = 5 a bootstrap has 126 distinct resamples per group, duplicated animals distort the ICC, and the SE is understated. A Wald interval built on four such SEs is anti-conservative.
- The SE of an ICC depends on its value, so inverse-variance weights are correlated with the estimates. That biases the pooled value.
- The weights are data-dependent, which is a degree of freedom.
- The bootstrap SE for the flight ICC and the pooling code do not exist yet (§9). The primary inferential procedure is unwritten and untested.
- Fixed-effect is defensible with four cohorts, but only if the estimand is stated as conditional on these cohorts. HKSJ with four cohorts (t on 3 df) and with two (t on 1 df) is uninformative; keep it as sensitivity only.

**Replacement wording for §5.3.**
> **Estimand.** A fixed weighted average over the eligible primary-pool cohorts. Inference is conditional on these cohorts and does not generalise to missions.
> **Weights.** w_c = (m_c − 1) · k_c · (k_c − 1), where k_c is the number of blocks and m_c the complete-animal n (smaller group for ΔICC, flight group for flight ICC). Weights are fixed by the eligibility step, before any statistic is computed.
> **Pooled flight ICC > 0 (gate for H1a and H1b).** Stratified permutation test of the weighted mean ICC: scores are permuted within block within cohort, 10,000 permutations, one-sided p < 0.05.
> **Pooled ΔICC > 0 (H1a).** Stratified group-label permutation test of the weighted mean ΔICC: within each cohort, flight and control rows of the standardised block matrices are reassigned at random, columns are re-standardised within the permuted groups, and ΔICC is recomputed at equal n. 10,000 permutations, one-sided p < 0.05.
> **H2 bound.** H2 holds if the weighted mean flight ICC falls below the critical value c, the 5th percentile of the same statistic simulated under a true ICC of 0.20 with the realised (m_c, k_c). c is produced by the frozen script and is recorded with the eligibility log before any statistic is computed.
> **Intervals.** Stratified bootstrap 90% intervals (animals resampled within cohort and group) are reported for description and labelled approximate. They enter no decision rule.
> **Seed.** 20261213, one run, cohorts in the order of §3.1. The outcome is the one from that run.

**Pre-filing check to add to §9.** Simulate the full §2 rule on synthetic cohorts with the planned (n, k) and state the realised error rates in the registered text for:
- no coupling in either group;
- equal coupling in both groups (ICC 0.3 and 0.6). **This case does not exist in the v6 self-test** (the synthetic control group has no shared factor), so the false-positive rate of H1a is currently unknown;
- true ICC 0.20 (H2 error rate).

If H1a fires in more than about 7% of equal-coupling runs, the label-permutation test is not valid for this scoring and the registration must say what replaces it.

### M2. §3.1 / §3.3 – blocks are not pinned, and the 80% rule can delete RR-3

**Problem.**
- §3.1 says "Blocks (pre-specified)" but lists tissues "offered to the block rule". The rule in §3.3 and in `choose_blocks` counts flight animals per tissue, not overlap. The screen's block sets were chosen a different way (maximising complete animals).
- RR-3: the screen gives 5/5 complete on four blocks but 3/2 on five or more. If heart or brain passes the 80% rule, complete n falls below 4 and the cohort is excluded. That halves the independent-mission pool.
- RR-1: the screen gives two candidate sets (k = 5 without liver, k = 4 with liver). The registration lists a third (six blocks).
- RR-10: "plus bulk RNA-seq studies of the same animals" is not an accession list. The screen lists OSD-462, 563, 564, 612, 667, 899, 900.
- RR-1 liver: the registration says OSD-48, the screen's processed-file check says OSD-47. RR-1 also carried more than one animal cohort; the text must name which one.
- Eye and retina are separate blocks in RR-1 and RR-3, while §3.2 demotes MHU-8 because two blocks come from one eye. A reviewer will see the inconsistency.
- `MUSCLES` in the code holds RR-23 tissue codes. RR-1 muscle names need mapping, and `block_matrix` reads that constant, so this touches frozen behaviour.

**Fix.** All of this is decidable from metadata now. Run the rule on metadata, then replace the §3.1 "Blocks" column with the final list and complete n per cohort, and replace the first bullets of §3.3 with:
> - Block rule: a tissue is offered if processed RSEM counts exist; it is kept if its flight-group n is at least 80% of the best tissue's flight n.
> - Tissues from one organ are merged into one block before the rule is applied, by averaging standardised scores: all skeletal muscles into MUSCLE, eye and retina into EYE.
> - If the kept set leaves fewer than 5 complete animals in flight or primary control, the tissue whose removal adds the most complete animals is dropped (ties: alphabetical), and this repeats until both groups reach 5 or fewer than 3 blocks remain.
> - The block list and complete n in §3.1 result from applying these rules to public metadata on [date]. If the count-table column headers give a different list, the rules are re-applied to the headers, the new list is committed with a timestamp, and only then is any statistic computed.
> - Accessions, genotype filter (RR-10 wild type; MHU-3 Nrf2KO) and the RR-1 animal cohort are exactly as listed in §3.1. No accession is added later.

Also raise the floor in §3.3 from "≥ 4 complete animals" to **≥ 5**, to match the feasibility gate in the path review. Every screened cohort has 5.

### M3. §2 – decision table: H1a without flight coupling, a low bar for H1b, and an invalid reading of H2

**Problem.**
- **H1a does not require flight ICC > 0.** ΔICC can clear zero because the control ICC is negative (ICC(1) can be as low as −1/(k − 1)). "Body-wide, flight-specific" could then be declared with no flight coupling.
- **H1b and H2 overlap** (an interval of [0.02, 0.18] meets both). Precedence resolves it, but the result would be called "body-wide" with under a fifth shared.
- **H1b is close to guaranteed, and §7 says otherwise.** Three of four pilots had permutation p < 0.05, and controls showed a generic body-wide factor. Any shared animal factor gives ICC > 0. The modal outcome is H1b, not H3. As worded, H1b does not involve the flight axis at all.
- **H2's reading contradicts §2's own first paragraph.** The ICC is a lower bound on the shared share, because score noise attenuates it. An upper bound on the ICC is therefore not an upper bound on the share.
- **H2 is reachable only if the true flight ICC is about zero.** By my arithmetic the pooled flight-ICC SE is about 0.07 at best and nearer 0.08–0.10 in practice, so the pooled estimate must fall below roughly 0.04–0.09. Power is perhaps 65–90% at a true ICC of 0 and low at 0.10. The pilots suggest the true value is not zero. The design is asymmetric and should say so.

**Replacement table.**

| Outcome | Rule (primary pool, §5.3 tests) | Reading |
|---|---|---|
| **H1a** | pooled flight ICC > 0 (p < 0.05) **and** pooled ΔICC > 0 (p < 0.05), tested in that order | Flight animals share a cross-organ response beyond what ground animals share |
| **H1b** | pooled flight ICC > 0 (p < 0.05), pooled flight ICC above the 95th percentile of the pooled random-gene null, and H1a not met | The flight axis co-varies across organs within animal, but not separably from coupling also present in controls |
| **H1c** | pooled flight ICC > 0 (p < 0.05) only | Animals share a cross-organ factor that is not specific to the flight axis |
| **H2** | pooled flight ICC below the critical value c (§5.3), and pooled flight ICC > 0 not shown | No coupling detected at the resolution of these scores; observed-score ICC below 0.20 |
| **H3** | none of the above | Interval and required n × k (§7) |

> Outcomes are mutually exclusive and checked in the order shown. The two tests in H1a are a fixed sequence, so the family-wise error rate is 5%. H2 limits the observed-score ICC, not the true shared share, which score noise attenuates.

The pooled random-gene null uses the same weights on the per-cohort random-set ICCs that §5.1 already produces. If you prefer not to add H1c, at least keep the "flight ICC > 0" requirement in H1a and fix the H2 reading.

**§7 replacement for the "H3 is the most likely outcome" sentence.**
> Given the pilots, the most likely outcomes are H1b or H1c. H1a needs a ΔICC of about 0.31–0.37 or more. H2 needs a true flight ICC near zero and is unlikely if the pilots are representative. The design is therefore better at detecting coupling than at excluding it.

### M4. §1 / §3.3 – disclosure is incomplete on four points

Add to §1:
> - MHU-3 Nrf2KO sits in the same count file (OSD-457) as the wild-type pilot. That file has been downloaded and parsed. The knockout columns were removed by the genotype filter before any normalisation, score or QC statistic was computed.
> - The design choices fixed here (K = 200, the gene exclusions, the block rule, RSEM normalisation) were made with the pilot results known. The only pilot PASS was MHU-3 wild type, at K = 200 and 500 but not at K = 100.
> - RR-10 shares a launch with RR-23. [State the result of a metadata check: no animal, ground-control or vivarium group is shared between the two.] No RR-10 file has been downloaded.
> - Under the §5.3 weights, MHU-3 Nrf2KO and RR-10 carry about [x]% of the primary pool. [By my arithmetic roughly 70%, with MHU-3 Nrf2KO alone near 45%; compute it from the frozen blocks.]

Add to §5.3, because the two non-independent cohorts dominate the pool:
> If the independent-mission pool (RR-1 + RR-3) has a point estimate at or below zero for the statistic that decided the outcome, or if removing MHU-3 Nrf2KO changes the outcome, the outcome is reported as "dependent on cohorts that share a mission with the pilot" in the abstract and conclusions.

This costs no power and removes the strongest hostile reading: that the result rests on a second arm of the one mission that passed in the pilot.

### M5. §5.4(1) – the dispersion statistic is degenerate as written, and biased if "fixed" naively

- Block scores are z-scored within group (§4.5). The variance of an animal's mean block score is then a fixed function of the ICC. It carries no new information.
- The path review asked for control-SD units. On unstandardised scores there is a built-in bias: `flight_scores` centres a held-out control on the mean of the *other* controls, which scales control deviations by n/(n − 1). That is a variance inflation of 1.44 at n = 6 and 1.56 at n = 5 for controls only.

**Replacement.**
> 1. **Dispersion of the shared component.** Per tissue, raw leave-one-out scores are divided by the control-group SD after multiplying control scores by (n_c − 1)/n_c. The statistic is the log ratio, flight over control, of the between-animal variance of the mean across blocks. It is reported with a bootstrap interval per cohort and a weighted mean (§5.3 weights). Before filing, a synthetic null with equal variance in both groups must give a mean log ratio within ±0.1 of zero; otherwise this analysis is removed.

### M6. §6 – deviations, stopping and fewer-cohort rules are too thin

**Replacement for §6.**
> - **Missing data:** the complete-animal rule only; no imputation. Covariates missing for part of a tissue make that variant N/E.
> - **No interim looks.** All eligible cohorts are run once, in one batch, with the registered command line and seed. No cohort is added afterwards; cohorts released later are exploratory.
> - **Staged unblinding.** Step 1 reads sample names and counts only and commits the eligibility log (blocks, complete n, weights, critical value c). Step 2 computes statistics.
> - **Fewer cohorts.** With three eligible primary cohorts the rules apply unchanged. With two or fewer, or with neither RR-1 nor RR-3 eligible, no §2 outcome is declared and the result is reported as H3 with per-cohort estimates.
> - **Permitted fixes after unblinding:** sample-name mapping and file-format errors in loaders only. Each is listed with the lines changed. Any change to a function used in §4–§5 is a deviation: both the frozen-hash result and the corrected result are reported, and the frozen-hash result decides the outcome unless it is numerically invalid (crash or NaN).
> - **Data version:** file names, download dates and checksums are recorded. If OSDR reprocesses a study, the version first downloaded is used.
> - Any analysis not listed here is labelled exploratory.

---

## Should-fix

1. **§4 header, command line.** The code defaults to VST where it exists; RSEM needs `--rsem`. State the exact command: `--confirmatory --rsem --K 200 --seed 20261213`.
2. **§4.1, samples entering normalisation.** Size factors and the 40% filter use every mapped sample in a tissue. State that only flight plus the listed controls enter, and that the RR-1 carcass filter and genotype filters apply before normalisation.
3. **§4.1, miRNA.** Median-of-ratios uses only features that are non-zero in every sample. With sparse miRNA counts that set may be very small. Add: "if fewer than 50 features are non-zero in all samples of a tissue, that tissue is not offered." Also state that the IEG/clock exclusions and those adjustments are N/A for miRNA.
4. **§5.2, `adj_genpc1` at n ≈ 5–6.** The quoted n = 6 figures (16/20 genuine vs 9/20 artefact) mean survival is weak evidence at the confirmatory n. Say so: "at n = 5–6 survival is reported but given little weight". Also, the `--power` loop counts survival on permutation p alone, while the registered criterion adds the random-null condition; note the mismatch or rerun.
5. **§5.2, variants.** The code also runs `adj_all`; list it or state it is not reported. Note that at n = 5 the two-covariate variants are always N/E (the code needs n − covariates ≥ 4), and at n = 4 every variant is.
6. **§5.1.** State that the pooled flight ICC uses each cohort's full complete flight n, and ΔICC the equal-n values.
7. **§3.2, GSE294046 key.** Define "disagree": "every GEO sample in the kept tissues must map to exactly one OSDR source name and each source name to one key; a single exception drops the stratum."
8. **§5.4.** Add: "If the primary outcome is H2 or H3, no secondary or sensitivity result is described as support for H1 in the title, abstract or conclusions." Rename the per-stratum PASS/WEAK/FAIL for miRNA as descriptive there too.
9. **§7.** The simulated SD (0.15–0.23) was at n = 6–9 and 5–10 blocks. The cohorts are n = 5–6 and RR-3 has about 4 blocks. Say the MDE is an extrapolation, or rerun the simulation at the frozen (n, k) as part of the M1 check and quote that.
10. **§9, "confirm `--confirmatory` still runs nothing until filed".** It is a flag, not a lock; it runs MHU-3 Nrf2KO today if passed. Reword, or add a guard that requires the registration DOI as an argument.
11. **Front matter.** The frozen hash will change when loaders and pooling are added. Say: "analysis functions are byte-identical to hash a54e…; the filed hash is […]", and include the function-level diff in the OSF files.
12. **Proposal consistency.** `PROPOSAL_DRAFT_v3.md` still says random-effects pooling, six cohorts and an MDE of 0.2–0.25. Draft v4 must match the registration.

---

## Fine as is; do not touch

- §1 split between exploratory pilots and confirmatory cohorts, and the statement that pilots enter no confirmatory test.
- K = 200 primary with 100/500 as sensitivity; K = 50 for miRNA fixed before any look.
- One normalisation rule (RSEM, per-tissue median-of-ratios, log2) for every cohort.
- §4.2–§4.5: these match `flight_scores`, `_prep`, `block_matrix` and the gene lists in the code.
- §5.1 counts (5,000 permutations, 500 subsets, 2,000 bootstraps, 200 random sets) and the PASS/WEAK/FAIL definitions match `evaluate`. Keeping verdicts descriptive is right.
- §5.2 calibration and `material_confound` match `calib_pct` and `run_cohort`. The one-way reading of `adj_genpc1` and the N/E and N/A handling match the reading rules and the code.
- Primary control = GC (HGC for miRNA); other controls secondary.
- miRNA and MHU-8 kept out of the primary pool; MHU-8 in no decision rule.
- "Sensitivity pools cannot change the §2 outcome."
- "State", not "trait", with the stated reason.
- The outcome-independent deliverable in §7, with intervals propagated.
- §8 data handling.

---

## Feasibility of §9

Feasible before 11 January, with these additions to the list:
- metadata run of the block rule and the frozen §3.1 table (M2): half a day;
- pooling script with fixed weights, two permutation tests and the H2 critical value (M1): one day;
- synthetic error-rate runs, including the new equal-coupling case and the dispersion null (M1, M5): one day, mostly compute;
- text changes (M3, M4, M6): half a day.

The one real risk is loaders tested only on metadata and synthetic data: sample names in count tables often differ from metadata. The staged-unblinding and permitted-fixes wording in M6 covers that without a data look. Nothing here commits you to work that cannot be delivered by 23 February, provided the confirmatory run stays a single batch.
