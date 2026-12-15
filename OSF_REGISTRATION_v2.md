# OSF preregistration (draft v2, 2026-12-14; not yet filed)

Changes from v1 follow `FABLE_REVIEW_osf_v1.md` (M1–M6 and should-fixes) and the metadata eligibility run in
`pilot/eligibility_meta/ELIGIBILITY_METADATA.md`.

**Title.** Is the spaceflight transcriptional response a body-wide animal state or organ-autonomous? A
pre-registered test of same-animal cross-organ coupling in NASA OSDR rodent cohorts.

**Authors.** [[investigator name / affiliation]]

**Code.**
- `pilot/coupling_v6.py` is unchanged: sha256 `a54e6ffa8b6ce56b6d830679214f17806e3276bd7fa2139339814caca06f3164`,
  checked at start-up.
- `pilot/confirm.py` (sha256 [[…]] at filing) imports it. It replaces two v6 functions at run time, per cohort:
  - `block_matrix` gains the organ-merge map of §3.3. Its self-test shows it is identical to v6 under the v6 MUSCLES
    map.
  - `choose_blocks` returns the block list fixed in the eligibility log.
- `confirm.py` adds the loaders, the §3.3 rule, the §5.3 tests and the guards. `pilot/ocsim.py` produces §7.
- **Command lines:**
  - `confirm.py --eligibility --doi <DOI>` (Step 1, headers only);
  - `confirm.py --analyse --doi <DOI>` (Step 2; RSEM, K = 200, seed 20261213 are fixed in the code);
  - sensitivity runs add `--K 100`, `--K 500` or `--vst`.

---

## 1. Data status at registration (honest disclosure)

**Exploratory pilot, already analysed.** These cohorts inform the design and are **not** part of any confirmatory
test:
- RR-23 (OSD-463/464/506/512/513/515/525/576/665/666/770);
- RR-6 on-orbit and RR-6 live return (OSD-243–248);
- MHU-3 wild type (OSD-457).

**Confirmatory, not analysed:** RR-1, RR-3, RR-10 wild type, MHU-3 Nrf2-knockout, RRRM-1 miRNA (GSE294046) and
MHU-8.
- For these cohorts only public **metadata** has been read: sample names, group labels, tissue lists, strain, sex,
  genotype, dissection condition, animal IDs, and which processed files exist.
- No expression value, score or statistic from them has been computed or viewed.
- No count file for RR-1, RR-3, RR-10 or MHU-8 has been downloaded. The GSE294046 count file has not been downloaded.

**MHU-3 Nrf2KO shares a file with the pilot.** It sits in the same count file (OSD-457) as the wild-type pilot. That
file has been downloaded and parsed. The knockout columns were removed by the genotype filter before any
normalisation, score or QC statistic was computed.

**Design choices were made with the pilot results known.** This covers K = 200, the gene exclusions, RSEM
normalisation and the adjustment rules. The only pilot PASS was MHU-3 wild type, at K = 200 and 500 but not at
K = 100.

**The block rule and eligibility floor (§3.3) were fixed after reading confirmatory metadata.** The v1 rule (a
tissue kept if its flight n ≥ 80% of the best tissue's) would have left three of the four cohorts with fewer than
3 blocks. It was replaced with an overlap rule. This used metadata only.

**RR-10 shared the RR-23 launch.** Metadata shows no shared animal (source names `RR-10_*` vs `RR-23_*`). Whether
ground-control housing or processing batches were shared is not recorded. No RR-10 file has been downloaded.

**Weights.** Under the §5.3 weights, MHU-3 Nrf2KO carries about 66% (flight ICC) and 70% (ΔICC) of the primary pool.
RR-1 and RR-3 together carry about 22–27% (`ELIGIBILITY_METADATA.md`).

**Pilot runs** are complete at K = 100, 200 and 500, plus an RR-23 RSEM-vs-VST check
(`pilot/STEP2_READING_RULES.md`, written before those runs; `pilot/STEP2_OUTCOME.md`).

## 2. Hypotheses and decision regions

The quantity of interest is the share of between-animal variance in flight-response scores that is common across
organs. It is estimated by ICC(1) across organ blocks.
- The observed-score ICC is a **lower bound** on that share, because organ-specific score noise attenuates it.
- Specificity to flight is ΔICC = ICC(flight) − ICC(primary ground control), compared at equal n.

All tests are one-sided at α = 0.05 and use the §5.3 procedures on the **primary pool**.

| Outcome | Rule (primary pool, §5.3 tests) | Reading |
|---|---|---|
| **H1a** | pooled flight ICC > 0 (p < 0.05) **and** pooled ΔICC > 0 (p < 0.05), tested in that order | Flight animals share a cross-organ response beyond what ground animals share |
| **H1b** | pooled flight ICC > 0 (p < 0.05), pooled flight ICC above the 95th percentile of the pooled random-gene null, H1a not met | The flight axis co-varies across organs within animal, but this is not separable from coupling also present in controls |
| **H1c** | pooled flight ICC > 0 (p < 0.05), H1a and H1b not met | Animals share a cross-organ factor that is not specific to the flight axis |
| **H2** | pooled flight ICC > 0 not shown, and pooled flight ICC below the critical value c (§5.3) | No coupling detected at the resolution of these scores; observed-score ICC below 0.20 |
| **H3** | none of the above | Reported as an estimate with interval, and the n × k needed to resolve it (§7) |

- Outcomes are mutually exclusive and are checked in the order shown.
- The two tests in H1a are a fixed sequence, so the family-wise error rate is 5%.
- H2 limits the observed-score ICC, not the true shared share.
- **The design is asymmetric.** H2 is reachable only if the true flight ICC is near zero, that is, when the pooled
  estimate falls below c ≈ 0.026 (§7).
- If H1a holds while the pooled flight ICC is below 0.20, it is reported as "flight-specific but small".

Words used: "body-wide state", not "trait". One terminal sample per animal cannot separate a stable predisposition
from a shared state at euthanasia.

## 3. Cohorts, roles and eligibility

### 3.1 Primary pool (bulk mRNA)

The block lists and complete-animal n below result from applying §3.3 to public metadata on 2026-12-14. Metadata
checksums are in `pilot/eligibility_meta/metadata_sha256.txt`.

| Cohort | Accessions and filters | Flight vs primary control | Other controls | Blocks (k) | Complete FLT / GC |
|---|---|---|---|---|---|
| RR-1 (SpaceX-4, NASA validation cohort `RR1_*`; not the CASIS cohort OSD-47) | OSD-98, 99, 100, 101, 102, 103, 104, 105, 397, 419; liver OSD-48, carcass samples only | FLT vs GC | – | ADRENAL (98); EYE (100 + 397); KIDNEY (102); MUSCLE (99, 101, 103, 104, 105, 419). k = 4 | 6 / 5 |
| RR-3 (SpaceX-8) | OSD-137, 161, 162, 163, 194, 270, 352 | FLT vs GC | BSL | EYE (162 + 194); KIDNEY (163); LIVER (137). k = 3 | 5 / 4 |
| RR-10 WT (SpaceX-21) | OSD-462, 563, 564, 612, 667, 899, 900; genotype = Wild Type | FLT vs GC | VIV, BSL | BRAIN (563 + 564 + 612); KIDNEY (462); LUNG (900). k = 3 | 5 / 5 |
| MHU-3 Nrf2KO | OSD-457; genotype = Nrf2KO | FLT vs GC | – | brown adipose, cerebrum, liver, spleen, temporal bone, thymus, white adipose. k = 7 | 6 / 6 |

Spatial and single-cell assays are excluded. No accession is added later.

### 3.2 Secondary strata (reported separately; never pooled with §3.1)

**RRRM-1 miRNA** (GSE294046, female BALB/cAnNTac).
- The animal key is (experiment group, age, mouse id).
- Four flight strata: FL-TERM and FL-LAR, each at 3 and 8 months.
- The primary control is the habitat-matched ground control (HGC) from the same TERM/LAR arm and age. The vivarium
  ground control (VGC) is secondary.
- Before analysis, every GEO sample in the kept tissues must map to exactly one OSDR source name in OSD-904–916, and
  each source name to exactly one key. A single exception drops the stratum.
- The §3.3 block rule applies within each stratum.

**MHU-8** (OSD-758, 759, 1003).
- Flight microgravity (µG) vs ground. The in-flight 1G centrifuge and 0.33G arms are descriptive contrasts.
- After the eye merge (§3.3), retina and optic nerve form one EYE block, which leaves 2 blocks. MHU-8 is therefore
  descriptive only and enters no decision rule.

### 3.3 Eligibility and exclusion (applied before any statistic is computed)

**Units.**
- An animal is one source name.
- Pooled samples ("Pool of …", "Empty Pool") are excluded.
- Technical replicates are averaged.
- Only flight and the listed control groups enter normalisation. Genotype and the RR-1 carcass filter are applied
  first.

**Organ merge.** Tissues from one organ form one block:
- all skeletal muscles → MUSCLE;
- eye and retina → EYE;
- brain regions → BRAIN.

Within a block, the per-tissue standardised scores are averaged. An animal is in the block if it is in at least one
member tissue, the same as the existing MUSCLE handling in `block_matrix`.

**Block rule.** Blocks are offered only if processed RSEM counts exist. The kept set is the largest set of k ≥ 3
blocks in which at least **4 animals in flight and 4 in the primary control** are present in every block. Ties go to
the larger minimum complete n, then the larger total, then alphabetical order.

**Floor.**
- A cohort with no such set is excluded, and the exclusion is reported.
- The floor is 4, not 5. At 5, RR-3 is ineligible (best 5 / 4), and the independent-mission pool would be RR-1 alone.

**Header check.** If the count-table column headers give different animals than the metadata, the rule is re-applied
to the headers. The new list is committed with a timestamp before any statistic is computed.

**Independence.**
- RR-1 and RR-3 come from missions independent of every pilot cohort.
- RR-10 shared the RR-23 launch (no shared animals).
- MHU-3 Nrf2KO shared the MHU-3 WT mission, habitat and processing.

## 4. Measurement (identical to `coupling_v6.py` unless stated)

1. **Normalisation:** RSEM raw counts → per-tissue median-of-ratios size factors → log2(x + 1), for every cohort
   (`--rsem`). VST is a sensitivity analysis where it exists.
   - **miRNA:** if fewer than 50 features are non-zero in every sample of a tissue, that tissue is not offered.
2. **Gene filter:** drop genes in the bottom 40% of mean expression and genes with zero variance.
3. **Excluded genes:** 16 immediate-early genes and 8 core clock genes (Ensembl IDs listed in the code) are removed
   before the axis is built. For miRNA these exclusions, and the IEG and clock adjustments, are N/A.
4. **Per-animal flight score**, leave-one-animal-out:
   - for each held-out animal, Welch t (flight vs primary control) is computed from the other animals;
   - the top **K = 200** genes by |t| are taken (**K = 50** for the miRNA stratum);
   - the held-out animal's expression is centred on the control mean and divided by the pooled SD;
   - the score is the mean over those genes of sign(t) × standardised expression, so every gene has weight ±1.
5. **Block matrix:** scores are z-scored within group on the complete animals. Blocks are merged as in §3.3, and
   columns are re-standardised.

## 5. Analysis

### 5.1 Per-cohort statistics (descriptive)

- **Flight ICC(1)** across blocks, on the full complete flight n, with a permutation p-value from 5,000 within-block
  permutations.
- **ΔICC vs the primary control:** both ICCs at equal n (mean over 500 subsets of the larger group), with a 90%
  bootstrap interval (2,000 draws).
- **Random-gene null:** 200 random sets of K genes, sampled after the gene exclusions and given random signs.
- **Per-cohort verdict:**
  - PASS = permutation p < 0.05, flight > random-null 95th percentile, flight > every control, and ΔICC lower bound
    > 0 against every control.
  - WEAK = permutation p < 0.05 but not all of the PASS conditions.
  - FAIL otherwise.
  - Verdicts are descriptive. **Only the §5.3 tests enter §2.**

### 5.2 Adjustments (each read one way only)

**Variants:**
- body weight;
- RIN;
- library batch (a level is used only if ≥ 2 animals sit on each side);
- IEG score;
- clock score;
- IEG + clock;
- QC PC1;
- QC PC1 + PC2;
- all covariates (`adj_all`);
- the generic factor from non-axis genes (`adj_genpc1`).

Each is regressed out within group per tissue.
- At n = 5 the two-covariate variants are N/E, because the code requires n − covariates ≥ 4.
- At n = 4 every variant is N/E.

**Calibration:** the real covariate is permuted across complete flight animals, with the same permutation in every
tissue (200 draws).

**material_confound** = calibration percentile < 0.05 **and** < 75% of the flight ICC retained. Only this flag is
called a confound.

**adj_genpc1:**
- Survival (permutation p < 0.05 and above the random-null 95th percentile) is evidence that the coupling is not just
  a transcriptome-wide animal factor.
- Loss is reported as "not separable from a transcriptome-wide factor", never as a confound.
- At n = 5–6 survival is weak evidence and is given little weight. In simulation at n = 6, survival rates were 16/20
  for genuine coupling and 9/20 for a generic artefact.

**N/E and N/A:** if an adjustment cannot be fitted in some group × tissue cell, the variant is N/E. If no covariate
exists, it is N/A. Neither is ever reported as a pass or a fail.

Adjustments do not change the §2 decision. A **material_confound** in any primary-pool cohort is reported next to the
pooled result, together with the pooled estimate with that cohort removed.

### 5.3 Pooling and the primary tests

**Estimand.** A fixed weighted average over the eligible primary-pool cohorts. Inference is conditional on these
cohorts and does not generalise to missions.

**Weights.**
- w_c = (m_c − 1) · k_c · (k_c − 1), the inverse of the large-sample ICC variance at ρ = 0.
- m_c is the complete flight n for the flight ICC, and the smaller group's n for ΔICC.
- The weights are fixed by the eligibility step before any statistic is computed.

**Inputs to the pooled tests.** Only complete animals enter. Per-tissue scores are standardised among a group's
complete animals, merged into blocks, and the blocks re-standardised. ΔICC at equal n is the exact mean over all
m-subsets of the larger group (at most 6 subsets in §3.1). The per-cohort descriptive statistics in §5.1 use the v6
code unchanged and may differ slightly.

**Pooled flight ICC > 0.** This is the gate for H1a–H1c.
- Stratified permutation test of the weighted mean flight ICC.
- Scores are permuted within block within cohort.
- 10,000 permutations; one-sided p < 0.05.

**Pooled ΔICC > 0 (H1a).**
- Stratified group-label permutation test of the weighted mean ΔICC.
- Within each cohort, the flight and control rows of the per-tissue score matrices are reassigned at random. The
  block matrices are re-standardised within the permuted groups, and ΔICC is recomputed at equal n.
- 10,000 permutations; one-sided p < 0.05.

**Pooled random-gene null (H1b).**
- The same weights are applied to each cohort's 200 random-set flight ICCs, drawn in matched order.
- The 95th percentile of the weighted means is the threshold.

**H2 critical value c.**
- c is the 5th percentile of the weighted mean flight ICC simulated under a true ICC of 0.20, with the realised
  (m_c, k_c), over 10,000 draws.
- c is produced by the frozen script and recorded in the eligibility log before any statistic is computed.

**Intervals.**
- Stratified bootstrap 90% intervals (animals resampled within cohort and group) are reported for description and
  labelled approximate.
- They enter no decision rule.

**Seed and run.** Seed 20261213, one run, cohorts in the order of §3.1. The outcome is the one from that run.

**Sensitivity pools.** Each is reported; none can change the §2 outcome:
- random effects (Hartung–Knapp–Sidik–Jonkman);
- the independent-mission pool (RR-1 + RR-3);
- leave-one-cohort-out;
- K = 100 and 500;
- VST.

Heterogeneity (I², τ²) is descriptive only.

**Dependence label.** Two conditions trigger it:
- the independent-mission pool has a point estimate at or below zero for the statistic that decided the outcome;
- removing MHU-3 Nrf2KO changes the outcome.

If either holds, the outcome is reported in the abstract and conclusions as "dependent on cohorts that share a
mission with the pilot".

### 5.4 Secondary analyses (registered; no decision rule)

1. **Generic-factor diagnostics** (descriptive):
   - |corr| between the generic-PC1 gene loadings and the non-axis flight-minus-control difference;
   - cross-organ mean r² of generic PC1 in each group, against the null 1/(n − 1).
2. **miRNA stratum:**
   - §5.1–§5.3 within GSE294046, in four strata;
   - on-orbit vs live return and 3 vs 8 months as descriptive contrasts;
   - per-stratum verdicts are descriptive.
3. **MHU-8:** flight ICC in µG vs 1G centrifuge vs ground (descriptive).
4. **Attribution** (Aim 2), named in advance:
   - candidate pathway sets, with glucocorticoid / NR3C1 response first, then hepatic acute-phase and lipid,
     interferon / immune, OXPHOS and ECM;
   - each is tested by MOFA+ shared-factor loadings and by projection;
   - all results are labelled candidate.

**Dropped secondary analysis.** The v1 dispersion statistic was removed. On within-group standardised blocks it is a
function of the ICC. On raw leave-one-out scores it is biased, because control variance is inflated by about
(n/(n − 1))².

**Secondary results cannot rescue a null primary.** If the primary outcome is H2 or H3, no secondary or sensitivity
result is described as support for H1 in the title, abstract or conclusions.

## 6. Missing data, stopping and deviations

- **Missing data:** the complete-animal rule only; no imputation. Covariates missing for part of a tissue make that
  variant N/E.
- **No interim looks.** All eligible cohorts are run once, in one batch, with the registered command line and seed.
  No cohort is added afterwards. Cohorts released later are exploratory.
- **Staged unblinding.**
  - Step 1 reads count-table headers only and commits the eligibility log: blocks, complete n, weights and the
    critical value c.
  - Step 2 computes statistics.
- **Fewer cohorts.**
  - With three eligible primary cohorts, the rules apply unchanged.
  - With two or fewer, or with neither RR-1 nor RR-3 eligible, no §2 outcome is declared. The result is reported as
    H3 with per-cohort estimates.
- **Permitted fixes after unblinding:**
  - Only sample-name mapping and file-format errors in loaders. Each is listed with the lines changed.
  - Any change to a function used in §4–§5 is a deviation. Both the frozen-hash result and the corrected result are
    reported.
  - The frozen-hash result decides the outcome unless it is numerically invalid (a crash or NaN).
- **Data version:** file names, download dates and checksums are recorded. If OSDR reprocesses a study, the version
  first downloaded is used.
- Any analysis not listed here is labelled exploratory.

## 7. Power and the design deliverable

**Operating characteristics.** Simulated before filing with `pilot/ocsim.py`
(`pilot/selftest/ocsim_reps400_log.txt`). The simulation is gene-level, through the real leave-one-out scoring
(K = 200, 2,000 genes per tissue), at the frozen (n_F, n_C, k) of §3.1. It used 400 replicates per scenario, 2,000
permutations and 100 random gene sets. The H2 critical value at these designs is c = 0.026.

| Scenario (cross-organ share: flight / control) | H1a | H1b | H1c | H2 | H3 | Mean pooled flight ICC / ΔICC |
|---|---|---|---|---|---|---|
| (a) none / none | 0.010 | 0.022 | 0.003 | 0.515 | 0.450 | 0.03 / 0.00 |
| (b) 0.3 / 0.3 (equal coupling) | **0.048** | 0.677 | 0.005 | 0.028 | 0.242 | 0.28 / 0.00 |
| (b) 0.6 / 0.6 (equal coupling) | **0.058** | 0.922 | 0 | 0 | 0.020 | 0.52 / 0.01 |
| (c) 0.2 / none | 0.188 | 0.263 | 0.013 | **0.087** | 0.450 | 0.19 / 0.14 |
| (d) 0.3 / none | 0.320 | 0.343 | 0.015 | 0.030 | 0.292 | 0.27 / 0.20 |
| (d) 0.4 / none | 0.560 | 0.278 | 0.005 | 0.010 | 0.147 | 0.35 / 0.31 |
| (d) 0.6 / none | 0.818 | 0.147 | 0 | 0 | 0.035 | 0.52 / 0.42 |

**Reading.**
- Under no coupling, a body-wide outcome (H1a–H1c) occurs 3.5% of the time.
- Under equal coupling in both groups, H1a occurs 4.8–5.8%, below the 7% limit. The label-permutation test is valid
  for this scoring.
- H2 is declared 8.7% of the time when the true flight share is 0.20. That is above the nominal 5%, because c is
  set by a block-level simulation. H2 is reached 52% of the time when there is no coupling at all.
- Power for H1a is about 0.32 at a realised ΔICC of 0.20, 0.56 at 0.31, and 0.82 at 0.42. The minimal detectable
  ΔICC at 80% power is therefore about **0.4**. This replaces the v1 figure of 0.31–0.37, which was extrapolated from
  n = 6–9 and 5–10 blocks.

**Expected outcome.** Given the pilots, the most likely outcomes are H1b or H3. H1a needs ΔICC of about 0.4. H2
needs a true flight share near zero. The design is better at detecting coupling than at excluding it, and better at
detecting coupling than at showing it is specific to flight.

**Deliverable regardless of outcome:**
- the pooled variance components (animal, residual, flight vs control) are converted into a table of the animals per
  group (n) and organ blocks (k) needed to detect ΔICC = 0.15, 0.20 and 0.25 at 80% power;
- the table is reported with intervals propagated from the estimated components.

## 8. Data handling and AI use

- OSDR and GEO data are processed locally only.
- No expression matrix or derived per-animal value is sent to a hosted model. Summary statistics may be shared; see
  the proposal's AI statement.
- Downloaded files are kept apart from code and read with an isolated interpreter.

## 9. Before filing (tasks, not part of the registered text)

- [x] Metadata eligibility run (`pilot/eligibility_meta/`).
- [x] **Organ-merge map:** generalise `MUSCLES` to a tissue → block map. Show it is a no-op on the pilot cohorts.
- [x] **Loaders:** RR-1 (NASA cohort, OSD-48 carcass filter), RR-3, RR-10 WT and GSE294046 (animal key, K = 50).
  Implement the §3.3 rule as code and check that it reproduces the §3.1 table from metadata. Synthetic tests only.
- [x] **Pooling script:**
  - fixed weights;
  - the two stratified permutation tests;
  - the pooled random-gene null;
  - the H2 critical value;
  - the bootstrap intervals.
- [x] **Operating-characteristics simulation** (§7 a–d), including the equal-coupling case that the v6 self-test
  lacks.
- [x] **Guard:** `--confirmatory` requires the registration DOI as an argument and refuses to run without it.
- [ ] Freeze: commit, record the filed hash and the function-level diff.
- [ ] Fable review of this text and the code diff.
- [ ] Update `PROPOSAL_DRAFT_v3.md` → v4 to match: pooling method, four cohorts, the asymmetry, and the new power
  numbers.
- [ ] Fill in authors; file on OSF; put the registration DOI in the proposal.
