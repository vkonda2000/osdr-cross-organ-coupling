# OSF preregistration (v2.1, 2026-12-14; frozen for filing)

Changes from v1 follow `FABLE_REVIEW_osf_v1.md` and the metadata eligibility run in
`pilot/eligibility_meta/ELIGIBILITY_METADATA.md`. Changes from v2 follow `FABLE_REVIEW_osf_v2.md` (M1–M5 and
should-fixes); they are listed in §1 under "Changes made before filing".

**Title.** Is the spaceflight transcriptional response a body-wide animal state or organ-autonomous? A
pre-registered test of same-animal cross-organ coupling in NASA OSDR rodent cohorts.

**Authors.** Vijaya K Konda, Independent Researcher (ORCID [0009-0008-0930-9967](https://orcid.org/0009-0008-0930-9967))

**Funding.** None. **Competing interests.** None.

**Code.**
- `pilot/coupling_v6.py` is unchanged: sha256 `a54e6ffa8b6ce56b6d830679214f17806e3276bd7fa2139339814caca06f3164`,
  checked at start-up.
- `pilot/confirm.py` (sha256 `e5c384c3ce87e1e850b58b958e8922e36ddbba69627f05961a40f21eb33db183`) imports it. It replaces two v6 functions at run time, per cohort:
  - `block_matrix` gains the organ-merge map of §3.3. Its self-test shows it is identical to v6 under the v6 MUSCLES
    map.
  - `choose_blocks` returns the block list fixed in the eligibility log.
- `confirm.py` adds the loaders, the §3.3 rule, the §5.3 tests and the guards. `pilot/ocsim.py` produces §7.
  Other frozen files: `pilot/ocsim.py` (`4f7eefd6…25813b8`), `pilot/selftest_e2e.py` (`a55e4307…670c618`),
  `pilot/eligibility_meta/membership.json` (`62b0cd83…088ebbadd`).
  `pilot/eligibility_meta/membership.json` holds the per-tissue animal lists from public metadata used by the
  self-test and by §7.
- **Command lines:**
  - `confirm.py --eligibility --doi <DOI>` (Step 1, headers only);
  - `confirm.py --analyse --doi <DOI>` (Step 2, the registered run; RSEM, K = 200, seed 20261213 and all simulation
    counts are fixed in the code);
  - sensitivity runs add `--K 100`, `--K 500` or `--vst` and are tagged SENSITIVITY in their output.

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

**MHU-3 Nrf2KO is a knockout.** Nrf2 regulates the oxidative-stress response, so the knockout may respond to flight
differently from wild type. The pooled result without it is reported beside the primary result (§5.3).

**Design choices were made with the pilot results known.** This covers K = 200, the gene exclusions, RSEM
normalisation and the adjustment rules. The only pilot PASS was MHU-3 wild type, at K = 200 and 500 but not at
K = 100.

**The block rule, organ merge and eligibility floor (§3.3) were fixed after reading confirmatory metadata.**
- The v1 rule (a tissue kept if its flight n ≥ 80% of the best tissue's) would have left three of the four cohorts
  with fewer than 3 blocks. It was replaced with an overlap rule.
- The eye-plus-retina merge is what makes RR-3 eligible: with eye and retina as separate blocks, RR-3 is ineligible
  at a floor of 4 or 5 (it would be eligible only at a floor of 3, with 4 / 3), and RR-1 becomes k = 5 at 5 / 5.
- The floor of 4 keeps RR-3; at 5 it is ineligible.
- These choices used metadata only.

**RR-10 shared the RR-23 launch.** Metadata shows no shared animal (source names `RR-10_*` vs `RR-23_*`). Whether
ground-control housing or processing batches were shared is not recorded. No RR-10 file has been downloaded.

**Changes made before filing, after the v2 review (no confirmatory data involved):**
- **A code error was corrected.** In v2 the pooled tests standardised each member tissue among complete animals only.
  In RR-3 one complete animal is the only one in the retina member of EYE, which made the pooled statistic
  undefined (NaN), and the v2 decision code would then have reported H1a. The pooled tests now use the same block
  matrices as §5.1, and any non-finite statistic stops the run (§6).
- **H1b and H1c were merged** (§2). A simulated generic animal factor unrelated to the flight axis reached the v2 H1b
  row 81–95% of the time, so the v2 H1b reading ("the flight axis co-varies") was not supported.
- **The weights changed** from inverse variance at ICC 0 to inverse variance at a planning ICC of 0.30 (§5.3). Under
  the v2 weights MHU-3 Nrf2KO carried 66% (flight) / 70% (ΔICC) of the pool; it now carries 43% / 47%. RR-1 and RR-3
  together carry 42% / 36%. In the reviewer's 150-replicate comparison (standard error about 0.04), power did not fall measurably. 0.30 was
  the only planning value tried, apart from equal weights. With the new
  weights the H2 critical value moved from c = 0.0258 to c = 0.0342.
- **The dependence label's second trigger changed** (§5.3), because the v2 trigger fired in about 63% of runs when
  coupling was real and equal in all cohorts.
- The operating characteristics (§7) were rerun with these changes and the real member-tissue animal lists.

**Pilot runs** are complete at K = 100, 200 and 500, plus an RR-23 RSEM-vs-VST check
(`pilot/STEP2_READING_RULES.md`, written before those runs; `pilot/STEP2_OUTCOME.md`).

## 2. Hypotheses and decision regions

The quantity of interest is the share of between-animal variance in flight-response scores that is common across
organs. It is estimated by ICC(1) across organ blocks.
- The observed-score ICC is a **lower bound** on that share, because organ-specific score noise attenuates it.
- At these sample sizes the pooled estimate is not centred on zero when there is no coupling: its simulated mean is
  about 0.04 (§7). Statements about size allow for this offset.
- Specificity to flight is ΔICC = ICC(flight) − ICC(primary ground control), compared at equal n.

All tests are one-sided at α = 0.05 and use the §5.3 procedures on the **primary pool**.

| Outcome | Rule (primary pool, §5.3 tests) | Reading |
|---|---|---|
| **H1a** | pooled flight ICC > 0 (p < 0.05) **and** pooled ΔICC > 0 (p < 0.05), tested in that order | Flight animals share a cross-organ response beyond what ground animals share |
| **H1b** | pooled flight ICC > 0 (p < 0.05), H1a not met | Cross-organ coupling is present in flight animals; it is not shown to be specific to flight, and it may be a transcriptome-wide animal factor |
| **H2** | pooled flight ICC > 0 not shown, and pooled flight ICC below the critical value c (§5.3) | No coupling detected at the resolution of these scores; observed-score ICC below 0.20 |
| **H3** | none of the above | Reported as an estimate with interval, and the n × k needed to resolve it (§7) |

- Outcomes are mutually exclusive and are checked in the order shown.
- The two tests in H1a are a fixed sequence, so the family-wise error rate is 5%.
- The pooled random-gene comparison is reported as a descriptive line. It does not separate a flight-axis effect from
  a generic animal factor (§7) and enters no rule.
- H2 limits the observed-score ICC, not the true shared share.
- **The design is asymmetric.** H2 is reachable only if the true flight ICC is near zero, that is, when the pooled
  estimate falls below c = 0.034 (§5.3, §7).
- If H1a holds while the pooled flight ICC is below 0.20, it is reported as "flight-specific but small".

**What the outcomes license.** Only H1a supports the statement that spaceflight induces a body-wide state. The test
of flight specificity has 80% power only for a flight share between 0.5 and 0.6 with no coupling in controls (§7). Failure to
reach H1a is therefore not evidence against flight specificity, and outcomes other than H1a are not described as a
body-wide spaceflight state in the title, abstract or conclusions. The headline deliverable for every outcome is the
pooled ΔICC estimate with its approximate bootstrap interval and the n × k design table (§7).

Words used: "body-wide state", not "trait". One terminal sample per animal cannot separate a stable predisposition
from a shared state at euthanasia.

## 3. Cohorts, roles and eligibility

### 3.1 Primary pool (bulk mRNA)

The block lists and complete-animal n below result from applying §3.3 to public metadata on 2026-12-14. Metadata
checksums are in `pilot/eligibility_meta/metadata_sha256.txt`. `confirm.py --check-metadata` reproduces this table
(run locally 2026-12-14: MATCH for all four cohorts).

| Cohort | Accessions and filters | Flight vs primary control | Other controls | Blocks (k) | Complete FLT / GC | Weight share flight / ΔICC |
|---|---|---|---|---|---|---|
| RR-1 (SpaceX-4, NASA validation cohort `RR1_*`; not the CASIS cohort OSD-47) | OSD-98, 99, 100, 101, 102, 103, 104, 105, 397, 419; liver OSD-48, carcass samples only | FLT vs GC | – | ADRENAL (98); EYE (100 + 397); KIDNEY (102); MUSCLE (99, 101, 103, 104, 105, 419). k = 4 | 6 / 5 | 27% / 24% |
| RR-3 (SpaceX-8) | OSD-137, 161, 162, 163, 194, 270, 352 | FLT vs GC | BSL | EYE (162 + 194); KIDNEY (163); LIVER (137). k = 3 | 5 / 4 | 15% / 12% |
| RR-10 WT (SpaceX-21) | OSD-462, 563, 564, 612, 667, 899, 900; genotype = Wild Type | FLT vs GC | VIV, BSL | BRAIN (563 + 564 + 612); KIDNEY (462); LUNG (900). k = 3 | 5 / 5 | 15% / 17% |
| MHU-3 Nrf2KO | OSD-457; genotype = Nrf2KO | FLT vs GC | – | brown adipose, cerebrum, liver, spleen, temporal bone, thymus, white adipose. k = 7 | 6 / 6 | 43% / 47% |

Spatial and single-cell assays are excluded. No accession is added later.

### 3.2 Secondary strata (reported separately; never pooled with §3.1)

**RRRM-1 miRNA** (GSE294046, female BALB/cAnNTac).
- The animal key is (experiment group, age, mouse id).
- Four flight strata: FL-TERM and FL-LAR, each at 3 and 8 months.
- The primary control is the habitat-matched ground control (HGC) from the same TERM/LAR arm and age. The vivarium
  ground control (VGC) is secondary.
- Before analysis, every GEO sample in the series must map to exactly one OSDR source name in OSD-904–916, and
  each source name to exactly one key. A single exception drops the stratum. A metadata fetch failure, or no GEO id
  matching any OSDR sample name, is a loader error (§6) and stops the run instead.
- The §3.3 block rule applies within each stratum. Each miRNA tissue is its own block; no organ merge is applied.
- If any kept tissue of a stratum fails the 50-feature rule (§4), that stratum is skipped.

**MHU-8** (OSD-758, 759, 1003).
- Flight microgravity (µG) vs ground. The in-flight 1G centrifuge and 0.33G arms are descriptive contrasts.
- After the eye merge (§3.3), retina and optic nerve form one EYE block, which leaves 2 blocks. MHU-8 is therefore
  descriptive only and enters no decision rule. `confirm.py` does not run it (its tests need k ≥ 3); the descriptive
  contrasts in §5.4 come from separate code and are labelled exploratory.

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
  The permutation tests are valid at n = 4. The leave-out-RR-3 sensitivity pool gives the floor-5 result.

**Header check.**
- Step 1 logs, per accession, the count-table columns, how many matched the metadata, and the unmatched names.
- Unmatched column names are a loader error (§6) and are fixed before the rule is re-applied.
- The rule is re-applied to the headers only when the matched animals differ from the metadata. The new list is
  committed with a timestamp before any statistic is computed, and Step 2 then runs only with an explicit flag that
  is recorded in the output.

**Independence.**
- RR-1 and RR-3 come from missions independent of every pilot cohort.
- RR-10 shared the RR-23 launch (no shared animals).
- MHU-3 Nrf2KO shared the MHU-3 WT mission, habitat and processing.

## 4. Measurement (identical to `coupling_v6.py` unless stated)

1. **Normalisation:** RSEM raw counts → per-tissue median-of-ratios size factors → log2(x + 1), for every cohort
   (`--rsem`). VST is a sensitivity analysis where it exists.
   - **miRNA:** if fewer than 50 features are non-zero in every sample of a kept tissue, that stratum is skipped.
2. **Gene filter:** drop genes in the bottom 40% of mean expression and genes with zero variance.
3. **Excluded genes:** 16 immediate-early genes and 8 core clock genes (Ensembl IDs listed in the code) are removed
   before the axis is built. For miRNA these exclusions, and the IEG and clock adjustments, are N/A.
4. **Per-animal flight score**, leave-one-animal-out:
   - for each held-out animal, Welch t (flight vs primary control) is computed from the other animals;
   - the top **K = 200** genes by |t| are taken (**K = 50** for the miRNA stratum);
   - the held-out animal's expression is centred on the control mean and divided by the pooled SD;
   - the score is the mean over those genes of sign(t) × standardised expression, so every gene has weight ±1.
5. **Block matrix:** within each group, each tissue's scores are z-scored over all of the group's animals in that
   tissue. Member tissues are averaged into blocks (§3.3), the matrix is restricted to complete animals, and the
   block columns are re-standardised.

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
- `adjust` in v6 also needs at least 5 animals per group in every member tissue. RR-1 (OSD-419 muscle: 4 flight
  animals) and RR-3 (OSD-194 retina: 4 controls) therefore have every adjustment N/E, including `adj_genpc1`.
  Evidence against a transcriptome-wide factor (`adj_genpc1`) comes from RR-10 WT and MHU-3 Nrf2KO only.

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

**N/E and N/A:** if an adjustment cannot be fitted in some group × tissue cell, the variant is N/E (or N/A where no
covariate exists). If no covariate
exists, it is N/A. Neither is ever reported as a pass or a fail.

Adjustments do not change the §2 decision. A **material_confound** in any primary-pool cohort is reported next to the
pooled result, together with the pooled estimate with that cohort removed.

### 5.3 Pooling and the primary tests

**Estimand.** A fixed weighted average over the eligible primary-pool cohorts. Inference is conditional on these
cohorts and does not generalise to missions.

**Weights.**
- w_c = 1 / v(ρ_w, k_c, m_c), with v(ρ, k, m) = 2(1 − ρ)²(1 + (k − 1)ρ)² / (k(k − 1)(m − 1)), the large-sample
  variance of ICC(1), at a fixed planning value ρ_w = 0.30.
- m_c is the complete flight n for the flight ICC, and the smaller group's n for ΔICC.
- The weights are fixed by the eligibility step before any statistic is computed. Shares are in §3.1.
- Any fixed weights keep the tests valid; the planning value only affects efficiency.

**Inputs to the pooled tests.** The block matrices of §4 item 5, the same ones used in §5.1: complete animals ×
blocks, per group. ΔICC at equal n is the exact mean over all m-subsets of the larger group (at most 6 subsets in
§3.1). Any non-finite per-cohort or pooled statistic, observed or permuted, stops the run (§6).

**Pooled flight ICC > 0.** This is the gate for H1a and H1b.
- Stratified permutation test of the weighted mean flight ICC.
- Block columns are permuted independently within cohort.
- 10,000 permutations; one-sided p < 0.05.

**Pooled ΔICC > 0 (H1a).**
- Stratified group-label permutation test of the weighted mean ΔICC.
- Within each cohort, the rows of the stacked flight and control block matrices are reassigned at random with group
  sizes fixed, the columns are re-standardised within the permuted groups, and ΔICC is recomputed at equal n.
- 10,000 permutations; one-sided p < 0.05.

**Pooled random-gene comparison (descriptive).** The same flight weights are applied to each cohort's 200 random-set
flight ICCs, drawn in matched order, and the observed pooled flight ICC is reported against their 95th percentile.

**H2 critical value c.**
- c is the 5th percentile of the weighted mean flight ICC simulated under a true block-score ICC of 0.20, with the
  realised (m_c, k_c) and weights, over 10,000 draws.
- **For the §3.1 design, c = 0.0342.** Step 1 recomputes it with the same seed and records it in the eligibility log;
  it differs only if the header check changes the design.
- Step 1 also records c for each sensitivity pool below, so each is judged against its own design.

**Intervals.**
- Stratified bootstrap 90% intervals (complete animals resampled within cohort and group) are reported for
  description and labelled approximate. Degenerate resamples are skipped and counted.
- They enter no decision rule.

**Seed and run.**
- Seed 20261213, one run, cohorts in the order of §3.1. The outcome is the one from that run.
- The decision tests, the random gene sets and the bootstrap use separate fixed streams derived from the seed, so the
  primary p-values do not depend on the descriptive analyses.
- The permutation, random-set, calibration and bootstrap counts are fixed in the code (10,000; 200; 200; 2,000;
  5,000 for §5.1). A run with any other count is tagged NON-REGISTERED and cannot be the primary result. The script
  refuses to overwrite an existing primary result.

**Sensitivity pools.** Each is reported; none can change the §2 outcome:
- random effects (Hartung–Knapp–Sidik–Jonkman);
- the independent-mission pool (RR-1 + RR-3), with both permutation tests;
- the pool without MHU-3 Nrf2KO;
- leave-one-cohort-out (leaving out RR-3 is the floor-5 result);
- equal weights;
- K = 100 and 500;
- VST.

Heterogeneity (I², τ²) is descriptive only.

**Dependence label.** It applies to H1a and H1b only. Two conditions trigger it:
- the independent-mission pool has a point estimate at or below zero for the statistic that decided the outcome;
- the pool without MHU-3 Nrf2KO has a point estimate at or below zero for that statistic.

If either holds, the outcome is reported in the abstract and conclusions as "dependent on cohorts that share a
mission with the pilot". In simulation with real coupling in every cohort, each trigger fires in at most 3% of H1
outcomes (§7).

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
  - Step 1 reads count-table headers only and commits the eligibility log: blocks, complete n, weights, the critical
    values c, and each count file's name and sha256.
  - Step 2 computes statistics. It stops if the log was made by another `confirm.py` or DOI, if any cohort's blocks
    differ from §3.1 or any count-table column is unmatched without the explicit flag (§3.3), or if any count file's
    sha256 differs from the log. The file and design checks run for every cohort before any descriptive statistic
    is computed.
- **Fewer cohorts.**
  - With three eligible primary cohorts, the rules apply unchanged.
  - With two or fewer, or with neither RR-1 nor RR-3 eligible, no §2 outcome is declared. The result is reported as
    H3 with per-cohort estimates.
- **Permitted fixes after unblinding:**
  - Only sample-name mapping and file-format errors in loaders. Each is listed with the lines changed.
  - A fix changes the `confirm.py` hash, so Step 1 is rerun; both eligibility logs are kept and reported.
  - Any change to a function used in §4–§5 is a deviation. Both the frozen-hash result and the corrected result are
    reported.
  - The frozen-hash result decides the outcome unless it is numerically invalid (a crash, or the non-finite stop of
    §5.3).
- **Data version:** file names, OSDR study version, download dates and sha256 checksums are recorded. If OSDR
  reprocesses a study, the version first downloaded is used.
- Any analysis not listed here is labelled exploratory.

## 7. Power and the design deliverable

**Operating characteristics.** Simulated before filing with `pilot/ocsim.py`
(`pilot/selftest/ocsim_v21_reps1000_log.txt`).
- Gene-level, through the real leave-one-out scoring (K = 200, 2,000 genes per tissue) and the merge-aware block
  matrix, with the §5.3 weights.
- Each cohort uses its real member tissues and animal lists from public metadata, so merged blocks with missing
  members are included.
- 1,000 replicates per scenario, 1,000 permutations and 100 random gene sets. c = 0.0342.
- With 1,000 replicates, a rate near 5% has a 95% interval of about ±1.4 points.

| Scenario (cross-organ share: flight / control) | H1a | H1b | H2 | H3 | Mean pooled flight ICC / ΔICC |
|---|---|---|---|---|---|
| (a) none / none | 0.013 | 0.035 | 0.487 | 0.465 | 0.04 / −0.01 |
| (b) 0.3 / 0.3 (equal coupling) | **0.052** | 0.762 | 0.014 | 0.172 | 0.32 / 0.01 |
| (b) 0.6 / 0.6 (equal coupling) | **0.042** | 0.953 | 0 | 0.005 | 0.55 / 0.00 |
| (c) 0.2 / none | 0.276 | 0.308 | **0.050** | 0.366 | 0.23 / 0.18 |
| (d) 0.3 / none | 0.440 | 0.354 | 0.011 | 0.195 | 0.31 / 0.26 |
| (d) 0.4 / none | 0.649 | 0.267 | 0.002 | 0.082 | 0.40 / 0.35 |
| (d) 0.6 / none | 0.884 | 0.111 | 0 | 0.005 | 0.55 / 0.50 |
| (e) generic animal factor only, strong flight effect | **0.055** | 0.814 | 0.013 | 0.118 | 0.40 / 0.00 |
| (e) generic animal factor only, weak flight effect | **0.053** | 0.944 | 0 | 0.003 | 0.75 / 0.00 |
| (e) generic animal factor only, no flight effect | **0.048** | 0.952 | 0 | 0 | 0.76 / 0.00 |

Scenario (e) adds an animal factor shared by all tissues in both groups, with random gene loadings (SD 0.3 against
noise SD 0.5), and no coupling along the flight axis. The ΔICC column is the pooled (weighted) statistic.
The share is set per member tissue. Merged blocks average their members, so the block-level share in RR-1, RR-3 and
RR-10 is somewhat higher than the nominal value.

**Reading.**
- Under no coupling, an H1 outcome occurs 4.8% of the time.
- When coupling is equal in both groups, or comes from a generic animal factor, H1a occurs 4.2–5.5% of the time.
  The group-label test is approximate, not exact, because each group's block matrix is standardised separately. It
  held its level in simulation: 4.2–5.5% here, and 4.5–6.4% in the reviewer's checks on the real memberships,
  including heavy-tailed and skewed scores.
- A generic animal factor reaches H1b 81–95% of the time, and exceeds the pooled random-gene 95th percentile 87–100%
  of the time. This is why H1b does not claim a flight-axis effect and the random-gene comparison is descriptive.
- H2 is declared 5.0% of the time at a true flight share of 0.20. H2 bounds the observed-score ICC; where scoring
  noise attenuates it, the error rate with respect to the true share is higher. H2 is reached 49% of the time when
  there is no coupling at all.
- The gate (pooled flight ICC > 0) passes 58% of the time at a flight share of 0.2, 79% at 0.3, 92% at 0.4.
- Power for H1a is 0.28, 0.44, 0.65 and 0.88 at flight shares of 0.2, 0.3, 0.4 and 0.6 with none in controls
  (pooled ΔICC 0.18, 0.26, 0.35, 0.50). 80% power needs a flight share between 0.5 and 0.6 (about 0.53 by
  interpolation; not simulated directly), a pooled ΔICC of about 0.45.
- The dependence-label triggers fire in at most 3% of H1 outcomes when coupling is real in every cohort.
- The pooled flight ICC has a mean of about 0.04 when there is no coupling (§2).
- This table replaces the v2 table, which assumed complete animals in single-tissue blocks, used the v2 weights, and
  reported an unweighted mean ΔICC.

**Expected outcome.** Given the pilots, the most likely outcomes are H1b or H3. H1a needs a large flight-specific
share. H2 needs a true flight share near zero. The design is better at detecting coupling than at excluding it, and
better at detecting coupling than at showing it is specific to flight.

**Deliverable regardless of outcome:**
- the pooled ΔICC estimate with its interval;
- the pooled variance components (animal, residual, flight vs control) are converted into a table of the animals per
  group (n) and organ blocks (k) needed to detect ΔICC = 0.15, 0.20 and 0.25 at 80% power. The method is the
  large-sample variance v(ρ, k, m) of §5.3 for each group at the estimated ICCs, with one-sided α = 0.05 and a normal
  approximation (ΔICC / √(v_F + v_C) ≥ 1.645 + 0.842), checked by simulation at the chosen (n, k);
- the table is reported with intervals propagated from the estimated components.

## 8. Data handling, citation and AI use

- **OSDR terms.** Public OSDR data are used under NASA's open-access policy and the OSDR Terms and Conditions. Every
  OSDR study used is cited with the dataset citation from its OSDR "Citation" panel, and the acknowledgement "GeneLab
  data are courtesy of the NASA GeneLab Data Repository" is included. GEO series (GSE294046) are cited by accession.
- **Analysis location.** All confirmatory analyses run locally with the frozen code.
- **AI use (disclosed in every submission).** The study design, the analysis code and this text were developed with
  a hosted large-language-model assistant (Anthropic Claude) and reviewed by a second model instance acting as an
  independent methods reviewer.
  - Before filing, the assistant saw no confirmatory expression data, scores or statistics. It saw public OSDR
    metadata (§1) and pilot summary statistics.
  - After filing, confirmatory results may be shared with the assistant for interpretation and drafting. This is
    permitted by the challenge rules and the OSDR terms, and does not change the registered decision, which is made
    by the frozen code.
  - The investigators are responsible for the accuracy of all content.
- Downloaded files are kept apart from code and read with an isolated interpreter.

## 9. Before filing (tasks, not part of the registered text)

- [x] Metadata eligibility run (`pilot/eligibility_meta/`); `--check-metadata` MATCH for all four cohorts.
- [x] Organ-merge map; loaders; §3.3 rule as code.
- [x] Pooling script; v2 NaN error fixed; non-finite guard; block-level inputs.
- [x] Self-test on the real membership tables (finite statistics; null H1 rate 3.5–6.0% across 200-replicate runs; 4.8% at 1,000 in §7); Step-2 report and critical values exercised; c = 0.0342 reproduced. Log: `pilot/selftest/confirm_selftest_v21.txt`.
- [x] Operating-characteristics simulation v2.1 (§7), including generic-factor and missing-member cases.
- [x] Guards: `--doi` required for confirmatory modes; locked primary run; header and checksum checks.
- [x] End-to-end CLI dry run on fake cohorts (`pilot/selftest_e2e.py`, log `pilot/selftest/confirm_selftest_e2e_v21.txt`):
  Step 1 → Step 2, log and primary-result overwrite refusal, checksum stop, unmatched-column stop, explicit flag.
- [x] Fable re-review of v2.1 (`FABLE_REVIEW_osf_v2_1.md`, FIX-FIRST minor); its four must-fixes applied.
- [x] Hashes recorded above. Function-level diff against v6: `block_matrix` and `choose_blocks` are replaced at
  run time (§Code); every other v6 function is imported unchanged.
- [x] Freeze: committed on branch `drivendata-osdr` (a071c24, 2026-12-14); `.gitattributes` keeps line endings byte-exact.
- [x] `confirm.py --check-metadata` rerun locally with the frozen code (2026-12-14): MATCH for all four cohorts.
- [x] Fable diff check of the four must-fixes: **FILE** (`FABLE_REVIEW_osf_v2_1.md`); leftover items R1–R5 applied.
- [ ] Update `PROPOSAL_DRAFT_v3.md` → v4 to match: pooling method, four cohorts, merged H1b, the asymmetry, the new
  power numbers and the AI statement.
- [ ] Fill in authors; file on OSF; put the registration DOI in the proposal.
