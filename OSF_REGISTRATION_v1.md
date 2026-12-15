# OSF preregistration (draft v1, 2026-12-14; not yet filed)

**Title.** Is the spaceflight transcriptional response a body-wide animal state or organ-autonomous? A
pre-registered test of same-animal cross-organ coupling in NASA OSDR rodent cohorts.

**Authors.** [[investigator name / affiliation]]
**Code.** `pilot/coupling_v6.py`, sha256 `a54e6ffa8b6ce56b6d830679214f17806e3276bd7fa2139339814caca06f3164`
(analysis functions frozen; the loader additions in §9 must not change any function listed in §4–§6).

---

## 1. Data status at registration (honest disclosure)

- **Exploratory pilot, already analysed:** RR-23 (OSD-463/464/506/512/513/515/525/576/665/666/770), RR-6 on-orbit
  and RR-6 live return (OSD-243–248), MHU-3 wild type (OSD-457). These inform the design. They are **not** part of any
  confirmatory test.
- **Confirmatory, not analysed:** RR-1, RR-3, RR-10 wild type, MHU-3 Nrf2-knockout, RRRM-1 miRNA (GSE294046) and
  MHU-8. For these cohorts only public **metadata** has been read: sample names, group labels, tissue lists, strain,
  sex, animal IDs, and which processed files exist. No expression value, score or statistic from them has been
  computed or viewed.
  The GSE294046 count file has not been downloaded.
- Pilot runs are complete at K = 100, 200 and 500, plus an RR-23 RSEM-vs-VST check
  (`pilot/STEP2_READING_RULES.md`, written before those runs; `pilot/STEP2_OUTCOME.md`).

## 2. Hypotheses and decision regions

The quantity of interest is the **share of between-animal variance in flight-response scores that is common across
organs**, estimated by ICC(1) across organ blocks. The flight ICC is a lower bound on that share (organ-specific
noise only lowers it). Specificity to flight is ΔICC = ICC(flight) − ICC(primary ground control), compared at equal n.

All intervals are 90% (one-sided 5%). Pooled estimates are taken over the **primary pool** (§5.3).

| Outcome | Rule (pooled, primary pool) | Reading |
|---|---|---|
| **H1a: body-wide, flight-specific** | lower bound of pooled ΔICC > 0 | Animals that respond strongly in one organ do so in others, beyond what ground animals share |
| **H1b: body-wide, not shown to be flight-specific** | lower bound of pooled flight ICC > 0, and H1a not met | Organs co-vary within animal, but the coupling cannot be separated from a body-wide state also present in controls |
| **H2: organ-autonomous** | upper bound of pooled flight ICC < 0.20, and H1a not met | Under a fifth of between-animal variance is shared; responses are organ-specific at this resolution |
| **H3: inconclusive** | none of the above | Reported as an interval, with the n × k needed to resolve it (§7) |

Precedence order is H1a, then H1b, then H2, then H3. If H1a holds while the flight ICC is below 0.20, that is
reported as "flight-specific but small". Words used: "body-wide state", not "trait". One terminal sample per
animal cannot separate a stable predisposition from a shared state at euthanasia.

## 3. Cohorts, roles and eligibility

### 3.1 Primary pool (bulk mRNA; all four enter the primary pooled estimate)

| Cohort | Accessions | Flight vs primary control | Other controls | Blocks (pre-specified) |
|---|---|---|---|---|
| RR-1 | OSD-98, 99, 100, 101, 102, 103, 104, 105, 397, 419; liver OSD-48 **carcass samples only** | FLT vs GC | – | adrenal, eye, kidney, retina, liver, MUSCLE (EDL, gastrocnemius L+R, quadriceps, soleus, TA) |
| RR-3 | OSD-137, 161, 162, 163, 194 (heart OSD-270 and brain OSD-352 are offered to the block rule) | FLT vs GC | BSL | liver, adrenal, eye, kidney, retina, heart, brain |
| RR-10 WT | OSD-462, 667, 899, 900, plus bulk RNA-seq studies of the same animals | FLT vs GC | VIV, BSL | all bulk RNA-seq blocks offered to the block rule |
| MHU-3 Nrf2KO | OSD-457 (genotype = Nrf2KO) | FLT vs GC | – | the 7 tissues offered to the block rule |

Spatial and single-cell assays are excluded.

### 3.2 Secondary strata (reported separately; never pooled with §3.1)

- **RRRM-1 miRNA** (GSE294046, female BALB/cAnNTac). The animal key is (experiment group, age, mouse id). Four flight
  strata: FL-TERM and FL-LAR, each at 3 and 8 months. Primary control is the habitat-matched ground control (HGC)
  from the same TERM/LAR arm and age; the vivarium ground control (VGC) is secondary. This stratum uses its own axis
  size (§4) and is pooled only within itself.
  Before analysis, the animal key is checked against the OSDR source names in OSD-904–916. If the two disagree, the
  stratum is dropped.
- **MHU-8** (OSD-758, 759, 1003). Flight microgravity (µG) vs ground; the in-flight 1G centrifuge and 0.33G arms
  are descriptive contrasts only. It has three blocks, two of them from one eye (retina, optic nerve), so it is
  reported descriptively and enters no decision rule.

### 3.3 Eligibility and exclusion (applied before any statistic is computed)

- Block rule: a tissue is kept if its flight-group n is at least 80% of the best tissue's flight n.
- A cohort enters the analysis only with **≥ 3 blocks** after merging muscles **and ≥ 4 complete animals** in both
  flight and primary control. Otherwise it is excluded, and the exclusion is reported.
- Complete animal = present in every kept block. Technical replicates are averaged. Pooled samples (e.g. "Pool of
  all FLT samples") are excluded.
- **Independence:** RR-1 and RR-3 are from missions independent of every pilot cohort. RR-10 shared the RR-23
  launch; MHU-3 Nrf2KO shared the MHU-3 WT mission, habitat and processing.

## 4. Measurement (identical to `coupling_v6.py` unless stated)

1. **Normalisation:** RSEM raw counts → per-tissue median-of-ratios size factors → log2(x + 1), for every cohort. The
   pilot showed that this keeps more samples than the VST tables and gives the same RR-23 verdict. VST is a
   sensitivity analysis where it exists.
2. **Gene filter:** drop genes in the bottom 40% of mean expression and genes with zero variance.
3. **Excluded genes:** 16 immediate-early genes and 8 core clock genes (Ensembl IDs listed in the code) are removed
   before the axis is built.
4. **Per-animal flight score**, leave-one-animal-out:
   - for each held-out animal, Welch t (flight vs primary control) is computed from the other animals;
   - the top **K = 200** genes by |t| are taken (**K = 50** for the miRNA stratum);
   - the held-out animal's expression is centred on the control mean and divided by the pooled SD;
   - the score is the mean over those genes of sign(t) × standardised expression, so every gene has weight ±1.
5. **Block matrix:** scores are z-scored within group on the complete animals. The muscles are averaged into one
   MUSCLE block. Columns are re-standardised.

## 5. Analysis

### 5.1 Per-cohort primary statistics

- **Flight ICC(1)** across blocks, with a permutation p-value from 5,000 within-block permutations.
- **ΔICC vs the primary control:** both ICCs at equal n (mean over 500 subsets of the larger group). The 90% CI
  comes from 2,000 bootstrap draws resampling both groups at the smaller n, re-standardised per draw.
- **Random-gene null:** 200 random sets of K genes, sampled after the gene exclusions and given random signs.
- **Per-cohort verdict:**
  - PASS = permutation p < 0.05, flight > random-null 95th percentile, flight > every control, and ΔICC lower bound
    > 0 against every control.
  - WEAK = permutation p < 0.05 but not all of the PASS conditions.
  - FAIL otherwise.
  Verdicts are descriptive. **The decision rules use only the pooled estimates in §5.3.**

### 5.2 Adjustments (each read one way only)

- **Variants:** body weight, RIN, library batch (a level is used only if ≥ 2 animals sit on each side), IEG score,
  clock score, IEG + clock, QC PC1, QC PC1 + PC2, and the generic factor from non-axis genes (`adj_genpc1`).
  Each is regressed out within group per tissue.
- **Calibration:** the real covariate is permuted across complete flight animals, with the same permutation in every
  tissue (200 draws).
- **material_confound** = calibration percentile < 0.05 **and** < 75% of the flight ICC retained. Only this flag is
  called a confound.
- **adj_genpc1:** if coupling survives (permutation p < 0.05 and above the random-null 95th percentile), that is
  evidence the coupling is not just a transcriptome-wide animal factor. If it is lost, the coupling is reported as
  "not separable from a transcriptome-wide factor", never as a confound. In simulation at n = 9, coupling survived
  20/20 times when genuine, 11/20 when the coupling was broad, and 2/20 for a generic artefact. At n = 6 the
  figures were 16/20, 12/20 and 9/20.
- **Not estimable:** if an adjustment cannot be fitted in some group × tissue cell, the variant is N/E. If no
  covariate exists, it is N/A. Neither is ever reported as a pass or a fail.
- Adjustments do not change the §2 decision. A **material_confound** in any primary-pool cohort is reported next to
  the pooled result, together with the pooled estimate with that cohort removed.

### 5.3 Pooling (primary)

- Pool = the four §3.1 cohorts that pass §3.3.
- **Pooled flight ICC and pooled ΔICC:** inverse-variance weighted means, using per-cohort bootstrap SEs (2,000
  draws). The 90% CI is mean ± 1.645 × SE.
- **Sensitivity pools:** random effects (Hartung–Knapp–Sidik–Jonkman), the independent-mission pool (RR-1 + RR-3),
  leave-one-cohort-out, K = 100 and 500, and VST. Each is reported; none can change the §2 outcome.
- Heterogeneity (I², τ²) is reported descriptively; with four cohorts it is not interpretable.

### 5.4 Secondary analyses (registered; no decision rule)

1. **Dispersion of the shared component:**
   - between-animal variance of each animal's mean block score, flight vs primary control;
   - log variance ratio with a bootstrap CI, per cohort, then pooled as in §5.3.
   This tests whether flight spreads animals apart along the body-wide axis.
2. **Generic-factor diagnostics** (descriptive):
   - |corr| between the generic-PC1 gene loadings and the non-axis flight-minus-control difference;
   - cross-organ mean r² of generic PC1 in each group, against the null 1/(n − 1).
3. **miRNA stratum:** §5.1–§5.3 within GSE294046, in four strata, plus on-orbit vs live return and 3 vs 8 months as
   descriptive contrasts.
4. **MHU-8:** flight ICC in µG vs 1G centrifuge vs ground (descriptive).
5. **Attribution** (Aim 2), named in advance:
   - candidate pathway sets, with glucocorticoid / NR3C1 response first, then hepatic acute-phase and lipid,
     interferon / immune, OXPHOS and ECM;
   - each is tested by MOFA+ shared-factor loadings and by projection.
   All results are labelled candidate.

## 6. Missing data and deviations

- Missing data: the complete-animal rule only, with no imputation. Covariates missing for part of a tissue make
  that variant N/E.
- Any deviation from this plan is listed with its reason. Any analysis not listed here is labelled exploratory.
- Bugs found after unblinding are fixed, and the plan states which results changed. The frozen-hash run is still
  reported.

## 7. Power and the design deliverable

- Simulated per-cohort SD of ΔICC is 0.15–0.23 at n = 6–9. With four cohorts of about 5–6 complete animals, the
  pooled minimal detectable ΔICC is **about 0.31–0.37** (80% power, one-sided α = 0.05). H3 is the most likely
  outcome unless the effect is large. That is stated up front.
- **Deliverable regardless of outcome:**
  - the pooled variance components (animal, residual, flight vs control) are converted into a table of the animals
    per group (n) and organ blocks (k) needed to detect ΔICC = 0.15, 0.20 and 0.25 at 80% power;
  - the table is reported with intervals propagated from the estimated components.

## 8. Data handling and AI use

- OSDR and GEO data are processed locally only.
- No expression matrix or derived per-animal value is sent to a hosted model. Summary statistics may be shared;
  see the proposal's AI statement.
- Downloaded files are kept apart from code and read with an isolated interpreter.

## 9. Before filing (tasks, not part of the registered text)

- [ ] **Loaders, metadata only:** add cohort loaders for RR-1 (liver carcass-only filter), RR-3, RR-10 WT and
  GSE294046 (animal key, K = 50). Test them on metadata and synthetic data; they may not touch the functions in
  §4–§6.
- [ ] **Pooling script:** add per-cohort bootstrap SEs for the flight ICC and ΔICC, the §5.3 pooling and the §5.4
  dispersion statistic. Synthetic test only.
- [ ] **Freeze:** commit, record the new hash here, and confirm `--confirmatory` still runs nothing until filed.
- [ ] Fable review of this text and the code diff.
- [ ] Fill in authors; file on OSF; put the registration DOI in the proposal.
