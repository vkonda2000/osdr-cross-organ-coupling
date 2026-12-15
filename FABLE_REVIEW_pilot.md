# Fable review — pilot coupling result (2026-12-12)

**VERDICT: GO-WITH-FIXES. The question is fundable; the "on-orbit state that dissolves after return" story is not yet supported and must not be the core claim.**

Method: read `rr23_icc.py`, `handling_check.py` and the docs; pulled public sample metadata for OSD-243..248 and eight MHU studies from the OSDR biodata API. I did not open `pilot/data` or `pilot/results`, so every code finding below should be confirmed against your local log.

## 1. What is wrong with the RR-6 ISS-T PASS

### Code and design defects (fix before anything else)

1. **A missing control group counts as a pass.** `verdict()` uses `res.get(g, (-9,))[0]`, so a skipped group gives `flight > control = True`. By metadata, only **2** ISS-T baseline animals have all six tissues (spleen has 3 ISS-T BSL samples), and `analyse()` skips groups with fewer than 4. The "flight>BSL True" check in ISS-T is therefore almost certainly empty. Look for a "skipped" line in `coupling_results.txt`.
2. **The real n is 6, not 7-10.** `block_matrix().dropna()` keeps complete cases. By metadata the ISS-T arm has 6 FLT and 6 GC animals with all six tissues (spleen n=7, skin n=9, different animals missing). LAR has 6 FLT, 8 GC, 9 BSL. The PASS is 6 mice against 6 mice.
3. **The random-axis null is broken.** In `flight_scores`, `rng.choice` sits inside the per-animal loop, so every animal is scored on a different random gene set. No per-animal factor can show up coherently, so this null is close to pure noise and duplicates the permutation test. Even if fixed, random signs average any shared factor to zero. It does not guard against a technical factor.
4. **Library-batch correction did nothing for RR-6.** None of OSD-243..248 has a "library batch" metadata column, so `batch = "NA"` and the correction is a silent no-op. The statement "library-batch correction applied" is false for RR-6.
5. **"Flight ICC > control ICC" is a comparison of two point estimates.** There is no test and no interval. At n=6 vs 6 it is close to a coin flip.
6. **The weight anchor never ran for RR-6.** The code looks for "body weight"; RR-6 has "carcass weight".
7. Minor: the "retained" ratio uses an IEG-excluded axis as its "before"; ICC values are compared across groups with different n; K=100/200/500 are nested gene sets, so agreement across K is not independent confirmation.

### Forking paths

RR-23 was the discovery cohort and came out WEAK, with flight coupling not above ground control. The hypothesis was then rewritten to fit one PASS out of three. RR-23 itself shows that non-specific per-animal coupling exists. Given that, each cohort has roughly an even chance of "flight > GC" by luck, so one PASS in three cohorts is unsurprising. The ISS-T versus LAR contrast has also not been tested as a difference.

### Confounds between ISS-T and LAR (verified from metadata)

| | ISS-T | LAR |
|---|---|---|
| Duration | ~60 days | ~30 days |
| Euthanasia | Ketamine/xylazine, on ISS (FLT) | Isoflurane, on Earth |
| Dissection | From carcass frozen at -80 | Upon euthanasia |
| RIN, skin (median) | 5.4-5.7 | 7.1-8.1 |
| RIN, spleen (median) | 5.4-6.9 | 6.1-6.6 |
| RIN, colon (median) | 6.8-7.3 | 9.6-10 |

"Dissolves after return" is confounded with duration, anaesthetic, and carcass versus fresh dissection. The mice were female C57BL/6NTac aged 36 weeks at launch.

### Artefacts, in priority order, with tests

1. **Carcass weight / adiposity.** ISS-T flight carcasses average 33.9 g (SD 3.0, range 28.8-38.6) against 28.0 g for GC (SD 4.5). The flight axis may largely be a fat or body-mass axis, and per-animal adiposity touches skin, liver, and other organs alike. Test: regress carcass weight out of the scores within group; report Spearman of animal mean score against weight; exclude adipose and lipid genes.
2. **Carcass freeze/thaw degradation.** Cite Lai Polo et al. 2020 (iScience), which showed carcass handling confounds RR RNA-seq. I ran the cheap test on metadata RIN: cross-organ RIN ICC in ISS-T FLT is -0.07 (n=6, p=0.77) and in GC 0.09. RIN is not coupled, which is mildly reassuring, but RIN is a crude proxy. Test: from GeneLab multiQC / RSeQC files, take per-sample gene-body 3' bias, intronic fraction, rRNA %, and mitochondrial fraction; check their cross-organ ICC and regress them out.
3. **Circadian phase / euthanasia order.** On-orbit euthanasia is spread over hours. Clock genes move together in every organ and enter the flight axis if FLT and GC differ in phase. Test: same design as the IEG check, with a clock gene set (Arntl, Per1-3, Nr1d1/2, Dbp, Tef, Npas2, Cry1/2).
4. **Cage.** Rodent Habitat mice are group-housed. With n=6, a difference between two cage sides is enough to produce the ICC. Cage is not in OSDR; request it from the helpdesk and say so in the proposal.
5. **Blood and immune-cell content** (Hba/Hbb, immunoglobulin genes) shared across organs. Test: exclude these genes; check whether the top-K genes overlap across tissues, since one shared program would drive everything.
6. **Sequencing lane / ERCC mix / extraction batch.** Mix 1 and Mix 2 are in the metadata. Tabulate by animal.
7. **A generic animal factor.** Test coupling of within-group PC1 per tissue. If the PCs are coupled as strongly as the flight axis, the flight axis is only a projection of a general per-animal factor.
8. **Implants.** RR-6 was a drug-delivery implant mission, from memory. Verify which animals carried implants.

Replace the random-axis null with fixed gene sets per tissue, matched on expression and variance, signed by the GC-versus-BSL contrast or by the other arm's flight axis.

## 2. Statistical honesty

**What can be claimed.** "In two missions, per-animal responses were correlated across organs (permutation p<0.05 in RR-23, n=9, and in RR-6 ISS-T, n=6). Specificity to flight is unresolved: it exceeded ground control in one cohort and not in the other." Nothing more.

**How to present it.** Call it hypothesis-generating pilot evidence. Report ICC with bootstrap intervals over animals, not PASS/FAIL. Disclose all three cohorts, including the FAIL and the reframing. State n=6. Do not write "dissolves after return".

**Phase 2 design.**
- Pre-register one statistic, one K, the collapse rule for blocks, pairwise-complete ICC (or a mixed model) so n is not thrown away, and a FLT-minus-GC ICC difference tested by bootstrap.
- Run a power simulation. Expect that a single cohort at n=6-9 cannot resolve an ICC difference smaller than about 0.3-0.4. Inference must come from a random-effects meta-analysis of ICC differences across cohorts.
- Cohorts to add: RR-23; both RR-6 arms; RR-1 and RR-3 as far as they link; RRRM-1/RR-8 (liver plus miRNA tissues via GEO mouse IDs; OSD-379 has ISS-T and LAR in the same mission).
- **JAXA MHU-3 (OSD-457) is the best addition.** Source names `MHU3_FL01..` give 6 WT and 6 Nrf2-KO flight animals with matched ground controls, and spleen, liver, thymus, WAT, BAT, cerebrum and temporal bone all at n=6. MHU mice are singly housed, which removes the cage confound. It is live return.

**MHU artificial gravity.** The data exist but are too small to carry the on-orbit claim.
- MHU-1: spleen (OSD-288), thymus (OSD-289), soleus (OSD-714), n=3 each for AG, MG, and GC, linked by `MHU1_AG1..`; plasma cfRNA (OSD-532) n=5-6.
- MHU-2: dorsal and femoral skin (OSD-238/239), liver (OSD-686), thymus (OSD-289), n=3 per group.
- MHU-8 (SpaceX-27): retina, optic nerve, femur.
- All are live return. An ICC on 3 animals is not meaningful. Use them only as a pooled secondary analysis of AG versus MG, not as the decisive control.

No dataset in OSDR can cleanly test "on-orbit only". Say so, and frame the ISS-terminal versus live-return contrast as an exploratory aim.

## 3. Proposal recommendation

**Title.** "Systemic or organ-autonomous? Testing same-animal coupling of spaceflight responses across organs in five rodent missions."

**Core claim.** "It is unknown whether an individual's spaceflight response is coordinated across organs. Pilot analysis of two missions shows significant same-animal cross-organ coupling; whether it is flight-specific, and whether it depends on sampling on orbit versus after return, is unresolved, and we propose a pre-registered multi-mission test."

**Aims.**
1. Estimate cross-organ coupling per mission with technical-factor adjustment (weight, degradation metrics, clock, IEG, batch), then meta-analyse flight versus control.
2. Identify what drives the shared axis: gene programs, carcass or body weight as the phenotype anchor, and which accessible tissue (spleen, thymus, skin) reports it best.
3. Exploratory: sampling context (ISS-terminal versus live return; AG versus MG in MHU) and coherent versus tissue-private variance (the earlier C4 idea).

**Three checks before drafting.**
1. Fix the defects: missing-control auto-pass, random-axis null, pairwise-complete n, and a bootstrap interval for the FLT-minus-GC ICC difference. Re-run all three cohorts. The proposal is viable if ISS-T flight coupling still excludes zero; it does not need to beat GC.
2. Run the carcass-weight and degradation/clock adjustments in RR-6 ISS-T. If coupling falls below half, the story becomes "a body-condition axis", which is still usable but different.
3. Run MHU-3 (OSD-457) WT as an untouched held-out cohort with the frozen pipeline, and report it whatever the result.
