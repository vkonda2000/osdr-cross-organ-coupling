# OSDR cohort screen for confirmatory cohorts (2026-12-13)

**Purpose.** Find unanalysed OSDR rodent cohorts in which several organs were sequenced from the same animals. These are the candidates for the Aim 1 confirmatory test.

**Source.** OSDR public metadata only. No expression data was read.
- The study index comes from `osdr/data/search?type=cgene` (579 studies).
- Per-sample metadata comes from the biodata API.
- Animals are linked across tissues by `study.source name`.

**Inclusion criteria.** Mouse studies with bulk RNA-seq, spaceflight project type, and at least 3 tissues on one launch.

## How to read the counts

- **"Complete" animals** are those present in at least 5 tissues, or at least 3 where marked. They come from source-name linkage alone.
- **Counts are lower bounds.** Studies that name animals inconsistently undercount.
- **Each cohort still has to be confirmed in Phase 2A month 1**, before any expression data is opened:
  - processed count tables exist;
  - the 80% block rule applies;
  - complete-animal n is at least 5 per group.

## Candidates

| Cohort | Launch | Arm(s) | Animals per group linked in ≥5 tissues (FLT / GC) | Tissues with group n ≥ 5 | Notes |
|---|---|---|---|---|---|
| **RRRM-1 (RR-8)** | SpaceX-16 | young (10–12 wk), on-orbit carcass | 5 / 5 (VIV 5) | ~10 | 30 tissue studies; female **BALB/cAnNTac** (catalog.data.gov), so a strain contrast with the C57BL/6 pilots, plus an age contrast. Same mice as Grandke et al. 2026 (miRNA, group-level) |
| RRRM-1 | SpaceX-16 | old (32 wk), on-orbit carcass | 5 / 5 (VIV 5) | ~9–11 | |
| RRRM-1 | SpaceX-16 | young, live return | 6 / 6 (VIV 5) | ~11–12 | |
| RRRM-1 | SpaceX-16 | old, live return | 4 / 4 (≥3 tissues: 5 / 5) | ~2 | marginal |
| **RR-3** | SpaceX-8 | one | ≥3 tissues: 8 / 9; ≥5 tissues: 3 / 2 | 4–5 | 7 tissues (liver, adrenal, kidney, heart, brain, eye, retina); probably 3–4 blocks |
| **RR-1** | SpaceX-4 | carcass | 4 / 5 (≥3 tissues: 6 / 6) | 4 | mostly muscles, so few independent blocks; marginal |
| **RR-10 wild type** | SpaceX-21 | one | 5 / 5 | 6–7 | p21 bone study; p21-null arm poorly linked |
| **MHU-3 Nrf2KO** | (JAXA) | one | 6 / 6 | 7 | same file as the pilot MHU-3 WT; unseen genotype arm (KSQ 02 genetic contrast) |
| RRRM-2 (RR-17) | SpaceX-18 | on-orbit or live return, 2 ages | ≤3 complete | ≤4 | probably ineligible |
| RR-9 (+ JAXA MHU-2) | SpaceX-12 | several | ≥3 tissues: up to 12 FLT; ≥5: 0 | 5–7 | few tissues; MHU-2 μG vs 1G centrifuge arms n=3 (an artificial-gravity contrast, too small) |
| RR-23 extra tissues | SpaceX-21 | — | — | — | OSD-563/564/612/667/899/900 belong to RR-10, not RR-23 |

## Bottom line

Between 5 and 8 confirmatory cohorts are plausible:
- the 3 RRRM-1 arms, plus the old live-return arm if it qualifies;
- RR-3;
- RR-10 wild type;
- MHU-3 Nrf2KO;
- RR-1 (marginal).

Most have n = 5–6, so the per-cohort SD of ΔICC will be at the upper end of the simulated 0.15–0.23. The pooled power statement should use about 6 confirmatory cohorts at n ≈ 5–6, and the MDE should be stated as about 0.25.

## Correction (same day): processed-file check

I checked the file lists through the OSDR files API (metadata only).

**RR-3, RR-10, RR-1 and MHU-3.** All have GeneLab-processed VST and RSEM count tables:
- RR-3: OSD-137, 161, 162, 163, 270, 352.
- RR-10: OSD-462, 563, 564, 612, 667, 899, 900.
- RR-1: OSD-47, 98–105.
- MHU-3: OSD-457 (RSEM only).

**RRRM-1 multi-organ studies (OSD-905 to 926) have NO processed bulk mRNA counts.** Only OSD-379 (liver) does.
- These studies hold raw scRNA-seq and miRNA-seq FASTQ files, often several GB each.
- The cross-organ per-animal linkage counted above comes from these miRNA and scRNA samples, not from bulk mRNA.

**Consequence.** RRRM-1 is usable for the confirmatory test only by one of two routes:
- (a) Reprocess the per-animal miRNA-seq across 13 organs, the Grandke et al. 2026 data, either locally or from processed counts on GEO if they exist (still to check). This is a different modality from the mRNA flight axis.
- (b) Pseudobulk the scRNA. That route probably has too few animals per group: 216 samples over 28 organs is about 8 per organ across all arms.

**Revised confirmatory set with ready counts.**
- RR-3, RR-10 WT and MHU-3 Nrf2KO.
- RR-1 is marginal (muscle-heavy).
- RRRM-1 miRNA is an optional, labelled-separate extension.

With 3–4 cohorts at n ≈ 5–8, the pooled MDE is about 0.3, not 0.25.

## Step-3 widened screen (2026-12-14, metadata only; no expression files opened)
Scope: all 205 mouse transcriptomics studies in the OSDR search (RNA-seq, microarray, miRNA, scRNA), metadata for
203 cached. Animals linked by `study.source name`, then checked per mission (generic names such as "F1" collide
across unrelated studies, so cross-mission links were discarded). Script: scratchpad screen3.py.
Complete animals = present in every block of the best block set; muscles merged into one MUSCLE block.

| Cohort | Mission | Strain/sex | Best blocks | Complete n (FLT / GC) | Counts | Use |
|---|---|---|---|---|---|---|
| RR-1 | SpaceX-4 (2014), independent | C57BL/6J F | adrenal, eye, kidney, retina, MUSCLE (k=5); or liver*, adrenal, retina, MUSCLE (k=4) | 5 / 5 (k=5); 6 / 6 (k=4) | VST+RSEM | confirmatory (upgraded from "marginal") |
| RR-3 | SpaceX-8 (2016), independent | BALB/c F | liver, adrenal, eye, kidney | 5 / 5 (+ basal 5) | VST+RSEM | confirmatory; second strain |
| RR-10 WT | SpaceX-21, same launch as RR-23 | C57BL/6J | 5+ studies | 5 / 5 | VST+RSEM | confirmatory, non-independent |
| MHU-3 Nrf2KO | same mission as MHU-3 WT | C57BL/6 KO | 7 tissues (OSD-457) | 6 / 6 | RSEM | confirmatory, non-independent |
| MHU-8 | SpaceX-27 (JAXA), independent | C57BL/6J M | retina, optic nerve, femur bone (2 of 3 from one eye) | 5-6 per arm: uG, 0.33G and 1G centrifuge in flight, ground | VST/RSEM (bone RSEM only) | secondary only (3 blocks, not independent organs); unique in-flight 1G control |
| SpaceX-12 set (liver, retina, spleen, thymus, brain) | SpaceX-12 | - | liver, spleen, thymus | 5 / 4 | - | too small |
| STS-135 (microarray) | STS-135 | - | skin, cerebellum, liver | <=3 | - | too small |
*RR-1 liver (OSD-48) mixes carcass (6/6) and upon-euthanasia (2/2) dissection: carcass only, or drop liver.
RR-1 brown/white fat (OSD-969/970) have no processed counts.

Result: no usable multi-organ microarray cohort. MHU-1 is not in OSDR (JAXA archive).
Fable feasibility gate (>=4 confirmatory, >=2 from missions independent of the pilots): MET, narrowly.
RR-1 and RR-3 are independent; RR-10 WT and MHU-3 Nrf2KO are not.
Power: 4 cohorts at n ~5-6 -> pooled MDE ~0.31-0.37 (earlier simulation, m=4); report both pools, with the
all-confirmatory pool primary.
RR-1 and RR-3 have NOT been run: keep them untouched until the OSF registration.

### RRRM-1 miRNA: processed counts EXIST on GEO (2026-12-14, metadata only)
GSE294046, "MicroRNAs shape mouse age-independent tissue adaptation to spaceflight via ECM and developmental
pathways": 686 small-RNA samples, 13 solid organs, female BALB/cAnNTac, 3 and 8 months, PubMed 41644562.
Content-matched to Grandke et al. 2026; not yet confirmed by DOI (Nature page needs login).
Supplementary: GSE294046_miRNA_complete_quantification_raw.tsv.gz (1.0 MB, raw counts; NOT downloaded) plus
lncRNA/circRNA/piRNA/tRNA/snoRNA tables. No FASTQ reprocessing needed.
Series-matrix metadata gives `mouse id`, `experiment group` (FL / HGC / VGC x TERM / LAR) and `age`. The 18 ids are
reused across groups, so the animal key is (group, age, mouse id), assumed unique within a cell (consistent with the
earlier OSDR source-name linkage; still to verify against OSD-904..916 source names).
Complete animals at 8 organs: 5 in every flight cell (FL-TERM and FL-LAR, at 3 and 8 months) and 4-5 in control cells.
-> 4 flight strata (on-orbit vs live return x young vs older), each with housed and vivarium ground controls, n~5.
Use: pre-registered secondary "modality-2" stratum (miRNA axis; register a smaller K, e.g. 50, before any look).
It brings BALB/c, age and TERM/LAR contrasts from an independent mission.
GSE295428 = 3.7 GB RAW tar (scRNA), no processed matrix: not used.

### Correction (2026-12-14, eligibility run; metadata only)
See `pilot/eligibility_meta/ELIGIBILITY_METADATA.md`.
- RR-3 "5 / 5 on liver, adrenal, eye, kidney" above is wrong: that set has 2 complete flight animals. The best
  set is EYE (162 + 194), KIDNEY, LIVER at 5 FLT / 4 GC.
- OSD-47 is the RR-1 CASIS cohort (C57BL/6NTac, 8 months), not the NASA cohort. RR-1 liver for the NASA animals is
  OSD-48, which has RSEM counts.
- RR-10 and RR-23 share no source names.
