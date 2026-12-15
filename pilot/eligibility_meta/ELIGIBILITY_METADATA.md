# Confirmatory eligibility from public metadata (2026-12-14)

**Source.** OSDR biodata-API metadata CSVs (sample names, groups, tissues, genotype and dissection condition only)
and OSDR file lists. No expression file was opened. Checksums of the metadata CSVs are in `metadata_sha256.txt`.
Scripts: `pin_blocks.py` (the v1 80% rule) and `maxk.py` (the overlap rule adopted in registration v2).
Logs: `pin_blocks_80pct_log.txt`, `maxk_log.txt`.

**Counting.** RNA-seq assay rows only; pooled samples excluded; one animal = one `study.source name`.
Flight = "Space Flight", primary control = "Ground Control" (MHU-3: "Ground control"). Tissues of one organ are merged
into one block, and an animal belongs to the block if it is in at least one member tissue (the same as `block_matrix`
for MUSCLE).

## Finding 1: the v1 80% rule deletes three of the four cohorts

When one tissue was sequenced in more animals than the rest, the 80% rule keeps only that tissue:
- RR-1 keeps EYE (10 flight) and MUSCLE;
- RR-3 keeps EYE (10 flight);
- RR-10 WT keeps KIDNEY (10 flight).

All three end up with fewer than 3 blocks. That rule suited the pilots, where tissue n was balanced. It is replaced
in v2 by an overlap rule.

## Finding 2: the earlier screen overstated RR-3

COHORT_SCREEN.md gave RR-3 as "5 / 5 complete on liver, adrenal, eye, kidney". The animal IDs show this is wrong:

| Tissue | Flight | Ground control |
|---|---|---|
| liver | F1–F6 | G1, G2, G3, G5, G6, G7 |
| adrenal | F1, F3, F4, F7, F8 | G1, G3, G4, G7, G8 |
| eye (OSD-162) | F1–F5 | G1, G2, G4, G5, G7 |
| kidney | F2–F7 | G1–G6 |
| retina (OSD-194) | F6–F10 | G6, G8, G9, G10 |
| heart | F1, F2, F9 | G7, G8 |
| brain | F1, F2, F7 | G7, G8, G9 |

The four-block set has only 2 complete flight animals. The best set is liver, kidney and EYE (eye plus retina),
with 5 flight and 4 control complete animals. RR-3 therefore fails a floor of 5 complete animals per group.

## Finding 3: RR-1 liver accession

- OSD-47 is the RR-1 **CASIS** validation cohort: C57BL/6NTac, 8 months old, source names `RR-1_BSL_M*`.
- OSD-48 is the RR-1 **NASA** validation cohort, the same animals (`RR1_FLT_M*`, `RR1_GC_M*`) as OSD-98–105, 397 and
  419. It has RSEM counts.

OSD-48 is the correct one, carcass samples only (5 flight / 5 control). The overlap rule does not select liver
anyway.

## Finding 4: RR-10 and RR-23 share no animals

No source name is shared between RR-23 (OSD-463, 464, 506, 512, 513, 515, 525, 576, 665, 666, 770) and RR-10
(OSD-462, 563, 564, 612, 667, 899, 900). The prefixes are `RR-23_` and `RR-10_`. They share only the launch and the
vehicle. Whether ground-control housing or processing batches were shared is not recorded in the metadata.

## Result under the v2 overlap rule

The rule takes the largest block set (k ≥ 3) with at least F_min complete animals in flight and in the primary
control. Ties go to the larger minimum, then the larger sum, then alphabetical order.

| Cohort | Blocks | Complete FLT / GC at floor 4 | Eligible at floor 5? | w_flight = (m_F−1)k(k−1) | w_Δ = (min m−1)k(k−1) |
|---|---|---|---|---|---|
| RR-1 | ADRENAL, EYE (OSD-100 + 397), KIDNEY, MUSCLE (OSD-99, 101, 103, 104, 105, 419) | 6 / 5 | yes | 60 (19%) | 48 (16%) |
| RR-3 | EYE (OSD-162 + 194), KIDNEY, LIVER | 5 / 4 | **no** | 24 (8%) | 18 (6%) |
| RR-10 WT | BRAIN (OSD-563 + 564 + 612), KIDNEY, LUNG | 5 / 5 | yes | 24 (8%) | 24 (8%) |
| MHU-3 Nrf2KO | brown fat, cerebrum, liver, spleen, temporal bone, thymus, white fat | 6 / 6 | yes | 210 (66%) | 210 (70%) |

Percentages are shares of the four-cohort pool at floor 4.

- MHU-3 Nrf2KO kidney and mandible have only 3 animals per group and are not selected.
- RR-10 colon has 4 flight animals and cecum is not selected.
- If eye and retina are kept as separate blocks, RR-1 becomes k = 5 at 5 / 5 and RR-3 is ineligible at a floor of 4 or 5 (eligible only at 3, with 4 / 3).

**Consequences:**
- The two independent-mission cohorts (RR-1 and RR-3) carry about 22–27% of the design weight.
- MHU-3 Nrf2KO carries about two-thirds.
- At a floor of 5, RR-3 drops out and the independent pool is RR-1 alone.
