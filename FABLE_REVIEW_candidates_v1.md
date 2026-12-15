# Fable review — CANDIDATES_v1 (2026-12-12)

**VERDICT: GO-WITH C1 (modified) — C4 folded in as Aim 2; C2 as written is dead; do NOT sell it as "C1+C2".**

Method: read CANDIDATES_v1/README, pulled sample metadata for 43 OSD studies from the OSDR biodata API, checked two GEO sample records, ~10 web searches for prior work. Novelty statements are "not found in these searches", not proof of absence.

## Factual errors in CANDIDATES_v1 to fix first
1. **RR-8 "scRNA in 15 tissues" is n=2 per age x flight cell** (OSD-918/919/920/923/924: 8 samples each; OSD-926: 7). GEO records show pooled libraries ("Pool 3"). Useless for any inter-individual or same-animal analysis.
2. **RR-8 is "young vs middle-aged", not old**: 3 vs 8 months (10-12 wk vs 32 wk at launch). "Aging" claims will be attacked.
3. **RR-8 linkage**: OSDR names are GSM ids, but GEO carries `mouse id` + group (e.g. GSM8897229 = "Liver, VGC, LAR, Mouse 11"). So the 13 miRNA tissues ARE linkable via GEO; the scRNA is not meaningfully. Whether these ids map to OSD-379 liver RNA-seq names (`RR8_LVR_..._OLD_BI1`) is unverified.
4. **OSD-667/899/900 (and 462, 563, 564, 612) are RR-10, not RR-23**: female B6;129 WT vs p21-null, n=4-5 per cell. Not a "genotype arm of RR-23" and not natural strain variation.
5. **Mouse plasma data for C2 do not support it**: OSD-336 is hindlimb-unloading + radiation serum miRNA (no flight); OSD-342 plasma proteome is n=1 per condition; OSD-532 is n=5-6 with no same-animal organs.
6. RR-23 "cecum/colon/spatial brain" are RR-10. RR-23 itself = 11 bulk RNA-seq tissues + fecal metagenome (OSD-465).

## Verified n (unique animals)
- **RR-23** (male C57BL/6J, 38 d, live return), OSD-463/464/506/512/513/515/525/576/665/666/770: **9 FLT, 9 GC, 9 VIV animals; all 9 FLT present in all 11 tissues** (GC 8/9 and VIV 8/9 complete). The "10-12 per group" in the tables are technical replicates (e.g. liver F7 x2, F8 x3). True n = 9.
- RR-8/RRRM-1 liver OSD-379: 7-10 per cell across age x flight x (ISS-terminal vs LAR). Mammary OSD-511: 5 FLT per age. miRNA: liver 5-7, spleen 3-5, brain 2-4 per cell.
- RR-6 liver OSD-245: 9-10 per cell (also spleen/thymus/colon/lung/skin OSD-243..248; same-animal linkage not verified). RR-1 NASA liver OSD-48: 6 FLT/6 GC (+eye, muscles). RR-10 WT: 4-5.
- I4: 4 crew x 6-7 timepoints (OSD-569/570/571/575). OSD-903/943 returned no metadata from the API — unverified.

## Candidates

**C1 — cross-organ coherence / responders. Novelty: GOOD. Score ~74/100 (N 23/30, M 14/20, R 13/20, F 16/20, Rep 8/10).**
Closest prior work: single-sample networks over 591 GeneLab mice (npj Microgravity 2024, s41526-024-00383-7) — per-animal, but per-dataset and not cross-tissue within animal; Hammond 2018 liver-vs-kidney pathway concordance (group level, IJMS 19:4106); GeneLab multi-tissue meta-analyses (group means); the RR-8 miRNA atlas (Nat Commun 2026, s41467-026-68737-1; variance partitioning by factor, not animal-level coupling). I found no RR-23 integrated multi-organ paper and nothing testing same-animal cross-organ coupling. Data: verified, complete 9x11 block. Main threat: **a shared per-animal technical factor** (dissection order, time since euthanasia, circadian phase, RIN, library batch, cage) produces cross-tissue correlation with no biology. Second: 4 of 11 tissues are hindlimb muscles — pseudo-replication of "organs". Third: inbred, same-sex, same-age mice, so variation is non-genetic; "precision health" translation must be argued, not assumed.

**C2 — blood window, cross-species. Novelty fine, feasibility FATAL. ~50.**
No OSDR mouse dataset has blood + organs in the same animals at n>2. Human side n=4, heavily mined (SOMA package, Nature 2024; I4 single-cell paper already cross-checked against 817 GeneLab mouse transcriptomes). Keep only as a spleen/thymus "accessible immune proxy" sub-question inside C1.

**C3 — age x flight. Novelty WEAK. ~52.**
The data generators' main result is already "age-independent adaptation" (Nat Commun 2026 miRNA atlas; companion scRNA GSE295428; bioRxiv 2025.11.12.688138 bone-marrow accelerated ageing). Only OSD-379 liver (7-10 per cell) is decently powered; that is one tissue, and 8 months is not old.

**C4 — variance not mean. Novelty GOOD, rigor is the problem. ~66 standalone.**
No spaceflight dispersion/de-canalization paper found (closest: Overbey thesis section on natural variation vs flight perturbation; 2016 astronaut blood pilot noting individual variability). At n=5-10 a per-gene variance test has almost no power (variance-ratio CI at n=9 spans roughly 0.25-4x); only gene-set-level and cross-mission meta-analysis is viable. Flight vs ground differ systematically in handling (carcass freezing, on-orbit dissection, live return), which inflates variance for non-biological reasons. Good as Aim 2, where the paired design helps: variance that is coherent across organs within an animal is biological, incoherent variance is likelier noise.

**C5 — genotype x flight. Novelty WEAK, confounded. ~45.**
Strain is fully confounded with mission/age/duration; published already (C57BL/6J vs BALB/c kidney, RR-1 vs RR-3; GeneLab multi-omics "C57BL/6 more responsive"). The only within-mission genotype contrast is p21-null — a knockout, not astronaut-like variation. OSD-366 (GCR DNA-damage GWAS across strains) is the only true genetic-diversity dataset; it is a different project.

**C6 — epigenetic clocks. Novelty WEAK. ~45.**
Human side published (Twins, I4/SOMA). Mouse side: OSD-793 RRBS skin is 3-5 per cell; RR-1 WGBS n~5-6; mouse clocks are tissue- and platform-specific and transfer poorly to low-coverage RRBS. High chance of an uninterpretable null.

**C7 — baseline predicts radiation response. ~40.**
You have not identified one dataset with within-individual baseline plus outcome. Unscoped; drop.

**My ranking: C1 > C4 > C3 > C2 > C5 ~ C6 > C7.** Yours put C2 second; it should be near the bottom on feasibility.

## Recommended proposal

**Title idea:** "Systemic or organ-autonomous? Individual-level coupling of spaceflight responses across 11 organs of the same mice."

**Question.** In genetically identical mice of the same sex and age, does an animal that responds strongly to spaceflight in one organ respond strongly in others (a body-wide susceptibility axis), or do organs respond independently? And is flight-induced between-animal variance concentrated in that shared axis? Either answer is publishable: a shared axis implies one accessible tissue can report whole-body status; independence implies organ-specific monitoring is unavoidable.

**Decadal mapping.** Thriving in Space, Adapting to Space theme: "How do genetic diversity and life history influence physiological adaptation to the space environment?" (verify exact wording in Table 4-1 before quoting). Pitch: isogenic mice give a floor on non-genetic individuality — if identical animals still diverge coherently, individual risk cannot be predicted from genotype alone.

**Data.** Discovery: RR-23, OSD-463, 464, 506, 512, 513, 515, 525, 576, 665, 666, 770 (GeneLab processed counts; collapse technical replicates). Replication: RR-6 OSD-243..248 (verify same-animal ids first), RR-1 NASA OSD-48/100/101/104, RR-8 OSD-379 + OSD-511 + miRNA OSD-904..916 via GEO mouse ids, RR-10 WT arms. Exploratory only: I4 OSD-569/570/575 — do crew rank consistently across blood modalities.

**Analysis sketch.**
1. Per tissue, flight axis estimated leave-one-animal-out (the held-out animal is removed from ALL tissues when the axes are fitted); score each animal.
2. Primary pre-registered statistic: animal-level ICC of flight-response scores across organ blocks (the four muscles collapsed to one block), tested by permuting animal identity within group independently per tissue.
3. **Specificity control, the crux:** the same ICC in GC and VIV animals, and along random/housekeeping axes in FLT. Claim a flight susceptibility axis only if FLT coupling along the flight axis exceeds both. Regress out RIN, library batch, dissection order if obtainable.
4. Unsupervised cross-check with multi-view factor analysis (MOFA-type); report which tissue loads best (spleen/thymus as accessible proxy).
5. Aim 2 (C4): gene-set-level variance ratio FLT vs GC per tissue, random-effects meta-analysis across missions; partition excess variance into cross-organ-coherent vs tissue-private.
6. Replication of ICC sign and magnitude in independent missions; everything scripted, CPU-scale — GPUs are not needed, which helps feasibility and the no-hosted-LLM data rule.

**Power (to be confirmed by simulation in the proposal).** n=9 FLT. A single tissue-pair correlation has 80% power only for |r| >= ~0.8 — do not make pairwise claims. The pooled animal-level ICC over ~8 organ blocks x 9 animals (F with ~8 and ~56-80 df) reaches 80% power at roughly ICC 0.15-0.2. The FLT-vs-GC difference in ICC is much weaker (9 vs 9): expect to detect only large differences — say so, and lean on replication across missions.

**Top 3 risks.**
1. **Technical per-animal factor masquerading as biology.** If dissection order/RIN/batch metadata are not obtainable per animal, the FLT-vs-control and flight-axis-vs-random-axis contrasts are the only defence. Check metadata availability before the midpoint draft.
2. **Replication cohorts may not link or may be too small** (RR-6 linkage unverified; RR-8 miRNA 3-7 per cell; RR-1 n=6). A discovery-only result on 9 mice scores poorly on rigor.
3. **Relevance pushback:** inbred male mice, live return (readaptation mixed into the signal), no per-animal physiology in OSDR for RR-23 that I could find. Without a phenotype anchor the "susceptibility" axis is purely transcriptomic; look in ALSDA for RR-23 body/organ weights or ocular measures, and state the limitation plainly.

**Before writing:** (a) run the ICC on RR-23 now — it is a day of work and tells you whether there is a proposal; preliminary evidence would lift feasibility and rigor scores; (b) verify RR-6/RR-1 animal ids; (c) search bioRxiv once more for an RR-23 multi-organ paper.

## Sources
- npj Microgravity 2024 single-sample networks: https://www.nature.com/articles/s41526-024-00383-7
- RR-8 miRNA atlas, Nat Commun 2026: https://pmc.ncbi.nlm.nih.gov/articles/PMC12876965
- RR-8 scRNA dataset GSE295428: https://www.omicsdi.org/dataset/geo/GSE295428
- Bone marrow scRNA young/old flight preprint: https://www.biorxiv.org/content/10.1101/2025.11.12.688138.full.pdf
- Hammond 2018 liver vs kidney: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6321533/
- I4 single-cell multi-ome: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11166952/
- SOMA overview: https://pmc.ncbi.nlm.nih.gov/articles/pmid/38862516
- Strain comparison kidney: https://pmc.ncbi.nlm.nih.gov/articles/PMC7870178
- Astronaut blood variability pilot: https://www.nature.com/articles/npjmgrav201639
- Thriving in Space Table 4-1: https://www.nationalacademies.org/read/26750/chapter/6
