# Precision Health — candidate research questions v1 (2026-12-12)

Inputs: OSDR search API (579 studies; ~350 mouse/human/rat). Compute: owner's RTX 5090 (32 GB) + 5080 (16 GB), local only.
Key data fact verified: Rodent Research sample names carry a stable animal ID across tissue studies
(e.g. RR23_LVR_FLT_F1 in OSD-463 liver, RR23_SPL_FLT_F1 in OSD-506 spleen) -> same-animal multi-organ matrices.
Main multi-tissue missions in OSDR:
- RR-23 (SpaceX-21): kidney, liver, lung, spleen, adrenal, thymus, cerebellum, TA/EDL/quad/soleus, colon, cecum, spatial brain (OSD-462..900).
- RR-8 (SpaceX-16): YOUNG vs OLD mice; miRNA in 13 tissues (OSD-904..916) + scRNA in 15 tissues incl. blood, bone marrow, eye, heart, brain (OSD-918..933) + liver/mammary RNA-seq.
- RR-1 (SpaceX-4), RR-6/RR-9 (SpaceX-12 etc.): liver, muscle, retina, spleen, thymus, skin, methylation.
Human: Inspiration4 (OSD-569..575, 630, 687: blood CBC, PBMC scRNA, plasma proteomics, T-cell chromatin), AX-1 (OSD-903/943 whole-blood RNA + methylation), Ax-3, plus older crew blood arrays.

Rubric: novelty 30, mission relevance 20, rigor 20, feasibility 20, reproducibility 10.
"Not useful": re-running one published analysis; benchmarking without a finding.

## C1. Do spaceflight "responders" exist? Inter-individual coherence of organ responses in the same mouse
Q: Within flight animals, is an animal's deviation from ground controls in one organ predictive of its deviation in other organs
(a latent per-animal "spaceflight susceptibility" factor), or are organ responses independent?
Data: RR-23 same-animal multi-organ RNA-seq (10+ tissues, ~10 FLT animals), RR-8 young/old multi-tissue, RR-1 as replication.
Method: per-animal per-organ response scores (projection onto organ-specific flight signature from leave-one-animal-out),
multi-view factor analysis (MOFA-style), permutation null preserving group labels; replication across missions.
Precision angle: if a shared factor exists, which accessible tissue (blood/spleen/plasma) tracks it -> minimally invasive monitoring.
Risk: n~10 per group per mission; batch/dissection order confounds (dissection condition is a factor in RR-8).

## C2. Blood as a window: a cross-species blood readout of organ-level spaceflight damage
Q: Can a blood/plasma signature measured in the SAME animal predict its organ-level response (liver lipid, muscle atrophy, retina), and
does the mouse-derived blood signature move in human crew blood (Inspiration4 PBMC scRNA, AX-1 whole blood, plasma proteome)?
Data: RR-8 blood scRNA (OSD-918) + same-animal organ data; mouse plasma (OSD-336 miRNA, OSD-342 protein, OSD-532 RNA);
human I4/AX-1 longitudinal blood.
Precision angle: per-astronaut biomarker panel; longitudinal within-person trajectories in human data (pre/in/post).
Risk: same-animal linkage for RR-8 uses GSM ids — must confirm animal IDs in metadata; human n=4 per mission.

## C3. Age as a modifier: does older age amplify or blunt spaceflight responses, organ by organ? (RR-8)
Q: Age x flight interaction per organ and cell type; is old-age response a "accelerated aging" mimic or distinct?
Data: RR-8 young/old across 13 miRNA tissues + 15 scRNA tissues.
Risk: partly published by the RR-8 teams (need novelty check); interaction power is low.

## C4. Variance, not mean: does spaceflight increase inter-individual heterogeneity (dispersion) of gene expression?
Q: Mean-vs-dispersion modelling across all OSDR mouse flight datasets (GeneLab processed counts): which genes/pathways show
increased between-animal variance in flight (de-canalization) — i.e. where individual risk diverges?
Data: GeneLab processed counts, ~50+ mouse flight RNA-seq datasets, harmonized pipeline.
Method: double GLM / DESeq-style dispersion tests, meta-analysis across missions with random effects.
Precision angle: genes with high flight-induced variability = candidate individual-risk markers; check which also vary between I4 crew.
Risk: dispersion is noisy at n~5-10; strong technical-variance confounding; needs careful nulls.

## C5. Genotype x spaceflight: strain/sex differences as a model of astronaut-to-astronaut variation
Q: Across missions with different strains (C57BL/6J, BALB/c) and sexes, how much of the flight response is genotype-specific,
and do the genotype-dependent genes overlap known human eQTL/GWAS loci (individual genetic risk)?
Data: OSDR mouse studies with strain/sex factors; RR-23 genotype arms (colon/cecum/lung OSD-667/899/900); GTEx eQTL (public).
Risk: strain and mission confounded across studies.

## C6. Epigenetic aging clocks across species in flight
Q: Mouse methylation clocks (RR-1 WGBS, RR-8 RRBS skin) vs human (AX-1, I4) — does flight accelerate biological age, which tissues,
and does it reverse post-flight?
Risk: human side published (I4 / Twins). Novelty likely weak unless cross-species tissue mapping is new.

## C7. Radiation sensitivity prediction from baseline state (ground radiation studies)
Q: Using ground HZE/GCR-simulation studies with baseline + post-exposure data, can pre-exposure profiles predict individual
radiation response?  Risk: few datasets with within-individual baseline.

## Initial ranking (mine, before review)
C1 > C2 > C4 > C5 > C3 > C6 > C7.
C1+C2 can be combined: "latent per-animal susceptibility factor, and its blood readout, translated to crew".
