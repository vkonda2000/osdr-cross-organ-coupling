# LIT_CHECK: RR-23 cross-organ per-animal coupling and flight-induced dispersion

Checked 2026-12-12 using web search and the OSDR API. Labels used below: **[V]** means verified at the source, **[S]** means taken from search snippets only, **[U]** means unverified or inferred.

## 1. Prior work: is our question already answered?

**Short answer: I found no published or preprinted test of per-animal cross-organ coupling, for RR-23 or for any other mouse mission.** The closest prior work is listed below. Every item analyses at group level or covers a single organ.

- **RR-23 datasets [V]** (OSDR search API, term "RR-23"). There are 12 studies. Eleven are RNA-seq: OSD-463 liver, 464 lung, 506 spleen, 512 adrenal, 513 kidney, 515 thymus, 525 cerebellum, 576 tibialis anterior, 665 EDL, 666 quadriceps, 770 soleus. The twelfth is **OSD-465, a fecal metagenome**, which our list does not include and which could add a gut-microbiome layer per animal. None of the studies lists a linked publication in OSDR metadata (`publications: []` for OSD-463 and OSD-576). OSDR's project title is "Effects of Microgravity on Ocular Vascular Hydrodynamics" (Texas A&M PI team). https://osdr.nasa.gov/bio/repo/data/studies/OSD-463
- **RR-23 tibialis anterior preprint [S]**, Preprints.org 202610.0639 (Oct 2026). It is a single-organ RNA-seq analysis of OSD-576 (27 samples) that compares the spaceflight changes with public muscle-wasting datasets. The full text was blocked (403), so its findings are not confirmed. It does not appear to be multi-organ. https://www.preprints.org/manuscript/202610.0639
- **RR-23 eye/retina primary paper [U]: none found.** The mission's stated aim was ocular vascular and lymphatic changes related to SANS (https://www.nasa.gov/ames/space-biosciences/rodent-research-23-spacex-21). A university colloquium abstract mentions blood-retinal barrier hyperpermeability in mice flown for 38.5 days, which is probably RR-23, but I could not find a peer-reviewed version. OSDR holds **no RR-23 eye dataset**. I also found **no RR-23 liver, kidney, adrenal, or other organ-specific paper.** A PubMed or Google Scholar search on the PI and "spaceflight" is still needed.
- **Closest same-animal multi-organ work [V]:** "MiRNAs shape mouse age-independent tissue adaptation to spaceflight via ECM and developmental pathways", *Nat Commun* 17:1387 (2026), doi:10.1038/s41467-026-68737-1. It covers RRRM-1/RR-8 (female BALB/c, 13 organs from the same mice). Its analyses are group-level: per-tissue flight vs control. It does **not** model per-animal cross-organ coupling or inter-individual variability. Cite it as the "same mice, but not per-animal" precedent.
- **Group-level cross-organ links, not per animal:** "Effects of Space Flight on Mouse Liver versus Kidney" (PMC6321533) [S]. An RR-1 liver/quadriceps report links muscle atrophy genes to a liver lipid cluster and proposes hepatokines as mediators [S, source not pinned].
- **Single-sample networks:** npj Microgravity 2024, doi:10.1038/s41526-024-00383-7 [S]. It builds sample-specific gene networks for 591 GeneLab mouse samples. This is individual-level, but it is not reported as cross-organ coupling within animals.
- Other partial overlaps, all [S]: an ML-ensemble preprint on age-dependent responses, doi:10.1101/2025.02.17.638732 (bioRxiv blocked; it is age-group-level). A mitochondrial "tissue-mission context" preprint (Research Square rs-10767893; title only). A strain-dependent kidney study (npj Microgravity 2025, article 465).

**Verdict:** the per-animal cross-organ question looks open. Aim 2 (flight-induced dispersion at gene-set level) also had no direct hit. **Caveat:** search coverage of bioRxiv and medRxiv full text was limited because of 403 errors. Before submission, run a direct bioRxiv search for "spaceflight" combined with "inter-individual" or "heterogeneity".

## 2. Decadal survey KSQ wording [V]

The wording below was verified from the survey text (nationalacademies.org/read/26750, ch. 3) and the NASA BPS Decadal Road Map v1.2, Sept 2025: https://assets.science.nasa.gov/content/dam/science/bps/bps-general/goals/BPS%20Decadal%20Road%20Map.pdf

- **Theme:** "Adapting to Space: Optimizing biological adaptations for surviving and thriving in the space environment."
- **KSQ (Theme 1, Q2; NASA Road Map "KSQ 02"):** "How do genetic diversity and life history influence physiological adaptation to the space environment?"
- Also relevant, KSQ 01: "How does the space environment influence biological mechanisms required for organisms to survive the transitions to and from space, and thrive while off Earth?"
- **Key supporting text in the survey (ch. 3):** "Intrinsic individual variability in biological responses to the space environment, independent of factors like activity level or nutritional input, are consistently observed in many organisms and can even exceed any sex- or age-related differences." Also: "Further research is required to understand how the physical variations that naturally occur between individuals impact the induction of such changes."
- **"Precision Health" is not a decadal KSQ.** It is a **NASA BPS Road Map goal**, with themes Organ-on-a-Chip, Aging & Disease, Synthetic Biology, and Acclimation & Adaptation. The Road Map lists "Integrated physiological systems" and "Systems biology" as emerging science under Precision Health. Frame the proposal as Precision Health goal → KSQ 02.
- **Numbering caveat [U]:** the survey numbers questions within themes. "KSQ 02" is the Road Map's numbering. Do not cite it as "A2".

## 3. Per-animal physiology availability

**OSDR metadata [V]** (from the OSD-463 API, https://osdr.nasa.gov/osdr/data/osd/meta/463):
- **Per-animal RFID** is recorded on every sample, with 26 distinct RFIDs in OSD-463. This is the key that lets samples from different organs be matched to the same animal; the match should be confirmed across all 11 OSDs.
- **"Body Weight upon Euthanasia"** is a per-sample parameter, with values of about 27–36 g.
- **RINe** is a parameter in the assay metadata, and the protocol states "RIN more than 4".
- **Dissection date** is recorded per sample.
- **Major confound:** "Flight, HGC and VGC animals were euthanized and dissected on Jan 14th, 17th or 20th of 2021, respectively." Dissection day is therefore completely aliased with group, and post-return time on Earth differs by group: flight mice returned alive on Jan 13. The design must address this.
- The "ALSDA Subject ID" field holds only 3 values (741/766/767), which look like group-level IDs and not animal-level ones. ALSDA experiment link: `exper/27113`.

**Non-omics data [U]:** OSDR search found **no RR-23 non-omics study**: no organ weights, bone, eye, or behaviour datasets. That includes former ALSDA content, which now lives inside OSDR. Organ weights, dissection order and times, and eye measures may exist in ALSDA experiment 27113 or with the PI team. If they matter, request them from the OSDR helpdesk.

## 4. NASA HRP sources on individual susceptibility

I found **no verbatim gap titled "individual susceptibility" on the current Human Research Roadmap.** That page was not retrieved; check humanresearchroadmap.nasa.gov. The citable items are below.
- HRP cancer-radiation gaps (NTRS 20170000355) [S]: "Understand how genetic and epigenetic factors influence radiation sensitivity"; and "Integrate large 'omics' datasets into next generation cancer risk models…". https://ntrs.nasa.gov/api/citations/20170000355/downloads/20170000355.pdf
- A NASA 2021 presentation lists "Understanding individual radiation susceptibility" and "Pre-screening for Individual Susceptibility" [S, NTRS, document not pinned].
- Schmidt & Goodwin et al., "The Future of Personalized Medicine in Space", *Front Bioeng Biotechnol* 2021, PMID 34966726 / PMC8710508 [S].
- NASA Precision Health white paper (decadal input), NTRS 20210023573 [S]: https://ntrs.nasa.gov/api/citations/20210023573/downloads/Precision_Health_decadal_EXPORT_v3.docx.pdf
- SANS individual susceptibility (one-carbon genotype): Zwart et al., *FASEB J* 2016, doi:10.1096/fj.15-275073 [U, from memory; verify]. This ties directly to RR-23's ocular aim.

## 5. Methodological precedents outside spaceflight

1. **Oh et al. 2023, *Nature*, "Organ aging signatures in the plasma proteome track health and disease"**, doi:10.1038/s41586-023-06802-1 [V]. Organ age gaps in 11 organs. It reports that "the majority of variance in one organ age gap is not explained by others". This is the direct coupled-vs-autonomous analogue.
2. **Tian et al. 2023, *Nat Med*, "Heterogeneous aging across multiple organ systems…"**, doi:10.1038/s41591-023-02296-6 [V]. Cross-organ age correlations within individuals in UK Biobank.
3. **Seldin et al. 2018, *Cell Metab*, "A Strategy for Discovery of Endocrine Interactions…"** (cross-tissue per-mouse gene correlation, HMDP), doi:10.1016/j.cmet.2018.03.015 [S, DOI from repository copy].
4. **MOFA:** Argelaguet et al. 2018, *Mol Syst Biol*, doi:10.15252/msb.20178124; **MOFA+**, *Genome Biol* 2020, doi:10.1186/s13059-020-02015-1 [U, from memory]. Latent factors shared across views, used here with organs as views and animals as samples.
5. **Schaum et al. 2020, *Nature*, "Ageing hallmarks exhibit organ-specific temporal signatures"** (17 mouse organs, bulk RNA-seq), doi:10.1038/s41586-020-2499-y [U, from memory].

## 6. Update, 2026-12-13

These are Neon's suggestions plus my own search. Each was checked by web search, so most entries are **[S]**.

**MOFA+ DOI [V].** 10.1186/s13059-020-02015-1 (*Genome Biol* 21:111, 2020; PMID 32393329). This clears the [U] tag on item 4 of §5.

**Prior work, still group-level or within-tissue.** None of these tests per-animal cross-organ coupling, so "To our knowledge…" still holds.
- **Sakharkar et al., "Systemic Genome Correlation Loss as a Central Characteristic of Spaceflight"**, bioRxiv doi:10.1101/2024.01.24.577100 [S].
  - It reports loss of gene–gene correlation as a universal spaceflight biosignature across tissues.
  - That correlation is *within a tissue, across genes*. Ours is *within an animal, across organs*.
  - It is the closest "systemic" framing, so cite it and draw that distinction. The species and tissues covered are unverified: read the full text.
- **"A Comprehensive DNA Methylome BodyMap across 12 Organs/Tissues from Spaceflight Mice"**, preprint doi:10.64898/2026.07.08.737015 (July 2026) [S].
  - It uses RRBS on 12 organs at 3 time points, plus RNA-seq on 5 organs.
  - It reports few differentially methylated CpGs, and those were highly tissue-specific.
  - Its analysis is group-level. Cite it as the tissue-specificity counterpoint.
- **GSE295428**, scRNA-seq: 216 samples from 28 organs at 3 and 8 months ("Spaceflight induces systemic effects on extracellular matrix and immune system in different age-stages") [S].
  - Linking it to RRRM-1 is **my inference**: the ages match, and Grandke et al. 2026 cite matching single-cell data. Confirm it on the GEO series page.
  - It could support Aim 2 cell-type attribution.

**Directly relevant to our confound map [S].** Choi et al., "RNAseq analysis of rodent spaceflight experiments is confounded by sample collection techniques", bioRxiv doi:10.1101/2020.10.23.352658 (later *iScience* 2020; verify).
- It is the published precedent for our carcass versus fresh-dissection concern in RR-6 ISS-T vs LAR.
- **Cite it in 1.2 Interpretation.**

**RRRM-1 strain [S].** catalog.data.gov gives 40 female **BALB/cAnNTac** mice, 20 aged 10–12 weeks and 20 aged 32 weeks.
- That is a different strain from the C57BL/6 pilot cohorts, which gives a real genetic contrast for KSQ 02.
- Update COHORT_SCREEN and the draft.

**Not verified: "Oct 2026 PLOS ONE OSD-576 / RR-23 papers".** No PLOS ONE article was found.
- The only RR-23 tibialis anterior item is still the Preprints.org 202610.0639 preprint (§1). It cites the data as GLDS-570, the GeneLab identifier, which corresponds to OSD-576.
- **Do not cite a PLOS ONE paper** unless someone produces a DOI.

**Also surfaced: "A systematic OSDR census replaced targeted dataset selection"** (Research Square rs-10767893) [S, title only].
- §1 listed this item with a different, mitochondrial title. Read it: an OSDR-wide census could overlap our cohort screen.

## Open items before citing

- Verify the [U] DOIs.
- Get the TA preprint's full text.
- Search for an RR-23 eye paper by PI name.
- Confirm that RFIDs match across all 11 OSDs.
- Request ALSDA experiment 27113 non-omics data.

### 6b. rs-10767893 resolved (2026-12-13, via Europe PMC PPR1303102; Research Square page renders title only)
Ganti S. 2026 (posted 2026-08-22), "Mitochondrial transcriptomic responses to real spaceflight vary across mouse
tissue-mission contexts", Research Square, doi:10.21203/rs.3.rs-10767893/v1, CC BY. [V] metadata, abstract only.
Retrospective OSDR census of mouse flight bulk RNA-seq (146 screened, 26 kept, 447 samples, 17 mission-tissue
estimates); OXPHOS random-effects meta per tissue (liver/muscle/retina CIs include zero); repeated tissues from the
same animal AVERAGED (de-duplication only). No per-animal cross-organ coupling, no animal-ID census, no flight-vs-ground
dispersion. NOT prior art for our question. Useful to cite: (a) mission-tissue heterogeneity at group level,
(b) group-level results sensitive to a single ground control (motivates our leave-one-animal-out + equal-n design).
Earlier note calling it "A systematic OSDR census..." was a paraphrase; use the real title.
