# §6 permitted loader fix (sample-name mapping)

Registration: 10.17605/OSF.IO/684TA (OSF_REGISTRATION_v2_1.md, §3.3 "Header check", §6 "Permitted fixes after unblinding").
Made after registration and before any statistic was computed.

## What Step 1 found

Step 1 ran with the registered `confirm.py`:
- sha256 e5c384c3ce87e1e850b58b958e8922e36ddbba69627f05961a40f21eb33db183;
- log created 2026-12-14T19:01:13 and kept as `pilot/eligibility_logs/eligibility_log_frozen_e5c384c3.json`, sha256 41f9ab5ac0c69f3d16bb80a1fc4e0351d3637f9a6a9c30f699a320c18931b954.

RR-1, RR-3 and MHU-3 Nrf2KO matched §3.1.

RR-10 WT did not. All 49 columns of the OSD-462 kidney count table, `GLDS-462_rna_seq_RSEM_Unnormalized_Counts_rRNArm_totRNA_GLbulkRNAseq.csv` (sha256 ca487dad…44ee), were unmatched. The cause is that the headers carry the library tag "_totRNA" and the OSDR sample names do not:

| Count-table header | OSDR sample name |
|---|---|
| `RR10_KDN_WT_FLT_F3_totRNA` | `RR10_KDN_WT_FLT_F3` |
| `RR10_KDN_WT_BSL_B1_totRNA_techrep1` | `RR10_KDN_WT_BSL_B1_techrep1` |

With the kidney block lost, RR-10 WT was ineligible (k = 0). Under §3.3 this is a loader error, to be fixed before the eligibility rule is re-applied.

## The fix

The fix is in `confirm.py` only. New sha256: be0eaee995d258bb197542b85fed2cdc4b8ad600d87c89bcb8da99e44f988175. Lines changed, by line number in the new file:

1. **Lines 43–75:** `header_alias` and `fetch_meta_aliased`. These wrap `coupling_v6.fetch_meta` so that each metadata row gets a second index entry, with "_totRNA" inserted before any "_techrepN" suffix. The second entry is skipped if that name already exists.
2. **Lines 388–399:** `keys_from_headers` also logs `n_matched_via_lib_tag`.
3. **Lines 881–935:** six selftest checks:
   - the alias rule;
   - tagged headers in the Step-1 header check;
   - tagged headers in `load_cohort`;
   - the OSD-462 shape: untagged animal plus tagged techreps, which gives one animal from three averaged columns;
   - an existing tagged name is not overwritten;
   - untagged OSDs are unchanged.

What did not change:
- `coupling_v6.py` (sha256 a54e6ffa…3164);
- every function used in §4–§5;
- values, rows, normalisation and technical-replicate averaging;
- `--check-metadata`, which reads the metadata CSV directly.

## Checks

- **Mapping.** It is one-to-one for all 49 columns: 41 animals, with technical replicates mapped to their own rows and averaged as registered. No other accession has a column matched through the tag.
- **Selftests.** Both pass with the fixed code:
  - `pilot/selftest/confirm_selftest_v211.txt`, sha256 9b4d56f78a937bfff39ca78744dbc655b108c20f534fcc4b7230372c2668fcef;
  - `pilot/selftest/confirm_selftest_e2e_v211.txt`, sha256 71344acc…e2d6fd.
- **Headers-only dry check** with the fix, on the downloaded files: all four cohorts are eligible and match §3.1. RR-10 WT has blocks BRAIN, KIDNEY and LUNG, with 5 / 5 complete animals.
- **Independent review (Fable diff check).** Verdict ACCEPT. It confirmed the change is a permitted §6 sample-name mapping fix, not a deviation, and that every OSD-462 header maps to the correct sample.

## Procedure and outcome

- **Step 1 rerun.** Step 1 is rerun with the new hash; the timestamp and log sha256 are recorded below. Both eligibility logs are kept and reported.
- **No Step 2 under the registered hash.** Its Step 2 stops on unmatched columns, by the registered rule, and `--accept-header-blocks` was not used.
- **Primary run.** The primary run is the single Step 2 run with the fixed hash.
- **Disclosure, independent of the fix.** OSD-462 metadata lists several assays per sample, and the registered loader takes the first-listed row. So RIN, weight and library batch are incomplete for kidney, and the affected RR-10 adjustment variants may be N/E (§6). They do not enter the §2 decision.

## Step 1 rerun (fixed hash)

- Log: `pilot/eligibility_logs/eligibility_log_be0eaee9.json`
- created: 2026-12-14T19:16:17 (local); `confirm_sha256` in the log = be0eaee9…8175 (the fixed code); `v6_sha256` = a54e6ffa…
- sha256: bbbd6c2da6efabd16417a40adfe51bad8fba84428d367ba25193f04488ccd104
- Result: all four cohorts eligible and matching §3.1, with 0 unmatched columns. RR-10 WT has BRAIN, KIDNEY, LUNG at 5 / 5, and all 49 OSD-462 columns are matched via the tag. Primary critical value c = 0.0342, as registered.
- `--check-metadata` was rerun with the fixed code just before this: MATCH for all four cohorts.
- Order note: the fixed `confirm.py` was committed just after this Step-1 rerun, not before it. The log records the code hash, and that hash equals the committed file. Step 2 had not been run at the time of the commit.

# Second §6 loader fix (file format): empty library-batch field

## What crashed

Step 2 with the fixed hash be0eaee9…8175 (2026-12-14) crashed in phase 1 (loading):
- It stopped before any statistic was computed and before any results file was written. Its stdout is kept as `pilot/results/step2_stdout.txt`.
- Error: an IndexError at `coupling_v6.load_cohort` line 175. The code calls `.mode().iloc[0]` on a library-batch series that is entirely empty.

Cause: OSDR metadata lists several assays per sample, and the registered loader keeps the first-listed row. For some samples that row is a non-sequencing assay with an empty library-batch field:
- OSD-352: RR-3 brain, 5 of 6 animals. Brain is not a kept block.
- OSD-462: RR-10 kidney, 26 of 41 animals.

The registered hash e5c384c3 has the same crash at OSD-352. There is therefore no frozen-hash Step 2 result.

## The fix

The fix is in `confirm.py` only, in the `fetch_meta` wrapper: 10 lines of code and comment, plus 1 selftest, 28 lines added in all. An empty library-batch value is written as "NA". That is the value v6 itself assigns when an accession has no batch column. No other value, row or column changes. No animal has a partly empty batch, and no recorded batch value is "NA".

What did not change:
- `coupling_v6.py` (a54e6ffa…3164);
- every function used in §4–§5;
- the (tissue, group, animal) keys, the count data, the normalisation, and the block matrices that enter §2.

Covariates are used only in the descriptive adjustment battery (§5.2), which has its own random generator.

New `confirm.py` sha256: ec57ed07874c89ec6c70c2d72f2a28ffe427d25b1252ccb87636aa1ab5103f57.

Selftests, both PASSED:
- `pilot/selftest/confirm_selftest_v212.txt`, sha256 1acd52c422bb269df9aec879efaf28ef78adc3bc3ba98102766e7b72a081f25d;
- `pilot/selftest/confirm_selftest_e2e_v212.txt`, sha256 71344accb762ac0bfe1f0bd9447ea2e2c00b18a9fe50771e2207d4efe1e2d6fd.

A load-only check with the real data (no statistics computed) found that all four cohorts load and the kept tissues equal the eligibility log.

## Reading fixed before Step 2 is run (written blind)

**RR-10 WT `adj_batch` is reported as N/E.** §6: "covariates missing for part of a tissue make that variant N/E".
- v6 treats "NA" as missing only when the whole tissue is NA. In OSD-462 it becomes an indicator level.
- The code will therefore print a verdict for `adj_batch` in which flight kidney scores are regressed on "batch field empty" (8 of 10 flight animals). That is not a batch adjustment.
- The code's line is shown verbatim and labelled "missing-field indicator, not read".
- A `material_confound` flag on it is not called a confound. If one occurs, the pooled estimate without RR-10 WT is still given, labelled descriptive.

**Patterns known in advance** from metadata and group sizes (no count data). These are reported as the registered code gives them:
- In RR-10 WT every other adjustment variant is N/E. OSD-612 has 4 flight animals, and weight and RIN are partly missing in OSD-462. This includes `adj_genpc1`, so evidence on a transcriptome-wide factor comes from MHU-3 Nrf2KO only.
- In RR-3, `adj_weight` is estimable (OSD-194 has no weight field).
- `adj_batch` is N/A in RR-1 and RR-3.
- The v6 stdout line "complete animals" is an unmerged intersection (for example, RR-3 shows 0). It is not the registered n.

## Alternative not taken

Selecting the RNA-seq assay row per sample. It also removes the crash and leaves all sample keys identical. But it changes RIN, weight and batch values in other accessions, which is more than a crash fix. It may be run afterwards, labelled exploratory.

## Independent review (Fable)

**Verdict: FIX-FIRST, then accept.** Both must-fixes were applied before the commit:
- this pre-committed reading;
- a corrected code comment.

The review ran the fixed pipeline end to end on random counts, using the real headers, metadata and QC tables (no real count value was read). There was no further crash.

## QC tables

The QC tables were pre-fetched with the pipeline's own downloader (`qc_check.fetch_qc`) on 2026-12-14. Their sha256 values are in `pilot/eligibility_logs/qc_prefetch_sha256.txt`.

Six RR-10 tables (OSD-563, 564, 612, 667, 899, 900) are stored under GLDS numbers that the cache lookup does not match. Step 2 downloads those six again; the recorded hashes allow them to be checked.

## Procedure

1. Commit the code, the selftests, the Step-2 crash stdout and this note.
2. Move `results/eligibility_log.json` aside.
3. Rerun Step 1 (the third log; all three are kept).
4. Commit the log.
5. Run Step 2 once. That run is the primary run and decides the §2 outcome.

## Step 1 rerun (second fix)

- Log: `pilot/eligibility_logs/eligibility_log_ec57ed07.json`
- created: 2026-12-14T19:38:03 (local); `confirm_sha256` in the log = ec57ed07…3f57 (the final code)
- sha256: 764e193d1ba2700c9b0f157aff8e6fc6275cd84e7ecaa9283a4cf3775736e86e
- Result: all four cohorts eligible and matching §3.1, with 0 unmatched columns; primary critical value c = 0.0342, as registered. `--check-metadata` was rerun just before: MATCH for all four.
- Order note: as with the first fix, this Step-1 rerun ran just before the commit of the fixed code. The log records the code hash, which equals the committed file. Step 2 was not run until after the commit.
