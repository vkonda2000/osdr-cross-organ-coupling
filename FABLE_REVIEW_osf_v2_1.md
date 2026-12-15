# Fable re-review: OSF_REGISTRATION_v2_1.md, pilot/confirm.py, pilot/ocsim.py (2026-12-14)

**VERDICT: FIX-FIRST (minor).**

The v2 blockers are fixed. The NaN path is gone, the H1b/H1c split is gone, the decision tests have their own
random stream, and Step 2 checks the design and the file checksums. The §7 table matches the 1,000-replicate log
to every digit, and the weight shares and c = 0.0342 reproduce.

Four small items still stand between this draft and filing. Three are places where the registered text promises
something the code does not do, and one is a set of text corrections. None touches `decide`, the permutation tests,
the weights or c, so **the §7 simulation does not need to be rerun**. Estimated effort: one to two hours, then
freeze the hash. A full third review is not needed; a diff check of the four items is enough.

**What I did.**
- Read the v2 review, the v2.1 text (diffed against v2), `confirm.py`, `ocsim.py`, both logs,
  `export_membership.py`, `membership.json`, `ELIGIBILITY_METADATA.md`, and the parts of `coupling_v6.py` that
  `confirm.py` calls.
- Verified hashes: `coupling_v6.py` = `a54e6ffa…` (unchanged); `confirm.py` as reviewed = `45d6f0f5…3d3263`.
- Ran `confirm.py --selftest`: PASSED.
- Ran four synthetic scripts (in
  `C:\Users\vijay\AppData\Local\Temp\claude\8c44da0554515667\0c7e9f99-5fd3-433f-b65f-e421d7af3875\scratchpad\`):
  - `e2e.py`: the Step-1 and Step-2 **functions** (`keys_from_headers`, `eligibility`, `critical_values`,
    `cohort_inputs`, `step2_report`, `check_files`) on fake count tables in a temp directory, network blocked.
    This path had never been run end to end. It runs, and a tampered count file is caught.
  - `e2e2.py`: null check of the real loader path on fake Poisson tables with the RR-3 merge pattern, 300
    replicates. Flight ICC mean 0.063 (SE 0.016), control 0.053: consistent with the known small-sample offset.
  - `pd.py`: size of the group-label test on the real membership tables (1,000 replicates per row; below).
  - `mir.py`: the miRNA functions, steps 1 and 2, on fake GEO and OSDR files. They run.
- I did not use the CLI modes `--eligibility`, `--analyse`, `--mirna` or `--check-metadata`, opened nothing under
  `pilot/data` or `pilot/results`, downloaded nothing, and edited no file but this one.
- I did not run `ocsim.py` from the command line, because it writes into `pilot/selftest/` (see S10).

**Not checked.**
- The miRNA key equivalence (GEO GSM id = OSDR sample name) and the real GEO field formats. These need metadata I
  did not open.
- The count-table headers (Step 1 has not been run, correctly).
- The OSDR acknowledgement wording and the "permitted by the challenge rules" sentence in §8. Both agree with the
  project notes; I did not re-read the sources.

---

## Must-fix

### M1. Unmatched column names are logged but do not stop Step 2

**Where.** `confirm.py:354-362` (logging), `693-695` (printed count), `705-708` (the only Step-2 design check).
Text: §3.3 "Header check", lines 181–182.

**Problem.** §3.3 says unmatched column names "are a loader error (§6) and are fixed before the rule is
re-applied". The code only stops when `matches_registration` is false. If some columns fail to match and the
matched ones still give the §3.1 blocks and n, Step 2 runs and `load_cohort` drops the unmatched columns silently.
In `e2e.py` a cohort with an extra unmatched column went through Step 2 with no stop.

**Fix.** In `--analyse`, stop if any accession in the log has a non-empty `unmatched` list, unless
`--accept-header-blocks` is given (and then record the names in the tag). Or change §3.3 to say that unmatched
names are logged and reported, and stop the run only when the design differs. The first is the better option.

### M2. The "one registered run" lock is off when `--accept-header-blocks` is used

**Where.** `confirm.py:716-721`.

**Problem.** With the flag, the tag becomes `PRIMARY [accept-header-blocks: …]`. The output file is then not
`confirm_primary.txt`, and the overwrite refusal (`tag == "PRIMARY"`) does not apply. The run that decides the
outcome can be repeated and overwritten in exactly the case where the design changed.

**Fix.** Apply the refusal to any tag that starts with `PRIMARY`.

### M3. The dependence label is applied to H2 and H3

**Where.** `confirm.py:642-645`. Text: §5.3 "Dependence label", lines 323–329.

**Problem.**
- The code computes the label for every outcome and prints "(dependent on cohorts that share a mission with the
  pilot)" beside it. The text does not limit the label to H1 outcomes either, and it commits the abstract to that
  wording.
- For H2 the deciding statistic is the pooled flight ICC, which is near zero by definition. The independent-pool
  estimate is then at or below zero in roughly half of all runs. Most H2 results would carry a label that means
  nothing for a null result.
- The quoted rate ("at most 3% of H1 outcomes") was only measured for H1 outcomes.

**Fix.** Compute and print the label only when the outcome is H1a or H1b (one condition in `step2_report`). In
§5.3 write "For an H1a or H1b outcome, two conditions trigger it".

### M4. Text corrections

1. **§1, line 59–60.** "RR-3 is ineligible at every floor" is wrong. With eye and retina separate, liver + kidney +
   eye (OSD-162) has 4 flight and 3 control complete animals, so RR-3 is eligible at a floor of 3. Write "ineligible
   at a floor of 4 or 5". (`ELIGIBILITY_METADATA.md` has the same sentence.)
2. **§2 line 112 and §7 line 418.** "80% power only for a flight share near 0.5". No run was made at 0.5. Linear
   interpolation between 0.4 (0.649) and 0.6 (0.884) gives 80% at a share of about 0.53. Write "between 0.5 and 0.6
   (interpolated; pooled ΔICC about 0.45)".
3. **§7, line 410.** "The group-label test is valid" overstates it. The rows of two separately standardised
   matrices are not exactly exchangeable, so the test is approximate. It held its level in every case I tried, but
   was slightly above 5% for non-normal scores (table below). Also, "the 7% limit" is not defined anywhere in v2.1.
   Suggested wording:
   > The group-label test is approximate, because each group's block matrix is standardised separately. It held
   > its level in simulation: 4.2–5.5% here, and 4.5–6.4% in block-level checks that included heavy-tailed and
   > skewed scores.
4. **§7, scenario definition.** The "share" is set per member tissue. In a merged block the member tissues'
   independent parts average out, so the share at block level is higher than the stated value (MUSCLE has six
   members, BRAIN three, EYE two). Say so under the table; otherwise the power figures read as block-level shares.
5. **§1 "Changes made before filing".** Add two facts:
   - c changed from 0.0258 to 0.0342 as a consequence of the new weights;
   - "simulated power did not fall" rests on the reviewer's 150-replicate comparison of the two weightings (standard
     error about 0.04), and the planning value 0.30 was the only alternative weighting tried apart from equal
     weights.

**Group-label test, block level, real membership tables, 1,000 replicates, 400 permutations (SE 0.007):**

| Equal coupling in both groups | Rejection rate |
|---|---|
| ICC 0, normal | 0.046 |
| ICC 0.3, normal | 0.057 |
| ICC 0.8, normal | 0.045 |
| ICC 0.95, normal | 0.024 |
| ICC 0.5, t with 3 d.f. | 0.064 |
| ICC 0.5, centred exponential | 0.062 |

---

## Should-fix

- **S1. Checks run cohort by cohort, after earlier cohorts have printed results.** `check_files` and the
  animals-and-blocks guard sit inside `cohort_inputs` (`confirm.py:546`, `555-557`), called in the loop at
  `725-730`. A checksum or design stop in RR-3 comes after RR-1's verdict lines are on screen. Run both checks for
  all cohorts first, then compute.
- **S2. Adjustments will be N/E in both independent cohorts; say so now.** `coupling_v6.adjust` needs at least 5
  animals per group in each **member tissue**. From `membership.json`: RR-1 OSD-419 has 4 flight animals and RR-3
  OSD-194 has 4 controls. So `adj_ieg`, `adj_clock`, `adj_genpc1` and `adj_all` are N/E for RR-1 and RR-3 even
  though RR-1 has 6 / 5 complete animals. §5.2 reads as if the n is the complete n. Add: "n is counted per member
  tissue; RR-1 and RR-3 are expected to be N/E for most variants." This matters for the H1b reading, because
  `adj_genpc1` is the only evidence offered against a generic factor.
- **S3. Sensitivity pools: the Δ estimate and test are missing when the gate fails.** `confirm.py:632-637` logs Δ
  only through `decide`, which tests Δ only after the gate, and logs the Δ estimate only when the primary outcome
  is H1a. §5.3 promises the independent pool "with both permutation tests". Log `pooled_delta` for every pool, and
  either run `perm_delta` unconditionally for the independent pool or change the text to "tested in the same
  fixed sequence".
- **S4. miRNA Step 2 has none of the Step-2 guards.** `confirm.py:500-502` reads the log and checks only
  `key_ok`. It does not compare the DOI, the `confirm.py` hash or `tsv_sha256`; step 1 overwrites an existing log;
  changed counts are not tagged. Add the same checks as `--analyse`.
- **S5. miRNA text and code differ in three places.**
  - §4 item 1 says a tissue with fewer than 50 non-zero features "is not offered". The code skips the whole
    stratum (`509-510`), because the count needs values and comes after step 1. Change the text to match.
  - §3.2 says the key check covers "every GEO sample in the kept tissues". The code checks every GEO sample
    (`428`). Change the text.
  - §3.3's organ merge is not applied to miRNA: the merge map is the identity (`492`, `497`). That is correct only
    if no two of the 13 organs belong to one organ block. State in §3.2 that the merge does not apply, or list the
    blocks.
- **S6. miRNA key check is still untested on metadata (v2 S6).** It now fails loudly, which is right. The comment
  at `confirm.py:429` asserts that OSDR sample names are GSM ids; `COHORT_SCREEN.md:106` still says "to verify".
  Check it on the public metadata before filing.
- **S7. `matches_registration` compares block names and n only** (`confirm.py:691`). Compare the animal lists and
  the member tissues with `membership.json` too, since §7 was simulated on those lists.
- **S8. Wrong-file guard.** `coupling_v6.fetch_vst` returns any cached count file that shares one sample name with
  the accession's metadata. In Step 1, stop if two accessions of a cohort resolve to the same file.
- **S9. Registered analyses with no method or code.**
  - MHU-8 (§5.4 item 3) has 2 blocks; `confirm.py` has no MHU-8 loader and its functions require 3. Say it will be
    computed with a separate script, or drop it.
  - The n × k design table is now the headline deliverable (§2) but §7 does not say how the variance components
    are estimated or how power is computed. Add one sentence, for example: simulated at block level from the
    pooled flight and control ICC estimates with the §5.3 tests.
  - The headline interval is the bootstrap interval that §5.3 labels approximate. Say that in §2.
- **S10. Housekeeping.**
  - `ocsim.py --only … --reps 1000` overwrites the registered log; put the `--only` value in the file name.
  - `confirm.py:1` and `ocsim.py:15` docstrings still say "v2" and "--reps 400".
  - `--eligibility --vst` is not blocked; refuse it.
  - `run_cohort` prints "complete animals {'FLT': 0, …}" for merged cohorts (it intersects tissues, not blocks).
    v6 is frozen, so note in the run instructions that the `confirm.py` line is the correct one.
  - The whole `drivendata/` folder is untracked in git. §3.3 and §6 rely on commits with timestamps. Commit before
    Step 1.
- **S11. Still open from v2 S9.** The `confirm.py` hash placeholder, the function-level diff against v6, and the
  proposal update. These are listed in §9 and belong to the freeze step. The hash will change with M1–M3.

---

## Status of the v2 items

| v2 item | Status | Evidence |
|---|---|---|
| M1 NaN reported as H1a | **Fixed** | `PoolCohort` takes the §5.1 block matrices (`confirm.py:216-233`, `554-570`); `finite()` guards every observed and permuted statistic; self-test on real memberships finite; my runs finite |
| M1.5 self-test on real memberships | Fixed | `confirm.py:863-876`; null H1 rate 0.060 at 200 replicates |
| M1.6 OC rerun with real memberships | Fixed | `ocsim.py:28-64`; 1,000-replicate log |
| M1.7 §5.3 "Inputs" paragraph | Fixed | §5.3 lines 274–276 |
| M2 H1b / H1c | **Fixed** | Merged in §2 and `decide`; scenario (e) in `ocsim.py` and §7; H1a 4.8–5.5% under a generic factor |
| M3 primary run lock | Fixed, except M2 above | Streams `[SEED,1]`, `[SEED,2]`, `[SEED,3]`; NON-REGISTERED tag; overwrite refusal; counts in §5.3 |
| M4 Step 2 on a changed design | Partly | Per-accession logging, `matches_registration` stop, flag in tag, sha256 check, §3.3 text: done. Unmatched names not enforced (M1 above); checks not up front (S1) |
| M5.1 H2 sentence | Fixed | New wording fits the new 5.0% |
| M5.2 ΔICC column, MDE in share terms | Fixed | Pooled statistic; "about 0.5" needs M4.2 |
| M5.3 framing | Fixed | §2 "What the outcomes license" |
| M5.4 merge makes RR-3 eligible | Fixed | §1; wording error in M4.1 |
| M5.5 dependence trigger | Fixed | New trigger; needs M3 above |
| S1 c per sub-pool | Fixed | `critical_values`; keys match `step2_report` lookups |
| S2 independent pool | Partly | S3 above |
| S3 small-sample offset | Fixed | §2 and §7 ("about 0.04") |
| S4 OC precision | Fixed | 1,000 replicates; ±1.4 points stated |
| S5 loader fix invalidates log | Fixed | §6 |
| S6 miRNA key check | Partly | Fails loudly; not tested on metadata |
| S7 `--doi` wording | Fixed | §9 |
| S8 `--K 200` | Fixed | `confirm.py:710` |
| S9 front matter | Open | Freeze step |
| Answer 1: register c | Done | c = 0.0342, reproduced by the self-test |
| Answer 2: MDE framing | Done | §2 |
| Answer 3: weights at ICC 0.30 | Done | Shares 27/15/15/43 and 24/12/17/47 recomputed by hand; knockout sentence in §1 |
| Answer 4: floor 4 | Done | "equivalent to floor 5" label in the log |

## Answers to the five review questions

**1. v2 items.** See the table. All five must-fixes were acted on; M3 and M4 each leave one gap.

**2. New code paths.**
- **`PoolCohort` on block matrices:** correct. `zcols` on an already standardised matrix changes nothing. RR-3 EYE
  is finite because each member tissue is standardised over its own five animals.
- **`perm_delta` row stacking:** an approximate null, not an exact one. It holds its level under equal coupling
  (table above; §7 rows b and e). It is conservative at very high coupling and about 6% for non-normal scores.
- **`finite()` guards:** no comparison against NaN remains in the decision path. The bootstrap skips degenerate
  resamples and counts them. The `RuntimeWarning` in the self-test log comes from those resamples and is harmless.
- **Random streams:** separate and fixed. No stream id is used twice (1, 2, 3, 9, 11–16, 19, 20–26).
- **Tags and overwrite refusal:** correct for the default case; see M2.
- **Unmatched-column logging:** present; see M1.
- **`matches_registration`, sha256:** enforced. An ineligible cohort counts as a mismatch, which is right.
  `fetch_vst` returns the cached file in Step 2, so the checksum compares the file that is then loaded. Under
  `--vst` the check is skipped; acceptable for a sensitivity run.
- **Critical-value keys:** consistent in every case I traced: all four cohorts, one cohort ineligible, the
  independent pool, the leave-one-out pools and equal weights. "Without MHU-3 Nrf2KO" and "leave out MHU-3 Nrf2KO"
  share a key; the later value overwrites the earlier one, the same way every time.
- **Dependence label:** see M3.
- **miRNA path:** `S["merge"]` as identity and the block keys are consistent, and the functions run on fake data.
  See S4–S6.

**3. Text against code and log.** The §7 table, the reading, the §3.1 shares, c, the counts in §5.3 and the §6
stops all match. Differences: M1, M3, M4 and S2, S3, S5. The §8 AI and citation statement agrees with the project
record of the organiser ruling and the OSDR terms.

**4. Disclosure of the post-simulation changes.** Adequate. §1 lists the code error, the merge, the weights with
old and new shares, the trigger and the rerun, and says no confirmatory data were involved. All of it used
synthetic data and public metadata. Add the two facts in M4.5.

**5. Anything else that blocks filing.** No. S1 and S2 are the two should-fixes most worth doing before the freeze.

---

## Diff check (v2.1 fixes)

**VERDICT: FILE.** All four must-fixes are done in code and text. The refactor introduced no bug that I could find.
Three one-line text items remain (R1–R3 below); add them at the freeze step. They need no further review.

**Checked against.** `confirm.py` sha256 `9319cbe6…4f3226`, `ocsim.py` `30171e65…dd9da5`, `selftest_e2e.py`
`6818a3b3…cdf34`, `coupling_v6.py` `a54e6ffa…` (unchanged). The `confirm.py` hash will change again if R4 is taken.

**What I ran (synthetic only).**
- `confirm.py --selftest`: PASSED; output equals `confirm_selftest_v21.txt`.
- `selftest_e2e.py`: PASSED, 12 of 12; output equals `confirm_selftest_e2e_v21.txt`.
- A scratch script on the same fake cohorts (`diffcheck.py` in the scratchpad folder), results in the tables below.
- No confirmatory CLI mode on real data, nothing opened under `pilot/data` or `pilot/results`, no downloads.

### Must-fixes

| Item | Status | Evidence |
|---|---|---|
| M1 unmatched columns stop Step 2 | **Done** | `confirm.py:725-729`: a cohort is `bad` if its design differs or any accession has unmatched names; stop unless `--accept-header-blocks`. E2E: stop, then run with the flag. §3.3 and §6 agree. The tag records the cohort names; the column names stay in the eligibility log. |
| M2 lock for any PRIMARY tag | **Done** | `confirm.py:741` uses `tag.startswith("PRIMARY")`. Scratch test: with an existing `confirm_PRIMARY_accept_header_blocks_fake0.txt`, a flagged run at registered counts exits before computing and leaves the file unchanged. |
| M3 dependence label for H1a / H1b only | **Done** | `confirm.py:662`; the log line says "H1 outcomes only". Scratch test: outcome H3 with an independent-pool estimate of −0.144 gave label False and no suffix on the outcome line. §5.3 line 329 says "It applies to H1a and H1b only". |
| M4.1 RR-3 floor wording | **Done** in §1. | `ELIGIBILITY_METADATA.md:71` still says "ineligible at every floor" (R3). |
| M4.2 80% power | **Done** | §2 line 113 and §7 lines 430–431. |
| M4.3 group-label test "approximate" | **Done** | §7 lines 420–422; the undefined "7% limit" is gone. |
| M4.4 share is per member tissue | **Done** | §7 lines 414–415. |
| M4.5 two added facts in §1 | **Partly** | The change of c is stated. The comparison is named as the reviewer's 150-replicate run, but its standard error and the fact that 0.30 was the only alternative tried are missing (R1). |

### Should-fixes

| Item | Status | Note |
|---|---|---|
| S1 two-phase load | Done | `cohort_prepare` runs for every cohort before any `cohort_inputs`. Scratch test: all three "matches eligibility log" lines come before the first verdict line, and a changed file in the **last** cohort stops the run with no verdict printed. |
| S2 N/E disclosure | Done | §5.2 lines 245–247. Small wording point: a variant with no covariate is N/A, not N/E (R2). |
| S3 sensitivity pools report the Δ test | Done | `confirm.py:650-651` runs `perm_delta` on the pool's own stream when the gate fails. The log line shows both tests for every pool. |
| S4 miRNA Step-2 checks | Mostly | DOI, `confirm.py` hash, count-table and series-matrix sha256 are compared (`503-505`). Still open: step 1 overwrites an existing miRNA log, and changed counts are not tagged. Secondary stratum; acceptable. |
| S5 miRNA text | Done | §3.2 lines 145–149 and §4 item 1 match the code. |
| S9 MHU-8 and the n × k method | Done | §3.2 lines 153–155; §7 lines 443–447; "approximate bootstrap interval" in §2. |
| S10 `ocsim.py` never overwrites a log | Done | `--only` is in the file name, and an existing file gets a time-stamped name. Still open (cosmetic): docstrings say "v2" and "--reps 400"; `--eligibility --vst` is not refused. The last one fails safe, because Step 2 then finds a different file name and stops. |
| S6, S7, S8, S11 | Open | As before. S6 (miRNA key equivalence on metadata) and S11 (hash, v6 diff, proposal) belong to the freeze step. |

### The refactor

| Point | Result |
|---|---|
| RNG streams | `load_cohort`, `flight_scores` and `block_matrix` use no random numbers, so moving them into phase 1 changes no stream. `rng` (battery) and `rng_rand` (random sets) are consumed cohort by cohort in §3.1 order, as before. Stream ids are unchanged and none is used twice (1, 2, 3, 9, 11–16, 19, 20–26). Two runs gave identical detail files and stdout. |
| Decision inputs | I rebuilt the block matrices from the fake files outside `main()` and ran `perm_flight` on stream `[SEED, 1]`. The pooled flight ICC and p-value equal the logged line. |
| `install` / `uninstall` | Paired by `try / finally` in `cohort_prepare`, `cohort_inputs` and `run_mirna`. The v6 functions are restored after a normal run and after a checksum stop. |
| Block column order | `E["blocks"]` is sorted (it comes from combinations of `sorted(mem)`), and both matrices are indexed by `.loc[animals, E["blocks"]]`. `ocsim.py` also sorts the columns, so the registered run and §7 use the same order. |
| `critical_values` | Same streams as before; c = 0.0342 reproduced for the §3.1 design. Pool keys match the look-ups in `step2_report` (7 keys for four cohorts, 5 for the three fake ones). |
| `subpools()` reading `COHORTS` | Correct, and needed for the E2E test. The `independent` flag in `subpools`, in `PoolCohort` and in the fewer-cohort rule now has one source. For the real cohorts the pools are the same as with the fixed names. |
| QC table | `cv.QC` is cleared and filled in phase 2 before `run_cohort`; phase 1 does not read it. |

### Remaining items (none blocks filing)

- **R1 (text, §1).** Add to the weights bullet: the 150-replicate comparison has a standard error of about 0.04, and
  0.30 was the only planning value tried apart from equal weights.
- **R2 (text, §5.2 line 246).** Write "N/E (or N/A where no covariate exists)".
- **R3 (text, `ELIGIBILITY_METADATA.md:71`).** Change "ineligible at every floor" to "ineligible at a floor of 4 or
  5", as in §1.
- **R4 (code, optional).** In `cohort_prepare`, stop if `sorted(tissues) != sorted(E["kept_tissues"])`. Today a
  missing member tissue is caught only when it changes the complete animals or the blocks. This changes the hash.
- **R5 (code, optional).** `selftest_e2e.py` leaves its temp folders behind (`tempfile.mkdtemp`); remove them at
  the end of the script.
- **Freeze step, unchanged:** S6 key check on metadata, the `confirm.py` hash in the front matter, the
  function-level diff against v6, the git commit of `drivendata/`, the proposal update.

**Housekeeping note.** After my runs I removed 11 temp folders of fake cohorts from the system temp folder (marker
file `data/meta3_OSD-9001.csv`, under 25 minutes old). Five came from my runs. The other six came from earlier
`selftest_e2e.py` runs and held synthetic data only.
