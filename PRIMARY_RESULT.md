# Primary result: registration 10.17605/OSF.IO/684TA

## Run

- Single registered Step 2 run, tag PRIMARY, 2026-12-14.
- Code: `confirm.py` ec57ed07874c89ec6c70c2d72f2a28ffe427d25b1252ccb87636aa1ab5103f57; `coupling_v6.py` a54e6ffa…3164.
- Eligibility log: `pilot/eligibility_logs/eligibility_log_ec57ed07.json` (764e193d…86e).

Output, copied to `pilot/primary_run/` and committed in 7318720:

| File | sha256 |
|---|---|
| `confirm_primary.txt` | e75176da8875a965a2a52b9f83e3ea2801daa960002c4656f38f2b21bb744b25 |
| `step2_stdout.txt` | 8ae6fb85b97bc241b8ef3fbdff23d1b961e0efe847a0b2e7c0fd8709061d3200 |

## Outcome: H2

| Quantity | Value |
|---|---|
| Pooled flight ICC | −0.029, one-sided permutation p = 0.765 |
| Approximate 90% bootstrap interval (enters no rule) | [−0.182, 0.064] |
| Critical value c | 0.0342 |
| Pooled ΔICC | −0.166, approximate 90% bootstrap [−0.406, 0.024]; registered test not performed because the gate failed |

Per-cohort flight ICC:

| Cohort | Flight ICC |
|---|---|
| RR-1 | 0.132 |
| RR-3 | −0.142 |
| RR-10 WT | −0.147 |
| MHU-3 Nrf2KO | −0.047 |

## Independent review of the reading (Fable): READING-OK

The H2 label is correctly derived. The reviewer independently reproduced:
- the weights;
- the pooled values;
- c = 0.03419297846, from stream [SEED, 20];
- every sensitivity-pool label.

It also confirmed the hash chain and timeline: data were read after the registration, and the eligibility log was committed before Step 2.

The write-up must-fixes are tracked for the report and proposal:
- **M1.** Do not present 0.064 as an upper bound; the licensed bound is "< 0.20".
- **M2.** Lead with the pooled ΔICC and the n × k design table (§7). Show the table with the estimated ICC and with it truncated at 0; how to handle a negative estimate was not registered.
- **M3.** State beside the primary result that the exclusion of 0.20 needs MHU-3 Nrf2KO. Without it the outcome is H3 (−0.015, p = 0.66).
- **M4.** Run the registered K = 100, K = 500 and VST sensitivity runs. State the status of the miRNA and MHU-8 strata.
- **M5.** Disclosures:
  - the two loader fixes and the hash chain e5c384c3 → be0eaee9 → ec57ed07;
  - that no frozen-hash Step 2 result exists;
  - RR-10 `adj_batch` is N/E, as read blind (its printed ICC is not interpreted);
  - RR-3 `adj_weight` was estimable, contrary to §5.2's expectation;
  - RR-10 `adj_genpc1` is N/E;
  - the secondary controls were MISSING (fewer than 4 complete animals);
  - 98 of 2,000 degenerate bootstrap resamples were skipped;
  - the updated AI-use statement (the assistant ran Steps 1 and 2 and wrote both fixes; AI reviewer instances reviewed them).

## Addendum to STEP1_LOADER_FIX.md (2026-12-14)

That note says the crash stdout of the be0eaee9 Step 2 attempt is kept as `pilot/results/step2_stdout.txt`. That path now holds the primary run's stdout. The crash stdout is `pilot/eligibility_logs/step2_crash_stdout_be0eaee9.txt`, committed in 612a7e7.

The statement "the registered hash e5c384c3 has the same crash" should read "would crash". This is inferred from the be0eaee9 crash at OSD-352 and was not observed. The frozen code's Step 2 stops by rule earlier, at the unmatched OSD-462 headers.

## Registered sensitivity runs (M4), 2026-12-14

These runs are reported and cannot change the outcome (§5.3). Copies are in `pilot/primary_run/`.

| Run | Pooled flight ICC | p | Outcome | Per-cohort flight ICC (RR-1 / RR-3 / RR-10 / MHU-3) |
|---|---|---|---|---|
| PRIMARY (K = 200, RSEM) | −0.029 | 0.765 | H2 | 0.132 / −0.142 / −0.147 / −0.047 |
| K = 100, RSEM | 0.058 | 0.417 | H3 | 0.238 / −0.176 / 0.317 / −0.064 |
| K = 500, RSEM | −0.047 | 0.824 | H2 | 0.165 / −0.281 / −0.319 / −0.000 |
| K = 200, VST (rerun, see below) | −0.048 | 0.819 | H2 | 0.140 / −0.228 / −0.203 / −0.047 (MHU-3: RSEM, no VST table) |

The K = 100 run is H3: its pooled estimate (0.058) is above c, and the gate still fails. So H2 is not robust to a smaller gene set. The K = 100 run had no H1 signal: no pool's gate passed.

**VST run.**
- **First attempt: a no-op.** The first VST run was identical to the primary run in every number. The v6 loader (`fetch_vst`) returns any cached RSEM count file before it looks for a VST table, so it used the RSEM files already downloaded. That output is kept as `confirm_SENSITIVITY_K_200_VST_noop.txt`.
- **Check.** OSDR does provide VST tables for every confirmatory accession except OSD-457 (MHU-3).
- **Rerun.** The run was repeated with the RSEM count files moved aside (`pilot/data_rsem_hold/`), with no code change:
  - The loader downloaded the `VST_Counts_rRNArm` tables, including `GLDS-462_..._rRNArm_totRNA` for OSD-462.
  - OSD-457 fell back to RSEM. The re-downloaded file has the same sha256 as the held copy (849fc467…7be), so the MHU-3 values equal the primary run's.
  - In VST mode Step 2 does not check count-file hashes against the eligibility log. Its design check (blocks and complete animals) passed for all four cohorts.
- **Result.** Outcome H2; pooled flight ICC −0.048, p = 0.819, approximate 90% bootstrap [−0.211, 0.042]. The pools without MHU-3 and the leave-outs are H2; the independent pool is H3 (0.007).

Output sha256:

| File | sha256 |
|---|---|
| `confirm_SENSITIVITY_K_100_RSEM.txt` | 130c420742b7187e8c3edb7b727726188cd94fcf17850cf63093f7d025a1a389 |
| `confirm_SENSITIVITY_K_500_RSEM.txt` | f4c85e3d76174b82007b2f2390d4abc9e0b27f925e1ae81f05c9c70a15e00808 |
| `confirm_SENSITIVITY_K_200_VST_noop.txt` | 79f906888832e30caba2e23544f0ff9223c3210b6f5db025a78e7c8e6b4c1874 |
| `confirm_SENSITIVITY_K_200_VST.txt` (rerun) | 7d39984aacef9de142a986debe4fc8b4bee6ed74ee85a93ae71ece020277d4ba |

## Addendum (2026-12-14, after the proposal v4 review)

Item M5 above says "the assistant ran Steps 1 and 2". That is wrong. The investigator ran every `--check-metadata`, `--eligibility`, `--analyse` and sensitivity command locally (WSL) and pasted the output.

The assistant:
- wrote the code and both loader fixes;
- ran the self-tests, the header-only and load-only checks and the QC downloads;
- computed the design table (`pilot/nk_table.py`) from the printed primary output;
- read the result files after registration.
