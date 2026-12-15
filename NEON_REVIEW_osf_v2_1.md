# Neon Pre-Filing Review: OSF_REGISTRATION_v2_1.md

**VERDICT: FILE.**

No blocking issues were found. The frozen analysis code (`pilot/confirm.py`, importing unmodified `pilot/coupling_v6.py`) implements the registered design, §7 matches `pilot/selftest/ocsim_v21_reps1000_log.txt`, every decision-rule case is defined and exhaustive, and the §1 and §8 disclosures are accurate and complete.

---

## Scope & Checks Performed

- **Read:** `OSF_REGISTRATION_v2_1.md`, `pilot/confirm.py` (`1-923`), `pilot/coupling_v6.py` (`1-595`), `pilot/ocsim.py` (`1-111`), `pilot/selftest/ocsim_v21_reps1000_log.txt` (`1-11`), `pilot/selftest_e2e.py` (`1-86`), `FABLE_REVIEW_osf_v2_1.md`, `pilot/eligibility_meta/ELIGIBILITY_METADATA.md`, and `pilot/eligibility_meta/membership.json`.
- **SHA-256 verification (matches front matter of `OSF_REGISTRATION_v2_1.md:15-23`):**
  - `pilot/coupling_v6.py`: `a54e6ffa8b6ce56b6d830679214f17806e3276bd7fa2139339814caca06f3164`
  - `pilot/confirm.py`: `e5c384c3ce87e1e850b58b958e8922e36ddbba69627f05961a40f21eb33db183`
  - `pilot/ocsim.py`: `4f7eefd67e922b2a49a1cf20ff2c89d8306409de51345873daa19de576a25813b8`
  - `pilot/selftest_e2e.py`: `a55e4307411ede7cf830d3483a072f73a96330277c13f45c06768f636670c618`
  - `pilot/eligibility_meta/membership.json`: `62b0cd83c6cd597f4684964f0ee1933fb122a43a0a92e21c5b7d2d8088ebbadd`
- **Synthetic tests run (zero real data touched; `--eligibility`, `--analyse`, `--mirna`, `--check-metadata` not run; nothing under `pilot/data/` or `pilot/results/` opened):**
  - `confirm.py --selftest`: `SELFTEST PASSED` (reproduces `0.27/0.24, 0.15/0.12, 0.15/0.17, 0.43/0.47` shares and `c = 0.0342`).
  - `selftest_e2e.py`: `E2E SELFTEST PASSED` (12/12 checks passing).
  - Direct numerical verification of `design_weights` and `h2_critical`: `c_crit = 0.034193` (`0.0342`).

---

## Audit Against Checklist

### 1. Code Fidelity to §2, §3.3, §5.3, and §6
- **§2 (`OSF_REGISTRATION_v2_1.md:90-125`) → PASS:**
  `decide` (`pilot/confirm.py:308-320`) tests `p_flight < 0.05` first, then `p_delta < 0.05` (`H1a` vs `H1b`); if `p_flight >= 0.05`, declares `H2` iff `c_crit is not None and np.isfinite(c_crit) and r["flight"] < c_crit`, otherwise `H3`. Random-set `q95_random` enters no rule (`pilot/confirm.py:313`).
- **§3.3 (`OSF_REGISTRATION_v2_1.md:162-198`) → PASS:**
  `map_osdr` (`pilot/confirm.py:79-101`) drops pooled sample names (`"pool" in src.lower()`), retains only `FLT` and listed controls (`pilot/confirm.py:88-90`, `551`), and enforces `genotype` and per-accession `filt` (`pilot/confirm.py:91-98`). `make_block_matrix` (`pilot/confirm.py:105-121`) applies the block merge map, averages per-tissue z-scores across present member tissues, drops incomplete animals, and re-standardises blocks. `overlap_rule` (`pilot/confirm.py:134-153`) implements `FLOOR = 4`, `k >= 3`, and tie-breaking `(-min(f, g), -(f + g), bl)`. `keys_from_headers` + Step-2 checks (`pilot/confirm.py:347-364`, `727-731`) log unmatched columns and stop unless `--accept-header-blocks` is supplied (recorded in `tag` at `pilot/confirm.py:739-740`).
- **§5.3 (`OSF_REGISTRATION_v2_1.md:274-341`) → PASS:**
  `RHO_W = 0.30` and `design_weights` (`pilot/confirm.py:165-175`) match the registered formula and §3.1 shares (`0.2674/0.1508/0.1508/0.4309` flight; `0.2354/0.1245/0.1660/0.4742` ΔICC). `PoolCohort` (`pilot/confirm.py:216-234`) uses the §5.1 block matrices (`zcols` + `finite()` check), `icc_eq` (`pilot/confirm.py:206-213`) averages over all subsets when `math.comb(n, m) <= 500`, `perm_flight` and `perm_delta` (`pilot/confirm.py:246-265`) run `10,000` stratified permutations on dedicated stream `[SEED, 1]`, `boot_intervals` (`pilot/confirm.py:274-292`) reports 90% intervals while counting skipped degenerate draws, `step2_report` (`pilot/confirm.py:637-668`) computes all sensitivity pools and triggers the dependence label strictly on `H1a` / `H1b` (`pilot/confirm.py:664`). The `PRIMARY` overwrite lock (`pilot/confirm.py:743`) covers both default and `--accept-header-blocks` primary runs (`tag.startswith("PRIMARY")`).
- **§6 (`OSF_REGISTRATION_v2_1.md:366-392`) → PASS:**
  `require_doi` (`pilot/confirm.py:384-386`) blocks un-DOI'd confirmatory runs; Step 1 writes `eligibility_log.json` from headers only and refuses overwrite (`pilot/confirm.py:706-721`); Step 2 validates `doi`, `confirm_sha256`, `bad`, and every cohort's count-file SHA-256 (`check_files`, `pilot/confirm.py:536-545`) before descriptive `cohort_inputs` run (`pilot/confirm.py:749-757`); `fewer_cohort_rule` (`pilot/confirm.py:323-324`, `594-597`) declares no §2 outcome (H3) when `< 3` cohorts remain or no independent cohort is eligible.

### 2. §7 Numbers vs `pilot/selftest/ocsim_v21_reps1000_log.txt`
- **PASS:** Every cell of the 10-row §7 table (`OSF_REGISTRATION_v2_1.md:405-416`), simulation parameters (`reps=1000`, `nperm=1000`, `nrand=100`, `K=200`, `c=0.0342` at `OSF_REGISTRATION_v2_1.md:402`), rounded pooled means (`0.04/-0.01` through `0.76/0.00`), null H1 rate (`4.8%`, `OSF_REGISTRATION_v2_1.md:424`), H1a rates under equal coupling / generic factor (`4.2–5.5%`, `OSF_REGISTRATION_v2_1.md:425`), H1b and random-q95 rates under scenario (e) (`81–95%` and `87–100%`, `OSF_REGISTRATION_v2_1.md:429`), H2 rate at 0.2 (`5.0%`, `OSF_REGISTRATION_v2_1.md:431`), gate pass rates (`58%, 79%, 92%`, `OSF_REGISTRATION_v2_1.md:434`), H1a power (`0.28, 0.44, 0.65, 0.88`, `OSF_REGISTRATION_v2_1.md:435`), and maximum dependence trigger rate under real coupling (`<= 0.03`, `OSF_REGISTRATION_v2_1.md:438`) match `pilot/selftest/ocsim_v21_reps1000_log.txt:1-11`.

### 3. Decision-Rule Completeness
- **PASS:** All finite outcomes partition cleanly into mutually exclusive `{H1a, H1b, H2, H3}` (`pilot/confirm.py:308-320`); exact boundary `r["flight"] == c_crit` resolves to `H3`; `c_crit is None` disables `H2` cleanly for sensitivity/miRNA descriptive runs; `NonFinite` (`pilot/confirm.py:199-203`) halts any non-finite observed or permuted statistic before comparison; `fewer_cohort_rule` (`pilot/confirm.py:323-324`, `594-597`) explicitly maps insufficient/dependent-only eligibility to no §2 declaration (H3).

### 4. §1 and §8 Disclosures
- **PASS:** §1 (`OSF_REGISTRATION_v2_1.md:34-88`) discloses exploratory pilots vs untouched confirmatory cohorts, MHU-3 Nrf2KO sharing OSD-457 with the MHU-3 WT pilot (genotype-filtered before normalisation), post-pilot design selections, metadata-informed §3.3 block/merge/floor rules, RR-10/RR-23 shared launch without shared animals, and all post-v2 review changes (block-matrix NaN fix, H1b/H1c merge, planning ICC `0.30` weights with `150`-replicate SE `0.04` and updated `c = 0.0342`, updated dependence trigger, and rerun of §7). §8 (`OSF_REGISTRATION_v2_1.md:455-470`) accurately discloses OSDR terms/citation requirements, local execution, pre-filing and post-filing LLM use, and file isolation.

---

## Blocking Items

None.
