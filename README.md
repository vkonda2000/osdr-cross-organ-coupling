# Is the spaceflight transcriptional response a body-wide animal state or organ-autonomous?

This repository holds the code and the full audit trail for a pre-registered test of same-animal cross-organ coupling of the spaceflight transcriptional response in NASA Open Science Data Repository (OSDR) rodent cohorts.

- **Pre-registration:** OSF, [doi:10.17605/OSF.IO/684TA](https://doi.org/10.17605/OSF.IO/684TA). Public, registered 14 Dec 2026. The registered text is [OSF_REGISTRATION_v2_1.md](OSF_REGISTRATION_v2_1.md).
- **Author:** Vijaya K Konda, Independent Researcher, [ORCID 0009-0008-0930-9967](https://orcid.org/0009-0008-0930-9967).
- **Context:** prepared for the NASA OSDR "Data to Discovery" challenge (DrivenData), Precision Health track.

## Question

When a mouse flies in space, each organ changes its gene expression. If an animal responds strongly in one organ, does it also respond strongly in its other organs (a body-wide state)? Or does each organ respond on its own?

- **Score.** For every animal and organ we compute a leave-one-animal-out flight-response score.
- **Coupling.** Same-animal agreement across organs is measured with ICC(1).
- **Flight specificity.** ΔICC is the flight ICC minus the primary ground-control ICC.

## Registered result: outcome H2

Four confirmatory cohorts were pooled with fixed weights and stratified permutation tests: RR-1, RR-3, RR-10 wild type and MHU-3 Nrf2 knockout.

| | Pooled | RR-1 | RR-3 | RR-10 WT | MHU-3 Nrf2KO |
|---|---|---|---|---|---|
| Flight ICC | −0.029 (one-sided p = 0.76) | 0.13 | −0.14 | −0.15 | −0.05 |
| ΔICC | −0.166 (approx. 90% CI −0.41 to 0.02) | −0.28 | 0.17 | 0.01 | −0.26 |

The pooled flight ICC was below the pre-specified critical value c = 0.034. Cross-organ coupling of flight-response scores was not detected.

**What the registration licenses (§2).**
- A pooled *observed-score* ICC of 0.20 or more is excluded at the registered 5% error rate.
- This holds only with the knockout cohort included. Without it, and with a 100-gene axis, the result is inconclusive (H3).
- H2 bounds the observed-score ICC, not the true shared share.
- H2 is not evidence against a flight-specific state.

![Forest plot](figures/forest_primary.png)

**Design deliverable.** The table in [DESIGN_TABLE.md](DESIGN_TABLE.md) gives the n × k design needed to detect a flight-specific ΔICC of 0.20–0.25 at 80% power: 23–48 animals per group with 7 organs per animal, or 17–37 with 10 (control ICC 0 to 0.12). The confirmatory cohorts have 4–6 complete animals per group.

Details: [PRIMARY_RESULT.md](PRIMARY_RESULT.md).

## Audit trail

| What | Where |
|---|---|
| Registered plan (frozen) | [OSF_REGISTRATION_v2_1.md](OSF_REGISTRATION_v2_1.md); OSF archive hashes: [OSF_REGISTERED.md](OSF_REGISTERED.md) |
| Eligibility from public metadata, before filing | [pilot/eligibility_meta/](pilot/eligibility_meta/) |
| Operating characteristics, before filing | [pilot/ocsim.py](pilot/ocsim.py), [pilot/selftest/ocsim_v21_reps1000_log.txt](pilot/selftest/ocsim_v21_reps1000_log.txt) |
| Post-registration loader fixes (two, §6-permitted) | [STEP1_LOADER_FIX.md](STEP1_LOADER_FIX.md) |
| Step 1 logs (headers only; three, all kept) | [pilot/eligibility_logs/](pilot/eligibility_logs/) |
| Primary run and registered sensitivity runs | [pilot/primary_run/](pilot/primary_run/) |
| Result record and reading | [PRIMARY_RESULT.md](PRIMARY_RESULT.md) |
| Design table | [DESIGN_TABLE.md](DESIGN_TABLE.md), [pilot/nk_table.py](pilot/nk_table.py) |
| Independent AI reviews | `FABLE_REVIEW_*.md`, `NEON_REVIEW_osf_v2_1.md` |
| Exploratory pilot (four earlier cohorts) | `pilot/coupling_v3–v6.py`, [pilot/STEP2_OUTCOME.md](pilot/STEP2_OUTCOME.md) |

**Hash chain.** The code used for the primary run differs from the registered code only by the two loader fixes. Neither fix changes any value, rule or analysis function.

| Code | sha256 (prefix) | Status |
|---|---|---|
| `pilot/confirm.py` as registered | e5c384c3 | Its Step 2 stops by rule at the unmatched OSD-462 headers |
| `pilot/confirm.py` after fix 1 | be0eaee9 | Crashed while loading, before any statistic |
| `pilot/confirm.py` used for the primary run | ec57ed07 | The file in this repository |
| `pilot/coupling_v6.py` | a54e6ffa | Unchanged throughout; checked at import |

## Reproduce

The code requires Python 3.11 or later with numpy, pandas and scipy. Data are downloaded from OSDR on first use into `pilot/data/`; that folder is not in the repository. Run from `pilot/`:

```bash
uv run --no-project --with pandas --with scipy python confirm.py --selftest
uv run --no-project --with pandas --with scipy python selftest_e2e.py
uv run --no-project --with pandas --with scipy python confirm.py --check-metadata
uv run --no-project --with pandas --with scipy python confirm.py --eligibility --doi 10.17605/OSF.IO/684TA
uv run --no-project --with pandas --with scipy python confirm.py --analyse --doi 10.17605/OSF.IO/684TA
```

- **The registered run is made once.** `confirm.py` refuses to overwrite an existing `results/confirm_primary.txt`.
- **Data versions.** OSDR may reprocess studies. File names and sha256 values of the count tables used are in the eligibility logs.
- **VST sensitivity run.** Move the cached RSEM count files out of `pilot/data/` first; see [PRIMARY_RESULT.md](PRIMARY_RESULT.md).

## Data and citation

All data are public OSDR data, used under the [OSDR Terms and Conditions](https://science.nasa.gov/reference/osdr-help-terms-and-conditions/). Dataset citations are in [OSDR_CITATIONS.md](OSDR_CITATIONS.md). They were generated by [tools/osdr_citations.py](tools/osdr_citations.py) from the OSDR API and DataCite.

*GeneLab data are courtesy of the NASA GeneLab Data Repository.*

## AI use

The study design, the code and the text were developed with hosted large-language models. No AI model is part of the analysis pipeline.

- **Claude Code** (Anthropic Claude Opus 5.5) wrote and tested the code and drafted the text.
- **A separate Claude (Fable) instance** acted as independent methods reviewer.
- **Google Gemini 4 (Neon)** gave a second pre-filing review.
- **The investigator** ran every eligibility, primary and sensitivity analysis locally.
- **Review records** are the review files in this repository.

## Licence

- **Code** (`*.py`): [MIT](LICENSE).
- **Text, figures and result files:** [CC BY 4.0](LICENSE-CC-BY-4.0.md).
