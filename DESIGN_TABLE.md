# Design deliverable (registration §7): animals per group (n) × organ blocks (k)

Registration: 10.17605/OSF.IO/684TA. Primary run: `pilot/primary_run/confirm_primary.txt` (outcome H2).

## Method (as registered)

The table gives the animals per group needed to detect ΔICC = 0.15, 0.20 or 0.25 at 80% power (one-sided α = 0.05) in a single study with n animals per group (flight and ground control) and k organ blocks per animal.

- **Variance.** It uses the large-sample variance of §5.3, applied to each group at that group's ICC:

  v(ρ, k, m) = 2(1 − ρ)²(1 + (k − 1)ρ)² / (k(k − 1)(m − 1))

- **Criterion.** ΔICC / √(v_F + v_C) ≥ 1.645 + 0.842.
- **Script:** `nk_table.py`, kept with this file's commit.

## Estimated components

These are the equal-n ICCs from the primary output, weighted by the registered ΔICC weights (shares 24 / 12 / 17 / 47%).

| Cohort | Flight ICC (equal n) | Ground-control ICC (equal n) | ΔICC |
|---|---|---|---|
| RR-1 | 0.095 | 0.376 | −0.281 |
| RR-3 | −0.152 | −0.328 | 0.176 |
| RR-10 WT | −0.147 | −0.152 | 0.005 |
| MHU-3 Nrf2KO | −0.047 | 0.213 | −0.260 |
| **Pooled** | **−0.043** | **0.123** | **−0.166** (approx. 90% bootstrap [−0.406, 0.024]) |

Two points of interpretation:

- **Baseline ICC.** The pooled flight ICC is negative, which is not a valid variance component. The registration does not say how to handle that, so the table is shown for two baselines:
  - control ICC 0 (estimates truncated at 0);
  - control ICC 0.123 (pooled ground-control estimate as estimated).

  A third column, control ICC 0.25, is a sensitivity bound. The registered method says to propagate intervals from the estimated components. That interval is not available from the output, so the three baselines are given as a bracket in place of formal propagation. This substitution is unregistered.
- **Per-cohort ΔICC.** The values here (5-point interval) differ slightly from the PRIMARY lines, for example RR-1 −0.276. The descriptive battery averages 500 random equal-n subsets, while PRIMARY uses the exact subset mean.

## Animals per group (n) for 80% power, single study

Flight ICC = control ICC + ΔICC.

**Control ICC 0 (truncated):**

| ΔICC | k = 3 | k = 4 | k = 5 | k = 7 | k = 10 |
|---|---|---|---|---|---|
| 0.15 | 205 | 117 | 80 | 49 | 32 |
| 0.20 | 118 | 69 | 49 | 32 | 22 |
| 0.25 | 76 | 46 | 34 | 23 | 17 |

**Control ICC 0.123 (as estimated):**

| ΔICC | k = 3 | k = 4 | k = 5 | k = 7 | k = 10 |
|---|---|---|---|---|---|
| 0.15 | 227 | 148 | 112 | 80 | 61 |
| 0.20 | 127 | 84 | 65 | 48 | 37 |
| 0.25 | 80 | 54 | 43 | 32 | 25 |

**Control ICC 0.25 (sensitivity):**

| ΔICC | k = 3 | k = 4 | k = 5 | k = 7 | k = 10 |
|---|---|---|---|---|---|
| 0.15 | 224 | 160 | 130 | 102 | 84 |
| 0.20 | 123 | 89 | 73 | 58 | 48 |
| 0.25 | 76 | 56 | 46 | 37 | 31 |

## Simulation check (as registered)

Each check used 4,000 replicates of a Gaussian block model (one shared animal effect plus block noise) at the chosen (n, k). The test is one-sided at 5%, using v at the true ICCs.

| ΔICC | Control ICC | k | n per group | Simulated power |
|---|---|---|---|---|
| 0.20 | 0 | 7 | 32 | 0.795 |
| 0.20 | 0.125 | 7 | 48 | 0.796 |
| 0.25 | 0 | 4 | 46 | 0.787 |
| 0.15 | 0.125 | 10 | 61 | 0.797 |

The normal approximation holds at these sizes.

## Reading

- **Current cohorts are far too small for this question.** They have n = 4–6 per group and k = 3–7 blocks. Detecting a flight-specific ΔICC of 0.20 in one study needs about 32–48 animals per group with 7 organ blocks, or about 70–90 with 4. That is several times the flight group of a typical rodent mission.
- **Pooling cohorts helps only in proportion to total information.** Four small cohorts are roughly equivalent to one study with n of about 5 and k of about 4–7.
- **More organs per animal buys power fastest.** Going from k = 3 to k = 10 cuts the n needed by about 3–6×. The design to aim for is many organ blocks from the same animals, for example tissue-sharing programmes that already assay 7 or more organs per animal.
- **These figures concern the observed-score ICC.** If score noise attenuates the true shared share, the true effect needed is larger than shown.
