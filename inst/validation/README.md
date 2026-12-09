# Validation of emaconsequence 0.1.0 against the source study

Specification: `planejador/E1_especificacao.md` (section 7) in the source repository, branch `planejador`.
Tolerances were fixed in that file before any planner number was computed. Decision rule (as in C16): a
failure of V1 or V2 is fixed in code, never by changing a tolerance.

Run date: 2026-12-08. R 4.6.2. Source repository read only for its frozen result files
(`estudo2/fisher_info_results.csv`, `analitico/out/c13g_cells.csv`, `analitico/out/c15_curves.csv`) and, for
V1b, its Python oracle `analitico/fim_m3.py`. No Study 2 output or shard branch was read.

| ID | Where | Result |
|---|---|---|
| V1a | `tests/testthat/test-v1a-frozen-identity.R` | PASS: 5 vendored files match the sha256 of tag `study2-v1` (and the source files byte for byte when `EMACONSEQUENCE_SOURCE_REPO` is set) |
| V1b | `tests/testthat/test-v1b-information.R`, fixtures from `make_fixtures_v1b.py` | PASS: information and score equal the Python oracle within 1e-10 on 75 history-point pairs |
| V1c | `run_validation.R` → `results/V1c.csv` | PASS: max relative difference 0.57% (SE alpha), 0.61% (SE log delta); max abs difference 0.003 (correlation); calibrated T: eventcont 61 (source 61), twolag 60 (source 61; C15 also used 60): Monte Carlo noise at the boundary of the "smallest T" rule |
| V1d | `V1d_selection.R` (cells drawn first) → `run_validation.R` → `results/V1d.csv` | PASS: primary contrast (random vs fixed) covered in 9 of 9 cells, sign agrees in 9 of 9 |
| V1e | `run_validation.R` → `results/V1e.csv` | PASS: max abs difference 0.005 in predicted Spearman |
| V2 | `tests/testthat/test-v2-elicitation.R` | PASS: exact round trip; counts, windows, one prompt per stratum, gap means and thinning within 3 MCSE |
| V3 | `tests/testthat/test-v3-panel.R` | PASS: `simulate_panel_schedule()` returns data frames identical to the frozen `simulate_panel` for the five schemes |
| V4 | `tests/testthat/test-v4-recovery.R` (needs CmdStan and `EMACONSEQUENCE_RUN_STAN=1`) | PASS: end to end with N = 30, 2 chains, 300 + 300 iterations; every measure returned |
| V5 | — | Not yet run: calibration of layer 2b against Study 1 arm 2 (registered 0.355) and, after step 22, Study 2 |

## Choices made before computing, recorded here

- **V1d primary contrast.** The specification says "relative SE(alpha) against fixed" without naming the
  scheme. Fixed in `V1d_selection.R` before computing: the gate is random vs fixed (largest analytic gap and
  the contrast tested at finite sample in Study 2). The other three schemes are reported as secondary.
- **V1d cells.** (Audit 2026-12-09, M5: `V1d_selection.R` and the V1d results entered the repository in the
  same commit, so the order "selection before computation" cannot be shown from git history. The selection
  is deterministic and is reproduced exactly by rerunning `V1d_selection.R`; the audit did so.) Load tertiles of alpha*kappa/delta_dt over the 81 C13g cells, 3 cells per tertile, seed
  20261209 (`results/V1d_cells.csv`).

## What the secondary V1d misses mean

2 of 27 secondary intervals miss the C13g value (see `results/V1d.csv`), each by less than 0.01 in the ratio
and with the sign right. (A first run, before the budget calibration was sped up, missed 3 of 27.) The planner's interval is a bootstrap over the planner's own
histories; it ignores the Monte Carlo error of the C13g estimate, so it is too narrow for this comparison by
construction. 2 or 3 of 27 is what that predicts. No change was made.

## Number of simulated histories (E2, section 5.2 of the specification)

Target: Monte Carlo SE of SE(alpha) at most 2% of its value at the pilot cell. With the default 400
histories, the bootstrap MCSE at the pilot cell is 0.3% (fixed) to 0.4% (eventcont). Default kept at 400.
At points where a schedule barely identifies alpha (SE(alpha) several times the pilot value), the MCSE can
reach about 4%; the comparison table reports `se_alpha_mcse` for every row, and the relative-SE intervals
carry it.

## Speed

Specification target (section 5.3): layers 1 + 2 for 4 schedules over a 3x3x3x3 box (81 points) at default
settings in under 5 minutes. Measured in the build container (2 cores): design check 77 s + comparison 180 s =
4.3 min. Before the budget calibration was rewritten (one pass at the full schedule, then unit steps, instead
of a binary search) the comparison alone extrapolated to about 6 minutes.

## Known environment note

`R CMD check --no-manual` gives one WARNING in the build container only: the container lacks the
`en_US.UTF-8` locale. No other WARNING or NOTE. Tests: 51 pass, 2 skipped (V4 and the source-repository
comparison, both need settings).

## Rerun after the audit corrections (2026-12-09)

After the corrections of the audit (`claude/p2-auditoria-emaconsequence.md` in the project), V1a (including
the comparison with the source repository), V1b, V2, V3 (now also with the Study 1 pilot configuration,
including the paired arm), V4 and `run_validation.R` were rerun. V1c, V1d and V1e give the same numbers as
before to the last digit: the paper schedules have `probe_opportunity = 1`, and the planner's copy of the
event loop is identical to the frozen generator in that case (test `test-audit-fixes.R`).

## study2_reference.csv (added 2026-12-09, record R9 of the specification)

Layer 2b predictions (`prompts_needed()`, Study 2 truth: beta = -0.5, alpha = 1, delta = 0.5 per time unit,
kappa = 0.7, tau = 0.2 / 0.25 / 0.5, rho = 0; 2000 simulated persons, seed 20261209; script
`planejador/V5_study2/v5_predict.R` of the source study) against the Spearman correlation of alpha observed in
the 100 replications per scheme of Study 2 (100 people each; `converged_loc` rule; "all fits" counts a fit
that did not converge as 0, as registered). The fifth comparison, Study 1 arm 2, was predicted 0.41 by the
earlier Laplace code of the source study and observed 0.355; it was not recomputed with this package.
Gaps (prediction minus observed): 0.068, 0.034, 0.093, 0.057 (Study 2, all fits), 0.055 (Study 1): mean 0.061.
Among converged fits: 0.018, 0.029, 0.016, 0.044: mean 0.027. The order of schemes is the same except that the
prediction ranks eventcont above random and the observation ranks random above eventcont (difference not
conclusive: -0.012, 95% interval -0.046 to 0.022).

## Study 2b rows (added 2026-12-09, record R10 of the specification)

Two further rows (`T_regular` = 300): `fixed` and `random`, 100 people, 25 replications each, exploratory and
outside the registration (specification `estudo2/celula2_exploratoria.md` of the source study, tag `study2b-v1`).
Layer 2b predictions 0.4715 and 0.6444 (1000 simulated persons, seed 20261210; script `planejador/V5_study2b/`).
Observed Spearman of alpha, all fits: 0.316 (MCSE 0.039) and 0.629 (0.015); among converged fits 0.415 (19 of 25)
and 0.629 (25 of 25). Gaps: 0.156 and 0.016 (all fits); 0.056 and 0.016 (converged). Across all seven comparisons
the gap is 0.016 to 0.156 (mean 0.068); across the six converged-fit comparisons, 0.016 to 0.056 (mean 0.030).
