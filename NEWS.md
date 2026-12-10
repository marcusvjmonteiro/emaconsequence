# emaconsequence 0.1.0.9000 (audit corrections, 2026-12-09)

* Documentation regenerated with roxygen2 (M12); `NAMESPACE` and `man/` now carry the roxygen2 header (same exports and Rd files as before).
* Independent check (2026-12-09): a grid point where no schedule is identified is left out of the robust choice,
  with a warning and `$no_schedule_identified` (it gave NaN for every schedule and the robust choice fell to the
  first one listed); the reference schedule is no longer recalibrated against its own budget; a warning when
  `probe_opportunity` exceeds `opportunity`; B3 test made unconditional; the layer 2b note, its plot and the
  vignette say that the calibration comes from one parameter point without night gap or missed prompts and that
  the curve is an upper guide; README and vignette wording (opportunity, labels, thresholds) aligned with R1-R2.
* Record R10 (Study 2b integrated, 2026-12-09): a second validation cell (100 people, about 300 prompts, fixed and
  random; 25 replications each, exploratory) is added to `inst/validation/study2_reference.csv`. The layer 2b
  note now reports seven comparisons: higher than observed by 0.02 to 0.16 (mean 0.07) when fits that did not
  converge count as zero, and by 0.02 to 0.06 among converged fits. The gap is mostly non-convergence: 0.02 for
  random timing (every fit converged), 0.16 for fixed times (76% converged). No correction factor is applied.
* Record R9 (Study 2 integrated, 2026-12-09; superseded by R10): the layer 2b note reported the offset against the five
  comparisons available (0.03 to 0.09, mean 0.06; 0.02 to 0.04 among converged fits); reference table
  `inst/validation/study2_reference.csv`; vignette section with the findings of the validation cell.

* Record R1: layer 1 and 2 report `practically_unseparable` (|cor(alpha, log delta)| > 0.99 or lag CV < 0.05;
  thresholds chosen after the pilot-cell results were seen); the exact test is kept; no infinite loss in the
  minimax rule for these points. The correlation is always shown: an unflagged design is not thereby separable.
* Record R2: `extrapolation` = outside the validated box or a type without finite-sample evidence (stratified,
  custom, random+probe, day jitter); new `not_covered` (day structure, thinning) is printed once per report with
  its reasons.

* `probe_opportunity` (default: `opportunity`): event-triggered prompts are thinned like regular ones. Uses
  a planner copy of the frozen event loop, identical to it when `probe_opportunity = 1` (audit B1).
* Budget matching is two-sided: schedules are shortened or lengthened (days, or `T`); `matched`, `days_run`
  and a warning when a schedule cannot reach the budget (B2).
* The minimax choice counts a point where a schedule is not identified as an infinite loss (B3).
* `simulate_recovery()` matches budgets as layer 2 and Study 2 do, and reports `ridge_cor_mu` and the strict
  convergence rate (I2); warns when the draws cannot meet the convergence rule.
* Region check and load index per schedule (I4); probes outside the window measured in clock time also
  without night decay (I5); `se_alpha_over_tau` (I6); report order and `ema_report()` (I7); `se_halflife`
  NA when SE(log delta) > 0.5 (I8); vignette rewritten for readers outside methods (I9); no crash on persons
  without answered prompts (I10).
* Minor: symbols of C4 restored; seed no longer changes the caller's random stream; "at most" when the target
  is reached at the smallest budget; default reference is the fixed schedule; clearer errors.

# emaconsequence 0.1.0

* First release: elicitation (`m3_elicit()`), schedules (`ema_schedule()`, `ema_schedule_paper()`),
  layer 1 (`check_design()`), layer 2 (`compare_schedules()`), layer 2b (`prompts_needed()`), layer 3
  (`simulate_recovery()`), with validation V1a-V4 against the frozen source study (tag `study2-v1`).
