# emaconsequence

Plan an experience sampling (EMA) study whose goal is to estimate, **for each person**, how strongly a
consequence changes later behaviour and how fast that effect fades.

The package answers questions that a sample-size calculator does not: given a fixed burden of prompts, which
**prompt schedule** (fixed times, stratified-random, fully random, an extra prompt shortly after the
behaviour) gives the most precise person-level estimates, whether the design can separate effect size from
decay at all, and how long the study must run for a target reliability.

The model is a Bernoulli-logit model with exponentially decaying traces of past consequences:

    logit P(target behaviour at prompt m) = beta + sum_k alpha * K_k * exp(-delta * (t_m - tau_k))

with person-level `alpha` (strength of the consequence) and `delta` (rate of forgetting; half-life
`log(2) / delta`). It is the model M3 of the source study, whose frozen code (tag `study2-v1`) the package
uses unchanged.

## Install

```r
# install.packages("remotes")
remotes::install_github("marcusvjmonteiro/emaconsequence")
```

Layers 1, 2 and 2b need only base R. Layer 3 (`simulate_recovery()`) needs
[cmdstanr](https://mc-stan.org/cmdstanr/) and CmdStan.

## Use

```r
library(emaconsequence)

# 1. Say what you expect, in units you can reason about.
p <- m3_elicit(
  p0 = 0.30,                 # chance of avoiding at a prompt, no recent relief
  p1 = c(0.45, 0.65),        # chance just after one relief (a range is evaluated on a grid)
  half_life = c(1, 6),       # hours until the effect of one relief has halved
  kappa = 0.7                # share of avoidance episodes followed by relief
)

# 2. Candidate schedules at the same burden.
s <- list(
  fixed      = ema_schedule(14, 5, type = "fixed"),
  stratified = ema_schedule(14, 5, type = "stratified"),
  probe      = ema_schedule(14, 5, type = "stratified", probe_lag = 0.25)
)

check_design(s, p)          # layer 1: identification, counts, ceiling, region of validation
compare_schedules(s, p)     # layer 2: expected precision; robust choice over the grid
prompts_needed(s$probe, p)  # layer 2b: days for a target reliability (approximate)
# simulate_recovery(s, m3_elicit(0.3, 0.55, 2, 0.7), N = 100, R = 20)   # layer 3: full Bayesian fits
```

## What each number is

| Layer | Function | Provenance | Cost |
|---|---|---|---|
| 1 | `check_design()` | analytic (expected Fisher information) | seconds |
| 2 | `compare_schedules()` | analytic | seconds to a few minutes |
| 2b | `prompts_needed()` | approximate (Laplace; higher than observed by 0.02 to 0.16 at the two cells where it was checked) | minutes |
| 3 | `simulate_recovery()` | simulated (the frozen hierarchical model, CmdStan) | hours |

Reports never use the words "power", "adequate" or "significant". Schedule types without finite-sample
evidence (stratified, custom) are labelled as such in every report.

## Validation

`tests/` and `inst/validation/` check the package against the frozen results of the source study:
the vendored code is byte-identical to tag `study2-v1` (V1a); the information calculus equals the Python
oracle to 1e-10 (V1b); expected standard errors at the pilot cell are within 5% (V1c); the ordering against
the fixed schedule agrees over cells of the analytic grid (V1d); predicted reliability agrees with the
source curves within 0.02 (V1e); simulated panels are identical to the source generator (V3). Results are in
`inst/validation/results/`.

## Citation

See `citation("emaconsequence")` and `CITATION.cff`.

## Licence

MIT.
