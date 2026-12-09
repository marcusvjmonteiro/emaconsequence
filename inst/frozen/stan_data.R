# Converte o painel tidy (simulate_panel) nos dados dos modelos Stan e define as priors (RASCUNHO:
# priors e hiperparâmetros devem ser congelados no pré-registro, antes do piloto).

default_priors <- function(dt, delta_dt_guess = 0.5) {
  list(prior_mu_beta_mean = 0, prior_mu_beta_sd = 1.5,
       prior_mu_alpha_mean = 0, prior_mu_alpha_sd = 1.5,
       prior_mu_logdelta_mean = log(delta_dt_guess / dt), prior_mu_logdelta_sd = 1.5,
       prior_tau_beta_sd = 0.5, prior_tau_alpha_sd = 0.5, prior_tau_logdelta_sd = 1.0)
}

.shift <- function(x, k) { n <- length(x); if (k >= n) rep(0, n) else c(rep(0, k), x[seq_len(n - k)]) }

prep_panel <- function(panel) {
  panel <- panel[order(panel$person, panel$time), ]
  pid <- as.integer(factor(panel$person, levels = unique(panel$person)))
  is_first <- as.integer(!duplicated(pid))
  dt <- ave(panel$time, pid, FUN = function(x) c(0, diff(x)))
  if (any(dt[is_first == 0] <= 0)) stop("sinais simultâneos: a convenção 'estritamente anterior' não é suportada")
  z_raw <- as.integer(panel$y == 1 & panel$mark == 1)
  zprev <- as.integer(ave(z_raw, pid, FUN = function(x) .shift(x, 1)))
  list(panel = panel, pid = pid, is_first = is_first, dt = as.numeric(dt), z_raw = z_raw, zprev = zprev)
}

build_stan_data_m3 <- function(panel, priors, prior_only = 0L, compute_loglik = 0L) {
  pp <- prep_panel(panel)
  c(list(N = max(pp$pid), M = length(pp$pid), pid = pp$pid, y = as.integer(pp$panel$y), dt = pp$dt,
         zprev = pp$zprev, is_first = pp$is_first, prior_only = as.integer(prior_only),
         compute_loglik = as.integer(compute_loglik)), priors)
}

build_stan_data_lag <- function(panel, K = 1L, priors = NULL) {
  pp <- prep_panel(panel)
  X <- sapply(seq_len(K), function(k) as.numeric(ave(pp$z_raw, pp$pid, FUN = function(x) .shift(x, k))))
  X <- matrix(X, nrow = length(pp$pid), ncol = K)
  list(N = max(pp$pid), M = length(pp$pid), pid = pp$pid, y = as.integer(pp$panel$y), K = as.integer(K), X = X,
       prior_mu_b0_mean = 0, prior_mu_b0_sd = 1.5, prior_mu_b_sd = 1.5,
       prior_tau_b0_sd = 0.5, prior_tau_b_sd = 0.5)
}

# C2 (AR(1) multinível com consequência defasada): yprev = desfecho do sinal anterior da mesma pessoa (0 no primeiro).
build_stan_data_ar1 <- function(panel, priors = NULL) {
  pp <- prep_panel(panel)
  yprev <- as.integer(ave(as.numeric(pp$panel$y), pp$pid, FUN = function(x) .shift(x, 1)))
  list(N = max(pp$pid), M = length(pp$pid), pid = pp$pid, y = as.integer(pp$panel$y), yprev = yprev, zprev = pp$zprev,
       prior_mu_a_mean = 0, prior_mu_a_sd = 1.5, prior_mu_slope_sd = 1.5, prior_tau_a_sd = 0.5, prior_tau_slope_sd = 0.5)
}
