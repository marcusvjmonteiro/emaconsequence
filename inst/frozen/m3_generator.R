# Port em R do gerador M3, regime R1 (discreto, visita a visita). Espelha oracle_py/p2m3/m3.py.
# Referência: formalização v3 (Proposta 1), 𝔐3 e Prop. 3.1 (= "Proposição 5" do prompt).
#
# Por pessoa: em cada sinal a pessoa escolhe j (y=1) ou a alternativa de referência l (y=0):
#   logit P(y=1) = L(t) = beta + H(t-),  H(t) = sum_m alpha(K_m) exp(-delta (t - tau_m))   (sem saturação)
# Implementação incremental: H decai exp(-delta*dt) entre sinais; salto alpha(K) a cada ocorrência de j;
# saturação opcional |H| <= hbar aplicada no instante do salto. Marca K ~ Bernoulli(kappa); alpha(0)=0.
# Convenção: um sinal só "vê" ocorrências em instantes ESTRITAMENTE anteriores.
# Esquemas: "fixed", "jitter", "twolag" (sinal extra em tau+extra_lag após ocorrência em sinal regular),
#           "paired" (blocos de 2 sinais separados por pair_u, blocos separados por pair_gap).
#           Estudo 2 (Emenda 4): "random" (T sinais, espaçamentos exponenciais de média dt) e "eventcont"
#           (como "twolag", com sinal extra em tau + 0.2*dt por padrão).
# RNG: sementes por (master_seed, cell_id, rep) via set.seed; NÃO é igual bit a bit ao Python
# (a comparação R x Python é determinística no logit e estatística nos momentos).

logit_from_history <- function(beta, alpha, delta, event_times, event_marks, probe_times, hbar = Inf) {
  ord <- order(event_times); et <- event_times[ord]; ek <- event_marks[ord]
  out <- numeric(length(probe_times)); h <- 0; t_prev <- NA_real_; j <- 1L; ne <- length(et)
  for (m in seq_along(probe_times)) {
    t <- probe_times[m]
    while (j <= ne && et[j] < t) {
      tau <- et[j]
      if (!is.na(t_prev)) h <- h * exp(-delta * (tau - t_prev))
      t_prev <- tau
      h <- max(-hbar, min(hbar, h + (if (ek[j] == 1) alpha else 0)))
      j <- j + 1L
    }
    out[m] <- beta + (if (!is.na(t_prev)) h * exp(-delta * (t - t_prev)) else 0)
  }
  out
}

logit_direct_sum <- function(beta, alpha, delta, event_times, event_marks, probe_times) {
  vapply(probe_times, function(t) {
    keep <- event_times < t
    beta + sum(ifelse(event_marks[keep] == 1, alpha, 0) * exp(-delta * (t - event_times[keep])))
  }, numeric(1))
}

simulate_person <- function(p, times, extra_lag = NULL, init_events = NULL) {
  # p: list(beta, alpha, delta, kappa = 0.7, hbar = Inf). init_events: data.frame(time, mark) opcional.
  if (is.null(p$kappa)) p$kappa <- 0.7
  if (is.null(p$hbar)) p$hbar <- Inf
  h <- 0; pending <- 0; t_last <- NA_real_
  advance <- function(t) {
    if (is.na(t_last)) { t_last <<- t }
    else if (t > t_last) {
      h <<- max(-p$hbar, min(p$hbar, h + pending)) * exp(-p$delta * (t - t_last))
      pending <<- 0; t_last <<- t
    }
  }
  jump <- function(k) if (k == 1) p$alpha else 0
  if (!is.null(init_events) && nrow(init_events) > 0) {
    io <- order(init_events$time)
    for (i in io) { advance(init_events$time[i]); pending <- pending + jump(init_events$mark[i]) }
  }
  reg <- sort(as.numeric(times)); ir <- 1L; ext <- numeric(0)
  cap <- 2L * length(reg) + 5L
  o_t <- numeric(cap); o_y <- integer(cap); o_k <- integer(cap); o_L <- numeric(cap); o_h <- numeric(cap)
  o_x <- logical(cap); n <- 0L
  repeat {
    has_r <- ir <= length(reg); has_e <- length(ext) > 0
    if (!has_r && !has_e) break
    if (has_r && (!has_e || reg[ir] <= min(ext))) { t <- reg[ir]; ir <- ir + 1L; is_extra <- FALSE }
    else { k <- which.min(ext); t <- ext[k]; ext <- ext[-k]; is_extra <- TRUE }
    if (!is.na(t_last) && t < t_last - 1e-12) stop("sinal anterior ao histórico inicial")
    advance(t)
    L <- p$beta + h
    y <- as.integer(runif(1) < plogis(L)); mk <- -1L
    n <- n + 1L; o_t[n] <- t; o_h[n] <- h; o_L[n] <- L; o_x[n] <- is_extra
    if (y == 1L) {
      mk <- as.integer(runif(1) < p$kappa)
      pending <- pending + jump(mk)
      if (!is.null(extra_lag) && !is_extra) ext <- c(ext, t + extra_lag)
    }
    o_y[n] <- y; o_k[n] <- mk
  }
  idx <- seq_len(n)
  data.frame(time = o_t[idx], y = o_y[idx], mark = o_k[idx], logit = o_L[idx], h = o_h[idx], is_extra = o_x[idx])
}

make_times <- function(T, dt, scheme = "fixed", jitter = 0.5, pair_u = NULL, pair_gap = NULL) {
  if (scheme == "paired") {
    if (is.null(pair_u)) pair_u <- dt
    if (is.null(pair_gap)) stop("paired exige pair_gap")
    b <- seq_len(T %/% 2) * pair_gap
    return(sort(c(b, b + pair_u)))
  }
  if (scheme %in% c("fixed", "twolag", "eventcont")) return(dt * seq_len(T))
  if (scheme == "jitter") return(cumsum(dt * (1 + runif(T, -jitter, jitter))))
  if (scheme == "random") return(cumsum(rexp(T, rate = 1 / dt)))   # Estudo 2: Poisson homogêneo, média dt
  stop("esquema desconhecido: ", scheme)
}

mu_logdelta_from_ratio <- function(delta_dt, dt) log(delta_dt / dt)

draw_population <- function(N, mu_alpha, tau_alpha, mu_logdelta, tau_logdelta, rho = 0, beta = -0.5, tau_beta = 0) {
  z1 <- rnorm(N); z2 <- rnorm(N)
  list(alpha = mu_alpha + tau_alpha * z1,
       log_delta = mu_logdelta + tau_logdelta * (rho * z1 + sqrt(1 - rho^2) * z2),
       beta = beta + tau_beta * rnorm(N))
}

simulate_panel <- function(master_seed, cell_id, rep, N, T, dt, scheme = "fixed",
                           mu_alpha = 0.7, tau_alpha = 0.25, delta_dt = 0.5, tau_logdelta = 0.5, rho = 0,
                           beta = -0.5, tau_beta = 0, kappa = 0.7, hbar = Inf, jitter = 0.5,
                           extra_lag = NULL, pair_u = NULL, pair_gap = NULL) {
  if (scheme == "twolag" && is.null(extra_lag)) extra_lag <- 2.5 * dt
  if (scheme == "eventcont" && is.null(extra_lag)) extra_lag <- 0.2 * dt   # Estudo 2
  if (!scheme %in% c("twolag", "eventcont")) extra_lag <- NULL
  if (scheme == "paired" && is.null(pair_gap)) pair_gap <- 8 * dt / delta_dt
  set.seed((master_seed * 1000003 + cell_id * 10007 + rep) %% 2147483647)
  pop <- draw_population(N, mu_alpha, tau_alpha, mu_logdelta_from_ratio(delta_dt, dt), tau_logdelta, rho, beta, tau_beta)
  parts <- vector("list", N)
  for (i in seq_len(N)) {
    p <- list(beta = pop$beta[i], alpha = pop$alpha[i], delta = exp(pop$log_delta[i]), kappa = kappa, hbar = hbar)
    r <- simulate_person(p, make_times(T, dt, scheme, jitter, pair_u, pair_gap), extra_lag = extra_lag)
    r$cell_id <- cell_id; r$rep <- rep; r$person <- i - 1L
    r$alpha_true <- p$alpha; r$delta_true <- p$delta; r$beta_true <- p$beta
    parts[[i]] <- r
  }
  do.call(rbind, parts)
}
