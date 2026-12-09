# Ajuste e diagnóstico. Regra de convergência do plano (§3 M): R-hat <= 1,01; ESS bulk e cauda >= 400;
# divergências <= 0,5% das iterações. Falha = qualquer uma violada ou erro de execução.
suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })

# Compilação (só forma computacional; o modelo estatístico não muda).
# - m3_file: "m3_hier_r1.stan" (referência, usado pelos testes) ou "m3_hier_r1_rs.stan" (mesmo modelo, reduce_sum; usado pelo piloto).
#   O rs é compilado com STAN_THREADS; com threads_per_chain = 1 roda em série.
# - Flags nativas (efficiency_report, seção 6/8): -march=native e STAN_NO_RANGE_CHECKS, ~10-14% menos tempo por gradiente.
#   Não alteram a posterior. Desligue com P2_NATIVE=0. Não aplicadas no Windows (RTools).
# No Windows, o make do CmdStan quebra com espaços no caminho (a pasta do projeto tem espaços).
# Por isso os .stan são copiados para uma pasta sem espaços e compilados lá; o executável não fica no repositório.
# Fora do Windows o diretório é um cache persistente: o executável só é recompilado se o .stan mudar (md5).
compile_models <- function(stan_dir = "stan", m3_file = "m3_hier_r1.stan") {
  win <- .Platform$OS.type == "windows"
  native <- !win && Sys.getenv("P2_NATIVE", "1") != "0"
  dest <- if (win) file.path(Sys.getenv("LOCALAPPDATA"), "p2_stan") else
    file.path(Sys.getenv("P2_STAN_CACHE", file.path(Sys.getenv("HOME"), ".cache", "p2_stan")), if (native) "native" else "generic")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  files <- unique(c(m3_file, "lagged_logit_hier.stan", "ar1_dsem_hier.stan"))
  for (f in files) {
    src <- file.path(stan_dir, f); dst <- file.path(dest, f)
    if (!file.exists(dst) || unname(tools::md5sum(src)) != unname(tools::md5sum(dst))) file.copy(src, dst, overwrite = TRUE)
  }
  if (grepl(" ", dest)) warning("caminho de compilação com espaços: ", dest)
  cpp <- if (native) list(STAN_NO_RANGE_CHECKS = "true", CXXFLAGS_OPTIM = "-O3 -march=native -mtune=native") else list()
  m3 <- cmdstan_model(file.path(dest, m3_file), quiet = TRUE,
                      cpp_options = if (m3_file == "m3_hier_r1_rs.stan") c(cpp, list(stan_threads = TRUE)) else cpp)
  list(m3 = m3,
       lag = cmdstan_model(file.path(dest, "lagged_logit_hier.stan"), cpp_options = cpp, quiet = TRUE),
       ar1 = cmdstan_model(file.path(dest, "ar1_dsem_hier.stan"), cpp_options = cpp, quiet = TRUE),
       m3_is_rs = identical(m3_file, "m3_hier_r1_rs.stan"))
}

# init = 0.5: inicialização uniform(-0.5, 0.5) na escala irrestrita em vez de (-2, 2). Evita o modo de falha de cadeia presa em
# tau_logdelta ~ 7 (efficiency_report 5.4); não muda o modelo nem as priors. threads_per_chain só tem efeito no M3 rs.
fit_model <- function(mod, data, chains = 4, iter_warmup = 500, iter_sampling = 500, seed = 1,
                      adapt_delta = 0.9, parallel_chains = chains, init = 0.5, threads_per_chain = NULL, ...) {
  mod$sample(data = data, chains = chains, parallel_chains = parallel_chains, iter_warmup = iter_warmup,
             iter_sampling = iter_sampling, seed = seed, adapt_delta = adapt_delta, refresh = 0,
             show_messages = FALSE, init = init, threads_per_chain = threads_per_chain, ...)
}

convergence_report <- function(fit, pars) {
  s <- fit$summary(pars)
  ds <- fit$diagnostic_summary(quiet = TRUE)
  n_draws <- fit$metadata()$iter_sampling * fit$num_chains()
  n_div <- sum(ds$num_divergent)
  list(max_rhat = max(s$rhat, na.rm = TRUE), min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
       min_ess_tail = min(s$ess_tail, na.rm = TRUE), n_div = n_div, frac_div = n_div / n_draws,
       converged = max(s$rhat, na.rm = TRUE) <= 1.01 && min(s$ess_bulk, na.rm = TRUE) >= 400 &&
         min(s$ess_tail, na.rm = TRUE) >= 400 && n_div / n_draws <= 0.005)
}

POP_PARS <- c("mu_beta", "mu_alpha", "mu_logdelta", "tau_beta", "tau_alpha", "tau_logdelta", "rho")

# Métricas de crista (plano C2/§4.1): correlação posterior entre mu_alpha e mu_logdelta, razão
# SD posterior / SD a priori de mu_logdelta, e correlação posterior média entre alpha_i e log delta_i.
ridge_metrics <- function(fit, data) {
  d <- fit$draws(c("mu_alpha", "mu_logdelta"), format = "draws_matrix")
  out <- list(cor_mu = cor(d[, "mu_alpha"], d[, "mu_logdelta"]),
              sd_ratio_mu_logdelta = sd(d[, "mu_logdelta"]) / data$prior_mu_logdelta_sd)
  A <- fit$draws("alpha_p", format = "draws_matrix"); D <- fit$draws("logdelta_p", format = "draws_matrix")
  out$mean_person_cor <- mean(vapply(seq_len(ncol(A)), function(i) cor(A[, i], D[, i]), numeric(1)), na.rm = TRUE)
  out
}
