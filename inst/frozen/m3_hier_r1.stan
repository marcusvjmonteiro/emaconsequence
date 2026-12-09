// M3 hierárquico, regime R1 (marcas observadas, sem erro; sem saturação).
// Verossimilhança exata condicional ao histórico etiquetado (formalização v3, Prop. 3.1):
//   logit P(y_m = 1) = beta_i + H_m,   H_m = (H_{m-1} + alpha_i * zprev_m) * exp(-delta_i * dt_m)
// onde zprev_m = 1 se o sinal anterior da mesma pessoa foi ocorrência de j com marca K=1 (alpha(0)=0).
// Equivale à soma  sum_m alpha * exp(-delta (t - tau_m))  (checado em tests/testthat/test_stan_m3.R).
// Parâmetros individuais não centrados; (alpha_i, log delta_i) normal bivariada com correlação rho.
// Os hiperparâmetros das priors vêm como dados para permitir a análise de sensibilidade a prior.
data {
  int<lower=1> N;
  int<lower=1> M;
  array[M] int<lower=1, upper=N> pid;          // ordenado por pessoa e, dentro dela, por tempo
  array[M] int<lower=0, upper=1> y;
  vector<lower=0>[M] dt;                        // tempo desde o sinal anterior da mesma pessoa (0 no primeiro)
  array[M] int<lower=0, upper=1> zprev;
  array[M] int<lower=0, upper=1> is_first;
  real prior_mu_beta_mean;
  real<lower=0> prior_mu_beta_sd;
  real prior_mu_alpha_mean;
  real<lower=0> prior_mu_alpha_sd;
  real prior_mu_logdelta_mean;
  real<lower=0> prior_mu_logdelta_sd;
  real<lower=0> prior_tau_beta_sd;
  real<lower=0> prior_tau_alpha_sd;
  real<lower=0> prior_tau_logdelta_sd;
  int<lower=0, upper=1> prior_only;
  int<lower=0, upper=1> compute_loglik;
}
transformed data {
  // computational helpers only (same likelihood): zprev as real, mask that resets H at each person's first signal
  vector[M] zprev_v = to_vector(zprev);
  vector[M] keep = 1.0 - to_vector(is_first);
}
parameters {
  real mu_beta;
  real mu_alpha;
  real mu_logdelta;
  real<lower=0> tau_beta;
  real<lower=0> tau_alpha;
  real<lower=0> tau_logdelta;
  real<lower=-1, upper=1> rho;
  vector[N] z_beta;
  vector[N] z_alpha;
  vector[N] z_delta;
}
transformed parameters {
  vector[N] beta_p = mu_beta + tau_beta * z_beta;
  vector[N] alpha_p = mu_alpha + tau_alpha * z_alpha;
  vector[N] logdelta_p = mu_logdelta + tau_logdelta * (rho * z_alpha + sqrt(1 - square(rho)) * z_delta);
  vector[N] delta_p = exp(logdelta_p);
}
model {
  mu_beta ~ normal(prior_mu_beta_mean, prior_mu_beta_sd);
  mu_alpha ~ normal(prior_mu_alpha_mean, prior_mu_alpha_sd);
  mu_logdelta ~ normal(prior_mu_logdelta_mean, prior_mu_logdelta_sd);
  tau_beta ~ normal(0, prior_tau_beta_sd);
  tau_alpha ~ normal(0, prior_tau_alpha_sd);
  tau_logdelta ~ normal(0, prior_tau_logdelta_sd);
  rho ~ normal(0, 0.5);
  z_beta ~ std_normal();
  z_alpha ~ std_normal();
  z_delta ~ std_normal();
  if (prior_only == 0) {
    // vectorised exp and likelihood; only the scalar recursion H_m = (H_{m-1} + alpha*zprev_m) * decay_m stays a loop.
    // At a first signal keep = 0, so decay = 0 and H resets to 0 (identical to the explicit reset).
    vector[M] decay = exp(-(delta_p[pid] .* dt)) .* keep;
    vector[M] aj = alpha_p[pid] .* zprev_v;
    vector[M] hvec;
    real hh = 0;
    for (m in 1:M) {
      hh = (hh + aj[m]) * decay[m];
      hvec[m] = hh;
    }
    target += bernoulli_logit_lpmf(y | beta_p[pid] + hvec);
  }
}
generated quantities {
  vector[compute_loglik == 1 ? M : 0] log_lik;
  real ll_total = 0;
  if (compute_loglik == 1) {
    real hg = 0;
    for (m in 1:M) {
      int i = pid[m];
      if (is_first[m] == 1) {
        hg = 0;
      } else {
        hg = (hg + alpha_p[i] * zprev[m]) * exp(-delta_p[i] * dt[m]);
      }
      log_lik[m] = bernoulli_logit_lpmf(y[m] | beta_p[i] + hg);
      ll_total += log_lik[m];
    }
  }
}
