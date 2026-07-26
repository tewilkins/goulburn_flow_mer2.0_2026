// The following Stan model is designed to analyze presence/absence data of multiple taxa across different sites, 
// accounting for the effects of an impact (e.g., spring fresh) and a temporal factor (e.g., before vs. after the impact). 
// The model includes site-specific random effects and allows for interactions between the impact and temporal factors.

data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa
  int<lower=1> n_site;                            // Number of sites in study
  int<lower=1> n_year;                            // Number of years in study
  array[n_obs] int<lower=1> site_no; // Site number
  array[n_obs] int<lower=1> year_no; // Year number
  array[n_obs] int<lower=1, upper=n_taxa> taxon_no; // Taxon number
  vector[n_obs] I; // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A; // After impact (after spring fresh = 1, before = 0)
  array[n_obs] int<lower=0, upper=1> y; // presence/absence matrix
//  vector[n_obs, n_taxa] s; // subsampling proportion matrix
}

parameters {
  // Global parameters:
  real alpha; // Global intercept
  vector[n_obs] epsilon; // Observation-level error
  
  // Fixed-effects parameters:
  vector[n_taxa] beta_I; // Coefficient for impact
  matrix[n_taxa, n_site] beta_A; // Coefficient for after impact
  matrix[n_taxa, n_site] beta_baci; // Coefficient for BACI interaction
  
  // Random effects:
  real mu_taxon; // Mean species effect
  vector[n_taxa] a_taxon_raw; // Taxon-level raw effects
  real<lower=0> taxon_scale; // Scale for taxon-level effects
  
  // real mu_site; // Mean site effect
  vector[n_site] a_site_raw; // Site-specific effects
  real<lower=0> a_site_scale; // Scale for site-specific effects
  
  // real mu_year; // Mean year effect
  vector[n_year] a_year_raw; // year-specific effects
  real<lower=0> a_year_scale; // Scale for year-specific effects
  
  // Residual error:
  // vector[n_obs] epsilon_raw; // Observation-level raw error
  // real<lower=0> epsilon_scale; // Scale for observation-level error
}

transformed parameters {
  vector[n_obs] mu; // Linear predictor
  vector[n_site] a_site = a_site_scale * a_site_raw; // Site-specific effects
  vector[n_year] a_year = a_year_scale * a_year_raw; // Year-specific effects
  vector[n_taxa] a_taxon = mu_taxon + taxon_scale * a_taxon_raw; // Taxon-specific effects
  // vector[n_obs] epsilon = epsilon_scale * epsilon_raw; // Observation-level error
  
  // Calculate linear predictor
  for (i in 1:n_obs) {
    mu[i] = alpha
            + beta_I[taxon_no[i]] * I[i] 
            + beta_A[taxon_no[i], site_no[i]] * A[i] 
            + beta_baci[taxon_no[i], site_no[i]] * I[i] * A[i]
            + a_site[site_no[i]]
            + a_year[year_no[i]]
            + a_taxon[taxon_no[i]]
            + epsilon[i];
  }
}

model {
  // Fixed effect priors
  alpha ~ std_normal();
  beta_I ~ std_normal();
  to_vector(beta_A) ~ std_normal();
  to_vector(beta_baci) ~ std_normal();
  
  // Random effect priors
  // mu_site ~ std_normal();
  a_site_raw ~ std_normal();
  a_site_scale ~ normal(0, 0.5);
  
  // mu_year ~ std_normal();
  a_year_raw ~ std_normal();
  a_year_scale ~ normal(0, 0.5);
  
  mu_taxon ~ std_normal();
  a_taxon_raw ~ std_normal();
  taxon_scale ~ normal(0, 0.5);
  
  // Residual error
  // epsilon_raw ~ std_normal();
  // epsilon_scale ~ normal(0, 0.5);
  epsilon ~ normal(0, 0.25);
  
  // Likelihood
  for (i in 1:n_obs) {
    y[i] ~ bernoulli_logit(mu[i]);
  }
}


generated quantities {

  vector[n_obs] p_occ;              // Posterior occurrence probabilities
  array[n_obs] int y_rep;           // Posterior predictive replicate
  vector[n_obs] log_lik;            // Pointwise log-likelihood

  for (i in 1:n_obs) {
    p_occ[i] = inv_logit(mu[i]);
    y_rep[i] = bernoulli_rng(p_occ[i]);
    log_lik[i] = bernoulli_logit_lpmf(y[i] | mu[i]);

  }
}

