// The following Stan model is designed to analyze presence/absence data of multiple taxa across different sites, 
// accounting for the effects of an impact (e.g., spring fresh) and a temporal factor (e.g., before vs. after the impact). 
// The model includes site-specific random effects and allows for interactions between the impact and temporal factors.

data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa
  int<lower=1> n_site;                            // Number of sites in study
  array[n_obs] int<lower=1> site_no; // Site number
  array[n_obs] int<lower=1> year_no; // Year number
  vector[n_obs] I; // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A; // After impact (after spring fresh = 1, before = 0)
  array[n_obs, n_taxa] int<lower=0> y; // presence/absence matrix
//  vector[n_obs, n_taxa] s; // subsampling proportion matrix
}

parameters {
  // Global parameters:
  real alpha; // Global intercept
  matrix[n_obs, n_taxa] epsilon; // Observation-level error
  
  // Fixed-effects parameters:
  vector[n_taxa] beta_I; // Coefficient for impact
  vector[n_taxa] beta_A; // Coefficient for after impact
  vector[n_taxa] beta_baci; // Coefficient for BACI interaction
  
  // Random effects:
  real mu_taxon; // Mean species effect
  vector[n_taxa] a_taxon_raw; // Taxon-level raw effects
  real<lower=0> taxon_scale; // Scale for taxon-level effects
  
  real mu_site; // Mean site effect
  vector[n_site] a_site_raw; // Site-specific effects
  real<lower=0> a_site_scale; // Scale for site-specific effects
  
  real mu_year; // Mean year effect
  vector[n_year] a_year_raw; // year-specific effects
  real<lower=0> a_year_scale; // Scale for year-specific effects
}

transformed parameters {
  matrix[n_obs, n_taxa] mu; // Linear predictor
  vector[n_site] a_site = mu_site + a_site_scale * a_site_raw; // Site-specific effects
  vector[n_year] a_year = mu_year + a_year_scale * a_year_raw; // Year-specific effects
  vector[n_taxa] a_taxon = mu_taxon + taxon_scale * a_taxon_raw; // Taxon-specific effects
  
  // Calculate linear predictor
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      mu[i, j] = alpha
                 + beta_I[j] * I[i] 
                 + beta_A[j] * A[i] 
                 + beta_baci[j] * I[i] * A[i]
                 + a_site[site_no[i]]
                 + a_year[year_no[i]]
                 + a_taxon[j]
                 + epsilon[i, j];
    }
  }
}

model {
  // Fixed effect priors
  alpha ~ std_normal();
  beta_I ~ std_normal();
  beta_A ~ std_normal();
  beta_baci ~ std_normal();
  
  // Random effect priors
  mu_site ~ std_normal();
  a_site_raw ~ std_normal();
  a_site_scale ~ normal(1, 0.25);
  
  mu_year ~ std_normal();
  a_year_raw ~ std_normal();
  a_year_scale ~ normal(1, 0.25);
  
  mu_taxon ~ std_normal();
  a_taxon_raw ~ std_normal();
  taxon_scale ~ normal(1, 0.25);
  
  // Residual error
  to_vector(epsilon) ~ std_normal();
  
  // Likelihood
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      y[i, j] ~ bernoulli_logit(mu[i, j]);
    }
  }
}

generated quantities {
  matrix[n_obs, n_taxa] y_pred; // Replicated presence/absence matrix
  
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      y_pred[i, j] = bernoulli_logit_rng(mu[i, j]);
    }
  }
}

