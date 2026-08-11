
data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa
  int<lower=1> n_site;                            // Number of sites in study
  int<lower=1> n_year;                            // Number of years in study
  array[n_obs] int<lower=1> site_no; // Site numbers
  array[n_obs] int<lower=1> taxon_no; // Species numbers
  array[n_obs] int<lower=1> year_no; // Year numbers
  vector[n_obs] I; // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A; // After impact (after spring fresh = 1, before = 0)
  array[n_obs] int<lower=0, upper=1> y; // presence/absence list
}

parameters {
  // Global parameters:
  real alpha; // Intercept
  vector[n_obs] epsilon; // Observation-level error
  
  // fixed-efect parameters:
  vector[n_taxa] beta_I; // Coefficient for impact
  vector[n_taxa] beta_A; // Coefficient for after impact
  vector[n_taxa] beta_baci; // Coefficient for BACI interaction
  
  // Random taxon effect:
  real mu_taxon; // Mean taxon effect
  vector[n_taxa] a_taxon_raw; // Taxon-specific effects
  real<lower=0> a_taxon_scale; // Scale for taxon effects
  
  // Site random effects:
  real mu_site; // Mean site effect
  vector[n_site] a_site_raw; // Site-specific effects
  real<lower=0> a_site_scale; // Scale for site effects
  
  // Year random effects:
  real mu_year; // Mean year effect
  vector[n_year] a_year_raw; // Year-specific effects
  real<lower=0> a_year_scale; // Scale for year effects
}

transformed parameters {
  // Transform raw parameters to actual coefficients
  vector[n_site] a_site = mu_site + a_site_scale * a_site_raw;
  vector[n_year] a_year = mu_year + a_year_scale * a_year_raw;
  vector[n_taxa] a_taxon = mu_taxon + a_taxon_scale * a_taxon_raw;
  
  // likelihood mu:
  vector[n_obs] mu;
  
  for (i in 1:n_obs) {
    mu[i] = alpha 
            + beta_I[taxon_no[i]] * I[i] 
            + beta_A[taxon_no[i]] * A[i] 
            + beta_baci[taxon_no[i]] * I[i] * A[i] 
            + a_taxon[taxon_no[i]]
            + a_site[site_no[i]]
            + a_year[year_no[i]]
            + epsilon[i];
  }
}

model {
  // Priors
  alpha ~ std_normal();
  beta_I ~ std_normal();
  beta_A ~ std_normal();
  beta_baci ~ std_normal();
  epsilon ~ std_normal();
  
  // Random effects:
  mu_site ~ std_normal();
  a_site_raw ~ std_normal();
  a_site_scale ~ student_t(3, 0, 1);
  
  mu_year ~ std_normal();
  a_year_raw ~ std_normal();
  a_year_scale ~ student_t(3, 0, 1);
  
  mu_taxon ~ std_normal();
  a_taxon_raw ~ std_normal();
  a_taxon_scale ~ student_t(3, 0, 1);
  
  // Likelihood
  for (i in 1:n_obs) {
      y[i] ~ poisson(exp(mu[i]));
  }
}

generated quantities {
  vector[n_obs] y_pred; // Replicated presence/absence vector
  for (i in 1:n_obs) {
      y_pred[i] = poisson_log_rng(mu[i]);
  }
}

