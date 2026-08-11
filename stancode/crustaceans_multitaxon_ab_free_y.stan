
data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa
  int<lower=1> n_site;                            // Number of sites in study
  int<lower=1> n_year;                            // Number of years in study
  array[n_obs] int<lower=1> site_no; // Site numbers
  array[n_obs] int<lower=1> year_no; // Year numbers
  vector[n_obs] I; // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A; // After impact (after spring fresh = 1, before = 0)
  array[n_obs, n_taxa] int<lower=0> y; // presence/absence matrix
//  vector[n_obs, n_taxa] s; // subsampling proportion matrix
}

parameters {
  // Global parameters:
  // matrix[n_obs, n_taxa] epsilon; // Observation-level error
  
  real mu_taxon; // Global mean for taxa
  real<lower=0> scale_taxon; // Scale for taxa
  vector[n_taxa] a_taxon_raw; // Taxon-specific intercepts
  
  // Site-specific parameters:
  real mu_beta_I; // Coefficient for impact
  matrix[n_year, n_taxa] beta_I_raw; // Coefficients for impact by site
  real<lower=0> scale_beta_I; // Coefficient for impact
  
  real mu_beta_A; // Coefficient for after impact
  matrix[n_year, n_taxa] beta_A_raw; // Coefficients for after impact by site
  real<lower=0> scale_beta_A; // Coefficient for after impact

  real mu_beta_baci; // Coefficient for BACI interaction
  matrix[n_year, n_taxa] beta_baci_raw; // Coefficients for BACI interaction by site
  real<lower=0> scale_beta_baci; // Coefficient for BACI interaction
  
  // vector[n_taxa] beta_I; // Coefficient for impact
  // vector[n_taxa] beta_A; // Coefficient for after impact
  // vector[n_taxa] beta_baci; // Coefficient for BACI interaction
  
  real<lower=0> scale_site; // Scale for site effect
  vector[n_site] a_site_raw; // Site-specific effects
  
  real<lower=0> scale_year; // Scale for year effect
  vector[n_year] a_year_raw; // Year-specific effects
}

transformed parameters {
  matrix[n_obs, n_taxa] mu; // Linear predictor
  matrix[n_year, n_taxa] beta_I = mu_beta_I + scale_beta_I * beta_I_raw; // Coefficients for impact by site
  matrix[n_year, n_taxa] beta_A = mu_beta_A + scale_beta_A * beta_A_raw; // Coefficients for after impact by site
  matrix[n_year, n_taxa] beta_baci = mu_beta_baci + scale_beta_baci * beta_baci_raw; // Coefficients for BACI interaction by site
  vector[n_site] a_site = scale_site * a_site_raw; // Site-specific effects
  vector[n_year] a_year = scale_year * a_year_raw; // Year-specific effects
  vector[n_taxa] a_taxon = mu_taxon + scale_taxon * a_taxon_raw; // Taxon-specific intercepts
  
  // Calculate linear predictor
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      mu[i, j] = a_taxon[j] 
                 + beta_I[year_no[i],j] * I[i] 
                 + beta_A[year_no[i],j] * A[i] 
                 + beta_baci[year_no[i],j] * I[i] * A[i]
                 + a_site[site_no[i]]
                 + a_year[year_no[i]];
                 // + epsilon[i, j];
    }
  }
}

model {
  // Priors
  mu_taxon ~ std_normal();
  scale_taxon ~ student_t(3, 0, 1);
  a_taxon_raw ~ std_normal();
  
  // beta_I ~ std_normal();
  // beta_A ~ std_normal();
  // beta_baci ~ std_normal();
  
  mu_beta_I ~ std_normal();
  scale_beta_I ~ student_t(3, 0, 1);
  to_vector(beta_I_raw) ~ std_normal();
  
  mu_beta_A ~ std_normal();
  scale_beta_A ~ student_t(3, 0, 1);
  to_vector(beta_A_raw) ~ std_normal();
  
  mu_beta_baci ~ std_normal();
  scale_beta_baci ~ student_t(3, 0, 1);
  to_vector(beta_baci_raw) ~ std_normal();
  
  scale_site ~ student_t(3, 0, 1);
  a_site_raw ~ std_normal();
  
  scale_year ~ student_t(3, 0, 1);
  a_year_raw ~ std_normal();
  
  // to_vector(epsilon) ~ std_normal();
  
  // Likelihood
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      y[i, j] ~ poisson(exp(mu[i, j]));
    }
  }
}

generated quantities {
  matrix[n_obs, n_taxa] y_pred; // Replicated presence/absence matrix
  
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      y_pred[i, j] = poisson_log_rng(mu[i, j]);
    }
  }
}

