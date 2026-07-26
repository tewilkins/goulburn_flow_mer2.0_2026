
data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa
  int<lower=1> n_site;                            // Number of sites in study
  array[n_obs] int<lower=1> site_no; // Site numbers
  vector[n_obs] I; // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A; // After impact (after spring fresh = 1, before = 0)
  array[n_obs, n_taxa] int<lower=0> y; // presence/absence matrix
//  vector[n_obs, n_taxa] s; // subsampling proportion matrix
}

parameters {
  // Global parameters:
  vector[n_taxa] alpha; // Intercept
  matrix[n_obs, n_taxa] epsilon; // Observation-level error
  
  // Site-specific parameters:
  vector[n_taxa] mu_beta_I; // Coefficient for impact
  matrix[n_site, n_taxa] beta_I_raw; // Coefficients for impact by site
  
  vector[n_taxa] mu_beta_A; // Coefficient for after impact
  matrix[n_site, n_taxa] beta_A_raw; // Coefficients for after impact by site
  
  vector[n_taxa] mu_beta_baci; // Coefficient for BACI interaction
  matrix[n_site, n_taxa] beta_baci_raw; // Coefficients for BACI interaction by site
  
  vector[n_taxa] mu_site; // Mean site effect
  matrix[n_site, n_taxa] a_site_raw; // Site-specific effects
}

transformed parameters {
  matrix[n_obs, n_taxa] mu; // Linear predictor
  matrix[n_site, n_taxa] beta_I; // Coefficients for impact by site
  matrix[n_site, n_taxa] beta_A; // Coefficients for after impact by site
  matrix[n_site, n_taxa] beta_baci; // Coefficients for BACI interaction by site
  matrix[n_site, n_taxa] a_site; // Site-specific effects
  
  // Calculate linear predictor
  for (j in 1:n_taxa) { 
    for (k in 1:n_site) {
      beta_I[k, j] = mu_beta_I[j] + beta_I_raw[k, j];
      beta_A[k, j] = mu_beta_A[j] + beta_A_raw[k, j];
      beta_baci[k, j] = mu_beta_baci[j] + beta_baci_raw[k, j];
      a_site[k, j] = mu_site[j] + a_site_raw[k, j];
    }
  }
  
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      mu[i, j] = alpha[j] 
                 + beta_I[site_no[i], j] * I[i] 
                 + beta_A[site_no[i], j] * A[i] 
                 + beta_baci[site_no[i], j] * I[i] * A[i]
                 + a_site[site_no[i], j]
                 + epsilon[i, j];
    }
  }
}

model {
  // Priors
  alpha ~ std_normal();
  
  mu_beta_I ~ std_normal();
  to_vector(beta_I_raw) ~ std_normal();
  
  mu_beta_A ~ std_normal();
  to_vector(beta_A_raw) ~ std_normal();
  
  mu_beta_baci ~ std_normal();
  to_vector(beta_baci_raw) ~ std_normal();
  
  mu_site ~ std_normal();
  to_vector(a_site_raw) ~ std_normal();
  
  to_vector(epsilon) ~ std_normal();
  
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

