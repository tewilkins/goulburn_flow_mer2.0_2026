// Model for predicting lipid content in Paratya sp. - Normal distribution

data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_site;                            // Number of sites in study
  int<lower=1> n_year;                            // Number of years in study
  array[n_obs] int<lower=1> site_no;              // Site numbers
  array[n_obs] int<lower=1> year_no;              // Year numbers
  vector[n_obs] I;                                // Impact (spring fresh = 1, no delivery = 0)
  vector[n_obs] A;                                // After impact (after spring fresh = 1, before = 0)
  vector[n_obs] y;                                // Response variable (e.g., lipid content)
}

parameters {
  // Global parameters:
  real alpha; // Intercept
  real<lower=0> phi; // Standard deviation of the residuals
  
  // Site-specific parameters:
  real<lower=0> scale_beta_I; // Coefficient for impact group
  real<lower=0> scale_beta_A; // Coefficient for after impact
  real<lower=0> scale_beta_baci; // Coefficient for BACI interaction
  
  vector[n_year] beta_I_raw; // Raw coefficients for impact group
  vector[n_year] beta_A_raw; // Raw coefficients for after impact
  vector[n_year] beta_baci_raw; // Raw coefficients for BACI interaction
  
  real mu_beta_I; // Mean coefficient for impact group
  real mu_beta_A; // Mean coefficient for after impact
  real mu_beta_baci; // Mean coefficient for BACI interaction
  
  // Random effects of site
  // real mu_site; // Mean site effect
  vector[n_site] a_site_raw; // Site-specific effects
  real<lower=0> a_site_scale; // Scale for site effects
  
  // Random effects of year
  // vector[n_year] a_year_raw; // Year-specific effects
  // real<lower=0> a_year_scale; // Scale for year effects
}

transformed parameters {
  // Transform raw parameters to actual coefficients
  vector[n_site] a_site = a_site_scale * a_site_raw;
  // vector[n_year] a_year = a_year_raw * a_year_scale; // Year effects are set to zero for identifiability
  
  // Random BACI effects:
  vector[n_year] beta_I = mu_beta_I + beta_I_raw * scale_beta_I; // Year-specific effects for impact
  vector[n_year] beta_A = mu_beta_A + beta_A_raw * scale_beta_A; // Year-specific effects for after impact
  vector[n_year] beta_baci = mu_beta_baci + beta_baci_raw * scale_beta_baci; // Year-specific effects for BACI interaction
  
  // likelihood mu:
  vector[n_obs] mu; 
  vector[n_obs] p; // Probability for beta distribution
  
  for (i in 1:n_obs) {
    mu[i] = alpha 
            + beta_I[year_no[i]] * I[i] 
            + beta_A[year_no[i]] * A[i] 
            + beta_baci[year_no[i]] * I[i] * A[i] 
            + a_site[site_no[i]];
    p[i] = inv_logit(mu[i]); // Transform to probability scale for beta distribution
  }
}

model {
  // Priors
  alpha ~ std_normal();
  beta_I_raw ~ std_normal();
  beta_A_raw ~ std_normal();
  beta_baci_raw ~ std_normal();
  
  scale_beta_I ~ student_t(3, 0, 1);
  scale_beta_A ~ student_t(3, 0, 1);
  scale_beta_baci ~ student_t(3, 0, 1);
  
  mu_beta_I ~ std_normal();
  mu_beta_A ~ std_normal();
  mu_beta_baci ~ std_normal();
  
  // Random effects:
  // mu_site ~ std_normal();
  a_site_raw ~ std_normal();
  a_site_scale ~ student_t(3, 0, 1);
  
  // a_year_raw ~ std_normal();
  // a_year_scale ~ student_t(3, 0, 1);
  
  // Standard deviation
  phi ~ gamma(2,0.1);

  // Likelihood
  for (i in 1:n_obs) {
    // Lipids should be drawn from a beta distribution:
    y[i] ~ beta(p[i] * phi,(1 - p[i]) * phi);
  }
}

generated quantities {
  // Predicted values
  vector[n_obs] y_pred;
  
  for (i in 1:n_obs) {
    y_pred[i] = beta_rng(p[i] * phi, (1 - p[i]) * phi);
  }
  
  // Calculate R-squared
  real y_mean = mean(y);
  real ss_total = sum(square(y - y_mean));
  real ss_residual = sum(square(y - p));
  real r_squared = 1 - (ss_residual / ss_total);
}
