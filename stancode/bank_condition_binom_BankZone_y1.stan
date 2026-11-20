
data {
  int<lower=1> n_obs; 		// Total number of deployments
  int<lower=1> n_site; 		// Total number of sites
  int<lower=1> n_survey; 	// Total nubmber of surveys
  int<lower=1> n_flowband; 	// Total number of flowbands
//  array[n_obs] real Q; 		// Scaled discharge data (Q)
  array[n_obs] real W; 		// Scaled number of days inundated (elevation > 0) (W)
  array[n_obs] real M; 		// Scaled number of days with elevation within 10cm (M)
  array[n_obs] real Wd; 		// Scaled number of days inundated (elevation > 0) (W)
  array[n_obs] real Md; 		// Scaled number of days with elevation within 10cm (M)
  array[n_obs] int<lower=1> site; 	// Site number of a deployment
  array[n_obs] int<lower=1> survey; 	// Survey number of a deployment
  array[n_obs] int<lower=1> flowband; 	// Flowband number of a deployment
  array[n_obs] int<lower=0,upper=1> y; 	// Occurrence of (y) - take only binary values
}

parameters {
  // Hierarchical effects for discharge:
  
  // Intercepts
  real mu_a_W; 	// Global intercept for inundation model (W)
  real<lower=0> sigma_a_W; 	// Standard deviation of site-level effect of W
  vector[n_flowband] a_W_raw; 	// Site-level raw effect of W
  
  // Fixed effects:
  real mu_beta_W; 	// Global effect of discharge (eff.Q)
  real<lower=0> sigma_beta_W; 	// Standard deviation of site-level effect of W
  vector[n_flowband] beta_W_raw; 	// Site-level raw effect of W
  
  // Transect effects:
  vector[n_survey] a_survey_W_raw; 	// Raw transect effect
  real<lower=0> sigma_survey_W; 	// Standard deviation of global transect effect
  
  // Site effects:
  vector[n_site] a_site_W_raw; 	// Raw site effect
  real<lower=0> sigma_site_W; 	// Standard deviation of global site effect
  
  // Hierarchical effects for notching:
  
  // Intercepts
  real mu_a_M; 	// Global intercept for notching model (M)
  real<lower=0> sigma_a_M; 	// Standard deviation of site-level effect of M
  vector[n_flowband] a_M_raw; 	// Site-level raw effect of M
  
  // Fixed effects:
  real mu_beta_M; 	// Global effect of discharge (eff.Q)
  real<lower=0> sigma_beta_M; 	// Standard deviation of site-level effect of M
  vector[n_flowband] beta_M_raw; 	// Site-level raw effect of M
  
  // Transect effects:
  vector[n_survey] a_survey_M_raw; 	// Raw transect effect
  real<lower=0> sigma_survey_M; 	// Standard deviation of global transect effect
  
  // Site effects:
  vector[n_site] a_site_M_raw; 	// Raw site effect
  real<lower=0> sigma_site_M; 	// Standard deviation of global site effect
}

transformed parameters {
    // Non-centered parameterisation for hierarchical models fit with Hamiltonian Monte Carlo
    // (e.g.) site_raw ~ std_normal() implies a_site ~ normal(0, sigma_site)
    // See Neal's Funnel: https://mc-stan.org/docs/stan-users-guide/reparameterization.html
    
  // Hierarchical effects for discharge:
  vector[n_flowband] a_W = mu_a_W + a_W_raw * sigma_a_W; 	// intercept effect of flowband inundation
  vector[n_flowband] beta_W = mu_beta_W + beta_W_raw * sigma_beta_W; 		// Effect of inundation
  vector[n_survey] a_survey_W = a_survey_W_raw * sigma_survey_W; 	// Random effect of each year
  vector[n_site] a_site_W = a_site_W_raw * sigma_site_W; 	// Random effect of each site
  vector[n_obs] mu_W; // Probability of y (inundation)

  // Hierarchical effects for notching:
  vector[n_flowband] a_M = mu_a_M + a_M_raw * sigma_a_M; 	// intercept effect of flowband notching
  vector[n_flowband] beta_M = mu_beta_M + beta_M_raw * sigma_beta_M; 		// Effect of notching
  vector[n_survey] a_survey_M = a_survey_M_raw * sigma_survey_M; 	// Random effect of each year
  vector[n_site] a_site_M = a_site_M_raw * sigma_site_M; 	// Random effect of each site
  vector[n_obs] mu_M; // Probability of y (notching)

  // Fitting the linear predictor:
  for (i in 1:n_obs){
    mu_W[i] = a_W[flowband[i]] + beta_W[flowband[i]] * W[i] + a_survey_W[survey[i]] + a_site_W[site[i]]; // Inundation mu
    mu_M[i] = a_M[flowband[i]] + beta_M[flowband[i]] * M[i] + a_survey_M[survey[i]] + a_site_M[site[i]]; // Notching mu
  }
}

model {
  ### Hierarchical effects for discharge:
  # Intercept effects:
  a_W_raw ~ std_normal(); // Site-level raw effect of W
  sigma_a_W ~ student_t(3, 0, 1); // Standard deviation of site-level effect of W
  mu_a_W ~ std_normal(); // Global intercept for inundation model (W)
  
  # Hierarchical effects for inundation
  mu_beta_W ~ std_normal(); // Global intercept for notching model (W)
  beta_W_raw ~ std_normal(); // Site-level raw effect of W
  sigma_beta_W ~ student_t(3, 0, 1); // Standard deviation of site-level effect of W
  
  # Transect effects:
  a_survey_W_raw ~ std_normal(); // Raw transect effect
  sigma_survey_W ~ student_t(3, 0, 1); // Standard deviation of global transect effect
  
  # Site effects:
  a_site_W_raw ~ std_normal(); // Raw site effect
  sigma_site_W ~ student_t(3, 0, 1); // Standard deviation of global site effect
  
  ### Hierarchical effects for notching:
  # Intercept effects:
  a_M_raw ~ std_normal(); // Site-level raw effect of M
  sigma_a_M ~ student_t(3, 0, 1); // Standard deviation of site-level effect of M
  mu_a_M ~ std_normal(); // Global intercept for notching model (M)
  
  # Hierarchical effects for notching
  mu_beta_M ~ std_normal(); // Global intercept for notching model (M)
  beta_M_raw ~ std_normal(); // Site-level raw effect of M
  sigma_beta_M ~ student_t(3, 0, 1); // Standard deviation of site-level effect of M
  
  // Transect effect:
  a_survey_M_raw ~ std_normal(); // Raw transect effect
  sigma_survey_M ~ std_normal(); // Standard deviation of global transect effect
  
  // Site effect:
  a_site_M_raw ~ std_normal(); // Raw site effect
  sigma_site_M ~ std_normal(); // Standard deviation of global site effect
  
  for (i in 1:n_obs){
    // Presence/absence of erosion/deposition
    target += bernoulli_logit_lpmf(y[i] | mu_W[i]);
    target += bernoulli_logit_lpmf(y[i] | mu_M[i]);
  }
}
generated quantities{
  vector[n_obs] mu_Wd;
  vector[n_obs] mu_Md;
  vector[n_obs] y_pred_W;
  vector[n_obs] y_pred_M;
  vector[n_obs] y_pred_Wd;
  vector[n_obs] y_pred_Md;
  for (i in 1:n_obs){
      
    // Counterfactual no e-flow probabilities
    mu_Wd[i] = a_W[flowband[i]] + beta_W[flowband[i]] * Wd[i] + a_survey_W[survey[i]] + a_site_W[site[i]]; // Inundation no e-flow
    mu_Md[i] = a_M[flowband[i]] + beta_M[flowband[i]] * Md[i] + a_survey_M[survey[i]] + a_site_M[site[i]]; // Inundation no e-flow; // Notching mu
          
    // Predicted occurrences
    y_pred_W[i] = bernoulli_rng(inv_logit(mu_W[i]));
    y_pred_M[i] = bernoulli_rng(inv_logit(mu_M[i]));
      
    // Predicted occurrences (no e-flow):
    y_pred_Wd[i] = bernoulli_rng(inv_logit(mu_Wd[i]));
    y_pred_Md[i] = bernoulli_rng(inv_logit(mu_Md[i]));
    
  }
}
