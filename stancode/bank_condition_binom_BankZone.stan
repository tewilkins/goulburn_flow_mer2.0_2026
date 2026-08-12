
data {
  int<lower=1> n_obs; 		// Total number of deployments
  int<lower=1> n_cases; 		// Total number of deployments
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
  array[n_obs, n_cases] int<lower=0,upper=1> y; 	// Occurrence of (y) - take only binary values
}

parameters {
  // Hierarchical effects for discharge:
  
  // Intercepts
  // vector[n_cases] mu_a_W; 	// Global intercept for inundation model (W)
  // vector<lower=0>[n_cases] sigma_a_W; 	// Standard deviation of site-level effect of W
  // matrix[n_flowband, n_cases] a_W_raw; 	// Site-level raw effect of W
  
  // Fixed effects:
  // vector[n_cases] mu_beta_W; 	// Global effect of discharge (eff.Q)
  // vector<lower=0>[n_cases] sigma_beta_W; 	// Standard deviation of site-level effect of W
  // matrix[n_flowband, n_cases] beta_W_raw; 	// Site-level raw effect of W
  
  // Transect effects:
  matrix[n_survey, n_cases] a_survey_W_raw; 	// Raw transect effect
  vector<lower=0>[n_cases] sigma_survey_W; 	// Standard deviation of global transect effect
  
  // Site effects:
  matrix[n_site, n_cases] a_site_W_raw; 	// Raw site effect
  vector<lower=0>[n_cases] sigma_site_W; 	// Standard deviation of global site effect
  
  // Hierarchical effects for notching:
  
  // Intercepts
  // vector[n_cases] mu_a_M; 	// Global intercept for notching model (M)
  // vector<lower=0>[n_cases] sigma_a_M; 	// Standard deviation of site-level effect of M
  // matrix[n_flowband, n_cases] a_M_raw; 	// Site-level raw effect of M
  
  // Fixed effects:
  // vector[n_cases] mu_beta_M; 	// Global effect of discharge (eff.Q)
  // vector<lower=0>[n_cases] sigma_beta_M; 	// Standard deviation of site-level effect of M
  // matrix[n_flowband, n_cases] beta_M_raw; 	// Site-level raw effect of M
  
  // Transect effects:
  matrix[n_survey, n_cases] a_survey_M_raw; 	// Raw transect effect
  vector<lower=0>[n_cases] sigma_survey_M; 	// Standard deviation of global transect effect
  
  // Site effects:
  matrix[n_site, n_cases] a_site_M_raw; 	// Raw site effect
  vector<lower=0>[n_cases] sigma_site_M; 	// Standard deviation of global site effect
}

transformed parameters {
    // Non-centered parameterisation for hierarchical models fit with Hamiltonian Monte Carlo
    // (e.g.) site_raw ~ std_normal() implies a_site ~ normal(0, sigma_site)
    // See Neal's Funnel: https://mc-stan.org/docs/stan-users-guide/reparameterization.html
    
  // Hierarchical effects for discharge:
  // matrix[n_flowband, n_cases] a_W; 	// Random effect of each flowband (eff.Q)
  // matrix[n_flowband, n_cases] beta_W; 		// Effect of discharge (eff.Q)
  matrix[n_survey, n_cases] a_survey_W; 	// Random effect of each year (eff.survey)
  matrix[n_site, n_cases] a_site_W; 	// Random effect of each site (eff.site)
  matrix[n_obs, n_cases] mu_W; // Probability of y (inundation)

  // Hierarchical effects for notching:
  // matrix[n_flowband, n_cases] a_M; 	// Random effect of each flowband (eff.Q)
  // matrix[n_flowband, n_cases] beta_M; 		// Effect of discharge (eff.Q)
  matrix[n_survey, n_cases] a_survey_M; 	// Random effect of each year (eff.survey)
  matrix[n_site, n_cases] a_site_M; 	// Random effect of each site (eff.site)
  matrix[n_obs, n_cases] mu_M; // Probability of y (notching)
  
  // Random effect of site & hierarchical effect of discharge and prior discharge
  for (m in 1:n_cases){
    // Fixed slopes priors:
    // beta_W[,m] = mu_beta_W[m] + beta_W_raw[,m] * sigma_beta_W[m];
    // beta_M[,m] = mu_beta_M[m] + beta_M_raw[,m] * sigma_beta_M[m];
    // 
    // // Intercepts priors:
    // a_W[,m] = mu_a_W[m] + a_W_raw[,m] * sigma_a_W[m];
    // a_M[,m] = mu_a_M[m] + a_M_raw[,m] * sigma_a_M[m];
    
    // Transect effects priors:
    a_survey_W[,m] = a_survey_W_raw[,m] * sigma_survey_W[m];
    a_survey_M[,m] = a_survey_M_raw[,m] * sigma_survey_M[m];
    
    // Site effects priors:
    a_site_W[,m] = a_site_W_raw[,m] * sigma_site_W[m];
    a_site_M[,m] = a_site_M_raw[,m] * sigma_site_M[m];
  }

  // Fitting the linear predictor:
  for (i in 1:n_obs){
    for (m in 1:n_cases){
//      epsilon[i] = mu_epsilon + epsilon_raw[i];
      mu_W[i,m] = a_W[flowband[i], m] + beta_W[flowband[i], m] * W[i] + a_survey_W[survey[i], m] + a_site_W[site[i], m]; // Inundation mu
      mu_M[i,m] = a_M[flowband[i], m] + beta_M[flowband[i], m] * M[i] + a_survey_M[survey[i], m] + a_site_M[site[i], m]; // Notching mu
    }
  }
}

model {
  ### Hierarchical effects for discharge:
  # Intercept effects:
  // to_vector(a_W_raw) ~ std_normal(); // Flowband-level raw effect of W
  // sigma_a_W ~ student_t(3, 0, 1); // Standard deviation of Flowband-level effect of W
  // mu_a_W ~ std_normal(); // Global intercept for inundation model (W)
  to_vector(a_W) ~ std_normal(); // Flowband-level fixed effect of W
  
  # Hierarchical effects for inundation
  // mu_beta_W ~ std_normal(); // Global intercept for notching model (W)
  // to_vector(beta_W_raw) ~ std_normal(); // Site-level raw effect of W
  // sigma_beta_W ~ student_t(3, 0, 1); // Standard deviation of site-level effect of W
  to_vector(beta_W) ~ std_normal(); // Site-level fixed effect of W
  
  # Transect effects:
  to_vector(a_survey_W_raw) ~ std_normal(); // Raw transect effect
  sigma_survey_W ~ student_t(3, 0, 1); // Standard deviation of global transect effect
  
  # Site effects:
  to_vector(a_site_W_raw) ~ std_normal(); // Raw site effect
  sigma_site_W ~ student_t(3, 0, 1); // Standard deviation of global site effect
  
  ### Hierarchical effects for notching:
  # Intercept effects:
  // to_vector(a_M_raw) ~ std_normal(); // Flowband-level raw intercept of M
  // sigma_a_M ~ student_t(3, 0, 1); // Standard deviation of flowband-level effect of M
  // mu_a_M ~ std_normal(); // Global intercept for notching model (M)
  to_vector(a_M) ~ std_normal(); // Flowband-level fixed effect of M
  
  # Hierarchical effects for notching
  // mu_beta_M ~ std_normal(); // Global intercept for notching model (M)
  // to_vector(beta_M_raw) ~ std_normal(); // Flowband-level raw effect of M
  // sigma_beta_M ~ student_t(3, 0, 1); // Standard deviation of flowband-level effect of M
  to_vector(beta_M) ~ std_normal(); // Flowband-level fixed effect of M
  
  // Transect effect:
  to_vector(a_survey_M_raw) ~ std_normal(); // Raw transect effect
  sigma_survey_M ~ std_normal(); // Standard deviation of global transect effect
  
  // Site effect:
  to_vector(a_site_M_raw) ~ std_normal(); // Raw site effect
  sigma_site_M ~ std_normal(); // Standard deviation of global site effect
  
  // error term
//  mu_epsilon ~ std_normal();
//  sig_epsilon ~ normal(0, 5);
//  epsilon_raw ~ std_normal();
//  to_vector(epsilon_W) ~ std_normal();
//  to_vector(epsilon_M) ~ std_normal();
  
  for (m in 1:n_cases){
    // Presence/absence of erosion/deposition
    target += bernoulli_logit_lpmf(y[, m] | mu_W[, m]);
    target += bernoulli_logit_lpmf(y[, m] | mu_M[, m]);
  }
}
generated quantities{
  matrix[n_obs, n_cases] mu_Wd;
  matrix[n_obs, n_cases] mu_Md;
  matrix[n_obs, n_cases] y_pred_W;
  matrix[n_obs, n_cases] y_pred_M;
  matrix[n_obs, n_cases] y_pred_Wd;
  matrix[n_obs, n_cases] y_pred_Md;
  for (i in 1:n_obs){
    for (m in 1:n_cases){
      
      // Counterfactual no e-flow probabilities
      mu_Wd[i,m] = a_W[flowband[i], m] + beta_W[flowband[i],m] * Wd[i] + a_survey_W[survey[i], m] + a_site_W[site[i], m]; // Inundation no e-flow
      mu_Md[i,m] = a_M[flowband[i], m] + beta_M[flowband[i],m] * Md[i] + a_survey_M[survey[i], m] + a_site_M[site[i], m]; // Inundation no e-flow; // Notching mu
          
      // Predicted occurrences
      y_pred_W[i,m] = bernoulli_rng(inv_logit(mu_W[i,m]));
      y_pred_M[i,m] = bernoulli_rng(inv_logit(mu_M[i,m]));
      
      // Predicted occurrences (no e-flow):
      y_pred_Wd[i,m] = bernoulli_rng(inv_logit(mu_Wd[i,m]));
      y_pred_Md[i,m] = bernoulli_rng(inv_logit(mu_Md[i,m]));
    
    }
  }
}
