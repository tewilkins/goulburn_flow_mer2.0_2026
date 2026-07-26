
data {
  int<lower=1> n_obs; 		// Total number of deployments
  int<lower=1> n_cases; 		// Total number of deployments
//  array[n_obs] real Q; 		// Scaled discharge data (Q)
  array[n_obs] real W; 		// Scaled number of days inundated (elevation > 0) (W)
  array[n_obs] real M; 		// Scaled number of days with elevation within 10cm (M)
  array[n_obs] real Wd; 		// Scaled number of days inundated (elevation > 0) (W)
  array[n_obs] real Md; 		// Scaled number of days with elevation within 10cm (M)
  int<lower=1> n_site; 		// Total number of sites
  int<lower=1> n_survey; 	// Total nubmber of surveys
  array[n_obs] int<lower=1> site; 	// Site number of a deployment
  array[n_obs] int<lower=1> survey; 	// Survey number of a deployment
  array[n_obs, n_cases] int<lower=0,upper=1> y; 	// Occurrence of (y) - take only binary values
}

parameters {
  vector[n_cases] inter_W; // A global intercept across all sites (inundation)
  vector[n_cases] inter_M; // A global intercept across all sites (notching)
  
  //--- Flow effects
  // Inundation period
  matrix[n_site, n_cases] beta_W_raw; 	// Site-level raw effect of W  
  vector[n_cases] mu_beta_W; // Mean effect of W across all sites
  
  // -0.1m to 0.1m elevation
  matrix[n_site, n_cases] beta_M_raw; 	// Site-level raw effect of M
  vector[n_cases] mu_beta_M; // Mean effect of M across all sites
  
  // Uncorrelated error
//  vector[N] epsilon_raw; 	// Effect of antecedent flow - prior 5wk discharge (eff.antQk)
//  real mu_epsilon; // Mean value of eff_Q and eff_antQ
//  real<lower=0> sigma_epsilon; // Standard deviation of eff_Q and eff_antQ
  matrix[n_obs, n_cases] epsilon_W; 	// Unpooled uncorrelated error  
  matrix[n_obs, n_cases] epsilon_M; 	// Unpooled uncorrelated error
  
  // Survey
  vector[n_survey] a_survey_raw; // raw survey effect  
  real mu_survey; // mean survey effect
}

transformed parameters {
    // Non-centered parameterisation for hierarchical models fit with Hamiltonian Monte Carlo
    // (e.g.) site_raw ~ std_normal() implies a_site ~ normal(0, sigma_site)
    // See Neal's Funnel: https://mc-stan.org/docs/stan-users-guide/reparameterization.html
    
      // NCP hierarchical effects
//  vector[N] epsilon; // Uncorrelated error term
  vector[n_survey] a_survey; 	// Random effect of each year (eff.survey)
  matrix[n_site, n_cases] beta_W; 		// Effect of discharge (eff.Q)
  matrix[n_site, n_cases] beta_M; 		// Effect of discharge (eff.Q)
  matrix[n_obs, n_cases] mu_W; // Probability of y (inundation)
  matrix[n_obs, n_cases] mu_M; // Probability of y (notching)

  // Random effect of site & hierarchical effect of discharge and prior discharge
  for (m in 1:n_cases){
    for (j in 1:n_site){
      beta_W[j,m] = mu_beta_W[m] + beta_W_raw[j,m];
      beta_M[j,m] = mu_beta_M[m] + beta_M_raw[j,m];
    }
  }

  for (k in 1:n_survey){
    a_survey[k] = a_survey_raw[k] + mu_survey;
  }

  // Fitting the linear predictor:
  for (i in 1:n_obs){
    for (m in 1:n_cases){
//      epsilon[i] = mu_epsilon + epsilon_raw[i];
      mu_W[i,m] = inter_W[m] + beta_W[site[i],m] * W[i] + a_survey[survey[i]] + epsilon_W[i,m]; // Inundation mu
      mu_M[i,m] = inter_M[m] + beta_M[site[i],m] * M[i] + a_survey[survey[i]] + epsilon_M[i,m]; // Notching mu
    }
  }
}

model {
  inter_W ~ std_normal(); // Global intercept for notching model (W)
  inter_M ~ std_normal(); // Global intercept for notching model (M)
  
  // Fixed effects
  to_vector(beta_W_raw) ~ std_normal(); 	// Site-level raw effect of W
  mu_beta_W ~ std_normal(); // Mean effect of W across all sites
  
  // Fixed effects
  to_vector(beta_M_raw) ~ std_normal(); 	// Site-level raw effect of M
  mu_beta_M ~ std_normal(); // Mean effect of M across all sites
  
  // hierarchical transect effect:
  a_survey_raw ~ std_normal(); // Raw transect effect
  mu_survey ~ std_normal(); // Standard deviation of global transect effect
  
  // error term
//  mu_epsilon ~ std_normal();
//  sig_epsilon ~ normal(0, 5);
//  epsilon_raw ~ std_normal();
  to_vector(epsilon_W) ~ std_normal();
  to_vector(epsilon_M) ~ std_normal();
  
  for (i in 1:n_obs){
    for (m in 1:n_cases){
  // Presence/absence of vegetation
      target += binomial_logit_lpmf(y[i, m] | 1, mu_W[i, m]);
      target += binomial_logit_lpmf(y[i, m] | 1, mu_M[i, m]);
    }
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
      mu_Wd[i,m] = inter_W[m] + beta_W[site[i],m] * Wd[i] + a_survey[survey[i]] + epsilon_W[i,m]; // Inundation no e-flow
      mu_Md[i,m] = inter_M[m] + beta_M[site[i],m] * Md[i] + a_survey[survey[i]] + epsilon_M[i,m]; // Notching mu
      
      // Predicted occurrences
      y_pred_W[i,m] = bernoulli_rng(inv_logit(mu_W[i,m]));
      y_pred_M[i,m] = bernoulli_rng(inv_logit(mu_M[i,m]));
      
      // Predicted occurrences (no e-flow):
      y_pred_Wd[i,m] = bernoulli_rng(inv_logit(mu_Wd[i,m]));
      y_pred_Md[i,m] = bernoulli_rng(inv_logit(mu_Md[i,m]));
    }
  }
}
