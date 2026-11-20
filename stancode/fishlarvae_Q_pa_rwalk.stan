// Occurrence of Spawning: Bernoulli Distribution (Logistic) - Alternative Equation 2
// Make prior flow related terms as comments when evaluating without prior flows

data {
  int<lower=1> n_obs; 		// Total number of deployments
  array[n_obs] real Q; 		// Scaled diacharge data (Qi)
  array[n_obs] real antQ; 	// Scale for prior discharge (antQk)
  int<lower=1> n_site; 		// Total number of sites
  int<lower=1> n_survey; 	// Total nubmber of surveys
  int<lower=1> n_net; 		// Total number of nets
  array[n_obs] int<lower=1> site_no; 	// Site number of a deployment
  array[n_obs] int<lower=1> survey_no; 	// Survey number of a deployment
  array[n_obs] int<lower=1> net_no; 		// n_obset number of a deployment
  array[n_obs] real T; 		// Temperature scale for a deployment (temp)
  array[n_obs] int<lower=0,upper=1> y; 	// Occurrence of spawning (y) - take only binary values
}

parameters {
  real alpha_int; // A global average across all sites (int)
//  vector[n_obs] epsilon; 	// Residual uncorrelated error
//  real mu_epsilon; // Mean of uncorrelated error
//  real<lower=0> sigma_epsilon; // Standard deviation of uncorrelated error
//  vector[n_obs] epsilon_raw; 	// Unpooled uncorrelated error
  
  // Flow response Q:
  real mu_beta_Q; // Mean value of beta_Q and beta_antQ
  vector[n_site] beta_Q_raw; 		// Effect of discharge (beta_Q)
  real<lower=0> sigma_Q; // Standard deviation of beta_Q
  // vector[n_site] beta_Q; 		// Effect of discharge (beta_Q)
  
  // Antecedent flow response antQ:
  real mu_beta_antQ; // Mean value of beta_Q and beta_antQ
  vector[n_site] beta_antQ_raw; 	// Effect of antecedent flow - prior 5wk discharge (beta_antQk)
  real<lower=0> sigma_antQ; // Standard deviation of beta_antQ
  // vector[n_site] beta_antQ; 	// Effect of antecedent flow - prior 5wk discharge (beta_antQk)
  
  // Effect of net:
  vector[n_net] alpha_net_raw; 	// Random effect of each drift net location (alpha_net) 
  real<lower=0> sigma_net; // Standard deviation of alpha_net
  
  // Effect of survey:
  vector[n_survey] alpha_survey_raw; 	// Random effect of each year (alpha_survey)
  real<lower=0> sigma_survey; // Standard deviation of alpha_survey
  
  // Site effect:
  vector[n_site] alpha_site_raw; 	// Random effect of site (alpha_site) - driven by site specific conditions
  real<lower=0> sigma_site; // Standard deviation of alpha_site
  
  // Temeprature threshold (no group effect - reparameterise with scaling)
//  real T_thresh_raw; // Raw temperature threshold estimate
  real T_thresh; // n_obson-centered Temperature threshold
  real<lower=0> T_gradient;
}

transformed parameters {
    // n_obson-centered parameterisation for hierarchical models fit with Hamiltonian Monte Carlo
    // (e.g.) site_raw ~ std_normal() implies a_site ~ normal(0, sigma_site)
    // See neal's Funnel: https://mc-stan.org/docs/stan-users-guide/reparameterization.html
    
      // n_obsCP hierarchical effects
  // vector[n_obs] epsilon = mu_epsilon + epsilon_raw; // Uncorrelated error term
  vector[n_net] alpha_net =  alpha_net_raw * sigma_net; 	// Random effect of each drift net location (alpha_net) 
  vector[n_survey] alpha_survey = alpha_survey_raw * sigma_survey; 	// Random effect of each year (alpha_survey)
  vector[n_site] alpha_site = alpha_site_raw * sigma_site; 	// Random effect of site (alpha_site) - driven by site specific conditions
  vector[n_site] beta_Q = mu_beta_Q + beta_Q_raw * sigma_Q; 		// Effect of discharge (beta_Q)
  vector[n_site] beta_antQ = mu_beta_antQ + beta_antQ_raw * sigma_antQ; 	// Effect of antecedent flow - prior 5wk discharge (beta_antQk)
//    real T_thresh; // non-centered Temperature threshold
  vector[n_obs] mu; // Probability of y
  array[n_obs] real theta_T; // Temperature inclusion term (Inc_temp)
  
  // Random effect of site & hierarchical effect of discharge and prior discharge

    
    // Random walk model of repeated measures during each survey
    // alpha_survey[1] = mu_survey + alpha_survey_raw[1];
    // for (m in 2:n_survey){
    //   alpha_survey[m] = alpha_survey[m-1] + alpha_survey_raw[m] + sig_survey;
    // }

    // Fitting the linear predictor:
  for (i in 1:n_obs){
    // Temperature threshold estimate:
    theta_T[i] = inv_logit((T[i] - T_thresh) * (1 + T_gradient)); // Equation 3
    
    // linear predictor for the probability of spawning occurrence
    mu[i] = alpha_int + 
            theta_T[i] * beta_Q[site_no[i]] * Q[i] + 
            antQ[i] * beta_antQ[site_no[i]] + 
            alpha_site[site_no[i]] + 
            //  epsilon[i] + // Removed epsilon to test for overdispersion
            alpha_net[net_no[i]] + 
            alpha_survey[survey_no[i]];
  }
}

model {
  
  // raw parameters for non-centered hierarchical random effects:
  // Random effects:
  alpha_site_raw ~ std_normal();   // Random effect of site (alpha_site) - driven by site specific conditions
  alpha_net_raw ~ std_normal();    // Random effect of each drift net location (alpha_net)
  alpha_survey_raw ~ std_normal(); // Random effect of each year (alpha_survey)
  
  sigma_site ~ student_t(3,0,1);          // Mean value of alpha_site
  sigma_net ~ student_t(3,0,1);           // Mean value of alpha_net
  sigma_survey ~ student_t(3,0,1);        // Mean value of alpha_survey
  
  // Fixed effects:
  beta_Q_raw ~ std_normal();       // Effect of discharge (beta_Q)
  beta_antQ_raw ~ std_normal();    // Effect of antecedent flow - prior 5wk discharge (beta_antQ)

  mu_beta_Q ~ std_normal(); 		  // Mean value of beta_Q
  mu_beta_antQ ~ std_normal(); 		// Mean value of beta_Q
  
  sigma_Q ~ student_t(3,0,1); 		  // Standard deviation of beta_Q
  sigma_antQ ~ student_t(3,0,1); 		  // Standard deviation of beta_antQ
  
  // beta_Q ~ std_normal(); 		  // Effect of discharge (beta_Q)
  // beta_antQ ~ std_normal(); 		// Effect of antecedent flow - prior 5wk discharge (beta_antQ)
  
  // Error term:
  // epsilon_raw ~ std_normal();
  // mu_epsilon ~ std_normal();      // Mean value of epsilon
  
  // Temperature threshold and gradient:
  T_thresh ~ std_normal();  
  T_gradient ~ exponential(0.01); // Extremely flat prior helps to constrain T_thresh to reasonable estimates
  
  // Global priors
  alpha_int ~ std_normal(); 		      // Global average follows a normnal distribution

  for (i in 1:n_obs){
//    theta_T[i] = step(T[i] - T_thresh); // Equation 3
    target += bernoulli_logit_lpmf(y[i] | mu[i]);
  }
}
generated quantities{
  // log-likelihood was only used for model comparisons during model development.
  vector[n_obs] log_lik;
  vector[n_obs] y_pred; // Predicted values of y
  for (i in 1:n_obs){
    log_lik[i] = bernoulli_logit_lpmf(y[i] | mu[i]);
    y_pred[i] = bernoulli_rng(inv_logit(mu[i])); // Predicted values of y
  }
}
