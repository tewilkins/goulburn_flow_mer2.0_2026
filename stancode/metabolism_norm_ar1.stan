// Using a global int term and then a random effect for site
// Hierarchically modelling the eff.inund (the effect of inundation duration) 
// and eff.dry (the effect of the maximum dry weather period prior to inundation) 

data {
  int<lower=1> n_obs; // Total number of observations
  int<lower=1> n_site; // Total number of sites
  array[n_site] int<lower=1,upper=n_obs> start; // Start index for each site
  array[n_site] int<lower=1,upper=n_obs> end; // End index for each site
  array[n_obs] real y; // Stream metabolism (GPP or ER)
  array[n_obs] real Q; // Discharge indicator (Q)
  array[n_obs] real Temp; // Temperature
  array[n_obs] real L; // Light
  array[n_obs] real E; // Q without e-flow contribution
  array[n_obs] int site_no; // Site number for each observation
  array[n_obs] int time; // Date of an observation (a number instead of dd/mm/yy)
}

parameters {
  real inter; // The intercept
  real<lower=0> sigma; // Standard deviation of y
  real<lower=0> lambda; // Autocorrelation decay rate
  
  real mu_Q; // Mean effect of discharge on metabolism
  real mu_T; // Mean effect of temperature on metabolism
  real mu_L; // Mean effect of light on metabolism
  real mu_site; // Mean effect of site on metabolism

  real<lower=0> sigma_Q; // Mean effect of discharge on metabolism
  real<lower=0> sigma_T; // Mean effect of temperature on metabolism
  real<lower=0> sigma_L; // Mean effect of light on metabolism
  real<lower=0> sigma_site; // Mean effect of site on metabolism
  
  vector[n_site] Q_raw; // Raw effect of discharge on metabolism
  vector[n_site] T_raw; // Raw effect of temperature on metabolism
  vector[n_site] L_raw; // Raw effect of light on metabolism
  vector[n_site] site_raw; // Raw effect of site on metabolism
}

transformed parameters{
  vector[n_obs] mu; // Mean metabolism - mean of y
  vector[n_site] beta_Q = mu_Q + Q_raw * sigma_Q; // Effect of discharge on metabolism for each site
  vector[n_site] beta_T = mu_T + T_raw * sigma_T; // Effect of temperature on metabolism for each site
  vector[n_site] beta_L = mu_L + L_raw * sigma_L; // Effect of light on metabolism for each site
  vector[n_site] beta_site = mu_site + site_raw * sigma_site; // Random effect of site

  vector[n_obs] delta_time; // Time difference between observations
  vector[n_obs] phi; // AR1 autocorrelation parameter
  real mu_raw; // Raw mean metabolism for the current observation
  real mu_prev; // Previous mean metabolism using AR1 residuals
  
  // Statistical model
  for (j in 1:n_site){
    // Time-series AR1 model for each site
    // See https://mc-stan.org/docs/stan-users-guide/time-series.html
    for (i in start[j]:end[j]) {
      if (i == start[j]) {
        // For the first observation of each site, we do not use AR1 residuals
        mu[i] = inter + 
                beta_Q[site_no[i]] * Q[i] + 
                beta_L[site_no[i]] * L[i] + 
                beta_T[site_no[i]] * Temp[i] + 
                beta_site[site_no[i]];
                
        delta_time[i] = 0; // No time difference for the first observation
        phi[i] = 1; // AR1 autocorrelation parameter for the first observation is set to 1
                
      } else { // Check if this is not the first observation
        // For subsequent observations, we use AR1 residuals
        delta_time[i] = time[i] - time[i - 1]; // Calculate the time difference between observations
        phi[i] = exp(-lambda * delta_time[i]); // AR1 autocorrelation parameter
        
        // Calculate the mean metabolism for the current observation
        mu_raw = inter + 
                 beta_Q[site_no[i]] * Q[i] + 
                 beta_L[site_no[i]] * L[i] + 
                 beta_T[site_no[i]] * Temp[i] + 
                 beta_site[site_no[i]];
        
        // Calculate the previous mean metabolism using AR1 residuals
        mu_prev = inter + 
                  beta_Q[site_no[i]] * Q[i - 1] + 
                  beta_L[site_no[i]] * L[i - 1] + 
                  beta_T[site_no[i]] * Temp[i - 1] + 
                  beta_site[site_no[i]];
        
        // Update the mean metabolism for the current observation
        mu[i] = mu_raw + phi[i] * (y[i - 1] - mu_prev); // AR1 residuals
      }
    }
  }
}
  
model {
  // Global priors
  inter ~ std_normal();
//  sigma ~ normal(0, 1) T[0,]; // Standard deviation must be positive, hence the T[0,] truncation
//  lambda ~ normal(0, 1) T[0,]; // Autocorrelation decay rate must be positive, hence the T[0,] truncation
  sigma ~ std_normal(); // Standard deviation must be positive, hence the T[0,] truncation
  lambda ~ std_normal(); // Autocorrelation decay rate must be positive, hence the T[0,] truncation

  // Hyperpriors
  // Hyperpriors for discharge
  mu_Q ~ std_normal();
  Q_raw ~ std_normal();
  sigma_Q ~ student_t(3,0,1);
  
  // Hyperpriors for temperature
  mu_T ~ std_normal();
  T_raw ~ std_normal();
  sigma_T ~ student_t(3,0,1);
  
  // Hyperpriors for light
  mu_L ~ std_normal();
  L_raw ~ std_normal();
  sigma_L ~ student_t(3,0,1);
  
  // Random effects priors
  mu_site ~ std_normal();
  site_raw ~ std_normal();
  sigma_site ~ student_t(3,0,1);

  y ~ normal(mu, sigma); // Likelihood of the data given the model
}

generated quantities {
  vector[n_obs] y_pred; // Predicted values of y
  vector[n_obs] mu_cf; // Counterfactual mean metabolism without e-flows (E)
  vector[n_obs] y_cf; // Predicted values of y without e-flows (E)
  real mu_cf_raw; // Raw mean metabolism for the current observation
  real mu_cf_prev; // Previous mean metabolism using AR1 residuals
//  real delta_time_cf; // Time difference between observations
//  real phi_cf; // AR1 autocorrelation parameter for counterfactual predictions
  // Generate predictions for each observation
  for (j in 1:n_site){
    for (i in start[j]:end[j]) {
      if (i == start[j]){
        mu_cf[i] = inter + 
                   beta_Q[site_no[i]] * E[i] + 
                   beta_L[site_no[i]] * L[i] + 
                   beta_T[site_no[i]] * Temp[i] + 
                   beta_site[site_no[i]];
      } else { // Check if this is not the first observation
        
        // Calculate the previous counterfactual mean metabolism using AR1 residuals
        mu_cf_prev = inter + 
                       beta_Q[site_no[i - 1]] * E[i - 1] + 
                       beta_L[site_no[i - 1]] * L[i - 1] + 
                       beta_T[site_no[i - 1]] * Temp[i - 1] + 
                       beta_site[site_no[i - 1]];
        
        // Calculate the raw counterfactual mean metabolism for the current observation
        mu_cf_raw = inter + 
                     beta_Q[site_no[i]] * E[i] + 
                     beta_L[site_no[i]] * L[i] + 
                     beta_T[site_no[i]] * Temp[i] + 
                     beta_site[site_no[i]];
        
        
        // Calculate the counterfactual mean metabolism for the current observation
        mu_cf[i] = mu_cf_raw + phi[i] * (y[i - 1] - mu_cf_prev); // AR1 residuals
      }
    }
//  for (i in 1:n_obs) {
//    mu_cf[i] = inter + 
//               beta_Q[site_no[i]] * E[i] + 
//               beta_L[site_no[i]] * L[i] + 
//               beta_T[site_no[i]] * Temp[i] + 
//               beta_site[site_no[i]];
    
    
  }
  for (i in 1:n_obs) {
    y_pred[i] = normal_rng(mu[i], sigma); // Generate predicted values from the normal distribution
    y_cf[i] = normal_rng(mu_cf[i], sigma); // Generate counterfactual predicted values from the normal distribution
  }
}

