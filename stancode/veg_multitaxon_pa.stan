// Model of Vegetation Presence/Absence & Inundation - Bernoulli Distribution
data {
  int<lower=1> n_obs;                             // Total number of observations
  int<lower=1> n_taxa;                            // Number of taxa in matrix pa:
  int<lower=1> n_site;                            // Number of sites in study
  int<lower=1> n_zone;                        // Total number of zones
  int<lower=1> n_year;                            // Number of years in the study
  int<lower=1> n_transect;                            // Total number of transectance points
  vector[n_obs] W;                                // The number of days that the sampling site is inundated in the previous year
  vector[n_obs] W_cf;                                // counterfactual inundated in the previous year
  vector[n_taxa] alpha;                           // shape parameter for each taxon
  array[n_obs] int site_no;                          // Site number for each sample
  array[n_obs] int zone_no;                      // Transect number of an observation
  array[n_obs] int year_no;                          // Year number for each sample
  array[n_obs] int transect_no;                          // Distance number for each sample
  array[n_obs,n_taxa] int<lower=0,upper=1> y;     // Vegetation presence/absence
}
parameters {
  // --- Fixed effects
  
  // inundation parameters
  vector[n_taxa] beta_1; // Effect of inundation
  vector<upper=0>[n_taxa] beta_2; // Effect 2 of inundation
  
  // --- Random effects
  // Site
  matrix[n_site, n_taxa] a_site_raw; // raw site effect
  vector<lower=0>[n_taxa] sigma_site; // global site standard deviation

  // Transect
  matrix[n_zone, n_taxa] a_zone_raw; // raw zone effect
  vector<lower=0>[n_taxa] sigma_zone; // scale of zone effect

  // Year
  vector[n_year] a_year_raw; // raw year effect
  real<lower=0> sigma_year; // global year standard deviation  
  
  // Transect
  vector[n_transect] a_transect_raw; // raw transect effect
  real<lower=0> sigma_transect; // global transect standard deviation  
  
  // Species effect
  real mu_species; // global species intercept
  real<lower=0> sigma_species; // standard deviation of species intercept
  vector[n_taxa] a_species_raw; // raw taxon intercept (int)
  
  // --- Uncorrelated error term
  // matrix[n_obs, n_taxa] epsilon;
//    vector[N] epsilon_raw;
//    real mu_epsilon;
}
transformed parameters {
  // linear predictor mu:
  matrix[n_obs, n_taxa] mu;          // linear predictor
  
  // Non-centered hierarchical priors
  vector[n_taxa] a_species = mu_species + a_species_raw * sigma_species; // Species-level intercept
  vector[n_year] a_year = a_year_raw * sigma_year; // Random effect of sampling year
  vector[n_transect] a_transect = a_transect_raw * sigma_transect; // Random effect of transectance
  matrix[n_site, n_taxa] a_site;     // Coefficient of random site effect
  matrix[n_zone, n_taxa] a_zone;     // Random effect of the zone in which the sampling site is located
  //  vector[n_obs] epsilon;
  
  // --- Random hierarchical effects
  for (s in 1:n_site){
    a_site[s,] = a_site_raw[s,] * sigma_site[s];
  }
  
  for (z in 1:n_zone){
    a_zone[z,] = a_zone_raw[z,] * sigma_zone[z];
  }
  // --- Random walk models
  // year
//  a_year[1] = a_year_raw[1];
//  for (m in 2:n_year){
//      a_year[m] = a_year[m-1] + a_year_raw[m];
//  }

  // Presence/absence of vegetation as a function of hydrology (Equation 2)
  // Calculates mu for all species as a vector
  for (i in 1:n_obs){
    for (j in 1:n_taxa){
      mu[i,j] = a_species[j] + 
      beta_1[j] * ((pow(W[i], alpha[j]) - 1)/alpha[j]) + 
      beta_2[j] * ((pow(W[i], alpha[j]) - 1)/alpha[j])^2 + 
      // epsilon[i,j] + 
      a_site[site_no[i],j] + a_zone[zone_no[i],j] + 
      a_year[year_no[i]] + a_transect[transect_no[i]];
    }
  }
}
model {
  // Global priors for each level (species) of y       
  mu_species ~ std_normal(); // global species intercept
  sigma_species ~ student_t(3,0,1); // standard deviation of species intercept
  a_species_raw ~ std_normal(); // species-level intercept (int)
  
  beta_1 ~ std_normal();    // Inundation effect parameter 1
  beta_2 ~ std_normal();    // Inundation effect parameter 2
  
  // hierarchical zone effect:
  sigma_zone ~ student_t(3,0,1);
  to_vector(a_zone_raw) ~ std_normal(); // Raw zone effect
  
  // hierarchical site effect:
  sigma_site ~ student_t(3,0,1); // Standard deviation of global site effect
  to_vector(a_site_raw) ~ std_normal(); // Raw site effect

  // hierarchical year effect:
  sigma_year ~ student_t(3,0,1); // Standard deviation of global year effect
  a_year_raw ~ std_normal(); // Raw year effect
  
  // hierarchical transect effect:
  sigma_transect ~ student_t(3,0,1); // Standard deviation of global transect effect
  a_transect_raw ~ std_normal(); // Raw transect effect
  
  // error term
//  mu_epsilon ~ std_normal();
//  sig_epsilon ~ normal(0, 5);
//  epsilon_raw ~ std_normal();
//  to_vector(epsilon) ~ std_normal();
  
  for (i in 1:n_obs){		
    for (j in 1:n_taxa){
    // Presence/absence of vegetation
      target += bernoulli_logit_lpmf(y[i,j] | mu[i,j]);
    }
  }
}

generated quantities{
  matrix[n_obs, n_taxa] p_pred;  // Posterior predictive probabilities
  matrix[n_obs, n_taxa] y_pred;  // Posterior predictive samples
  matrix[n_obs, n_taxa] y_cf;  // counterfactual predicted samples (without e-flow, i.e., W = W_cf)
  for (i in 1:n_obs) {
    for (j in 1:n_taxa) {
      // Posterior predictive samples
      p_pred[i,j] = inv_logit(mu[i,j]);
      y_pred[i,j] = bernoulli_rng(inv_logit(mu[i,j]));
      
      // Counterfactual samples (without e-flow)
      y_cf[i,j] = bernoulli_rng(inv_logit(a_species[j] + 
        beta_1[j] * ((pow(W_cf[i], alpha[j]) - 1)/alpha[j]) + 
        beta_2[j] * ((pow(W_cf[i], alpha[j]) - 1)/alpha[j])^2 + 
        a_site[site_no[i],j] + a_zone[zone_no[i],j] + 
        a_year[year_no[i]] + a_transect[transect_no[i]]));
    }
  }
}
