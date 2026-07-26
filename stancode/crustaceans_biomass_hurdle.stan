// 

data {
  int<lower=1> n_obs;
  int<lower=1> n_taxa;
  int<lower=1> n_site;
  int<lower=1> n_year;
  array[n_obs] int<lower=1> taxon_no;
  array[n_obs] int<lower=1> site_no;
  array[n_obs] int<lower=1> year_no;
  vector[n_obs] I;
  vector[n_obs] A;
  array[n_obs] real<lower=0> biomass;
}

parameters {

  //-----------------------
  // Occurrence model
  //-----------------------

  real alpha_occ; // Global intercept for occurrence model

  vector[n_taxa] betaI_occ;    // Taxon-level I coefficients for occurrence model
  vector[n_taxa] betaA_occ;    // Taxon-level A coefficients for occurrence model
  vector[n_taxa] betaBACI_occ; // Taxon-level BACI coefficients for occurrence model

  vector[n_taxa] taxon_occ_raw; // Unpooled taxon-level random effects for occurrence model
  vector[n_site] site_occ_raw;  // Unpooled site-level random effects for occurrence model
  vector[n_year] year_occ_raw;  // Unpooled year-level random effects for occurrence model

  real mu_taxon_occ; // Mean of taxon-level random effects for occurrence model
  real mu_site_occ;  // Mean of site-level random effects for occurrence model
  real mu_year_occ;  // Mean of year-level random effects for occurrence model

  real<lower=0> sigma_taxon_occ;
  real<lower=0> sigma_site_occ;
  real<lower=0> sigma_year_occ;

  //-----------------------
  // Biomass model
  //-----------------------

  real alpha_bio;

  vector[n_taxa] betaI_bio;
  vector[n_taxa] betaA_bio;
  vector[n_taxa] betaBACI_bio;

  vector[n_taxa] taxon_bio_raw;
  vector[n_site] site_bio_raw;
  vector[n_year] year_bio_raw;

  real mu_taxon_bio;
  real mu_site_bio;
  real mu_year_bio;

  real<lower=0> sigma_taxon_bio;
  real<lower=0> sigma_site_bio;
  real<lower=0> sigma_year_bio;

  array[n_taxa] real<lower=0> sigma;
}

transformed parameters {
  // Occurrence random effect parameters
  vector[n_taxa] taxon_occ = mu_taxon_occ + sigma_taxon_occ * taxon_occ_raw;
  vector[n_site] site_occ = mu_site_occ + sigma_site_occ * site_occ_raw;
  vector[n_year] year_occ = mu_year_occ + sigma_year_occ * year_occ_raw;

  // Biomass random effect parameters
  vector[n_taxa] taxon_bio = mu_taxon_bio + sigma_taxon_bio * taxon_bio_raw;
  vector[n_site] site_bio = mu_site_bio + sigma_site_bio * site_bio_raw;
  vector[n_year] year_bio = mu_year_bio + sigma_year_bio * year_bio_raw;

  // Latent linear predictors
  vector[n_obs] eta_occ;
  vector[n_obs] eta_bio;

  // Linear model
  for(i in 1:n_obs){

      // Occurrence estimates
      eta_occ[i] =
          alpha_occ
        + betaI_occ[taxon_no[i]] * I[i]
        + betaA_occ[taxon_no[i]] * A[i]
        + betaBACI_occ[taxon_no[i]] * I[i] * A[i]
        + taxon_occ[taxon_no[i]]
        + site_occ[site_no[i]]
        + year_occ[year_no[i]];

      // Biomass estimates
      eta_bio[i] =
          alpha_bio
        + betaI_bio[taxon_no[i]] * I[i]
        + betaA_bio[taxon_no[i]] * A[i]
        + betaBACI_bio[taxon_no[i]] * I[i] * A[i]
        + taxon_bio[taxon_no[i]]
        + site_bio[site_no[i]]
        + year_bio[year_no[i]];
  }
}

model {

  //------------------
  // Priors
  //------------------
  
  // Global intercepts
  alpha_occ ~ std_normal();
  alpha_bio ~ std_normal();

  // Taxon-level coefficients
  //
  // Occurrence fixed effect priors
  betaI_occ ~ std_normal();
  betaA_occ ~ std_normal();
  betaBACI_occ ~ std_normal();

  // Biomass fixed effect priors
  betaI_bio ~ std_normal();
  betaA_bio ~ std_normal();
  betaBACI_bio ~ std_normal();

  // Random effects priors
  //
  // Occurrence random effect mean priors
  taxon_occ_raw ~ std_normal();
  site_occ_raw ~ std_normal();
  year_occ_raw ~ std_normal();

  // Biomass random effect mean priors
  taxon_bio_raw ~ std_normal();
  site_bio_raw ~ std_normal();
  year_bio_raw ~ std_normal();

  // Occurrence random effect standard deviation priors
  mu_taxon_occ ~ std_normal();
  mu_site_occ ~ std_normal();
  mu_year_occ ~ std_normal();

  // Biomass random effect standard deviation priors
  mu_taxon_bio ~ std_normal();
  mu_site_bio ~ std_normal();
  mu_year_bio ~ std_normal();

  
  sigma_taxon_occ ~ normal(0, 0.5);
  sigma_site_occ ~ normal(0, 0.5);
  sigma_year_occ ~ normal(0, 0.5);

  sigma_taxon_bio ~ normal(0, 0.5);
  sigma_site_bio ~ normal(0, 0.5);
  sigma_year_bio ~ normal(0, 0.5);

  sigma ~ std_normal();

  //------------------
  // Likelihood for hurdle model
  //------------------

  for(i in 1:n_obs){

      if(biomass[i] == 0){

          target += bernoulli_logit_lpmf(0 | eta_occ[i]);

      } else {

          target += bernoulli_logit_lpmf(1 | eta_occ[i]);

          target += lognormal_lpdf(
                        biomass[i] |
                        eta_bio[i],
                        sigma[taxon_no[i]]);

      }

  }

}

generated quantities {
    vector[n_obs] p_occ; // Estimated occurrence probability
    vector[n_obs] expected_biomass; // Estimated biomass from the lognormal distribution
    array[n_obs] real biomass_rep; // Posterior predictive draws for biomass

    // Generate posterior predictive draws
    for(i in 1:n_obs){

        // Estimate occurrence probability
        p_occ[i] = inv_logit(eta_occ[i]); 

        // Estimate biomass from the lognormal distribution
        // Given that the species is present, the expected biomass is given by:
        expected_biomass[i] =
            p_occ[i] *
            exp(eta_bio[i] + 0.5 * square(sigma[taxon_no[i]]));

        // Generate posterior predictive draws for biomass
        if (bernoulli_rng(p_occ[i]) == 0){
          
            // When the species is absent:
            biomass_rep[i] = 0;
        } else {
            
            // When the species is present:
            biomass_rep[i] = lognormal_rng(eta_bio[i], sigma[taxon_no[i]]);
        }
    }
}