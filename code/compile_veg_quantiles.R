### Compile occurrences
### read in stan data:
veg_env <- readRDS("data/veg_env.RData")
veg_IVT_env <- readRDS("data/veg_IVT_env.RData")
veg_winter_env <- readRDS("data/veg_winter_env.RData")
veg_autumn_env <- readRDS("data/veg_autumn_env.RData")

veg_model_standata <- readRDS("data/veg_model_standata.RData")
veg_model_IVT_standata <- readRDS("data/veg_model_IVT_standata.RData")
veg_model_winter_standata <- readRDS("data/veg_model_winter_standata.RData")
veg_model_autumn_standata <- readRDS("data/veg_model_autumn_standata.RData")

# Check that they haven't been read in first:
load_veg_draws()

### Scale vectors
W_scale <- scale(veg_env$W)
w_pred <- seq(from = 0, to = 365, by = 1)
W_pred <- (w_pred - attr(W_scale, 'scaled:center'))/attr(W_scale, 'scaled:scale')

W_IVT_scale <- scale(veg_IVT_env$W)
w_IVT_pred <- seq(from = 0, to = 91, by = 1)
W_IVT_pred <- (w_IVT_pred - attr(W_IVT_scale, 'scaled:center'))/attr(W_IVT_scale, 'scaled:scale')

W_winter_scale <- scale(veg_winter_env$W)
w_winter_pred <- seq(from = 0, to = 91, by = 1)
W_winter_pred <- (w_winter_pred - attr(W_winter_scale, 'scaled:center'))/attr(W_winter_scale, 'scaled:scale')

W_autumn_scale <- scale(veg_autumn_env$W)
w_autumn_pred <- seq(from = 0, to = 91, by = 1)
W_autumn_pred <- (w_autumn_pred - attr(W_autumn_scale, 'scaled:center'))/attr(W_autumn_scale, 'scaled:scale')

veg_lp_pred <- veg_IVT_lp_pred <- veg_winter_lp_pred <- veg_autumn_lp_pred <- list()

for (j in 1:ncol(veg_pa_draws$a_species)){
  # Calculate counterfactual estimates from prediction matrix:
  veg_lp_pred[[j]] <- 
    
    # each group is 4000 draws vector * 8 transposed prediction matrices
    veg_pa_draws$a_species[,j] %*% t(rep(1, times = length(W_pred))) +
    
    # effect of inundation parameter 1:
    veg_pa_draws$beta_1[,j] %*% t(((W_pred ^ veg_model_standata$alpha[j]) - 1)/veg_model_standata$alpha[j]) +
    
    # effect of inundation parameter 2:
    veg_pa_draws$beta_2[,j] %*% t(((W_pred ^ veg_model_standata$alpha[j]) - 1)/veg_model_standata$alpha[j])^2
  
  # For IVT period:
  veg_IVT_lp_pred[[j]] <- 
    
    # each group is 4000 draws vector * 8 transposed prediction matrices
    veg_IVT_pa_draws$a_species[,j] %*% t(rep(1, times = length(W_IVT_pred))) +
    
    # effect of inundation parameter 1:
    veg_IVT_pa_draws$beta_1[,j] %*% t(((W_IVT_pred ^ veg_model_IVT_standata$alpha[j]) - 1)/veg_model_IVT_standata$alpha[j]) +
    
    # effect of inundation parameter 2:
    veg_IVT_pa_draws$beta_2[,j] %*% t(((W_IVT_pred ^ veg_model_IVT_standata$alpha[j]) - 1)/veg_model_IVT_standata$alpha[j])^2
  
  # For winter period:
  veg_winter_lp_pred[[j]] <- 
    
    # each group is 4000 draws vector * 8 transposed prediction matrices
    veg_winter_pa_draws$a_species[,j] %*% t(rep(1, times = length(W_winter_pred))) +
    
    # effect of inundation parameter 1:
    veg_winter_pa_draws$beta_1[,j] %*% t(((W_winter_pred ^ veg_model_winter_standata$alpha[j]) - 1)/veg_model_winter_standata$alpha[j]) +
    
    # effect of inundation parameter 2:
    veg_winter_pa_draws$beta_2[,j] %*% t(((W_winter_pred ^ veg_model_winter_standata$alpha[j]) - 1)/veg_model_winter_standata$alpha[j])^2

  # For autumn period:
  veg_autumn_lp_pred[[j]] <- 
    
    # each group is 4000 draws vector * 8 transposed prediction matrices
    veg_autumn_pa_draws$a_species[,j] %*% t(rep(1, times = length(W_autumn_pred))) +
    
    # effect of inundation parameter 1:
    veg_autumn_pa_draws$beta_1[,j] %*% t(((W_autumn_pred ^ veg_model_autumn_standata$alpha[j]) - 1)/veg_model_autumn_standata$alpha[j]) +
    
    # effect of inundation parameter 2:
    veg_autumn_pa_draws$beta_2[,j] %*% t(((W_autumn_pred ^ veg_model_autumn_standata$alpha[j]) - 1)/veg_model_autumn_standata$alpha[j])^2
  
}

p_pred <- p_pred_IVT <- p_pred_winter <- p_pred_autumn <- list()
#mean_pred <- as.data.frame(matrix(nrow = nrow(pred_mat), ncol = length(lp_pred)))
#names(mean_pred) <- site_lookup$Site

sp_names <- colnames(veg_model_standata$pa) # species names, same for all 4 models

# Replace underscore with space and capitalize first letter of each word:
sp_names <- gsub("_", " ", sp_names)
sp_names <- tools::toTitleCase(sp_names)

quantiles_list <- list()

for (i in 1:(length(veg_lp_pred))){
  quantiles_list[[i]] <- data.frame(inund_days = c(w_pred, w_IVT_pred, 
                                                   w_winter_pred, w_autumn_pred),
                                    period = c(rep("year", times = length(w_pred)),
                                               rep("IVT", times = length(w_IVT_pred)),
                                               rep("winter", times = length(w_winter_pred)),
                                               rep("autumn", times = length(w_autumn_pred))),
                                    sp_name = rep(sp_names[i], times = length(w_pred) + 
                                                                       length(w_IVT_pred) + 
                                                                       length(w_winter_pred) +
                                                                       length(w_autumn_pred)))
  
  # Calculate predicted probabilities from linear predictors:
  p_pred[[i]] <- boot::inv.logit(veg_lp_pred[[i]])
  p_pred_IVT[[i]] <- boot::inv.logit(veg_IVT_lp_pred[[i]])
  p_pred_winter[[i]] <- boot::inv.logit(veg_winter_lp_pred[[i]])
  p_pred_autumn[[i]] <- boot::inv.logit(veg_autumn_lp_pred[[i]])
  
  quantiles_list[[i]]$lower <- quantiles_list[[i]]$med <- quantiles_list[[i]]$upper <- NA
  
  quantiles_list[[i]]$lower[quantiles_list[[i]]$period == "year"] <- 
    apply(p_pred[[i]], 2, FUN = quantile, probs = 0.025)
  quantiles_list[[i]]$lower[quantiles_list[[i]]$period == "IVT"] <- 
    apply(p_pred_IVT[[i]], 2, FUN = quantile, probs = 0.025)
  quantiles_list[[i]]$lower[quantiles_list[[i]]$period == "winter"] <-
    apply(p_pred_winter[[i]], 2, FUN = quantile, probs = 0.025)
  quantiles_list[[i]]$lower[quantiles_list[[i]]$period == "autumn"] <-
    apply(p_pred_autumn[[i]], 2, FUN = quantile, probs = 0.025)
  
  quantiles_list[[i]]$med[quantiles_list[[i]]$period == "year"] <- 
    apply(p_pred[[i]], 2, FUN = median)
  quantiles_list[[i]]$med[quantiles_list[[i]]$period == "IVT"] <- 
    apply(p_pred_IVT[[i]], 2, FUN = median)
  quantiles_list[[i]]$med[quantiles_list[[i]]$period == "winter"] <-
    apply(p_pred_winter[[i]], 2, FUN = median)
  quantiles_list[[i]]$med[quantiles_list[[i]]$period == "autumn"] <-
    apply(p_pred_autumn[[i]], 2, FUN = median)
  
  quantiles_list[[i]]$upper[quantiles_list[[i]]$period == "year"] <- 
    apply(p_pred[[i]], 2, FUN = quantile, probs = 0.975)
  quantiles_list[[i]]$upper[quantiles_list[[i]]$period == "IVT"] <- 
    apply(p_pred_IVT[[i]], 2, FUN = quantile, probs = 0.975)
  quantiles_list[[i]]$upper[quantiles_list[[i]]$period == "winter"] <-
    apply(p_pred_winter[[i]], 2, FUN = quantile, probs = 0.975)
  quantiles_list[[i]]$upper[quantiles_list[[i]]$period == "autumn"] <-
    apply(p_pred_autumn[[i]], 2, FUN = quantile, probs = 0.975)
}

# Combine into a big dataframe:
veg_quantiles_df <- do.call(rbind, quantiles_list)

# Set second part of sp_name to lower-case:
veg_quantiles_df$sp_name[veg_quantiles_df$sp_name == "Alternanthera Denticulata"] <- "Alternanthera denticulata"
veg_quantiles_df$sp_name[veg_quantiles_df$sp_name == "Persicaria Prostrata"] <- "Persicaria prostrata"
veg_quantiles_df$sp_name[veg_quantiles_df$sp_name == "Poa Labillardierei"] <- "Poa labillardierei"

veg_quantiles_df$sp_no <- as.numeric(factor(veg_quantiles_df$sp_name, levels = c(
  "Ground Layer", "Inundation Tolerant", "Grass Species", "Juncus Species", "Sedge Species",
  "Alternanthera denticulata", "Persicaria prostrata", "Poa labillardierei")))

