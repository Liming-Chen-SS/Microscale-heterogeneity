# Community heterogeneity: generalized Lotka-Volterra dynamics with immigration,
# optional mortality and local extinction.
# Rate matrices have particles in rows and taxa in columns.
# Mortality and local extinction are disabled in the default settings.

rm(list=ls(all=TRUE))
require(tidyverse)
library(gridExtra)
library(e1071)
library(beepr)

library(ggplot2)
library(dplyr)
library(tidyr)
library(moments)
library(ggridges)
library(vegan)
library(MASS)

# Generate particle-by-taxon mortality coefficients from lognormal weights.
# Each taxon has the specified mean across particles.
model29_mortality_coefficients <- function(z, mean_mortality, cv_partmortality) {
  stopifnot(is.matrix(z), all(is.finite(z)), length(mean_mortality) == 1L,
            is.finite(mean_mortality), mean_mortality >= 0,
            length(cv_partmortality) == 1L, is.finite(cv_partmortality),
            cv_partmortality >= 0)
  if (mean_mortality == 0 || cv_partmortality == 0) {
    return(matrix(mean_mortality, nrow(z), ncol(z)))
  }
  sdlog <- sqrt(log1p(cv_partmortality^2))
  weights <- exp(sdlog * z)
  sweep(weights, 2L, colMeans(weights), "/") * mean_mortality
}

# Draw reproducible normal scores without changing the main RNG state.
model29_mortality_scores <- function(np, nm, seed) {
  original_rng <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(original_rng)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", original_rng, envir = .GlobalEnv)
  })
  set.seed(seed)
  matrix(rnorm(np * nm), np, nm)
}

# Apply binomial cell losses using the abundance-to-cell conversion.
model29_sample_survivors <- function(x, death_probability, cells_per_abundance) {
  n <- pmax(1, round(x * cells_per_abundance))
  deaths <- rbinom(length(n), size = n, prob = death_probability)
  x * (1 - deaths / n)
}

# Convert the nominal full-simulation risk to cumulative hazards.
# The specified CV describes hazard variation among particles within a taxon.
model29_extinction_probability <- function(scores, local_extinction_risk,
                                           cv_partextinction, steps) {
  stopifnot(length(local_extinction_risk) == 1L, is.finite(local_extinction_risk),
            local_extinction_risk >= 0, local_extinction_risk < 1,
            length(steps) == 1L, is.finite(steps), steps >= 1, steps == floor(steps))
  mean_hazard <- -log1p(-local_extinction_risk)
  hazard <- model29_mortality_coefficients(scores, mean_hazard, cv_partextinction)
  -expm1(-hazard / steps)
}

# Sample local-extinction events over taxon-by-time positions.
# Use a separate seed and restore the main RNG state afterward.
model29_extinction_schedule <- function(step_probability, steps, seed) {
  p <- as.matrix(step_probability)
  schedule <- vector("list", steps)
  candidate_probability <- max(p)
  if (candidate_probability == 0) return(schedule)
  nm <- nrow(p)
  original_rng <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(original_rng)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", original_rng, envir = .GlobalEnv)
  })
  set.seed(seed)
  n <- rbinom(1L, nm * steps, candidate_probability)
  if (n == 0) return(schedule)
  positions <- sample.int(nm * steps, n) - 1L
  taxon <- positions %% nm + 1L
  step <- positions %/% nm + 1L
  accepted <- which(p[taxon, , drop = FALSE] > runif(n, 0, candidate_probability), arr.ind = TRUE)
  by_step <- split(taxon[accepted[, 1L]] + nm * (accepted[, 2L] - 1L), step[accepted[, 1L]])
  schedule[as.integer(names(by_step))] <- unname(by_step)
  schedule
}

# Simulation settings and result storage.
num_iterations <- 100  # Simulation replicates per setting.
otu_table_list <- list()  # Accepted source-pool relative-abundance matrices.
res_ra_list <- list()  # Endpoint particle relative-abundance matrices.
mean_dist_vector <- numeric(num_iterations)
cv_mean_vector <- numeric(num_iterations)
Heterogeneity_vector <- numeric(num_iterations)

sigma_mig_values <- c(0.1)  # Between-taxon immigration variation (log-scale SD).

for (sigma_mig in sigma_mig_values)
{

 extinction_ever_vector <- rep(NA_real_, num_iterations)
 extinction_event_vector <- rep(NA_real_, num_iterations)
 endpoint_zero_vector <- rep(NA_real_, num_iterations)

 for (a in 1:num_iterations)
 {
 # Generate a synthetic source pool and quantify its heterogeneity.
 num_samples <- 100  # Number of source-pool samples.
 num_otus <- 100  # Number of source-pool taxa; keep equal to nm.

 mean_size <- 100  # Mean negative-binomial abundance.
 dispersion <- 0.34  # Negative-binomial size; smaller values increase overdispersion.
 target_mean_min <- 0.1  # Lower bound for source-pool mean Bray-Curtis dissimilarity.
 target_mean_max <- 0.9  # Upper bound for source-pool mean Bray-Curtis dissimilarity.

  otu_table <- matrix(rnbinom(n = num_samples * num_otus, mu = mean_size, size = dispersion), nrow = num_samples, ncol = num_otus)
  # Reject invalid source draws without reusing a previous replicate.
  source_totals <- rowSums(otu_table)
  mean_dist <- NA_real_
  if (all(source_totals > 0)) {
    otu_table_ra <- otu_table / source_totals
    diss_matrix <- vegdist(otu_table_ra, method = "bray")
    mean_dist <- mean(diss_matrix)
    cv <- apply(otu_table_ra, 2, sd) / colMeans(otu_table_ra)
  }
  if (!is.finite(mean_dist) || mean_dist < target_mean_min || mean_dist > target_mean_max ||
      any(!is.finite(cv))) {
    mean_dist_vector[a] <- cv_mean_vector[a] <- Heterogeneity_vector[a] <- NA_real_
    otu_table_list[a] <- res_ra_list[a] <- list(NULL)
    next
  }
  otu_table_list[[a]] <- otu_table_ra
  cv_mean_vector[a] <- mean(cv)
  mean_dist_vector[a] <- mean_dist

 # Particle community parameters.
 np <- 100  # Number of particles.
 nm <- 100  # Number of taxa; keep equal to num_otus.

 mean_mig = 1  # Reference mean taxon-level immigration coefficient.
 mean_grate = 1  # Reference mean taxon-level growth coefficient.

 # Optional mortality and local extinction.
 # Set mean_mortality and local_extinction_risk to 0 for the baseline.
 mean_mortality <- 0  # Set to 0.50 * mean_grate to enable the mortality example.
 cv_partmortality <- 0.15  # Target mortality CV among particles for each taxon (SD / mean).
 mortality_mode <- "rate"  # "rate": expected survival; "cell": binomial cell losses.
 mortality_initial_cells <- 1000  # Reference initial cells per particle in "cell" mode.
 mortality_seed <- 20261125L  # Seed for mortality draws.

 local_extinction_risk <- 0  # Nominal full-simulation event risk; 0 disables extinction.
 cv_partextinction <- 0.15  # Target CV of cumulative extinction hazards among particles.
 extinction_seed <- 20310000L  # Seed for local-extinction draws.
 stopifnot(is.finite(local_extinction_risk), local_extinction_risk >= 0,
           local_extinction_risk < 1, is.finite(cv_partextinction), cv_partextinction >= 0)
 stopifnot(mortality_mode %in% c("rate", "cell"), is.finite(mortality_initial_cells),
           mortality_initial_cells > 0)

 sigma_grate = 0.1  # Between-taxon growth variation (log-scale SD).

 cv_partmrate = cv  # Source CV vector used as the sdlog argument in rlnorm below.
 cv_partgrate = 0.1  # Within-taxon growth variation among particles (log-scale SD).

 # Sample mean-corrected lognormal baseline coefficients for each taxon.
 pars <- list( mag = 1:nm, lambda = mean_mig*rlnorm( nm,0, sigma_mig )*exp(-sigma_mig^2 / 2),
              rm =  mean_grate*rlnorm( nm,0, sigma_grate )*exp(-sigma_grate^2 / 2)) %>%
   as.data.frame()

 tf <- 100  # Model time scale used to normalize rate coefficients.

 # Draw mortality coefficients once per replicate and scale them by tf.
 mortality_z <- model29_mortality_scores(np, nm, mortality_seed + a)
 mortality_rate <- model29_mortality_coefficients(mortality_z, mean_mortality,
                                                  cv_partmortality) / tf

 if (local_extinction_risk > 0) {
   extinction_scores <- model29_mortality_scores(np, nm, extinction_seed + a)
   extinction_horizon_risk <- model29_extinction_probability(extinction_scores, local_extinction_risk,
                                                            cv_partextinction, 1L)
   extinction_event_count <- extinction_taxa_count <- integer(np)
 }

 # Generate particle-by-taxon immigration rates and divide by tf.
 lambda <- matrix(0, nrow = np, ncol = nm)
 for (i in 1:nm)
     {
    lambda[ ,i] <- as.numeric(pars[i, 2]) * rlnorm(np, 0, cv_partmrate) / tf
     }

 # Generate particle-by-taxon growth rates and divide by tf.
 r <- matrix(0, nrow = np, ncol = nm)
 for (i in 1:nm)
      {
     r[ ,i] <- as.numeric(pars[i, 3]) * rlnorm(np, 0, cv_partgrate) / tf
      }

 res <- matrix(0, nrow = np, ncol = nm)

 # Simulate each particle independently.
 for (p in 1:np )
       {

     T <- 1000  # Number of stored time points; updates run from 2 to T.

     step <- tf / T  # Numerical time increment.

     # Draw competition coefficients; the default off-diagonal mean is 0.1.
     A_mean_range <- c(0.1, 0.1)
     A_mean <- seq(A_mean_range[1], A_mean_range[2], length.out = nm)
     AA <- matrix(runif(nm * nm) * A_mean * 2, nrow = nm, ncol = nm)
     AA <- AA - diag(diag(AA)) + diag(nm)  # Set self-regulation to 1.

     N_mean <- 1 / (nm * A_mean * sqrt(pi/2))
     sigma3 <- N_mean / 12
     NN <- matrix(0, nrow = T, ncol = nm)

     # Generate positive initial taxon abundances.
     N0 <- abs(rnorm(nm, N_mean, sigma3))
     NN[1, ] <- N0

     if (local_extinction_risk > 0) {
       extinction_step_probability <- -expm1(log1p(-extinction_horizon_risk[p, ]) / (T - 1L))
       extinction_schedule <- model29_extinction_schedule(extinction_step_probability, T - 1L,
                                                         extinction_seed + num_iterations + (a - 1L) * np + p)
       reset_taxa <- logical(nm)
     }

     # Convert fixed mortality rates to per-step death and survival probabilities.
     death_probability <- -expm1(-mortality_rate[p, ] * step)
     survival_probability <- 1 - death_probability
     if (mean_mortality > 0 && mortality_mode == "cell") {
       # Use the same reference abundance-to-cell scale for all particles.
       initial_model_abundance <- sum(N_mean)
       cells_per_abundance <- mortality_initial_cells / initial_model_abundance
       original_model_rng <- get(".Random.seed", envir = .GlobalEnv)
       set.seed(mortality_seed + num_iterations + (a - 1L) * np + p)
     }

     # Advance growth and immigration with the existing four-stage update.
     result <- matrix(0, nrow = T, ncol = nm)
     for (t in 2:T) {
       for (j in 1:nm) {
         k1 <- r[p,j] * NN[(t - 1), j] * (1 - sum(AA[j, ] * NN[(t - 1), ])) * step + lambda[p,j] * step
         k2 <- r[p,j] * (NN[(t - 1), j] + k1 / 2 ) * (1 - sum(AA[j, ] * (NN[(t - 1), ]))) * step + lambda[p,j] * step
         k3 <- r[p,j] * (NN[(t - 1), j] + k2 / 2 ) * (1 - sum(AA[j, ] * (NN[(t - 1), ]))) * step + lambda[p,j] * step
         k4 <- r[p,j] * (NN[(t - 1), j] + k3) * (1 - sum(AA[j, ] * (NN[(t - 1), ]))) * step + lambda[p,j] * step
         NN[t, j] <- NN[(t - 1), j] + 1/6 * (k1 + 2*k2 + 2*k3 + k4)
                       }
        # Stop this particle simulation if its predicted abundances are invalid.
        if ((mean_mortality > 0 || local_extinction_risk > 0) &&
            any(!is.finite(NN[t, ]) | NN[t, ] < 0)) {
          res[p, ] <- NA_real_
          break
        }
        # Apply expected survival or binomial cell losses.
        if (mean_mortality > 0) {
          candidate <- NN[t, ]
          NN[t, ] <- if (mortality_mode == "cell") {
            model29_sample_survivors(candidate, death_probability, cells_per_abundance)
          } else {
            candidate * survival_probability
          }
        }
        if (local_extinction_risk > 0) {
          # Reset selected positive populations to zero; later immigration can restore them.
          index <- extinction_schedule[[t - 1L]]
          if (length(index)) {
            index <- index[NN[t, index] > 0]
            NN[t, index] <- 0
            reset_taxa[index] <- TRUE
            extinction_event_count[p] <- extinction_event_count[p] + length(index)
          }
        }
        result <- NN
        res[p, ] <- result[T,]
                    }
       if (mean_mortality > 0 && mortality_mode == "cell") {
         assign(".Random.seed", original_model_rng, envir = .GlobalEnv)
       }
       if (local_extinction_risk > 0) {
         extinction_taxa_count[p] <- sum(reset_taxa)
       }
        }

 # Remove endpoint rows containing missing values.
 res_fil <- res[complete.cases(res), ]

 # Convert endpoint abundances to relative abundances.
 res_ra <- res_fil / rowSums(res_fil)
 # Set relative abundances below 1e-5 to zero.
 res_ra[res_ra < 0.00001] <- 0
 # Remove undefined profiles, including division by an all-zero row total.
 res_ra <- res_ra[complete.cases(res_ra), ]
 res_ra_list[[a]] <- res_ra

 # Convert unique pairwise distances to a long-format table.
 dist.to.df <- function(d)
         {
   size <- attr(d, "Size")
   return(
     data.frame(
       subset(expand.grid(row=2:size, col=1:(size-1)), row > col),
       distance=as.numeric(d),
       row.names = NULL  )
      )  }

  # Calculate mean pairwise Bray-Curtis dissimilarity among particles.
  d <- vegdist(res_ra, "bray")
  d <- dist.to.df(d)
  Heterogeneity_mean <- mean(d[,3])
  Heterogeneity_vector[a] <- Heterogeneity_mean
  if (local_extinction_risk > 0) {
    # Summarize resets and exact zeros using unthresholded endpoint abundances.
    keep <- complete.cases(res) & rowSums(res) > 0
    if (any(keep)) {
      extinction_ever_vector[a] <- mean(extinction_taxa_count[keep]) / nm
      extinction_event_vector[a] <- mean(extinction_event_count[keep]) / nm
      endpoint_zero_vector[a] <- mean(res[keep, , drop = FALSE] == 0)
    }
  }
  }

# Export one row per replicate: source-pool dissimilarity, mean source CV,
# and endpoint particle dissimilarity. Add extinction summaries when enabled.
mean_dist_df <- data.frame(mean_dist = mean_dist_vector)
cv_mean_df <- data.frame(cv_mean = cv_mean_vector)
heterogeneity_df <- data.frame(Heterogeneity = Heterogeneity_vector)

result_df <- cbind(mean_dist_df, cv_mean_df, heterogeneity_df)

# Include the parameter settings in the output filename.
output_file <- paste0("output_", dispersion, "_sigma_mig_", sigma_mig, ".csv")
mortality_tag <- paste0("_mortality_", mortality_mode, "_", mean_mortality,
                        "_cv_", cv_partmortality)
if (mortality_mode == "cell") {
  mortality_tag <- paste0(mortality_tag, "_cells_", mortality_initial_cells)
}
output_file <- sub("[.]csv$", paste0(mortality_tag, ".csv"), output_file)
if (local_extinction_risk > 0) {
  result_df$ever_population_reset <- extinction_ever_vector
  result_df$reset_events_per_population <- extinction_event_vector
  result_df$endpoint_zero_fraction <- endpoint_zero_vector
  tag <- paste0("_extinction_", local_extinction_risk, "_cv_", cv_partextinction)
  output_file <- sub("[.]csv$", paste0(tag, ".csv"), output_file)
}
write.csv(result_df, output_file, row.names = FALSE)

}
