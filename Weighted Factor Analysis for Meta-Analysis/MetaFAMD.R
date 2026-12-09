# MetaFAMD Function

library(dplyr)
library(here)
library(FactoMineR)
library(metafor)

# load data
McLouth_Data <- readRDS(here("data/McLouth_data.rds"))


# MetaFAMD function
MetaFAMD <- function(data, study_col, yi_col, vi_col, rho, num_pcs,
                      singleton_weight = 1, ...) {

  dat <- data %>%
    select(-all_of(c(yi_col, vi_col, study_col)))

  # Cleaning
  s <- data[[study_col]]
  if (!is.factor(s)) s <- factor(s)
  y <- as.numeric(data[[yi_col]])
  v <- as.numeric(data[[vi_col]])

  # Split by study
  split_idx <- split(seq_len(nrow(data)), s)

  # tau2 via an intercept-only rma.mv model
  N <- nrow(data)
  V <- matrix(0, N, N)
  for (idx in split_idx) {
    if (length(idx) > 1) {
      V[idx, idx] <- rho * outer(sqrt(v[idx]), sqrt(v[idx]))
    }
    V[cbind(idx, idx)] <- v[idx]
  }

  mv_df <- data.frame(y = y, study = s)
  tau2_fit <- rma.mv(
    yi     = y,
    V      = V,
    random = ~ 1 | study,
    data   = mv_df,
    method = "REML"
  )
  tau2_hat <- as.numeric(tau2_fit$sigma2[1])

  # Inverse-eigenvalue row weights
  # Singleton studies (k_j = 1) have no within-study eigenvalue, so they get a fixed default weight instead (singleton_weight, default 1). 

  study_lambda1 <- setNames(rep(NA_real_, length(split_idx)), names(split_idx))
  study_weight  <- setNames(rep(NA_real_, length(split_idx)), names(split_idx))

  for (study_name in names(split_idx)) {
    idx <- split_idx[[study_name]]
    k_j <- length(idx)

    if (k_j <= 1L) {
      study_weight[[study_name]] <- singleton_weight
      next
    }

    famd_j <- tryCatch(
      FAMD(dat[idx, , drop = FALSE], ncp = 1, graph = FALSE),
      error = function(e) NULL
    )

    if (is.null(famd_j)) {
      study_weight[[study_name]] <- singleton_weight
    } else {
      lambda1 <- famd_j$eig[1, 1]
      study_lambda1[[study_name]] <- lambda1
      study_weight[[study_name]]  <- 1 / max(lambda1, 1e-8)
    }
  }

  inverse_eigen_w <- numeric(nrow(data))
  for (study_name in names(split_idx)) {
    idx <- split_idx[[study_name]]
    inverse_eigen_w[idx] <- study_weight[[study_name]]
  }

  MetaFAMD_result <- FAMD(dat, ncp = num_pcs, row.w = inverse_eigen_w, ...)

  list(
    results       = MetaFAMD_result,
    tau2          = tau2_hat,
    study_lambda1 = study_lambda1,
    study_weight  = study_weight
  )

}


# Example function call
MetaFAMD_model <- MetaFAMD(
  data   = McLouth_Data,
  study = "study_id",
  yi    = "g",
  vi    = "Vg",
  rho   = 0.8,
  num_pcs = 100,
  graph = FALSE
)

# Example function results
MetaFAMD_model$tau2           # Reports tau squared for the model (via rma.mv intercept model)
MetaFAMD_model$results        # Reports the principal component results from the MetaFAMD
MetaFAMD_model$study_lambda1  # Each study's leading eigenvalue (NA for singleton/failed studies)
MetaFAMD_model$study_weight   # Each study's inverse-eigenvalue weight used in the final FAMD
