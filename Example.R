# Required packages
ps <- c('mvtnorm','MASS', 'glmnet', 'doParallel', 'foreach','pracma', 'Matrix') 
lapply(ps, function(x){library(x, character.only = T)}) 

# === Synthetic Data Generator for HCAP Demonstration ===
# Simulates multivariate response data with a known low-rank structure.
# Input:
#   - n: Number of subjects
#   - p: Dimension of multivariate response
#   - q: Number of covariates
#   - tvec: Length-n vector of within-subject sample sizes
#   - xcov, xdis: Covariate correlation structure and distribution
#   - ydis: Response distribution
#   - rho: AR(1) correlation parameter for covariates (if used)
#   - b0: True coefficient matrix (q x p)
#   - phi: True projection matrix (p x p)
# Output:
#   - List containing simulated responses y and covariates x

simdat <- function(n, p, q, tvec, 
                   xcov = c("id", "ar1"),
                   xdis = c("Gaussian", "t"), 
                   ydis = c("Gaussian", "t4", "t2", "GammaSkewed", "matgamma"),
                   rho = 0.5, b0, phi) {
  xcov <- match.arg(xcov)
  xdis <- match.arg(xdis)
  ydis <- match.arg(ydis)
  
  # Generate X matrix
  if (xdis == "Gaussian") {
    if (xcov == "id") {
      xmat <- matrix(rnorm(n * (q - 1)), nrow = n)
    } else if (xcov == "ar1") {
      HH <- abs(outer(1:(q - 1), 1:(q - 1), "-"))
      sigma1 <- rho^HH
      xmat <- MASS::mvrnorm(n, rep(0, q - 1), sigma1)
    }
  } else if (xdis == "t") {
    if (xcov == "id") {
      xmat <- matrix(rt(n * (q - 1), df = 5), nrow = n)
    } else if (xcov == "ar1") {
      HH <- abs(outer(1:(q - 1), 1:(q - 1), "-"))
      sigma1 <- rho^HH
      xmat <- mvtnorm::rmvt(n, delta = rep(0, q - 1), sigma = sigma1, df = 5)
    }
  }
  
  if (nrow(xmat) != n || ncol(xmat) != (q - 1)) stop("Check xcov or x generation.")
  if (nrow(b0) != q || ncol(b0) != p) stop("Check b0 dimensions.")
  
  xmat <- cbind(1, xmat)  # Add intercept column
  
  # Linear predictor
  lp <- matrix(NA, nrow = n, ncol = p)
  idx1 <- colSums(b0[-1, ]) != 0
  idx0 <- !idx1
  lp[, idx1] <- exp(xmat %*% b0[, idx1])
  lp[, idx0] <- exp(sapply(b0[1, idx0], function(x) { rnorm(n, x, 0.5) }))
  
  lam <- apply(lp, 1, diag)
  LAM <- lapply(1:n, function(i) matrix(lam[, i], nrow = p))
  LAM_arr <- array(unlist(LAM), dim = c(p, p, n))
  
  sigma <- apply(LAM_arr, 3, function(x) phi %*% x %*% t(phi))
  Sig_arr <- array(unlist(sigma), dim = c(p, p, n))
  
  # Generate Y based on ydis
  if (ydis == "Gaussian") {
    y <- lapply(1:n, function(i) {
      mvtnorm::rmvnorm(tvec[i], mean = rep(0, p), sigma = Sig_arr[, , i])
    })
  } else if (ydis == "t4") {
    df_t <- 4
    y <- lapply(1:n, function(i) {
      mvtnorm::rmvt(tvec[i], delta = rep(0, p), sigma = Sig_arr[, , i], df = df_t)
    })
  } else if (ydis == "t2") {
    df_t <- 2
    y <- lapply(1:n, function(i) {
      mvtnorm::rmvt(tvec[i], delta = rep(0, p), sigma = Sig_arr[, , i], df = df_t)
    })
  } else if (ydis == "GammaSkewed") {
    # shape_gamma <- 3
    
    generate_y_gamma_safe <- function(ti, Sigma_i, p, shape_gamma = 3, max_attempts = 10) {
      for (attempt in 1:max_attempts) {
        z_i <- mvtnorm::rmvnorm(ti, mean = rep(0, p), sigma = Sigma_i)
        mu_mat <- log(1 + exp(z_i / 4))
        mu_mat <- pmax(mu_mat, 1e-3)  # ensure mu > 0
        rate_mat <- shape_gamma / mu_mat
        
        y_raw <- tryCatch({
          matrix(rgamma(ti * p, shape = shape_gamma, rate = as.vector(rate_mat)),
                 nrow = ti, ncol = p, byrow = FALSE)
        }, warning = function(w) NA, error = function(e) NA)
        
        if (!is.null(y_raw) && all(is.finite(y_raw))) {
          return(scale(y_raw, center = TRUE, scale = FALSE))
        }
        # 否则继续下一次尝试
      }
      warning("Failed to generate valid y after ", max_attempts, " attempts.")
      return(matrix(NA, nrow = ti, ncol = p))  # 或者 stop() 强制终止
    }
    
    y <- lapply(1:n, function(i) {
      generate_y_gamma_safe(tvec[i], Sig_arr[,,i], p, shape_gamma = 3)
    })
    
    # y <- lapply(1:n, function(i) {
    #   z_i <- mvtnorm::rmvnorm(tvec[i], mean = rep(0, p), sigma = Sig_arr[, , i])
    #   mu_mat <- log(1 + exp(z_i / 4))
    #   mu_mat <- pmax(mu_mat, 1e-3)  # ensure mu > 0
    #   rate_mat <- shape_gamma / mu_mat
    #   y_raw <- matrix(rgamma(tvec[i] * p, shape = shape_gamma, rate = as.vector(rate_mat)),
    #          nrow = tvec[i], ncol = p, byrow = FALSE)
    #   y_centered <- scale(y_raw, center = TRUE, scale = FALSE)
    #   return(y_centered)
    #   return(y_raw)
    # })
  } else if (ydis == "matgamma") {
    # matrix gamma distribution
    y <- lapply(1:n, function(i) {
      Sigi <- Sig_arr[,,i]
      # 相关系数矩阵
      corSigi <- cov2cor(Sigi)
      # 均值参数
      theta <- sqrt(diag(Sigi))
      # Copula采样
      Z <- mvtnorm::rmvnorm(tvec[i], mean = rep(0, p), sigma = corSigi)
      U <- pnorm(Z)
      Y <- matrix(qgamma(U, shape = 1, scale = rep(theta, each = tvec[i])), nrow = tvec[i], ncol = p)
      scale(Y, center = TRUE, scale = FALSE) # 可选中心化，按你的需要
    })
  }
  
  dat <- list("y" = y, "x" = xmat)
  return(dat)
}

# === Simulate Synthetic Data for HCAP Demonstration ===
# Generates synthetic (X, Y_list) data with known projection and coefficients.
# Output:
#   - List containing X, Y_list, gamma_true, and beta_true.

simulate_data_hcap <- function(n = 100, p = 5, q = 200, tvec = rep(100, 100), seed = 2023) {
  set.seed(seed)
  
  s2 <- c(10, 20, 30)
  s3 <- c(15, 25, 35)
  
  b0 <- matrix(0, nrow = q, ncol = p)
  b0[s2, 2] <- c(2, 2, -2)
  b0[s3, 3] <- c(1, -1, 1)
  b0[1, ] <- sample(c(-10:-1, 1:10), size = p, replace = TRUE)
  
  phi_common <- matrix(c(0.447, 0.447, 0.447, 0.447, 0.447,
                         0.447, -0.862, 0.138, 0.138, 0.138,
                         0.447, 0.138, -0.862, 0.138, 0.138,
                         0.447, 0.138, 0.138, -0.862, 0.138,
                         0.447, 0.138, 0.138, 0.138, -0.862),
                       nrow = p)
  
  dat <- simdat(n = n, p = p, q = q, tvec = tvec,
                xcov = "id", xdis = "Gaussian", ydis = "Gaussian",
                rho = 0.5, b0 = b0, phi = phi_common)
  return(list(X = dat$x, Y_list = dat$y, gamma_true = phi_common[, 2:3], beta_true = b0))
}

# Example usage:
data_obj <- simulate_data_hcap()
result <- run_HCAP_pipeline(X = data_obj$X, Y_list = data_obj$Y_list)
head(data.frame(beta = result$inference[[1]]$ss.beta, pval = result$inference[[1]]$p, freq = result$inference[[1]]$sel.freq))
