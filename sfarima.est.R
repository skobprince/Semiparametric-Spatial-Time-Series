sfarima.est = function(R_mat, model_order = list(ar = c(1, 1), ma = c(1, 1)),
                       K1 = 150, K2 = 150)
{
  n_x = dim(R_mat)[1]; n_t = dim(R_mat)[2]
  nar1 = model_order$ar[1]
  nar2 = model_order$ar[2]
  nma1 = model_order$ma[1]
  nma2 = model_order$ma[2]
  narma1 = model_order$ar[1] + model_order$ma[1]
  narma2 = model_order$ar[2] + model_order$ma[2]
  
  theta0 = c(0, rep(0, narma1), 0, rep(0, narma2))
  k.max = 3
  for(k in 1:k.max){
    result = stats::optim(theta0, sfarima.rss, R_mat = R_mat, model_order = model_order,
                   K1 = K1, K2 = K2, lower = c(0, rep(-Inf, narma1), 0, rep(-Inf, narma2)),
                   upper = c(0.495, rep(Inf, narma1), 0.495, rep(Inf, narma2)),
                   method = "L-BFGS-B")
    theta = result$par
    rss = result$value
    if (max(abs(theta - theta0)) < 5 / 1000) {
      k = k
      break
    }
    else {
      theta0 = theta
    }
  }
  
  sig_eta = sqrt(rss / (n_x * n_t))
  #sig_eta = sqrt(rss / (K1 * K2))
  
  # ar_mat = c(1, theta[-1][0:nar1]) %*% t(c(1, theta[-(1:(2 + narma1))][0:nar2]))
  
  ar_x = c(theta[-1][0:nar1])
  ar_t = c(theta[-(1:(2 + narma1))][0:nar2])

  # ma_mat = c(1, theta[-(1 :(1 + nar1))][0:nma1]) %*%
  #                       t(c(1, theta[-(1:(2 + narma1 + nar2))][0:nma2]))
  
  ma_coefs = c(theta[-(1 :(1 + nar1))][0:nma1], theta[-(1:(2 + narma1 + nar2))][0:nma2])
  
  ma_x = c(theta[-(1 :(1 + nar1))][0:nma1])
  ma_t = c(theta[-(1:(2 + narma1 + nar2))][0:nma2])
  
  res = sfarima.residuals(R_mat = R_mat, 
                           model = list(d_x = theta[1], d_t = theta[narma1 + 2],
                                        ar_x = ar_x, ar_t = ar_t, ma_x = ma_x, ma_t = ma_t))
  
  sfarima_return = list(model = list(d_xt = c(d_x = theta[1], d_t = theta[narma1 + 2]),
                        ar_xt = c(ar_x = ar_x, ar_t = ar_t),
                        ma_xt = c(ma_x = ma_x, ma_t = ma_t),
                        sigma = sig_eta),
                        res = res)
  return(sfarima_return)
}

### helper functions

sfarima.rss = function(theta, 
                       R_mat, 
                       model_order = list(ar = c(1, 1), ma = c(1, 1)),
                       K1 = 200, K2 = 200) {
  nar1 = model_order$ar[1]
  nar2 = model_order$ar[2]
  nma1 = model_order$ma[1]
  nma2 = model_order$ma[2]
  narma1 = model_order$ar[1] + model_order$ma[1]
  narma2 = model_order$ar[2] + model_order$ma[2]
  
  d1 = theta[1]
  phi1 = theta[-1][0:nar1]
  psi1 = theta[-(1 :(1 + nar1))][0:nma1]
  d2 = theta[narma1 + 2]
  phi2 = theta[-(1:(2 + narma1))][0:nar2]
  psi2 = theta[-(1:(2 + narma1 + nar2))][0:nma2]
  
  n1 = nrow(R_mat)
  n2 = ncol(R_mat)
  K1 = min(K1, n1)
  K2 = min(K2, n2)
  
  bk1 = arcoef(ar = phi1, ma = psi1, d = d1, k = K1)
  
  bk2 = arcoef(ar = phi2, ma = psi2, d = d2, k = K2)
  
  ######### calculating the RSS
  
  #e.est = xi.est = matrix(0, K1, K2)
  e.est = xi.est = matrix(0, n1, n2)
  
  ### 1st stage
  
  bk2 = t(bk2)
  R_mat = t(R_mat)
  
  # for(j in 1:K2) {
  #   xi.est[, j] = bk2[1:j] %*% R_mat[j:1, 1:K1]
  # }
  
  for(j in 1:n2) {
    if (j <= K2) {
      xi.est[, j] = bk2[1:j] %*% R_mat[j:1, ]
    }
    else {
      xi.est[, j] = bk2 %*% R_mat[j:(j - K2), ]
    }
  }
  
  ### 2nd stage
  
  bk1 = as.matrix(t(bk1))
  
  # for(i in 1:K1) {
  #   e.est[i, ] = bk1[1:i] %*% xi.est[i:1, ]
  # }
  
  for(i in 1:n1) {
    if (i <= K1) {
      e.est[i, ] = bk1[1:i] %*% xi.est[i:1, ]
    }
    else {
      e.est[i, ] = bk1 %*% xi.est[i:(i - K1), ]
    }
    
  }
  
  rss = sum(e.est^2)
  return(rss)
  
}

arcoef <- function(ar = 0, ma = 0, d = 0, k = 50) {
  p = length(ar[ar != 0])
  q = length(ma[ma != 0])
  if (p == 0) {
    ar = 0
  }
  if (q == 0) {
    ma = 0
  }
  
  ar.coef = c(1, -ar, rep(0, k - p))
  arma.coef = (1:(k + 1)) * 0
  arma.coef[1] = 1
  
  if (p | q > 0) {
    for (i in 2:(k + 1)) {
      if ((i - q) < 1) {
        arma.coef[i] = -sum(ma[1:(q - abs(i - q) - 1)] * arma.coef[(i - 1):1]) - (-ar.coef[i])
      } else {
        arma.coef[i] = -sum(ma[1:q] * arma.coef[(i - 1):(i - q)]) - (-ar.coef[i])
      }
    }
  } else {
    arma.coef**0
  }
  
  d.coef = choose(d, 0:k) * ((-1)^(0:k))
  
  coef.all = (1:(k + 1)) * 0
  for (j in 1:(k + 1)) {
    coef.all[j] = sum(d.coef[1:j] * arma.coef[j:1])
  }
  drop(coef.all)
}

sfarima.residuals <- function (R_mat, model) 
{
  n_x = dim(R_mat)[1]
  n_t = dim(R_mat)[2]
  k_x = min(150, n_x)
  k_t = min(150, n_t)
  E_itm = R_mat * 0
  E_fnl = R_mat * 0
  d_x = model$d_x
  d_t = model$d_t
  ar_x = model$ar_x
  ar_t = model$ar_t
  ma_x = model$ma_x
  ma_t = model$ma_t
  coef_x = arcoef(ar = ar_x, ma = ma_x, d = d_x, k = k_x)
  coef_t = arcoef(ar = ar_t, ma = ma_t, d = d_t, k = k_t)
  for (j in 1:n_t) {
    E_itm[, j] = R_mat[, j:max(1, j - k_t + 1), drop = FALSE] %*% 
      coef_t[1:min(j, k_t), drop = FALSE]
  }
  for (i in 1:n_x) {
    E_fnl[i, ] = coef_x[1:min(i, k_x), drop = FALSE] %*% 
      E_itm[i:max(1, i - k_x + 1), , drop = FALSE]
  }
  return(E_fnl)
}