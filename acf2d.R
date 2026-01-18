acf2d <- function(X, k1 = 30, k2 = 30, type = "acf", demean = TRUE, plot = "none") {

  n1 <- dim(X)[1]
  n2 <- dim(X)[2]
  k1 <- min(k1, n1)
  k2 <- min(k2, n2)
  k1_l <- c(0, seq_len(k1))
  k2_l <- c(0, seq_len(k2))
  if (demean) {
    mux <- mean(X)
  } else {
    mux = 0
  }
  acv_mat <- matrix(0, k1 + 1, k2 + 1)
  
  for (i in 1:(k1 + 1)) {
    for (j in 1:(k2 + 1)) {
      acv_mat[i, j] = sum((X[1:(n1 - k1_l[i]), 1:(n2 - k2_l[j])] - mux) *
                            (X[(1 + k1_l[i]):n1, (1 + k2_l[j]):n2] - mux))
    }
  }
  acv_mat <- acv_mat / (n1 * n2)
  s2 <- acv_mat[1, 1]
  
  switch(type,
         acf = {
           out <- acv_mat / s2
         },
         acv = {
           out = acv_mat
         })
  
  switch(plot,
         none = {
           return(out)
         },
         heat = {
           fig <- plotly::plot_ly(
             z = out, zmin = -1, zmax = 1,
             colorscale = list(c(-1, 0, 1), c("blue", "white", "red")),
             type = "heatmapgl")
           return(fig)
         },
         surface = {
           fig = plotly::plot_ly(z = out, type = "surface", scene = "scene",
                                    cmin = -1, cmax = 1,
                                    colorscale = list(c(-1, 0, 1), c("blue", "white", "red")),
                                    showscale = TRUE)
           return(fig)
         })
}

