# =============================================================================
# Extremal Dependence Analysis
# =============================================================================
# This script investigates the effect of temporal autocorrelation (AR(1)) on
# the estimation of the tail index (shape parameter xi) of a Generalized Pareto
# Distribution (GPD). It compares four fitting strategies:
#   1. Naive MLE (ignores clustering)
#   2. Proposed run-based weighted MLE
#   3. Geometric-decay weighted MLE
#   4. Block maxima declustering (max-only)
# =============================================================================

# --- Dependencies ---
library(extRemes)  # Extreme value analysis tools
library(POT)       # MLE of GPD via Peak-Over-Threshold (fitgpd)
library(ggplot2)   # Plotting
library(patchwork) # Combining ggplot panels
library(latex2exp) # LaTeX math labels in plots


# --- Source helper scripts ---
source("checking.r")  # Input validation helpers (check.quant, check.param, etc.)
source("gpd.R")       # GPD distribution utilities (gpdfit, qgeneralized_pareto, etc.)

#' Generate AR(1) autocorrelated data with Student-t marginals via Gaussian copula
#'
#' @param n     Number of observations.
#' @param phi   Lag-1 autocorrelation in (-1, 1).
#' @param df    Degrees of freedom (> 2).
#' @param seed  Random seed or NULL.
#'
#' @return Numeric vector of length n with t_df marginals and AR(1) copula structure.
#'
#' @details
#' Generates an AR(1) Gaussian series z_t with autocorrelation rho, converts
#' to uniform via Phi(z_t), then inverts through the t_df quantile function.
#' This gives exact t_df marginals and a Gaussian copula with parameter rho.
#' Spearman lag-1 autocorrelation matches rho exactly; Pearson ACF is close
#' but not identical for small df.
#'
#' @examples
#' x <- rAR1t(n = 1000, rho = 0.6, df = 4)
#' acf(x)
#' qqplot(qt(ppoints(length(x)), df = 4), sort(x)); abline(0, 1)


rARst<- function(n, phi = 0.95, df = 4, seed = NULL) {

  stopifnot(n >= 2, abs(phi) < 1, df >= 1)
  if (!is.null(seed)) set.seed(seed)
  # simulate dependent AR process with Normal(0,1) marginals
  z = arima.sim(n = n, list(ar = c(phi)), sd = sqrt((1-phi^2)))
  # transform to student t space:  Gaussian -> Uniform -> t_df, then locate-scale
  qt(pnorm(z), df = df)
}


# AR type autocorrelated observions with GPD marginals
rARgp<-function(n, phi = 0.95, mu=0,sigma=1,k=0, seed = NULL){

  stopifnot(n >= 2, abs(phi) < 1)
  if (!is.null(seed)) set.seed(seed)
  # simulate dependent AR process with Normal(0,1) marginals
  z = arima.sim(n = n, list(ar = c(phi)), sd = sqrt((1-phi^2)))
  # transform to Generalized Pareto space:  Gaussian -> Uniform -> GPD, then locate-scale-shape
  qgeneralized_pareto(pnorm(z), mu=mu, sigma = sigma, k = k)
}

##############


N <- 1000
S <- 1000
df <-4

phi=0.95 
n_tails <- 100

mu <- 0
sigma <-1
k <-0.4



#' store n_tails largest ordered values of iid student-t or GPD
ord_st=matrix(nrow=S,ncol=n_tails)
ord_gpd=matrix(nrow=S,ncol=n_tails)
for (i in 1:S) {
  ord_st[i,]=sort(rt(N,df=df))[(N - n_tails + 1):N]
  ord_gpd[i,] <- sort(qgeneralized_pareto(runif(N), mu, sigma, k))[(N - n_tails + 1):N]
}

#' store n_tails largest ordered values of AR(phi=0.95) with student t or GPD marginals
ordar_st=matrix(nrow=S,ncol=n_tails)
ordar_gpd=matrix(nrow=S,ncol=n_tails)
for (i in 1:S) {
  ordar_st[i,]=sort( rARst(N, phi, df) )[(N - n_tails + 1):N]
  ordar_gpd[i,]<-sort( rARgp(N, phi, mu,sigma,k) )[(N - n_tails + 1):N]
}



# plot n_tails largest ordered statistics for student-t/GPD and AR(phi=0.95) autocorrelated versions
plot_largest_ord <- function(x,y,xlab,ylab){
p <- ggplot() + geom_abline(alpha=.5, size=1)+
  geom_point(mapping=aes_(x = x, y=y),color="blue", size=4,alpha=0.5)+
  labs( # title="First 100 order statistics",
        x=xlab, #TeX("$t_{\\nu=4}"),
        y=ylab #TeX("$t_{\\nu=4}$ + AR($\\varphi = 0.95$)"),
        ) +    theme_minimal(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(color = "black", size = 16),
      axis.title = element_text(color = "black", size = 16),
      plot.title = element_text(size = 16, face = "bold"),
      legend.position      =" ",
      #legend.justification = c("left", "bottom")
    )
return(p)
}

# student
p1 <- plot_largest_ord(x=colMeans(ord_st),y=colMeans(ordar_st),
                             xlab=TeX(sprintf("$t_{\\nu=%f}$",df) ),
                             ylab=TeX(sprintf("$t_{\\nu=%f}+AR(\\phi=%f)$",df,phi)) ) 

# GPD

p2 <- plot_largest_ord(x=colMeans(ord_gpd),y=colMeans(ordar_gpd),
                             xlab=TeX(sprintf("$GPD(\\mu=%f, \\sigma=%f, \\xi=%f)$", mu,sigma,k) ), ylab=TeX(sprintf("$GPD(\\mu=%f, \\sigma=%f, \\xi=%f)\\ +\\ AR(\\phi=%f)$",mu,sigma,k,phi)) ) 


p1+p2
#ggsave("figures/order_statistics_sigma_95.pdf", width=6, height=5)



##############""

N <- 10000
df <-2 # 2 (best)
phi=0.96 #96 (best)S <- 10000
n_tails <- 100
run=4



##################################

quick_exp <- function(N, df, phi, n_tails = 100, run = 10,
                      key = NULL, naive = FALSE,
                      max_only = FALSE, q=NULL,lambda=NULL,
                      gpd_legend = "GPD fitted tail") {

  if (!is.null(key)){
    set.seed(key)
   }
  # Simulate AR-t
  X <- rARst(n = N, phi = phi, df = df)

  # Threshold
  u <- sort(X, partial = length(X) - n_tails)[length(X) - n_tails]

  n <- length(X)
  nu <- sum(X > u)

     if(naive){
     res <- weights_fun(X,u,r=0)
   }else if(max_only){
      res <- weights_fun(X,u,run,q=NULL) 
     }else if(!is.null(lambda)){
     res <- weights_fun_softmax(X,u,run,lambda) }
   else{
      res <-weights_fun(X,u,run,q=q)
     }
   
    exc <- res$exceedances
    w <- res$weights
    
    params <- gpdfit(x=exc, wip = FALSE, min_grid_pts = 30, sort_x = TRUE, weights = w)
    
  xi <- params$k
  sig <- params$sigma


  # Empirical tail
  emp_tail <- function(x) {
    ecdf_x <- ecdf(X)
    1 - ecdf_x(x)
  }

  # GPD tail
  gpd_tail <- function(x) {
    ifelse(
      x < u,
      1 - ecdf(X)(x),
      (nu / n) * (1 + xi * (x - u) / sig)^(-1 / xi)
    )
  }

  tail_data <- sort(X[X > u])
  empirical <- emp_tail(tail_data)
  fitted    <- gpd_tail(tail_data)
  true_tail <- 1 - pt(tail_data, df = df)

  # Data for log\u2013log plot
  df <- data.frame(
    x         = tail_data,
    empirical = empirical,
    fitted    = fitted,
    true_tail = true_tail
  )

  df_long <- rbind(
    data.frame(x = df$x, y = df$empirical, type = "Empirical tail"),
    data.frame(x = df$x, y = df$fitted,    type = gpd_legend),
    data.frame(x = df$x, y = df$true_tail, type = "True t tail")
  )

  # ================================
  # Plot 1 \u2014 log\u2013log tail plot
  # ================================
  p1 <- ggplot(df_long, aes(x = x, y = y, color = type)) +

    geom_point(data = subset(df_long, type == "Empirical tail"), size = 2) +
    geom_line(data = subset(df_long, type != "Empirical tail"), linewidth = 1) +
    geom_line(data = subset(df_long, type == "True t tail"),
              linewidth = 1, linetype = "dashed") +

    scale_x_log10() +
    scale_y_log10(breaks = scales::log_breaks(n = 7)) +

    labs(
      x = "x",
      y = "Tail probability  P(X > x)",
      title = "Empirical Tail vs GPD-Fitted Tail (log\u2013log)",
      color = ""
    ) +

    scale_color_manual(
      values = c(
        "Empirical tail" = "black",
        setNames("blue", gpd_legend),
        "True t tail" = "red"
      )
    ) +

    theme_minimal(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(color = "black", size = 16),
      axis.title = element_text(color = "black", size = 16),
      plot.title = element_text(size = 16, face = "bold"),
      legend.position      = c(0.05, 0.05),
      legend.justification = c("left", "bottom")
    )

  # ================================
  # Plot 2 \u2014 negative log tail
  # ================================
  df2 <- data.frame(
    x         = tail_data,
    empirical = -log(empirical),
    fitted    = -log(fitted),
    true_tail = -log(true_tail)
  )

  p2 <- ggplot(df2, aes(x = x)) +
    geom_point(aes(y = empirical, color = "Empirical tail"), size = 2) +
    geom_line(aes(y = fitted,    color = gpd_legend), linewidth = 1) +
    geom_line(aes(y = true_tail, color = "True t tail"),
              linewidth = 1, linetype = "dashed") +

    labs(
      x = "x",
      y = "-log P(X > x)",
      title = "Negative Log-Tail (visualizing curvature)",
      color = ""
    ) +

    scale_color_manual(
      values = c(
        "Empirical tail" = "black",
        setNames("blue", gpd_legend),
        "True t tail" = "red"
      )
    ) +

    theme_minimal(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      legend.position      = c(0.95, 0.05),
      legend.justification = c("right", "bottom"),
      axis.line  = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text  = element_text(color = "black", size = 14),
      axis.title = element_text(color = "black", size = 16),
      plot.title = element_text(size = 16, face = "bold")
    )

  return(p1 + p2)
}

## experiment

N <- 10000 # observations size 
df <-5  # student-t deegre of freedom (nu=2)
phi=0.96  # AR(1) autocorrolated phi param96(best) 
n_tails <-50 # number of observations for GPD tail fitting
run=20    # run length for clustering and/or declustering 
key <-19232  # seed #136  140 145 150 195(best) 211(aw) 221; 222 (nice). 1111
             #2232 (df=0.95, n_tails=100, r=10) 2255; 3321 (nice)
             # 3331, 3341, 3352 (df=6, n_tails=50/100, run=10 ) vg, # 5580 (df=5,phi=0.95,n_tails=100)

x11()
quick_exp(N,df,phi,n_tails,run,key, naive=TRUE,max_only=FALSE,gpd_legend="GPD fitted tail : naive")/
#quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,gpd_legend="GPD fitted tail : (proposed)weighted")/
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,q=3/4,gpd_legend="GPD fitted tail : Geom_weighted")/
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,lambda = 0.05,gpd_legend="GPD fitted tail : softmax")/  
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=TRUE,gpd_legend="GPD fitted tail : declustering")
  
#quick_exp(N,df,phi,n_tails,run,key, naive_app=FALSE,max_only_app=FALSE,weighted3_app = TRUE,gpd_legend="GPD fitted tail :weighted3")/
# 211, 2232, 3321, 3331, 5580, 1495, 9911

x11()

graphics.off()

#####



gpdfit2 <- function(x, wip = TRUE, min_grid_pts = 30, sort_x = TRUE,
                   weights = NULL) {
  if (sort_x) {
    if (!is.null(weights)) {
      ord <- sort.int(x, index.return = TRUE)
      x <- ord$x
      weights <- weights[ord$ix]
    } else {
      x <- sort.int(x)
    }
  }

  N <- length(x)

  if (!is.null(weights)) {
    weights <- weights / sum(weights) * N
  }

  prior <- 3
  M     <- min_grid_pts + floor(sqrt(N))
  jj    <- seq_len(M)
  xstar <- x[floor(N / 4 + 0.5)]

  if (xstar > x[1]) {

    theta     <- 1 / x[N] + (1 - sqrt(M / (jj - 0.5))) / prior / xstar
    log1p_mat <- log1p(-theta %o% x)

    if (!is.null(weights)) {
      k_grid <- drop(log1p_mat %*% weights) / N
    } else {
      k_grid <- matrixStats::rowMeans2(log1p_mat)
    }

    l_theta <- N * (log(-theta / k_grid) - k_grid - 1)
    w_theta <- exp(l_theta - matrixStats::logSumExp(l_theta))

    theta_hat <- sum(theta * w_theta)

    if (!is.null(weights)) {
      k_hat <- sum(weights * log1p(-theta_hat * x)) / N
    } else {
      k_hat <- mean.default(log1p(-theta_hat * x))
    }

    sigma_hat <- -k_hat / theta_hat

    # --- posterior variance of theta ---
    var_theta <- sum(w_theta * (theta - theta_hat)^2)
    
    # ...... posterior variance of k ........
    var_k <- sum(w_theta * (k_grid - k_hat)^2)

    # .......posterior variance of sigma.......
    # --- posterior variance of sigma: direct ---
    sigma_grid      <- -k_grid / theta
    var_sigma <- sum(w_theta * (sigma_grid - sigma_hat)^2)
    ## # --- posterior variance of k: delta method only ---
    ## dk_dtheta <- mean(-x / (1 - theta_hat * x))
    ## var_k     <- dk_dtheta^2 * var_theta

    # --- posterior variance of sigma: delta method ---
    #  dsigma_dtheta <- sigma_hat / theta_hat - dk_dtheta / theta_hat
    # var_sigma     <- 0 # dsigma_dtheta^2 * var_theta

    if (wip) {
      k_hat <- (k_hat * N + 0.5 * 10) / (N + 10)
    }

    if (is.na(k_hat)) {
      k_hat     <- Inf
      sigma_hat <- NaN
    }

  } else {
    message("gpdfit: xstar <= x[1], returning NA. N = ", N)
    k_hat     <- NA
    sigma_hat <- NA
    var_theta <- NA
    var_k     <- NA
    var_sigma <- NA
    theta     <- NA
    w_theta   <- NA
    k_grid    <- NA
  }

  list(
    k         = k_hat,
    sigma     = sigma_hat,
    var_k     = var_k,
    var_sigma = var_sigma,
    var_theta = var_theta,
    theta     = theta,
    w_theta   = w_theta,
    k_grid    = k_grid
  )
}


plot_k_posterior_compare <- function(fits = NULL, labels = NULL, bw = NULL, vline = NULL,
                                     x = NULL, u = NULL, run = NULL,
                                     lambda_seq = NULL, q_seq = NULL,
                                     mode = c("softmax", "geom"),
                                     out_file = "k_posterior_softmax.gif", fps = 8) {

  mode <- match.arg(mode)
  seq_vals <- if (mode == "softmax") lambda_seq else q_seq

  # ===========================================================================
  # Animation mode
  # ===========================================================================
  if (!is.null(seq_vals)) {
    stopifnot(
      "x, u, run must be supplied for animation mode" =
        !is.null(x) && !is.null(u) && !is.null(run)
    )

    # --- 1. Static background densities ---
    static_cols  <- c("gray50", "darkorange", "seagreen", "purple")
    n_static     <- if (!is.null(fits)) length(fits) else 0
    static_dens  <- vector("list", n_static)
    static_valid <- logical(n_static)

    for (j in seq_len(n_static)) {
      fit_j <- fits[[j]]
      ok <- !is.null(fit_j$k_grid) && !anyNA(fit_j$k_grid) &&
            !anyNA(fit_j$w_theta)  && !is.na(fit_j$var_k)
      static_valid[j] <- ok
      if (ok) {
        sd_k <- sqrt(fit_j$var_k)
        bw_j <- if (is.null(bw)) 1.06 * sd_k * length(fit_j$k_grid)^(-0.2) else bw
        static_dens[[j]] <- density(fit_j$k_grid,
                                   weights = fit_j$w_theta / sum(fit_j$w_theta),
                                   bw = bw_j, n = 512)
      }
    }
    static_dens   <- static_dens[static_valid]
    static_cols   <- static_cols[seq_len(n_static)][static_valid]
    static_labels <- if (!is.null(labels)) labels[static_valid] else
      paste0("fit", seq_len(n_static))[static_valid]

    # --- 2. Pre-compute animated densities ---
    cat("Pre-computing animated densities...\n")
    anim_dens_list <- vector("list", length(seq_vals))
    anim_fits_list <- vector("list", length(seq_vals))

    for (i in seq_along(seq_vals)) {

      if (mode == "softmax") {
        res_i <- weights_fun_softmax(x, u, r = run, lambda = seq_vals[i])
      } else {
        res_i <- weights_fun(x, u, r = run, q = seq_vals[i])
      }

      if (length(res_i$exceedances) == 0) next
      fit_i <- gpdfit2(res_i$exceedances, wip = TRUE, weights = res_i$weights)

      if (is.null(fit_i$k_grid) || anyNA(fit_i$k_grid) ||
          anyNA(fit_i$w_theta)  || is.na(fit_i$var_k)) next

      sd_k <- sqrt(fit_i$var_k)
      bw_i <- if (is.null(bw)) 1.06 * sd_k * length(fit_i$k_grid)^(-0.2) else bw

      anim_dens_list[[i]] <- density(
        fit_i$k_grid,
        weights = fit_i$w_theta / sum(fit_i$w_theta),
        bw = bw_i, n = 512
      )
      anim_fits_list[[i]] <- fit_i
    }

    all_dens <- c(Filter(Negate(is.null), anim_dens_list), static_dens)
    if (length(all_dens) == 0) stop("No valid densities to plot.")

    xlim_global <- range(sapply(all_dens, function(d) range(d$x)))
    ylim_global <- c(0, max(sapply(all_dens, function(d) max(d$y))) * 1.35)

    # --- 3. Render frames ---
    tmp_dir <- tempfile("k_anim_")
    dir.create(tmp_dir)
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

    delay_cs     <- round(100 / fps)
    n            <- length(seq_vals)
    valid_frames <- character(0)

    cat(sprintf("Rendering %d frames...\n", n))

    for (i in seq_len(n)) {
      d_anim <- anim_dens_list[[i]]
      fit_i  <- anim_fits_list[[i]]
      if (is.null(d_anim)) next

      param_val  <- seq_vals[i]
      param_name <- if (mode == "softmax") "\u03bb" else "q"

      png_file <- file.path(tmp_dir, sprintf("frame_%04d.png", i))
      png(png_file, width = 700, height = 500, res = 96)

      plot(NA,
           xlim = xlim_global, ylim = ylim_global,
           xlab = expression(k), ylab = "Density",
           main = "Profile posterior of k \u2014 weight comparison")

      abline(v = 0, col = "gray70", lty = 3)
      if (!is.null(vline))
        abline(v = vline, col = "red", lty = 2, lwd = 1.5)

      # Static fits
      for (j in seq_along(static_dens)) {
        d_j <- static_dens[[j]]
        polygon(c(d_j$x, rev(d_j$x)), c(d_j$y, rep(0, length(d_j$y))),
                col = adjustcolor(static_cols[j], alpha.f = 0.08), border = NA)
        lines(d_j$x, d_j$y,
              col = adjustcolor(static_cols[j], alpha.f = 0.7),
              lwd = 1.5, lty = 2)
      }

      # Animated fit
      polygon(c(d_anim$x, rev(d_anim$x)), c(d_anim$y, rep(0, length(d_anim$y))),
              col = adjustcolor("steelblue", alpha.f = 0.15), border = NA)
      lines(d_anim$x, d_anim$y, col = "steelblue", lwd = 2.5)

      # Annotation
      text(x = xlim_global[1],
           y = ylim_global[2],
           labels = sprintf("%s = %.4f;  k\u0302 = %.3f  sd_k = %.3f   sd_sig = %.3f",
                            param_name, param_val, fit_i$k, sqrt(fit_i$var_k),sqrt(fit_i$var_sigma)),
           adj = c(0, 1), col = "steelblue", cex = 0.78)

      # Legend
      leg_labels <- c(static_labels,
                      sprintf("%s %s = %.4f",
                              if (mode == "softmax") "softmax" else "geom.",
                              param_name, param_val),
                      if (!is.null(vline)) sprintf("true k = %.2f", vline))

      leg_cols <- c(static_cols, "steelblue",
                    if (!is.null(vline)) "red")

      leg_lty <- c(rep(2, length(static_dens)), 1,
                   if (!is.null(vline)) 2)

      leg_lwd <- c(rep(1.5, length(static_dens)), 2.5,
                   if (!is.null(vline)) 1.5)

      legend("topright",
             legend = leg_labels,
             col = leg_cols,
             lty = leg_lty,
             lwd = leg_lwd,
             bty = "n", cex = 0.82)

      dev.off()
      valid_frames <- c(valid_frames, png_file)
    }

    if (length(valid_frames) == 0) stop("No valid frames were produced.")

    cat("Assembling GIF:", out_file, "\n")
    cmd <- sprintf("convert -delay %d -loop 0 %s/frame_*.png %s",
                   delay_cs, tmp_dir, shQuote(out_file))
    system(cmd)

    return(invisible(out_file))
  }

  # ===========================================================================
  # Static mode (UNCHANGED)
  # ===========================================================================
  n_fits <- length(fits)
  if (is.null(labels)) labels <- paste0("fit", seq_len(n_fits))

  valid <- sapply(fits, function(fit) {
    !is.null(fit$k_grid) &&
      !anyNA(fit$k_grid) &&
      !anyNA(fit$w_theta) &&
      !is.na(fit$var_k)
  })

  if (!any(valid)) stop("No valid fits to plot.")
  if (!all(valid)) {
    warning("Dropping invalid fits: ", paste(labels[!valid], collapse = ", "))
    fits   <- fits[valid]
    labels <- labels[valid]
    n_fits <- length(fits)
  }

  cols <- c("steelblue", "darkorange", "seagreen", "purple")[seq_len(n_fits)]

  dens_list <- vector("list", n_fits)
  for (i in seq_len(n_fits)) {
    fit  <- fits[[i]]
    sd_k <- sqrt(fit$var_k)
    bw_i <- if (is.null(bw)) 1.06 * sd_k * length(fit$k_grid)^(-0.2) else bw
    dens_list[[i]] <- density(fit$k_grid, weights = fit$w_theta, bw = bw_i, n = 512)
  }

  xlim <- range(sapply(dens_list, function(d) range(d$x)))
  ylim <- c(0, max(sapply(dens_list, function(d) max(d$y))) * 1.35)

  plot(NA, xlim = xlim, ylim = ylim,
       xlab = expression(k), ylab = "Density",
       main = "Profile posterior of k \u2014 weight comparison")
  abline(v = 0, col = "gray70", lty = 3)

  if (!is.null(vline)) {
    abline(v = vline, col = "red", lty = 2, lwd = 1.5)
  }

  for (i in seq_len(n_fits)) {
    d <- dens_list[[i]]
    polygon(c(d$x, rev(d$x)),
            c(d$y, rep(0, length(d$y))),
            col = adjustcolor(cols[i], alpha.f = 0.12), border = NA)
    lines(d$x, d$y, col = cols[i], lwd = 2)
  }

  y_top  <- ylim[2]
  y_step <- diff(ylim) * 0.07

  for (i in seq_len(n_fits)) {
    fit  <- fits[[i]]
    label_txt <- sprintf("%s:  k\u0302 = %.3f   sd_k = %.3f sd_sig = %.3f",
                         labels[i], fit$k, sqrt(fit$var_k),sqrt(fit$var_sigma))
    text(x = xlim[1],
         y = y_top - (i - 1) * y_step,
         labels = label_txt,
         col = cols[i],
         adj = c(0, 1),
         cex = 0.78)
  }

  legend("topright",
         legend = c(labels, if (!is.null(vline)) paste0("true k = ", vline)),
         col    = c(cols,   if (!is.null(vline)) "red"),
         lty    = c(rep(1, n_fits), if (!is.null(vline)) 2),
         lwd    = c(rep(2, n_fits), if (!is.null(vline)) 1.5),
         bty    = "n", cex = 0.85)

  invisible(dens_list)
}


N <- 10000 # observations size 
df <-6 # student-t deegre of freedom (nu=2)
phi=0.95 # AR(1) autocorrolated phi param96(best) 
n_tails <-100 # number of observations for GPD tail fitting
run=10    # run length for clustering and/or declustering 
key <-111+94 #146 # seed #123653 #136  140 145 150 195(best) 211(aw) 221; 222 (nice). 1111
sigma <-0.2
k <-0.7
mu <- 0

   x <- rARst(n = N, phi = phi, df = df)
  ## # Threshold
   u <- sort(x, partial = length(x) - n_tails)[length(x) - n_tails]


    ## #x <- qgeneralized_pareto(runif(N), mu=mu, sigma = sigma, k = k)
    ##  x <- rARgp(N, phi = phi, mu=mu,sigma=sigma,k=k, seed = key)
    ##   # threshold is the n_tails-th largest values
    ## u <-sort(x, partial = length(x) -  n_tails)[length(x) -  n_tails]


  n <- length(x)
  nu <- sum(x > u)

  
     res_naive<- weights_fun(x,u,r=0)      # naive
     res_max<- weights_fun(x,u,run,q=NULL) #max_only=TRUE) # max only
     res_softmax<- weights_fun_softmax(x,u,run,lambda=0.1) 
     res_q<-weights_fun(x,u,run,q=0.5)
     


wip=TRUE
  
fits <- list(
  gpdfit2(res_naive$exceedances,   wip = wip, weights = res_naive$weights),
  gpdfit2(res_max$exceedances,     wip = wip, weights = res_max$weights),
  gpdfit2(res_softmax$exceedances, wip = wip, weights = res_softmax$weights),
  gpdfit2(res_q$exceedances,       wip = wip, weights = res_q$weights)
)

labels <- c("naive", "max only", "softmax","geom decay")

x11()
plot_k_posterior_compare(fits, labels = labels,vline=1/df)


x11()
quick_exp(N,df,phi,n_tails,run,key, naive=TRUE,max_only=FALSE,gpd_legend="GPD fitted tail : naive")/
#quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,gpd_legend="GPD fitted tail : (proposed)weighted")/
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,q=0.0.80,gpd_legend="GPD fitted tail : Geom_weighted")/
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=FALSE,lambda = 0.05,gpd_legend="GPD fitted tail : softmax")/  
quick_exp(N,df,phi,n_tails,run,key, naive=FALSE,max_only=TRUE,gpd_legend="GPD fitted tail : declustering")
  

# --- Animation: k posterior across lambda range for softmax ---

# Static background fits (computed once, drawn on every frame)
static_fits <- list(
  gpdfit2(res_naive$exceedances, wip = TRUE, weights = res_naive$weights),
  gpdfit2(res_max$exceedances,   wip = TRUE, weights = res_max$weights)
 # gpdfit2(res_q$exceedances,     wip = TRUE, weights = res_q$weights)
)
static_labels <- c("naive", "max only") #, "geom. decay (q=3/4)")


plot_k_posterior_compare(
  fits = static_fits,
  labels = static_labels,
  x = x, u = u, run = run,
  q_seq = seq(0,1,length.out = 150), #seq(0.1, 0.99, by = 0.01),
  lambda_seq = NULL,
  mode = "geom",
  vline      = 1/df,                    # red dashed line at true k
  out_file   = "k_posterior_geom_test.gif"
  #fps        = 8
)


plot_k_posterior_compare(
  fits = static_fits,
  labels = static_labels,
  x = x, u = u, run = run,
  #q_seq = seq(0,1,length.out = 100), 
  lambda_seq = seq(0,0.5, by = 0.001),
  mode = "softmax",
  vline      = k,                     # red dashed line at true k
  out_file   = "k_posterior_softmax7.gif"
  #fps        = 8
)


#####


graphics.off()
##################### student t + AR(1)

sim_gpd_khat <- function(key,N,phi,df,run=10,n_tails=50,S=500,naive=FALSE,max_only=FALSE){
  
  set.seed(key) #123


 xi_hat <- replicate(S, {  
      # x <- rt(N,df=df)
      x <- rARst(n =N, phi= phi, df = df)
      # threshold is the n_tails-th largest values
      u <- sort(x, partial = length(x) -  n_tails)[length(x) -  n_tails]
   if(naive){
     res <- weights_fun(x,u,r=0)
   }else if(max_only){
      res <- weights_fun(x,u,run,max_only)
     }
   else{
      res <- weights_fun(x,u,run)
     }
   
    exc <- res$exceedances
    w <- res$weights
    
    gpdfit(x=exc, wip = FALSE, min_grid_pts = 30, sort_x = TRUE, weights = w)$k
   
      ## exc <- x[x > u] - u
      ## gpdfit(x=exc, wip = FALSE, min_grid_pts = 30, sort_x = TRUE, weights = NULL)$k
      
    })
  
  return(xi_hat)
}



########
N <- 10000
df<-4
phi=0.95
S <- 500
n_tails <-50 # n_samples for tail fitting
run=20

key <- 3822

## shape  
k_hats1<- sim_gpd_khat(key,N,phi,df,run,n_tails,S,naive=TRUE,max_only=FALSE)
k_hats2<- sim_gpd_khat(key,N,phi,df,run,n_tails,S,naive=FALSE,max_only=FALSE)
k_hats3<- sim_gpd_khat(key,N,phi,df,run,n_tails,S,naive=FALSE,max_only=TRUE)

x11()

plot_hist(k_hats1,1/df,breaks=20,"Naive fitting")+
plot_hist(k_hats2,1/df,breaks=20,"(proposed) Run-based Weighted approach")+
plot_hist(k_hats3,1/df,breaks=20,"Block maxima declustering")
  


graphics.off()


################## GPD + AR autocorrelation

sim_gpd_khat2 <- function(key,N,phi=0.95, mu=0, sigma = 1, k = 0
                         ,run=10, n_tails=50, S=500,
                          naive=FALSE, max_only=FALSE,q=NULL,
                          lambda=NULL){
  
  set.seed(key) #123


 params <- replicate(S, {  
 
     #x <- qgeneralized_pareto(runif(n_tails), mu=mu, sigma = sigma, k = k)
     x <- rARgp(N, phi = phi, mu=mu,sigma=sigma,k=k, seed = NULL)
      # threshold is the n_tails-th largest values
      u <-sort(x, partial = length(x) -  n_tails)[length(x) -  n_tails]
      if(naive){
      res <- weights_fun(x,u,r=0)
   }else if(max_only){
      res <- weights_fun(x,u,run,max_only)
   }else if(!is.null(lambda)){
     res <- weights_fun_softmax(x,u,run,lambda) }
   else{
      res <-weights_fun(x,u,run,q=q) # q=3/4 more balanced
     }
   
    exc <- res$exceedances
    w <- res$weights
    
    params <- gpdfit(x=exc, wip = FALSE, min_grid_pts = 30, sort_x = TRUE, weights = w)

   c(k=params$k,sigma=params$sigma,threshold=u)
   
    })
  
  return( as.data.frame(t(params)) )
}


######


N <-10000
phi=0.97 # AR(1)  param
S <- 1000      # number of simulations

run=20
mu <- 0
sigma <-2
k <-0.7

n_tails <-100 # n_samples for tail fitting
key <-9617

# Naive
params<- sim_gpd_khat2(key,N,phi, mu, sigma,k ,run, n_tails, S, naive=TRUE, max_only=FALSE)
k_hats1<- params$k
sigma_hats1 <- params$sigma
u1<- params$threshold

# New: weighted
params<- sim_gpd_khat2(key,N,phi, mu, sigma,k ,run, n_tails, S, naive=FALSE, max_only=FALSE,q=3/4)
k_hats2<-params$k
sigma_hats2<- params$sigma
u2<- params$threshold

# Bock maxima + threshod : declustering
params<- sim_gpd_khat2(key,N,phi, mu, sigma,k ,run, n_tails, S, naive=FALSE, max_only=TRUE)
k_hats3<-params$k
sigma_hats3<- params$sigma
u3 <- params$threshold

params<- sim_gpd_khat2(key,N,phi, mu, sigma,k ,run, n_tails, S, lambda = 0)
k_hats4<-params$k
sigma_hats4<- params$sigma
u4 <- params$threshold

x11()

plot_hist(k_hats1,k,breaks=20,"Naive fitting")+
plot_hist(k_hats2,k,breaks=20,"geometric decay Weighted approach")+
plot_hist(k_hats4,k,breaks=20,"softmax weighted approach")+  
plot_hist(k_hats3,k,breaks=20,"Block maxima declustering")



x11()

plot_hist(sigma_hats1-k_hats1*u1,sigma,breaks=20,"Naive fitting") +
plot_hist(sigma_hats2-k_hats2*u2,sigma,breaks=20,"geometric decay Weighted approach")+
plot_hist(sigma_hats4-k_hats4*u4,sigma,breaks=20,"softmax weighted approach") +  
plot_hist(sigma_hats3-k_hats3*u3,sigma,breaks=20,"Block maxima declustering")

#plot_hist(sigma_hats1,sigma,breaks=20)+plot_hist(sigma_hats2,sigma,breaks=20)+plot_hist(sigma_hats3,sigma,breaks=20)
graphics.off()


####### Histogram plot of MLE of xi_hat  over simulations

plot_hist <- function(xi_hat,nu,breaks=20,title=NULL){
  
p <- ggplot(data.frame(xi_hat = xi_hat), aes(x = xi_hat)) +
  geom_histogram(bins =breaks, fill = "skyblue", color = "black") +
  geom_vline(xintercept = nu, color = "red", linewidth = 1.2) +
  labs(
    title = title,
    x = TeX("$\\hat{\\xi}\\ $") ,
    y = "Frequency"
  ) +
 # xlim(c(-1,2))+
 # ylim(c(0,300))+
 # scale_x_continuous(expand = c(0, 0.2)) +
  scale_y_continuous(expand = c(0, 0)) +
  annotate(
  "text",
  x     = c(Inf, Inf, Inf),
  y     = Inf,
  label = c(paste0("True \u03be = ", round(nu, 2)),
            paste0("Mean = ",   round(mean(xi_hat), 2)),
            paste0("SD = ",     round(sd(xi_hat), 2))),
  hjust = 1.1,
  vjust = c(1.5, 3, 4.5),
  size  = 8,
  color = c("red",  "black",  "black")
)+
  theme_minimal() +

  theme( #axis.text.x = element_text(angle = 45, hjust = 1),

        ## axis.text.x  = element_blank(),
        ## axis.title.x = element_blank(),
        ## axis.ticks.x = element_blank(),

        ## axis.text.y  = element_blank(),
       # axis.title.y = element_blank(),
        ## axis.ticks.y = element_blank(),
        
    panel.grid = element_blank(),
   # legend.position ="right", # c(0.98, 0.98),   # top-right inside panel
    #legend.justification = c(1, 1),
    # legend.position = "right",panel.grid = element_blank(),
    axis.line = element_line(color = "black"), # show black axis lines
    axis.ticks = element_line(color = "black"),# show ticks
    axis.text = element_text(color = "black",size=16), # keep axis labels visible
    axis.title = element_text(color = "black",size=16),
    plot.title = element_text(size = 16, face = "bold"),
   # legend.text = element_text(size = 11),
   # legend.title = element_text(size=14),

    ## # Grid (no fill)
    ## panel.background = element_blank(),
    ## panel.grid.major = element_line(color = "grey90"),
    ## panel.grid.minor = element_line(color = "grey90")

    )
  
return(p)
}

################################### EM



crps_gpd_closed <- function(y, sigma, xi) {
  # y = exceedances (already y = x - u)
  
  if (abs(xi) < 1e-6) {
    # Exponential case
    Fy <- 1 - exp(-y / sigma)
    
    return(y - sigma * (2 * Fy - 0.5))
  }
  
  # General case
  z <- 1 + xi * y / sigma
  Fy <- 1 - z^(-1/xi)
  
  term1 <- (y + sigma / xi) * (2 * Fy - 1)
  
  term2 <- (2 * sigma) / (xi * (xi - 1)) *
    (1 / (xi - 2) + (1 - Fy) * (1 + xi * y / sigma))
  
  term1 - term2
}

crps_gpd_posterior <- function(y, fit) {
  # --- draw (k, sigma) pairs from the discrete posterior ---
  k_grid     <- fit$k_grid
  sigma_grid <- -k_grid / fit$theta   # sigma_j = -k_j / theta_j
  w_theta    <- fit$w_theta           # posterior weights, sum to 1

  # --- compute closed-form CRPS at each posterior grid point ---
  # vectorize over grid: each (sigma_j, k_j) pair gives a CRPS value per observation
  # y can be a vector of exceedances

  crps_grid <- mapply(
    function(sigma_j, k_j) crps_gpd_closed(y, sigma_j, k_j),
    sigma_grid, k_grid
  )
  # crps_grid is length(y) x M if y is a vector, or M if y is scalar
  # mapply returns M columns for vector y — need to transpose
  if (is.vector(y) && length(y) > 1) {
    crps_grid <- matrix(crps_grid, nrow = length(y), ncol = length(w_theta))
  }

  # --- posterior expected CRPS: weighted average over grid ---
  # for each observation, E_post[CRPS(y_i)] = sum_j w_j * CRPS(y_i, sigma_j, k_j)
  if (is.matrix(crps_grid)) {
    crps_post <- drop(crps_grid %*% w_theta)   # length(y) vector
  } else {
    crps_post <- sum(crps_grid * w_theta)       # scalar
  }

  crps_post
}


# ============================================================
# Grid Search: posterior-integrated CRPS vs lambda
# Instead of plug-in (sigma_hat, xi_hat), integrate CRPS over
# the full discrete profile posterior from gpdfit2.
# ============================================================

lambda_grid_post <-seq(0, 1, length.out = 200)
crps_post_scores <- numeric(length(lambda_grid_post))

for (i in seq_along(lambda_grid_post)) {
    lambda <- lambda_grid_post[i]
     res1   <- weights_fun(x, u, run, q = lambda)
    #res1   <- weights_fun_softmax(x, u, run,lambda = lambda)
    exc    <- res1$exceedances
    wts    <- res1$weights

    fit <- gpdfit2(x = exc, wip = FALSE, min_grid_pts = 30,
                   sort_x = TRUE, weights = wts)

    crps_post_scores[i] <- mean(crps_gpd_posterior(exc, fit) ) #+sqrt(fit$var_sigma)
}

best_post_idx    <- which.min(crps_post_scores)
best_post_lambda <- lambda_grid_post[best_post_idx]

# Refit on full data with best posterior lambda
best_post_res <- weights_fun(x, u, run, q = best_post_lambda)
best_post_fit <- gpdfit2(x = best_post_res$exceedances, wip = FALSE,
                         min_grid_pts = 30, sort_x = TRUE,
                         weights = best_post_res$weights)
best_post_theta <- c(sigma = best_post_fit$sigma, xi = best_post_fit$k)

cat("Best lambda (posterior CRPS):", best_post_lambda, "\n")
cat("  Post-CRPS =", crps_post_scores[best_post_idx], "\n")
cat("  sigma     =", best_post_theta["sigma"], "\n")
cat("  xi        =", best_post_theta["xi"], "\n")


# --- Elbow detection on posterior CRPS curve ---
# Maximum perpendicular distance from the line connecting
# the first and last points of the (lambda, crps) curve.
## elbow_idx <- function(x, y) {
##     x_n <- (x - min(x)) / diff(range(x))
##     y_n <- (y - min(y)) / diff(range(y))
##     n   <- length(x_n)
##     dx  <- x_n[n] - x_n[1]
##     dy  <- y_n[n] - y_n[1]
##     dist <- abs(dy * x_n - dx * y_n + x_n[n] * y_n[1] - y_n[n] * x_n[1]) /
##             sqrt(dx^2 + dy^2)
##     which.max(dist)
## }

## elbow_idx<- function(x, y) {
##   # normalize first for scale invariance
##   x_n <- (x - min(x)) / diff(range(x))
##   y_n <- (y - min(y)) / diff(range(y))

##   # discrete second derivative
##   d2 <- diff(diff(y_n) / diff(x_n)) / diff(x_n[-1])

##   # elbow = maximum curvature (most concave point)
##   # +2 offset: diff twice shortens by 2, re-align to original index
##   which.max(abs(d2)) + 2
## }

elbow_idx <- function(x, y, spar = 0.7) { 
  # normalize
  x_n <- (x - min(x)) / diff(range(x))
  y_n <- (y - min(y)) / diff(range(y))

  # smooth curve
  fit <- smooth.spline(x_n, y_n, spar = spar)

  # first and second derivatives
  y1 <- predict(fit, x_n, deriv = 1)$y
  y2 <- predict(fit, x_n, deriv = 2)$y

  # curvature formula
  curvature <- abs(y2) / (1 + y1^2)^(3/2)

  which.max(curvature)
}

## elbow_idx <- function(x, y) {
##   # normalize
##   x_n <- (x - min(x)) / diff(range(x))
##   y_n <- (y - min(y)) / diff(range(y))

##   # line from first to last point
##   p1 <- c(x_n[1], y_n[1])
##   p2 <- c(x_n[length(x_n)], y_n[length(y_n)])

##   # distance from each point to line
##   dist <- sapply(seq_along(x_n), function(i) {
##     p <- c(x_n[i], y_n[i])
##     abs((p2[2] - p1[2]) * p[1] - (p2[1] - p1[1]) * p[2] +
##         p2[1]*p1[2] - p2[2]*p1[1]) /
##       sqrt((p2[2] - p1[2])^2 + (p2[1] - p1[1])^2)
##   })

##   which.max(dist)
## }


elbow_post_idx    <- elbow_idx(lambda_grid_post, crps_post_scores)
elbow_post_lambda <- lambda_grid_post[elbow_post_idx]

# Refit at elbow lambda
elbow_post_res <- weights_fun(x, u, run, q = elbow_post_lambda)
elbow_post_fit <- gpdfit2(x = elbow_post_res$exceedances, wip = FALSE,
                          min_grid_pts = 30, sort_x = TRUE,
                          weights = elbow_post_res$weights)
elbow_post_theta <- c(sigma = elbow_post_fit$sigma, xi = elbow_post_fit$k)

cat("Elbow lambda (posterior CRPS):", elbow_post_lambda, "\n")
cat("  Post-CRPS =", crps_post_scores[elbow_post_idx], "\n")
cat("  sigma     =", elbow_post_theta["sigma"], "\n")
cat("  xi        =", elbow_post_theta["xi"], "\n")

# --- Plot: posterior CRPS vs lambda (min + elbow) ---
x11()
plot(lambda_grid_post, crps_post_scores, type = "l", lwd = 2,
     xlab = expression(lambda), ylab = "Posterior-integrated CRPS",
     main = "Posterior CRPS vs Lambda")
# Optimal (min CRPS)
abline(v = best_post_lambda, col = "red", lty = 2)
points(best_post_lambda, crps_post_scores[best_post_idx],
       col = "red", pch = 19, cex = 1.5)
# Elbow
abline(v = elbow_post_lambda, col = "steelblue", lty = 2)
points(elbow_post_lambda, crps_post_scores[elbow_post_idx],
       col = "steelblue", pch = 17, cex = 1.5)
# Elbow construction line
segments(lambda_grid_post[1], crps_post_scores[1],
         lambda_grid_post[length(lambda_grid_post)],
         crps_post_scores[length(crps_post_scores)],
         col = "gray50", lty = 3)
legend("topright",
       legend = c(paste0("Min λ = ", round(best_post_lambda, 3)),
                  paste0("Elbow λ = ", round(elbow_post_lambda, 3))),
       col = c("red", "steelblue"), lty = 2, pch = c(19, 17), bty = "n")






###
N <-10000
phi=0.97 # AR(1)  param
S <- 1000      # number of simulations


run=10
mu <- 0
sigma <-2
k <-0.45

n_tails <-50 # n_samples for tail fitting
key <-555+ 892

 x <- rARgp(N, phi = phi, mu=mu,sigma=sigma,k=k, seed = key)
  # threshold is the n_tails-th largest values
u <-sort(x, partial = length(x) -  n_tails)[length(x) -  n_tails]



  n <- length(x)
  nu <- sum(x > u)

  
     res_naive<- weights_fun(x,u,r=0)      # naive
     res_max<- weights_fun(x,u,run,q=NULL) #max_only=TRUE) # max only
     #res_softmax<- weights_fun_softmax(x,u,run,lambda=0.1) 
     res_q<-weights_fun(x,u,run,q=best_post_lambda)
     res_softmax<-weights_fun(x,u,run,q=elbow_post_lambda)
    # res_q<-weights_fun(x,u,run,q=best_post_lambda)

wip=TRUE
  
fits <- list(
  gpdfit2(res_naive$exceedances,   wip = wip, weights = res_naive$weights),
  gpdfit2(res_max$exceedances,     wip = wip, weights = res_max$weights),
  gpdfit2(res_softmax$exceedances, wip = wip, weights = res_softmax$weights),
  gpdfit2(res_q$exceedances,       wip = wip, weights = res_q$weights)
)

labels <- c("naive", "max only", "softmax","geom decay")

x11()
plot_k_posterior_compare(fits, labels = labels,vline=k)


graphics.off()
################# more weights to cluster maximum

# half of the mass to the max 
runs_weights<- function(x, u, r) {
  exceed <- x > u
  idx_exceed <- which(exceed)
  
  if (length(idx_exceed) == 0) {
    return(list(exceedances = numeric(0),
                weights = numeric(0),
                cluster_id = integer(0)))
  }
  
  # --- Cluster detection (same as before) ---
  gaps <- diff(idx_exceed)
  new_cluster <- c(TRUE, gaps >= (r + 1))
  cluster_id <- cumsum(new_cluster)
  
  # --- Basic quantities ---
  exceedances <- x[idx_exceed]
  K <- max(cluster_id)
  
  # --- Initialize weights ---
  weights <- numeric(length(exceedances))
  
  # --- Process clusters ---
  for (k in seq_len(K)) {
    inds <- which(cluster_id == k)
    m_j <- length(inds)
    
    if (m_j == 1) {
      weights[inds] <- 1 / K
    } else {
      # find max within cluster
      max_idx_local <- inds[which.max(exceedances[inds])]
      
      # assign half mass to max
      weights[max_idx_local] <- 1 / (2 * K) # 1/K (maximum only)
      #2 / (3 * K) # (third of the mass to the max) #  ( half of the mass to the max)
      
      # distribute remaining half
      others <- setdiff(inds, max_idx_local)
      weights[others] <- 1 / (2 * K * (m_j - 1)) #half of the mass #0 (maximum only) # 1/ (3 * K * (m_j - 1))    
    }
  }
  
  return(list(
    exceedances = exceedances-u,
    weights = weights, 
    cluster_id = cluster_id
  ))
}


runs_weights_max_only<- function(x, u, r) {
  exceed <- x > u
  idx_exceed <- which(exceed)
  
  if (length(idx_exceed) == 0) {
    return(list(exceedances = numeric(0),
                weights = numeric(0),
                cluster_id = integer(0)))
  }
  
  # --- Cluster detection (same as before) ---
  gaps <- diff(idx_exceed)
  new_cluster <- c(TRUE, gaps >= (r + 1))
  cluster_id <- cumsum(new_cluster)
  
  # --- Basic quantities ---
  exceedances <- x[idx_exceed]
  K <- max(cluster_id)
  
  # --- Initialize weights ---
  weights <- numeric(length(exceedances))
  
  # --- Process clusters ---
  for (k in seq_len(K)) {
    inds <- which(cluster_id == k)
    m_j <- length(inds)
    
    if (m_j == 1) {
      weights[inds] <- 1 / K
    } else {
      # find max within cluster
      max_idx_local <- inds[which.max(exceedances[inds])]
      
      # assign all the  mass to max
      weights[max_idx_local] <- 1/K #(maximum only)
      
      # others get 0 probability
      others <- setdiff(inds, max_idx_local)
      weights[others] <- 0  #(maximum only)     
    }
  }
  
  return(list(
    exceedances = exceedances-u,
    weights = weights, #*sum(exceed),
    cluster_id = cluster_id
  ))
}



weights_fun2<-function(x, u, r=0, max_only=FALSE){
  exceed <- x > u
  n_u<- sum(exceed)
  idx_exceed <- which(exceed)
  
  if (length(idx_exceed) == 0) {
    return(list(exceedances = numeric(0),
                weights = numeric(0),
                cluster_id = integer(0)))
  }
  
  # --- Cluster detection (same as before) ---
  gaps <- diff(idx_exceed)
  new_cluster <- c(TRUE, gaps >= (r + 1))
  cluster_id <- cumsum(new_cluster)
  
  # --- Basic quantities ---
  exceedances <- x[idx_exceed]
  K <- max(cluster_id)
  
  # --- Initialize weights ---
  weights <- numeric(length(exceedances))

  breaks <- c(0, 50, 100, 150, Inf)
  alphas <- c(1/2, 2/3, 3/4, 1)    # weights for maximas
  alpha  <- if (max_only) 1 else alphas[findInterval(n_u, breaks, left.open = TRUE)]

  # --- Process clusters ---
  for (k in seq_len(K)) {
    inds <- which(cluster_id == k)
    m_j <- length(inds)
    
    if (m_j == 1) {
      weights[inds] <- 1 / K
    } else{
      # find max within cluster
      max_idx_local <- inds[which.max(exceedances[inds])] 
      # assign most of the mass to the max exceedance in each cluster
      weights[max_idx_local] <- alpha/K 
      # distribute remaining  
      others <- setdiff(inds, max_idx_local)
      weights[others] <- (1-alpha)/ ( K * (m_j - 1) )    
      }
  }
  return(list(
    exceedances = exceedances-u,
    weights = weights,  #*sum(exceed),
    cluster_id = cluster_id
  ))
}



weights_fun_softmax <- function(x, u, r = 0, lambda = 1) {

  exceed <- x > u
  idx_exceed <- which(exceed)

  if (length(idx_exceed) == 0) {
    return(list(exceedances = numeric(0),
                weights = numeric(0),
                cluster_id = integer(0)))
  }

  # --- Cluster detection ---
  gaps <- diff(idx_exceed)
  new_cluster <- c(TRUE, gaps >= (r + 1))
  cluster_id <- cumsum(new_cluster)

  exceedances <- x[idx_exceed] - u
  K <- max(cluster_id)
  N <- length(exceedances)

  weights <- numeric(N)

  # --- Loop over clusters ---
  for (k in seq_len(K)) {

    inds <- which(cluster_id == k)
    yj <- exceedances[inds]

    # --- Numerically stable softmax (log-sum-exp trick) ---
    s     <- lambda * yj
    s_max <- max(s)            # subtract max to prevent exp() overflow
    z     <- exp(s - s_max)   # equivalent to exp(lambda * yj) up to a common factor
    pi_j  <- z / sum(z)       # common factor cancels; result is identical to naive softmax

    weights[inds] <- pi_j / K
  }

  return(list(
    exceedances = exceedances,
    weights = weights,
    cluster_id = cluster_id
  ))
}


weights_fun<- function(x, u, r = 0, max_only = FALSE, q = NULL){
  
  exceed <- x > u
  n_u <- sum(exceed)
  idx_exceed <- which(exceed)
  
  if (length(idx_exceed) == 0) {
    return(list(exceedances = numeric(0),
                weights = numeric(0),
                cluster_id = integer(0)))
  }
  
  # --- Cluster detection ---
  gaps <- diff(idx_exceed)
  new_cluster <- c(TRUE, gaps >= (r + 1))
  cluster_id <- cumsum(new_cluster)
  
  # --- Basic quantities ---
  exceedances <- x[idx_exceed]
  K <- max(cluster_id)
  
  # --- Initialize weights ---
  weights <- numeric(length(exceedances))
  
  ## # --- Alpha selection ---
  ## breaks <- c(0, 50, 100, 150, Inf)
  ## alphas <- c(1/2, 2/3, 3/4, 1)
  ## alpha <- if (max_only) 1 else alphas[findInterval(n_u, breaks, left.open = TRUE)]
  
  # decay 
  if(is.null(q)) q<-0  # all the weight to max
  
  # --- Process clusters ---
  for (k in seq_len(K)) {
    
    inds <- which(cluster_id == k)
    m_j <- length(inds)
    
    if (m_j == 1) {
      weights[inds] <- 1 / K
      
    } else {

      # order within cluster (descending)
      ord <- order(exceedances[inds], decreasing = TRUE)
      inds_ord <- inds[ord]

      m_j <- length(inds_ord)

      # geometric weights
      powers <- q^(0:(m_j - 1))

      # normalization
      denom <- if (abs(1 - q) < 1e-6) m_j else (1 - q^m_j) / (1 - q)

      weights[inds_ord] <- (1 / K) * powers / denom
      
      ## # --- Order by descending exceedance ---
      ## ord <- inds[order(exceedances[inds], decreasing = TRUE)]
      
      ## # --- Max weight ---
      ## weights[ord[1]] <- alpha / K
      
      ## # --- Remaining mass ---
      ## rem_mass <- (1 - alpha) / K
      
      ## # --- Stable geometric normalization ---
      ## denom <- ifelse(abs(1 - q) < 1e-6, m_j - 1, (1 - q^(m_j - 1)) / (1 - q))
      
      ## # --- Geometric weights for ranks 2,...,m_j ---
      ## ranks <- 0:(m_j - 2)
      ## geom_w <- q^ranks / denom
      
      ## weights[ord[-1]] <- rem_mass * geom_w
    }
  }
  
  return(list(
    exceedances = exceedances - u,
    weights = weights,
    cluster_id = cluster_id
  ))
}

#######################




x <- c(2, 5, 7, 1, 0, 6,6, 8, 2, 1, 9, 3, 0, 4, 10)

res <- weights_fun2(x, u = 5, r = 2)

data.frame(
  exceedances = res$exceedances,
  weights = res$weights,
  cluster = res$cluster_id
)

sum(res$weights)   # should be 1

###################################### fitting GPD on exeedances ################

fgpd <- function(x, u = 0, phiu = NULL, pvector = NULL, std.err = TRUE,
  method = "BFGS", control = list(maxit = 10000), finitelik = TRUE,run_length=1,...) {

  call <- match.call()
    
  np = 2 # maximum number of parameters

  # Check properties of inputs
  check.quant(x, allowna = TRUE, allowinf = TRUE)
  check.param(u)
  check.prob(phiu, allownull = TRUE) # don't use check.phiu as TRUE only valid for mixture models
  check.nparam(pvector, nparam = np, allownull = TRUE)
  check.logic(std.err)
  check.optim(method)
  check.control(control)
  check.logic(finitelik)

  if (any(is.infinite(x))) warning("infinite cases have been removed")
  
  x = x[!is.infinite(x)] # ignore infinite cases only (all mixture models also ignore missing)
  
  if (any(is.na(x)))
    warning("missing values are treated as below threshold when estimating tail fraction")

  check.quant(x, allowna = TRUE)
  n = length(x)

  if ((method == "L-BFGS-B") | (method == "BFGS")) finitelik = TRUE

  # assume NA or NaN are below threshold consistent with evd library
  # hence use which() to ignore these

  xu = x[which(x > u)]
  nu = length(xu)
  
  if (nu < 1)
    stop("no elements of x are above threshold")
    
  # set default values if pvector is NULL
  if (is.null(pvector)) {
    yu = xu - u
    pvector[1] = sqrt(6 * var(yu)) / pi
    pvector[2] = 0.1
  }
  
  if (is.null(phiu)) {
    phiu = nu / n
    se.phiu = sqrt(phiu * (1 - phiu) / n)
  } else {
    if (phiu == 0) stop("tail probability must be in (0, 1]")
    se.phiu = NA
  }

  
  #define weights

 # weights<-runs_weights_exceedances(x, u, run_length)$weights
   weights <-runs_weights(x, u, run_length)$weights
  
  # check initial parameter vector and try different shape
  nllh = nlgpd(pvector, xu, u, phiu,weights)
  if (is.infinite(nllh)) {
    pvector[2] = 0.1
    nllh = nlgpd(pvector, xu, u, phiu,weights)
  }

  if (is.infinite(nllh)) stop("initial parameter values are invalid")

 #w <- runs_weights_max_bias(x, u, run_length)$weights
                                                        
  fit = optim(par = as.vector(pvector), fn = nlgpd, x = xu, u = u, phiu = phiu,w=weights,
    finitelik = finitelik, control = control, method = method, hessian = TRUE, ...)
  
  conv = TRUE
  if ((fit$convergence != 0) | any(fit$par == pvector) | (abs(fit$value) >= 1e6)) {
    conv = FALSE
    warning("check convergence")
  }
  
  if (conv & std.err) {
    qrhess = qr(fit$hessian)
    if (qrhess$rank != ncol(qrhess$qr)) {
      warning("observed information matrix is singular")
      se = NULL
      invhess = NULL
    } else {
      invhess = solve(qrhess)
      vars = diag(invhess)
      if (any(vars <= 0)) {
        warning("observed information matrix is singular")
        invhess = NULL
        se = NULL
      } else {
        se = sqrt(vars)
      }  
    }
  } else {
    invhess = NULL
    se = NULL
  }

  list(call = call, x = as.vector(x), init = as.vector(pvector), optim = fit,
    conv = conv, cov = invhess, mle = fit$par, se = se, rate = phiu, nllh = fit$value,
    n = n, u = u, sigmau = fit$par[1], xi = fit$par[2], phiu = phiu, se.phiu = se.phiu)
}



fgpd2 <- function(x, u = 0, phiu = NULL, pvector = NULL, std.err = TRUE,
  method = "BFGS", control = list(maxit = 10000), finitelik = TRUE,run_length=1,...) {

  call <- match.call()
    
  np = 2 # maximum number of parameters

  # Check properties of inputs
  check.quant(x, allowna = TRUE, allowinf = TRUE)
  check.param(u)
  check.prob(phiu, allownull = TRUE) # don't use check.phiu as TRUE only valid for mixture models
  check.nparam(pvector, nparam = np, allownull = TRUE)
  check.logic(std.err)
  check.optim(method)
  check.control(control)
  check.logic(finitelik)

  if (any(is.infinite(x))) warning("infinite cases have been removed")
  
  x = x[!is.infinite(x)] # ignore infinite cases only (all mixture models also ignore missing)
  
  if (any(is.na(x)))
    warning("missing values are treated as below threshold when estimating tail fraction")

  check.quant(x, allowna = TRUE)
  n = length(x)

  if ((method == "L-BFGS-B") | (method == "BFGS")) finitelik = TRUE

  # assume NA or NaN are below threshold consistent with evd library
  # hence use which() to ignore these

  xu = x[which(x > u)]
  nu = length(xu)
  
  if (nu < 1)
    stop("no elements of x are above threshold")
    
  # set default values if pvector is NULL
  if (is.null(pvector)) {
    yu = xu - u
    pvector[1] = sqrt(6 * var(yu)) / pi
    pvector[2] = 0.1
  }
  
  if (is.null(phiu)) {
    phiu = nu / n
    se.phiu = sqrt(phiu * (1 - phiu) / n)
  } else {
    if (phiu == 0) stop("tail probability must be in (0, 1]")
    se.phiu = NA
  }

  
  #define weights

 # weights<-runs_weights_exceedances(x, u, run_length)$weights
   weights <-runs_weights2(x, u, run_length)$weights
  
  # check initial parameter vector and try different shape
  nllh = nlgpd(pvector, xu, u, phiu,weights)
  if (is.infinite(nllh)) {
    pvector[2] = 0.1
    nllh = nlgpd(pvector, xu, u, phiu,weights)
  }

  if (is.infinite(nllh)) stop("initial parameter values are invalid")

 #w <- runs_weights_max_bias(x, u, run_length)$weights
                                                        
  fit = optim(par = as.vector(pvector), fn = nlgpd, x = xu, u = u, phiu = phiu,w=weights,
    finitelik = finitelik, control = control, method = method, hessian = TRUE, ...)
  
  conv = TRUE
  if ((fit$convergence != 0) | any(fit$par == pvector) | (abs(fit$value) >= 1e6)) {
    conv = FALSE
    warning("check convergence")
  }
  
  if (conv & std.err) {
    qrhess = qr(fit$hessian)
    if (qrhess$rank != ncol(qrhess$qr)) {
      warning("observed information matrix is singular")
      se = NULL
      invhess = NULL
    } else {
      invhess = solve(qrhess)
      vars = diag(invhess)
      if (any(vars <= 0)) {
        warning("observed information matrix is singular")
        invhess = NULL
        se = NULL
      } else {
        se = sqrt(vars)
      }  
    }
  } else {
    invhess = NULL
    se = NULL
  }

  list(call = call, x = as.vector(x), init = as.vector(pvector), optim = fit,
    conv = conv, cov = invhess, mle = fit$par, se = se, rate = phiu, nllh = fit$value,
    n = n, u = u, sigmau = fit$par[1], xi = fit$par[2], phiu = phiu, se.phiu = se.phiu)
}



# (weighted) log-likelihood function for GPD

lgpd <- function(x, u = 0, sigmau = 1, xi = 0, phiu = 1, w = NULL, log = TRUE) {
  check.quant(x, allowna = TRUE, allowinf = TRUE)
  check.param(u)
  check.param(sigmau)
  check.param(xi)
  check.prob(phiu)
  check.logic(log)
  check.inputn(c(length(u), length(sigmau), length(xi), length(phiu)), allowscalar = TRUE)

  if (any(!is.finite(x))) {
    warning("non-finite cases have been removed")
    x[!is.finite(x)] = NA
  }

  xu = x[which(x > u)]
  nu = length(xu)

  # default to uniform weights if none supplied
  if (is.null(w)) w <- rep(1, nu)
  stopifnot(length(w) == nu, all(w >= 0))

  yu  = (xu - u) / sigmau
  syu = 1 + xi * yu

  if ((min(syu) <= 0) | (sigmau <= 0) | (phiu <= 0) | (phiu > 1)) {
    l = -Inf
  } else {
    if (abs(xi) < 1e-6) {
      l = -sum(w) * log(sigmau) - sum(w * yu) + sum(w) * log(phiu)
    } else {
      l = -sum(w) * log(sigmau) - (1/xi + 1) * sum(w * log(syu)) + sum(w) * log(phiu)
    }
  }

  if (!log) l = exp(l)
  l
}


#lgpd(x,1, sigmau = 2, xi = 0.25, phiu = 1, w = NULL, log = TRUE)


nlgpd <- function(pvector, x, u = 0, phiu = 1,w=NULL, finitelik = FALSE) {

  np = 2 # maximum number of parameters

  # Check properties of inputs
  check.nparam(pvector, nparam = np) # must be provided
  check.param(u)
  check.quant(x, allowna = TRUE, allowinf = TRUE)
  check.prob(phiu) # don't use check.phiu as TRUE only valid for mixture models
  check.logic(finitelik)
  
  sigmau = pvector[1]
  xi = pvector[2]

  nllh = -lgpd(x, u, sigmau, xi, phiu, w) 
  
  if (finitelik & is.infinite(nllh)) {
    nllh = sign(nllh) * 1e6
  }
  
  nllh
}


#nlgpd(c(2,0.25), x, u = 1, phiu = 1, finitelik = FALSE,w=NULL)









#########################









# x <- rgpd(1000, 1, 2, 0.25)

## fitgpd(x, u, "mle")$param

## pwmu <- fitgpd(x, 1, "pwmu")$param
## pwmb <- fitgpd(x, 1, "pwmb")$param
## pickands <- fitgpd(x, 1, "pickands")$param    ##Check if Pickands estimates
##                                               ##are valid or not !!!
## med <- fitgpd(x, 1, "med",                    ##Sometimes the fitting algo is not
## start = list(scale = 2, shape = 0.25))$param  ##accurate. So specify
##                                               ##good starting values is
##                                               ##a good idea.  
## mdpd <- fitgpd(x, 1, "mdpd")$param
## lme <- fitgpd(x, 1, "lme")$param
## mple <- fitgpd(x, 1, "mple")$param
## ad2r <- fitgpd(x, 1, "mgf", stat = "AD2R")$param

## print(rbind(mle, pwmu, pwmb, pickands, med, mdpd, lme,
##  mple, ad2r))

## ##Use PWM hybrid estimators
## fitgpd(x, 1, "pwmu", hybrid = FALSE)

## ##Now fix one of the GPD parameters
## ##Only the MLE, MPLE and MGF estimators are allowed !
## fitgpd(x, 1, "mle", scale = 2)
## fitgpd(x, 1, "mple", shape = 0.25) 
