#' @title Multi-modal fSuSiE
#' @description Implementation of the Multi-modal fSuSiE method.
#'
#' @details Implementation of the multfSuSiE method.
#'
#' @param Y A list of data frames. Univariate traits are stored in Y$Y_u, with one column per univariate trait (can be set to NULL if no univariate traits are considered). Functional traits are stored in the sublist Y$Y_f, where each element of Y$Y_f is an n by T data frame (T being the number of observation points) (can be NULL if no functional trait is considered).
#'
#' @param X A matrix of size n by p containing the covariates. Columns that
#' are constant in any analyzed modality are excluded during fitting. Returned
#' variant-indexed fields and credible-set indices are restored to the original
#' p-column coordinate system.
#'
#' @param pos A list of sampling positions for Y$Y_f entries.
#' If not provided, the algorithm will assume the columns are evenly spaced.
#'  If only one entry (e.g., entry 2 out of 3) has non-evenly spaced data,
#'   you can define pos as follows: pos = list(pos1=NULL, pos2=pos_uneven, pos3=NULL),
#'    where pos_uneven is a vector containing the sampling positions (assumed to be increasing).
#'
#' @param L The number of effects to fit (default is 2).
#'
#' @param post_processing Character, use "TI" for translation-invariant wavelet estimates,
#'  "HMM" for hidden Markov model (useful for estimating non-zero regions),
#'  or "none" for simple wavelet estimate (not recommended).
#'
#' @param prior Specifies the prior used in functional trait analysis.
#'  The two available choices are "mixture_normal_per_scale" and "mixture_normal" (default).
#'   Using "mixture_normal" is up to 40\% faster but may lead to slight power loss.
#'
#' @param L_start Number of effects initialized at the start of the algorithm.
#'
#' @param control_mixsqp A list of parameters for the mixsqp function (see mixsqp package).
#'
#' @param verbose If TRUE, the algorithm's progress and a summary of the optimization
#' settings are printed to the console.
#'
#' @param thresh_lowcount Numeric, used to check if wavelet coefficients have
#' problematic distribution (very low dispersion even after standardization).
#' If the median of the absolute value of the distribution of a wavelet coefficient
#'  is below this threshold, the algorithm discards this wavelet coefficient
#'   (setting its estimated effect to 0 and its estimated sd to 1).
#'   Set to 0 by default. Useful when analyzing sparse data from sequence-based
#'    assays or small samples.
#'
#' @param greedy Logical, if TRUE allows greedy search for extra effects
#'  (up to L specified by the user). Set to TRUE by default.
#'
#' @param backfit Logical, if TRUE allows discarding effects via backfitting.
#'  Set to TRUE by default. It is advised to keep this as TRUE.
#'
#' @param tol A small, non-negative number specifying the convergence tolerance
#' for the IBSS fitting procedure. The fitting procedure will halt when
#'  the difference in the penalized variational lower bound, or ELBO
#'   (the objective function to be maximized), is less than tol.
#'
#' @param maxit Maximum number of IBSS iterations to perform.
#'
#' @param cov_lev Numeric between 0 and 1, corresponding to the expected
#' level of coverage of the credible sets. Default is 0.95.
#'
#' @param cal_obj Logical, if TRUE computes the ELBO including the null-weight
#' penalty for convergence monitoring.
#'
#' @param min_purity Minimum purity for estimated credible sets.
#'
#' @param filter_cs Logical, if TRUE filters the credible sets
#' (removing low purity credible sets and those with estimated prior equal to 0).
#'
#' @param nullweight Finite numeric value at least 1, using the same convention
#' as \code{ashr::ash}. Adds \code{(nullweight - 1) * log(pi0)} for each fitted
#' mixture, where \code{pi0} is its null-component weight. The default is 10;
#' 1 gives no penalty. For each effect, the penalty is applied once per
#' univariate trait, once per functional trait with \code{mixture_normal},
#' or once per wavelet scale with \code{mixture_normal_per_scale}.
#' Its coefficient does not scale with the number of SNPs or wavelet coefficients.
#'
#' @param min_purity minimum purity for estimated credible sets
#'
#' @param filter_cs logical, if TRUE filters the credible set (removing low-purity)
#' cs and cs with estimated prior equal to 0). Set as TRUE by default.
#'
#' @param gridmult numeric used to control the number of components used in the mixture prior (see ashr package
#'  for more details). From the ash function:  multiplier by which the default grid values for mixed differ from one another.
#'   (Smaller values produce finer grids.). Increasing this value may reduce computational time.
#'
#' @param max_scale numeric, define the maximum of wavelet coefficients used in the analysis (2^max_scale).
#'        Set 10 true by default.
#'
#' @param max_step_EM max_step_EM
#'
#' @param max_SNP_EM Maximum number of SNPs used for learning the prior (default
#' 100). Assignment probabilities are renormalized over the retained SNPs so
#' that the null penalty does not depend on the retained probability mass.
#' Reducing this cutoff can still change the evidence used to fit the prior.
#'
#' @param cor_small logical set to FALSE by default. If TRUE used the Bayes factor from Valen E Johnson JRSSB 2005 instead of Wakefield approximation for Gen Epi 2009
#' The Bayes factor from Valen E Johnson JRSSB 2005 tends to have better coverage in small sample sizes. We advise using this parameter if n<50
#'
#' @param filter.number see documentation of wd from wavethresh package
#'
#' @param family see documentation of wd from wavethresh package
#'
#' @param init_pi0_w Starting value of weight on null
#' component in mixsqp (between 0 and 1).
#'
#' @param e Threshold value to avoid computing posterior probabilities
#'  that have low alpha values. Set to 0 to compute the entire posterior.
#'  Default value is 0.001.
#' @param lbf_min numeric  discard low purity cs in the IBSS fitting procedure if the largest log Bayes factors is lower than this value
#' @param posthoc logical , default TRUE if set to TRUE compute post hoc probabilities of causal configurations as in Yuan Nat Gen 2024
#' @param posthoc_prior_active prior probability that an individual modality is
#' active in a post-hoc configuration. May be a scalar or one value per modality.
#' @param posthoc_variant_prior optional prior probabilities over covariates for
#' the post-hoc configuration calculation. Defaults to a uniform prior.
#' @param standardize_Y Logical or a named list with components \code{Y_f} and
#' \code{Y_u}. A scalar applies to every outcome. In the list form, provide one
#' logical value per functional modality in \code{Y_f} and one per univariate
#' trait in \code{Y_u}; omitted components default to \code{TRUE}. Functional
#' modalities are controlled at both the position and wavelet-coefficient
#' standardization steps.
#' @param residual_variance Optional residual variances to hold fixed. Use a
#' positive scalar for every outcome, or a named list with components
#' \code{Y_f} and \code{Y_u}. Each component may contain one value per modality;
#' use \code{NA} for entries that should continue to be estimated. A fixed entry
#' requires \code{standardize_Y = FALSE} for the same modality and cannot be
#' combined with \code{quantile_trans = TRUE}.
#' @param residual_noise Residual noise model for functional outcomes. The
#' default, \code{"per_coefficient"}, independently estimates one variance per
#' wavelet coefficient in each modality. \code{"constant"} estimates one
#' variance per functional modality. Univariate traits retain one variance each.
#' Estimates use posterior expected squared residuals, including coefficient
#' and variable-assignment uncertainty, and are floored at
#' \code{sqrt(.Machine$double.eps)}. Both modes use a diagonal noise model;
#' interpolation-induced correlations are not estimated. Supplying
#' \code{residual_variance} without this argument selects \code{"constant"}
#' for compatibility. With explicit \code{"per_coefficient"}, a fixed modality
#' variance applies to every coefficient in that modality. Resumed fits inherit
#' their original noise model; changing it requires a new fit.
#' @param  max_step number of iteration in a given pass of the multfsusie function, see vignette on large fitting procedure for details
#' @param multfsusie.obj a multfsusie object that was previously fitted on the same data the one currently being analysed, see vignette on large fitting procedure for details
#' @return A \code{"multfsusie"} object. Effect-indexed fields have length
#' \code{L}; variant-indexed fields such as \code{alpha}, \code{pip},
#' \code{lBF}, fitted coefficient matrices, and per-trait log Bayes factors
#' use the original columns of \code{X}. \code{variable_index} records the
#' columns used for fitting and \code{removed_variable_index} records excluded
#' constant columns.
#' The \code{residual_noise} field records the noise model. In
#' \code{"per_coefficient"} mode, \code{sigma2$sd_f} is a list containing one
#' variance vector per functional modality, in the order returned by the
#' wavelet transform (detail coefficients followed by the scaling coefficient).
#' In \code{"constant"} mode it is a numeric vector of modality variances.
#' Despite their names, \code{sd_f} and \code{sd_u} store variances, not standard
#' deviations. Convergence in coefficient mode checks both SNP probabilities
#' and relative variance changes, including when \code{L = 1}.
#' @export
#' @examples
#' library(mvf.susie.alpha)
#' set.seed(1)
#'
#' N <- 100 # Sample size
#' P <- 100 # Number of SNPs
#' L <- 2 # Number of effects
#' list_lev_res <- list(5, 6)
#' # Two functional phenotypes, one of length 2^5 and one of length 2^6
#' n_univ <- 3 # 3 univariate phenotypes
#' eff <- list()
#' for (l in 1:L) { # Simulate the multi-trait effect
#'   eff[[l]] <- simu_effect_multfsusie(list_lev_res=list_lev_res,
#'                                      n_univ=n_univ, output_level=2)
#' }
#'
#' Y_f1 <- matrix(rnorm((2^list_lev_res[[1]]) * N, sd=1), nrow=N)
#' Y_f2 <- matrix(rnorm((2^list_lev_res[[2]]) * N, sd=1), nrow=N)
#' Y_u <- matrix(rnorm(n_univ * N, sd=1), nrow=N)
#' # Genotype matrix
#' G <- matrix(sample(c(0, 1, 2), size=N*P, replace=TRUE), nrow=N, ncol=P)
#'
#' true_pos <- sample(1:ncol(G), L) # Actually causal columns/SNPs
#'
#' for (i in 1:N) {
#'   for (l in 1:L) {
#'     Y_f1[i,] <- Y_f1[i,] + eff[[l]]$func_effect[[1]]$sim_func * G[i, true_pos[[l]]]
#'     Y_f2[i,] <- Y_f2[i,] + eff[[l]]$func_effect[[2]]$sim_func * G[i, true_pos[[l]]]
#'     Y_u[i,]  <- Y_u[i,]  + eff[[l]]$univ_effect * G[i, true_pos[[l]]]
#'   }
#' }
#'
#' Y_f <- list(Y_f1, Y_f2)
#' Y <- list(Y_f=Y_f, Y_u=Y_u) # Preparing data
#'
#' pos <- list(pos1=1:ncol(Y$Y_f[[1]]), pos2=1:ncol(Y$Y_f[[2]]))
#' # If your signal is sampled between 1 and 64
#'
#' m1 <- multfsusie(Y=Y, X=G, pos=pos, L=3)
#' print(m1$cs) # Credible sets
#' print(true_pos)
#'
#' par(mfrow=c(2,1))
#' plot(m1$fitted_func[[1]][[1]], type="l", col="green",
#' main="Estimated function for the first marker", ylab="y")
#' lines(eff[[2]]$func_effect[[1]]$sim_func)
#' lines(m1$cred_band[[1]][[1]][1,], lty=2, col="darkgreen")
#' lines(m1$cred_band[[1]][[1]][2,], lty=2, col="darkgreen")
#'
#' plot(m1$fitted_func[[1]][[2]], type="l", col="green",
#' main="Estimated function for the second marker", ylab="y")
#' lines(eff[[2]]$func_effect[[2]]$sim_func)
#' lines(m1$cred_band[[1]][[2]][1,], lty=2, col="darkgreen")
#' lines(m1$cred_band[[1]][[2]][2,], lty=2, col="darkgreen")
#'
#' # A bit slower but useful for properly estimating the support of the effect
#' m1 <- multfsusie(Y=Y, X=G, pos=pos, L=3, post_processing = "HMM")
#'
#' plot(m1$fitted_func[[1]][[1]], type="l", col="green",
#'  main="Estimated function for the first marker", ylab="y")
#' lines(eff[[2]]$func_effect[[1]]$sim_func)
#' abline(h=0)
#' lines(m1$lfsr[[1]]$est_lfsr_functional[[1]], lty=2, col="darkgreen")
#' plot(m1$fitted_func[[1]][[2]], type="l", col="green",
#' main="Estimated function for the first marker", ylab="y")
#' lines(eff[[2]]$func_effect[[2]]$sim_func)
#' abline(h=0)
#' lines(m1$lfsr[[1]]$est_lfsr_functional[[2]], lty=2, col="darkgreen")
multfsusie <- function(Y, X, L = 2,
                       pos = NULL,
                       prior = "mixture_normal",
                       post_processing=c("smash","TI","HMM","none"),
                       verbose = TRUE,
                       maxit = 100,
                       tol = 1e-6,
                       cov_lev = 0.95,
                       min_purity = 0.5,
                       L_start = 3,
                       filter_cs = TRUE,
                       init_pi0_w = 1,
                       nullweight = 10,
                       control_mixsqp = list(
                         eps = 1e-6,
                         numiter.em = 40,
                         verbose = FALSE
                       ),
                       quantile_trans=FALSE,
                       thresh_lowcount,
                       cal_obj = FALSE,
                       greedy = TRUE,
                       backfit = TRUE,
                       max_SNP_EM = 100,
                       gridmult = sqrt(2),
                       max_scale = 10,
                       max_step_EM = 1,
                       cor_small = FALSE,
                       filter.number = 10,
                       family = "DaubLeAsymm",
                       e = 0.001,
                       tol_null_prior=0.001,
                       lbf_min=0.1,
                       posthoc=TRUE,

                       max_step =100,
                       multfsusie.obj=NULL,
                       posthoc_prior_active=0.5,
                       posthoc_variant_prior=NULL,
                       standardize_Y=FALSE,
                       residual_variance=NULL,
                       residual_noise=c("per_coefficient", "constant"))


{
  standardize_Y_missing <- missing(standardize_Y)
  residual_variance_missing <- missing(residual_variance)
  residual_noise_missing <- missing(residual_noise)
  pt <- proc.time()

  if (!is.numeric(nullweight) || length(nullweight) != 1L ||
      !is.finite(nullweight) || nullweight < 1) {
    stop("`nullweight` must be a finite number at least 1 (1 gives no penalty)")
  }
  prior           <- match.arg(prior, c("mixture_normal", "mixture_normal_per_scale"))
  post_processing <- match.arg( post_processing)
  X <- as.matrix(X)
  names_colX <- colnames(X)
  original_P <- ncol(X)
  if (original_P < 1L) {
    stop("X must contain at least one covariate column")
  }
  if (length(L) != 1L || !is.finite(L) || L < 1L || L != as.integer(L)) {
    stop("L must be a positive integer")
  }
  if (length(L_start) != 1L || !is.finite(L_start) ||
      L_start < 1L || L_start != as.integer(L_start)) {
    stop("L_start must be a positive integer")
  }

  if (!is.null(multfsusie.obj)) {
    if (standardize_Y_missing && !is.null(multfsusie.obj$standardize_Y)) {
      standardize_Y <- multfsusie.obj$standardize_Y
    }
    if (residual_variance_missing &&
        !is.null(multfsusie.obj$residual_variance_requested)) {
      residual_variance <- multfsusie.obj$residual_variance_requested
    }
  }
  if (!is.null(multfsusie.obj)) {
    stored_noise <- multfsusie.obj$residual_noise
    if (is.null(stored_noise)) stored_noise <- "constant"
    if (residual_noise_missing) residual_noise <- stored_noise
    if (!identical(match.arg(residual_noise), stored_noise)) {
      stop("residual_noise does not match the supplied multfsusie object")
    }
  } else if (residual_noise_missing && !is.null(residual_variance)) {
    # Preserve existing calls that supply fixed modality variances.
    residual_noise <- "constant"
  }
  residual_noise <- match.arg(residual_noise)
  standardize_Y <- .normalize_standardize_Y(standardize_Y, Y)
  residual_variance <- .normalize_residual_variance(residual_variance, Y)
  .validate_multfsusie_response_controls(
    standardize_Y,
    residual_variance,
    quantile_trans = quantile_trans
  )

  if (!is.null(multfsusie.obj)) {
    default_standardization <- list(
      Y_f = rep(TRUE, length(standardize_Y$Y_f)),
      Y_u = rep(TRUE, length(standardize_Y$Y_u))
    )
    default_residual_variance <- list(
      sd_f = rep(NA_real_, length(residual_variance$sd_f)),
      sd_u = rep(NA_real_, length(residual_variance$sd_u))
    )
    if (is.null(multfsusie.obj$standardize_Y)) {
      if (!identical(standardize_Y, default_standardization) ||
          !identical(residual_variance, default_residual_variance)) {
        stop("The supplied legacy multfsusie object can only be resumed with the default response controls")
      }
    } else {
      stored_standardization <- .normalize_standardize_Y(
        multfsusie.obj$standardize_Y,
        Y
      )
      stored_residual_variance <- .normalize_residual_variance(
        multfsusie.obj$residual_variance_requested,
        Y
      )
      if (!identical(standardize_Y, stored_standardization) ||
          !isTRUE(all.equal(residual_variance,
                           stored_residual_variance,
                           check.attributes = FALSE))) {
        stop("Response controls do not match the supplied multfsusie object")
      }
    }
  }
  original_mean_X <- colMeans(X, na.rm = TRUE)

  if(verbose){
    print("Starting initialization")
  }



  if(L>ncol(X)){
    L <-ncol(X)
  }

  if(L_start>ncol(X)){
    L_start <-ncol(X)
  }


  if(L_start >L)
  {
    L_start <- L
  }
  ind_analysis <- which_notNA_pos(Y)
#remove column of X constant in some sub cases
  tidx <- check_cst_X_sub_case(X,ind_analysis)
  kept_index <- setdiff(seq_len(original_P), tidx)
  if (length(kept_index) == 0L) {
    stop("All columns of X are constant in at least one analyzed modality")
  }
  if (length(tidx) > 0L) {
    warning(paste("Some of the columns of X are constants, we removed",
                  length(tidx), "columns"))
    X <- X[, kept_index, drop = FALSE]
  }
  L <- min(L, ncol(X))
  L_start <- min(L_start, L)
  if (!is.null(posthoc_variant_prior) &&
      length(posthoc_variant_prior) == original_P) {
    posthoc_variant_prior <- posthoc_variant_prior[kept_index]
  }
  if (!is.null(multfsusie.obj)) {
    if (identical(multfsusie.obj$column_index_space, "original")) {
      stop("A finalized original-column multfsusie object cannot be resumed")
    }
    if (!is.null(multfsusie.obj$P) && multfsusie.obj$P != ncol(X)) {
      stop("The supplied multfsusie object is not aligned with the fitted X columns")
    }
  }
#Formatting the data ----

    if(verbose){
      print("Data transform")
    }

    h <- 1
    list_wdfs <- list()
    list_indx_lst  <-  list()
    csd_Y_f_pos <- NULL
    Y0=Y
    # Define these for univariate-only analyses as well. Functional
    # post-processing is skipped when Y$Y_f is NULL.
    interpolated_Y <- Y
    outing_grid <- NULL
    if( !is.null(Y$Y_f)){
      outing_grid <- list()
      csd_Y_f_pos <- vector("list", length(Y$Y_f))
      pos <- .normalize_function_positions(Y$Y_f, pos)


      for ( k in seq_along(Y$Y_f))
      {




        map_data <-  fsusieR::remap_data(Y=Y$Y_f[[k]],
                                             pos=pos[[k]],
                                             verbose=verbose,
                                             max_scale=  max_scale)



        outing_grid[[k]] <- map_data$outing_grid


        #allow arbitrary length output when using smash
        if( ( post_processing=="smash"|post_processing=="HMM") & length(unique(diff(pos[[k]])))==1){
          Y0$Y_f[[k]] <-  Y$Y_f[[k]]
          interpolated_Y$Y_f[[k]]<-  Y$Y_f[[k]]
          outing_grid[[k]] <- pos[[k]]
        }else{
          Y0$Y_f[[k]] <-  map_data$Y
          interpolated_Y$Y_f[[k]] <-  map_data$Y
        }



### scaling here  -----
        scaled_map_Y       <- fsusieR::colScale(
          map_data$Y,
          scale = standardize_Y$Y_f[k]
        )
        csd_Y_f_pos[[k]]   <- .outcome_scale(scaled_map_Y)
        temp               <- DWT2( scaled_map_Y,
                                    filter.number = filter.number,
                                    family        = family)
        list_wdfs[[h]]     <- cbind( temp$D,temp$C)
        list_indx_lst[[h]] <- fsusieR::gen_wavelet_indx( log2(ncol(  list_wdfs[[h]]) ))
        h <- h+1
        rm(map_data)
      }
      Y_f <- list_wdfs
      v1  <- nrow( Y_f [[1]])
    }else{
      Y_f <- NULL
      v1  <- nrow( Y$Y_u)
      outing_grid <- NULL
    }


    Y_data   <- list(Y_u =Y$Y_u,
                     Y_f =Y_f)

    type_mark <- is.functional ( Y=Y_data  )



  #### centering and scaling covariate ----
  X0=X
  X <- fsusieR::colScale(X)


  # centering input
  Y_data <- multi_array_colScale(Y_data, scale = standardize_Y)
  univariate_scale <- if (is.null(Y_data$Y_u)) {
    NULL
  } else {
    .outcome_scale(Y_data$Y_u)
  }
  csd_Y_f_wavelet <- if (is.null(Y_data$Y_f)) {
    NULL
  } else {
    lapply(Y_data$Y_f, .outcome_scale)
  }
  #
  if(verbose){
    print("Data transform done")
  }
  ### Cleaning ------

  #### discarding  null/low variance    ------
  if( missing(thresh_lowcount)){
    threshs <- create_null_thresh(type_mark = type_mark)
  }else{
    threshs <- thresh_lowcount
  }
  low_trait <- check_low_count  (Y_data,
                                 thresh_lowcount = threshs,
                                 ind_analysis    = ind_analysis,
                                 type_mark       = type_mark
                                 )



      if(quantile_trans)# important to do it after testing for lowcount
      {
        Y_data <- mfsusie_Quantile_transform(Y_data )
        # A rank-normalized outcome has no linear transformation back to the
        # original outcome scale. Report its effects on the transformed scale.
        if (!is.null(Y_data$Y_u)) {
          univariate_scale <- rep(1, ncol(Y_data$Y_u))
        }
        if (!is.null(Y_data$Y_f)) {
          csd_Y_f_wavelet <- lapply(Y_data$Y_f,
                                    function(x) rep(1, ncol(x)))
          csd_Y_f_pos <- lapply(csd_Y_f_pos,
                                function(x) rep(1, length(x)))
        }


      }
  v1 <- rep( 1, nrow(X))
  if(verbose){
    print("Initializing prior")
  }
  ### Work here ------

  if( cor_small){
    df <- list()

    if( !is.null(ind_analysis$idx_u)){
      df$Y_u <- lengths(ind_analysis$idx_u)-1
    }else{
      df$Y_u <- NULL
    }
    if( !is.null(ind_analysis$idx_f)){
      df$Y_f <- lengths(ind_analysis$idx_f)-1
    }else{
      df$Y_f <- NULL
    }

  }else{
    df= NULL
  }

  initial_sigma2 <- .apply_fixed_residual_variance(
    init_var_multf(Y_data, residual_noise),
    residual_variance
  )
  prior_sigma2 <- list(
    sd_f = if (is.null(Y_data$Y_f)) NULL else rep(1, length(Y_data$Y_f)),
    sd_u = if (is.null(Y_data$Y_u)) NULL else rep(1, ncol(Y_data$Y_u))
  )
  if (residual_noise == "per_coefficient") prior_sigma2 <- initial_sigma2
  if (!is.null(prior_sigma2$sd_f)) {
    prior_sigma2$sd_f[!standardize_Y$Y_f] <-
      initial_sigma2$sd_f[!standardize_Y$Y_f]
  }
  if (!is.null(prior_sigma2$sd_u)) {
    prior_sigma2$sd_u[!standardize_Y$Y_u] <-
      initial_sigma2$sd_u[!standardize_Y$Y_u]
  }


  if ( is.null (multfsusie.obj)) {
    temp  <- init_prior_multfsusie(Y              = Y_data ,
                                   X              = X,
                                   v1             = v1,
                                   prior          = prior,
                                   list_indx_lst  = list_indx_lst,
                                   low_trait      = low_trait,
                                   control_mixsqp = control_mixsqp,
                                   nullweight     = nullweight,
                                   ind_analysis   = ind_analysis,
                                   max_SNP_EM     = max_SNP_EM,
                                   gridmult       = gridmult,
                                   max_step_EM    = max_step_EM,
                                   tol_null_prior = tol_null_prior,
                                   sigma2         = prior_sigma2
    )

    G_prior          <- temp$G_prior
    effect_estimate  <- temp$res
    init             <- FALSE


    multfsusie.obj <- init_multfsusie_obj( L_max         = L,
                                           G_prior       = G_prior,
                                           Y             = Y_data,
                                           X             = X,
                                           type_mark     = type_mark,
                                           L_start       = L_start,
                                           greedy        = greedy,
                                           backfit       = backfit,
                                           ind_analysis  = ind_analysis,
                                           tol_null_prior= tol_null_prior,
                                           lbf_min       = lbf_min )
    multfsusie.obj$residual_noise <- residual_noise
    multfsusie.obj <- update_residual_variance(
      multfsusie.obj,
      sigma2 = initial_sigma2
    )
    multfsusie.obj$standardize_Y <- standardize_Y
    multfsusie.obj$residual_variance_requested <- residual_variance
    multfsusie.obj$residual_variance_fixed <- list(
      sd_f = !is.na(residual_variance$sd_f),
      sd_u = !is.na(residual_variance$sd_u)
    )
    multfsusie.obj$csd_Y_f_pos <- csd_Y_f_pos
    multfsusie.obj$csd_Y_f_wavelet <- csd_Y_f_wavelet
    multfsusie.obj$csd_Y_u <- univariate_scale
    check <- 3*tol
    iter <- 1
  }else{
    multfsusie.obj$residual_noise <- residual_noise
    iter    <- multfsusie.obj$iter
    if (residual_noise == "per_coefficient") iter <- iter + 1L
    check   <- multfsusie.obj$check
    G_prior <- multfsusie.obj$G_prior
    init    <- FALSE
    if (is.null(multfsusie.obj$standardize_Y)) {
      multfsusie.obj$standardize_Y <- standardize_Y
      multfsusie.obj$residual_variance_requested <- residual_variance
      multfsusie.obj$residual_variance_fixed <- list(
        sd_f = !is.na(residual_variance$sd_f),
        sd_u = !is.na(residual_variance$sd_u)
      )
    }
    if (is.null(multfsusie.obj$csd_Y_f_pos)) {
      multfsusie.obj$csd_Y_f_pos <- csd_Y_f_pos
    }
    if (is.null(multfsusie.obj$csd_Y_f_wavelet)) {
      multfsusie.obj$csd_Y_f_wavelet <- csd_Y_f_wavelet
    }
    if (is.null(multfsusie.obj$csd_Y_u)) {
      multfsusie.obj$csd_Y_u <- univariate_scale
    }
  }



  update_Y    <-  Y_data
  if(verbose){
    print("Initialization done")
  }
  if (L == 1 && residual_noise == "constant")
  {


    effect_estimate <- cal_Bhat_Shat_multfsusie(
      Y            = update_Y,
      X            = X,
      sigma2       = multfsusie.obj$sigma2,
      low_trait    = low_trait,
      ind_analysis = ind_analysis
    )

    tpi               <- get_pi(multfsusie.obj,1)
    G_prior           <- update_prior(G_prior, tpi= tpi) #allow EM to start close to previous solution (to double check)


    EM_out  <- EM_pi_multsusie(G_prior         = G_prior,
                               effect_estimate = effect_estimate,
                               list_indx_lst   = list_indx_lst,
                               init_pi0_w      = init_pi0_w,
                               control_mixsqp  = control_mixsqp,
                               nullweight      = nullweight,
                               low_trait       = low_trait,
                               max_SNP_EM      = max_SNP_EM,
                               max_step        = max_step_EM,
                               tol_null_prior  =  tol_null_prior,
                               df              = df
    )



    multfsusie.obj <- update_multfsusie(multfsusie.obj  = multfsusie.obj ,
                                        l               = 1,
                                        EM_pi           = EM_out,
                                        effect_estimate = effect_estimate,
                                        list_indx_lst   = list_indx_lst,
                                        low_trait       = low_trait ,
                                        e               = e)


    sigma2    <- estimate_residual_variance(multfsusie.obj,
                                            Y=Y_data,
                                            X=X,
                                            ind_analysis = ind_analysis)
    sigma2 <- .apply_fixed_residual_variance(
      sigma2,
      residual_variance
    )
    multfsusie.obj <- update_residual_variance(multfsusie.obj, sigma2 = sigma2 )

    if (cal_obj) {
      multfsusie.obj <- update_KL(multfsusie.obj,
                                  Y = Y_data,
                                  X = X,
                                  list_indx_lst = list_indx_lst,
                                  ind_analysis = ind_analysis)
      multfsusie.obj <- update_ELBO(
        multfsusie.obj,
        get_objective(multfsusie.obj = multfsusie.obj,
                      Y = Y_data,
                      X = X,
                      ind_analysis = ind_analysis,
                      nullweight = nullweight)
      )
    }

  }else{
    ##### Start While -----
    n_step=1
    while(check >tol & iter <=maxit & n_step<= max_step)
    {
      old_alpha <- multfsusie.obj$alpha
      old_sigma2 <- multfsusie.obj$sigma2
      for( l in 1:multfsusie.obj$L)
      {

        update_Y <- cal_partial_resid(multfsusie.obj = multfsusie.obj,
                                      l              = (l-1)  ,
                                      X              = X,
                                      Y              = Y_data,
                                      list_indx_lst  = list_indx_lst
        )



        if(verbose){
          print(paste("Fitting effect ", l,", iter" ,  iter ))
        }
        if(init){#recycle operation used to fit the prior

          EM_out <- fsusieR:::gen_EM_out (tpi_k= get_pi_G_prior(G_prior),
                                              lBF  = log_BF(G_prior,
                                                            effect_estimate,
                                                            list_indx_lst,
                                                            low_trait = low_trait)
          )
          class(EM_out) <- c("EM_pi_multfsusie","list")
          init <- FALSE
        }else{

          effect_estimate <- cal_Bhat_Shat_multfsusie(
            Y            = update_Y,
            X            = X,
            sigma2       = multfsusie.obj$sigma2,    # was: v1
            low_trait    = low_trait,
            ind_analysis = ind_analysis
          )
          tpi               <- get_pi(multfsusie.obj,l)
          G_prior           <- update_prior(G_prior, tpi= tpi) #allow EM to start close to previous solution (to double check)


          EM_out  <- EM_pi_multsusie(G_prior         = G_prior,
                                     effect_estimate = effect_estimate,
                                     list_indx_lst   = list_indx_lst,
                                     init_pi0_w      = init_pi0_w,
                                     control_mixsqp  = control_mixsqp,
                                     nullweight      = nullweight,
                                     low_trait       = low_trait,
                                     max_SNP_EM      = max_SNP_EM,
                                     max_step        = if (residual_noise == "per_coefficient") max_step_EM else 1,
                                     tol_null_prior  = if (residual_noise == "per_coefficient") tol_null_prior else 0.001,
                                     df              = df
          )


        }

        multfsusie.obj <- update_multfsusie(multfsusie.obj  = multfsusie.obj ,###TODO:: SLOW
                                            l               = l,
                                            EM_pi           = EM_out,
                                            effect_estimate = effect_estimate,
                                            list_indx_lst   = list_indx_lst,
                                            low_trait       = low_trait,
                                            e               = e)

        if (residual_noise == "per_coefficient") {
          multfsusie.obj$KL[l] <- cal_KL_l(multfsusie.obj, l, Y_data, X,
                                          list_indx_lst, ind_analysis)
        }

      }#end for l in 1:L  -----



      multfsusie.obj <- greedy_backfit (multfsusie.obj,
                                        verbose        = verbose,
                                        cov_lev        = cov_lev,
                                        X              = X,
                                        min_purity     = min_purity
      )

      sigma2    <- estimate_residual_variance(multfsusie.obj,
                                              Y=Y_data,
                                              X=X,
                                              ind_analysis = ind_analysis)
      sigma2 <- .apply_fixed_residual_variance(
        sigma2,
        residual_variance
      )
      multfsusie.obj <- update_residual_variance(multfsusie.obj,
                                                 sigma2 = sigma2 )



      if (residual_noise == "per_coefficient") {
        multfsusie.obj <- .mvf_noise_convergence(
          multfsusie.obj, old_alpha, old_sigma2, cal_obj,
          Y_data, X, ind_analysis, nullweight)
      } else {
      multfsusie.obj <- test_stop_cond(multfsusie.obj      = multfsusie.obj,
                                       check               = check,
                                       cal_obj             = cal_obj,
                                       Y                   = Y_data,
                                       X                   = X,
                                       list_indx_lst       = list_indx_lst,
                                       ind_analysis        = ind_analysis,
                                       nullweight          = nullweight)
      }
      check <- multfsusie.obj$check




      multfsusie.obj$iter     = iter
      multfsusie.obj$max_step = n_step

      iter  <- iter+1
      n_step <- n_step+1

    }#end while
  }#end else in if(L==1)
  #preparing output
  # browser()
  if (multfsusie.obj$L > 1 || residual_noise == "per_coefficient") {
    if(check >tol &iter >maxit ){
      warning("Convergence not reached, fitting procedure stopped due to having reached the maximum number of iterations")
    }
    if(check> tol &  n_step> max_step){
      warning("Convergence not reached, fitting procedure stopped due to having reached the maximum number of iterations in a single call of the function")
      warning("returning rough fit ")
      multfsusie.obj$runtime <- multfsusie.obj$runtime+ proc.time()-pt
      return ( multfsusie.obj)
    }
  }
   multfsusie.obj <- out_prep(multfsusie.obj  = multfsusie.obj,
                              Y               = Y0,#Y_data,
                              interpolated_Y  = interpolated_Y,
                              X               = X0,
                              list_indx_lst   = list_indx_lst,
                              filter_cs       = filter_cs,
                              outing_grid     = outing_grid,
                              cov_lev         = cov_lev,
                              filter.number   = filter.number,
                              family          = family,
                              ind_analysis    = ind_analysis,
                              post_processing = post_processing,
                              verbose         = verbose,
                               posthoc         = posthoc,
                               posthoc_prior_active = posthoc_prior_active,
                               posthoc_variant_prior = posthoc_variant_prior,
                               tidx = tidx,
                               kept_index = kept_index,
                               original_P = original_P,
                               names_colX = names_colX,
                               original_mean_X = original_mean_X,
                               univariate_scale = univariate_scale

    )
   multfsusie.obj$runtime <- multfsusie.obj$runtime+ proc.time()-pt
  return(multfsusie.obj)

}
