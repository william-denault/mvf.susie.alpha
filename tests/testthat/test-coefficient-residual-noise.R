noise_ser_fixture <- function() {
  X <- cbind(c(-1, 0, 1, 2, -2), c(0, 1, -1, 0.5, 2))
  Y <- list(Y_f = list(matrix(seq(-0.7, 0.9, length.out=10), 5),
                       matrix(sin(1:15), 5)), Y_u = matrix(c(1, 0, -1, 2, 0.5)))
  idx <- list(idx_f = list(c(1, 2, 4, 5), c(1, 3, 4)), idx_u = list(c(1, 2, 3, 5)))
  variance <- list(sd_f = list(c(0.2, 1.3), c(0.1, 0.6, 2)), sd_u = 0.7)
  prior_var <- 0.4
  y <- c(Y$Y_f, list(Y$Y_u))
  rows <- c(idx$idx_f, idx$idx_u)
  v <- c(variance$sd_f, list(variance$sd_u))
  post <- Map(function(y, rows, v) {
    x <- X[rows, , drop=FALSE]
    d <- colSums(x^2)
    shat2 <- outer(1/d, v)
    bhat <- crossprod(x, y[rows, , drop=FALSE]) / d
    pv <- 1 / (1/prior_var + 1/shat2)
    pm <- pv * bhat / shat2
    lbf <- rowSums(dnorm(bhat, sd=sqrt(prior_var+shat2), log=TRUE) -
                    dnorm(bhat, sd=sqrt(shat2), log=TRUE))
    list(mean=pm, var=pv, lbf=lbf)
  }, y, rows, v)
  lbf <- Reduce('+', lapply(post, `[[`, 'lbf'))
  alpha <- exp(lbf-max(lbf)); alpha <- alpha / sum(alpha)
  obj <- structure(list(L=1L, n_wac=list(2L,3L), n_univ=1L,
    alpha=list(alpha), lBF=list(lbf), sigma2=variance,
    residual_noise='per_coefficient',
    fitted_wc=list(lapply(post[1:2], `[[`, 'mean')),
    fitted_wc2=list(lapply(post[1:2], `[[`, 'var')),
    fitted_u=list(post[[3]]$mean), fitted_u2=list(post[[3]]$var)), class='multfsusie')
  rss <- Map(function(y, rows, q) {
    x <- X[rows,,drop=FALSE]
    vapply(seq_len(ncol(y)), function(k) sum(vapply(seq_len(ncol(X)), function(j) {
      alpha[j] * (sum((y[rows,k] - x[,j]*q$mean[j,k])^2) +
                    sum(x[,j]^2)*q$var[j,k])
    }, 0)), 0)
  }, y, rows, post)
  kl <- sum(alpha * log(alpha*ncol(X))) + sum(vapply(post, function(q) {
    sum(alpha * rowSums(log(prior_var/q$var)-1+(q$var+q$mean^2)/prior_var))/2
  }, 0))
  list(obj=obj,X=X,Y=Y,idx=idx,rss=rss,kl=kl)
}

test_that('coefficient likelihood, KL and M step match an exact multimodal SER', {
  z <- noise_ser_fixture()
  obj <- z$obj
  r <- get_ER2(obj,z$Y,z$X,z$idx,by_coefficient=TRUE)
  expect_equal(r$f,z$rss[1:2])
  expect_equal(r$uni,z$rss[[3]])
  expect_equal(get_ER2(obj,z$Y,z$X,z$idx)$f, vapply(z$rss[1:2],sum,0))
  v <- c(obj$sigma2$sd_f,list(obj$sigma2$sd_u))
  n <- lengths(c(z$idx$idx_f,z$idx$idx_u))
  ell <- sum(mapply(function(r,n,v) sum(-0.5*(n*log(2*pi*v)+r/v)),z$rss,n,v))
  expect_equal(Eloglik(obj,z$Y,z$X,z$idx),ell)
  expect_equal(loglik_SFR_post(obj,1,z$Y,z$X,z$idx),ell)
  expect_equal(cal_KL_l(obj,1,z$Y,z$X,list(list(1L,2L),list(1:2,3L)),z$idx),
               z$kl,tolerance=1e-12)
  expect_equal(loglik_SFR(obj,1,z$Y,z$X,z$idx),ell-z$kl,tolerance=1e-12)
  estimated <- estimate_residual_variance(obj,z$Y,z$X,z$idx)
  expect_equal(estimated$sd_f,Map(`/`,z$rss[1:2],n[1:2]))
  expect_equal(estimated$sd_u,z$rss[[3]]/n[3])
  updated <- update_residual_variance(obj,estimated)
  expect_gte(Eloglik(updated,z$Y,z$X,z$idx),ell)
  for (multiplier in c(0.8,1.2)) {
    other <- estimated
    other$sd_f <- lapply(other$sd_f, `*`,multiplier)
    expect_gt(Eloglik(updated,z$Y,z$X,z$idx),
              Eloglik(update_residual_variance(obj,other),z$Y,z$X,z$idx))
  }
  effect <- cal_Bhat_Shat_multfsusie(z$Y,z$X,obj$sigma2,ind_analysis=z$idx)
  for (k in 1:2) {
    expect_equal(effect$res_f[[k]]$Shat^2,
                 outer(1/colSums(z$X[z$idx$idx_f[[k]],]^2),obj$sigma2$sd_f[[k]]))
  }
})

test_that('coefficient variance validation and fixed modality controls are explicit', {
  z <- noise_ser_fixture()
  for (bad in list(c(1,2), list(c(1,2),c(1,2)),
                   list(c(1,NA),1:3),list(c(1,0),1:3),list(c(1,Inf),1:3))) {
    expect_error(update_residual_variance(z$obj,list(sd_f=bad,sd_u=1)),'variance|positive')
  }
  fixed <- mvf.susie.alpha:::.apply_fixed_residual_variance(
    z$obj$sigma2,list(sd_f=c(0.4,NA),sd_u=NA_real_))
  expect_equal(fixed$sd_f[[1]],rep(0.4,2))
  expect_equal(fixed$sd_f[[2]],z$obj$sigma2$sd_f[[2]])
  initial <- mvf.susie.alpha:::init_var_multf(list(Y_f=list(matrix(0,4,8))),
                                           'per_coefficient')
  expect_true(all(initial$sd_f[[1]]>0))
})

noise_fit_fixture <- function() {
  set.seed(271)
  n <- 60L
  X <- matrix(rnorm(n*6),n)
  Y <- list(Y_f=list(matrix(rnorm(n*16),n)+tcrossprod(X[,1],sin(1:16)),
                     matrix(rnorm(n*8,sd=2),n)+X[,3]),
            Y_u=cbind(X[,2]+rnorm(n),rnorm(n)))
  Y$Y_f[[1]][c(1,4,9),] <- NA
  Y$Y_f[[2]][c(2,3),] <- NA
  Y$Y_u[c(5,7),1] <- NA
  list(Y=Y,X=X,L=3,L_start=3,verbose=FALSE,post_processing='none',
       posthoc=FALSE,filter_cs=FALSE,greedy=FALSE,backfit=FALSE,
       nullweight=1,maxit=100,max_step=100,cal_obj=TRUE)
}

test_that('multiple modalities and missing samples converge with both priors', {
  for (prior in c('mixture_normal','mixture_normal_per_scale')) {
    args <- noise_fit_fixture()
    # Disable near-null prior snapping and tighten the mixture optimizer when
    # asserting objective monotonicity; their default approximations can lower
    # the objective slightly, independently of the residual-noise M step.
    args$tol_null_prior <- 0
    args$control_mixsqp <- list(eps=1e-10,numiter.em=100,verbose=FALSE)
    fit <- do.call(multfsusie,c(args,list(prior=prior)))
    expect_identical(fit$residual_noise,'per_coefficient')
    expect_equal(lengths(fit$sigma2$sd_f),c(16L,8L))
    expect_length(fit$sigma2$sd_u,2)
    expect_true(all(is.finite(unlist(fit$sigma2))))
    expect_lt(fit$check,1e-6)
    expect_gt(fit$iter,1)
    expect_true(all(diff(fit$ELBO)>-1e-6))
  }
})

test_that('single effects iterate and interrupted coefficient fits resume exactly', {
  args <- noise_fit_fixture()
  args$L <- args$L_start <- 1
  full <- do.call(multfsusie,args)
  expect_gt(full$iter,1)
  expect_lt(full$check,1e-6)
  args$max_step <- 2
  partial <- suppressWarnings(do.call(multfsusie,args))
  expect_equal(partial$iter,2)
  expect_gt(partial$check,1e-6)
  args$max_step <- 100
  resumed <- do.call(multfsusie,c(args,list(multfsusie.obj=partial)))
  expect_equal(resumed$sigma2,full$sigma2,tolerance=1e-12)
  expect_equal(resumed$alpha,full$alpha,tolerance=1e-12)
  expect_equal(resumed$ELBO,full$ELBO,tolerance=1e-10)
  expect_equal(resumed$iter,full$iter)
  expect_error(do.call(multfsusie,c(args,list(multfsusie.obj=partial,
                    residual_noise='constant'))),'does not match')
})

test_that('fixed variances preserve legacy defaults and can coexist with coefficient noise', {
  args <- noise_fit_fixture()
  args$L <- args$L_start <- 1
  args$residual_variance <- list(Y_f=c(0.5,NA),Y_u=c(1,NA))
  old <- do.call(multfsusie,args)
  expect_identical(old$residual_noise,'constant')
  expect_type(old$sigma2$sd_f,'double')
  fit <- do.call(multfsusie,c(args,list(residual_noise='per_coefficient')))
  expect_equal(unname(fit$sigma2$sd_f[[1]]),rep(0.5,16))
  expect_equal(fit$sigma2$sd_u[1],1)
  expect_gt(sd(fit$sigma2$sd_f[[2]]),0)
})

test_that('single modality inference matches fsusieR on uneven positions', {
  skip_if_not('residual_noise' %in% names(formals(fsusieR::susiF)))
  set.seed(42)
  X <- matrix(rnorm(60*8),60)
  pos <- sort(sample(1:64,25))
  Y <- matrix(rnorm(60*25),60)+tcrossprod(X[,1],sin(pos/10))
  for (prior in c('mixture_normal','mixture_normal_per_scale')) {
    args <- list(X=X,L=3,L_start=3,prior=prior,pos=pos,verbose=FALSE,
                 post_processing='smash',filter_cs=FALSE,greedy=FALSE,backfit=FALSE,
                 nullweight=1,maxit=100,tol=1e-7,residual_noise='per_coefficient')
    sf <- do.call(fsusieR::susiF,c(list(Y=Y),args))
    args$pos <- list(pos)
    mf <- do.call(multfsusie,c(list(Y=list(Y_f=list(Y)),posthoc=FALSE),args))
    expect_equal(unname(mf$sigma2$sd_f[[1]]),unname(sf$sigma2),tolerance=1e-6)
    expect_equal(mf$alpha,sf$alpha,tolerance=1e-6)
    expect_equal(unname(get_post_F(mf)$post_f[[1]]),
                 unname(fsusieR:::get_post_F(sf)),tolerance=1e-6)
  }
})
