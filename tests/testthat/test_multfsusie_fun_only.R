rm(list=ls())
library(fsusieR)
library(mvf.susie.alpha)
set.seed(1)
N <-100
P <- 50
genotypes  = matrix(sample(c(0, 1,2), size=N*P, replace=T), nrow=N, ncol=P) #Genotype
res <- list()


L <- 3
print(L)
list_lev_res <- list(5,6)
n_univ <- 3
eff <-  list()
for(l in 1:L){
  eff[[l]] <-   simu_effect_multfsusie (list_lev_res=list_lev_res,
                                        n_univ=n_univ, output_level = 2)
}


Y_f1 <-  matrix(rnorm((2^list_lev_res[[1]])*N ,sd=1), nrow = N)
Y_f2 <-  matrix(rnorm((2^list_lev_res[[2]])*N ,sd=1), nrow = N)

Y_u <- matrix(rnorm((n_univ)*N ,sd=1), nrow = N)


tt <- sample(1:7,1)
G <- genotypes#(tt*101):((tt+3)*102)]

if( length(which(apply(G,2,var)==0))>0){
  G <- G[,-which(apply(G,2,var)==0)]
}
# G <- matrix( rnorm(N*300), nrow = N)
true_pos <- sample( 1:ncol(G), L)

for ( i in 1:N){
  for ( l in 1:L){

    Y_f1[i,]<- Y_f1[i,]+eff[[l]]$func_effect[[1]]$sim_func*G[i,true_pos[[l]]]
    Y_f2[i,]<- Y_f2[i,]+eff[[l]]$func_effect[[2]]$sim_func*G[i,true_pos[[l]]]
    Y_u[i,]<- Y_u[i,]+ eff[[l]]$univ_effect*G[i,true_pos[[l]]]
  }
}

Y_f <- list()
Y_f[[1]] <- Y_f1
Y_f[[2]] <- Y_f2
Y <- list( Y_f = list( Y_f1, Y_f2), Y_u=NULL)

m1 <-multfsusie(Y=Y,
                X=G,
                L=11 ,
                L_start=11 ,
                nullweight=10,
                cal_obj =FALSE,
                maxit=10)
test_that("check if it work on  functional pheno and it is sign consistent",{



  expect_equal (sum ( unlist( m1$cs)%in% true_pos), length( true_pos)) # 3 one -SNP CS



})





m2 <- multfsusie(Y=Y,
                 X=G,
                 L=11 ,
                 L_start=11 ,
                 nullweight=10,
                 cal_obj =TRUE,
                 maxit=100 )

test_that("check if objective correctly updated",{



  expect_equal (sum ( unlist( m2$cs)%in% true_pos), length( true_pos)) # 3 one -SNP CS


})

test_that("check if objective correctly updated",{

  expect_equal (sum ( unlist( m2$cs)%in% true_pos), length( true_pos)) # 3 one -SNP CS


})


test_that("check if proper VA vs early stop work similarly",{


  expect_equal(m2$fitted_func[[1]][[1]],m1$fitted_func[[1]][[1]]  , tolerance=1e-5)
  expect_equal(m2$fitted_func[[1]][[2]],m1$fitted_func[[1]][[2]]  , tolerance=1e-5)
  expect_equal(m2$fitted_func[[2]][[1]],m1$fitted_func[[2]][[1]]  , tolerance=1e-5)
  expect_equal(m2$fitted_func[[2]][[2]],m1$fitted_func[[2]][[2]]  , tolerance=1e-5)
  expect_equal(m2$fitted_func[[3]][[1]],m1$fitted_func[[3]][[1]]  , tolerance=1e-5)
  expect_equal(m2$fitted_func[[3]][[2]],m1$fitted_func[[3]][[2]]  , tolerance=1e-5)

})


rmse <-function (x,y){
  mean((x-y)^2)
}
test_that("check if estimation of the effect is ok",{


  # Effects are exchangeable: identify each truth by its causal SNP, rather
  # than assuming the scalar-noise model's particular fitting order.
  limits <- rbind(c(0.196,0.15),c(0.23,0.23),c(0.276,0.124))
  for (truth in seq_along(true_pos)) {
    fitted <- which(vapply(m2$cs,function(cs) true_pos[truth] %in% cs,logical(1)))
    expect_length(fitted,1L)
    for (modality in 1:2) {
      expect_lte(rmse(m2$fitted_func[[fitted]][[modality]],
                      eff[[truth]]$func_effect[[modality]]$sim_func),
                 limits[truth,modality])
    }
  }

})

