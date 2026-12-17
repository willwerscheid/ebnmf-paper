source("./code/sim_functions.R")

matlab_bin <- "/Applications/MATLAB_R2025a.app/bin/matlab"
options(matlab = paste(
  shQuote(matlab_bin),
  "-nodesktop -nosplash -nodisplay"
))

ebnmf <- readRDS("./output/montoro-ebmf.rds")

K <- c(1, 2, 3, 4, 5, 9,
       10, 12, 15, 16, 17,
       18, 19, 20, 22, 24)
ebnmf_ldf <- ebnmf$fit |> flash_factors_remove(setdiff(1:30, K)) |> ldf()
rm(ebnmf)
gc()

n <- 6000

setwd("./matlab/")
Matlab$startServer()
matlab <- Matlab()
open(matlab)

setVerbose(matlab, threshold = Inf)
# To suppress the annoying MATLAB chatter, edit inst/externals/MatlabServer.m
#   in the R.Matlab package.

all_res <- tibble()
for (seed in 1:10) {
  set.seed(seed)
  cat("SEED:", seed, "\n")

  ebnmf_ldf$F <- ebnmf_ldf$F[sample(nrow(ebnmf_ldf$F), n), ]

  mu <- ebnmf_ldf$F %*% diag(ebnmf_ldf$D) %*% t(ebnmf_ldf$L)
  Y <- Matrix::Matrix(
    rpois(length(mu), expm1(mu)), nrow = nrow(mu), ncol = ncol(mu)
  ) |> log1p()
  sim_dat <- list(Y = Y, L = ebnmf_ldf$F, F = ebnmf_ldf$L)

  all_res <- all_res |>
    bind_rows(run_all_methods(
    sim_dat, "Y", Kmax = 20, seed = seed, shape = "NA", varied_n = "NA",
    ntrials = 5, verbose = TRUE,
    KimPark_pens = c(1, 3, 10, 30, 100),
    RcppML_pens =  c(0.01, 0.05, 0.1, 0.2, 0.3),
    Hoyer_sprs = c(0.001, 0.01, 0.05, 0.1, 0.2)
  ))
}
saveRDS(all_res, "./output/ss3_K20.rds")

close(matlab)
setwd("../")
