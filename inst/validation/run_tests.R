# Rscript --vanilla inst/validation/run_tests.R from the repository root
for (f in c("01.env_trait.R", "02.LbyE_calculate.R", "07.envMeanPara.R",
            "08.Cross_vadiation.R", "09.Predict_Envs.R"))
  source(file.path("R", f), encoding = "UTF-8")
for (f in c("trait", "geno", "env_info", "PTT_PTR"))
  load(file.path("data", paste0(f, ".rda")))
ph <- LbyE_calculate(trait, "FTgdd", "env_code", "line_code")
ep <- EPM(env_trait_calculate(trait, "FTgdd", "env_code"), PTT_PTR)
vars <- c("DL", "GDD", "PTT", "PTR", "PTS")
base_args <- list(pheno = ph, geno = geno, env = env_info, para = PTT_PTR,
                  Para_Name = vars, searching_daps = 80, model = "rrBLUP",
                  depend = "PEI", seed = 20270101)
do_cv <- function(method, structure, args = base_args, reps = 5L, folds = 2L) {
  do.call(MMGP, c(args, list(methods = method, pei_structure = structure,
                              reshuffle = reps, fold = folds)))
}
cat(R.version.string, "\n")
cat(nrow(ph), "lines,", ncol(geno) - 1L, "markers,", ncol(ph) - 1L, "environments\n")
cat("Rows out of order before ID matching:", sum(ph$line_code != geno$line_code), "\n")
set.seed(101)
rng <- .Random.seed
g <- do_cv("RM.G", "block")
stopifnot(identical(rng, .Random.seed))
print(g$r_across)
print(colMeans(g$r_within))
print(g$fits)
e0 <- do_cv("RM.E", "block")
e <- do_cv("RM.E", "shared")
print(e0$r_within)
print(e$r_within)
print(e$r_across)
cat("Running 5 x 10-fold CV and sensitivity checks...\n")
g10 <- do_cv("RM.G", "block", folds = 10L)
scaled <- base_args
scaled$standardize_E <- TRUE
es <- do_cv("RM.E", "shared", scaled)
ge <- do_cv("RM.GE", "shared", scaled, reps = 1L)

# Check exact ID-cell correspondence across all repeats, including fold sizes.
check_records <- function(res, reps) {
  z <- res$predictions
  stopifnot(nrow(z) == 1659L * reps,
            !anyDuplicated(z[c("line_code", "Envs", "rep_id")]),
            all(is.finite(z$Pre)),
            all(z$Obs == as.matrix(ph[, -1])[cbind(match(z$line_code, ph$line_code),
                                                    match(z$Envs, names(ph)[-1]))]))
}
check_records(g, 5L)
check_records(g10, 5L)
check_records(e0, 1L)
check_records(e, 1L)
check_records(es, 1L)
check_records(ge, 1L)
stopifnot(all(is.na(e0$r_within)), all(is.finite(e$r_within)),
          all(is.finite(g$r_within)), all(is.finite(g10$r_within)),
          length(unique(g$fits$start)) > 1L,
          all(table(g$predictions$line_code, g$predictions$rep_id) == 7L))

# Check 09 against each of the seven independent RM.E fits in 08.
pred_env <- lapply(names(ph)[-1], function(site) {
  args <- base_args
  args$pheno[[site]] <- NA_real_
  ans <- do.call(MMPrdM, c(args, list(pei_structure = "shared", methods = "RM.E")))
  p <- attr(ans, "predictions")
  q <- subset(e$predictions, Envs == site)
  k <- match(p$line_code, q$line_code)
  stopifnot(nrow(p) == 237, all(p$Envs == site), all(ans[[site]] == p$Pre),
            max(abs(p$Pre - q$Pre[k])) < 1e-7)
  data.frame(p, Obs = q$Obs[k])
})
cat("PASS: 08 vs 09, all 1659 environment-held-out cells\n")

# No phenotype from a held environment can change that environment's result.
changed <- base_args
changed$pheno$PR12 <- seq_len(nrow(ph)) * 10000
e_alt <- do_cv("RM.E", "shared", changed)
pick <- function(x) subset(x$predictions, Envs == "PR12")$Pre
stopifnot(identical(pick(e), pick(e_alt)),
          identical(subset(e$fits, held_env == "PR12")$start,
                    subset(e_alt$fits, held_env == "PR12")$start))
# Also replace all phenotypes in one genotype fold, preserving the split.
lines <- subset(g$predictions, rep_id == 1 & fold == 1)$line_code
changed$pheno <- ph
changed$pheno[ph$line_code %in% lines, -1] <- ph[ph$line_code %in% lines, -1] + 1e6
ga <- do_cv("RM.G", "block", changed, reps = 1L)
pick_g <- function(z) subset(z$predictions, rep_id == 1 & fold == 1)$Pre
stopifnot(identical(pick_g(ga), pick_g(g)))
changed$pheno[ph$line_code %in% lines, -1] <- NA
gp <- do.call(MMPrdM, changed)
stopifnot(max(abs(attr(gp, "predictions")$Pre - pick_g(g))) < 1e-7)
cat("PASS: held-out phenotype perturbation, genotype and site; 09 new lines\n")

# Permutation invariance, fixed EPM interface, alternative marker coding.
fixed <- base_args
fixed$searching_daps <- NULL
fixed$para <- ep
fixed$Para_Name <- "PTT"
baseline <- do_cv("RM.G", "block", fixed, reps = 1L)
shuffled <- fixed
shuffled$geno <- geno[sample(nrow(geno)), ]
shuffled$geno[, -1] <- shuffled$geno[, -1] + 1
shuffled$env <- env_info[sample(7), ]
shuffled$para <- ep[sample(7), ]
shuffled$model <- "GBLUP"
other <- do_cv("RM.G", "block", shuffled, reps = 1L)
stopifnot(identical(other$predictions, baseline$predictions))
named <- fixed
named$geno <- as.matrix(geno[, -1])
rownames(named$geno) <- geno$line_code
stopifnot(identical(do_cv("RM.G", "block", named, reps = 1L)$predictions, baseline$predictions))
shuffle_daily <- base_args
shuffle_daily$para <- PTT_PTR[sample(nrow(PTT_PTR)), ]
stopifnot(identical(do_cv("RM.G", "block", shuffle_daily, reps = 1L)$predictions,
                    subset(g$predictions, rep_id == 1)))
cat("PASS: shuffled IDs, dates, -1/0/1 vs 0/1/2, fixed EPM, GBLUP\n")

# Small genuine subset: compare the implicit kernel against direct linear
# algebra on explicit [M, E*M] blocks. Both complete and irregular panels.
small <- fixed
small$pheno <- ph[1:19, 1:5]
small$geno <- geno[, 1:36]
small$standardize_E <- TRUE
err <- numeric()
for (irregular in c(FALSE, TRUE)) for (structure in c("block", "shared")) {
  s <- small
  s$pheno[1:3, -1] <- NA
  if (irregular) s$pheno[4, 3] <- NA
  a <- do.call(MMPrdM, c(s, list(pei_structure = structure)))
  Y <- as.matrix(s$pheno[, -1])
  M <- as.matrix(s$geno[match(s$pheno$line_code, s$geno$line_code), -1]) + 1
  E <- as.numeric(scale(ep$PTT[match(colnames(Y), ep$env_code)]))
  Z <- do.call(rbind, lapply(seq_along(E), function(k) {
    m <- cbind(M, E[k] * M)
    if (structure == "block") kronecker(diag(length(E))[k, , drop = FALSE], m) else m
  }))
  d <- .pei_prepare(s$pheno, s$geno, s$env, s$para, "PTT", NULL, NULL)
  stopifnot(max(abs(Z - .pei_design(d, seq_along(Y), E, structure == "block"))) < 1e-10)
  K <- tcrossprod(Z) / ncol(M)
  tr <- which(!is.na(Y))
  te <- which(is.na(Y))
  X <- cbind(1, rep(E, each = nrow(Y)))
  X0 <- X[tr, ]
  V <- K[tr, tr] + diag(attr(a, "fits")$lambda, length(tr))
  b <- solve(crossprod(X0, solve(V, X0)), crossprod(X0, solve(V, Y[tr])))
  expected <- X[te, ] %*% b + K[te, tr] %*% solve(V, Y[tr] - X0 %*% b)
  err <- c(err, max(abs(attr(a, "predictions")$Pre - expected)))
  if (irregular) stopifnot(a[4, 2] == s$pheno[4, 2], nrow(attr(a, "predictions")) == 13L)
}
stopifnot(max(err) < 1e-5)
cat("PASS: explicit design vs kernel, max absolute error", format(max(err)), "\n")
fails <- function(args) inherits(try(do.call(MMGP, args), silent = TRUE), "try-error")
bad <- small
bad$geno$line_code[1] <- bad$geno$line_code[2]
stopifnot(fails(bad))
bad <- small
bad$pheno$line_code[1] <- "not_present"
stopifnot(fails(bad))
bad <- small
bad$Para_Name <- "mean"
stopifnot(fails(bad))
bad <- small
bad$fold <- 20L
stopifnot(fails(bad))
bad <- small
bad$para <- ep[-match(names(small$pheno)[2], ep$env_code), ]
stopifnot(fails(bad))
cat("PASS: negative checks for missing/duplicate IDs, unsafe index and invalid folds\n")

outdir <- file.path(tempdir(), "MMGS-checks")
dir.create(outdir, showWarnings = FALSE)
save_csv <- function(x, name) utils::write.csv(x, file.path(outdir, paste0(name, ".csv")),
                                               row.names = FALSE, na = "NA")
runs <- list(G_block_2x5 = g, G_block_10x5 = g10, E_block = e0, E_shared = e,
             E_shared_scaled = es, GE_shared_scaled_2x1 = ge)
rows <- function(f) do.call(rbind, lapply(names(runs), function(n) data.frame(run = n, f(runs[[n]]))))
scores <- rows(function(x) data.frame(rep_id = seq_along(x$r_across),
  pooled_r = x$r_across, mean_within_r = rowMeans(x$r_within), x$r_within))
summary_scores <- rows(function(x) data.frame(repeats = length(x$r_across),
  pooled_r = mean(x$r_across), mean_within_r = mean(x$r_within),
  as.data.frame(t(colMeans(x$r_within)))))
print(summary_scores, row.names = FALSE, digits = 5)
save_csv(scores, "by_repeat")
save_csv(summary_scores, "summary")
save_csv(rows(function(x) x$fits), "fits")
save_csv(rows(function(x) x$predictions), "out_of_fold")
save_csv(do.call(rbind, pred_env), "MMPrdM_held_out")
cat("ALL TESTS PASSED\n")
