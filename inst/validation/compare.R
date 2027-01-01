# Paired MMGS benchmark. Run with Rscript --vanilla inst/validation/compare.R from the repository root.
source("R/02.LbyE_calculate.R")
source("R/08.Cross_vadiation.R")
for (f in list.files("data", pattern = "[.]rda$", full.names = TRUE)) load(f)
ph <- LbyE_calculate(trait, "FTgdd", "env_code", "line_code")
d <- .pei_prepare(ph, geno, env_info, PTT_PTR, c("DL","GDD","PTT","PTR","PTS"), NULL, 80)
Y <- d$Y
n <- nrow(Y)
m <- ncol(Y)
stopifnot(n == 237, m == 7, !anyNA(Y))
models <- c("RN", "PEI_block", "PEI_shared_raw", "PEI_shared_z")

# RN (eqs. 1-2): regress each training line on the training-centred index.
# For unseen lines use two distinct REML fits for intercepts and slopes.
# For known lines in a new site, use their fitted curves directly.
rn <- function(a, b, sites, targets, idx) {
  x <- idx$E - mean(idx$E[sites])
  values <- Y[a, sites, drop = FALSE]
  intercept <- rowMeans(values)
  slope <- drop(values %*% x[sites]) / sum(x[sites]^2)
  ref <- stats::lm.fit(cbind(1, x[sites]), t(values))$coefficients
  stopifnot(max(abs(ref[1, ] - intercept)) < 1e-7, max(abs(ref[2, ] - slope)) < 1e-7)
  predict_coef <- function(y) {
    tmp <- list(G = d$G, Y = matrix(NA_real_, n, 1L), row = seq_len(n), col = rep(1L, n))
    tmp$Y[a] <- y
    .pei_blup(tmp, a, b, matrix(1, n, 1L), matrix(1), TRUE)$pred
  }
  if (!identical(a, b)) {
    stopifnot(length(intersect(a, b)) == 0L)
    intercept <- predict_coef(intercept)
    slope <- predict_coef(slope)
  }
  as.vector(intercept + outer(slope, x[targets]))
}

compare <- function(task, folds, reps, scenario) {
  set.seed(20270101)
  cat(scenario, "\n")
  rows <- list()
  info <- list()
  for (r in seq_len(reps)) {
    group <- if (task == "E") rep(1L, n) else sample(rep_len(seq_len(folds), n))
    predictions <- matrix(NA_real_, length(Y), length(models), dimnames = list(NULL, models))
    for (f in seq_len(folds)) {
      b <- which(group == f)
      a <- if (task == "E") b else which(group != f)
      for (k in if (task == "G") 0L else seq_len(m)) {
        sites <- if (k == 0) seq_len(m) else setdiff(seq_len(m), k)
        targets <- if (k == 0) sites else k
        train <- test <- matrix(FALSE, n, m)
        train[a, sites] <- TRUE
        test[b, targets] <- TRUE
        stopifnot(!any(train & test), all(is.na(predictions[as.vector(test), ])))
        idx <- .pei_index(d, train, FALSE)
        predictions[as.vector(test), "RN"] <- rn(a, b, sites, targets, idx)
        for (model in models[-1]) {
          opt <- list(model = "rrBLUP", block = model == "PEI_block",
                      standardize = model == "PEI_shared_z")
          res <- .pei_fit(d, train, test, opt)
          stopifnot(res$info$variable == idx$info$variable, res$info$start == idx$info$start,
                    res$info$end == idx$info$end)
          if (k != 0 && opt$block) stopifnot(diff(range(res$pred)) == 0)
          predictions[as.vector(test), model] <- res$pred
        }
        info[[length(info) + 1L]] <- data.frame(scenario, rep_id = r, fold = f,
          test_env = if (k == 0) "all" else colnames(Y)[k], train_n = sum(train),
          test_n = sum(test), idx$info[, c("variable", "start", "end", "R2", "center", "spread")])
      }
    }
    stopifnot(all(is.finite(predictions)))
    rows[[r]] <- data.frame(scenario, rep_id = r, fold = group[d$row],
      line_code = rownames(Y)[d$row], env = colnames(Y)[d$col], Obs = as.vector(Y), predictions)
  }
  list(values = do.call(rbind, rows), fits = do.call(rbind, info))
}
bench <- list(compare("G", 2L, 5L, "G2"), compare("G", 10L, 5L, "G10"),
              compare("E", 1L, 1L, "E"), compare("GE", 2L, 5L, "GE2"))
bind <- function(field) do.call(rbind, lapply(bench, "[[", field))
out <- bind("values")
stopifnot(!anyDuplicated(out[c("scenario","rep_id","env","line_code")]))
metrics <- list()
for (scenario in unique(out$scenario)) {
  sub <- out[out$scenario == scenario, ]
  for (r in unique(sub$rep_id)) for (model in models) {
    z <- sub[sub$rep_id == r, ]
    p <- z[[model]]
    within <- vapply(colnames(Y), function(site) {
      take <- z$env == site
      .pei_cor(z$Obs[take], p[take])
    }, numeric(1L))
    # With a held-out site, independent blocks yield only a fold-specific
    # constant. Differences between folds cannot rank individuals within a fit.
    if (model == "PEI_block" && scenario %in% c("E","GE2")) within[] <- NA_real_
    metrics[[length(metrics) + 1L]] <- data.frame(scenario, model, rep_id = r,
      pooled_r = cor(z$Obs, p), mean_within_r = mean(within),
      RMSE = sqrt(mean((z$Obs - p)^2)), as.data.frame(t(within)))
  }
}
scores <- do.call(rbind, metrics)
summary_table <- do.call(rbind, lapply(split(scores, list(scores$scenario, scores$model)), function(q) {
  data.frame(q[1, 1:2], repeats = nrow(q), as.data.frame(t(colMeans(q[, -(1:3)]))))
}))
summary_table <- summary_table[order(match(summary_table$scenario, unique(out$scenario)),
                                     match(summary_table$model, models)), ]
outdir <- file.path(tempdir(), "MMGS-paired")
dir.create(outdir, showWarnings = FALSE)
write_result <- function(obj, file) write.csv(obj, file.path(outdir, file), row.names = FALSE)
write_result(summary_table, "summary.csv")
write_result(scores, "repeats.csv")
write_result(bind("fits"), "windows.csv")
write_result(out, "paired_predictions.csv")
print(summary_table, row.names = FALSE, digits = 5)
cat("PASS: disjoint masks, matched index windows, OLS coefficients, full prediction coverage.\n")

# Verify all paired aggregate scores against the checked-in snapshot.
for (file in c("summary.csv", "repeats.csv")) {
  reference <- read.csv(file.path("inst", "validation", file))
  actual <- read.csv(file.path(outdir, file))
  stopifnot(isTRUE(all.equal(reference, actual, tolerance = 1e-5)))
}
cat("PASS: checked-in benchmark results reproduced.", "\n")
