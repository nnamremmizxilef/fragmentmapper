#!/usr/bin/env Rscript
# Fair, reproducible head-to-head worker for Fragman (R/CRAN, Covarrubias-Pazaran et al., 2016).
# Follows benchmarks/PROTOCOL.md (v0.4.0):
#   - Harmonized calibration criteria (>=6 peaks, 200-pt fitted curve monotonicity, >=6-peak LOO <= 1.0 bp)
#   - Documented default (ladd.init.thresh=100) + matched-RFU sensitivity sweep (50, 100, 200 RFU)
#   - Fair Banayo pigs 5-fold CV learning training bins strictly from Fragman's OWN score.markers() calls
#     at both matched settings (120 RFU, +/-0.65 bp) and documented defaults (200 RFU, +/-0.50 bp).
# Usage: Rscript benchmarks/fragman_worker.R <manifest.json> <output.json>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript benchmarks/fragman_worker.R <manifest.json> <output.json>")
}
manifest_path <- normalizePath(args[1], mustWork = TRUE)
output_path <- args[2]

if (dir.exists(".r_bench_lib")) {
  .libPaths(c(normalizePath(".r_bench_lib"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Fragman)
  library(jsonlite)
})

manifest <- fromJSON(manifest_path, simplifyVector = FALSE)
old_wd <- getwd()

fit_fragman_poly <- function(x, y) {
  deg <- min(5L, length(x) - 1L)
  if (deg < 1L) return(NULL)
  tryCatch(
    lm(y ~ poly(x, degree = deg, raw = TRUE), data = data.frame(x = x, y = y)),
    error = function(e) NULL
  )
}

is_fragman_curve_monotonic <- function(pos, wei) {
  n <- length(pos)
  if (n < 6L || length(wei) != n) return(FALSE)
  if (any(!is.finite(pos)) || any(!is.finite(wei))) return(FALSE)
  if (any(diff(pos) <= 0) || any(diff(wei) <= 0)) return(FALSE)
  mod <- fit_fragman_poly(pos, wei)
  if (is.null(mod)) return(FALSE)
  grid <- seq(min(pos), max(pos), length.out = 200L)
  pred <- tryCatch(as.numeric(predict(mod, newdata = data.frame(x = grid))), error = function(e) NA_real_)
  if (length(pred) != 200L || any(!is.finite(pred))) return(FALSE)
  all(diff(pred) > 0)
}

compute_fragman_loo <- function(pos, wei) {
  n <- length(pos)
  if (n < 6L || length(wei) != n) return(numeric(0))
  if (any(!is.finite(pos)) || any(!is.finite(wei)) || any(diff(pos) <= 0)) return(numeric(0))
  errs <- numeric(0)
  for (i in 2:(n - 1)) {
    x_tr <- pos[-i]
    y_tr <- wei[-i]
    mod <- fit_fragman_poly(x_tr, y_tr)
    pred <- if (!is.null(mod)) {
      tryCatch(as.numeric(predict(mod, newdata = data.frame(x = pos[i]))), error = function(e) NA_real_)
    } else {
      NA_real_
    }
    if (is.finite(pred)) {
      errs <- c(errs, min(abs(pred - wei[i]), 50.0))
    }
  }
  errs
}

robust_linear_fit <- function(xs, ys) {
  if (length(xs) == 0) return(c(1.0, 0.0))
  if (length(xs) == 1) return(c(1.0, ys[1] - xs[1]))
  good <- abs(ys - xs) <= 8.0
  if (sum(good) >= 2) {
    xs <- xs[good]
    ys <- ys[good]
  }
  slopes <- numeric(0)
  n <- length(xs)
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      dx <- xs[j] - xs[i]
      if (abs(dx) >= 1.5) {
        s <- (ys[j] - ys[i]) / dx
        if (s >= 0.85 && s <= 1.15) slopes <- c(slopes, s)
      }
    }
  }
  slope <- if (length(slopes) > 0) median(slopes) else 1.0
  intercept <- median(ys - slope * xs)
  c(slope, intercept)
}

safe_store_inds <- function(file_paths, n_channels) {
  td <- tempfile("fragman_batch_")
  dir.create(td, recursive = TRUE)
  on.exit({
    setwd(old_wd)
    unlink(td, recursive = TRUE)
  }, add = TRUE)

  key_names <- character(length(file_paths))
  for (i in seq_along(file_paths)) {
    kn <- sprintf("S%05d.fsa", i)
    key_names[i] <- kn
    file.symlink(normalizePath(file_paths[[i]], mustWork = TRUE), file.path(td, kn))
  }

  t0 <- proc.time()[["elapsed"]]
  inds <- tryCatch({
    res <- NULL
    invisible(capture.output(res <- storing.inds(td, channels = n_channels, plotting = FALSE)))
    setwd(old_wd)
    res
  }, error = function(e) {
    setwd(old_wd)
    out_list <- list()
    for (i in seq_along(file_paths)) {
      td1 <- tempfile("fm_one_")
      dir.create(td1)
      kn <- key_names[i]
      file.symlink(normalizePath(file_paths[[i]], mustWork = TRUE), file.path(td1, kn))
      one <- tryCatch({
        r1 <- NULL
        invisible(capture.output(r1 <- storing.inds(td1, channels = n_channels, plotting = FALSE)))
        setwd(old_wd)
        r1[[1]]
      }, error = function(e2) {
        setwd(old_wd)
        NULL
      })
      unlink(td1, recursive = TRUE)
      if (!is.null(one)) {
        out_list[[kn]] <- one
      }
    }
    out_list
  })
  dt <- proc.time()[["elapsed"]] - t0
  list(inds = inds, key_names = key_names, store_elapsed = dt)
}

calibrate_stored <- function(inds, ladder_sizes, ladder_ch, ladd_thresh = 100) {
  if (length(inds) == 0) return(list(ladders = list(), elapsed = 0.0))
  t0 <- proc.time()[["elapsed"]]
  if (exists("list.data.covarrubias", envir = .GlobalEnv)) {
    rm("list.data.covarrubias", envir = .GlobalEnv)
  }
  ladders <- tryCatch({
    invisible(capture.output(
      ladder.info.attach(
        stored = inds,
        ladder = ladder_sizes,
        channel.ladder = ladder_ch,
        method = "iter2",
        ladd.init.thresh = ladd_thresh,
        env = .GlobalEnv,
        prog = FALSE,
        draw = FALSE
      )
    ))
    get("list.data.covarrubias", envir = .GlobalEnv)
  }, error = function(e) {
    list()
  })
  dt <- proc.time()[["elapsed"]] - t0
  list(ladders = ladders, elapsed = dt)
}

eval_ladders_harmonized <- function(ladders, key_to_idx) {
  n_pass99 <- 0L
  n_pass95 <- 0L
  n_pass_unified <- 0L
  st_loo <- numeric(0)
  loo_by_idx <- list()
  corrs <- numeric(0)
  for (nm in names(ladders)) {
    da <- ladders[[nm]]
    if (is.list(da) && !is.null(da$corr) && is.finite(da$corr) &&
        !is.null(da$pos) && !is.null(da$wei) &&
        length(da$pos) == length(da$wei) && length(da$pos) >= 6L) {
      corrs <- c(corrs, da$corr)
      if (da$corr >= 0.95) n_pass95 <- n_pass95 + 1L
      mono <- is_fragman_curve_monotonic(da$pos, da$wei)
      errs <- if (mono) compute_fragman_loo(da$pos, da$wei) else numeric(0)
      med_e <- if (length(errs) > 0) median(errs) else NA_real_
      if (mono && is.finite(med_e) && med_e <= 1.0) {
        n_pass_unified <- n_pass_unified + 1L
      }
      if (da$corr >= 0.99) {
        n_pass99 <- n_pass99 + 1L
        if (is.finite(med_e)) {
          st_loo <- c(st_loo, med_e)
          idx_i <- unname(key_to_idx[[nm]])
          if (!is.na(idx_i)) loo_by_idx[[as.character(idx_i - 1L)]] <- round(med_e, 5)
        }
      }
    }
  }
  list(
    n_pass_corr99 = n_pass99,
    n_pass_corr95 = n_pass95,
    n_pass_unified = n_pass_unified,
    median_corr = if (length(corrs) > 0) round(median(corrs), 5) else 0.0,
    loo_vals = st_loo,
    loo_by_idx = loo_by_idx
  )
}

# ---------------------------------------------------- 1. Multi-study calibration + RFU sensitivity sweep
calib_out <- list()
rfu_sweep_thresholds <- as.numeric(unlist(manifest$rfu_sweep_thresholds))
if (length(rfu_sweep_thresholds) == 0) rfu_sweep_thresholds <- c(50, 100, 200)
rfu_sweep_out <- list()
for (thr in rfu_sweep_thresholds) {
  rfu_sweep_out[[as.character(as.integer(thr))]] <- list()
}

all_loo <- numeric(0)
if (!is.null(manifest$calib_studies)) {
  for (st in manifest$calib_studies) {
    slug <- st$slug
    files <- unlist(st$files)
    n_ch <- as.integer(st$n_channels)
    l_ch <- as.integer(st$ladder_channel)
    l_sz <- as.numeric(unlist(st$ladder_sizes))

    stored <- safe_store_inds(files, n_ch)
    key_to_idx <- setNames(seq_along(files), stored$key_names)
    n_parsed <- length(stored$inds)

    # Documented default threshold = 100 RFU (ladd.init.thresh = 100)
    cal100 <- calibrate_stored(stored$inds, l_sz, l_ch, ladd_thresh = 100)
    ev100 <- eval_ladders_harmonized(cal100$ladders, key_to_idx)
    total_dt <- stored$store_elapsed + cal100$elapsed
    all_loo <- c(all_loo, ev100$loo_vals)

    calib_out[[slug]] <- list(
      n_files = length(files),
      n_parsed = n_parsed,
      n_pass_corr99 = ev100$n_pass_corr99,
      n_pass_corr95 = ev100$n_pass_corr95,
      n_pass_unified = ev100$n_pass_unified,
      median_corr = ev100$median_corr,
      loo_median_bp = if (length(ev100$loo_vals) > 0) round(median(ev100$loo_vals), 4) else NULL,
      loo_p95_bp = if (length(ev100$loo_vals) > 0) round(as.numeric(quantile(ev100$loo_vals, 0.95)), 4) else NULL,
      loo_by_idx = ev100$loo_by_idx,
      wall_sec = round(total_dt, 2),
      traces_per_sec = round(length(files) / max(total_dt, 1e-6), 1)
    )
    rfu_sweep_out[["100"]][[slug]] <- list(
      n_files = length(files),
      n_pass_unified = ev100$n_pass_unified,
      n_pass_native = ev100$n_pass_corr99
    )

    for (thr in rfu_sweep_thresholds) {
      tkey <- as.character(as.integer(thr))
      if (tkey == "100") next
      cal_t <- calibrate_stored(stored$inds, l_sz, l_ch, ladd_thresh = thr)
      ev_t <- eval_ladders_harmonized(cal_t$ladders, key_to_idx)
      rfu_sweep_out[[tkey]][[slug]] <- list(
        n_files = length(files),
        n_pass_unified = ev_t$n_pass_unified,
        n_pass_native = ev_t$n_pass_corr99
      )
    }

    cat(sprintf(
      "  [Fragman calib] %-28s | n=%3d | parsed=%3d | unified@100=%3d (@50=%3d, @200=%3d) | LOO=%.3f bp | %.1f/s\n",
      slug, length(files), n_parsed, ev100$n_pass_unified,
      rfu_sweep_out[["50"]][[slug]]$n_pass_unified,
      rfu_sweep_out[["200"]][[slug]]$n_pass_unified,
      if (length(ev100$loo_vals) > 0) median(ev100$loo_vals) else NA_real_,
      length(files) / max(total_dt, 1e-6)
    ))
  }
}

# ---------------------------------------------------- 2. Banayo Pigs Fair Global 5-Fold CV
# Learn training bins strictly from Fragman's OWN score.markers() calls (zero custom peak-picking helper!)
run_fragman_pigs_cv <- function(pj, init_thresh, ladd_thresh, bin_hw, label_str) {
  l_sz <- as.numeric(unlist(pj$ladder_sizes))
  truth_map <- pj$truth
  t0_pigs <- proc.time()[["elapsed"]]
  n_traces_tot <- 0L
  n_cal_ok <- 0L
  cv_calls <- list()

  for (grp in pj$panel_groups) {
    pname <- grp$panel
    g_files <- unlist(grp$files)
    g_pigs <- unlist(grp$pig_ids)
    g_folds <- as.integer(unlist(grp$folds))
    n_traces_tot <- n_traces_tot + length(g_files)

    stored <- safe_store_inds(g_files, 4L)
    cal <- calibrate_stored(stored$inds, l_sz, 4L, ladd_thresh = ladd_thresh)
    key_to_pig <- setNames(g_pigs, stored$key_names)
    key_to_fold <- setNames(g_folds, stored$key_names)

    valid_keys <- character(0)
    for (nm in names(cal$ladders)) {
      da <- cal$ladders[[nm]]
      if (is.list(da) && !is.null(da$corr) && is.finite(da$corr) &&
          !is.null(da$pos) && length(da$pos) >= 6L) {
        if (da$corr >= 0.99) n_cal_ok <- n_cal_ok + 1L
        if (is_fragman_curve_monotonic(da$pos, da$wei)) {
          valid_keys <- c(valid_keys, nm)
        }
      }
    }

    for (fk in 0:4) {
      all_k <- intersect(names(stored$inds), valid_keys)
      test_keys <- all_k[key_to_fold[all_k] == fk]
      train_keys <- all_k[key_to_fold[all_k] != fk]
      train_pigs <- g_pigs[g_folds != fk]
      if (length(test_keys) == 0 || length(train_keys) == 0) next

      tr_inds <- stored$inds[train_keys]
      tr_ladd <- cal$ladders[train_keys]
      te_inds <- stored$inds[test_keys]
      te_ladd <- cal$ladders[test_keys]

      for (mk_meta in grp$markers_meta) {
        mname <- mk_meta$name
        ch <- as.integer(mk_meta$channel)

        # Strictly leak-free: allele catalogue & search window from train_pigs only
        train_als_set <- integer(0)
        for (pid in train_pigs) {
          tr_row <- truth_map[[pid]]
          if (is.null(tr_row) || is.null(tr_row[[mname]])) next
          tp <- sort(as.integer(unlist(tr_row[[mname]])))
          train_als_set <- c(train_als_set, tp[1], tp[2])
        }
        als_int <- sort(unique(train_als_set))
        if (length(als_int) == 0) next
        lo_tr <- min(als_int) - 8.0
        hi_tr <- max(als_int) + 8.0

        # Learn training bin centers using Fragman's OWN score.markers() stutter/calling engine!
        # Fine 0.05 bp grid with window=0.035 ensures every peak in [lo_tr, hi_tr] passes reals()
        # and homo.panel() with <=0.035 bp quantization while using Fragman's full stutter filter.
        assign("list.data.covarrubias", tr_ladd, envir = .GlobalEnv)
        dense_grid <- seq(lo_tr, hi_tr, by = 0.05)
        df_tr <- tryCatch({
          sc_tr <- NULL
          invisible(capture.output(
            sc_tr <- score.markers(
              my.inds = tr_inds,
              channel = ch,
              panel = dense_grid,
              shift = 0.8,
              ladder = l_sz,
              channel.ladder = 4L,
              ploidy = 2L,
              window = 0.035,
              init.thresh = init_thresh,
              method = "iter2",
              env = .GlobalEnv,
              plotting = FALSE
            )
          ))
          get.scores(sc_tr)
        }, error = function(e) NULL)

        obs_by_al <- list()
        if (!is.null(df_tr)) {
          for (rn in rownames(df_tr)) {
            pid <- unname(key_to_pig[[rn]])
            if (is.null(pid) || is.na(pid)) next
            tr_row <- truth_map[[pid]]
            if (is.null(tr_row) || is.null(tr_row[[mname]])) next
            tp <- sort(as.integer(unlist(tr_row[[mname]])))
            vals <- as.numeric(unlist(df_tr[rn, 1:2]))
            vals <- vals[is.finite(vals) & vals > 0]
            if (length(vals) == 0) next
            # Fragman repeats single-peak homozygotes as (v, v); recover distinct peak count
            if (length(vals) == 2L && abs(vals[1] - vals[2]) < 1e-6) {
              csz <- vals[1]
            } else {
              csz <- sort(vals)
            }
            if (tp[1] == tp[2] && length(csz) == 1L) {
              ak <- as.character(tp[1])
              obs_by_al[[ak]] <- c(obs_by_al[[ak]], csz[1])
            } else if (tp[1] != tp[2] && length(csz) == 2L) {
              ak1 <- as.character(tp[1]); ak2 <- as.character(tp[2])
              obs_by_al[[ak1]] <- c(obs_by_al[[ak1]], csz[1])
              obs_by_al[[ak2]] <- c(obs_by_al[[ak2]], csz[2])
            }
          }
        }

        xs <- numeric(0); ys <- numeric(0); med_map <- list()
        for (ak in names(obs_by_al)) {
          ai <- as.integer(ak)
          mv <- median(obs_by_al[[ak]])
          if (abs(mv - ai) <= 7.0) {
            med_map[[ak]] <- mv
            xs <- c(xs, as.numeric(ai))
            ys <- c(ys, mv)
          }
        }
        fit_ab <- robust_linear_fit(xs, ys)
        bins <- sapply(als_int, function(a) {
          ak <- as.character(a)
          if (!is.null(med_map[[ak]])) med_map[[ak]] else (fit_ab[2] + fit_ab[1] * a)
        })
        bin_names <- as.character(als_int)

        # Score held-out unseen test fold using Fragman::score.markers() with the learned bins
        assign("list.data.covarrubias", te_ladd, envir = .GlobalEnv)
        df_te <- tryCatch({
          sc_te <- NULL
          invisible(capture.output(
            sc_te <- score.markers(
              my.inds = te_inds,
              channel = ch,
              panel = bins,
              shift = 0.8,
              ladder = l_sz,
              channel.ladder = 4L,
              ploidy = 2L,
              window = bin_hw,
              init.thresh = init_thresh,
              method = "iter2",
              env = .GlobalEnv,
              plotting = FALSE
            )
          ))
          get.scores(sc_te)
        }, error = function(e) NULL)

        if (!is.null(df_te)) {
          for (rn in rownames(df_te)) {
            pid <- unname(key_to_pig[[rn]])
            if (is.null(pid) || is.na(pid)) next
            vals <- as.numeric(unlist(df_te[rn, 1:2]))
            als <- character(0)
            for (v in vals) {
              if (is.finite(v) && v > 0) {
                j <- which.min(abs(bins - v))
                if (abs(bins[j] - v) <= bin_hw + 0.05) {
                  als <- c(als, bin_names[j])
                }
              }
            }
            cv_calls[[paste0(pid, "||", mname)]] <- als
          }
        }
      }
    }
    cat(sprintf("  [Fragman pigs %s] panel %-4s | n=%3d traces done\n", label_str, pname, length(g_files)))
  }
  dt_pigs <- proc.time()[["elapsed"]] - t0_pigs
  cat(sprintf(
    "  [Fragman pigs %s] TOTAL %d traces in %.2fs (%.1f traces/s)\n",
    label_str, n_traces_tot, dt_pigs, n_traces_tot / max(dt_pigs, 1e-6)
  ))
  list(
    n_traces = n_traces_tot,
    n_cal_corr99 = n_cal_ok,
    wall_sec = round(dt_pigs, 2),
    traces_per_sec = round(n_traces_tot / max(dt_pigs, 1e-6), 1),
    cv_calls = cv_calls
  )
}

pigs_matched_out <- NULL
pigs_default_out <- NULL
if (!is.null(manifest$pigs_job)) {
  pigs_matched_out <- run_fragman_pigs_cv(manifest$pigs_job, init_thresh = 120, ladd_thresh = 100, bin_hw = 0.65, label_str = "matched_120RFU")
  pigs_default_out <- run_fragman_pigs_cv(manifest$pigs_job, init_thresh = 200, ladd_thresh = 200, bin_hw = 0.50, label_str = "documented_default_200RFU")
}

out_obj <- list(
  tool = "Fragman",
  version = as.character(packageVersion("Fragman")),
  r_version = R.version.string,
  calib_studies = calib_out,
  calib_rfu_sweep = rfu_sweep_out,
  calib_loo_overall = list(
    n_traces = length(all_loo),
    median_bp = if (length(all_loo) > 0) round(median(all_loo), 4) else NULL,
    iqr_bp = if (length(all_loo) > 0) round(as.numeric(IQR(all_loo)), 4) else NULL,
    p95_bp = if (length(all_loo) > 0) round(as.numeric(quantile(all_loo, 0.95)), 4) else NULL
  ),
  pigs_matched = pigs_matched_out,
  pigs_default = pigs_default_out
)

write_json(out_obj, output_path, auto_unbox = TRUE, pretty = TRUE)
cat("==> Wrote Fragman results to:", output_path, "\n")
