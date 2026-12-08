#!/usr/bin/env Rscript
# Fair, reproducible head-to-head worker for Fragman (R/CRAN, Covarrubias-Pazaran et al., 2016).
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

compute_fragman_loo <- function(pos, wei) {
  n <- length(pos)
  if (n < 8 || length(wei) != n) return(numeric(0))
  if (any(!is.finite(pos)) || any(!is.finite(wei)) || any(diff(pos) <= 0)) return(numeric(0))
  errs <- numeric(0)
  for (i in 2:(n - 1)) {
    x_tr <- pos[-i]
    y_tr <- wei[-i]
    df_tr <- data.frame(x = x_tr, y = y_tr)
    pred <- tryCatch({
      mod <- lm(y ~ I(x) + I(x^2) + I(x^3) + I(x^4) + I(x^5), data = df_tr)
      as.numeric(predict(mod, newdata = data.frame(x = pos[i])))
    }, error = function(e) NA_real_)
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

safe_store_and_calibrate <- function(file_paths, n_channels, ladder_sizes, ladder_ch, ladd_thresh = 100) {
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

  if (length(inds) == 0) {
    dt <- proc.time()[["elapsed"]] - t0
    return(list(inds = list(), ladders = list(), key_names = key_names, elapsed = dt))
  }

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
  list(inds = inds, ladders = ladders, key_names = key_names, elapsed = dt)
}

# ---------------------------------------------------- 1. Multi-study calibration
calib_out <- list()
all_loo <- numeric(0)
if (!is.null(manifest$calib_studies)) {
  for (st in manifest$calib_studies) {
    slug <- st$slug
    files <- unlist(st$files)
    n_ch <- as.integer(st$n_channels)
    l_ch <- as.integer(st$ladder_channel)
    l_sz <- as.numeric(unlist(st$ladder_sizes))

    res <- safe_store_and_calibrate(files, n_ch, l_sz, l_ch, ladd_thresh = 100)
    key_to_idx <- setNames(seq_along(files), res$key_names)
    n_parsed <- length(res$inds)
    n_pass99 <- 0L
    n_pass95 <- 0L
    n_pass_unified <- 0L
    st_loo <- numeric(0)
    loo_by_idx <- list()
    corrs <- numeric(0)

    for (nm in names(res$ladders)) {
      da <- res$ladders[[nm]]
      if (is.list(da) && !is.null(da$corr) && is.finite(da$corr) &&
          !is.null(da$pos) && length(da$pos) == length(da$wei) &&
          length(da$pos) >= 6 && all(diff(da$pos) > 0) && all(diff(da$wei) > 0)) {
        corrs <- c(corrs, da$corr)
        if (da$corr >= 0.95) n_pass95 <- n_pass95 + 1L
        errs <- compute_fragman_loo(da$pos, da$wei)
        med_e <- if (length(errs) > 0) median(errs) else NA_real_
        if (is.finite(med_e) && med_e <= 1.0) {
          n_pass_unified <- n_pass_unified + 1L
        }
        if (da$corr >= 0.99) {
          n_pass99 <- n_pass99 + 1L
          if (is.finite(med_e)) {
            st_loo <- c(st_loo, med_e)
            all_loo <- c(all_loo, med_e)
            idx_i <- unname(key_to_idx[[nm]])
            if (!is.na(idx_i)) loo_by_idx[[as.character(idx_i - 1L)]] <- round(med_e, 5)
          }
        }
      }
    }

    calib_out[[slug]] <- list(
      n_files = length(files),
      n_parsed = n_parsed,
      n_pass_corr99 = n_pass99,
      n_pass_corr95 = n_pass95,
      n_pass_unified = n_pass_unified,
      median_corr = if (length(corrs) > 0) round(median(corrs), 5) else 0.0,
      loo_median_bp = if (length(st_loo) > 0) round(median(st_loo), 4) else NULL,
      loo_p95_bp = if (length(st_loo) > 0) round(as.numeric(quantile(st_loo, 0.95)), 4) else NULL,
      loo_by_idx = loo_by_idx,
      wall_sec = round(res$elapsed, 2),
      traces_per_sec = round(length(files) / max(res$elapsed, 1e-6), 1)
    )
    cat(sprintf("  [Fragman calib] %-28s | n=%3d | parsed=%3d | corr>=0.99:%3d | unified:%3d | LOO=%.3f bp | %.1f/s\n",
        slug, length(files), n_parsed, n_pass99, n_pass_unified,
        if (length(st_loo) > 0) median(st_loo) else NA_real_,
        length(files) / max(res$elapsed, 1e-6)))
  }
}

# ---------------------------------------------------- 1B. Independent 50-trace ladder ground truth
gt50_out <- list()
if (!is.null(manifest$gt50_groups)) {
  for (grp in manifest$gt50_groups) {
    slug <- grp$study
    files <- unlist(grp$files)
    ids <- unlist(grp$ids)
    n_ch <- as.integer(grp$n_channels)
    l_ch <- as.integer(grp$ladder_channel)
    l_sz <- as.numeric(unlist(grp$ladder_sizes))
    res <- safe_store_and_calibrate(files, n_ch, l_sz, l_ch, ladd_thresh = 100)
    for (i in seq_along(ids)) {
      kn <- res$key_names[i]
      da <- res$ladders[[kn]]
      if (is.list(da) && !is.null(da$pos) && !is.null(da$wei) &&
          length(da$pos) == length(da$wei) && length(da$pos) >= 4 &&
          !is.null(da$corr) && is.finite(da$corr) && da$corr >= 0.95) {
        gt50_out[[ids[i]]] <- list(
          scans = as.numeric(da$pos),
          sizes = as.numeric(da$wei),
          corr = as.numeric(da$corr)
        )
      } else {
        gt50_out[[ids[i]]] <- list(scans = numeric(0), sizes = numeric(0), corr = 0.0)
      }
    }
  }
}

# ---------------------------------------------------- 2. Florida Turtles 2016 (37 x 7)
turtles_out <- NULL
if (!is.null(manifest$turtles_job)) {
  tj <- manifest$turtles_job
  sids <- unlist(tj$sample_ids)
  files <- unlist(tj$files)
  l_sz <- as.numeric(unlist(tj$ladder_sizes))

  t0_all <- proc.time()[["elapsed"]]
  res <- safe_store_and_calibrate(files, 5L, l_sz, 5L, ladd_thresh = 100)
  key_to_sid <- setNames(sids, res$key_names)
  assign("list.data.covarrubias", res$ladders, envir = .GlobalEnv)

  score_turtle_tier <- function(marker_panels) {
    calls_map <- list()
    for (mk in marker_panels) {
      mname <- mk$name
      ch <- as.integer(mk$channel)
      bins <- as.numeric(unlist(mk$bins))
      bin_names <- as.character(unlist(mk$bin_names))
      df <- tryCatch({
        sc <- NULL
        invisible(capture.output(
          sc <- score.markers(
            my.inds = res$inds,
            channel = ch,
            panel = bins,
            shift = 0.8,
            ladder = l_sz,
            channel.ladder = 5L,
            ploidy = 2L,
            window = 1.0,
            init.thresh = 150,
            method = "iter2",
            env = .GlobalEnv,
            plotting = FALSE
          )
        ))
        get.scores(sc)
      }, error = function(e) NULL)
      if (!is.null(df)) {
        for (rn in rownames(df)) {
          sid <- unname(key_to_sid[[rn]])
          if (is.null(sid) || is.na(sid)) next
          vals <- as.numeric(unlist(df[rn, 1:2]))
          als <- character(0)
          for (v in vals) {
            if (is.finite(v) && v > 0) {
              j <- which.min(abs(bins - v))
              if (abs(bins[j] - v) <= 1.2) {
                als <- c(als, bin_names[j])
              }
            }
          }
          if (is.null(calls_map[[sid]])) calls_map[[sid]] <- list()
          calls_map[[sid]][[mname]] <- als
        }
      }
    }
    calls_map
  }

  tier1_calls <- score_turtle_tier(tj$markers)

  # Fair unsupervised per-marker median shift using Fragman's own calibrated peaks (zero truth labels)
  shifted_markers <- list()
  for (mk in tj$markers) {
    ch <- as.integer(mk$channel)
    lo <- as.numeric(mk$min_bp)
    hi <- as.numeric(mk$max_bp)
    bins <- as.numeric(unlist(mk$bins))
    obs_bps <- numeric(0)
    for (nm in names(res$inds)) {
      da <- res$ladders[[nm]]
      if (!is.list(da) || is.null(da$pos) || length(da$pos) < 6) next
      mod <- tryCatch(lm(wei ~ I(pos) + I(pos^2) + I(pos^3) + I(pos^4) + I(pos^5), data = da), error = function(e) NULL)
      if (is.null(mod)) next
      pks <- big.peaks.col(res$inds[[nm]][, ch], tre = 150)
      if (length(pks$pos) == 0) next
      bps <- as.numeric(predict(mod, newdata = data.frame(pos = pks$pos)))
      inw <- which(is.finite(bps) & bps >= (lo - 3.0) & bps <= (hi + 3.0))
      if (length(inw) == 0) next
      ord <- inw[order(pks$hei[inw], decreasing = TRUE)]
      top <- ord[seq_len(min(2L, length(ord)))]
      obs_bps <- c(obs_bps, bps[top])
    }
    diffs <- numeric(0)
    for (ob in obs_bps) {
      d <- ob - bins[which.min(abs(bins - ob))]
      if (abs(d) <= 2.6) diffs <- c(diffs, d)
    }
    sh <- if (length(diffs) >= 3) median(diffs) else 0.0
    mk2 <- mk
    mk2$bins <- as.list(bins + sh)
    shifted_markers[[length(shifted_markers) + 1L]] <- mk2
  }
  tier2_calls <- score_turtle_tier(shifted_markers)
  dt_all <- proc.time()[["elapsed"]] - t0_all

  turtles_out <- list(
    n_samples = length(res$inds),
    wall_sec = round(dt_all, 2),
    tier1_calls = tier1_calls,
    tier2_shifted_calls = tier2_calls
  )
  cat(sprintf("  [Fragman turtles] scored %d samples (t1=%d, t2=%d) in %.2fs\n",
      length(res$inds), length(tier1_calls), length(tier2_calls), dt_all))
}

# ---------------------------------------------------- 3. Banayo Pigs Self-Calibrated 5-Fold CV
pigs_out <- NULL
if (!is.null(manifest$pigs_job)) {
  pj <- manifest$pigs_job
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

    res <- safe_store_and_calibrate(g_files, 4L, l_sz, 4L, ladd_thresh = 100)
    key_to_pig <- setNames(g_pigs, res$key_names)
    key_to_fold <- setNames(g_folds, res$key_names)

    # Pre-fit Fragman's own 5th-order polynomial models once per trace to build self-calibrated training bins
    models_by_key <- list()
    for (nm in names(res$ladders)) {
      da <- res$ladders[[nm]]
      if (is.list(da) && !is.null(da$corr) && is.finite(da$corr) && !is.null(da$pos) && length(da$pos) >= 6) {
        if (da$corr >= 0.99) n_cal_ok <- n_cal_ok + 1L
        models_by_key[[nm]] <- tryCatch(
          lm(wei ~ I(pos) + I(pos^2) + I(pos^3) + I(pos^4) + I(pos^5), data = da),
          error = function(e) NULL
        )
      }
    }

    # For each marker channel, extract Fragman's own raw calibrated peaks per sample (bounds applied per-fold from train_pigs only)
    raw_peaks_by_ch <- list()
    for (ch_i in 1:3) {
      ch_key <- as.character(ch_i)
      pk_map <- list()
      for (nm in names(res$inds)) {
        mod <- models_by_key[[nm]]
        if (is.null(mod)) next
        pks <- big.peaks.col(res$inds[[nm]][, ch_i], tre = 120)
        if (length(pks$pos) == 0) next
        bps <- as.numeric(predict(mod, newdata = data.frame(pos = pks$pos)))
        ok_bp <- which(is.finite(bps) & bps >= 50 & bps <= 450)
        if (length(ok_bp) == 0) next
        pk_map[[unname(key_to_pig[[nm]])]] <- list(bp = bps[ok_bp], hei = pks$hei[ok_bp])
      }
      raw_peaks_by_ch[[ch_key]] <- pk_map
    }

    # Strict 5-fold CV: calibrate Fragman's OWN empirical kit bins on 4 training folds, score held-out fold blindly!
    for (fk in 0:4) {
      test_keys <- names(res$inds)[key_to_fold[names(res$inds)] == fk]
      train_pigs <- g_pigs[g_folds != fk]
      if (length(test_keys) == 0) next
      sub_inds <- res$inds[test_keys]
      sub_ladd <- res$ladders[test_keys]
      assign("list.data.covarrubias", sub_ladd, envir = .GlobalEnv)

      for (mk_meta in grp$markers_meta) {
        mname <- mk_meta$name
        ch <- as.integer(mk_meta$channel)
        pk_ch <- raw_peaks_by_ch[[as.character(ch)]]

        # Strictly leak-free: build allele catalogue, search window, AND empirical bin centers ONLY from train_pigs!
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

        obs_by_al <- list()
        for (pid in train_pigs) {
          tr_row <- truth_map[[pid]]
          if (is.null(tr_row) || is.null(tr_row[[mname]])) next
          tp <- sort(as.integer(unlist(tr_row[[mname]])))
          pobj <- pk_ch[[pid]]
          if (is.null(pobj)) next
          inw <- which(pobj$bp >= lo_tr & pobj$bp <= hi_tr)
          if (length(inw) == 0) next
          ord <- inw[order(pobj$hei[inw], decreasing = TRUE)]
          hmax <- pobj$hei[ord[1]]
          kept <- numeric(0)
          for (idx_p in ord) {
            if (pobj$hei[idx_p] < 0.25 * hmax) break
            bp_v <- pobj$bp[idx_p]
            if (length(kept) == 0 || all(abs(kept - bp_v) >= 1.5)) {
              kept <- c(kept, bp_v)
              if (length(kept) >= 2L) break
            }
          }
          csz <- sort(kept)
          if (length(csz) == 0) next
          if (tp[1] == tp[2] && length(csz) == 1L) {
            ak <- as.character(tp[1])
            obs_by_al[[ak]] <- c(obs_by_al[[ak]], csz[1])
          } else if (tp[1] != tp[2] && length(csz) == 2L) {
            ak1 <- as.character(tp[1]); ak2 <- as.character(tp[2])
            obs_by_al[[ak1]] <- c(obs_by_al[[ak1]], csz[1])
            obs_by_al[[ak2]] <- c(obs_by_al[[ak2]], csz[2])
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

        df <- tryCatch({
          sc <- NULL
          invisible(capture.output(
            sc <- score.markers(
              my.inds = sub_inds,
              channel = ch,
              panel = bins,
              shift = 0.8,
              ladder = l_sz,
              channel.ladder = 4L,
              ploidy = 2L,
              window = 0.65,
              init.thresh = 120,
              method = "iter2",
              env = .GlobalEnv,
              plotting = FALSE
            )
          ))
          get.scores(sc)
        }, error = function(e) NULL)
        if (!is.null(df)) {
          for (rn in rownames(df)) {
            pid <- unname(key_to_pig[[rn]])
            if (is.null(pid) || is.na(pid)) next
            vals <- as.numeric(unlist(df[rn, 1:2]))
            als <- character(0)
            for (v in vals) {
              if (is.finite(v) && v > 0) {
                j <- which.min(abs(bins - v))
                if (abs(bins[j] - v) <= 0.85) {
                  als <- c(als, bin_names[j])
                }
              }
            }
            cv_calls[[paste0(pid, "||", mname)]] <- als
          }
        }
      }
    }
    cat(sprintf("  [Fragman pigs] panel %-8s | n=%3d traces done\n", pname, length(g_files)))
  }
  dt_pigs <- proc.time()[["elapsed"]] - t0_pigs
  pigs_out <- list(
    n_traces = n_traces_tot,
    n_cal_corr99 = n_cal_ok,
    wall_sec = round(dt_pigs, 2),
    traces_per_sec = round(n_traces_tot / max(dt_pigs, 1e-6), 1),
    cv_calls = cv_calls
  )
  cat(sprintf("  [Fragman pigs] TOTAL %d traces in %.2fs (%.1f traces/s)\n",
      n_traces_tot, dt_pigs, n_traces_tot / max(dt_pigs, 1e-6)))
}

out_obj <- list(
  tool = "Fragman",
  version = as.character(packageVersion("Fragman")),
  r_version = R.version.string,
  calib_studies = calib_out,
  calib_loo_overall = list(
    n_traces = length(all_loo),
    median_bp = if (length(all_loo) > 0) round(median(all_loo), 4) else NULL,
    iqr_bp = if (length(all_loo) > 0) round(as.numeric(IQR(all_loo)), 4) else NULL,
    p95_bp = if (length(all_loo) > 0) round(as.numeric(quantile(all_loo, 0.95)), 4) else NULL
  ),
  gt50_ladders = gt50_out,
  turtles = turtles_out,
  pigs = pigs_out
)

write_json(out_obj, output_path, auto_unbox = TRUE, pretty = TRUE)
cat("==> Wrote Fragman results to:", output_path, "\n")
