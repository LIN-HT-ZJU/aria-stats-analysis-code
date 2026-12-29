library(readr)
library(dplyr)
library(purrr)
library(pROC)
library(logistf)
library(tidyr)

# --- locate the project root (folder containing this script) ---
.script_dir <- function() {
  if (length(sys.frames()) > 0) {
    .ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
    if (!is.null(.ofile) && nzchar(.ofile)) {
      return(dirname(normalizePath(.ofile, winslash = "/")))
    }
  }
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  if (length(.file) == 1L && nzchar(.file)) {
    return(dirname(normalizePath(.file, winslash = "/")))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    .p <- rstudioapi::getSourceEditorContext()$path
    if (length(.p) == 1L && nzchar(.p)) {
      return(dirname(normalizePath(.p, winslash = "/")))
    }
  }
  normalizePath(getwd(), winslash = "/")
}
ROOT <- .script_dir()

DATA <- file.path(ROOT, "data", "data.csv")
OUT_ROOT <- file.path(ROOT, "out")
B <- 1000
SEED <- 20261208

if (!file.exists(DATA)) {
  stop("Input data not found: ", DATA,
       "\nPlease place the de-identified analysis dataset at data/data.csv (see README.md).",
       call. = FALSE)
}

# -----------------------------------------------------
auc_of <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, quiet = TRUE, direction = "<")))

calib_slope <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  co <- tryCatch(coef(logistf::logistf(y ~ lp, data = data.frame(y = y, lp = lp), pl = FALSE)),
                 error = function(e) c(NA, NA))
  as.numeric(co[2])
}

calib_int <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  co <- tryCatch(coef(logistf::logistf(y ~ lp, data = data.frame(y = y, lp = lp), pl = FALSE)),
                 error = function(e) c(NA, NA))
  as.numeric(co[1])
}

brier <- function(y, p) mean((p - y)^2)

hl_test <- function(y, p, g = 10) {
  br <- unique(quantile(p, probs = seq(0, 1, length.out = g + 1)))
  if (length(br) < 4) return(c(NA, NA, NA))
  grp <- cut(p, breaks = br, include.lowest = TRUE, labels = FALSE)
  tab <- tibble(g = grp, y = y, p = p) %>%
    group_by(g) %>% summarise(n = n(), o = sum(y), e = sum(p), .groups = "drop")
  chi <- sum((tab$o - tab$e)^2 / pmax(tab$e, 1e-8)) +
    sum(((tab$n - tab$o) - (tab$n - tab$e))^2 / pmax(tab$n - tab$e, 1e-8))
  df <- nrow(tab) - 2
  c(chi2 = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE))
}

# --------------------------------------------------
run_variant <- function(out_dir, apoe = FALSE, exc = FALSE, tag = "") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  d <- read_csv(DATA, show_col_types = FALSE)
  if (exc) d <- d %>% filter(CDR_gp != 2)
  keep <- c("NO", "ARIA01", "age", "sex", if (apoe) "APOE01",
            "SVDscore", "probCAA", "probCAAByCMB",
            if (exc) "CDR_gp", "CMB_lob_cut1", "CMB_lob_cut2")
  d <- d %>% select(any_of(unique(keep)))
  d <- d %>% select(-any_of("CDR_gp"))
  stopifnot(!anyNA(d))
  n <- nrow(d); y <- d$ARIA01

  base <- c("age", "sex", if (apoe) "APOE01")
  base_lab <- paste(base, collapse = " + ")
  MODELS <- list(
    f1 = list(rhs = base, label = base_lab),
    f2 = list(rhs = c(base, "SVDscore"), label = "+ SVDscore"),
    f3 = list(rhs = c(base, "probCAA"), label = "+ probCAA"),
    f4 = list(rhs = c(base, "probCAAByCMB"), label = "+ probCAAByCMB"),
    f5 = list(rhs = c(base, "CMB_lob_cut1"), label = "+ CMB_lob >= 1"),
    f6 = list(rhs = c(base, "CMB_lob_cut2"), label = "+ CMB_lob >= 2")
  )

  fit_one <- function(rhs, data = d) {
    logistf::logistf(as.formula(paste("ARIA01 ~", paste(rhs, collapse = " + "))),
                     data = data, pl = FALSE,
                     control = logistf::logistf.control(maxit = 100))
  }

  set.seed(SEED)
  res_auc <- list(); res_cal <- list(); roc_list <- list(); pred_list <- list()

  for (mid in names(MODELS)) {
    rhs <- MODELS[[mid]]$rhs
    m <- fit_one(rhs)
    p_app <- as.numeric(predict(m, type = "response"))
    roc_app <- pROC::roc(y, p_app, quiet = TRUE, direction = "<")
    ci <- as.numeric(pROC::ci.auc(roc_app, method = "delong"))
    k <- length(coef(m))

    app <- c(auc = auc_of(y, p_app), slope = calib_slope(y, p_app),
             int = calib_int(y, p_app), brier = brier(y, p_app))

    op <- matrix(NA_real_, nrow = B, ncol = 4,
                 dimnames = list(NULL, c("auc", "slope", "int", "brier")))
    for (b in seq_len(B)) {
      idx <- sample.int(n, n, replace = TRUE)
      mb <- tryCatch(fit_one(rhs, d[idx, ]), error = function(e) NULL)
      if (is.null(mb)) next
      p_o <- tryCatch(as.numeric(predict(mb, newdata = d, type = "response")), error = function(e) NULL)
      p_b <- tryCatch(as.numeric(predict(mb, newdata = d[idx, ], type = "response")), error = function(e) NULL)
      if (is.null(p_o) || is.null(p_b)) next
      op[b, "auc"]   <- auc_of(y[idx], p_b) - auc_of(y, p_o)
      op[b, "slope"] <- 1 - calib_slope(y, p_o)
      op[b, "int"]   <- 0 - calib_int(y, p_o)
      # Brier score: lower is better; optimism = Brier(bootstrap sample) - Brier(original sample)
      op[b, "brier"] <- brier(y[idx], p_b) - brier(y, p_o)
    }
    op <- op[stats::complete.cases(op), , drop = FALSE]

    corr <- c(
      auc   = unname(app["auc"]   - mean(op[, "auc"])),
      slope = unname(app["slope"] - mean(op[, "slope"])),
      int   = unname(app["int"]   - mean(op[, "int"])),
      brier = unname(app["brier"] - mean(op[, "brier"]))
    )
    corrected_draws <- cbind(
      auc   = app["auc"]   - op[, "auc"],
      slope = app["slope"] - op[, "slope"],
      int   = app["int"]   - op[, "int"],
      brier = app["brier"] - op[, "brier"]
    )
    cq <- apply(corrected_draws, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)

    h <- hl_test(y, p_app)

    res_auc[[mid]] <- tibble(
      model = mid, label = MODELS[[mid]]$label, params = k, n = n, events = sum(y),
      auc = app["auc"], auc_lo = ci[1], auc_hi = ci[3],
      optimism = mean(op[, "auc"]),
      auc_c = corr["auc"], auc_c_lo = cq[1, "auc"], auc_c_hi = cq[2, "auc"],
      hl_chi2 = h[1], hl_df = h[2], hl_p = h[3], b_iter = nrow(op)
    )
    res_cal[[mid]] <- tibble(
      model = mid, label = MODELS[[mid]]$label,
      slope = app["slope"], slope_c = corr["slope"],
      slope_c_lo = cq[1, "slope"], slope_c_hi = cq[2, "slope"],
      int = app["int"], int_c = corr["int"],
      int_c_lo = cq[1, "int"], int_c_hi = cq[2, "int"],
      brier = app["brier"], brier_c = corr["brier"],
      brier_c_lo = cq[1, "brier"], brier_c_hi = cq[2, "brier"]
    )
    roc_list[[mid]] <- roc_app
    pred_list[[mid]] <- p_app
    cat(sprintf("%s %s done: AUC %.3f (%.3f-%.3f), corrected %.3f\n",
                tag, mid, app["auc"], ci[1], ci[3], corr["auc"]))
  }

  auc_tab <- bind_rows(res_auc); cal_tab <- bind_rows(res_cal)

  pairs <- combn(names(MODELS), 2, simplify = FALSE)
  dl <- map_dfr(pairs, function(pr) {
    a <- pr[1]; b <- pr[2]
    tt <- pROC::roc.test(roc_list[[a]], roc_list[[b]], method = "delong")
    tibble(m1 = a, m2 = b, auc1 = as.numeric(auc(roc_list[[a]])),
           auc2 = as.numeric(auc(roc_list[[b]])),
           delta = auc2 - auc1, p = tt$p.value)
  })
  dl$p_holm <- p.adjust(dl$p, method = "holm")

  base_cmp <- auc_tab %>%
    transmute(model, label, auc, auc_c,
              delta_auc = auc - auc[model == "f1"],
              delta_auc_c = auc_c - auc_c[model == "f1"]) %>%
    left_join(dl %>% filter(m1 == "f1") %>% select(model = m2, p_vs_f1 = p, p_vs_f1_holm = p_holm),
              by = "model")

  write_csv(auc_tab, file.path(out_dir, "auc.csv"))
  write_csv(cal_tab, file.path(out_dir, "calibration.csv"))
  write_csv(dl, file.path(out_dir, "delong_pairwise.csv"))
  write_csv(base_cmp, file.path(out_dir, "auc_vs_base.csv"))

  preds <- data.frame(NO = d$NO, y = y)
  for (mid in names(MODELS)) preds[[paste0("p_", mid)]] <- pred_list[[mid]]
  write_csv(preds, file.path(out_dir, "preds.csv"))
  
}

run_variant(OUT_ROOT, apoe = TRUE, exc = FALSE, tag = "main")
