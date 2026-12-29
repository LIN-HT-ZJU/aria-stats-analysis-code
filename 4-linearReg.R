library(readr)
library(dplyr)
library(tidyr)
library(broom)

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
OUT  <- file.path(ROOT, "out")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(DATA)) {
  stop("Input data not found: ", DATA,
       "\nPlease place the de-identified analysis dataset at data/data.csv (see README.md).",
       call. = FALSE)
}

df <- read_csv(DATA, show_col_types = FALSE)

BASE <- c("age", "sex", "APOE01")
M1   <- c("hypertension", "diabetes", "hyperlipidemia", "smoking", BASE)
M2   <- c("PVWM", "DWM", "BGPVS", "CSOPVS", "lacune", "CMB_NUM", BASE)
M1B  <- c(M1, "SUVR_V0")
M2B  <- c(M2, "SUVR_V0")

LAB <- c(
  age = "Age at first infusion, per year",
  sex = "Male sex",
  APOE01 = "APOE ε4 carrier",
  hypertension = "Hypertension",
  diabetes = "Diabetes",
  hyperlipidemia = "Hyperlipidemia",
  smoking = "Smoking (former or current)",
  PVWM = "PV-WMH grade (Fazekas)",
  DWM = "D-WMH grade (Fazekas)",
  BGPVS = "BG-PVS grade",
  CSOPVS = "CSO-PVS grade",
  lacune = "Lacunes, n",
  CMB_NUM = "CMB, total count",
  SUVR_V0 = "Baseline cortical SUVR"
)

SPECS <- list(
  list(id = "diff_M1",  y = "SUVR_diff",         x = M1,  lab = "ΔSUVR · SUVR Model 1"),
  list(id = "diff_M2",  y = "SUVR_diff",         x = M2,  lab = "ΔSUVR · SUVR Model 2"),
  list(id = "diff_M1b", y = "SUVR_diff",         x = M1B, lab = "ΔSUVR · Model 1 + baseline SUVR"),
  list(id = "diff_M2b", y = "SUVR_diff",         x = M2B, lab = "ΔSUVR · Model 2 + baseline SUVR"),
  list(id = "pct_M1",   y = "SUVR_diff_percent", x = M1,  lab = "ΔSUVR% · SUVR Model 1"),
  list(id = "pct_M2",   y = "SUVR_diff_percent", x = M2,  lab = "ΔSUVR% · SUVR Model 2")
)

vif_one <- function(d, xs) {
  out <- sapply(xs, function(v) {
    others <- setdiff(xs, v)
    f <- as.formula(paste(v, "~", paste(others, collapse = " + ")))
    r2 <- summary(lm(f, data = d))$r.squared
    1 / (1 - r2)
  })
  tibble(term = xs, vif = as.numeric(out))
}

run_one <- function(sp) {
  vars <- c(sp$y, sp$x)
  d <- df %>% select(all_of(vars)) %>% drop_na()
  f <- as.formula(paste(sp$y, "~", paste(sp$x, collapse = " + ")))
  m <- lm(f, data = d)
  s <- summary(m)
  sy <- sd(d[[sp$y]])

  td <- tidy(m) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      sd_x     = sapply(term, function(t) sd(d[[t]])),
      beta_std = estimate * sd_x / sy,
      model    = sp$id,
      model_lab = sp$lab,
      outcome  = sp$y,
      n        = nrow(d)
    ) %>%
    select(model, model_lab, outcome, term, beta = estimate, se = std.error,
           t = statistic, p = p.value, beta_std, n)

  fs <- s$fstatistic
  stats <- tibble(
    model = sp$id, model_lab = sp$lab, outcome = sp$y,
    n = nrow(d), params = length(sp$x),
    r2 = s$r.squared, adj_r2 = s$adj.r.squared,
    F = unname(fs[1]), df1 = unname(fs[2]), df2 = unname(fs[3]),
    p_F = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)),
    AIC = AIC(m), BIC = BIC(m),
    resid_sd = s$sigma,
    max_vif = max(vif_one(d, sp$x)$vif)
  )

  vif <- vif_one(d, sp$x) %>% mutate(model = sp$id, .before = 1)
  list(coef = td, stats = stats, vif = vif)
}

res <- lapply(SPECS, run_one)
coefs <- bind_rows(lapply(res, `[[`, "coef"))
stats <- bind_rows(lapply(res, `[[`, "stats"))
vifs  <- bind_rows(lapply(res, `[[`, "vif"))

write_csv(coefs, file.path(OUT, "coef_lm.csv"))
write_csv(stats, file.path(OUT, "model_stats.csv"))
write_csv(vifs,  file.path(OUT, "vif.csv"))
