library(readr)
library(dplyr)
library(purrr)
library(tibble)
library(logistf)
library(car)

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

df <- read_csv(DATA, show_col_types = FALSE) %>%
  mutate(
    y        = as.integer(ARIA01),
    CAArank  = factor(CAArank, levels = c(0, 1, 2)),
    lobrank  = factor(CMB_lob_rank, levels = c(0, 1, 2))
  ) %>%
  filter(!is.na(y))
  # filter(!is.na(y), CDR_gp != 2)


ALLVARS <- c("y", "age", "sex", "APOE01", "hypertension", "diabetes",
             "hyperlipidemia", "smoking", "PVWM", "DWM", "BGPVS", "CSOPVS",
             "lacune", "CMB_NUM", "CMB_lob", "CMB_deep", "CMB_inf",
             "SVDscore", "CAArank", "lobrank")
miss <- colSums(is.na(df[ALLVARS]))
if (any(miss > 0)) {
  warning("complete-case: ",
          paste(names(miss)[miss > 0], miss[miss > 0], sep = "=", collapse = ", "))
}

LAB <- c(
  age            = "Age at first infusion, per year",
  sex            = "Male sex",
  APOE01         = "APOE ε4 carrier",
  hypertension   = "Hypertension",
  diabetes       = "Diabetes",
  hyperlipidemia = "Hyperlipidemia",
  smoking        = "Smoking (former or current)",
  PVWM           = "PV-WMH grade (Fazekas)",
  DWM            = "D-WMH grade (Fazekas)",
  BGPVS          = "BG-PVS grade",
  CSOPVS         = "CSO-PVS grade",
  lacune         = "Lacunes, n",
  CMB_NUM        = "CMB, total count",
  CMB_lob        = "Lobar CMB, count",
  CMB_deep       = "Deep CMB, count",
  CMB_inf        = "Infratentorial CMB, count",
  SVDscore       = "SVD summary score",
  CAArank1       = "Possible CAA (vs none)",
  CAArank2       = "Probable CAA (vs none)",
  lobrank1       = "1 lobar CMB (vs 0)",
  lobrank2       = ">=2 lobar CMB (vs 0)"
)

# --------------models--
MODELS <- list(
  M1   = y ~ age + sex + APOE01 + hypertension + diabetes + hyperlipidemia + smoking,
  M2   = y ~ age + sex + APOE01 + PVWM + DWM + BGPVS + CSOPVS + lacune + CMB_NUM,
  M3   = y ~ age + sex + APOE01 + CMB_lob + CMB_deep + CMB_inf,
  M4   = y ~ age + sex + APOE01 + SVDscore,
  M5   = y ~ age + sex + APOE01 + CAArank,
  M6   = y ~ age + sex + APOE01 + lobrank
)

# ---- VIF check----
for (nm in names(MODELS)) {
  m_vif <- glm(MODELS[[nm]], data = df, family = binomial())
  cat("\n==== VIF:", nm, "====\n")
  print(car::vif(m_vif))
}

# logistic：OR + Wald CI + profile CI + Wald p
tidy_mle <- function(m, model) {
  s  <- summary(m)$coefficients
  ci_w <- suppressMessages(confint.default(m))   # Wald
  ci_p <- tryCatch(suppressMessages(confint(m)),  # profile likelihood
                   error = function(e) ci_w)
  tibble(
    model        = model,
    term         = rownames(s),
    OR           = exp(s[, 1]),
    OR_lo        = exp(ci_w[, 1]),
    OR_hi        = exp(ci_w[, 2]),
    p            = s[, 4],
    OR_lo_prof   = exp(ci_p[, 1]),
    OR_hi_prof   = exp(ci_p[, 2])
  ) %>% filter(term != "(Intercept)")
}

# Firth logistic
tidy_firth <- function(m, model) {
  s <- summary(m)
  tibble(
    model = model,
    term  = names(s$coefficients),
    OR    = exp(s$coefficients),
    OR_lo = exp(s$ci.lower),
    OR_hi = exp(s$ci.upper),
    p     = s$prob
  ) %>% filter(term != "(Intercept)")
}



# ----------------------------------
res_mle <- bind_rows(map2(MODELS, names(MODELS), function(f, nm) {
  m <- glm(f, data = df, family = binomial())
  tidy_mle(m, nm)
}))

res_firth <- bind_rows(map2(MODELS, names(MODELS), function(f, nm) {
  m <- logistf(f, data = df, control = logistf.control(maxit = 500))
  tidy_firth(m, nm)
}))

# ------------------------------------------
add_label <- function(x) {
  x %>% mutate(label = if_else(term %in% names(LAB), LAB[term], term),
               cell  = sprintf("%.2f (%.2f–%.2f)", OR, OR_lo, OR_hi),
               p_txt = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

res_mle   <- add_label(res_mle)
res_firth <- add_label(res_firth)

# ----------------------------------------------------------------
write_csv(res_mle,   file.path(OUT, "coef_mle.csv"))
write_csv(res_firth, file.path(OUT, "coef_firth.csv"))
