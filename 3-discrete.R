library(sandwich)
library(readr)
library(dplyr)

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

DATA <- file.path(ROOT, "data", "data_discrete.csv")
OUT  <- file.path(ROOT, "out")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(DATA)) {
  stop("Input data not found: ", DATA,
       "\nPlease place the person-period dataset at data/data_discrete.csv (see README.md).",
       call. = FALSE)
}

d <- read_csv(DATA, show_col_types = FALSE)

d$NO    <- as.integer(d$NO)
d$CAA   <- factor(d$CAArank, levels = 0:2)
d$CMB   <- factor(d$CMB_lob_rank, levels = 0:2)
d$t     <- factor(d$t, levels = 1:3)
d$event <- as.integer(d$event)

COV <- "age + male + APOE01"
N_PERSON <- length(unique(d$NO))
EVENTS   <- sum(d$event)

# -----------------------------------------------------------

fit_one <- function(rhs, link, data = d) {
  f <- as.formula(paste("event ~", rhs))
  m <- glm(f, family = binomial(link = link), data = data)
  V <- vcovCL(m, cluster = ~ NO, type = "HC1")
  list(m = m, V = V)
}

coef_tab <- function(obj, exposure, est_name) {
  m <- obj$m; V <- obj$V
  b  <- coef(m); se <- sqrt(diag(V))
  keep <- !grepl("^t", names(b))          
  data.frame(
    term   = names(b)[keep],
    est    = exp(b[keep]),
    lo     = exp(b[keep] - qnorm(0.975) * se[keep]),
    hi     = exp(b[keep] + qnorm(0.975) * se[keep]),
    p      = 2 * pnorm(-abs(b[keep] / se[keep])),
    est_type = est_name,
    exposure = exposure,
    stringsAsFactors = FALSE
  )
}

wald_2df <- function(obj, idx) {
  b <- coef(obj$m)[idx]
  V <- obj$V[idx, idx, drop = FALSE]
  chi2 <- as.numeric(t(b) %*% solve(V) %*% b)
  data.frame(chi2 = chi2, df = length(idx), p = pchisq(chi2, length(idx), lower.tail = FALSE))
}

fit_stats <- function(obj, exposure, link) {
  m <- obj$m
  ll <- as.numeric(logLik(m))
  data.frame(
    exposure = exposure,
    link = link,
    n_rows = nobs(m),
    n_persons = N_PERSON,
    events = EVENTS,
    params = length(coef(m)),
    logLik = ll,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------ cloglog
m_caa_cc <- fit_one(paste("CAA + t +", COV), "cloglog")
m_cmb_cc <- fit_one(paste("CMB + t +", COV), "cloglog")


# 趋势（序数 1 df）
m_caa_tr <- fit_one(paste("CAArank + t +", COV), "cloglog")
m_cmb_tr <- fit_one(paste("CMB_lob_rank + t +", COV), "cloglog")


t_caa_cc <- coef_tab(m_caa_cc, "CAArank", "HR");          t_caa_cc$model <- "CAA-cloglog"
t_cmb_cc <- coef_tab(m_cmb_cc, "CMB_lob_rank", "HR");     t_cmb_cc$model <- "CMB-cloglog"

coefs <- rbind(t_caa_cc, t_cmb_cc)
coefs <- coefs[, c("model", "exposure", "term", "est_type", "est", "lo", "hi", "p")]

fits <- rbind(
  fit_stats(m_caa_cc, "CAArank", "cloglog"),
  fit_stats(m_cmb_cc, "CMB_lob_rank", "cloglog"),
  fit_stats(m_caa_tr, "CAArank (trend)", "cloglog"),
  fit_stats(m_cmb_tr, "CMB_lob_rank (trend)", "cloglog")
)

w1 <- wald_2df(m_caa_cc, grep("^CAA", names(coef(m_caa_cc$m))))
w2 <- wald_2df(m_cmb_cc, grep("^CMB", names(coef(m_cmb_cc$m))))

wald <- rbind(
  cbind(model = "CAA-cloglog", w1), cbind(model = "CMB-cloglog", w2))

#
t_tr1 <- coef_tab(m_caa_tr, "CAArank (trend)", "HR")
t_tr2 <- coef_tab(m_cmb_tr, "CMB_lob_rank (trend)", "HR")

t_tr1 <- t_tr1[grepl("^CAArank$", t_tr1$term), ]
t_tr2 <- t_tr2[grepl("^CMB_lob_rank$", t_tr2$term), ]

tr <- rbind(t_tr1, t_tr2)
tr$model <- c("CAA-cloglog", "CMB-cloglog")

# ---------------------------------------------------------------
alpha   <- coef(m_caa_cc$m)
age_mu  <- mean(d$age); male_mu <- mean(d$male); apoe_mu <- mean(d$APOE01)
base_cov <- alpha[["age"]] * age_mu + alpha[["male"]] * male_mu + alpha[["APOE01"]] * apoe_mu
a1 <- alpha[["(Intercept)"]] + base_cov
a2 <- a1 + alpha[["t2"]]
a3 <- a1 + alpha[["t3"]]
h  <- 1 - exp(-exp(c(a1, a2, a3)))

d$len <- as.numeric(d$length)
lt <- d %>% group_by(t) %>%
  summarise(len = first(len), at_risk = n(), events = sum(event), .groups = "drop")
lt$py <- lt$at_risk * lt$len
lt <- lt %>%
  mutate(alpha = c(a1, a2, a3),
         emp_rate_100pw = events / py * 100,
         crude = events / at_risk,
         hazard_model = h) %>%
  select(t, len, at_risk, events, py, crude, emp_rate_100pw, alpha, hazard_model)

# ---------------------------------------------------------------
draws_from <- function(obj, B = 2000, seed = 20261208) {
  set.seed(seed)
  MASS::mvrnorm(B, mu = coef(obj$m), Sigma = obj$V)
}


cov_design <- function(data) {
  model.matrix(~ age + male + APOE01, data = data)[, -1, drop = FALSE]
}

curve_for <- function(beta, data, exposure, level, tvals = c(1, 2, 3)) {
  X <- cov_design(data)
  covnames <- colnames(X)
  g  <- beta[covnames]
  b0 <- beta[["(Intercept)"]]
  bt <- c(0, beta[["t2"]], beta[["t3"]])
  bl <- if (level == 0) 0 else beta[[paste0(exposure, level)]]
  eta_cov <- as.numeric(X %*% g)
  out <- numeric(length(tvals))
  surv <- 1
  for (k in seq_along(tvals)) {
    eta <- b0 + bt[k] + bl + eta_cov
    hk  <- 1 - exp(-exp(eta))        
    surv <- surv * (1 - mean(hk))
    out[k] <- 1 - surv
  }
  out
}

curves <- list()
for (expo in c("CAA", "CMB")) {
  obj  <- if (expo == "CAA") m_caa_cc else m_cmb_cc
  beta <- coef(obj$m)
  B    <- draws_from(obj, B = 2000)
  for (lv in 0:2) {
    term <- paste0(expo, lv)
    point <- curve_for(beta, d, expo, lv)
    boot  <- t(apply(B, 1, function(bb) curve_for(bb, d, expo, lv)))
    curves[[paste(expo, lv)]] <- data.frame(
      exposure = expo, level = lv, t = 1:3,
      t_end = c(8, 12, 26),
      cuminc = point,
      lo = apply(boot, 2, quantile, 0.025, names = FALSE),
      hi = apply(boot, 2, quantile, 0.975, names = FALSE)
    )
  }
}
curves <- do.call(rbind, curves)

# --------------------------------------------------------------
write_csv(coefs,  file.path(OUT, "coef.csv"))
write_csv(fits,   file.path(OUT, "fit.csv"))
write_csv(wald,   file.path(OUT, "wald.csv"))
write_csv(tr,     file.path(OUT, "trend.csv"))
write_csv(lt,     file.path(OUT, "baseline_hazard.csv"))
write_csv(curves, file.path(OUT, "curves.csv"))
