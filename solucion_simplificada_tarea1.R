# Tarea Microeconometría (código simplificado)
rm(list = ls())

# Paquetes
pkgs <- c("readr", "dplyr", "tibble", "ggplot2", "sandwich", "lmtest")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Leer datos
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Homologar asistencia
df <- df %>% rename(attendance_rate = any_of("attendance_percentage"))

# Chequeo columnas
needed <- c(
  "exam_score", "study_hours_per_day", "sleep_hours",
  "social_media_hours", "exercise_frequency", "mental_health_rating",
  "attendance_rate", "age", "gender", "part_time_job", "parental_education_level"
)
missing <- setdiff(needed, names(df))
if (length(missing) > 0) stop(paste("Faltan columnas:", paste(missing, collapse = ", ")))

# Preparación común (generación de variables necesarias para la realización del código)
df_base <- df %>%
  mutate(
    female = ifelse(tolower(gender) == "female", 1, 0),
    part_time = ifelse(tolower(part_time_job) == "yes", 1, 0),
    parental_master   = ifelse(tolower(parental_education_level) == "master", 1, 0),
    parental_bachelor = ifelse(tolower(parental_education_level) == "bachelor", 1, 0),
    exam_score_z  = as.numeric(scale(exam_score)),
    log_exam_score = ifelse(exam_score > 0, log(exam_score), NA_real_)
  )


# Descriptivas + histograma + bootstrap media (esta parte ya no la incluimos al final ( bootstrap media))

needed_desc <- c(
  "exam_score","study_hours_per_day","sleep_hours","social_media_hours",
  "exercise_frequency","mental_health_rating","attendance_rate"
)

desc_num <- function(x) {
  x <- x[is.finite(x)]
  tibble(mean = mean(x), var = var(x), sd = sd(x), min = min(x), max = max(x))
}

desc_table <- bind_rows(
  exam_score           = desc_num(df_base$exam_score),
  study_hours_per_day  = desc_num(df_base$study_hours_per_day),
  sleep_hours          = desc_num(df_base$sleep_hours),
  attendance_rate      = desc_num(df_base$attendance_rate),
  social_media_hours   = desc_num(df_base$social_media_hours),
  exercise_frequency   = desc_num(df_base$exercise_frequency),
  mental_health_rating = desc_num(df_base$mental_health_rating),
  .id = "variable"
)
desc_table

if ("gender" %in% names(df_base)) {
  df_base %>%
    mutate(gender = as.factor(gender)) %>%
    count(gender, name = "n") %>%
    mutate(prop = n / sum(n))
} else if ("female" %in% names(df_base)) {
  (df_base %>%
     mutate(female = as.numeric(female)) %>%
     count(female, name = "n") %>%
     mutate(prop = n / sum(n)))
  tibble(mean_female = mean(df_base$female, na.rm = TRUE))
}

ggplot(df_base, aes(x = exam_score)) +
  geom_histogram(bins = 30, na.rm = TRUE) +
  labs(title = "Histograma de exam_score", x = "exam_score", y = "Frecuencia")

set.seed(123)
y <- df_base$exam_score
y <- y[is.finite(y)]
n <- length(y)
B <- 500
boot_means <- replicate(B, mean(sample(y, size = n, replace = TRUE)))

mu_hat  <- mean(y)
boot_se <- sd(boot_means)
ci_perc <- as.numeric(quantile(boot_means, probs = c(0.025, 0.975)))
ci_norm <- c(mu_hat - 1.96 * boot_se, mu_hat + 1.96 * boot_se)

bootstrap_summary <- list(
  n = n,
  mu_hat = mu_hat,
  boot_se = boot_se,
  CI_95_percentile = ci_perc,
  CI_95_normal = ci_norm
)
bootstrap_summary

ggplot(data.frame(boot_means = boot_means), aes(x = boot_means)) +
  geom_histogram(bins = 30, na.rm = TRUE) +
  labs(
    title = "Distribución bootstrap de la media (exam_score)",
    x = "Media bootstrap",
    y = "Frecuencia"
  )


# Kernel + OLS simple + NW/LL + R2 tabla

df_kernel <- df_base %>%
  filter(if_all(c(exam_score, study_hours_per_day), is.finite)) %>%
  transmute(exam_score, study_hours_per_day)

x <- df_kernel$study_hours_per_day
y <- df_kernel$exam_score

summary_info <- list(N = nrow(df_kernel), x_range = range(x), y_range = range(y))
summary_info

lm_fit <- lm(exam_score ~ study_hours_per_day, data = df_kernel)
summary(lm_fit)$r.squared
summary(lm_fit)

ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Horas de estudio y desempeño en examen",
       x = "Horas de estudio por día", y = "Exam score")

xgrid <- seq(min(x), max(x), length.out = 300)
ols_line <- data.frame(
  x = xgrid,
  yhat = as.numeric(predict(lm_fit, newdata = data.frame(study_hours_per_day = xgrid)))
)

K_uniform <- function(u) 0.5 * (abs(u) <= 1)
K_tri     <- function(u) pmax(0, 1 - abs(u))
K_gauss   <- function(u) dnorm(u)

kernels <- list(Uniforme = K_uniform, Triangular = K_tri, Gaussiano = K_gauss)

nw_est <- function(x, y, xgrid, h, Kfun) {
  sapply(xgrid, function(x0) {
    w <- Kfun((x - x0) / h)
    sw <- sum(w)
    if (sw == 0) return(NA_real_)
    sum(w * y) / sw
  })
}

ll_est <- function(x, y, xgrid, h, Kfun) {
  sapply(xgrid, function(x0) {
    u <- x - x0
    w <- Kfun(u / h)
    S0 <- sum(w); if (S0 == 0) return(NA_real_)
    S1 <- sum(w * u)
    S2 <- sum(w * u^2)
    T0 <- sum(w * y)
    T1 <- sum(w * u * y)
    denom <- (S0 * S2 - S1^2)
    if (denom == 0) return(NA_real_)
    (S2 * T0 - S1 * T1) / denom
  })
}

R2_from_yhat <- function(y, yhat) {
  ok <- is.finite(yhat) & is.finite(y)
  y_ok <- y[ok]; yhat_ok <- yhat[ok]
  sse <- sum((y_ok - yhat_ok)^2)
  sst <- sum((y_ok - mean(y_ok))^2)
  1 - sse / sst
}

h0 <- 0.4
nw_u_h04 <- nw_est(x, y, xgrid, h0, K_uniform)
df_q7 <- data.frame(x = xgrid, OLS = ols_line$yhat, NW = nw_u_h04)

ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q7, aes(x = x, y = OLS), linewidth = 1) +
  geom_line(data = df_q7, aes(x = x, y = NW),  linewidth = 1) +
  labs(title = "NW (Uniforme, h=0.4) + OLS", x = "study_hours_per_day", y = "exam_score")

ll_u_h04 <- ll_est(x, y, xgrid, h0, K_uniform)
df_q8 <- data.frame(x = xgrid, OLS = ols_line$yhat, LL = ll_u_h04)

ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q8, aes(x = x, y = OLS), linewidth = 1) +
  geom_line(data = df_q8, aes(x = x, y = LL),  linewidth = 1) +
  labs(title = "LL (Uniforme, h=0.4) + OLS", x = "study_hours_per_day", y = "exam_score")

hs <- c(0.1, 0.4, 1.0)

nw_h_df <- do.call(rbind, lapply(hs, function(h) {
  data.frame(x = xgrid, yhat = nw_est(x, y, xgrid, h, K_uniform), h = paste0("h=", h))
}))
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_h_df, aes(x = x, y = yhat, color = h), linewidth = 1) +
  labs(title = "NW (Uniforme): h=0.1,0.4,1.0 + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Bandwidth"))

ll_h_df <- do.call(rbind, lapply(hs, function(h) {
  data.frame(x = xgrid, yhat = ll_est(x, y, xgrid, h, K_uniform), h = paste0("h=", h))
}))
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = ll_h_df, aes(x = x, y = yhat, color = h), linewidth = 1) +
  labs(title = "LL (Uniforme): h=0.1,0.4,1.0 + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Bandwidth"))

nw_k_df <- do.call(rbind, lapply(names(kernels), function(kname) {
  data.frame(x = xgrid, yhat = nw_est(x, y, xgrid, h0, kernels[[kname]]), kernel = kname)
}))
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_k_df, aes(x = x, y = yhat, color = kernel), linewidth = 1) +
  labs(title = "NW (h=0.4): comparación de kernels + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Kernel"))

ll_k_df <- do.call(rbind, lapply(names(kernels), function(kname) {
  data.frame(x = xgrid, yhat = ll_est(x, y, xgrid, h0, kernels[[kname]]), kernel = kname)
}))
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = ll_k_df, aes(x = x, y = yhat, color = kernel), linewidth = 1) +
  labs(title = "LL (h=0.4): comparación de kernels + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Kernel"))

combo <- expand.grid(kernel = names(kernels), h = hs, stringsAsFactors = FALSE)
calc_R2 <- function(kname, hval, method = c("NW","LL")) {
  method <- match.arg(method)
  Kfun <- kernels[[kname]]
  yhat <- if (method == "NW") nw_est(x, y, xgrid = x, h = hval, Kfun = Kfun) else ll_est(x, y, xgrid = x, h = hval, Kfun = Kfun)
  R2_from_yhat(y, yhat)
}
tab_R2 <- combo
tab_R2$R2_NW <- mapply(calc_R2, tab_R2$kernel, tab_R2$h, MoreArgs = list(method="NW"))
tab_R2$R2_LL <- mapply(calc_R2, tab_R2$kernel, tab_R2$h, MoreArgs = list(method="LL"))

R2_ols <- summary(lm_fit)$r.squared
R2_ols
tab_R2

# z-score + modelos principales 

df_reg <- df_base %>%
  filter(if_all(
    c(exam_score, study_hours_per_day, social_media_hours, attendance_rate,
      attendance_rate, sleep_hours, age,
      exam_score_z, log_exam_score,
      female, part_time, parental_master, parental_bachelor),
    is.finite
  )) %>%
  rename(attendance_percentage = any_of("attendance_rate"))

summary(df_reg$exam_score_z)

lm_z <- lm(exam_score_z ~ study_hours_per_day, data = df_reg)
summary(lm_z)

ggplot(df_reg, aes(x = study_hours_per_day, y = exam_score_z)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "exam_score (z) vs study_hours_per_day",
       x = "study_hours_per_day", y = "exam_score (z-score)")

m1 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage, data = df_reg)
m2 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage + age, data = df_reg)
m3 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_reg)
m4 <- lm(exam_score_z ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_reg)
m5 <- lm(log_exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female, data = df_reg)

models <- list(`(1)` = m1, `(2)` = m2, `(3)` = m3, `(4)` = m4, `(5)` = m5)

get_robust <- function(mod) {
  V <- sandwich::vcovHC(mod, type = "HC1")
  b <- coef(mod)
  se <- sqrt(diag(V))
  alln <- union(names(b), names(se))
  b2  <- setNames(rep(NA_real_, length(alln)), alln); b2[names(b)] <- b
  se2 <- setNames(rep(NA_real_, length(alln)), alln); se2[names(se)] <- se
  list(b = b2, se = se2)
}
rob <- lapply(models, get_robust)

var_order <- c("study_hours_per_day","social_media_hours","attendance_percentage","age",
               "female","sleep_hours","parental_master","parental_bachelor","part_time","(Intercept)")

var_labels <- c(
  study_hours_per_day   = "study_hrs_pday",
  social_media_hours    = "social_media_hrs",
  attendance_percentage = "attendance_pct",
  age                   = "edad",
  female                = "female",
  sleep_hours           = "sleep_hrs",
  parental_master       = "parental_master",
  parental_bachelor     = "parental_bachelor",
  part_time             = "part_time",
  `(Intercept)`         = "constante"
)

fmt_cell <- function(beta, se) {
  if (!is.finite(beta) || !is.finite(se)) return("—")
  paste0(round(beta, 3), "\n(", round(se, 3), ")")
}

table_mat <- sapply(names(models), function(mn) {
  b  <- rob[[mn]]$b
  se <- rob[[mn]]$se
  sapply(var_order, function(v) fmt_cell(b[v], se[v]))
})

out <- data.frame(Variable = unname(var_labels[var_order]), table_mat, check.names = FALSE)
obs <- sapply(models, nobs)
r2  <- sapply(models, function(m) summary(m)$r.squared)

out2 <- rbind(
  out,
  data.frame(Variable = "Observations", t(as.data.frame(obs)), check.names = FALSE),
  data.frame(Variable = "R2", t(as.data.frame(round(r2, 3))), check.names = FALSE)
)
out2

# Prueba conjunta Wald robusta (master + bachelor)

V_HC1 <- sandwich::vcovHC(m3, type = "HC1")
wald_res <- lmtest::waldtest(m3, vcov = V_HC1, Terms = c("parental_master", "parental_bachelor"))
wald_res
list(F_stat = wald_res$F[2], p_value = wald_res$`Pr(>F)`[2])


# interaccion

# Modelos (son los mismos modelos)
m1 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage, data = df_reg)

m2 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage + age, data = df_reg)

m3_int <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
               age + female + study_hours_per_day:female +
               sleep_hours + parental_master + parental_bachelor, data = df_reg)

m4 <- lm(exam_score_z ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_reg)

m5 <- lm(log_exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female, data = df_reg)

models_int <- list(`(1)` = m1, `(2)` = m2, `(3)` = m3_int, `(4)` = m4, `(5)` = m5)

# Robust SE (HC1)
get_robust <- function(mod) {
  V <- sandwich::vcovHC(mod, type = "HC1")
  b <- coef(mod)
  se <- sqrt(diag(V))
  alln <- union(names(b), names(se))
  b2  <- setNames(rep(NA_real_, length(alln)), alln); b2[names(b)] <- b
  se2 <- setNames(rep(NA_real_, length(alln)), alln); se2[names(se)] <- se
  list(b = b2, se = se2)
}
rob <- lapply(models_int, get_robust)

# ordenar  (incluye la interacción)
var_order <- c(
  "study_hours_per_day",
  "study_hours_per_day:female",
  "social_media_hours",
  "attendance_percentage",
  "age",
  "female",
  "sleep_hours",
  "parental_master",
  "parental_bachelor",
  "(Intercept)"
)

var_labels <- c(
  study_hours_per_day        = "study_hrs_pday",
  `study_hours_per_day:female` = "study_hrs_pday × female",
  social_media_hours         = "social_media_hrs",
  attendance_percentage      = "attendance_pct",
  age                        = "edad",
  female                     = "female",
  sleep_hours                = "sleep_hours",
  parental_master            = "parental_master",
  parental_bachelor          = "parental_bachelor",
  `(Intercept)`              = "Intercept"
)

fmt_cell <- function(beta, se) {
  if (!is.finite(beta) || !is.finite(se)) return("—")
  paste0(round(beta, 3), "\n(", round(se, 3), ")")
}

table_mat <- sapply(names(models_int), function(mn) {
  b <- rob[[mn]]$b
  se <- rob[[mn]]$se
  sapply(var_order, function(v) fmt_cell(b[v], se[v]))
})

out <- data.frame(
  Variable = unname(var_labels[var_order]),
  table_mat,
  check.names = FALSE
)

obs <- sapply(models_int, nobs)
r2  <- sapply(models_int, function(m) summary(m)$r.squared)

cuadro2 <- rbind(
  out,
  data.frame(Variable = "Observations", t(as.data.frame(obs)), check.names = FALSE),
  data.frame(Variable = "R2", t(as.data.frame(round(r2, 3))), check.names = FALSE)
)

cuadro2

#Partial-out (FWL)

W <- ~ social_media_hours + attendance_percentage + age + female +
  sleep_hours + parental_master + parental_bachelor

full_mod <- lm(update(W, exam_score ~ study_hours_per_day + .), data = df_reg)
summary(full_mod)

y_res <- resid(lm(update(W, exam_score ~ .), data = df_reg))
x_res <- resid(lm(update(W, study_hours_per_day ~ .), data = df_reg))

po_mod <- lm(y_res ~ 0 + x_res)
summary(po_mod)

c(beta_full = coef(full_mod)[["study_hours_per_day"]],
  beta_po   = coef(po_mod)[["x_res"]])

ggplot(data.frame(x_res, y_res), aes(x = x_res, y = y_res)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "Partial-out (FWL): exam_score vs study_hours_per_day (residualizados)",
    x = "Residual de study_hours_per_day (controlando por W)",
    y = "Residual de exam_score (controlando por W)"
  )

# FGLS vs OLS 

include_interaction <- FALSE
f3 <- if (!include_interaction) {
  exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
    age + female + sleep_hours + parental_master + parental_bachelor
} else {
  exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
    age + female + study_hours_per_day:female +
    sleep_hours + parental_master + parental_bachelor
}

ols3 <- lm(f3, data = df_reg)
se_homo <- sqrt(diag(vcov(ols3)))
se_HC1  <- sqrt(diag(sandwich::vcovHC(ols3, type = "HC1")))

e_hat  <- resid(ols3)
log_e2 <- log(pmax(e_hat^2, 1e-12))
aux <- lm(update(f3, log_e2 ~ .), data = df_reg)
w_hat <- 1 / exp(predict(aux, newdata = df_reg))

fgls <- lm(f3, data = df_reg, weights = w_hat)
se_fgls <- sqrt(diag(vcov(fgls)))

fmt <- function(b,se){ if(!is.finite(b) || !is.finite(se)) "—" else paste0(round(b,3), "\n(", round(se,3), ")") }
b_ols <- coef(ols3); b_fg <- coef(fgls)
terms <- union(names(b_ols), names(b_fg))

get_vec <- function(x, alln){
  out <- setNames(rep(NA_real_, length(alln)), alln)
  out[names(x)] <- x
  out
}

tab <- data.frame(
  Variable = terms,
  `OLS (SE homo)` = sapply(terms, \(t) fmt(get_vec(b_ols, terms)[t], get_vec(se_homo, terms)[t])),
  `OLS (HC1)`     = sapply(terms, \(t) fmt(get_vec(b_ols, terms)[t], get_vec(se_HC1,  terms)[t])),
  `FGLS (WLS)`    = sapply(terms, \(t) fmt(get_vec(b_fg,  terms)[t], get_vec(se_fgls, terms)[t])),
  check.names = FALSE
)

tab2 <- rbind(
  tab,
  data.frame(Variable="Observations",
             `OLS (SE homo)`=nobs(ols3),
             `OLS (HC1)`=nobs(ols3),
             `FGLS (WLS)`=nobs(fgls),
             check.names = FALSE),
  data.frame(Variable="R2",
             `OLS (SE homo)`=round(summary(ols3)$r.squared,3),
             `OLS (HC1)`=round(summary(ols3)$r.squared,3),
             `FGLS (WLS)`=round(summary(fgls)$r.squared,3),
             check.names = FALSE)
)
tab2

df_plot <- df_reg %>%
  mutate(
    fitted_ols = fitted(ols3),
    resid_ols  = resid(ols3),
    sqrt_abs_resid = sqrt(abs(resid_ols)),
    fitted_fgls = fitted(fgls),
    resid_fgls  = resid(fgls)
  )

ggplot(df_plot, aes(x = fitted_ols, y = resid_ols)) +
  geom_point() +
  geom_hline(yintercept = 0) +
  labs(title = "OLS (3): Residuales vs Ajustados", x = "Ajustados (OLS)", y = "Residuales (OLS)")

ggplot(df_plot, aes(x = fitted_ols, y = sqrt_abs_resid)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "OLS (3): Scale-Location (√|resid| vs Ajustados)",
       x = "Ajustados (OLS)", y = "√|Residuales|")

ggplot(df_plot, aes(x = fitted_fgls, y = resid_fgls)) +
  geom_point() +
  geom_hline(yintercept = 0) +
  labs(title = "FGLS/WLS: Residuales vs Ajustados", x = "Ajustados (FGLS)", y = "Residuales (FGLS)")


# Bootstrap de predicción individual

df_use <- df_base %>%
  filter(if_all(c(exam_score, study_hours_per_day, sleep_hours, attendance_rate), is.finite))

n <- nrow(df_use)
f0 <- exam_score ~ study_hours_per_day + sleep_hours + attendance_rate
m0 <- lm(f0, data = df_use)

x_star <- data.frame(study_hours_per_day = 6, sleep_hours = 7, attendance_rate = 70)
pred_point <- as.numeric(predict(m0, newdata = x_star))

set.seed(123)
B <- 1000
pred_boot <- replicate(B, {
  db <- df_use[sample.int(n, size = n, replace = TRUE), ]
  fit_b <- lm(f0, data = db)
  as.numeric(predict(fit_b, newdata = x_star))
})

summary(pred_boot)

ggplot(data.frame(pred = pred_boot), aes(x = pred)) +
  geom_histogram(bins = 30, color = "white") +
  geom_vline(xintercept = pred_point, linetype = "dashed", linewidth = 1) +
  labs(
    title = "Distribución bootstrap de la predicción (exam_score)",
    subtitle = "Línea punteada: predicción puntual (muestra original)",
    x = "Predicción bootstrap",
    y = "Frecuencia"
  ) +
  theme_minimal(base_size = 13)

alpha <- 0.07
ci_93 <- quantile(pred_boot, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE)
round(ci_93, 4)