# Kernel (versión simplificada)
rm(list = ls())

# Paquetes 
pkgs <- c("readr", "dplyr", "ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Leer datos 
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Limpiar
df2 <- df %>%
  transmute(
    exam_score = suppressWarnings(as.numeric(exam_score)),
    study_hours_per_day = suppressWarnings(as.numeric(study_hours_per_day))
  ) %>%
  filter(is.finite(exam_score), is.finite(study_hours_per_day))

x <- df2$study_hours_per_day
y <- df2$exam_score

# Resumen rápido
summary_info <- list(
  N = nrow(df2),
  x_range = range(x),
  y_range = range(y)
)
summary_info

# OLS referencia
lm_fit <- lm(exam_score ~ study_hours_per_day, data = df2)
summary(lm_fit)$r.squared
summary(lm_fit)

# Grid suave
xgrid <- seq(min(x), max(x), length.out = 300)
ols_line <- data.frame(
  x = xgrid,
  yhat = as.numeric(predict(lm_fit, newdata = data.frame(study_hours_per_day = xgrid)))
)

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "Horas de estudio y desempeño en examen",
    x = "Horas de estudio por día",
    y = "Exam score"
  )
# Kernels
K_uniform <- function(u) 0.5 * (abs(u) <= 1)
K_tri     <- function(u) pmax(0, 1 - abs(u))
K_gauss   <- function(u) dnorm(u)

kernels <- list(
  Uniforme   = K_uniform,
  Triangular = K_tri,
  Gaussiano  = K_gauss
)

# Estimadores: NW y LL 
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

# NW uniforme h=0.4 + OLS
h0 <- 0.4
nw_u_h04 <- nw_est(x, y, xgrid, h0, K_uniform)

df_q7 <- data.frame(x = xgrid, OLS = ols_line$yhat, NW = nw_u_h04)

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q7, aes(x = x, y = OLS), linewidth = 1) +
  geom_line(data = df_q7, aes(x = x, y = NW),  linewidth = 1) +
  labs(title = "NW (Uniforme, h=0.4) + OLS", x = "study_hours_per_day", y = "exam_score")

#  LL uniforme h=0.4 + OLS 
ll_u_h04 <- ll_est(x, y, xgrid, h0, K_uniform)

df_q8 <- data.frame(x = xgrid, OLS = ols_line$yhat, LL = ll_u_h04)

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q8, aes(x = x, y = OLS), linewidth = 1) +
  geom_line(data = df_q8, aes(x = x, y = LL),  linewidth = 1) +
  labs(title = "LL (Uniforme, h=0.4) + OLS", x = "study_hours_per_day", y = "exam_score")

# cambiar h (Uniforme) 
hs <- c(0.1, 0.4, 1.0)

# NW por h
nw_h_df <- do.call(rbind, lapply(hs, function(h) {
  data.frame(x = xgrid, yhat = nw_est(x, y, xgrid, h, K_uniform), h = paste0("h=", h))
}))

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_h_df, aes(x = x, y = yhat, color = h), linewidth = 1) +
  labs(title = "NW (Uniforme): h=0.1,0.4,1.0 + OLS", x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Bandwidth"))

# LL por h
ll_h_df <- do.call(rbind, lapply(hs, function(h) {
  data.frame(x = xgrid, yhat = ll_est(x, y, xgrid, h, K_uniform), h = paste0("h=", h))
}))

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = ll_h_df, aes(x = x, y = yhat, color = h), linewidth = 1) +
  labs(title = "LL (Uniforme): h=0.1,0.4,1.0 + OLS", x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Bandwidth"))

# comparar kernels (h=0.4)

# NW por kernel
nw_k_df <- do.call(rbind, lapply(names(kernels), function(kname) {
  data.frame(
    x = xgrid,
    yhat = nw_est(x, y, xgrid, h0, kernels[[kname]]),
    kernel = kname
  )
}))

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_k_df, aes(x = x, y = yhat, color = kernel), linewidth = 1) +
  labs(title = "NW (h=0.4): comparación de kernels + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Kernel"))

# LL por kernel
ll_k_df <- do.call(rbind, lapply(names(kernels), function(kname) {
  data.frame(
    x = xgrid,
    yhat = ll_est(x, y, xgrid, h0, kernels[[kname]]),
    kernel = kname
  )
}))

ggplot(df2, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = ll_k_df, aes(x = x, y = yhat, color = kernel), linewidth = 1) +
  labs(title = "LL (h=0.4): comparación de kernels + OLS",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Kernel"))

# Tabla R2 (kernel x h) 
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

# imprimir tabla 
R2_ols <- summary(lm_fit)$r.squared
R2_ols
tab_R2
