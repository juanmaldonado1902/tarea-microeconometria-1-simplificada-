# Soluciones Tarea 1 Microeconometría
# Creada por: Juan Pablo Maldonado
# Revisada y editada por: Arturo Aguilar

# Clean environment and workspace
rm(list = ls())

# Librerias
pkgs <- c("readr", "dplyr", "tibble", "ggplot2", "sandwich", "lmtest",
          "stargazer","tidyr","car")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Leer datos
df <- read_csv("student_habits_performance.csv")
df <- as.data.frame(df)

# Preparación común (generación de variables necesarias para la realización del código)
df_base <- df %>% rename(attendance_rate = attendance_percentage) %>%
  mutate(
    female = ifelse(tolower(gender) == "female", 1, 0),
    part_time = ifelse(tolower(part_time_job) == "yes", 1, 0),
    parental_master   = ifelse(tolower(parental_education_level) == "master", 1, 0),
    parental_bachelor = ifelse(tolower(parental_education_level) == "bachelor", 1, 0),
    exam_score_z  = as.numeric(scale(exam_score)),
    log_exam_score = ifelse(exam_score > 0, log(exam_score), NA_real_)
  )

# ====/// 4: Tabla descriptiva \\\=====

df_desc <- df_base %>% select(exam_score,study_hours_per_day,sleep_hours,attendance_rate,
                              female,social_media_hours,exercise_frequency,mental_health_rating)
stargazer(df_desc, type = "text", title="Estadisticas Descriptivas", digits=2, out="Tabla_preg4.tex")

# ====/// 5: Histograma de variable dependiente \\\=====

ggplot(df_base, aes(x = exam_score)) +
  geom_histogram(bins = 30, na.rm = TRUE) +
  labs(x = "exam_score", y = "Frecuencia") +
  theme_classic()
ggsave("Graf_p5.png",  width = 5.54, height = 4.95)


# ====/// 6: Scatterplot score vs hrs estudio \\\=====

ggplot(df_base, aes(y = exam_score, x = study_hours_per_day)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(x = "horas de estudio", y = "exam_score") +
  scale_y_continuous(breaks = seq(0, 100, by = 20),
                     limits = c(0,100)) +
  theme_classic()
ggsave("Graf_p6.png",  width = 5.54, height = 4.95)

# ====/// 7: Kernel NW Uniforme \\\=====

# Funcion para calcular el Nadaraya-Watson
nw_est <- function(x, y, xgrid, h, Kfun) {
  sapply(xgrid, function(x0) {
    w <- Kfun((x - x0) / h)
    sw <- sum(w)
    if (sw == 0) return(NA_real_)
    sum(w * y) / sw
  })
}

# Kernel uniforme
K_uniform <- function(u) 0.5 * (abs(u) <= 1)

# Preparacion de los datos
df_kernel <- df_base %>%
  filter(if_all(c(exam_score, study_hours_per_day), is.finite)) %>%
  select(exam_score, study_hours_per_day)

# Regresion lineal
lm_fit <- lm(exam_score ~ study_hours_per_day, data = df_kernel)
summary(lm_fit)$r.squared
summary(lm_fit)

# Valores para la estimacion
x <- df_kernel$study_hours_per_day
y <- df_kernel$exam_score
xgrid <- seq(min(x), max(x), by = 0.001)
h0 <- 0.4
nw_u_h04 <- nw_est(x, y, xgrid, h0, K_uniform)

# Creacion de base para la gráfica
ols_line <- data.frame(
  x = xgrid,
  yhat = as.numeric(predict(lm_fit, newdata = data.frame(study_hours_per_day = xgrid)))
)
df_q7 <- data.frame(x = xgrid, OLS = ols_line$yhat, NW = nw_u_h04)

# El siguiente comando produce una gráfica aproximada de
# NW que depende de la fineza del grid, ya que los espacios
# entre cada punto del grid los une con una linea recta
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q7, aes(x = x, y = OLS, color = "OLS"), linewidth = 1) +
  geom_line(data = df_q7, aes(x = x, y = NW, color = "NW"), linewidth = 1) +
  scale_color_manual(values = c("OLS" = "blue", "NW" = "green")) +
  labs(title = "NW (Uniforme, h=0.4) + OLS",
       x = "study_hours_per_day",
       y = "exam_score",
       color = "Lines") +
  theme_classic() +
  theme(legend.position = "bottom")
ggsave("Graf_p7.png",  width = 5.54, height = 4.95)


# ====/// 8: Kernel LL Uniforme \\\=====

# Funcion para calcular la reg lineal local
# Utilizo un WLS
ll_est <- function(x, y, xgrid, h, Kfun) {
  sapply(xgrid, function(x0) {
    w <- Kfun((x-x0)/ h)
    ll_fit <- lm(y~I(x-x0),weights = w)
    coef(ll_fit)[1]
    })
}

ll_u_h04 <- ll_est(x, y, xgrid, h0, K_uniform)
df_q8 <- data.frame(x = xgrid, OLS = ols_line$yhat, LL = ll_u_h04)

ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = df_q8, aes(x = x, y = OLS, color = "OLS"), linewidth = 1) +
  geom_line(data = df_q8, aes(x = x, y = LL, color = "LL"), linewidth = 1) +
  scale_color_manual(values = c("OLS" = "blue", "LL" = "orange")) +
  labs(title = "LL (Uniforme, h=0.4) + OLS",
       x = "study_hours_per_day",
       y = "exam_score",
       color = "Lines") +
  theme_classic() +
  theme(legend.position = "bottom")
ggsave("Graf_p8.png",  width = 5.54, height = 4.95)


# ====/// 9: Sensibilidad a bandwidth \\\=====

# Bandwidths
hs <- c(0.1, 0.4, 1.0)

# Creamos una base que itera sobre los diferentes bandwidths
nw_h_df <- do.call(rbind, lapply(hs, function(h) {
  data.frame(x = xgrid, 
             yhat = nw_est(x, y, xgrid, h, K_uniform), 
             h = paste0("h=", h))
  }))

# Grafica que une las diferentes estimaciones
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_h_df, aes(x = x, y = yhat, color = h), linewidth = 1) +
  labs(title = "NW (Uniforme,h={0.1, 0.4, 1.0})",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Bandwidths")) +
  theme_classic() +
  theme(legend.position = "bottom")
ggsave("Graf_p9.png",  width = 5.54, height = 4.95)


# ====/// 10: Sensibilidad a funciones kernel \\\=====

# Diferentes funciones kernel
K_tri     <- function(u) pmax(0, 1 - abs(u))
K_gauss   <- function(u) dnorm(u)

kernels <- list(Uniforme = K_uniform, Triangular = K_tri, Gaussiano = K_gauss)

# Creamos una base que itera sobre los diferentes kernels
nw_k_df <- do.call(rbind, lapply(names(kernels), function(kname) {
  data.frame(x = xgrid, 
             yhat = nw_est(x, y, xgrid, h0, kernels[[kname]]), 
             kernel = kname)
  }))

# Grafica que une las diferentes estimaciones
ggplot(df_kernel, aes(x = study_hours_per_day, y = exam_score)) +
  geom_point(alpha = 0.25) +
  geom_line(data = ols_line, aes(x = x, y = yhat), linewidth = 1) +
  geom_line(data = nw_k_df, aes(x = x, y = yhat, color = kernel), linewidth = 1) +
  labs(title = "NW (h=0.4): comparación de kernels",
       x = "study_hours_per_day", y = "exam_score") +
  guides(color = guide_legend(title = "Kernel")) +
  theme_classic() +
  theme(legend.position = "bottom")
ggsave("Graf_p10.png",  width = 5.54, height = 4.95)


# ====/// 11: Calculo de la R2 kernel y distintos bw \\\=====

# Funcion para calcular manualmente R2
R2_from_yhat <- function(y, yhat) {
  sse <- sum((y - yhat)^2)
  sst <- sum((y - mean(y))^2)
  1 - (sse / sst)
}

# Establecer grupos para calculo de R2
combo <- expand.grid(kernel = names(kernels), h = hs, stringsAsFactors = FALSE)

# Esta funcion permitiria calcular para NW y LL
calc_R2 <- function(kname, hval, method = c("NW","LL")) {
  method <- match.arg(method)
  Kfun <- kernels[[kname]]
  yhat <- if (method == "NW") nw_est(x, y, xgrid = x, h = hval, Kfun = Kfun) else ll_est(x, y, xgrid = x, h = hval, Kfun = Kfun)
  R2_from_yhat(y, yhat)
}


combo$R2_NW <- mapply(calc_R2, combo$kernel, combo$h, MoreArgs = list(method="NW"))

# Create the output in LaTex
R2_kernel <- pivot_wider(combo,names_from=h,values_from=R2_NW)
stargazer(as.data.frame(R2_kernel),summary=FALSE,type = "latex", title="Calculo R2", digits=4, out="Tabla_preg11.tex")


# ====/// 12: Tabla de OLS \\\=====

m1 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_rate, data = df_base)
se1 <- sqrt(diag(vcovHC(m1,type="HC1")))

m2 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_rate + age, data = df_base)
se2 <- sqrt(diag(vcovHC(m2,type="HC1")))

m3 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_rate +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_base)
se3 <- sqrt(diag(vcovHC(m3,type="HC1")))

m4 <- lm(exam_score_z ~ study_hours_per_day + social_media_hours + attendance_rate +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_base)
se4 <- sqrt(diag(vcovHC(m4,type="HC1")))

m5 <- lm(log(exam_score) ~ study_hours_per_day + social_media_hours + attendance_rate +
           age + female, data = df_base)
se5 <- sqrt(diag(vcovHC(m5,type="HC1")))

# ====/// 15: Test conjunto \\\=====

linearHypothesis(m3,c("parental_master=0","parental_bachelor=0"),white.adjust="hc1")


# ====/// 16: Interacciones \\\=====

m6 <- lm(exam_score_z ~ study_hours_per_day + social_media_hours + attendance_rate +
               age + female + study_hours_per_day:female +
               sleep_hours + parental_master + parental_bachelor, data = df_base)
se6 <- sqrt(diag(vcovHC(m6,type="HC1")))

stargazer(m1, m2, m3, m4, m5, m6, type="latex",
          dep.var.labels=c("score","score (Z)", "log(score)","score(Z)"), out="Tabla_p16.tex",
          se = list(se1,se2,se3,se4,se5,se6))

b_hombre <- 1.5*m6$coefficients['study_hours_per_day']
se_hombre <- 1.5*se6['study_hours_per_day']

(IC_hombres <- c(b_hombre - qnorm(0.95)*se_hombre,
                b_hombre + qnorm(0.95)*se_hombre))

b_mujer <- 1.5*(m6$coefficients['study_hours_per_day']+
                  m6$coefficients['study_hours_per_day:female'])
se_mujer <- 1.5*(sqrt(se6['study_hours_per_day']^2+
                        se6['study_hours_per_day:female']^2+
                        2*vcovHC(m6,type="HC1")['study_hours_per_day','study_hours_per_day:female']))

(IC_mujer <- c(b_mujer - qnorm(0.95)*se_mujer,
                 b_mujer + qnorm(0.95)*se_mujer))


b_dif <- 1.5*m6$coefficients['study_hours_per_day:female']
se_dif <- 1.5*se6['study_hours_per_day:female']

(IC_dif <- c(b_dif - qnorm(0.95)*se_dif,
                 b_dif + qnorm(0.95)*se_dif))

# ====/// 17: Partial-out \\\=====

m3 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_rate +
           age + female + sleep_hours + parental_master + parental_bachelor, data = df_base)

aux <- lm(study_hours_per_day ~ social_media_hours + attendance_rate +
            age + female + sleep_hours + parental_master + parental_bachelor, data = df_base)
df_base$resid_study <- residuals(aux)

m3_po <- lm(exam_score ~ resid_study, data = df_base)
summary(m3_po) 

c(beta_full = coef(m3)[["study_hours_per_day"]],
beta_po   = coef(m3_po)[["resid_study"]])

ggplot(df_base, aes(x = resid_study, y = exam_score)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  scale_y_continuous(breaks = seq(0, 100, by = 20),
                     limits = c(0,100)) +
  labs(x = "Residual de study_hours",
    y = "exam_score") +
  theme_classic() +
  theme(legend.position = "bottom")
ggsave("Graf_p17.png",  width = 5.54, height = 4.95)


# ====/// 18: FGLS \\\=====

se3_homo <- sqrt(diag(vcov(m3)))
se3_hetero  <- sqrt(diag(vcovHC(m3,type="HC1")))

df_base$resid3_sq  <- resid(m3)^2
aux_fgls <- lm(log(resid3_sq)~study_hours_per_day + social_media_hours + attendance_rate +
                 age + female + sleep_hours + parental_master + parental_bachelor, data = df_base)

df_base$h_X <- exp(fitted(aux_fgls))

x_vars <- c("exam_score","study_hours_per_day","social_media_hours","attendance_rate",
            "age","female","sleep_hours","parental_master","parental_bachelor")
df_base <- df_base %>% 
  mutate(across(all_of(x_vars),~ .x/sqrt(h_X),
                .names = "{.col}_tilde"))

m3_fgls <- lm(exam_score_tilde ~ study_hours_per_day_tilde + social_media_hours_tilde + 
                attendance_rate_tilde + age_tilde + female_tilde + 
                sleep_hours_tilde + parental_master_tilde + parental_bachelor_tilde ,
              data = df_base)
se_fgls <- sqrt(diag(vcov(m3_fgls)))

stargazer(m3, m3, m3_fgls, type="latex",out="Tabla_p18.tex",
          se = list(se3_homo,se3_hetero,se_fgls))

# ====/// 19: Bootstrap \\\=====

n <- nrow(df_base)
x_star <- data.frame(study_hours_per_day = 6, social_media_hours = 2, attendance_rate = 70)

set.seed(123)
B <- 1000
pred_boot <- replicate(B, {
  df_boot <- df_base[sample.int(n, size = n, replace = TRUE), ]
  xb_boot <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_rate, data = df_boot)
  as.numeric(predict(xb_boot, newdata = x_star))
  })

mean_boot <- mean(pred_boot)

ggplot(data.frame(pred = pred_boot), aes(x = pred)) +
  geom_histogram(bins = 30, color = "white") +
  geom_vline(xintercept = mean_boot, linetype = "dashed", linewidth = 1) +
  labs(
    title = "Distribución bootstrap de la predicción (exam_score)",
    x = "Predicción bootstrap",
    y = "Frecuencia"
  ) +
  theme_minimal()
ggsave("Graf_p19.png",  width = 5.54, height = 4.95)


alpha <- 0.07
ci_93 <- quantile(pred_boot, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE)
round(ci_93, 4)