# FGLS

rm(list = ls())

# Paquetes
pkgs <- c("readr","dplyr","ggplot2","sandwich","lmtest")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if(length(to_install)>0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Ruta 
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Chequeo
needed <- c("exam_score","study_hours_per_day","social_media_hours",
            "attendance_percentage","sleep_hours","age","gender",
            "part_time_job","parental_education_level")
miss <- setdiff(needed, names(df))
if(length(miss)>0) stop(paste("Faltan columnas:", paste(miss, collapse=", ")))

# Preparar
df2 <- df %>%
  mutate(
    female = ifelse(tolower(gender) == "female", 1, 0),
    part_time = ifelse(tolower(part_time_job) == "yes", 1, 0),
    parental_master   = ifelse(tolower(parental_education_level) == "master", 1, 0),
    parental_bachelor = ifelse(tolower(parental_education_level) == "bachelor", 1, 0)
  ) %>%
  filter(if_all(
    c(exam_score, study_hours_per_day, social_media_hours, attendance_percentage,
      sleep_hours, age, female, parental_master, parental_bachelor),
    is.finite
  ))

# Especificación (3) 
include_interaction <- FALSE

f3 <- if (!include_interaction) {
  exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
    age + female + sleep_hours + parental_master + parental_bachelor
} else {
  exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
    age + female + study_hours_per_day:female +
    sleep_hours + parental_master + parental_bachelor
}


# OLS + SE homo + SE robustos HC1

ols3 <- lm(f3, data = df2)

se_homo <- sqrt(diag(vcov(ols3)))
se_HC1  <- sqrt(diag(sandwich::vcovHC(ols3, type = "HC1")))


# FGLS (WLS)

e_hat  <- resid(ols3)
log_e2 <- log(pmax(e_hat^2, 1e-12))             

aux <- lm(update(f3, log_e2 ~ .), data = df2)    
w_hat <- 1 / exp(predict(aux, newdata = df2))    

fgls <- lm(f3, data = df2, weights = w_hat)
se_fgls <- sqrt(diag(vcov(fgls)))                

# Tabla comparativa 

fmt <- function(b, se){
  if(!is.finite(b) || !is.finite(se)) return("—")
  paste0(round(b,3), "\n(", round(se,3), ")")
}

b_ols  <- coef(ols3);  b_fg <- coef(fgls)
terms  <- union(names(b_ols), names(b_fg))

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
  data.frame(
    Variable="Observations",
    `OLS (SE homo)`=nobs(ols3),
    `OLS (HC1)`=nobs(ols3),
    `FGLS (WLS)`=nobs(fgls),
    check.names = FALSE
  ),
  data.frame(
    Variable="R2",
    `OLS (SE homo)`=round(summary(ols3)$r.squared, 3),
    `OLS (HC1)`=round(summary(ols3)$r.squared, 3),
    `FGLS (WLS)`=round(summary(fgls)$r.squared, 3),
    check.names = FALSE
  )
)

tab2

# Gráficas (residuales)

df_plot <- df2 %>%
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