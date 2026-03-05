# zscore y los modelos principales de la tarea

rm(list = ls())

# Librerías
pkgs <- c("readr", "dplyr", "ggplot2", "sandwich")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Chequeo (esto se simplifica en la version final)
needed <- c(
  "exam_score", "study_hours_per_day", "social_media_hours",
  "attendance_percentage", "sleep_hours", "age",
  "gender", "part_time_job", "parental_education_level"
)
missing <- setdiff(needed, names(df))
if (length(missing) > 0) stop(paste("Faltan columnas:", paste(missing, collapse = ", ")))

# Preparar variables
df2 <- df %>%
  mutate(
    # Transformaciones
    exam_score_z  = as.numeric(scale(exam_score)),
    log_exam_score = ifelse(exam_score > 0, log(exam_score), NA_real_),
    
    # Dummies
    female = ifelse(tolower(gender) == "female", 1, 0),
    part_time = ifelse(tolower(part_time_job) == "yes", 1, 0),

    parental_master   = ifelse(tolower(parental_education_level) == "master", 1, 0),
    parental_bachelor = ifelse(tolower(parental_education_level) == "bachelor", 1, 0)
  ) %>%
  filter(if_all(
    c(exam_score, study_hours_per_day, social_media_hours,
      attendance_percentage, sleep_hours, age,
      exam_score_z, log_exam_score,
      female, part_time, parental_master, parental_bachelor),
    is.finite
  ))

# z-score: resumen + OLS + scatterplot con recta

summary(df2$exam_score_z)

lm_z <- lm(exam_score_z ~ study_hours_per_day, data = df2)
summary(lm_z)

ggplot(df2, aes(x = study_hours_per_day, y = exam_score_z)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "exam_score (z) vs study_hours_per_day",
    x = "study_hours_per_day",
    y = "exam_score (z-score)"
  )

#modelos

m1 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage,
         data = df2)

m2 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage + age,
         data = df2)

m3 <- lm(exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female + sleep_hours + parental_master + parental_bachelor,
         data = df2)

m4 <- lm(exam_score_z ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female + sleep_hours + parental_master + parental_bachelor,
         data = df2)

m5 <- lm(log_exam_score ~ study_hours_per_day + social_media_hours + attendance_percentage +
           age + female,
         data = df2)

models <- list(`(1)` = m1, `(2)` = m2, `(3)` = m3, `(4)` = m4, `(5)` = m5)


# Tabla en consola 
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

var_order <- c(
  "study_hours_per_day",
  "social_media_hours",
  "attendance_percentage",
  "age",
  "female",
  "sleep_hours",
  "parental_master",
  "parental_bachelor",
  "part_time",
  "(Intercept)"
)

var_labels <- c(
  study_hours_per_day    = "study_hrs_pday",
  social_media_hours     = "social_media_hrs",
  attendance_percentage  = "attendance_pct",
  age                    = "edad",
  female                 = "female",
  sleep_hours            = "sleep_hrs",
  parental_master        = "parental_master",
  parental_bachelor      = "parental_bachelor",
  part_time              = "part_time",
  `(Intercept)`          = "constante"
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

out <- data.frame(
  Variable = unname(var_labels[var_order]),
  table_mat,
  check.names = FALSE
)

obs <- sapply(models, nobs)
r2  <- sapply(models, function(m) summary(m)$r.squared)

out2 <- rbind(
  out,
  data.frame(Variable = "Observations", t(as.data.frame(obs)), check.names = FALSE),
  data.frame(Variable = "R2",           t(as.data.frame(round(r2, 3))), check.names = FALSE)
)

out2