# partial out
rm(list = ls())

# Paquetes
pkgs <- c("readr","dplyr","ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Leer 
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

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
      sleep_hours, age, female, part_time, parental_master, parental_bachelor),
    is.finite
  ))

# Fórmula de controles W 
W <- ~ social_media_hours + attendance_percentage + age + female +
  sleep_hours + parental_master + parental_bachelor

# Modelo completo 
full_mod <- lm(update(W, exam_score ~ study_hours_per_day + .), data = df2)
summary(full_mod)

# Partial-out (FWL)
y_res <- resid(lm(update(W, exam_score ~ .), data = df2))
x_res <- resid(lm(update(W, study_hours_per_day ~ .), data = df2))

po_mod <- lm(y_res ~ 0 + x_res)
summary(po_mod)

# Chequeo de coincidencia
c(
  beta_full = coef(full_mod)[["study_hours_per_day"]],
  beta_po   = coef(po_mod)[["x_res"]]
)

# Scatterplot residualizado + recta
ggplot(data.frame(x_res, y_res), aes(x = x_res, y = y_res)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "Partial-out (FWL): exam_score vs study_hours_per_day (residualizados)",
    x = "Residual de study_hours_per_day (controlando por W)",
    y = "Residual de exam_score (controlando por W)"
  )