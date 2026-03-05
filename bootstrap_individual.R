# Bootstrap de predicción individual 
rm(list = ls())

# Paquetes
pkgs <- c("readr","dplyr","ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Ruta 
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Homologar nombre de asistencia attendance_rate
df <- df %>% rename(attendance_rate = attendance_percentage)

# Filtrar (corto)
df_use <- df %>%
  filter(if_all(
    c(exam_score, study_hours_per_day, sleep_hours, attendance_rate),
    is.finite
  ))

n <- nrow(df_use)

# Modelo base
f0 <- exam_score ~ study_hours_per_day + sleep_hours + attendance_rate
m0 <- lm(f0, data = df_use)

x_star <- data.frame(
  study_hours_per_day = 6,
  sleep_hours = 7,
  attendance_rate = 70
)

pred_point <- as.numeric(predict(m0, newdata = x_star))

# Bootstrap
set.seed(123)
B <- 1000

pred_boot <- replicate(B, {
  db <- df_use[sample.int(n, size = n, replace = TRUE), ]
  fit_b <- lm(f0, data = db)
  as.numeric(predict(fit_b, newdata = x_star))
})

summary(pred_boot)

# Histograma 
p_hist <- ggplot(data.frame(pred = pred_boot), aes(x = pred)) +
  geom_histogram(bins = 30, color = "white") +
  geom_vline(xintercept = pred_point, linetype = "dashed", linewidth = 1) +
  labs(
    title = "Distribución bootstrap de la predicción (exam_score)",
    subtitle = "Línea punteada: predicción puntual (muestra original)",
    x = "Predicción bootstrap",
    y = "Frecuencia"
  ) +
  theme_minimal(base_size = 13)

p_hist

# IC 93% (percentil)
alpha <- 0.07
ci_93 <- quantile(pred_boot, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE)
round(ci_93, 4)