# Tarea Microeconometría (versión simplificada )
rm(list = ls())

# Paquetes
pkgs <- c("readr", "dplyr", "tibble", "ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# Leer datos 

df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# Homologar nombres (bueno especificamente attendance_rate = attendance_percentage)
df <- df %>% rename(attendance_rate = any_of("attendance_percentage"))

# Chequeo columnas necesarias
needed <- c(
  "exam_score", "study_hours_per_day", "sleep_hours",
  "social_media_hours", "exercise_frequency",
  "mental_health_rating", "attendance_rate"
)
missing <- setdiff(needed, names(df))
if (length(missing) > 0) stop(paste("Faltan columnas:", paste(missing, collapse = ", ")))

# Asegurar tipos numéricos
df <- df %>%
  mutate(across(all_of(needed), ~ suppressWarnings(as.numeric(.x))))

# Tabla descriptiva 
desc_num <- function(x) {
  x <- x[is.finite(x)]
  tibble(
    mean = mean(x),
    var  = var(x),
    sd   = sd(x),
    min  = min(x),
    max  = max(x)
  )
}

desc_table <- bind_rows(
  exam_score           = desc_num(df$exam_score),
  study_hours_per_day  = desc_num(df$study_hours_per_day),
  sleep_hours          = desc_num(df$sleep_hours),
  attendance_rate      = desc_num(df$attendance_rate),
  social_media_hours   = desc_num(df$social_media_hours),
  exercise_frequency   = desc_num(df$exercise_frequency),
  mental_health_rating = desc_num(df$mental_health_rating),
  .id = "variable"
)

desc_table

# Gender (generación de la variable female)
if ("gender" %in% names(df)) {
  gender_tab <- df %>%
    mutate(gender = as.factor(gender)) %>%
    count(gender, name = "n") %>%
    mutate(prop = n / sum(n))
  gender_tab
} else if ("female" %in% names(df)) {
  female_tab <- df %>%
    mutate(female = as.numeric(female)) %>%
    count(female, name = "n") %>%
    mutate(prop = n / sum(n))
  female_tab
  
  tibble(mean_female = mean(df$female, na.rm = TRUE))
}

# histograma exam_score 
ggplot(df, aes(x = exam_score)) +
  geom_histogram(bins = 30, na.rm = TRUE) +
  labs(title = "Histograma de exam_score", x = "exam_score", y = "Frecuencia")

# Bootstrap media exam_score
set.seed(123)

y <- df$exam_score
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

# Distribución bootstrap 
ggplot(data.frame(boot_means = boot_means), aes(x = boot_means)) +
  geom_histogram(bins = 30, na.rm = TRUE) +
  labs(
    title = "Distribución bootstrap de la media (exam_score)",
    x = "Media bootstrap",
    y = "Frecuencia"
  )
