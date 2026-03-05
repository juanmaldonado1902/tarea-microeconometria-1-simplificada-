
# prueba conjunta 
rm(list = ls())

# paquetes
pkgs <- c("readr", "dplyr", "sandwich", "lmtest")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

# ruta
df <- read_csv("student_habits_performance_dummies1.csv", show_col_types = FALSE)

# preparar 
df2 <- df %>%
  mutate(
    female = ifelse(tolower(gender) == "female", 1, 0),
    parental_master   = ifelse(tolower(parental_education_level) == "master", 1, 0),
    parental_bachelor = ifelse(tolower(parental_education_level) == "bachelor", 1, 0)
  ) %>%
  filter(if_all(
    c(exam_score, study_hours_per_day, social_media_hours, attendance_percentage,
      sleep_hours, age, female, parental_master, parental_bachelor),
    is.finite
  ))

# especificación (3)
m3 <- lm(
  exam_score ~ study_hours_per_day + social_media_hours +
    attendance_percentage + age + female + sleep_hours +
    parental_master + parental_bachelor,
  data = df2
)
summary(m3)

# prueba conjunta Wald robusta (HC1)
V_HC1 <- sandwich::vcovHC(m3, type = "HC1")

wald_res <- lmtest::waldtest(
  m3,
  vcov = V_HC1,
  Terms = c("parental_master", "parental_bachelor")
)
wald_res
# mostrar como objeto
list(
  F_stat = wald_res$F[2],
  p_value = wald_res$`Pr(>F)`[2]
)