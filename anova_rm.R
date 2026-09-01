library(ez)

# Load data
df <- read.csv('data/grouped_and_normalized_data_for_anova.csv')

# RM-ANOVA for each muscle
for (m in unique(df$muscle)) {
  cat('\n=====', m, '=====\n')
  data <- df[df$muscle == m, ]
  print(ezANOVA(
    data = data,
    dv = MEP_norm_top3,
    wid = subject,
    within = .(hemisphere, condition, posture),
    detailed = TRUE
  ))
}