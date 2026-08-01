# dependencies.R — não precisa rodar, serve de manifesto
library(readr)        # leitura de CSV
library(dplyr)        # manipulação de dados
library(lme4)         # modelos mistos
library(lmerTest)     # p-valores Satterthwaite para lme4
library(emmeans)      # médias marginais e post-hoc
library(performance)  # check_model() e diagnósticos
library(see)          # backend gráfico do performance
library(qqplotr)      # QQ-plots com bandas
library(ggplot2)      # gráficos
library(car)          # Levene test
library(DHARMa)       # resíduos simulados (opcional)
library(broom.mixed)  # tidy() para lmer