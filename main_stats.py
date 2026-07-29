import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np

# Load
df = pd.read_excel('data/average_data.ods', engine='odf')

# Drop unused column
df = df.drop(columns=['label'])

# Filter condition
df = df[df['condition'] == 'CC']
df = df[df['Ângulo do punho'] == 'TP45']

# MEP normalization (by combination: subject and muscle)
df['MEP_norm_max'] = df.groupby(['subject', 'muscle'])['amplitude (uV)'].transform(lambda x: x.abs() / x.abs().mean())

# Agrupar posturas
df_agg = df.groupby(['subject', 'muscle', 'hemisphere'])['MEP_norm_max'].mean().reset_index()

# Convert MEP amplitude in Log Natural
# df['MEP_log'] = np.log(df['MEP_norm_max'])

# # Filter by muscle
# df_filtrado = df[df['muscle'] == 'FRC']
# df_filtrado = df[df['condition'] == 'CC']
# # df_filtrado = df[df['Ângulo do punho'] == 'TN45']

# # Boxplot
# sns.boxplot(data=df_filtrado, x='hemisphere', y='MEP_norm_max')
# plt.show()

# Boxplot por músculo e hemisfério
plt.figure(figsize=(8, 5))
sns.boxplot(data=df_agg, x='muscle', y='MEP_norm_max', hue='hemisphere')
plt.title('MEP normalizado por músculo e hemisfério')
plt.ylabel('MEP normalizado')
plt.xlabel('Músculo')
plt.legend(title='Hemisfério')
plt.tight_layout()
plt.show()

# PARECE EXISTIR ALGUM EFEITO DE LATERALIDADE, INVESTIGAR MELHOR COMO SEPARAR O DADO/NORMALIZAR PARA DESTACAR ESTE EFEITO
# TESTAR UMA ANOVA - HE parece apresentar MEPs maiores