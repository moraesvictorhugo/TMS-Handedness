import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np

# Load
df = pd.read_excel('data/average_data.ods', engine='odf')

# Drop unused column
df = df.drop(columns=['label'])

# MEP normalization
df['MEP_norm_max'] = df.groupby('subject')['amplitude (uV)'].transform(lambda x: x.abs() / x.abs().max())

# Convert MEP amplitude in Log Natural
# df['MEP_log'] = np.log(df['MEP_norm_max'])

# Filter by muscle
df_filtrado = df[df['muscle'] == 'FCP']
df_filtrado = df[df['Ângulo do punho'] == 'TN45']

# Boxplot
sns.boxplot(data=df_filtrado, x='hemisphere', y='MEP_norm_max')
plt.show()