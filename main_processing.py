import pandas as pd
import matplotlib.pyplot as plt

# Forçar backend interativo (importante para algumas IDEs como VSCode/Jupyter)
plt.switch_backend('Qt5Agg')  # Opções: 'TkAgg', 'Qt5Agg', 'WXAgg'

# Carregar o CSV (ajuste o caminho do arquivo)
df = pd.read_csv("~/pCloudDrive/Archive/Professional/MS EEFD-UFRJ/Experimentos/Arquivos convertidos para análise/01/01_HD_C_0.csv", header=None)  # Se não houver cabeçalho

# Criar figura com dois subplots
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)

# Plotar Sinal 1 (Coluna 2)
ax1.plot(df.iloc[:, 0], df.iloc[:, 1], label='Sinal 1 (Coluna 2)', color='blue')
ax1.set_ylabel('Amplitude')
ax1.grid(True)
ax1.legend()

# Plotar Sinal 2 (Coluna 5)
ax2.plot(df.iloc[:, 0], df.iloc[:, 4], label='Sinal 2 (Coluna 5)', color='red')
ax2.set_xlabel('Tempo')
ax2.set_ylabel('Amplitude')
ax2.grid(True)
ax2.legend()

# Ajustar layout e exibir
plt.tight_layout()
plt.show(block=True)  # Garante que a janela fique aberta