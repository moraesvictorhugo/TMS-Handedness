import pandas as pd

# Load
df = pd.read_csv('data/results_reprocessed_all_trials_cleaned.csv')

# MEP normalization (by combination: subject and muscle)
df['MEP_norm_top3'] = df.groupby(['subject', 'muscle'])['MEP_amplitude'].transform(lambda x: x.abs() / x.abs().nlargest(3).mean())

# Groupping values
df_agg = df.groupby(['subject', 'muscle', 'hemisphere', 'condition', 'type'])['MEP_norm_top3'].mean().reset_index()

# Export
df_agg.to_csv('data/grouped_and_normalized_data_for_anova.csv', index=False)