import pandas as pd

# 1. Load the CSV
input_file = "data/results_reprocessed_all_trials.csv"
output_file = "data/results_reprocessed_all_trials_cleaned.csv"
df = pd.read_csv(input_file)

target = 'MEP_amplitude'
threshold = 50

group_cols = ['subject', 'hemisphere', 'type', 'condition', 'muscle']

# 2. Remove MEPs below 50 microvolts
mask = df[target] >= threshold
removed = df[~mask]

# 3. Print how many and which trials were removed per combination
total_removed = len(removed)
for keys, group in removed.groupby(group_cols):
    combo = dict(zip(group_cols, keys))
    print(f"\nCombination {combo}")
    print(f"  {len(group)} trial(s) removed: {group[target].tolist()}")

# 4. Store the new DataFrame and export
df_clean = df[mask].reset_index(drop=True)
df_clean.to_csv(output_file, index=False)

print(f"\n=== Summary ===")
print(f"Original trials: {len(df)}")
print(f"Removed trials (< {threshold} µV): {total_removed}")
print(f"Remaining trials: {len(df_clean)}")
print(f"File saved to: {output_file}")