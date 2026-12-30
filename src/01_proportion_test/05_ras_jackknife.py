import numpy as np
import pandas as pd

blocks = pd.read_csv("data/proportion_out/f_blocks.csv")
results = pd.read_csv("data/proportion_out/results_proportion_testing.csv")

def compute_ras(selected_blocks):
    # Average the chromosomes, giving more weight to those with more sites
    ras_values = np.average(selected_blocks["f"], weights=selected_blocks["Nr_sites_nonmissing"], axis=0)
    return ras_values

def compute_ras_table(selected_blocks):
    # One row per reference and one column per population (A, B, T)
    grouped_blocks = selected_blocks.groupby(["pop_right1", "pop_left1"])
    ras_values = grouped_blocks.apply(compute_ras)
    ras_table = ras_values.unstack()
    return ras_table

def estimate_proportion(ras_table):
    # Slope through the origin
    source_difference = ras_table["A"] - ras_table["B"]
    target_difference = ras_table["T"] - ras_table["B"]
    numerator = np.sum(source_difference * target_difference, axis=0)
    denominator = np.sum(source_difference ** 2, axis=0)
    return numerator / denominator

for max_frequency in [0.025, 0.05, 0.10, 0.20]:
    frequency_blocks = blocks[blocks["max_freq"] == max_frequency]
    # Estimate with all chromosomes
    full_table = compute_ras_table(frequency_blocks)
    proportion_a = estimate_proportion(full_table)
    # Check that our average matches the one from RAStools
    frequency_results = results[results["max_freq"] == max_frequency]
    rastools_table = frequency_results.pivot(index="pop_right1", columns="pop_left1", values="f_value")
    if not np.allclose(full_table, rastools_table, rtol=0.001, atol=0):
        print("Warning: our RAS values differ from RAStools")
    # Leave one chromosome out each time
    jackknife_estimates = []
    for block_id in frequency_blocks["block_id"].unique():
        remaining_blocks = frequency_blocks[frequency_blocks["block_id"] != block_id]
        remaining_table = compute_ras_table(remaining_blocks)
        jackknife_estimate = estimate_proportion(remaining_table)
        jackknife_estimates.append(jackknife_estimate)
    # Jackknife formula for the standard error
    number_of_blocks = len(jackknife_estimates)
    jackknife_mean = np.mean(jackknife_estimates, axis=0)
    squared_differences = (np.array(jackknife_estimates) - jackknife_mean) ** 2
    sum_of_squares = np.sum(squared_differences, axis=0)
    variance = (number_of_blocks - 1) / number_of_blocks * sum_of_squares
    standard_error = np.sqrt(variance)

    print(f"Max frequency {max_frequency}: share of A = {proportion_a:.3f} +/- {standard_error:.3f}")