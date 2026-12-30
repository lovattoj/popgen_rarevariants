import numpy as np

base_folder = "data/proportion_out"
reference_names = ["R1", "R2", "R3", "R4"]
population_names = ["OUT", "A", "B", "T", "R1", "R2", "R3", "R4"]

# Allele frequencies = derived counts / total counts
frequencies = {}
for population_name in population_names:
    counts = np.loadtxt(f"{base_folder}/count/{population_name}.frac.txt")
    derived_counts = counts[:, 0]
    total_counts = counts[:, 1]
    frequencies[population_name] = derived_counts / total_counts

# Chromosome of each SNP
positions = np.loadtxt(f"{base_folder}/position.txt", delimiter=",")
chromosome_of_snp = positions[:, 0]
chromosome_numbers = np.unique(chromosome_of_snp)

def estimate_proportion(snps_to_use):
    # One point per reference
    source_values = []
    target_values = []
    for reference_name in reference_names:
        outgroup_difference = frequencies["OUT"] - frequencies[reference_name]

        # f4(OUT, Ri; B, A): full difference between two sources
        source_products = outgroup_difference * (frequencies["B"] - frequencies["A"])
        source_f4 = np.mean(source_products[snps_to_use], axis=0)
        source_values.append(source_f4)

        # f4(OUT, Ri; B, T): how far T moves from B towards A
        targer_products = outgroup_difference * (frequencies["B"] - frequencies["T"])
        target_f4 = np.mean(targer_products[snps_to_use], axis=0)
        target_values.append(target_f4)

    # Slope through the origin = share of A in T
    source_values = np.array(source_values)
    target_values = np.array(target_values)
    numerator = np.sum(source_values * target_values, axis=0)
    denominator = np.sum(source_values ** 2, axis=0)
    return numerator / denominator

# Main estimate using every SNP
all_snps = np.full(len(chromosome_of_snp), True)
proportion_a = estimate_proportion(all_snps)

# Jackknife estimate - leave one chromosome out each time
jackknife_estimates = []
for chromosome_number in chromosome_numbers:
    snps_to_use = chromosome_of_snp != chromosome_number
    jackknife_estimate = estimate_proportion(snps_to_use)
    jackknife_estimates.append(jackknife_estimate)

# Jackknife formula for the standard error
number_of_blocks = len(jackknife_estimates)
jackknife_mean = np.mean(jackknife_estimates, axis=0)
squared_differences = (np.array(jackknife_estimates) - jackknife_mean) ** 2
sum_of_squares = np.sum(squared_differences, axis=0)
variance = (number_of_blocks - 1) / number_of_blocks * sum_of_squares
standard_error = np.sqrt(variance)

print(f"Share of A: {proportion_a:.3f} +/- {standard_error:.3f}")
print(f"Share of B: {1 - proportion_a:.3f}")