import os
import numpy as np

# Global parameters
num_samples = 10

base_dir = os.path.join("data", "toy_out")
count_dir = os.path.join(base_dir, "count")

n_haplotypes = num_samples * 2

# Outgroup population frequency file
outgroup_input_path = os.path.join(count_dir, "OUT.frac.txt")
outgroup_counts = np.loadtxt(outgroup_input_path)
derived_counts = outgroup_counts[:, 0]
total_counts = outgroup_counts[:, 1]
outgroup_frequency = derived_counts / total_counts
outgroup_output_path = os.path.join(count_dir, "OUT.freq.txt")
np.savetxt(outgroup_output_path, outgroup_frequency, fmt="%.6f")

# Sanity check (between zero and one)
print(f"OUTGROUP frequencies: {outgroup_frequency.min()} to {outgroup_frequency.max()}")

# Frequency files list
frequency_list_path = os.path.join(base_dir, "frequency_files_list.txt")
with open(frequency_list_path, "w") as file:
    file.write(f"{base_dir}/position.txt\tCHR,POS\n")
    file.write(f"{count_dir}/OUT.freq.txt\tOUTGROUP(1)\n")
    for population in ["A", "B", "T", "R1", "R2", "R3", "R4"]:
        numerator_column = f"{population}~num({n_haplotypes})"
        denominator_column = f"{population}~deno({n_haplotypes})"
        file.write(f"{count_dir}/{population}.frac.txt\t{numerator_column},{denominator_column}\n")

# File with population used for ascertainment
population_definition_path = os.path.join(base_dir, "pop_def.txt")
with open(population_definition_path, "w") as file:
    file.write("REF1:R1\n")

# Frequency ranges to select rare variants
ascertainment_table_path = os.path.join(base_dir, "asc_freq_table.txt")
with open(ascertainment_table_path, "w") as file:
    step_size = 0.05

    for step_number in range(1, 4):
        upper_frequency = step_number * step_size
        file.write(f"0\t{upper_frequency:.3f}\n")

# Sanity check
with open(frequency_list_path) as file:
    for line in file:
        listed_path = line.split("\t")[0]
        print(f"{listed_path} exists: {os.path.exists(listed_path)}")