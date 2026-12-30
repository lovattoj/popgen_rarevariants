import os
import numpy as np
import tskit

# Global parameters
chromosomes = 10
populations = ["OUT", "A", "B", "T", "R1", "R2", "R3", "R4"]
tree_folder = os.path.join("data", "proportion_out", "trees")

# Each population, each chromosome: table with positions
tables_per_population = {}

for population in populations:
    tables_per_population[population] = []

position_rows = []

for chrom in range(1, chromosomes+1):
    # Load simulation
    tree_path = os.path.join(tree_folder, f"chr{chrom}.trees")
    ts = tskit.load(tree_path)

    # Genotype matrix G: rows = SNPs, columns = haplotypes
    G = ts.genotype_matrix()

    # Polymorphic SNPs
    n_haplotypes = G.shape[1]
    n_derived = G.sum(axis=1)

    is_not_all_ancestral = n_derived > 0
    is_not_all_derived = n_derived < n_haplotypes
    is_polymorphic = is_not_all_ancestral & is_not_all_derived

    G = G[is_polymorphic]
    positions = ts.tables.sites.position[is_polymorphic]

    # Sanity check
    print(f"chr{chrom}: kept {G.shape[0]} of {ts.num_sites} SNPs")

    # Pairing population + haplotype
    population_names_by_id = {}
    for population_object in ts.populations():
        population_names_by_id[population_object.id] = population_object.metadata["name"]

    haplotype_population_names = []
    for node_id in ts.samples():
        population_id = ts.node(node_id).population
        haplotype_population_names.append(population_names_by_id[population_id])

    for population in populations:
        # Store columns of the haplotypes
        population_columns = []
        for column_index, name in enumerate(haplotype_population_names):
            if name == population:
                population_columns.append(column_index)

        derived_counts = G[:, population_columns].sum(axis=1) # Allele counts per SNP
        total_haplotypes = np.full(len(derived_counts), len(population_columns)) # Total haplotypes per SNP

        table = np.column_stack([derived_counts, total_haplotypes])
        tables_per_population[population].append(table)

        # Sanity check
        print(f"{population}: {len(population_columns)} haplotypes")

    # Store positions once per chromosome
    chromosome_labels = np.full(len(positions), chrom)
    position_table = np.column_stack([chromosome_labels, positions])
    position_rows.append(position_table)

# Count files
count_folder = os.path.join("data", "proportion_out", "count")
os.makedirs(count_folder, exist_ok=True)

# Save SNPs positions
all_positions = np.vstack(position_rows)
positions_path = os.path.join("data", "proportion_out", "position.txt")
np.savetxt(positions_path, all_positions, fmt="%d", delimiter=",")

for population in populations:
    all_chromosomes = np.vstack(tables_per_population[population])
    file_path = os.path.join(count_folder, f"{population}.frac.txt")
    np.savetxt(file_path, all_chromosomes, fmt="%d")

    # Sanity check
    lowest_count = all_chromosomes[:, 0].min()
    highest_count = all_chromosomes[:, 0].max()
    same_rows = len(all_chromosomes) == len(all_positions)
    print(f"{population}: counts {lowest_count}-{highest_count}, rows match positions: {same_rows}")


