import os
import msprime

# Global parameters
effective_population_size = 10000
mut_rate = 1e-8
rec_rate = 1e-8
seq_length = 5e6
num_samples = 20
chromosomes = 10

# Demographic object
demography = msprime.Demography()

# Sampled and unsampled populations
names = ["ABR2R3", "A", "B", "T", "R1R4", "AR2", "BR3", "R1", "R2",  "R3", "R4", "ROOT", "MAIN", "OUT"]

for name in names:
    demography.add_population(name=name, initial_size=effective_population_size)

# Past
demography.add_admixture(time=100, derived="T", ancestral=["A","B"], proportions=[0.7,0.3])
demography.add_population_split(time=250,  derived=["A","R2"], ancestral="AR2")
demography.add_population_split(time=250,  derived=["B","R3"], ancestral="BR3")
demography.add_population_split(time=500, derived=["AR2","BR3"], ancestral="ABR2R3")
demography.add_population_split(time=1000, derived=["R1","R4"], ancestral="R1R4")
demography.add_population_split(time=1500, derived=["ABR2R3","R1R4"], ancestral="MAIN")
demography.add_population_split(time=2500, derived=["OUT","MAIN"], ancestral="ROOT")

# Sanity check
print(demography.debug())

# Number of samples
populations = ["A", "B", "T", "R1", "R2", "R3", "R4", "OUT"]
samples = {}

for population in populations:
    samples[population] = num_samples

# Simulation
tree_folder = os.path.join("data", "proportion_out", "trees")
os.makedirs(tree_folder, exist_ok=True)

for chrom in range(1, chromosomes+1):
    # Genealogy + mutations (biallelic model -> 0: ancestral, 1: derived)
    ts = msprime.sim_ancestry(samples=samples, demography=demography, sequence_length=seq_length,
                              recombination_rate=rec_rate, random_seed=chrom)
    ts = msprime.sim_mutations(ts, rate=mut_rate, random_seed=chrom, model=msprime.BinaryMutationModel())

    # Save
    tree_path = os.path.join(tree_folder, f"chr{chrom}.trees")
    ts.dump(tree_path)

    # Sanity check
    print(f"chr_{chrom}: {ts.num_samples} haplotypes, {ts.num_sites} sites")