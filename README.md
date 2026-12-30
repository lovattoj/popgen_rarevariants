# Rare allele sharing on simulated genomes

Tests whether rare allele sharing (RAS) and f4 can recover a known admixture proportion. Population T is simulated as **70% A + 30% B**.

## Experiments

| Folder | Setup | Purpose                      |
|---|---|------------------------------|
| `src/00_pipeline_test` | A and B are sister populations | Check that the pipeline runs |
| `src/01_proportion_test` | A is closest to R2, B to R3 | Estimate the share of A in T |

Each simulates 10 chromosomes of 5 Mb, with 20 diploid individuals per population (A, B, T, R1, R2, R3, R4, OUT).

## Steps

| Script                       | What it does                                          |
|------------------------------|-------------------------------------------------------|
| `00_simulate.py`             | Simulates the genomes                                 |
| `01_make_counts.py`          | Counts derived alleles per population                 |
| `02_make_rastools_inputs.py` | Creates the RAStools input files                      |
| `03_run_rastools.R`          | Computes RAS                                          |
| `04_plot_ras_values.py`      | Plots RAS values                                      |
| `05_ras_jackknife.py`        | Computes the SE of the RAS proportions                |
| `06_plot_proportion.py`      | Estimates proportion with RAS and plot it with its SE |
| `07_f4_proportion.py`        | Estimates the proportion and its SE with f4           |
| `08_plot_comparison.py`      | Plots RAS against f4                                  |

Steps 05–08 are only in experiment 01.

## How to run

RAStools is included as a submodule:

```bash
git clone --recurse-submodules https://github.com/lovattoj/popgen_rarevariants.git
```

Install the R package from the `RAS_tools` folder.

Requirements:

- Python packages: `pip install -r requirements.txt`
- R: `RAStools`

Before running, edit both `03_run_rastools.R` files:

- Set `base_dir` to your project folder.

Run the scripts in order from the project root.

## Results

The proportion is the slope of `T − B` against `A − B` (RAS), or the corresponding f4 ratio, using R1–R4 as references. RAS selects rare variants by their frequency in R2 and R3; f4 uses all SNPs. Standard errors come from a leave-one-chromosome-out jackknife.

| Method | Share of A ± SE (truth: 0.70) |
|---|---|
| RAS, max. frequency 0.025 | 0.660 ± 0.033 |
| RAS, max. frequency 0.05 | 0.711 ± 0.038 |
| RAS, max. frequency 0.10 | 0.710 ± 0.042 |
| RAS, max. frequency 0.20 | 0.705 ± 0.036 |
| f4, all SNPs | 0.735 ± 0.057 |

All estimates are within 2 SE of the true value. The values in `06_plot_proportion.py` and `08_plot_comparison.py` are hard-coded (update them after new runs).

![Comparison of RAS and f4](data/proportion_out/method_comparison.png)

Outputs are saved in `data/pipeline_out` and `data/proportion_out`.

## References and sites visited

- Paper: <https://doi.org/10.1093/g3journal/jkag100>
- Repositories:
  - <https://github.com/Schiffels-Popgen/RAS_exploration>
  - <https://github.com/huanglei-artificium/RAS_tools>
- msprime documentation:
  - <https://tskit.dev/msprime/docs/stable/ancestry.html>
  - <https://tskit.dev/msprime/docs/stable/mutations.html>
  - <https://tskit.dev/msprime/docs/stable/demography.html>
- Background:
  - <https://en.wikipedia.org/wiki/Jackknife_resampling>
  - <https://en.wikipedia.org/wiki/Rare_variant_(genetics)>

## AI use disclaimer

The AI model in chatbot format Claude Sonnet 5.6 (Medium), was used for coding support, quick answers to conceptual questions and writing this README.
