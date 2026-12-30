import matplotlib.pyplot as plt
import pandas as pd

results = pd.read_csv("data/proportion_out/results_proportion_testing.csv")

upper_freqs = [0.025, 0.05, 0.10, 0.20]
left_pop = ["A", "B", "T"]
horizontal_shifts = [-0.2, 0.0, 0.2]
ref_pop = ["R1", "R2", "R3", "R4"]

figure, axes = plt.subplots(2, 2, figsize=(10, 7))
plots = axes.flatten()

for n_plot in range(len(upper_freqs)):
    plot = plots[n_plot]
    upper_freq = upper_freqs[n_plot]
    range_results = results[results["max_freq"] == upper_freq]

    for pop_number in range(len(left_pop)):
        pop_name = left_pop[pop_number]
        pop_results = range_results[range_results["pop_left1"] == pop_name]
        pop_results = pop_results.sort_values("pop_right1")

        x_positions = []
        for ref_number in range(len(ref_pop)):
            x_position = ref_number + horizontal_shifts[pop_number]
            x_positions.append(x_position)

        plot.errorbar(x_positions, pop_results["f_value"], yerr=pop_results["std"],
                       fmt="o", capsize=3, label=pop_name)

    plot.set_title(f"max. frequency {upper_freq}")
    plot.set_xticks(range(len(ref_pop)), ref_pop)
    plot.set_ylabel("RAS")

figure.tight_layout()

legend_handles, legend_labels = plots[0].get_legend_handles_labels()
figure.subplots_adjust(right=0.90)
top_right_position = plots[1].get_position()
figure.legend(legend_handles, legend_labels,
              loc="upper left",
              bbox_to_anchor=(top_right_position.x1 + 0.01, top_right_position.y1),
              borderaxespad=0)

figure.savefig("data/proportion_out/proportion_ras_plot.png", dpi=150)