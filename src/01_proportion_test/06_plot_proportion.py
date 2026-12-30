import matplotlib.pyplot as plt
import pandas as pd

results = pd.read_csv("data/proportion_out/results_proportion_testing.csv")

figure, axes = plt.subplots(2, 2, figsize=(9, 8))
plots = axes.flatten()
upper_freqs = [0.025, 0.05, 0.10, 0.20]
standard_errors = [0.033, 0.038, 0.042, 0.036]

for n_plot in range(len(upper_freqs)):
    plot = plots[n_plot]
    upper_freq = upper_freqs[n_plot]
    standard_error = standard_errors[n_plot]
    range_results = results[results["max_freq"] == upper_freq]
    value_table = range_results.pivot(index="pop_right1", columns="pop_left1", values="f_value")

    # T - B = proportion * (A - B), the slope is the proportion of A
    source_difference = value_table["A"] - value_table["B"]
    target_difference = value_table["T"] - value_table["B"]

    for reference_name in value_table.index:
        point = (source_difference[reference_name], target_difference[reference_name])
        text_offset = (6, -10)
        if reference_name == "R1":
            text_offset = (-18, 6)
        plot.annotate(reference_name, point, xytext=text_offset, textcoords="offset points",
                      zorder=4, bbox=dict(facecolor="white", edgecolor="none", pad=1))

    proportion_a = (source_difference * target_difference).sum() / (source_difference ** 2).sum()

    plot.axhline(0, color="lightgray", linewidth=0.8, zorder=0)
    plot.axvline(0, color="lightgray", linewidth=0.8, zorder=0)

    plot.axline((0, 0), slope=0.7, color="teal", linewidth=7, alpha=0.25,
                label="truth: 0.70", zorder=1)
    plot.axline((0, 0), slope=proportion_a, color="black", linewidth=1.2,
                label=f"estimate: {proportion_a:.2f} ± {standard_error:.2f} (SE)",
                zorder=2)

    plot.scatter(source_difference, target_difference, zorder=3)

    plot.ticklabel_format(style="sci", axis="x", scilimits=(0, 0), useMathText=True)
    plot.ticklabel_format(style="sci", axis="y", scilimits=(0, 0), useMathText=True)
    plot.locator_params(axis="x", nbins=5)

    plot.margins(0.15)

    plot.set_title(f"max. frequency {upper_freq}")
    plot.set_xlabel("A - B")
    plot.set_ylabel("T - B")
    plot.legend()

figure.tight_layout()

figure.savefig("data/proportion_out/proportion_plot.png", dpi=150)