import matplotlib.pyplot as plt

method_names = ["RAS 0.025", "RAS 0.05", "RAS 0.10", "RAS 0.20", "f4 (all SNPs)"]
proportions = [0.660, 0.711, 0.710, 0.705, 0.735]
standard_errors = [0.033, 0.038, 0.042, 0.036, 0.057]
colors = ["#21918c", "#21918c", "#21918c", "#21918c", "#f28e2b"]

figure, plot = plt.subplots(figsize=(8, 4.5))

# The true value is the reference to compare against
plot.axvline(0.70, color="gray", linestyle="--", label="truth: 0.70")

for method_number in range(len(method_names)):
    proportion = proportions[method_number]
    standard_error = standard_errors[method_number]
    color = colors[method_number]

    # Thin line: 2 standard errors (about a 95% interval)
    plot.errorbar(proportion, method_number, xerr=2 * standard_error, color=color, linewidth=1.5)

    # Thick line: 1 standard error
    plot.errorbar(proportion, method_number, xerr=standard_error, color=color, linewidth=6)

    # White center so the estimate is easy to find
    plot.plot(proportion, method_number, "o", color="white", markeredgecolor=color,
              markersize=9, markeredgewidth=2, zorder=3)
    plot.text(proportion, method_number - 0.2, f"{proportion:.2f}", ha="center")

method_positions = [0, 1, 2, 3, 4]
plot.set_yticks(method_positions, method_names)

# The first method goes at the top
plot.set_ylim(4.5, -0.6)

# A proportion goes from 0 to 1, so show the whole range for scale
plot.set_xlim(0.5, 1)
plot.set_xlabel("Estimated share of A in T (thick: ±1 SE, thin: ±2 SE)")
plot.spines[["top", "right"]].set_visible(False)
plot.legend()

figure.tight_layout()
figure.savefig("data/proportion_out/method_comparison.png", dpi=150)