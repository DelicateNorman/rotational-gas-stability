"""Plot periodic angular collocation diagnostics for unit streaming frequency."""

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

lines = Path("audit_output.txt").read_text().splitlines()
data = np.array(
    [
        [float(t) for t in line.split()]
        for line in lines
        if line.startswith(("0.25 ", "0.5 ", "0.8 "))
    ]
)
navy, teal, ochre = "#162f4c", "#056457", "#ac4815"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": navy,
        "axes.edgecolor": "#9aabb5",
        "font.size": 11,
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.8, 4.1), layout="constrained")
for panel, title in [
    (ax, r"Spectral gap divided by $\sqrt{\nu}$"),
    (bx, r"Norm at time $1/\sqrt{\nu}$"),
]:
    panel.set_title(title, weight="bold", loc="left", pad=14, color=navy)
    panel.set_axisbelow(True)
    panel.grid(axis="y", alpha=0.25)
    panel.set(
        xlabel=r"Angular diffusion $\nu$",
        xticks=[1e-2, 1e-3, 1e-4, 1e-5],
        xlim=(0.014, 0.000007),
    )
for v, color, symbol in [(0.25, ochre, "s"), (0.5, teal, "o"), (0.8, navy, "^")]:
    t = data[data[:, 0] == v]
    for j, panel in enumerate([ax, bx]):
        panel.semilogx(
            t[:, 1],
            t[:, j + 2],
            marker=symbol,
            color=color,
            lw=2.5 if v == 0.5 else 1.6,
            ms=7,
            label=r"$\beta = $" + str(v),
        )
ax.legend(loc="lower right", frameon=False)
ax.set(ylim=(0.6, 1.56))
bx.set(ylim=(0.38, 1.08))
bx.axhline(1, color="#879aa5", ls="--", lw=1)
bx.text(0.00021, 1.016, "Unit norm", color="#526979")
fig.savefig("mixing.png", dpi=160)
