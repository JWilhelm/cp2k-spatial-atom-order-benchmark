"""Run times and GW gaps of the atom-order benchmark (Noctua 2) -> table.md, results.json, fig_times.pdf."""
import json, re, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

R = Path(sys.argv[1])
OUT = Path(sys.argv[2])
SYSTEMS = [("agnr8", "AGNR 214"), ("si216", "bulk Si$_{216}$"), ("ng16", "nanographene 296"),
           ("ng32", "nanographene 584"), ("ng64", "nanographene 1160"), ("si465", "Si$_{293}$H$_{172}$")]
VARIANTS = [("original", "original order"), ("random", "random order"), ("random_keyword", "random order + SPATIAL_ATOM_ORDER")]
TIMERS = ["scf_env_do_scf", "gw_calc_ri_rs_non_periodic", "dbcsr_multiply_generic", "optimize_grid_coordinates"]


def read(f):
    t = f.read_text(errors="replace")
    m = re.search(r"^ CP2K\s+1\s+.*\s(\d+\.\d+)\s*$", t, re.M)
    if not m:
        return None
    r = {"total_s": float(m.group(1))}
    for name in TIMERS:
        mm = re.search(rf"^ {name}\s+.*\s(\d+\.\d+)\s*$", t, re.M)
        if mm:
            r[name] = float(mm.group(1))
    e = re.findall(r"Total energy:\s+(-?\d+\.\d+)", t)
    r["E_total_Ha"] = float(e[-1])
    g = re.findall(r"G0W0 (?:HOMO-LUMO|indirect band) gap \(eV\):\s+(-?\d+\.\d+)", t)
    r["G0W0_gap_eV"] = float(g[-1])
    d = re.findall(r"(numbering of the input|new numbering) \[Angstrom\]\s+(\d+\.\d+)", t)
    if d:
        r["mean_consecutive_distance_A"] = {k: float(v) for k, v in d}
    return r


res = {}
for n in (1, 4):
    for s, _ in SYSTEMS:
        for v, _ in VARIANTS:
            f = R / f"n{n}_{s}" / f"{s}_{v}.out"
            if f.exists() and (r := read(f)):
                res[f"n{n}/{s}/{v}"] = r
(OUT / "results.json").write_text(json.dumps(res, indent=1))

lines = ["| nodes | system | original (s) | random (s) | random + keyword (s) | G0W0 gap orig / rand / rand+kw (eV) |",
         "|---|---|---|---|---|---|"]
for n in (1, 4):
    for s, label in SYSTEMS:
        rs = [res.get(f"n{n}/{s}/{v}") for v, _ in VARIANTS]
        if not any(rs):
            continue
        t = [f"{r['total_s']:.0f}" if r else "-" for r in rs]
        g = " / ".join(f"{r['G0W0_gap_eV']:.3f}" if r else "-" for r in rs)
        lines.append(f"| {n} | {label.replace('$', '').replace('_{', '').replace('}', '')} | {t[0]} | {t[1]} | {t[2]} | {g} |")
(OUT / "table.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 11})
fig, axes = plt.subplots(1, 2, figsize=(6.69, 2.75), sharey=True)
axes[0].invert_yaxis()
colours = ["0.25", "#d95f02", "#1b9e77"]
for ax, n, lab in zip(axes, (1, 4), ("(a)", "(b)")):
    shown = [(s, l) for s, l in SYSTEMS if any(f"n{n}/{s}/{v}" in res for v, _ in VARIANTS)]
    for i, (s, l) in enumerate(shown):
        for j, (v, vl) in enumerate(VARIANTS):
            r = res.get(f"n{n}/{s}/{v}")
            if r:
                ax.barh(i + (j - 1) * 0.27, r["total_s"] / 60, height=0.25, color=colours[j],
                        label=vl if i == 0 else None, zorder=3)
    ax.set_yticks(range(len(shown)))
    ax.set_yticklabels([l for _, l in shown])
    ax.set_xlabel("Total run time (min)")
    ax.xaxis.set_major_locator(MultipleLocator(10 if n == 1 else 5))
    ax.xaxis.set_minor_locator(MultipleLocator(2 if n == 1 else 1))
    ax.grid(True, axis="x", which="major", color="0.85", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_title(f"{n} node" + ("s" if n > 1 else ""), fontsize=11)
    ax.text(-0.02, 1.02, lab, transform=ax.transAxes, va="bottom", ha="right")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=True, fancybox=False,
           edgecolor="black", facecolor="white", framealpha=1, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.88))
fig.savefig(OUT / "fig_times.pdf")
