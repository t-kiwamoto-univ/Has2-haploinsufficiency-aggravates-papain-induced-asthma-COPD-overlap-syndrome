"""Combine Figure 6A-C with forest plots generated from archived Wald estimates."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
from PIL import Image

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("upper_panels", type=Path)
parser.add_argument("estimate_csv", type=Path)
parser.add_argument("figure_png", type=Path)
args = parser.parse_args()
with args.estimate_csv.open(newline="") as handle:
    rows = list(csv.DictReader(handle))
dpi = 400
width, height = 3472, 3148
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
fig = plt.figure(figsize=(width / dpi, height / dpi), dpi=dpi, facecolor="white")

def title(y, text, main=False):
    fig.text(.012 if main else .041, y, text, va="center", fontsize=11 if main else 9.3, fontweight="bold")

def forest(panel, top, bottom, limits, ticks, tick_labels, axis_label):
    panel_rows = [row for row in rows if row["panel"] == panel]
    ax = fig.add_axes([.497, bottom, .477, top - bottom])
    use_or = panel_rows[0]["display"] == "OR"
    if use_or:
        ax.set_xscale("log")
    ax.set_xlim(limits)
    ax.set_ylim(len(panel_rows)-.5, -.5)
    ax.axvline(1 if use_or else 0, color="#686868", dashes=(3, 3), linewidth=.9)
    for index, row in enumerate(panel_rows):
        beta, se, p = (float(row[key]) for key in ("beta", "se", "p"))
        values = [beta, beta - 1.96 * se, beta + 1.96 * se]
        estimate, low, high = [math.exp(v) for v in values] if use_or else values
        color = "#A6232F" if p < .05 else "#434343"
        ax.plot([low, high], [index, index], color=color, linewidth=1.15)
        ax.plot(estimate, index, "o", color=color, markersize=4)
        y = top - (index + .5) * (top - bottom) / len(panel_rows)
        fig.text(.471, y + .0067, row["outcome"], ha="right", va="center", fontsize=8.2)
        fig.text(.471, y - .0075, row["dataset"], ha="right", va="center", fontsize=6.65, color="#555555")
    ax.set_yticks(range(len(panel_rows)), labels=[""] * len(panel_rows))
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter(tick_labels))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="x", labelsize=7.4, length=2, pad=2)
    ax.grid(axis="both", color="#E4E4E4", linewidth=.47)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#AAA")
        spine.set_linewidth(.55)
    ax.set_xlabel(axis_label, fontsize=7.8, labelpad=1.6)

title(.977, r"D   Cultured fibroblast $\it{HAS2}$ eQTL and respiratory phenotypes", True)
title(.939, "a   Lung function")
forest("Da", .919, .804, (-.14,.066), [-.1,-.05,0,.05], ["−0.10","−0.05","0","0.05"], "MR estimate, β (95% CI)")
title(.738, "b   Respiratory disease odds")
forest("Db", .718, .603, (.5,2.4), [.5,.7,1,1.5,2.0], ["0.5","0.7","1","1.5","2"], "Odds ratio (95% CI)")
title(.538, "c   Idiopathic pulmonary fibrosis")
forest("Dc", .511, .465, (-.0016,.0032), [-.001,0,.001,.002,.003], ["−0.001","0","0.001","0.002","0.003"], "MR estimate, β on the source GWAS scale (95% CI)")
title(.390, r"E   Skeletal muscle $\it{HAS2}$ eQTL and cardiovascular phenotypes", True)
forest("E", .362, .085, (.74,1.88), [.8,1,1.25,1.5,1.8], ["0.8","1","1.25","1.5","1.8"], "Odds ratio (95% CI)")
fig.canvas.draw()
lower = Image.frombytes("RGBA", fig.canvas.get_width_height(), bytes(fig.canvas.buffer_rgba())).convert("RGB")
upper = Image.open(args.upper_panels).convert("RGB")
if upper.size != (3472,1627) or any(abs(a-b)>1 for a,b in zip(lower.size,(width,height))):
    raise ValueError("Unexpected figure dimensions.")
canvas = Image.new("RGB",(width,upper.height+height),"white")
canvas.paste(upper,(0,0))
canvas.paste(lower,(0,upper.height))
canvas.save(args.figure_png, dpi=(400,400))
plt.close(fig)
