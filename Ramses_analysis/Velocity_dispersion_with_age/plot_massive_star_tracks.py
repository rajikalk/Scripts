"""Plot the tracks written by massive_star_tracks.py: for each star, three stacked panels against time since
the first star formed: separation to the nearest and 2nd-nearest star (log), mass, and speed (relative to the
mass-weighted mean stellar velocity). Writes one PNG per star and a multi-page PDF with all stars.
A dotted horizontal line marks the sink softening radius: 50/3 au for the 256^3 runs, 25/3 au when the source
pickle name contains '512' (override with env SOFT_AU).
python3 plot_massive_star_tracks.py massive_tracks_<...>.pkl [outdir]"""
import pickle, sys, os
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import colorsys
# distinct colours, one per neighbour sink id: Paul Tol bright + muted first, then golden-ratio hues
BASE = ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#332288", "#88CCEE", "#44AA99",
        "#117733", "#999933", "#DDCC77", "#CC6677", "#882255", "#E8601C", "#7BAFDE", "#F4A736", "#1965B0"]
def palette(n):
    out = list(BASE[:n]); h = 0.1
    while len(out) < n:
        h = (h + 0.618034) % 1; k = len(out)
        out.append(colorsys.hls_to_rgb(h, [0.35, 0.5, 0.65][k % 3], [0.9, 0.65][k % 2]))
    return out
def id_lines(ax, t, y, nb, cmap, lw, alpha):
    """Line segments between consecutive points with the same neighbour id, coloured by that id."""
    same = (nb[1:] == nb[:-1]) & (nb[1:] >= 0) & np.isfinite(y[1:]) & np.isfinite(y[:-1])
    seg = np.stack([np.c_[t[:-1], y[:-1]], np.c_[t[1:], y[1:]]], axis=1)[same]
    ax.add_collection(LineCollection(seg, colors=[cmap[q] for q in nb[:-1][same]], lw=lw, alpha=alpha, rasterized=True))
fn = Path(sys.argv[1]); outdir = Path(sys.argv[2]) if len(sys.argv) > 2 else fn.parent; outdir.mkdir(parents=True, exist_ok=True)
D = pickle.load(open(fn, "rb")); meta = D["meta"]; run = meta["run"]
SOFT_AU = float(os.environ.get("SOFT_AU", 25 / 3 if "512" in str(meta["source"]) else 50 / 3))   # user, 2026-12-16
GAS = {"G50": "1 500", "G100": "3 000", "G125": "3 750", "G150": "4 500", "G200": "6 000", "G400": "12 000"}.get(run, run)
C1, C2, CM, CV = "#1965B0", "#7BAFDE", "#E8601C", "#4EB265"   # Paul Tol
def dec(n, k=20000): return np.unique(np.linspace(0, n - 1, min(n, k)).astype(int))
plt.rcParams.update({"font.size": 9})
base = outdir / fn.stem
with PdfPages(str(base) + ".pdf") as pdf:
    for s in D["stars"]:
        t = s["time_Myr"]; i = dec(t.size)
        fig, ax = plt.subplots(3, 1, figsize=(7.6, 6.4), sharex=True)
        n1, n2 = s["nb1"][i], s["nb2"][i]
        ids, first = np.unique(np.r_[n1, n2][np.r_[n1, n2] >= 0], return_index=True)
        ids = ids[np.argsort(first % n1.size + 0.5 * (first >= n1.size))]   # order of first appearance
        cols = palette(ids.size); cmap = dict(zip(ids, cols))
        id_lines(ax[0], t[i], s["sep2_au"][i], n2, cmap, 0.7, 0.7)
        id_lines(ax[0], t[i], s["sep1_au"][i], n1, cmap, 1.1, 1.0)
        yy = np.r_[s["sep1_au"][i], s["sep2_au"][i]]; yy = yy[np.isfinite(yy) & (yy > 0)]
        ax[0].axhline(SOFT_AU, color="0.3", ls=":", lw=1.0, zorder=0)
        ax[0].set_yscale("log"); ax[0].set_ylim(min(yy.min(), SOFT_AU) / 1.5, yy.max() * 1.5); ax[0].set_ylabel("Separation (au)")
        # neighbour legend: sink id (and its final mass), plus line weights for nearest / 2nd nearest
        mfin = {}
        for nn, mm in ((s["nb1"], s["m_nb1"]), (s["nb2"], s["m_nb2"])):
            for q in ids:
                w = np.flatnonzero(nn == q)
                if w.size: mfin[q] = mm[w[-1]]
        h = [Line2D([], [], color="0.2", lw=1.1), Line2D([], [], color="0.2", lw=0.7, alpha=0.7), Line2D([], [], color="0.3", ls=":", lw=1.0)]
        lab = ["nearest", "2nd nearest", f"softening ({SOFT_AU:.1f} au)"]
        h += [Line2D([], [], color=cmap[q], lw=2) for q in ids]; lab += [f"{q}" for q in ids]
        ax[0].legend(h, lab, fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1.02), frameon=False, ncol=int(np.ceil(len(h) / 14)),
                     title="Neighbour sink", title_fontsize=6.5, handlelength=1.4, columnspacing=0.8, labelspacing=0.25)
        ax[1].plot(t[i], s["mass"][i], color=CM, lw=1.2, rasterized=True); ax[1].set_ylabel(r"Mass (M$_\odot$)"); ax[1].set_ylim(bottom=0)
        ax[2].plot(t[i], s["speed_kms"][i], color=CV, lw=0.8, rasterized=True); ax[2].set_ylabel(r"Speed (km s$^{-1}$)"); ax[2].set_ylim(bottom=0)
        ax[2].set_xlabel("Time since first star formation (Myr)")
        for a in ax:
            a.axvline(s["t_form_Myr"], color="0.6", lw=0.6, ls=":"); a.tick_params(direction="in", which="both", top=True, right=True); a.minorticks_on()
        ax[0].set_xlim(D["time_Myr"][D["time_Myr"] >= 0].min(), D["time_Myr"][-1])
        ax[0].set_title(f"{GAS} M$_\\odot$ run, sink {s['sink']}: final mass {s['m_final']:.2f} M$_\\odot$, formed at {s['t_form_Myr']:.3f} Myr", fontsize=9)
        fig.align_ylabels(ax); fig.tight_layout(pad=0.4, h_pad=0.3); fig.subplots_adjust(right=0.78)
        fig.savefig(f"{base}_sink{s['sink']:04d}.png", dpi=200); pdf.savefig(fig); plt.close(fig)
print(f"{len(D['stars'])} stars -> {base}.pdf and {base}_sink*.png")
