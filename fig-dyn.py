"""Plot photon density (top) and phase (bottom) for a few snapshots.

Usage: python fig-dyn.py [run_dir] [snap ...]   (defaults: ".", last three snapshots)
"""
import sys
import glob
import os
import numpy as np
import matplotlib.pyplot as plt
from vortex_io import read_config, load_snapshot

plt.rc("text", usetex=True)
plt.rc("font", family="serif", size=20)

run_dir = sys.argv[1] if len(sys.argv) > 1 else "."
cfg = read_config(os.path.join(run_dir, "config.txt"))
nsnap = len(glob.glob(os.path.join(run_dir, "dyn", "psiC-*.bin"))) or \
    len(glob.glob(os.path.join(run_dir, "dyn", "re2d-dyn-*.txt")))
snaps = [int(s) for s in sys.argv[2:]] or list(range(max(0, nsnap - 3), nsnap))

nx, ny, dx, dy = cfg["NX"], cfg["NY"], cfg["DX"], cfg["DY"]
extent = [-0.5 * nx * dx, (0.5 * nx - 1) * dx, -0.5 * ny * dy, (0.5 * ny - 1) * dy]
t_snap = cfg["T_RUN"] / max(1, cfg.get("SNAP", 1))
half = 40.0  # half-width of the plotted window (in l0)

data = [load_snapshot(i, cfg, run_dir) for i in snaps]
vmax = max(d[0].max() for d in data)
fig, axes = plt.subplots(2, len(snaps), figsize=(4.5 * len(snaps), 8), squeeze=False)
for k, (i, (den, pha)) in enumerate(zip(snaps, data)):
    ax = axes[0, k]
    im0 = ax.imshow(den.T, origin="lower", extent=extent, cmap="hot", vmin=0, vmax=vmax)
    ax.set_title(r"$t = %.0f$" % (i * t_snap))
    ax.set_xlim(-half, half); ax.set_ylim(-half, half)
    if pha is not None:
        ax = axes[1, k]
        im1 = ax.imshow(pha.T, origin="lower", extent=extent, cmap="twilight", vmin=-np.pi, vmax=np.pi)
        ax.set_xlim(-half, half); ax.set_ylim(-half, half)
        ax.set_xlabel("$x$")
axes[0, 0].set_ylabel("$y$"); axes[1, 0].set_ylabel("$y$")
fig.colorbar(im0, ax=axes[0, :].tolist(), label=r"$|\psi_C|^2$")
if data[0][1] is not None:
    cb = fig.colorbar(im1, ax=axes[1, :].tolist(), ticks=[-np.pi, 0, np.pi])
    cb.ax.set_yticklabels([r"$-\pi$", "$0$", r"$\pi$"])
fig.savefig(os.path.join(run_dir, "dyn-2d.pdf"), bbox_inches="tight")
