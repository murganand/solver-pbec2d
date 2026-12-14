"""Momentum-space photon density |FT[psi_C]|^2 or |FT[n_C]| in the central region.

Usage: python fourier_den.py [run_dir] [snap] [roi_half_width]
  Uses the complex field when a binary snapshot exists, else the ASCII density.
"""
import sys
import os
import numpy as np
import matplotlib.pyplot as plt
from vortex_io import read_config, grid, load_psi

plt.rc("text", usetex=True)
plt.rc("font", family="serif", size=20)

run_dir = sys.argv[1] if len(sys.argv) > 1 else "."
snap = int(sys.argv[2]) if len(sys.argv) > 2 else None
roi = float(sys.argv[3]) if len(sys.argv) > 3 else 12.5   # PRB: central region of the fluid
cfg = read_config(os.path.join(run_dir, "config.txt"))
x, y = grid(cfg)

if snap is None:
    field = load_psi(os.path.join(run_dir, "final", "psiC.bin"), cfg)
    label = r"$|\tilde\psi_C(k)|^2$"
else:
    b = os.path.join(run_dir, "dyn", "psiC-%04d.bin" % snap)
    if os.path.exists(b):
        field = load_psi(b, cfg)
        label = r"$|\tilde\psi_C(k)|^2$"
    else:
        field = np.loadtxt(os.path.join(run_dir, "dyn", "re2d-dyn-%03d.txt" % snap))
        label = r"$|\tilde n_C(k)|$"

ix = np.abs(x) <= roi
iy = np.abs(y) <= roi
f = field[np.ix_(ix, iy)]
dx, dy = cfg["DX"], cfg["DY"]
F = np.fft.fftshift(np.fft.fft2(f))
spec = np.abs(F) ** 2 if np.iscomplexobj(field) else np.abs(F)
kx = 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(f.shape[0], d=dx))
ky = 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(f.shape[1], d=dy))

fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(spec.T, origin="lower", extent=[kx[0], kx[-1], ky[0], ky[-1]], cmap="CMRmap")
kmax = 3 * cfg.get("KP", 0.4)
ax.set_xlim(-kmax, kmax); ax.set_ylim(-kmax, kmax)
ax.set_xlabel("$k_x$"); ax.set_ylabel("$k_y$")
fig.colorbar(im, ax=ax, label=label)
fig.savefig(os.path.join(run_dir, "kspace.pdf"), bbox_inches="tight")
