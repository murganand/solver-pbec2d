"""Helpers to read solver output (config, ASCII or binary snapshots, time series)."""
import os
import numpy as np


def read_config(path="config.txt"):
    """Return the config as a dict of floats/ints (first value per key wins, like the solver's last)."""
    cfg = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            val = parts[1].replace("D", "E").replace("d", "e")
            try:
                cfg[parts[0]] = int(val) if val.lstrip("+-").isdigit() else float(val)
            except ValueError:
                cfg[parts[0]] = parts[1]
    return cfg


def grid(cfg):
    """x, y coordinates used by the solver: x_i = -L/2 + i*dx, i = 0..N-1."""
    nx, ny, dx, dy = cfg["NX"], cfg["NY"], cfg["DX"], cfg["DY"]
    x = -0.5 * nx * dx + dx * np.arange(nx)
    y = -0.5 * ny * dy + dy * np.arange(ny)
    return x, y


def load_psi(path, cfg):
    """Complex psi(x, y) from a binary snapshot (SNAP_FORMAT 1), indexed [ix, iy]."""
    return np.fromfile(path, dtype=np.complex128).reshape(cfg["NX"], cfg["NY"], order="F")


def load_snapshot(i, cfg, run_dir="."):
    """Return (density, phase) of psi_C for snapshot i, indexed [ix, iy]."""
    b = os.path.join(run_dir, "dyn", "psiC-%04d.bin" % i)
    if os.path.exists(b):
        psi = load_psi(b, cfg)
        return np.abs(psi) ** 2, np.angle(psi)
    den = np.loadtxt(os.path.join(run_dir, "dyn", "re2d-dyn-%03d.txt" % i))
    ph = os.path.join(run_dir, "phase", "re2d-phase-%03d.txt" % i)
    pha = np.loadtxt(ph) if os.path.exists(ph) else None
    return den, pha


def load_timeseries(run_dir="."):
    """Columns: t, N_C, N_X, |psiC(0)|^2, |psiX(0)|^2."""
    return np.loadtxt(os.path.join(run_dir, "dyn", "timeseries.txt"))
