import matplotlib.pyplot as plt
import numpy as np

plt.rc("text", usetex=True)
plt.rc("font", family="serif", size=25)

filename = "re2d-ramp-dyn.txt"
data = np.loadtxt(filename)

dx = dy = 0.05
nx, ny = data.shape

kx = np.fft.fftshift(np.fft.fftfreq(nx, d=dx)) * 2.0 * np.pi
ky = np.fft.fftshift(np.fft.fftfreq(ny, d=dy)) * 2.0 * np.pi
k_extent = [kx[0], kx[-1], ky[0], ky[-1]]

fft_data = np.fft.fftshift(np.fft.fft2(data))
k_density = np.abs(fft_data)  # or np.abs(fft_data) ** 2

# --- Compute (kx, ky) limits from transformed matrix values ---
# Keep points where k_density >= threshold * max(k_density)
threshold_frac = 1e-3  # adjust e.g. 1e-2 (tighter) or 1e-4 (wider)
mask = k_density >= (threshold_frac * np.max(k_density))

# mask has shape (nx, ny) -> axis 0 corresponds to kx, axis 1 corresponds to ky
ix_idx, iy_idx = np.where(mask)

if ix_idx.size > 0 and iy_idx.size > 0:
    pad_frac = 0.1  # optional 10% padding around active k-region
    kx_min, kx_max = kx[ix_idx.min()], kx[ix_idx.max()]
    ky_min, ky_max = ky[iy_idx.min()], ky[iy_idx.max()]

    dx_span = (kx_max - kx_min) * pad_frac
    dy_span = (ky_max - ky_min) * pad_frac

    xlim = (max(kx[0], kx_min - dx_span), min(kx[-1], kx_max + dx_span))
    ylim = (max(ky[0], ky_min - dy_span), min(ky[-1], ky_max + dy_span))
else:
    xlim = (kx[0], kx[-1])
    ylim = (ky[0], ky[-1])

fig, ax = plt.subplots(figsize=(7, 6))
fig.subplots_adjust(left=0.14, right=0.96, top=0.95, bottom=0.14)

im = ax.imshow(
    k_density.T,
    cmap="CMRmap",
    extent=k_extent,
    vmin=0.0,
    vmax=k_density.max(),
    origin="lower",
    aspect="equal",
)

ax.set_xlim(xlim)
ax.set_ylim(ylim)

ax.set_xlabel("$k_x$")
ax.set_ylabel("$k_y$")

cbar = fig.colorbar(im, ax=ax)

plt.savefig("re2d-ramp-dyn_kspace.pdf", bbox_inches="tight")
