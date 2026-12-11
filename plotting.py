import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from matplotlib.colors import LogNorm
from netCDF4 import Dataset
from pathlib import Path

# def fuelburn_map(grid, lat, lon, path):
#     """Fuelburn.png: fuel per 1x1 deg cell, kg/km2."""
#     fig, ax = plt.subplots(figsize=(10, 5), subplot_kw={"projection": ccrs.PlateCarree()})
#     g = np.ma.masked_where(grid <= 0, grid)            
#     im = ax.pcolormesh(lon, lat, g, shading="nearest", norm=LogNorm(),
#                        transform=ccrs.PlateCarree())
#     ax.coastlines()
#     ax.set_global()
#     cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.05)
#     cb.set_label("Fuel burned (kg km$^{-2}$)")
#     fig.savefig(path, dpi=200, bbox_inches="tight")
#     plt.close(fig)


def fuelburn_map(grid, lat, lon, path, vmin=None, vmax=None):
    """Plot annual fuel burn per grid cell (kg/km²/year)."""
    grid = np.asarray(grid, dtype=float)
    valid = grid[np.isfinite(grid) & (grid > 0)]

    if valid.size == 0:
        raise ValueError("Fuel grid has no finite, positive values to plot.")

    # Calculate defaults only when neither shared limit was supplied.
    if vmin is None and vmax is None:
        vmin, vmax = np.percentile(valid, [5, 95])
    elif vmin is None or vmax is None:
        raise ValueError("Pass both vmin and vmax, or leave both as None.")

    if vmin <= 0 or vmax <= 0 or vmax < vmin:
        raise ValueError(f"Log scale limits must be positive with vmax >= vmin; got {vmin=}, {vmax=}.")

    # LogNorm needs a nonzero range.
    if vmax == vmin:
        vmax = vmin * (1 + 1e-6)

    masked_grid = np.ma.masked_where(~np.isfinite(grid) | (grid <= 0), grid)

    fig, ax = plt.subplots(
        figsize=(10, 5),
        subplot_kw={"projection": ccrs.PlateCarree()},
    )

    im = ax.pcolormesh(
        lon,
        lat,
        masked_grid,
        shading="nearest",
        norm=LogNorm(vmin=vmin, vmax=vmax),
        transform=ccrs.PlateCarree(),
    )

    ax.coastlines()
    ax.set_global()

    cb = fig.colorbar(
        im,
        ax=ax,
        orientation="horizontal",
        pad=0.05,
        extend="both",
    )
    cb.set_label("Fuel burned (kg km$^{-2}$ year$^{-1}$)")

    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)

def surface_map(data_dir, plot_data, label, path):
    """Ozone.png / PM.png: plot_data has shape (6, 48, 48). Based on the spec's plot_sfc_cs."""
    with Dataset(Path(data_dir) / "GC_Output" / "c48_grid.nc4") as ds:
        cs_lons = np.array(ds["lon"][:])
        cs_lats = np.array(ds["lat"][:])

    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw={"projection": ccrs.PlateCarree()})
    ims, clim = [], [np.inf, -np.inf]
    for i in range(6):
        im = ax.pcolormesh(cs_lons[i], cs_lats[i], plot_data[i], transform=ccrs.PlateCarree())
        ims.append(im)
        lo, hi = im.get_clim()
        clim = [min(clim[0], lo), max(clim[1], hi)]
    clim = np.array([-1, 1]) * np.max(np.abs(clim))      
    for im in ims:
        im.set_cmap("RdBu_r")
        im.set_clim(clim)
    cb = fig.colorbar(ims[0], ax=ax, orientation="horizontal")
    cb.set_label(label)
    ax.coastlines()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)