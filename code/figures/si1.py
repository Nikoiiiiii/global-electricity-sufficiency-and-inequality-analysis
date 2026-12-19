"""Reconstruct raster coverage and the positive-cell distribution from EC2015.tif."""
import argparse
from tempfile import TemporaryDirectory
from pathlib import Path
from matplotlib.colors import LogNorm
import rasterio
from rasterio.windows import Window
from common import np, plt, save


def draw(path):
    # Use a disk-backed array to avoid loading the complete raster into RAM.
    with rasterio.open(path) as src, TemporaryDirectory() as tmp:
        values = np.memmap(Path(tmp) / "positive", "float32", "w+", shape=src.width * src.height)
        n = valid = 0
        total = 0.
        for row in range(0, src.height, 256):
            tile = src.read(1, window=Window(0, row, src.width, min(256, src.height-row)), masked=True)
            a = tile.compressed()
            a = a[np.isfinite(a)]
            if (a < 0).any():
                raise ValueError("Unexpected negative electricity values")
            valid += len(a)
            pos = a[a > 0] / 1000.0
            total += pos.sum(dtype="float64")
            values[n:n+len(pos)] = pos
            n += len(pos)
        if not n:
            raise ValueError("No valid positive cells")
        grid = src.read(1, out_shape=(round(3000*src.height/src.width), 3000), masked=True) / 1000.0
        data = values[:n]
        p1, p50, p95, p99, p999 = np.percentile(data, [1, 50, 95, 99, 99.9], overwrite_input=True)
        bins = np.geomspace(.01, float(data.max()) * 1.000001, 112)
        counts, _ = np.histogram(data, bins)
        counts[0] += n - counts.sum()  # include the small tail below 0.01 MWh
        top = data[data >= p99].sum(dtype="float64") / total
        del data, values
    print(valid, n, total / 1e6, p50, p99, top)
    fig, (ax, hist) = plt.subplots(2, 1, figsize=(12, 11), layout="constrained")
    cm = plt.get_cmap("cividis").with_extremes(under="#dddddd", bad="white")
    image = ax.imshow(np.ma.where(grid == 0, p1/2, grid), norm=LogNorm(p1, p999),
                      cmap=cm, interpolation="nearest")
    ax.set_axis_off()
    ax.set_title("A   Spatial coverage and cell-level consumption", loc="left")
    fig.colorbar(image, ax=ax, orientation="horizontal", pad=.01, fraction=.05,
                 label="Annual consumption (MWh per 1-km cell)   ·   Grey = zero, white = no data")
    hist.stairs(100*counts/n, bins, fill=True, color="#457991")
    hist.set(xscale="log", xlabel="Annual consumption per positive 1-km cell (MWh)",
             ylabel="Positive cells per log bin (%), first bin includes values below 0.01", xlim=(bins[0], bins[-1]))
    hist.set_title("B   Distribution and upper-tail influence", loc="left")
    hist.set_ylim(0, 1.4*100*counts.max()/n)
    hist.text(.02,.96, f"Valid cells  {valid:,}\nPositive cells  {n:,}\nTotal  {total/1e6:,.1f} TWh",
              transform=hist.transAxes, va="top", bbox=dict(fc="white", ec="none", alpha=.9))
    for x, label, c, h in [(p50,"50","#246190",.93),(p95,"95","#368254",.77),
                           (p99,"99","#be671e",.84),(p999,"99.9","#ba355c",.67)]:
        hist.axvline(x, color=c)
        hist.text(x, h, f" P{label}\n {x:,.1f}", transform=hist.get_xaxis_transform(), color=c)
    hist.text(.97,.45, f"Top 1% share  {top:.1%}", ha="right", bbox=dict(fc="white", ec="none",alpha=.92), transform=hist.transAxes)
    save(fig, "SI1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("raster", type=Path, help="Original 2015 electricity raster in kWh")
    draw(parser.parse_args().raster)
