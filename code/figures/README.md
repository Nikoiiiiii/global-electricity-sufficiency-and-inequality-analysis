# Electricity sufficiency figures

To change **Figure 2**, open [figure2.py](figure2.py). Edit `B_LEGEND`, `C_LABEL`, `B_NUMBER_SIZE` or `B_AXIS_SIZE` at the top, then run the commands below from the repository root. The script assembles all three panels. No notebook, model fit or Photoshop step is needed.

```sh
python -m pip install -r code/figures/requirements.txt
python code/figures/figure2.py
```

The default output is **results/figures/**. Each run writes a 350 dpi PNG and an SVG with editable text. Re-running replaces the corresponding outputs. To change formats, resolution or destination, edit [common.py](common.py) or set the environment variables `FIG_FORMATS` (e.g. `png,svg,pdf`), `FIG_DPI` and `FIG_OUT`. Fonts and layout may differ by system.

## Run several figures

```sh
python code/figures/render.py
python code/figures/render.py --only figure2 figure3 si5
```

The first command produces seven complete figures and Figure 1D–F using repository data. The second is an example for a subset. For maps and raster diagnostics install the two optional libraries and pass the external files.

```sh
python -m pip install geopandas rasterio
python code/figures/render.py --boundaries "/path/to/GDL Shapefiles V4.shp" --raster "/path/to/EC2015.tif"
```

Keep the .dbf, .shx and .prj with the .shp. A GeoPackage with GDLcode and a defined CRS also works. SI1 reads the original 2015 electricity raster in kWh and needs temporary disk space for a memory-mapped float array (about 2.3 GB). See the [electricity dataset](https://doi.org/10.6084/m9.figshare.17004523) and [data notes](../../data/README.md). The source raster and GDL boundaries are distributed separately.

## Files and provenance

These are editable renderings of the manuscript figures. The main panels were originally assembled in several applications. The scripts reconstruct those layouts from the archived numerical results. Historical analysis notebooks remain in the adjacent RQ directories. The CSVs in [inputs](inputs) are fixed plot inputs. Refresh them after changing a model or definition. Running the renderer alone does not recalculate those analyses.

| Manuscript file | Script | Inputs and decisions |
|---|---|---|
| Figure 1 | [figure1.py](figure1.py) | A–C use the processed 2015 sufficiency CSV and GDL boundaries. D–F use RQ1 corridor, breadth–depth and inequality summaries. The y-axis in E averages normalised shortfalls over everyone. The historical bubble count multiplies total regional population by the weighted gap estimated from valid units. Panel D uses valid population for its shares. |
| Figure 2 | [figure2.py](figure2.py) | RQ2 spatial and social decomposition summaries. The values in B and C are the between-group shares of eligible within-country Theil T. The legend and plotted bubbles use the same size mapping. |
| Figure 3 | [figure3.py](figure3.py) | M4 estimates and intervals. Ratio effects are percentage changes, gap and deficit effects are average marginal effects in percentage points. C uses six interactions per region, with Benjamini–Hochberg adjustment across the 42 raw p-values. The eight-interaction exploratory tables use a different family. |
| Figure 4 | [figure4.py](figure4.py) | Regional coefficients and q-values from the RQ4 outcome comparison workbook. Global ratio estimates come from RQ4 Table 6. The eight global gap and deficit estimates and q-values are transcribed at the precision of SI S12. OS labels the two extreme coefficients in the three-country Northern America and Oceania models. Those estimates are unstable. |
| SI1 | [si1.py](si1.py) | Reconstructed raster diagnostics. The map uses a downsampled display. The distribution and percentiles use all positive cells. This run reports P99 of about 4.18 GWh and a top 1% share of 50.2%. The earlier graphic reported 4.19 GWh and 50.1%. Check binning, percentile conventions and the raster version before substituting this graphic. |
| SI3 | [si3.py](si3.py) | Plotting function adapted from threshold validation, using the three archived summary tables. |
| SI4 | [si4.py](si4.py) | Plotting function adapted from non-residential load validation. The baseline uses retained pixel population. |
| SI5 | [si5.py](si5.py) | Reconstructed paired estimates and 95% confidence intervals from official-data validation Tables 1 and 3. |
| SI6 | [si6.py](si6.py) | RQ1 inequality table. Each column has its own colour scaling. |

SI numbers refer to the image filenames. SI2 is outside the scope of this collection. The SI1 and Figure 1 map layers are rasterised in the SVG outputs. Labels remain editable. Test environment was Python 3.13 with Matplotlib 3.10.8 and pandas 3.0.1.
