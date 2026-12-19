"""Figure 1. Supply GDL V4 boundaries for maps. Without them only D–F are exported."""
import argparse
from matplotlib.colors import TwoSlopeNorm, Normalize
from common import ROOT, INPUT, REGIONS, SHORT, COLOURS, np, pd, plt, save

BUBBLE_MAX = 1050
FLOOR = 300  # label for the archived indicators, in kWh/cap/year


def maps(axes, path):
    import geopandas as gpd
    shapes = gpd.read_file(path)[["GDLcode", "geometry"]].to_crs(4326)
    shapes.geometry = shapes.geometry.simplify(.035)
    values = pd.read_csv(ROOT / "data/processed/global_SE_EC_sufficiency_2015.csv")
    shapes = shapes.merge(values, on="GDLcode", how="left", validate="many_to_one")
    specs = [
        ("ratio", "RdBu", TwoSlopeNorm(0,-3,2)),
        ("gap", "Reds", Normalize(0,1)),
        ("excess", "Purples", Normalize(0,1)),
    ]
    for ax, letter, (metric, cmap, norm) in zip(axes, "ABC", specs):
        col = "sufficiency_"+metric
        if not shapes[col].notna().any():
            raise ValueError("No matching GDL codes in the boundary file")
        if metric == "ratio":
            shapes[col] = np.log10(shapes[col].clip(lower=.001))
        shapes.plot(column=col, cmap=cmap, norm=norm, ax=ax, linewidth=0, rasterized=True,
                    missing_kwds={"color":"#d7d7d7"}, aspect="equal")
        ax.set(title=f"{letter}    Sufficiency {metric}", xlim=(-180,180), ylim=(-60,86))
        ax.tick_params(labelsize=9)
        cb = ax.figure.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),
                                cax=ax.inset_axes([.48,.095,.42,.027]), orientation="horizontal")
        if metric == "ratio":
            cb.set_ticks([-3,-1,0,1,2], labels=["0.001","0.1","1","10","100"])
        cb.ax.tick_params(labelsize=8, length=2)
        ax.text(.02,.07,"Grey = no data", transform=ax.transAxes, fontsize=9)


def statistics(axes):
    d = pd.read_csv(INPUT / "coverage.csv").set_index("analytical_region").loc[REGIONS]
    g = pd.read_csv(INPUT / "inequality.csv").set_index("group").gini_population_weighted
    labels = ["SSA","N. Africa & W. Asia","South Asia","E. & SE Asia","Europe",
              "Latin America & Caribbean","N. America & Oceania"]
    ax, bubble, bars = axes
    left = np.zeros(7)
    for col, colour, name in zip(["below_floor_share","within_corridor_share","above_ceiling_share"],
                                 ["#ed5f5f","#afd3e7","#9a72c7"],
                                 ["Below floor","Within corridor","Above ceiling"]):
        ax.barh(range(7), d[col], left=left, color=colour, label=name)
        left += d[col].to_numpy()
    assert np.allclose(left,1)
    ax.set_yticks(range(7),labels)
    ax.set(xlim=(0,1),ylim=(6.6,-.6), title="D    Regional corridor composition")
    ax.legend(loc="upper center", bbox_to_anchor=(.5,-.1), fontsize=10, frameon=False, ncol=3)
    # The historical bubble count is the regional population times the weighted gap.
    sizes = d.below_floor_population_size
    def area(n):
        return 55 + n / sizes.max() * (BUBBLE_MAX-55)
    offsets = [(-35,4),(15,15),(20,3),(-16,18),(0,22),(-16,-20),(17,4)]
    for i, (_, r) in enumerate(d.iterrows()):
        xy = (r.below_floor_share, r.sufficiency_deficit_pop_weighted_mean)
        bubble.scatter(*xy,s=area(r.below_floor_population_size),color=COLOURS[i],
                       edgecolors="white",alpha=.9,clip_on=False)
        dx,dy = offsets[i]
        bubble.annotate(labels[i], xy, xytext=(dx,dy), textcoords="offset points",
                        ha="right" if dx < 0 else "left", fontsize=9,
                        arrowprops=dict(arrowstyle="-",color="#778899"))
    handles = [bubble.scatter([],[],s=area(n),color="#aaa") for n in (1e8,5e8,1e9)]
    bubble.legend(handles, ["100 million","500 million","1 billion"], fontsize=8,
                  title="Below-floor population",title_fontsize=9, loc="lower right",
                  labelspacing=2.25, borderpad=1.8, handletextpad=1.4)
    bubble.set(xlim=(-.02,1),ylim=(-.025,.96),xlabel=f"Population share below {FLOOR} kWh/cap/year",
               ylabel="Mean normalised deficit", title="E    Breadth and depth by region")
    bubble.grid(alpha=.22)
    marks=bars.bar(range(7),g.loc[REGIONS],color=COLOURS)
    bars.bar_label(marks, fmt="%.2f",padding=4)
    bars.axhline(g["Global"],ls="--",color="#555",label=f"Global = {g['Global']:.3f}")
    bars.set_xticks(range(7),["SSA","N. Africa\n& W. Asia","South\nAsia","E. & SE\nAsia",
                              "Europe","L. America\n& Caribbean","N. America\n& Oceania"],fontsize=9)
    bars.set(ylim=(0,1),ylabel="Gini",title="F    Inequality in the sufficiency gap")
    bars.legend(loc="upper left",frameon=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--boundaries", help="GDL Shapefiles V4 .shp or GeoPackage with GDLcode")
    args = parser.parse_args()
    fig, axes = plt.subplots(3, 2 if args.boundaries else 1, squeeze=False,
                             figsize=(19 if args.boundaries else 9,13), layout="constrained")
    fig.get_layout_engine().set(hspace=.09, wspace=.03)
    if args.boundaries:
        maps(axes[:,0], args.boundaries)
    statistics(axes[:,-1])
    save(fig, "Figure 1" if args.boundaries else "Figure 1 DEF")
