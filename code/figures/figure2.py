"""Spatial and social Theil decomposition. Edit the controls below, then run this file."""
from matplotlib.patches import Patch
from matplotlib.colors import to_rgb
from common import INPUT, REGIONS, SHORT, COLOURS, np, pd, plt, save

B_LEGEND = "Between-group share"
C_LABEL = "Between-group share of eligible within-country Theil inequality (%)"
B_NUMBER_SIZE = 10
B_AXIS_SIZE = 11
B_BUBBLE_AREA = 1650  # maximum area, in points squared
SINGLE, CROSS = "#439ad2", "#9362bb"
SHARE = "share_of_eligible_within_country_theil"


def spatial_panel(ax, data):
    ax.set_title("A    Spatial decomposition of sufficiency ratio inequality", loc="left", fontsize=15)
    for i, (name, row) in enumerate(data.iterrows()):
        left = 0
        colour = np.array(to_rgb(COLOURS[i-1]))
        palette = ["#e8e8e8", "#bcbcbc", "#737373"] if i == 0 else [
            "white", .46 + .54*colour, colour]
        for fraction, fill in zip(row, palette):
            ax.barh(i, fraction*100, left=left, height=.81, color=fill, edgecolor="white")
            if fraction > .065:
                ax.text(left+fraction*50, i, f"{fraction:.0%}", ha="center", va="center",
                        color="white" if np.mean(to_rgb(fill)) < .53 else "#17242f", weight="bold")
            left += fraction*100
    ax.set_yticks(range(8), ["Global"] + SHORT)
    ax.set(xlim=(0,100), ylim=(7.55,-.55), xlabel="Share of Theil T (%)")
    ax.legend(handles=[Patch(color=c, label=l) for c,l in
                       zip(["#e8e8e8","#bcbcbc","#737373"],
                           ["Between regions","Between countries within regions","Within countries"])],
              loc="upper center", bbox_to_anchor=(.5,-.17), frameon=False, ncol=3, fontsize=10)


def social_panel(ax, data):
    ax.set_title("B    Social decomposition by region", loc="left", fontsize=15)
    size = (B_BUBBLE_AREA-270) / max(.8, data.max().max())
    for j in range(len(data.columns)+1):
        ax.axvline(j-.5, color="#abbaca" if j==6 else "#e5e9ef", lw=1.4 if j==6 else .7)
    for i, (_, row) in enumerate(data.iterrows()):
        for j, v in enumerate(row):
            ax.scatter(j, i, s=270+v*size, color=COLOURS[i], zorder=2)
            ax.text(j, i, f"{v:.0%}", ha="center", va="center", fontsize=B_NUMBER_SIZE,
                    weight="semibold", color="#111b29", zorder=3)
    ax.set_xticks(range(len(data.columns)), [x.replace(" x ", " × ") for x in data.columns],
                  rotation=43, ha="right", rotation_mode="anchor", fontsize=B_AXIS_SIZE)
    ax.set_yticks(range(7), SHORT, fontsize=B_AXIS_SIZE)
    ax.set(xlim=(-.55,13.55), ylim=(6.6,-.6))
    ax.tick_params(length=0, pad=8)
    ax.spines[:].set_visible(False)
    handles = [ax.scatter([], [], s=270+x*size, color="#bdc8d2") for x in [.2,.35,.5,.65,.8]]
    ax.legend(handles, ["20%","35%","50%","65%","80%"], title=B_LEGEND,
              loc="center left", bbox_to_anchor=(1.005,.5), frameon=False,
              handlelength=3, handleheight=2.2, labelspacing=2.25, borderpad=0)


def global_panel(ax, data):
    ax.set_title("C    Social decomposition within countries", loc="left", fontsize=15)
    names = [x.replace(" x ", " × ") for x in data.factor_label]
    for i, (_, row) in enumerate(data.iterrows()):
        value = 100*row[SHARE]
        ax.barh(i, value, height=.68, color=SINGLE if row.factor_type=="single" else CROSS)
        ax.text(value+.65, i, f"{value:.1f}%", va="center", weight="semibold")
    ax.axhline(5.5, lw=1, color="#a9b4bc")
    ax.set_yticks(range(len(names)), names)
    ax.set(xlim=(0,61), ylim=(len(names)-.45,-.55), xlabel=C_LABEL)
    ax.xaxis.label.set_size(10)
    ax.grid(axis="x", color="#e2e6eb")
    ax.legend(handles=[Patch(color=SINGLE,label="Single attribute"), Patch(color=CROSS,label="Cross-group")],
              frameon=False, loc="upper center", bbox_to_anchor=(.5,-.075), ncol=2)


if __name__ == "__main__":
    spatial = pd.read_csv(INPUT / "spatial.csv").set_index("region").loc[["Global"]+REGIONS]
    table = pd.read_csv(INPUT / "social.csv")
    summary = table[table.analytical_region=="Global"]
    by_region = table.pivot(index="analytical_region",columns="factor_label",values=SHARE)
    by_region = by_region.loc[REGIONS, summary.factor_label]
    assert np.allclose(spatial.sum(axis=1), 1) and by_region.shape == (7,14)
    assert np.isfinite(by_region).all().all()
    fig = plt.figure(figsize=(22,12))
    spatial_panel(fig.add_axes([.11,.58,.415,.35]), spatial)
    social_panel(fig.add_axes([.11,.085,.415,.35]), by_region)
    global_panel(fig.add_axes([.71,.12,.275,.81]), summary)
    save(fig, "Figure 2")
