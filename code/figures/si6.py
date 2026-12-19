"""Inequality of GDL-level sufficiency gaps, scaled within each metric."""
from common import INPUT, REGIONS, SHORT, pd, plt, save


if __name__ == "__main__":
    d = pd.read_csv(INPUT/"inequality.csv").set_index("group").loc[["Global"]+REGIONS]
    scaled = (d-d.min()) / (d.max()-d.min())
    fig, ax = plt.subplots(figsize=(10,6.6),layout="constrained")
    im = ax.imshow(scaled, cmap="BuPu", aspect="auto", vmin=0, vmax=1)
    for i, row in enumerate(d.to_numpy()):
        for j, v in enumerate(row):
            ax.text(j,i,f"{v:.3f}", ha="center",va="center",fontsize=13,
                    color="white" if scaled.iat[i,j]>.61 else "#17212b")
    ax.set_xticks(range(4),["Gini","Theil T","Atkinson","Palma"])
    ax.set_yticks(range(8),["Global"]+SHORT)
    ax.tick_params(length=0,pad=10)
    ax.spines[:].set_visible(False)
    ax.set_title("Inequality in the sufficiency gap")
    fig.colorbar(im,ax=ax,shrink=.89,label="Column-scaled intensity")
    save(fig,"SI6")
