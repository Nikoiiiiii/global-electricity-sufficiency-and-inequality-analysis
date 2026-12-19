"""Paired data-source estimates and 95% confidence intervals."""
from common import ROOT, np, pd, plt, save

TABLES = ROOT / "validation/official_data_rurality/intermediate/RQ3_RQ4_official_validation"
SOURCES = {"Study estimate": "#467bb2", "Official total": "#db514f"}
PANELS = [("Table_1_RQ3_coefficients.csv", "A    RQ3 social gradients"),
          ("Table_3_RQ4_interactions.csv", "B    RQ4 contextual moderation")]


if __name__ == "__main__":
    fig, axes = plt.subplots(2, 1, figsize=(11,8), layout="constrained")
    for ax,(file,title) in zip(axes, PANELS):
        table = pd.read_csv(TABLES/file)
        names = table.effect.drop_duplicates()
        assert len(names)==4
        for (source, colour), offset in zip(SOURCES.items(), [.13,-.13]):
            d = table[table.source==source].set_index("effect").loc[names]
            ax.errorbar(d.estimate, np.arange(len(names))+offset,
                        xerr=[d.estimate-d.ci_low,d.ci_high-d.estimate],
                        fmt="o", capsize=5, lw=1.8, markersize=8, color=colour, label=source)
        ax.set_yticks(range(4), names)
        ax.set_ylim(3.5,-.5)
        ax.axvline(0, ls="--", lw=1, color="#555")
        ax.grid(axis="x",alpha=.18)
        ax.set_title(title,loc="left")
        ax.set_xlabel("Coefficient in log sufficiency ratio" if ax==axes[0] else "Interaction coefficient")
    axes[0].legend(loc="lower right", bbox_to_anchor=(1,1.02), ncol=2, frameon=False)
    save(fig,"SI5")
