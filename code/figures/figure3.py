"""Adjusted social gradients, regional effects and 42 interaction tests."""
from common import INPUT, REGIONS, SHORT, np, pd, plt, save, stars
from matrices import OUTCOMES, TITLES, INK, matrix

VARIABLES = ["SES_raw","rural","education","female_share","log_GDP_pc","log_population","total_HDD","total_CDD"]
LABELS = ["SES","Rurality","Education","Female share","GDP pc","Population","HDD","CDD"]
INTERACTIONS = ["Rurality x SES", "Rurality x Education", "Female share x SES",
                "Female share x Education", "SES x Education", "Female share x Rurality"]
LIMITS = [65,27,23]


def forest(ax, d, j):
    d = d[d.region=="Global"].set_index("variable").loc[VARIABLES]
    ax.axvline(0,color="#9eaeba",lw=1)
    ax.grid(axis="x",alpha=.24)
    for i, row in enumerate(d.itertuples()):
        ax.plot([row.lo,row.hi],[i,i],color=INK[j],lw=2.4,alpha=.55)
        ax.scatter(row.effect,i,s=46,color=INK[j],edgecolor="white",zorder=3)
        ax.annotate(f"{row.effect:+.1f}"+(" pp" if j else "%"),(row.effect,i),
                    xytext=(0,-14),textcoords="offset points",ha="center",fontsize=9)
        ax.text(row.hi,i-.1,stars(row.p_value),ha="center",color="#c42527",weight="bold")
    ax.set_yticks(range(8),LABELS if j==0 else [""]*8)
    ax.set_ylim(7.65,-.6)
    ax.margins(x=.14)
    ax.set_title(TITLES[j],color=INK[j])
    ax.set_xlabel("Change per SD (%)" if not j else "Marginal effect (pp)")


def interaction_panel(ax):
    d = pd.read_csv(INPUT/"interactions.csv").set_index(["region","interaction"])
    for i,label in enumerate(INTERACTIONS):
        for j,region in enumerate(REGIONS):
            r = d.loc[(region,label)]
            b,q = r.coef_interaction_log_points,r.q_value
            ax.scatter(j,i,marker="^" if b>0 else "v",s=110 if q<.05 else 60,
                       color="#2177ae" if q<.05 else "#cfdae1")
            if q<.05:
                prob = "q<0.001" if q<.001 else f"q={q:.3f}"
                ax.text(j,i-.19,f"{b:+.2f}\n{prob}",ha="center",va="bottom",fontsize=8)
    ax.set_yticks(range(6),[s.replace(" x "," × ") for s in INTERACTIONS],fontsize=10)
    ax.set_xticks(range(7),["SSA","N. Africa\n& W. Asia","South\nAsia","E. & SE\nAsia","Europe",
                             "L. America\n& Carib.","N. America\n& Oceania"],fontsize=8)
    ax.set(xlim=(-.5,6.5),ylim=(5.45,-.9),xlabel="▲ Positive     ▼ Negative     Blue indicates FDR q < 0.05")
    ax.grid(alpha=.18)
    ax.set_title("C    Social interactions",loc="left")


if __name__ == "__main__":
    table = pd.read_csv(INPUT / "effects.csv")
    fig = plt.figure(figsize=(21,12),layout="constrained")
    top,bottom = fig.subfigures(2,1,height_ratios=[1,1.2],hspace=.07)
    sub = top.add_gridspec(1,4,width_ratios=[1,1,1,2.25],wspace=.055)
    axes = bottom.subplots(1,3)
    for j, outcome in enumerate(OUTCOMES):
        part = table[table.outcome==outcome]
        forest(top.add_subplot(sub[j]), part, j)
        def grid(field):
            return part.pivot(index="region", columns="variable", values=field).loc[REGIONS,VARIABLES[:4]].to_numpy()
        matrix(axes[j],grid("effect"),grid("p_value"),SHORT if j==0 else [""]*7,
               LABELS[:4],LIMITS[j],1,TITLES[j]+(" (pp)" if j else " (%)"),INK[j])
    interaction_panel(top.add_subplot(sub[3]))
    top.suptitle("A    Global associations", x=.01,ha="left",fontsize=15,weight="bold")
    bottom.suptitle("B    Regional associations", x=.01,ha="left",fontsize=15,weight="bold")
    save(fig,"Figure 3")
