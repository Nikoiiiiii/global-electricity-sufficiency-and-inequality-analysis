"""Plot the original sensitivity panels using the archived summary tables."""
import seaborn as sns
from common import ROOT, np, pd, plt, save

REGION_ORDER = [
    'Sub-Saharan Africa', 'South Asia', 'Eastern and South-eastern Asia',
    'Northern Africa and Western Asia', 'Latin America and the Caribbean',
    'Europe', 'Northern America and Oceania'
]
REGION_SHORT = {
    'Sub-Saharan Africa':'SSA', 'South Asia':'South Asia',
    'Eastern and South-eastern Asia':'E & SE Asia',
    'Northern Africa and Western Asia':'N. Africa & W. Asia',
    'Latin America and the Caribbean':'Latin America & Caribbean',
    'Europe':'Europe', 'Northern America and Oceania':'N. America & Oceania'
}
REGION_COLORS = {
    'Sub-Saharan Africa':'#B2182B', 'South Asia':'#EF8A62',
    'Eastern and South-eastern Asia':'#67A9CF',
    'Northern Africa and Western Asia':'#D9A441',
    'Latin America and the Caribbean':'#5AB4AC',
    'Europe':'#8073AC', 'Northern America and Oceania':'#2166AC'
}


def make_figure(s, st, ame):
    sns.set_theme(style='whitegrid',font='DejaVu Sans')
    fig,axes=plt.subplots(2,2,figsize=(13,9.8),constrained_layout=True)
    # A: lower threshold response by region
    ax=axes[0,0]
    for r in REGION_ORDER:
        z=s[(s.scope==r)&(s.threshold_type=='lower')]
        ax.plot(z.threshold,z.gap,marker='o',lw=1.8,label=REGION_SHORT[r],color=REGION_COLORS[r])
    ax.axvline(300,color='0.25',ls='--',lw=1); ax.set(title='A  Lower-threshold response',xlabel='Lower threshold (kWh/cap/year)',ylabel='Below-floor population share')
    ax.legend(fontsize=7.5,ncol=2,frameon=False,loc='lower left', bbox_to_anchor=(0, 1.15))
    # B: upper response
    ax=axes[0,1]
    for r in REGION_ORDER:
        z=s[(s.scope==r)&(s.threshold_type=='upper')]
        ax.plot(z.threshold,z.excess,marker='o',lw=1.8,label=REGION_SHORT[r],color=REGION_COLORS[r])
    ax.axvline(5000,color='0.25',ls='--',lw=1); ax.set(title='B  Upper-threshold response',xlabel='Upper threshold (kWh/cap/year)',ylabel='Above-ceiling population share')
    # C rank robustness
    ax=axes[1,0]
    z=st[st.indicator.isin(['gap','deficit'])]
    for metric,color in [('gap','#B2182B'),('deficit','#D98C00')]:
        q=z[z.indicator==metric]; ax.plot(q.threshold,q.spearman_vs_baseline,marker='o',lw=2,label=metric.capitalize(),color=color)
    ax.axvline(300,color='0.25',ls='--',lw=1); ax.set_ylim(.7,1.01); ax.set(title='C  GDL rank stability',xlabel='Lower threshold (kWh/cap/year)',ylabel='Spearman correlation vs 300')
    ax.legend(frameon=False)
    # D AME stability, gap only for compactness
    ax=axes[1,1]
    labels={'SES_raw':'SES','rural':'Rurality','education':'Education','female_share':'Female share'}
    colors={'SES_raw':'#5AB4AC','rural':'#2166AC','education':'#8073AC','female_share':'#B2182B'}
    for v in labels:
        q=ame[(ame.indicator=='gap')&(ame.variable==v)]
        ax.plot(q.threshold,q.ame,marker='o',lw=1.8,label=labels[v],color=colors[v])
        ax.fill_between(q.threshold,q.ame_low,q.ame_high,color=colors[v],alpha=.10)
    ax.axhline(0,color='0.35',lw=.8); ax.axvline(300,color='0.25',ls='--',lw=1)
    ax.set(title='D  Social-gradient stability (Gap)',xlabel='Lower threshold (kWh/cap/year)',ylabel='Average marginal effect per 1 SD')
    ax.legend(fontsize=8,frameon=False,ncol=2)
    for ax in axes.flat:
        ax.spines[['top','right']].set_visible(False)
    save(fig, "SI3")


if __name__ == "__main__":
    tables = ROOT / "validation" / "threshold" / "intermediate"
    make_figure(
        pd.read_csv(tables / "threshold_regional_full_summary.csv"),
        pd.read_csv(tables / "threshold_rank_stability.csv"),
        pd.read_csv(tables / "threshold_fractional_logit_ame.csv"),
    )
