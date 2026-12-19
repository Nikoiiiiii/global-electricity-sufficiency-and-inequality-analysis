"""Plot the original sensitivity panels using the archived summary tables."""
import seaborn as sns
from common import ROOT, np, pd, plt, save

SCENARIOS = [
    ('baseline', 'Baseline'),
    ('low_density_5', 'Exclude lowest 5% density'),
    ('low_density_10', 'Exclude lowest 10% density'),
    ('high_ecpc_1', 'Exclude highest 1% ECpc'),
    ('high_ecpc_5', 'Exclude highest 5% ECpc'),
]
REGION_ORDER = [
    'Sub-Saharan Africa', 'South Asia', 'Eastern and South-eastern Asia',
    'Northern Africa and Western Asia', 'Latin America and the Caribbean',
    'Europe', 'Northern America and Oceania'
]
REGION_SHORT = {
    'Sub-Saharan Africa': 'SSA', 'South Asia': 'South Asia',
    'Eastern and South-eastern Asia': 'E & SE Asia',
    'Northern Africa and Western Asia': 'N. Africa & W. Asia',
    'Latin America and the Caribbean': 'Latin America & Caribbean',
    'Europe': 'Europe', 'Northern America and Oceania': 'N. America & Oceania'
}
REGION_COLORS = {
    'Sub-Saharan Africa': '#B2182B', 'South Asia': '#EF8A62',
    'Eastern and South-eastern Asia': '#67A9CF',
    'Northern Africa and Western Asia': '#D9A441',
    'Latin America and the Caribbean': '#5AB4AC',
    'Europe': '#8073AC', 'Northern America and Oceania': '#2166AC'
}


def make_figure(regional, stability, ame):
    sns.set_theme(style='whitegrid', font='DejaVu Sans')
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.4), constrained_layout=True)
    x = np.arange(len(SCENARIOS))
    xlabels = ['Baseline', 'Low-density\n5%', 'Low-density\n10%',
               'High-ECpc\n1%', 'High-ECpc\n5%']
    for ax, metric, title, ylabel in [
        (axes[0, 0], 'gap', 'A  Regional insufficiency gap', 'Population share'),
        (axes[0, 1], 'excess', 'B  Regional excessive consumption', 'Population share')]:
        for region in REGION_ORDER:
            z = regional[regional.region == region].set_index('scenario').reindex([s for s, _ in SCENARIOS])
            ax.plot(x, z[metric], marker='o', ms=4, lw=1.7,
                    label=REGION_SHORT[region], color=REGION_COLORS[region])
        ax.set_title(title, loc='left', fontweight='bold')
        ax.set_ylabel(ylabel); ax.set_xticks(x, xlabels)
        ax.tick_params(axis='x', labelsize=8)
    axes[0, 0].legend(fontsize=7.3, ncol=2, frameon=False, loc='lower left', bbox_to_anchor=(0,1.15))
    ax = axes[1, 0]
    for metric, colour in [('gap', '#B2182B'), ('deficit', '#D98C00'), ('excess', '#2166AC')]:
        z = stability[stability.indicator == metric].set_index('scenario').reindex([s for s, _ in SCENARIOS])
        ax.plot(x, z.spearman_vs_baseline, marker='o', lw=2, label=metric.capitalize(), color=colour)
    minrho = stability.spearman_vs_baseline.min()
    ax.set_ylim(max(0, minrho - 0.04), 1.005)
    ax.set_xticks(x, xlabels); ax.tick_params(axis='x', labelsize=8)
    ax.set_ylabel('Spearman correlation vs baseline')
    ax.set_title('C  GDL rank stability', loc='left', fontweight='bold')
    ax.legend(frameon=False, ncol=3, fontsize=8)
    ax = axes[1, 1]
    labels = {'SES_raw': 'SES', 'rural': 'Rurality', 'education': 'Education',
              'female_share': 'Female share'}
    colours = {'SES_raw': '#5AB4AC', 'rural': '#2166AC',
               'education': '#8073AC', 'female_share': '#B2182B'}
    for v, label in labels.items():
        z = ame[(ame.indicator == 'gap') & (ame.variable == v)].set_index('scenario').reindex([s for s, _ in SCENARIOS])
        ax.plot(x, z.ame, marker='o', lw=2, label=label, color=colours[v])
    ax.axhline(0, color='0.35', lw=0.8)
    ax.set_xticks(x, xlabels); ax.tick_params(axis='x', labelsize=8)
    ax.set_ylabel('Average marginal effect')
    ax.set_title('D  Fractional-logit estimates for Gap', loc='left', fontweight='bold')
    ax.legend(frameon=False, ncol=2, fontsize=8, loc="center", bbox_to_anchor=(.5,.7))
    save(fig, "SI4")


if __name__ == "__main__":
    tables = ROOT / "validation" / "nonresidential_load" / "intermediate"
    make_figure(
        pd.read_csv(tables / "regional_summary.csv"),
        pd.read_csv(tables / "rank_and_hotspot_stability.csv"),
        pd.read_csv(tables / "fractional_logit_ame.csv"),
    )
