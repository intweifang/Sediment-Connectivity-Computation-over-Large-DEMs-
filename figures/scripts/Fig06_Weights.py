from figure_common_base import *

fig, axes = plt.subplots(2, 3, figsize=(7.20, 4.45), layout='constrained')
for j, b in enumerate(SCOPE):
    for i, r in enumerate(RES):
        rows = [W[r, b, s] for s in ['低', '基准', '高']]
        base = rows[1]['IC均值']
        axes[0, j].plot(range(3), [q['IC均值'] - base for q in rows], MARKERS[i] + '-', color=COLORS[i], label=r.replace('m', ' m'), ms=5)
        axes[1, j].plot(range(3), [q['IC标准差'] for q in rows], MARKERS[i] + '-', color=COLORS[i], ms=5)
    axes[0, j].set_title(f'({chr(97 + j)}) {NAMES[j]}')
    axes[0, j].axhline(0, color='#777', lw=.7, ls='--')
    axes[1, j].set_ylim(.63, .83)
    for ax in axes[:, j]:
        ax.set_xticks(range(3), ['Low', 'Base', 'High'])
        clean(ax)
    axes[1, j].set_xlabel('Recorded weight scenario')
axes[0, 0].set_ylabel('Mean IC shift from base')
axes[1, 0].set_ylabel('Spatial IC standard deviation')
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='outside lower center', ncol=4, frameon=False)

save_figure(fig, 'Weights', 'No weight multipliers are assumed. SD values are spatial summary statistics; no confidence intervals are inferred.')
