from figure_common_base import *

fig, axes = plt.subplots(2, 3, figsize=(7.20, 4.45), layout='constrained')
for j, b in enumerate(SCOPE):
    for i, r in enumerate(RES):
        rows = sorted([q for q in A['4_threshold_sensitivity'] if q['流域'] == b and q['分辨率'] == r], key=lambda q: q['阈值km2'])
        xx = [q['阈值km2'] / I[r, b]['选定阈值km2'] for q in rows]
        axes[0, j].plot(xx, [q['Spearman'] for q in rows], MARKERS[i] + '-', color=COLORS[i], label=r.replace('m', ' m'), ms=4)
        axes[1, j].plot(xx, [q['Jaccard'] for q in rows], MARKERS[i] + '-', color=COLORS[i], ms=4)
    axes[0, j].set_title(f'({chr(97 + j)}) {NAMES[j]}')
    for ax in axes[:, j]:
        ax.axvline(1, color='#555', lw=.8, ls='--')
        ax.set(xscale='log', ylim=(.15, 1.035), xlim=(.06, 1.6))
        ax.set_xticks([.1, .2, .5, 1.0])
        ax.set_xticklabels(['0.1', '0.2', '0.5', '1'])
        ax.xaxis.set_minor_locator(plt.NullLocator())
        clean(ax)
    axes[1, j].set_xlabel(r'Tested / selected threshold ($\tau/\tau_*$)')
axes[0, 0].set_ylabel('Spearman correlation')
axes[1, 0].set_ylabel('Recorded Jaccard')
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='outside lower center', ncol=4, frameon=False)

save_figure(fig, 'ThresholdSensitivity', 'Actual tested settings, not equal perturbation intervals. Small 30 m and Middle 90 m have three points; the other ten settings have four (46 records).')
