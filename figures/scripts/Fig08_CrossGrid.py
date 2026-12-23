from figure_common_base import *
import matplotlib.patheffects as pe

fig, axes = plt.subplots(1, 3, figsize=(7.20, 3.55), layout='constrained')
rows = [(b, s) for b in SCOPE for s in ['fixed_5km2_w1', 'adaptive_base']]
comparisons = ['12.5m_vs_30m', '90m_vs_30m', '500m_vs_30m']
rowlabels = [n + ' / ' + s for n in NAMES for s in ['Fixed', 'Adaptive']]
for j, (metric, title) in enumerate([('RMSE', '(a) RMSE (lower = closer)'), ('Spearman', '(b) Spearman'), ('热点Jaccard', '(c) Hotspot Jaccard')]):
    mat = np.array([[next(q[metric] for q in A['5_cross_resolution'] if q['流域'] == b and q['情景'] == s and q['对比'] == comp) for comp in comparisons] for b, s in rows])
    upper = float(np.ceil(mat.max() * 10) / 10) if metric == 'RMSE' else 1.0
    ax = axes[j]
    im = ax.imshow(mat, aspect='auto', vmin=0, vmax=upper, cmap='cividis_r' if metric == 'RMSE' else 'cividis')
    for y in range(6):
        for x in range(3):
            rgba = im.cmap(im.norm(mat[y, x]))
            lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
            txt = 'white' if lum < .5 else '#202326'
            ax.text(x, y, f'{mat[y, x]:.3f}', ha='center', va='center', color=txt, fontsize=9,
                    path_effects=[pe.withStroke(linewidth=1.1, foreground='#202326' if txt == 'white' else 'white', alpha=.65)])
    ax.set(xticks=range(3), xticklabels=['12.5 / 30', '90 / 30', '500 / 30'], yticks=range(6), yticklabels=rowlabels if j == 0 else [], xlabel='Product-grid pair (m)', title=title)
    for y in [1.5, 3.5]:
        ax.axhline(y, color='white', lw=1.5)
    colorbar = fig.colorbar(im, ax=ax, fraction=.045, pad=.02)
    if metric == 'RMSE':
        ticks = list(np.arange(0, upper + 1e-9, .2))
        if not np.isclose(ticks[-1], upper):
            ticks.append(upper)
        colorbar.set_ticks(ticks)

save_figure(fig, 'CrossGrid', 'All 18 comparisons. Fixed and adaptive settings differ in threshold and weights; cross-scenario masks also differ.')
