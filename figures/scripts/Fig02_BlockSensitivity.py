from figure_common_base import *

fig, axes = plt.subplots(2, 3, figsize=(7.20, 4.45), layout='constrained')
for j, r in enumerate(RES[:3]):
    for i, b in enumerate(BASE):
        rows = [C[r, b, k] for k in [256, 512, 1024]]
        axes[0, j].plot([256, 512, 1024], [z['M3_RMSE'] for z in rows], MARKERS[i] + '-', color=COLORS[i], label=['Small', 'Middle', 'Large'][i], ms=5)
        axes[1, j].plot([256, 512, 1024], [z['M3_不可达'] / 1e6 for z in rows], MARKERS[i] + '-', color=COLORS[i], ms=5)
    axes[0, j].set_title(f'({chr(97 + j)}) {r.replace("m", " m")}')
    axes[1, j].axhline(0, color='#555', ls='--', lw=1)
    for ax in axes[:, j]:
        ax.set_xticks([256, 512, 1024])
        ax.set_ylim(bottom=0)
        clean(ax)
    axes[1, j].set_xlabel('Block size (cells)')
axes[0, 0].set_ylabel('M3 IC RMSE')
axes[1, 0].set_ylabel('New unreachable cells (million)')
handles, labels = axes[0, 0].get_legend_handles_labels()
handles = handles + [Line2D([0], [0], color='#555', ls='--', lw=1, label='M4 = 0')]
fig.legend(handles, labels + ['M4 = 0'], loc='outside lower center', ncol=4, frameon=False)

save_figure(fig, 'BlockSensitivity', 'Only 12.5/30/90 m shown. M4 RMSE is reported in the tables; dashed line shows zero new unreachable cells.')
