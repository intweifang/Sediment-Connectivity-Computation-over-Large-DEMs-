from figure_common_base import *
import matplotlib.patheffects as pe

fig, ax = plt.subplots(figsize=(7.20, 3.45), layout='constrained')
z = np.array([[next(q['阈值km2'] for q in A['1_threshold_selection'] if q['流域'] == b and q['分辨率'] == r) for r in RES] for b in SCOPE])
im = ax.imshow(z, cmap='cividis', vmin=0, vmax=80, aspect='auto')
for i, b in enumerate(SCOPE):
    for j, r in enumerate(RES):
        row = next(q for q in A['1_threshold_selection'] if q['流域'] == b and q['分辨率'] == r)
        mode = 'D' if row['选取方法'] == 'constant_stream_drop' else 'P'
        rgba = plt.get_cmap('cividis')(z[i, j] / 80)
        lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
        txt = 'white' if lum < .5 else '#202326'
        ax.text(j, i, f'{z[i, j]:.2f}\n{mode}', ha='center', va='center', color=txt, fontsize=10.5,
                path_effects=[pe.withStroke(linewidth=1.2, foreground='#202326' if txt == 'white' else 'white', alpha=.65)])
ax.set(xticks=range(4), xticklabels=[r.replace('m', ' m') for r in RES], yticks=range(3), yticklabels=NAMES,
       xlabel='DEM product / computational grid', title='Selected contributing-area thresholds')
fig.colorbar(im, ax=ax, label='Selected threshold (km$^2$)', fraction=.045, pad=.03)

save_figure(fig, 'Thresholds', 'D=constant_stream_drop, P=piecewise_change_point. Labels identify recorded outcomes, not verified optimality.')
