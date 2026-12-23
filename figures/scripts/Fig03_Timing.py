from figure_common import *

# Figure 4 (logical), asset Figure_3.pdf:
# fair paired timing on the common nine-configuration graph.
rows = load_csv('fair_timing_ratios.csv')
configs = [r['config'] for r in rows]
assert configs == [f'{r}m_{d}' for r in ['12.5','30','90'] for d in ['Small','Middle','Large']]
x = np.arange(len(configs))
def col(name):
    return np.array([float(r[name]) for r in rows])

down = col('M0_over_M1_downstream')
complete = col('M0_over_M1_complete_ic')
m2 = col('M2_over_M1_complete_ic')
m3 = col('M3_over_M1_complete_ic')
m4 = col('M4_over_M1_complete_ic')

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.7), layout='constrained')
ax = axes[0]
ax.bar(x - .17, down, .22, color=COLORS[1], label='downslope kernel')
ax.bar(x + .17, complete, .22, color=COLORS[0], label='complete IC')
ax.set_yscale('log')
ax.set_ylim(.8, max(20,1.45*max(down.max(), complete.max())))
ax.axhline(1, color='#555555', ls='--', lw=.9)
ax.set_ylabel('M0 / M1 runtime ratio')
ax.set_title('(a) Full-domain tracing versus recurrence', loc='left', pad=20)
ax.legend(loc='lower left', bbox_to_anchor=(0,1.002), ncol=3, borderaxespad=0, columnspacing=1.35, handlelength=1.45, handletextpad=.5)
for xi, value in zip(x + .17, complete):
    ax.text(xi, value * 1.08, f'{value:.2f}', ha='center', va='bottom', fontsize=6.6)
clean(ax)

ax = axes[1]
width = .25
ax.bar(x - width, m2, width, color=COLORS[2], label='M2/M1')
ax.bar(x, m3, width, color=COLORS[3], label='M3/M1')
ax.bar(x + width, m4, width, color='#8C564B', label='M4/M1')
ax.set_yscale('log')
ax.set_ylim(min(.5,.8*m2.min()), max(70, 1.48*m4.max()))
ax.axhline(1, color='#555555', ls='--', lw=.9)
ax.set_ylabel('Method / M1 runtime ratio')
ax.set_title('(b) Parallel and tiled implementations', loc='left', pad=20)
ax.legend(loc='lower left', bbox_to_anchor=(0,1.002), ncol=3, borderaxespad=0, columnspacing=1.35, handlelength=1.45, handletextpad=.5)
for xi, value in zip(x + width, m4):
    ax.text(xi, value * 1.08, f'{value:.2f}', ha='center', va='bottom', fontsize=6.6)
clean(ax)

for a in axes:
    a.set_xticks(x, ['S', 'M', 'L'] * 3)
    a.tick_params(labelsize=7)
    a.tick_params(axis='x', length=0)
    for center, label in [(1, '12.5 m'), (4, '30 m'), (7, '90 m')]:
        a.text(center, -.11, label, transform=a.get_xaxis_transform(), ha='center', va='top')
    # a.set_xlabel('Analysis grid and computational domain', labelpad=27)
    for sep in [2.5, 5.5]:
        a.axvline(sep, color='#e6e6e6', lw=1, zorder=0)

save_figure(fig, 'Timing', 'Five repeats per method/stage on the original make_graph graph (zero cycles); ratios > 1 mean M1 is faster. M4 is the dependency-preserving tiled reference implementation, not a parallel speedup claim.')