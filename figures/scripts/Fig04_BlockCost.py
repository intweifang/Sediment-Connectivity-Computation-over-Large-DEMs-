from figure_common import *

# Figure 5 (logical), asset Figure_4.pdf:
# M4 and M1 absolute cost at tile width 512; five-run medians with individual repeats.
# Revised for reviewer 1: panel (a) absolute complete-IC runtime (was duplicate M4/M1 ratio),
# panel (b) absolute sampled peak RSS (was percentage change).
CONFIGS = ['12.5m_Small', '12.5m_Middle', '12.5m_Large',
           '30m_Small', '30m_Middle', '30m_Large',
           '90m_Small', '90m_Middle', '90m_Large']
summary = {(r['config'], r['method'], r['stage']): r for r in load_csv('fair_timing_orig_summary.csv')}
records = load_csv('fair_timing_orig_records.csv')
x = np.arange(len(CONFIGS))


def series(config, method):
    s = summary[(config, method, 'complete_ic')]
    med = float(s['median_s']); q1 = float(s['q1_s']); q3 = float(s['q3_s'])
    reps = [float(r['elapsed_s']) for r in records
            if r['config'] == config and r['method'] == method and r['stage'] == 'complete_ic']
    rss = [float(r['peak_rss_mb']) for r in records
           if r['config'] == config and r['method'] == method and r['stage'] == 'complete_ic']
    assert len(reps)==len(rss)==5
    assert np.allclose(np.percentile(reps,[25,50,75]),[q1,med,q3],atol=1e-6)
    assert np.isclose(np.median(rss),float(s['peak_rss_mb']))
    return med, q1, q3, reps, rss


CONF_COL = {'M1': COLORS[0], 'M4': '#8C564B'}
MARK = {'M1': 'o', 'M4': '^'}
LABEL = {'M1': 'M1 (serial recurrence)', 'M4': 'M4 (tiled reference)'}
JIT = {'M1': -0.13, 'M4': 0.13}

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), layout='constrained')
ax = axes[0]
for method in ('M1', 'M4'):
    meds, q1s, q3s = [], [], []
    for i, cfg in enumerate(CONFIGS):
        med, q1, q3, reps, _ = series(cfg, method)
        meds.append(med); q1s.append(q1); q3s.append(q3)
        xs = i + JIT[method] + np.linspace(-0.106, 0.106, len(reps))
        ax.scatter(xs,
                   reps, s=7, color=CONF_COL[method], alpha=0.55, linewidths=0, zorder=2)
    meds = np.array(meds); q1s = np.array(q1s); q3s = np.array(q3s)
    ax.errorbar(x + JIT[method], meds, yerr=[meds - q1s, q3s - meds], fmt=MARK[method], color=CONF_COL[method],
                ms=4.2, lw=0.8, capsize=2, label=LABEL[method], zorder=3)
    for start in (0,3,6):
        g = slice(start,start+3)
        ax.plot(x[g]+JIT[method],meds[g],color=CONF_COL[method],lw=.8,zorder=1.9)
ax.set_yscale('log')
ax.set_ylim(0.0008, 300)
ax.set_ylabel('Complete-IC runtime (s, log scale)')
ax.set_title('(a) Absolute runtime (five repeats)', loc='left')

clean(ax)

ax = axes[1]
for method in ('M1', 'M4'):
    meds = []
    for i, cfg in enumerate(CONFIGS):
        _, _, _, _, rss = series(cfg, method)
        xs = i + JIT[method] + np.linspace(-0.106, 0.106, len(rss))
        ax.scatter(xs, rss, s=7, color=CONF_COL[method], alpha=0.55, linewidths=0, zorder=2)
        meds.append(np.median(rss))
    ax.plot(x + JIT[method], meds, MARK[method], color=CONF_COL[method], ms=4.2, lw=0.8, label=LABEL[method], zorder=3)
    for start in (0,3,6):
        g = slice(start,start+3)
        ax.plot(x[g]+JIT[method],meds[g],color=CONF_COL[method],lw=.8,zorder=1.9)
ax.set_yscale('log')
ax.set_ylim(150, 25000)
ax.set_ylabel('Sampled peak process RSS (MiB, log scale)')
ax.set_title('(b) Absolute peak memory (10 ms samples)', loc='left')

clean(ax)

fig.legend([Line2D([],[],marker=MARK[m],ms=4.2,lw=.8,color=CONF_COL[m]) for m in ('M1','M4')],
           list(LABEL.values()),loc='outside upper center',ncol=2,fontsize=8)
for a in axes:
    a.set_xticks(x, ['S', 'M', 'L'] * 3)
    a.tick_params(labelsize=7)
    a.tick_params(axis='x', length=0)
    for center, label in [(1, '12.5 m'), (4, '30 m'), (7, '90 m')]:
        a.text(center, -.11, label, transform=a.get_xaxis_transform(), ha='center', va='top')
    for sep in [2.5, 5.5]:
        a.axvline(sep, color='#e6e6e6', lw=1, zorder=0)

save_figure(fig, 'BlockCost',
            'Absolute M1 and M4 cost at tile width 512 cells; five repeats per method. Small points are individual repeats; '
            'error bars in (a) are the interquartile range of the five repeats. Peak RSS was sampled every 10 ms. '
            'The RSS marker is the median of the five sampled process peaks.')
