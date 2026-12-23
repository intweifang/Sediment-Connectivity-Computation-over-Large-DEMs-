from figure_common_base import *

fig, axes = plt.subplots(1, 2, figsize=(7.20, 3.45), layout='constrained', gridspec_kw={'width_ratios': [1.12, 1]})
ax = axes[0]
ax.set(xlim=(0, 1), ylim=(0, 1))
ax.axis('off')
ax.set_title('(a) IC dependency and computation')
box(ax, .16, .83, .68, .11, 'DEM, weights, target mask', '#f1f3f5')
box(ax, .16, .62, .68, .11, 'D8 graph + topological order')
box(ax, .02, .34, .43, .17, 'Forward accumulation\n$A, F_W, F_S$', '#e4f3ec')
box(ax, .55, .34, .43, .17, 'Reverse recurrence\n$D_{dn}, R$', '#f9eee5')
box(ax, .16, .08, .68, .12, 'IC on reachable non-target cells', '#f1f3f5')
arrow(ax, (.5, .83), (.5, .74))
arrow(ax, (.35, .62), (.235, .515))
arrow(ax, (.65, .62), (.765, .515))
arrow(ax, (.235, .34), (.38, .20))
arrow(ax, (.765, .34), (.62, .20))

ax = axes[1]
ax.set(xlim=(0, 1), ylim=(0, 1))
ax.axis('off')
ax.set_title('(b) Boundary state transfer')
ax.add_patch(Rectangle((.06, .2), .40, .56, fc='#eef4f8', ec='#9aa8b3', lw=.8))
ax.add_patch(Rectangle((.54, .2), .40, .56, fc='#f8f2eb', ec='#9aa8b3', lw=.8))
ax.text(.26, .69, 'Block A', ha='center')
ax.text(.74, .69, 'Block B', ha='center')
ax.plot([.50, .50], [.13, .83], ls='--', color='#7a8790', lw=1)
for x, y, label in [(.20, .48, 'u'), (.76, .48, 'v'), (.76, .29, 'T')]:
    ax.scatter([x], [y], s=220, facecolors='white', edgecolors='#334e68', zorder=3)
    ax.text(x, y, label, ha='center', va='center', fontsize=10, zorder=4)
arrow(ax, (.235, .48), (.721, .48))
arrow(ax, (.76, .445), (.76, .325))
arrow(ax, (.27, .59), (.69, .59), COLORS[2])
ax.text(.48, .625, 'Forward: $A,F_W,F_S$', ha='center', fontsize=9,
        bbox=dict(facecolor='white', edgecolor='none', pad=1.2))
arrow(ax, (.69, .37), (.27, .37), COLORS[1])
ax.text(.48, .315, 'Reverse: $D_{dn},R$', ha='center', fontsize=9,
        bbox=dict(facecolor='white', edgecolor='none', pad=1.2))
ax.text(.27, .09, 'M3 cuts dependency', ha='center', fontsize=8.5)
ax.text(.73, .09, 'M4 preserves states', ha='center', fontsize=8.5)

save_figure(fig, 'Framework', 'Conceptual diagram; no geographic or measured data.')
