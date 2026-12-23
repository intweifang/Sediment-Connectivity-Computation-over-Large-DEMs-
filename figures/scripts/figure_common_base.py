from pathlib import Path
import os
import csv
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
MPLCONFIG = Path(__file__).resolve().parent / '.mplconfig'
MPLCONFIG.mkdir(exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR', str(MPLCONFIG))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D

OUT = Path(os.environ.get('FIGURE_OUT', Path(__file__).resolve().parents[1] / 'figures'))
OUT.mkdir(parents=True, exist_ok=True)
# Manuscript numbering used by the current (English) submission:
# Figure 1 = StudyArea.jpg; logical Figures 2-9 retain asset filenames
# Figure_1.* ... Figure_8.* in the synchronized Overleaf project.
FIGURE_NUM = {
    'Framework': 2,
    'BlockSensitivity': 3,
    'Timing': 4,
    'BlockCost': 5,
    'Thresholds': 6,
    'Weights': 7,
    'ThresholdSensitivity': 8,
    'CrossGrid': 9,
}
FIGURE_FILE = {key: f'Figure_{value}' for key, value in FIGURE_NUM.items()}

DATA_DIR = Path(os.environ.get('FIGURE_DATA', Path(__file__).resolve().parents[1] / 'data'))


def load_json(name):
    return json.loads((DATA_DIR / name).read_text(encoding='utf-8'))


def load_csv(name):
    with (DATA_DIR / name).open(newline='', encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle))


RES = ['12.5m', '30m', '90m', '500m']
BASE = ['小流域_子洲大理河', '中流域_大理河下游', '大流域_大理河全流域']
SCOPE = ['小流域', '中流域', '大流域']
NAMES = ['Small', 'Middle', 'Large']
COLORS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7']
MARKERS = ['o', 's', '^', 'D']

def as_float(value, default=float('nan')):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


M, C, N = {}, {}, {}
for row in load_csv('ablation_block512.csv'):
    M[(row['分辨率'], row['流域'], row['方法'][:2])] = {
        '耗时s': as_float(row['耗时s']),
        '峰值内存MB': as_float(row['峰值内存MB']),
    }
for row in load_csv('agreement_blocks.csv'):
    C[(row['分辨率'], row['流域'], int(as_float(row['块大小'])))] = {
        'M3_RMSE': as_float(row['M3_RMSE']),
        'M3_不可达': as_float(row['M3_不可达']),
    }
for row in load_csv('scale_extension.csv'):
    N[(row['分辨率'], row['流域'])] = as_float(row['有效像元数'])

A = load_json('application_data.json')
I = {(row['分辨率'], row['流域']): row for row in A['2_ic_statistics']}
W = {(row['分辨率'], row['流域'], row['权重情景']): row for row in A['3_weight_sensitivity']}

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'axes.unicode_minus': False,
    'font.size': 8.0,
    'axes.titlesize': 9.0,
    'axes.labelsize': 8.5,
    'legend.fontsize': 7.5,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.75,
    'lines.linewidth': 1.2,
    'lines.markersize': 4.0,
    'legend.frameon': False,
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'savefig.dpi': 600,
})


def save_figure(fig, name, caption_note=''):
    """Export one figure as editable vector files and high-resolution raster files."""
    name = FIGURE_FILE.get(name, name)
    destinations = [OUT / f'{name}.{ext}' for ext in ['png', 'svg', 'pdf', 'tiff']]
    if os.environ.get('FIGURE_OVERWRITE') != '1' and any(path.exists() for path in destinations):
        plt.close(fig)
        raise FileExistsError(f'{name} already exists in {OUT}; use a new FIGURE_OUT or explicitly set FIGURE_OVERWRITE=1')
    for ext in ['png', 'svg', 'pdf', 'tiff']:
        destination = OUT / f'{name}.{ext}'
        fig.savefig(destination, bbox_inches='tight', dpi=600 if ext == 'tiff' else 300)
    plt.close(fig)
    print(f'Saved {name} to {OUT}')


def clean(ax):
    ax.grid(axis='y', color='#d6dbe0', linewidth=.6, alpha=.7)
    ax.set_axisbelow(True)


def box(ax, x, y, w, h, text, color='#eaf2f7'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.015', fc=color, ec='#52616b', lw=.9))
    ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=9)


def arrow(ax, a, b, color='#52616b', style='-|>', lw=1.3):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=11, color=color, lw=lw))


__all__ = [
    'Path', 'os', 'json', 'np', 'plt', 'FancyBboxPatch', 'FancyArrowPatch', 'Rectangle', 'Line2D',
    'ROOT', 'OUT', 'DATA_DIR', 'load_json', 'load_csv', 'A', 'I', 'W', 'RES', 'BASE', 'SCOPE', 'NAMES',
    'COLORS', 'MARKERS', 'M', 'C', 'N', 'FIGURE_NUM', 'FIGURE_FILE',
    'save_figure', 'clean', 'box', 'arrow',
]
