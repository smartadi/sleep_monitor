"""Hand-matched talk style for the Arbor 2026 slide.

steinmetzlab_style was not installed on the machine these figures were drawn on
(install needs Aditya's OK), so its rules are matched by hand:
Arial-metric sans (Liberation Sans when Arial is absent), 14-16 pt at printed
size, 1 pt axes, no box, spines trimmed to the first and last tick, few ticks,
"Quantity (unit)" labels, no grid, no titles, no legends, scale bars on traces.
Figures are drawn at exact printed size in mm and never rescaled.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

MM = 1 / 25.4

MASK = '#2E3A87'      # indigo
PSG = '#7F7F7F'       # gray
RESP = '#2C8C7C'      # teal
CARD = '#B5495B'      # rose

FS = 100.0
CODE_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = (CODE_ROOT.parent / 'overnight_6subject_pelthupdate_030526'
             / 'overnight_6subject_pelthupdate_030526')
UNWORN = CODE_ROOT / 'baseline noise' / 'SM2_33.txt'
OUT = Path(__file__).resolve().parent

# (label, subject folder, date) -- same order as sleep_monitor/sessions.py
SESSIONS = [
    ('S1N1', 'OS001 - KJK', '09-17-2024'), ('S1N2', 'OS001 - KJK', '09-18-2024'),
    ('S2N1', 'OS002 - LDI', '09-19-2024'), ('S2N2', 'OS002 - LDI', '09-20-2024'),
    ('S3N1', 'OS003 - LCW', '12-18-2025'), ('S3N2', 'OS003 - LCW', '12-19-2025'),
    ('S4N1', 'OS004 - CJH', '12-25-2025'), ('S4N2', 'OS004 - CJH', '12-26-2025'),
    ('S5N1', 'OS005 - CJY', '01-03-2026'), ('S5N2', 'OS005 - CJY', '12-27-2025'),
    ('S6N1', 'OS006 - SK', '01-14-2026'), ('S6N2', 'OS006 - SK', '01-15-2026'),
]


def session_csv(label):
    _, subj, date = next(s for s in SESSIONS if s[0] == label)
    return next((DATA_ROOT / subj / date / f'Sync_{date}').glob('*.csv.gz'))


def use_talk():
    names = {f.name for f in font_manager.fontManager.ttflist}
    family = 'Arial' if 'Arial' in names else 'Liberation Sans'
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': [family],
        'font.size': 15, 'axes.labelsize': 15, 'xtick.labelsize': 14,
        'ytick.labelsize': 14, 'axes.linewidth': 1.0,
        'xtick.major.width': 1.0, 'ytick.major.width': 1.0,
        'xtick.major.size': 4, 'ytick.major.size': 4,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.grid': False, 'legend.frameon': False,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'savefig.dpi': 300, 'figure.dpi': 100,
        'axes.labelcolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black',
    })
    return family


def figure(w_mm, h_mm):
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))


def save(fig, name):
    # no bbox_inches='tight': the page must stay exactly the drawn size
    fig.savefig(OUT / f'{name}.pdf')
    fig.savefig(OUT / f'{name}.png', dpi=300)
    plt.close(fig)
