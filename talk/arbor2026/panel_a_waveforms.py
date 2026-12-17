"""Panel A (165 x 105 mm): 20 s of mask signal above PSG flow and ECG.

Window: S6N1, CH channel, starting 2.617 h into the night. Chosen as a clean,
motion-free example (4th of 11,550 scanned 20-s windows on CH/CLE/CRE for
joint agreement with PSG; median window agreement on CH is r = 0.47 breathing,
r = 0.21 heartbeat). It is an illustration, not a typical window.

Mask traces are the raw capacitance band-passed into the breathing
(0.1-0.5 Hz) or heartbeat (0.5-3 Hz) band; zero-phase, no time shift.
PSG flow 0.05-2 Hz, PSG ECG 1-40 Hz, for display only.
"""
import numpy as np
import pandas as pd
from scipy.signal import butter, sosfiltfilt

import _style as S

SESSION, CH, T0_HR, DUR = 'S6N1', 'CH', 2.6167, 20.0
PAD = 60.0  # s of context on each side for the filters


def bp(x, lo, hi):
    return sosfiltfilt(butter(3, [lo, hi], btype='band', fs=S.FS, output='sos'), x)


def load():
    n0 = int((T0_HR * 3600 - PAD) * S.FS)
    n = int((DUR + 2 * PAD) * S.FS)
    df = pd.read_csv(S.session_csv(SESSION), compression='gzip',
                     usecols=[CH, 'Flow', 'ECG'], dtype=np.float64,
                     skiprows=range(1, n0 + 1), nrows=n)
    sl = slice(int(PAD * S.FS), int((PAD + DUR) * S.FS))
    x = df[CH].to_numpy()
    return (bp(x, 0.1, 0.5)[sl], bp(df.Flow.to_numpy(), 0.05, 2.0)[sl],
            bp(x, 0.5, 3.0)[sl], bp(df.ECG.to_numpy(), 1.0, 40.0)[sl])


def scalebar_v(ax, x, y0, length, label, color):
    ax.plot([x, x], [y0, y0 + length], color=color, lw=1.5, solid_capstyle='butt',
            clip_on=False)
    ax.text(x + 0.25, y0 + length / 2, label, color=color, va='center',
            ha='left', fontsize=13)


def main():
    S.use_talk()
    m_r, flow, m_c, ecg = load()
    t = np.arange(len(m_r)) / S.FS

    fig = S.figure(165, 105)
    # four rows: mask / flow / mask / ECG; labels in the left margin
    rows = [(m_r, S.MASK, 'Mask', S.RESP), (flow, S.PSG, 'Nasal flow (PSG)', None),
            (m_c, S.MASK, 'Mask', S.CARD), (ecg, S.PSG, 'ECG (PSG)', None)]
    heights = [0.20, 0.17, 0.20, 0.17]
    tops = [0.97, 0.75, 0.50, 0.28]
    left, width = 0.29, 0.60
    axes = []
    for (y, col, lab, band), h, top in zip(rows, heights, tops):
        ax = fig.add_axes([left, top - h, width, h])
        ax.plot(t, y, color=col, lw=1.3 if col == S.MASK else 1.0)
        ax.set_xlim(0, DUR)
        ax.axis('off')
        ax.text(-0.03, 0.5, lab, transform=ax.transAxes, ha='right',
                va='center', color=col, fontsize=15)
        axes.append(ax)

    # band tags sit beside each mask row
    axes[0].text(-0.03, 0.08, 'breathing band', transform=axes[0].transAxes,
                 ha='right', va='center', color=S.RESP, fontsize=13)
    axes[2].text(-0.03, 0.08, 'heartbeat band', transform=axes[2].transAxes,
                 ha='right', va='center', color=S.CARD, fontsize=13)

    # amplitude scale bars on the mask rows (fF), right edge
    for ax, y, bar in [(axes[0], m_r, None), (axes[2], m_c, None)]:
        span = np.ptp(y)
        nice = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50]
        L = max(v for v in nice if v <= span * 0.6) if span * 0.6 >= 0.1 else 0.1
        y0 = np.min(y)
        scalebar_v(ax, DUR + 0.4, y0, L, f'{L:g} fF', S.MASK)

    # time scale bar under the ECG row
    ax = axes[3]
    y0 = np.min(ecg) - 0.15 * np.ptp(ecg)
    ax.plot([DUR - 2, DUR], [y0, y0], color='black', lw=1.5,
            solid_capstyle='butt', clip_on=False)
    ax.text(DUR - 1, y0 - 0.08 * np.ptp(ecg), '2 s', ha='center', va='top',
            fontsize=13)
    S.save(fig, 'panelA_waveforms')


if __name__ == '__main__':
    main()
