"""Panel B (100 x 80 mm): full-night PSD of the mask, all 12 nights.

Each night's PSD is expressed relative to its own 10-50 Hz electronic floor
(the paper's SNR denominator), so the height of a curve inside a band is the
SNR read straight off the plot. The unworn mask (no subject) is the control
and sits at ~0 dB. Channel: CH, the channel with the highest mean SNR.
Run compute_psd.py first.
"""
import numpy as np

import _style as S

CH = 'CH'


def rel_db(f, p):
    floor = p[(f > 10.0) & (f < f.max())].mean()
    return 10 * np.log10(p / floor)


def main():
    S.use_talk()
    z = np.load(S.OUT / 'psd_cache.npz')
    f = z['freqs']
    keep = (f >= 0.05) & (f <= 40)

    fig = S.figure(100, 80)
    ax = fig.add_axes([0.20, 0.20, 0.76, 0.66])

    for lo, hi, col in [(0.1, 0.5, S.RESP), (0.5, 3.0, S.CARD)]:
        ax.axvspan(lo, hi, color=col, alpha=0.16, lw=0)

    for lab, *_ in S.SESSIONS:
        ax.plot(f[keep], rel_db(f, z[f'{lab}_{CH}'])[keep], color=S.MASK,
                lw=0.8, alpha=0.55)
    ax.plot(f[keep], rel_db(f, z[f'unworn_{CH}'])[keep], color=S.PSG, lw=1.6)

    ax.set_xscale('log')
    ax.set_xlim(0.05, 40)
    ax.set_ylim(-12, 56)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(['0.1', '1', '10'])
    ax.minorticks_off()
    ax.set_yticks([0, 20, 40])
    ax.spines['left'].set_bounds(0, 40)
    ax.spines['bottom'].set_bounds(0.1, 10)
    ax.set_xlabel('Frequency (Hz)')
    ax.set_ylabel('Power above floor (dB)')

    ax.text(0.47, 57, 'Breathing', color=S.RESP, ha='right',
            va='bottom', fontsize=14)
    ax.text(0.54, 57, 'Heartbeat', color=S.CARD, ha='left',
            va='bottom', fontsize=14)
    ax.text(5.0, 22, '12 nights', color=S.MASK, ha='left', fontsize=14)
    ax.text(0.06, -3, 'Unworn mask', color=S.PSG, ha='left', va='top', fontsize=14)
    S.save(fig, 'panelB_psd_12nights')


if __name__ == '__main__':
    main()
