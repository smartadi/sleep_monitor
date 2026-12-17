"""Full-night Welch PSD per night and channel, plus the unworn-mask control.

Same estimator as the paper's SNR (paper/outputs/PAPER_NUMBERS.md, s03_signal):
one Welch PSD over the whole night, 30-s segments, 50 % overlap, raw channel.
SNR(dB) = 10 log10(mean density in band / mean density 10-50 Hz).

Writes psd_cache.npz and snr_check.csv (recomputed SNR, to compare against
writeup/figures/signal_validation/inband_snr_split_summary.csv).
"""
import numpy as np
import pandas as pd
from scipy.signal import resample_poly, welch

from _style import FS, OUT, SESSIONS, UNWORN, session_csv

CHANNELS = ['CH', 'CLE', 'CRE']
BANDS = {'respiratory': (0.1, 0.5), 'cardiac': (0.5, 3.0)}
SEG = int(30 * FS)


def psd(x):
    return welch(x, fs=FS, nperseg=SEG, noverlap=SEG // 2, scaling='density')


def snr_db(f, p, lo, hi):
    sig = p[(f > lo) & (f < hi)].mean()
    noise = p[(f > 10.0) & (f < f.max())].mean()
    return 10 * np.log10(sig / noise)


def main():
    store, rows = {}, []
    for lab, *_ in SESSIONS:
        df = pd.read_csv(session_csv(lab), compression='gzip',
                         usecols=CHANNELS, dtype=np.float64)
        for ch in CHANNELS:
            f, p = psd(df[ch].to_numpy())
            store[f'{lab}_{ch}'] = p
        print(lab, flush=True)
    u = pd.read_csv(UNWORN)
    u.columns = [c.strip() for c in u.columns]
    for ch in CHANNELS:
        f, p = psd(resample_poly(u[ch].to_numpy(float), 9, 10))
        store[f'unworn_{ch}'] = p
    store['freqs'] = f
    np.savez_compressed(OUT / 'psd_cache.npz', **store)

    for lab in [s[0] for s in SESSIONS] + ['unworn']:
        for b, (lo, hi) in BANDS.items():
            rows.append({'recording': lab, 'band': b,
                         **{ch: round(snr_db(f, store[f'{lab}_{ch}'], lo, hi), 2)
                            for ch in CHANNELS}})
    pd.DataFrame(rows).to_csv(OUT / 'snr_check.csv', index=False)


if __name__ == '__main__':
    main()
