# Arbor talk (Fri) — Nanosync slide, panels A and B

Slide 22 of 24. Panels are drawn at printed size; place them at PDF page size, unscaled.

| file | printed size | what |
|---|---|---|
| `panelA_waveforms.pdf/.png` | 165 × 105 mm | 20 s of mask signal above PSG nasal flow and above PSG ECG |
| `panelB_psd_12nights.pdf/.png` | 100 × 80 mm | full-night mask PSD, all 12 nights, relative to the 10–50 Hz electronic floor; unworn mask as control |

**Style:** matched by hand, *not* rendered with `steinmetzlab_style`. The package was not installed on
this machine, and installing it needs Aditya's OK. Rules applied: talk-size sans 13–15 pt,
1 pt axes, no box, spines trimmed to the end ticks, no grid, titles or legends, labels written on the
data, scale bars on the traces, and your colors.
**Font:** Arial is not installed on this Linux machine, so the PDFs embed **Liberation Sans**, which has
identical metrics to Arial. If the font has to be literal Arial, re-run the scripts on a machine that
has Arial; `_style.py` switches to Arial automatically when it finds it.

## Claim

> A capacitive sensor in a sleep mask records breathing and heartbeat, checked against PSG.

This holds as worded. Both panels support it, and neither depends on rate accuracy.

## Numbers for the slide

All come from one full-night Welch PSD per night and channel (30 s segments, 50 % overlap, raw
channel). SNR = mean density in the band ÷ mean density over 10–50 Hz. I recomputed them for these
figures from the raw data (`compute_psd.py` → `snr_check.csv`) and they match the paper table to
0.00 dB.

| number | value | source |
|---|---|---|
| nights with both bands above the floor | **12 of 12** (every channel: 72 of 72 channel × band × night) | `snr_check.csv`; paper row `s03_signal/S3_positive` (36/36 positive, 0.1–3 Hz) |
| breathing band (0.1–0.5 Hz), SNR | **+7 to +47 dB** across CH/CLE/CRE; **+22 to +47 dB** on CH (panel B channel) | `snr_check.csv`, `writeup/figures/signal_validation/inband_snr_split_summary.csv` |
| heartbeat band (0.5–3 Hz), SNR | **+6 to +35 dB** across channels; **+15 to +35 dB** on CH | same |
| unworn mask (no subject), same SNR | **−1.5 to +0.1 dB**, which is the zero | paper row `s03_signal/unworn_whiteness` |
| recordings | 12 nights, 6 adults, 4.1–8.7 h | paper rows `s01_recordings/*` |

Paper rows are in `paper/outputs/PAPER_NUMBERS.md` (id = `stage/id`, as of commit `44641f9`).

**Drop the old "+11 to +27 dB / +4 to +13 dB" range.** It used a 3.5–5 Hz noise reference and came
out of the manuscript on 2026-07-16 (`CHANGELOG.md`, `notebooks/ANALYSIS_LOG.md` entry 2026-07-16).
The current definition uses the 10–50 Hz floor and is checked against the unworn mask.

## Panel notes (speaker)

- **A** is S6N1, channel CH, starting 2.617 h into the night. I picked it as a clean, motion-free
  example: it ranks 4th of 11,550 scanned 20 s windows (12 nights × CH/CLE/CRE, 1 per minute) for agreement with PSG (r = 0.95
  breathing, 0.62 heartbeat). The median window on CH reaches r = 0.47 breathing and r = 0.21
  heartbeat. Call it "an example", not "typical".
  - The mask traces are the raw capacitance band-passed (0.1–0.5 Hz, 0.5–3 Hz), with zero-phase
    filtering and no time shift.
  - The mask breathing trace leads nasal flow by about a quarter cycle. That fits a volume-like
    signal set against a flow signal.
  - The heartbeat trace often shows two peaks per beat (median 2.02 capacitive peaks per ECG beat,
    paper row `s04_rates/peaks_per_beat`). If someone counts peaks, that is the reason.
- **B** uses CH, the channel with the highest mean SNR (paper rows `s03_signal/snr_mean_*`: CH 30.0,
  CLE 18.7, CRE 20.7 dB, 0.1–3 Hz). The curve height inside a shaded band is the SNR. The gray spike
  near 11 Hz is in the unworn recording only.

## If asked (one line each, with source)

- **Rate accuracy (night average):** the error is 0.24 br/min (breathing) and 1.19 BPM (heart rate,
  against ECG R-peaks), but only after calibrating a scale factor k on the same night. With k taken
  from another night or the population, it does not beat guessing the cohort median (1.20 br/min).
  Source: paper rows `s04_rates/night_err_resp_disc`, `night_err_card_disc`, `nosensor_resp`;
  `analysis/rates/CLAUDE.md`. Use 1.19, not the older 1.56 BPM, which came from a Pleth reference.
- **Epoch-to-epoch tracking:** no. Within-night correlation with the reference is r = −0.03 for
  breathing (5/12 nights positive) and r = −0.26 for heart rate (2/12), across every estimator and
  channel tried. Source: paper rows `s04_rates/r_within_resp`, `r_within_card`;
  `writeup/paper/KEY_NUMBERS.md` §Within-Session Tracking.
- **Sleep stage / deep sleep (N3):** not detectable. N3 vs EEG slow-wave activity gives
  AUC 0.49 ± 0.04 (chance; EEG itself scores 0.74), and leave-one-subject-out N3 classification
  from ridge features gives AUC 0.53. Source: `analysis/swa_validation/CLAUDE.md`,
  `writeup/paper/KEY_NUMBERS.md` §SWA Validation and §Harmonics.
- **Old 0.91 br/min respiratory error:** an artifact. The spectral estimator had a 0.25 Hz
  resolution and returned 15 br/min in about 99.9 % of epochs, so 0.91 was the error of a constant.
  Source: paper row `s04_rates/s8_k_resp_spectral`; `writeup/paper/KEY_NUMBERS.md` §"The degeneracy
  that caused the old numbers".
- **Where the signal comes from:** most consistent with mechanical or hemodynamic coupling, not
  cortical electrical activity. There is no slow-wave or spindle content above the noise floor.
  Source: `analysis/swa_validation/CLAUDE.md` (negative SWA replication), `analysis/spindles/CLAUDE.md`,
  `notebooks/ANALYSIS_LOG.md` (sigma band sits at the 10–50 Hz floor). Still correct.

## Who built what: Aditya to confirm before the slide claims it

- **Not his:** the carbon-nanotube capacitive electrodes and the TBI/ICP sensor work. These are the
  UW Mechanical Engineering group (Chung lab; Lee et al. 2025, Kim et al. 2026, *Adv. Mater.
  Technol.*). Aditya is not an author on either paper.
- **His per his CV** (Senior Systems Engineer, Nanosync Labs, Oct 2025 – Jul 2026):
  - "systems engineering for a proprietary capacitive sensing platform … from signal chain to
    firmware";
  - "built data-analytics and validation pipelines for a sleep-mask sensing device, from sensor
    characterization to product validation".
- **Clearly his in this repo:** the whole analysis and validation stack. That covers PSG sync and
  loading, motion cancellation against the accelerometer, rate estimators, SNR and coherence
  analysis, the reproducible `paper/` pipeline, and the negative-result checks.
- **Ask him:** whether he did the signal chain and firmware for *this* mask, or for the platform
  generally. The CV wording covers the platform; the safe slide wording is "signal chain → firmware
  → analysis and clinical validation" only if he confirms the mask's front end (TI FDC1004
  capacitance-to-digital converter, accelerometer) is his integration.
- **Photo:** none of the mask or its electronics on this machine. Ask Aditya.

## Reproduce

`psd_cache.npz` and `window_scan.csv` are participant-derived and kept out of git; the scripts regenerate them.

```
python compute_psd.py        # ~10 min, reads raw 12 nights + baseline noise/SM2_33.txt
python panel_b_psd.py
python panel_a_waveforms.py
```

Raw data path: `../overnight_6subject_pelthupdate_030526/` beside the repo (`_style.py`).
