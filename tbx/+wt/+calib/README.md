# wt.calib: gust vane calibration

Smoothed surfaces that predict the flow angle produced by the lateral gust vanes from the vane command, so the
gust seen by a model can be estimated between the tested conditions.

```matlab
% one-minus-cosine gust: 5 Hz, vane amplitude 20 deg, tunnel speed 20 m/s
[peak, fitAmp, r2] = wt.calib.vane1MC(5, 20, 20);     % peak flow angle ~4.4 deg

% turbulence: vane amplitude 15 deg (peak of the baked profile), 20 m/s
[rmsDeg, TI, sigmaV] = wt.calib.vaneTurbulence(15, 20);   % 1.0 deg rms, 1.75 % intensity, 0.35 m/s

% refit the surfaces from data/*.csv (writes gustVaneModels.mat)
wt.calib.fitGustVaneModels
```

| Function | Predicts | Inputs (valid range) |
|---|---|---|
| `vane1MC(f, A, V)` | peak flow angle, fitted 1MC amplitude, fit quality R2 | f 0.5-15 Hz, A 5 deg up to the drive envelope, V 15-40 m/s |
| `vaneTurbulence(A, V)` | rms flow angle (0.1-30 Hz), turbulence intensity sigma_v/V, rms lateral gust velocity | A 0-25 deg, V 15-40 m/s |
| `fitGustVaneModels` | refits both from the CSV data | |

Outside the valid range the functions return NaN (`'Extrapolate',true` overrides this for `vane1MC`).
The drive envelope limits A to 30 deg up to 5 Hz, 20 deg to 9 Hz, 15 deg to 13 Hz and 10 deg at 15 Hz (the design case).

## Accuracy

Degree-3 polynomial surfaces fitted to condition-level data. 1MC peak flow angle: 11 % rms (leave-one-out), the same
as the scatter between repeats of single runs; fitted amplitude 13 %; R2 0.07. Turbulence rms: 0.04 deg (4 %).

## Things to know

- **Amplitude** `A` is the vane rotation angle in degrees; for the 1MC it is the peak, theta = A/2 (1 - cos(2 pi f t)); for
  turbulence it is the peak of the unit-peak-normalised baked von Karman profile (`GVL_TurbulenceProfiles`).
- **Flow angle** is the Cobra probe yaw reading with its sign reversed, so a positive vane angle gives a positive flow
  angle. It is measured at one point, the virtual centre of the tunnel, 1.3 m downstream of the vane axes (the gust
  lags the vane command by about d/V, d = 1.0 to 1.3 m). Spanwise variation is not known.
- **Noise floor:** about 0.33-0.45 deg rms (0.6-0.8 %) from the tunnel and probe, so the 1MC peak over-reads for A of about 5 deg.
- **Stall:** at A of about 25 deg and above and low frequency (below about 3 Hz) the response is no longer a 1MC
  (`r2` < 0.6); turbulence shows stall bursts from A = 25 deg, mostly at 15 m/s. Use A of 20 deg or less for clean gusts.
- The turbulence time histories are stored at 50 Hz, so the vane-driven spectrum ends at the 25 Hz Nyquist frequency.

## Data and provenance

`data/gustvane_1mc_conditions.csv` (307 conditions: mean over repeats of peak, fitted amplitude and R2) and
`data/gustvane_turbulence_runs.csv` (153 runs: rms flow angle in 0.1-30 Hz, including the A = 0 no-gust baselines) were
measured in the 7x5 ft tunnel in September 2026 with the Cobra probe at the virtual centre of the working section, at
15 to 40 m/s in 5 m/s steps. Outlier repeats and conditions judged unrepresentative were removed before export. Method,
figures and discussion: Appendix A of the SciTech 2027 lateral gust paper (Healy et al.).
