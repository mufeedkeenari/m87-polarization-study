# How stable is the polarization pattern around M87*?

Two calibration pipelines processed the Event Horizon Telescope's observations of M87* on 11 April 2017. How much does switching pipelines change the inferred polarization pattern around the ring? This study fits the same model to both sets of measurements, then asks whether the pattern helps predict data from portions of the night left out of the fit.

The quantity of interest is **β₂**, the twofold angular component of linear polarization around the ring. Imagine tracing the ring once. For a purely radial or tangential pattern, the electric-field orientation turns once, while its complex representation *Q + iU* turns twice. The magnitude of β₂ measures the strength of that component relative to the compact source flux. Its phase distinguishes patterns with different orientations around the ring. [Polarimetric ring model and conventions](https://doi.org/10.3847/2041-8213/acff6f)

![Fitted phases and amplitudes for HOPS and CASA alongside prediction errors with and without the spin-two component](docs/polarization-comparison.png)

Diamonds show fits to the full night. Each open circle shows a fit with one group of time blocks left out. On the right, smaller residuals mean better predictions for the omitted measurements.

## What the data show

| Calibration | Cross-hand measurements | β₂ amplitude | β₂ phase | Held-out RMS, all modes | Held-out RMS, mode 2 omitted |
| --- | ---: | ---: | ---: | ---: | ---: |
| HOPS | 9,326 | 4.70% | −153.69° | 1.546 | 1.676 |
| CASA | 9,250 | 4.42% | −153.00° | 1.356 | 1.479 |

The full-night phases differ by **0.69°**. With portions of the night left out, the HOPS phase ranges from −156.8° to −148.9° and the CASA phase from −156.4° to −147.6°. For this model, the choice of observing times moves the phase more than the choice of calibration. Including mode 2 improves predictions in all four groups for both pipelines.

Both reductions use the same telescopes and night. Their agreement measures sensitivity to processing choices. Model assumptions also matter. For example, Roelofs et al. report April 11 phases near −136° and −133° in separate observing bands using a different ring fit. The 0.69° difference above therefore has a narrower meaning than an uncertainty on the physical phase. [Roelofs et al., Table 1](https://arxiv.org/html/2311.10695v1#S6.T1)

## Reproduce the study

From the repository directory, use Python 3.12 and run these commands.

```sh
python -m pip install -r requirements.txt
python sources.py --data data
python study.py --data data --output output
python -m unittest -v
```

The download is about 2.8 MB. Each run checks all four files against their SHA-256 hashes. Once the observations are present, the analysis runs offline. It writes the figure to `output/polarization-comparison.png` and the fitted β₂ values, residual scores and results for each time group to `output/results.json`.

## From telescope pairs to a ring fit

1. **Read the two circular polarizations.** Each telescope pair measures complex correlations. RR and LL estimate total intensity. RL and LR, the cross hands, carry linear polarization. The reader puts telescope pairs in a common order and computes their feed rotations from the observing times and antenna locations.
2. **Anchor the intensity model.** A fixed crescent describes total intensity. Its 39.56 μas diameter and shape come from an earlier fit to closure measurements in the EHT's public total-intensity release. The polarized ring shares that diameter and has a fixed Gaussian smoothing width of 4.5 μas (standard deviation). The two frequency bands share one polarized sky. [EHT 2017 total-intensity data](https://github.com/eventhorizontelescope/2019-D01-01/tree/27ae76aacb9067a83388395c3826012b97aac371)
3. **Fit sky and instrument together.** The fit uses angular modes −3 through +3 and estimates first-order leakage separately for each station, band and feed. Leakage is the mixing of one polarization into the other. The selected HOPS product has the ALMA rotation applied and retains instrumental leakage. The selected CASA product already includes leakage corrections, so its station terms account for residual mixing. The fit uses baselines longer than 0.6 billion wavelengths, intensity signal-to-noise of at least 7, and normalized model intensity magnitude of at least 0.04. [EHT calibration product descriptions](https://github.com/eventhorizontelescope/2023-D01-01/tree/b71399714fdfe13579c741075d757b4ce65fd3d1)
4. **Predict withheld measurements.** Four-minute UTC blocks cycle through four groups, keeping all stations and bands in a block together. For each group, the remaining data determine both sky and station terms. The score pools squared complex prediction errors across all held-out measurements after scaling by their adopted noise. The JSON also reports a calibration transfer check that fixes the sky fitted on one reduction and refits only the station terms on the other.

`observations.py` handles UVFITS and telescope geometry. `polarization.py` contains the Fourier model, visibility cuts and noise weights. The tests compare the analytic ring response with direct numerical integration around a ring and check both cross hands against simulated station leakage.

## Data and references

- Event Horizon Telescope Collaboration, 2017 M87* Scientific Release 2. The four April 11 UVFITS files are the high and low observing bands from HOPS and CASA. The EHT releases the measurements under ODC-PDDL 1.0. [Pinned release](https://github.com/eventhorizontelescope/2023-D01-01/tree/b71399714fdfe13579c741075d757b4ce65fd3d1) · [Release license](https://github.com/eventhorizontelescope/2023-D01-01/blob/b71399714fdfe13579c741075d757b4ce65fd3d1/LICENSE.txt)
- Event Horizon Telescope Collaboration (2021), *First M87 Event Horizon Telescope Results. VII. Polarization of the Ring*. The observational context and linear-polarization calibration. [Paper VII](https://doi.org/10.3847/2041-8213/abe71d)
- Event Horizon Telescope Collaboration (2023), *First M87 Event Horizon Telescope Results. IX. Detection of Near-horizon Circular Polarization*. The publication accompanying Scientific Release 2. [Paper IX](https://doi.org/10.3847/2041-8213/acff70)
- Roelofs et al. (2023), *Polarimetric Geometric Modeling for mm-VLBI Observations of Black Holes*. The angular-mode convention and a published April 11 comparison. [Article](https://doi.org/10.3847/2041-8213/acff6f)

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

The Event Horizon Telescope visibility measurements retain the release's ODC-PDDL 1.0 public-domain dedication.
