# A repeatable spectrum and a later red centroid

**S · E2 · [PHYS] proposed.** In two adjacent transits of BD+05 4868 Ab the mean of the 11.125 and 11.375 µm channels exceeds the 9.125 µm depth. Absorption in 10.75 to 11.75 µm has a later depth-weighted centroid than in 5.00 to 6.50 µm on both common phase windows. This independent quantitative archival reanalysis gives a reusable spectrum and a time-domain prediction to test against models of a known evaporating planet. The relevant scale anchor is the verification of spectroscopy in a known system, #800. There is no new census member.

**Priority is retired.** Marc Hon and colleagues reported the spectrum and grain evolution at Exoplanets 6 in Porto on 1 July 2026 (p. 119). Nick Tusay and colleagues had presented preliminary results at Cool Stars 23 in Tokyo on 18 June (C408, PDF pp. 32 and 33). Tusay also records AASTCS 11 on his CV. [Evidence, earlier discovery and clock conventions](SOURCES.md). This package claims no first measurement. Its grade is a proposal pending independent review.

## Which signal repeats?

The first and last integration midpoints are 9 October 2025 11:49:16.56 and 11 October 2025 00:34:40.01 UTC. The visit spans 36.75 hours. The period is about 30.52 hours. The host is Gaia DR3 2700378125204437760 (TIC 466376085), with Gaia DR3 2700378125203895808 as companion. Assigning the one-based X1D endpoints to Python rows [7:395] changes the median residual against the CRDS trace from -0.9732 to +0.0268 pixel.

* The corrected T1 and T2 contrasts are 4407.66 and 4365.15 ppm. Joint **4386.41 ppm**, internal scatter 105.97 ppm, adjacent-pair sensitivity 122.49 ppm. Four-segment blocks with trend refits give SD 251.71 ppm and central simulation range 3991 to 4962 ppm. These summaries address different sources of uncertainty.
* The original-map correlation was 0.9486. The corrected 29-channel Pearson correlation is **0.95416**, with 0.95411 from the separate batched trace solver. Scaling T1 by 0.8170 leaves χ² 99.76 for 28 nominal degrees of freedom. Detailed shapes differ. The measurements share instrument, trend estimate and noise model.
* Across nine reductions C ranges from 4157 to 5670 ppm. The differential A/B reduction gives r = -0.1985. Using a different star's same detector rows as a denominator is a severe stress. The compact pipeline product gives about 5106 ppm. For segment 4 relative to 10 the median of compact channel sums differs from RATE by +2012 ppm at 11.375 and +6142 ppm at 12.475 µm. Summing per-row medians instead is a different estimator. The tail and its calibration remain sensitive to extraction.

## Timing on shared support

In minutes, red minus blue. The first four columns below use fractional exposure overlap. The quoted SDs come from refitting four-segment RATE blocks or 20-subbin X1D blocks. X1D retains segment 0 after its first 0.3 hours. The final columns give a separate center selection as in the higher-cadence comparison.

| Phase range | RATE T1 | RATE T2 | X1D T1 | X1D T2 | X1D centers T1 | X1D centers T2 |
|---|---:|---:|---:|---:|---:|---:|
| -0.0989 to +0.0448 | 26.44 ± 5.86 | 17.03 ± 2.73 | 24.66 ± 4.07 | 19.27 ± 2.97 | 24.74 | 19.36 |
| -0.0840 to +0.0298 | 17.70 ± 3.69 | 11.75 ± 1.79 | 17.73 ± 2.67 | 13.01 ± 2.21 | 17.77 | 12.99 |

Linear interpolation on the native common center span gives 17.29 and 11.43 min. RATE center-only cuts on the narrow rounded interval give 21.41 and 7.38 min because both sample sets change. The wide X1D center values fall to 14.51 and 19.16 min under a line, or 17.92 and 19.61 under a quadratic. Under the nine RATE reductions wide overlap spans 6.6 to 38.8 and 14.9 to 19.6 min. The red sign is more stable than the amplitude. Neither an onset time nor grain travel time is measured.

## Adversarial checks

* In a direct leakage check, perturbing only reserved pixels changes the held spectrum by about 20218 ppm on average and leaves the training fit, projection, response weights and covariance unchanged. The small classifier selects a San Carlos label for **1 of 5 disjoint** and **6 of 190 overlapping** control windows. Maximum C is +453 and +294 ppm, respectively. Neither set reaches target C or its improvement over gray. The small samples, reused frames, interpolation versus extrapolation and retrospective selection preclude a global significance.
* The B, left and right control contrasts are -788 ± 409, -309 ± 81 and -77 ± 91 ppm on the internal scatter convention. A negative left signal and early companion structure warrant caution. All three are called gray by the one-sided evaluator. Gray injections are classified gray in 147 of 190 cases. Fo95, Fo100, Z300 with fmax 0.8 and Z551 with fmax 0.8 all receive the Z738 label in 190 of 190 cases each.
* With segments 20 to 22 reserved, signed eclipse estimates are -154 and -104 ppm in 5 to 8 and 8 to 12 µm, respectively. Three-segment block null SDs are 48 and 70 ppm. A line gives -142 and -122, a quadratic -123 and -46 ppm. The red band includes the separately integrated 11.75 to 12.00 µm interval. The blue excursion is negative and deserves scrutiny. There is no positive eclipse measurement or validated upper limit.

## Which physical conclusions remain open?

**Conditional: S · E1 · [PHYS].** Exact Fo89, mantle provenance, a unique lattice temperature or radial sequence, and a causal attribution to radiation pressure are hypotheses. The two-event measurement survives their failure.

| Conditional library fit | Full χ² | Interpretation |
|---|---:|---|
| San Carlos 551 K, fmax 0.8 | 163.1 | Best same-material pair for the primary reduction, 25 nominal degrees of freedom |
| San Carlos 738 K, fmax 0.6 | 186.1 | Improves to 142.2 with profiled opacity, mean tau about 0.27 |
| Fo95, fmax 0.8 | 286.8 | Separate laboratory sample |
| SiC, fmax 0.6 | 634.2 | Strongest single material outside crystalline olivines here |
| Two components without crystalline olivine | 473.6 | Materials and shapes may differ |
| Flexible mixture without crystalline olivine | 309.4 | Many nonnegative weights |
| Flexible mixture without San Carlos | 86.8 | Includes other crystalline olivines |
| Flexible San Carlos only | 79.6 | No unique size or temperature |
| Fully flexible library | 59.2 | Unequal dimensions prevent direct significance conversion |

The best pair leaves a 6.37 maximum absolute symmetrically whitened residual. Full T1 and T2 prefer different templates. Restricting to 6.75 µm and longer or using diagonal errors selects 300 K. Quadratic detrending favors SiC among the paired models. Changing the void quadrature from the endpoint grid to 16 Gauss-Legendre nodes gives χ² 174.5 for 551 K at 0.8 and 648.4 for SiC at 0.8. The finite-star and emission sensitivities change the preferred temperature. No credible absolute fit or temperature interval follows. Training San Carlos weights on T1 and predicting T2 with one scale gives χ² 157.5 against 269.8 without crystalline olivine. Reversing the direction gives 202.7 against 347.2.

The four disjoint zones use segments (2,3,35,36), (4,5,37,38), (6,39) and (7,8). Their four-channel red to six-channel blue ratios are 0.88, 1.59, 2.64 and 4.31. T2 has no fourth zone. With 738 K at 0.8 the last fitted lognormal center reaches the 0.08 µm grid floor. For 738 K at 0.6, a common shape with variable opacity plus gray gives total loss 814.5, compared with 675.4 for variable thin sizes plus gray. Both leave structure. The illustrative pressure model improves with launch freedom but fails to predict the other event accurately. None of these fits measures transport causality.

## What could overturn this result?

Before a reserved epoch, fix these bands, phase windows, reference choices, extraction and competing models. Obtain full ingress and far egress with source-specific calibration, independent simultaneous optical or near-infrared observations, and group-level detector checks. An achromatic event of comparable sensitivity or a repeatable control signal as strong as A would challenge the repeating interpretation. Fit the short band and predict longer crystalline features near 16, 19 and 23 µm without retuning, if sensitivity and timing allow. Separate JWST visits require an explicit variability model. [Data and algorithms](METHODS.md) | [Machine-readable evidence](results/bd05_4868_ab_reanalysis_v2.json).
