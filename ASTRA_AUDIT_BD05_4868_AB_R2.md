# BD+05 4868 Ab | Round 2 hostile referee report

15 December 2026 UTC · Private review · JWST GO 8739 · MIRI/LRS slitless P750L · Option A

**ASTRA_NEEDS_FIX**

The two-event benchmark passes the scientific review. The documented cold build reproduces all four outputs byte for byte. The narrower input-only build fails, the sealed tree contains one optional network import, and several count labels remain literal. These are bounded release defects. None overturns the positive spectral contrast or later red centroid.

| Scientific scope under [the frozen scale](../../../../DISCOVERY_CLASSIFICATION_SCALE.md) | Assessment |
|---|---|
| **Primary: S · E2 · [PHYS]** | Internally verified quantitative archival benchmark for these two transits. The useful reference consists of the corrected 29-channel spectra, signed centroids on specified shared phase windows, and measured variation under alternative reductions. A future complete event can test both observables. |
| **Conditional: S · E1 · [PHYS]** | Exact Fo89, mantle provenance, lattice temperature, a unique sequence of radii, and radiation pressure as the cause remain candidate interpretations. No measured temperature interval follows. |

The scale's #800 is an appropriate analogy for useful spectroscopic verification in a known system. No new census member or demonstration of a distinct mechanism earns S+. The two transits are separate tests within one visit. RATE and X1DINTS share photons. Neither the earlier team disclosures nor local code variants establish external validation of these particular numbers. I cannot attest the specific GPT-6.3 Astra (max) runtime named in scale §4. This is a technical referee assessment, with no identity attestation or public priority clearance.

**Scope of review.** I used the [Round 1 findings, §9](ASTRA_AUDIT_BD05_4868_AB.md), the [sealed v2 submission](../../07_exoplanet_bio_w6/p2_bd05_4868_ab_reanalysis_v2/README.md), and hash-checked [independent Round 1 evidence](bd05_4868_review/review.sha256). I tested the submitted estimator against an independent reduction and new calculations. The expected values were known. I rechecked the two conference programs, without repeating the old absence search. All replay and analysis files are under [the Round 2 workspace](bd05_4868_review_r2/). No release, submission or researcher contact took place.

## 1. Integrity and three cold starts

The [before inventory](bd05_4868_review_r2/baseline.json) covers the entire 166,573,373-byte v2 tree. The manifest's own SHA-256 is `007a359c23172ed3a5a545e03dda949207373ba6597248170deb56cc3f56ed98`. I verified **134/134** distinct relative entries with exact file-set equality except the manifest. All **15 JSON** documents passed strict UTF-8, duplicate-key, nonfinite constant and finite re-serialization checks. I found zero U+2013/U+2014 in **78** text files and zero `__pycache__` directories.

The [staging program](bd05_4868_review_r2/custody.py) created fresh directories, copied files individually and recorded starting hashes. No generated JSON or PNG, figure directory or results directory was present. Archived evidence JSON belongs to the inputs. The documented run used Windows x64 CPython 3.12.0, NumPy 2.3.5, SciPy 1.18.0, scikit-learn 1.9.1, Astropy 8.0.3, Matplotlib 3.10.8 and Pillow 12.0.0. I set `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `NUMEXPR_NUM_THREADS` each to `1`, `PYTHONHASHSEED=0`, `PYTHONUTF8=1`, and kept temporary and Matplotlib directories in the review workspace. Each command was `python -B -W error::RuntimeWarning verify_offline.py`.

| Initial payload including manifest | Files | Exit | stderr bytes | Result |
|---|---:|---:|---:|---|
| [113 raw inputs, manifest and entry point](bd05_4868_review_r2/literal.json) | 115 | 1 | [315](bd05_4868_review_r2/literal.err) | `verify_offline.py:108` cannot import `photometry`. |
| [Same plus eight local runtime dependencies](bd05_4868_review_r2/modules.json) | 124 | 1 | [645](bd05_4868_review_r2/modules.err) | `verify_offline.py:40` requires the seven remaining non-output files. |
| [README contract, every sealed non-output file](bd05_4868_review_r2/sealed.json) | 131 | **0** | [0](bd05_4868_review_r2/sealed.err) | [Runtime](bd05_4868_review_r2/sealed.out) reverified **134/134**. Inputs unchanged. Final tree identical to v2. |

The seven additional files are README, METHODS, SOURCES, EVIDENCE_SUMMARY, `requirements.txt`, `tools/pack_rows.py` and `tools/priority_live_check.py`. Under the README definition they are immutable payload. The second probe separates the dependency on these files from Python modularity. The documented procedure establishes exact reproducibility in this environment. A literal raw-input plus single-script distribution has a different result.

**Network boundary.** Static parsing of all 12 Python files finds zero explicit network imports in the verifier and its eight local dependencies. Its audit hook refuses selected socket events. `tools/priority_live_check.py:11` imports `requests` and line 40 calls `requests.get`. That optional acquisition tool is mandatory as a hashed file and was never run. The whole-tree count is **one**. The OS network stack remained available.

| Generated v2 file | Recomputed SHA-256, equal to sealed file and manifest |
|---|---|
| `results/bd05_4868_ab_reanalysis_v2.json` | `7daebb6eb21ea0245d52ec060099891fa6db625a8c3f9ae77a462e19bc7d6f50` |
| `figures/fig1_spectrum_and_family_ranking.png` | `fd9ec3a03390080e112756d6282e226a19ca578129629078e87838fb59273d07` |
| `figures/fig2_chromatic_timing_and_color_trend.png` | `e18e426386acf4348717ee32251f127d5eea5369a3468360b175a111d797e991` |
| `figures/fig3_detector_controls_nulls_and_systematics.png` | `bdbb416a485e2b382eac2580977a95cfbafd6b92e353ceb88a9f2242c941c2d1` |

## 2. Round 1 finding 1 | Priority and credit

**Closed for Option A.** The deleted zero-prior-claims field is absent. `gate_v0.first_discovery_eligible` is false and `prior_result_books` is 2. README, SOURCES, EVIDENCE_SUMMARY and the JSON scope agree. The work offers transparent numerical comparisons. There is no assertion that nobody has computed similar quantities.

- Nick Tusay's [Cool Stars 23 program entry](https://coolstars23.github.io/program.html#thursday-12-15-nick-tusay) is Thursday 18 June 2026 at 12:15 in Tokyo. [C408, PDF leaves 32 and 33](https://coolstars23.github.io/docs/CS23_abstract_book.pdf#page=32) covers the obtained MIRI visit and two transits. [His CV, pp. 1 and 4](https://tusay.github.io/images/CV.pdf#page=4) supports his role and the March [AASTCS 11](https://aas.org/meetings/exoplanet_atmospheres) listing. The CV is secondary evidence for March.
- Marc Hon's [Porto program entry](https://www.iastro.pt/research/conferences/exoplanets6/index.html?opt=programme) is Wednesday 1 July 2026 at 10:00. [Exoplanets 6, p. 119](https://www.iastro.pt/research/conferences/exoplanets6/EXO6_Talk_Abst_ebook.pdf#page=119) already describes the spectrum and varying grain properties. Both meetings preceded the archived public release on 11 October 2026.

The hashes of the two complete books, CV and [GO proposal](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/8739/) in the earlier independent archive agree with the v2 receipts. This closes the credit requirement without claiming a complete census of earlier publications.

## 3. Round 1 finding 2 | Identity, detector coordinates and clocks

**Closed.** [The archive check](bd05_4868_review_r2/archive_test.py) compares the 40 RATE segments and five backgrounds to v1, plus the compact product to **all 40** earlier independently archived X1DINTS FITS files. [Results](bd05_4868_review_r2/archive_test.json) include source hashes. The 48,850 integration times agree in both clocks. All 13,971,100 in-band flux values and corresponding DQ bit-zero flags match the source, including missingness. Independent rebinning of all 30 channels gives a maximum relative error of 8.88 × 10⁻¹⁶. The original 29-channel reference matches exactly. The missing integration/channel cell [22006, 8] is retained.

- The archived Gaia cone identifies A as **2700378125204437760** (G 9.844, TIC 466376085), B as **2700378125203895808** (G 12.771). The reported propagated A/header offset is 0.00047 arcsec. Their fitted x coordinates at row 185 are 35.530 and 46.113. The same row samples different wavelengths in B.
- All headers give one-based y limits 8 through 395. The 388 baseline wavelengths occupy `wave_row[7:395]`, ending at row 394. The 286 in-band rows are 103 through 388. The [pipeline convention](https://github.com/spacetelescope/jwst/blob/3.0.0/jwst/extract_1d/extract.py#L1872) and [CRDS trace](https://jwst-crds.stsci.edu/unchecked_get/references/jwst/jwst_miri_specwcs_0015.fits) give median predicted-minus-assigned residual **+0.026809 px**, formerly **−0.973191 px**.
- The [aperture reference](https://jwst-crds.stsci.edu/unchecked_get/references/jwst/jwst_miri_extract1d_0007.json) has median sky x = 10 to 17 and 54 to 61 and source 30 to 41, zero based, inclusive. The independent sky controls use 18 to 25 and 58 to 66. Figure 3 shows rows 112 to 174, 11.418 to 12.497 µm. The segment 4/10 X1D-minus-RATE discrepancies are +2011.5 and +6141.5 ppm at 11.375 and 12.475 µm. Extraction matters.
- UTC midpoints run from **2025-10-09 11:49:16.56** to **2025-10-11 00:34:40.01**. The plotted **36.75-hour visit** uses 36.75396 h elapsed BJD_TDB. UTC elapsed is 36.75651 h, rounding to 36.76. The period is 30.52486 h. There are five science exposures, eight segments each.
- C averages 11.125 and 11.375 µm and subtracts 9.125 µm. This fixed reference need not be the minimum bin. T1 bottoms at 9.375, T2 at 9.125. Timing uses six blue channels [5.00,6.50) and four red [10.75,11.75). Eclipse uses 12 and 16 equal-width bins spanning [5,8) and [8,12), with a separate [11.75,12.00) measurement in place of the broader bin.

## 4. Round 1 finding 3 | Contrast, common phase, errors and nulls

**Closed for the measured benchmark.** [Direct recomputation](bd05_4868_review_r2/parity.json) gives the following results. The separate reduction used the independent Round 1 detector extraction on the corrected row map.

| Estimator | C T1 (ppm) | C T2 (ppm) | C joint (ppm) | Pearson r |
|---|---:|---:|---:|---:|
| v2 arrays | 4407.662 | 4365.152 | 4386.407 | 0.954160 |
| Independent extraction | 4407.674 | 4365.161 | 4386.417 | 0.954091 |
| v2 batched trace solver | | | 4386.405 | 0.954109 |

The v1 JSON really reports **0.9486**. The v2 old-map diagnostic yields 0.94857449. Its C of 4443.10 is a regression under v2 processing, distinct from v1's frozen 4443.82. The corrected T2/T1 scale **0.817038** leaves **χ² 99.76 for 28 nominal degrees of freedom**. Identical shape fails that diagnostic. The joint internal and adjacent-pair scatter estimates are 105.97 and 122.49 ppm. Across all nine reductions, C spans 4157.0 to 5669.6 ppm. A/B preserves the contrast with a negative spectral correlation of −0.1985. No blanket nine-method shape invariance survives.

### Direct timing calculation

I [integrated signed depth moments](bd05_4868_review_r2/moments_check.py) on an unwrapped clock at cycles 316 and 317. The exposure intersection midpoints, actual cadence edges and shared windows enter the integrals. There is no extrapolated T2 tail. Ten X1DINTS subdivisions per segment give **5.4972 min** median cadence. I used the independent integration series, including the 0.3 h anchor trim, and the RATE channel fluxes. The other X1D cadence is 2.749 min. Agreement with the v2 fractional and center estimators is within 0.000001 min on the same inputs.

| Phase window | RATE T1 | RATE T2 | X1DINTS T1 | X1DINTS T2 | X1DINTS centers T1 / T2 |
|---|---:|---:|---:|---:|---:|
| [−0.0989,+0.0448] | +26.44 ± 5.86 | +17.03 ± 2.73 | +24.66 ± 4.07 | +19.27 ± 2.97 | +24.74 / +19.36 |
| [−0.0840,+0.0298] | +17.70 ± 3.69 | +11.75 ± 1.79 | +17.73 ± 2.67 | +13.01 ± 2.21 | +17.77 / +12.99 |

All entries are red minus blue in minutes. The first four use fractional overlap and conditional block-refit SD. On independent RATE depths the wide results are +26.30 and +17.03 min, narrow +17.62 and +11.75. Linear interpolation over shared centers gives +17.29 and +11.43. The narrow RATE center cut yields +21.41 and +7.38. The wide RATE results span 6.55 to 38.80 for T1 and 14.89 to 19.56 for T2. X1D wide center selection gives 14.51 / 19.16 under a line, 17.92 / 19.61 under a quadratic. Extended RATE T1 alone gives 41.64 ± 6.43. The stable result is the sign on these common intervals. No onset or travel time was measured.

**Refit uncertainty.** I independently solved the 96-timescale linear subproblems by pseudoinverse using circular blocks of complete residual spectra, re-normalization and trend selection on each draw. I evaluated the measured-shape and achromatic injections. [RATE, 2000 four-segment draws](bd05_4868_review_r2/rate_test.json) yields **251.7092 ppm** SD and central 95% simulation range **3991.25 to 4962.31 ppm**. The largest RATE lag-summary difference was 0.00868 min in a percentile, and the largest overlap SD difference was 0.00109 min. [X1DINTS, 1024 twenty-subbin draws](bd05_4868_review_r2/x1d_test.json) agrees within 0.000001 min. The documented cold build itself is byte exact. The residual pool is short, the trend model conditional and the controls mainly interpolations. The distribution is not a survey-wide false-alarm calibration. The global 48σ implication is gone.

The zones [2,3,35,36], [4,5,37,38], [6,39], [7,8] contain **12 distinct segments**. Their red/blue ratios are **0.881, 1.591, 2.638, 4.306**. Segment 7 is used once. Far T2 is null. The 738 K, 0.8 far-zone fitted center hits the 0.08 µm grid floor.

### Exclusion tests and eclipse

[Control challenges](bd05_4868_review_r2/holdout_check.py) reconstructed the **5** disjoint and **190** overlapping windows, checked every training complement and recounted all results. I then exercised the sealed copy's projection with a different wavelength-dependent pixel perturbation. For the target, three blocked controls and eclipse, mean absolute held-spectrum changes were 36,383 to 36,830 ppm. Training fluxes and depths, kernels, coefficients, projection, response counts and covariance stayed **exactly unchanged**. This is a fixed-validity-mask test. [Perturbations and recount](bd05_4868_review_r2/holdout_test.json).

| Held-out sample | Maximum C (ppm) | C at least target | San Carlos classifier wins | Gray |
|---|---:|---:|---:|---:|
| Disjoint | +453.27 | 0/5 | 1/5 | 3/5 |
| Overlapping | +293.64 | 0/190 | 6/190 | 161/190 |

No window reached target improvement over gray. The classifier tests six families with a gray floor and a threshold of ten in loss improvement. A mineral label and a target-strength event are different outcomes. B, left and right give **−788 ± 409**, **−309 ± 81**, **−77 ± 91 ppm**. All three are called gray by this one-sided rule. The negative left signal is material. Of 190 gray injections, 147 are called gray. Fo95, Fo100, Z300 at 0.8 and Z551 at 0.8 each receive the Z738 label in 190/190 trials. These are post-extraction tests of an incomplete dictionary.

Reserving 20 through 22 before spatial and temporal fitting gives **−153.65 / −104.08 ppm** in the two eclipse bands. The independent earlier extraction gave [−153.87 / −104.26](bd05_4868_review/eclipse.out). I confirmed −141.62 / −121.91 under a line and −123.35 / −45.83 under a quadratic. The three-segment null SDs are 48.22 / 69.76 ppm. No permitted run crosses the withheld interval. The negative excursion stays visible. There is no positive eclipse result or calibrated upper limit.

## 5. Round 1 finding 4 | Comparable physical rivals

**Closed by limiting the scope to E1 for the physical interpretation.** The primary observable requires no unique mineral, temperature or force. I combined 22 hash-checked independent Round 1 optical kernels with [11 additional calculations](bd05_4868_review_r2/extend.py) using that review's independent coated-sphere solver and the v2 optical data. All 16 material or temperature entries have hollow-volume limits 0.6 and 0.8. The 33rd entry is a solid 738 K comparison. This tests amorphous silicates, SiC, MgO, corundum, spinel, quartz, enstatite, iron, fayalite and other Mg fractions as well as San Carlos.

I [rebuilt the Gaussian row response](bd05_4868_review_r2/mineral_test.py) with supplied count weights, grid step 0.025 µm and R = 40, 100, 160 at 5, 7.5, 10 µm, held at 160 thereafter. I recomputed the covariances, used Cholesky whitening and nonnegative least squares on each of **238** admissible radius pairs for each template. The **231** best losses over 33 templates and seven data/error choices agree within 0.000010 in χ². [Calculated versus submitted losses](bd05_4868_review_r2/model_comparison.json).

| Data and covariance | Winning San Carlos sample and maximum void fraction | χ² |
|---|---|---:|
| Full, Ledoit-Wolf | 551 K, 0.8 | 163.11 |
| Full, adjacent pairs | 551 K, 0.8 | 120.83 |
| Full, diagonal | 300 K, 0.8 | 154.57 |
| From 6.75 µm, Ledoit-Wolf | 300 K, 0.8 | 138.14 |
| From 6.75 µm, pairs | 300 K, 0.8 | 103.49 |
| T1 alone / T2 alone | 551 K, 0.8 / 738 K, 0.6 | 123.69 / 118.48 |

The full winner leaves **163.11 for 25 nominal degrees of freedom** with maximum absolute symmetrically whitened residual **6.37**. Full paired losses are 186.11 for Z738 at 0.6, 286.76 for Fo95 at 0.8 and 634.17 for SiC at 0.6. Quadratic detrending instead selects SiC at 0.8. Sixteen-point void quadrature gives 174.52 for Z551 at 0.8 and 648.40 for SiC at 0.8.

[Independent mixture and prediction fits](bd05_4868_review_r2/independent_mixture.json) recover the arbitrary two-component results of **128.68** for San Carlos and **473.57** excluding crystalline olivine. Flexible mixtures yield **309.35** excluding crystalline olivine, **86.80** excluding San Carlos, **79.64** using San Carlos alone and **59.17** for all templates. Training San Carlos on T1 and rescaling once on T2 gives **157.45** against **269.80** without crystalline olivine. Reverse scores are **202.74** against **347.19**. These share calibration and have different flexibility. Relative loss alone cannot establish unique chemistry.

I independently checked six templates across nine shifts through ±0.10 µm, resolution multipliers 0.7 and 1.3, and optically thin emission at 600, 1000, 1500 and 2000 K. Loss differences stay below 0.0015 using the independent, shorter model grid. I forward-evaluated six reported saturation solutions. Z738 at 0.6 improves to **142.18**, tau 0.271, covering fraction 0.0132. The nonlinear search samples selected basins. Emission alone retained 551 K. The approximate finite disk changes the winner to 738 K and, with 1000 K emission, to 928 K. A smooth response and an on-axis phase function are sensitivity assumptions.

Common size with variable opacity plus gray gives **814.48** against **675.41** for changing thin sizes plus gray. The replay includes stellar-spectrum-weighted Qpr, launch alternatives and size-dependent survival. Adding launch and loss freedom reduces the radiation-only event-transfer losses from 124.3 / 299.0 to 73.9 / 166.3. The optical proxy and survival law remain illustrative. I reviewed and replayed the finite-disk and orbital calculations, without an independent dynamical inversion. No unique causal or thermometric inference passes.

## 6. Round 1 finding 5 | Plates, numerical parity and follow-up

**Layout and scientific annotations pass. Literal count text remains.** I visually inspected all three full-size PNGs. I also [rebuilt them from the saved numerical results and archived coordinates](bd05_4868_review_r2/plate_check.py) with the sealed plotting functions. All three 2880 × 2240 files again match their hashes. The [render checks](bd05_4868_review_r2/plate_metrics.json) tracked text actually drawn, excluding dormant tick objects. Across 17 axes, 271 drawn texts and ten legends I found zero text-box collisions, zero legend intrusions and zero clipped labels. Non-background ink stays at least 62 px inside the canvas.

| Plate | Inspection |
|---|---|
| [1. Spectra](../../07_exoplanet_bio_w6/p2_bd05_4868_ab_reanalysis_v2/figures/fig1_spectrum_and_family_ranking.png) | Correct visit and UTC labels. A and B visible with no plotting offsets. The 29-channel correlation, scaling discrepancy, losses and two residual views agree with the JSON. |
| [2. Timing](../../07_exoplanet_bio_w6/p2_bd05_4868_ab_reanalysis_v2/figures/fig2_chromatic_timing_and_color_trend.png) | Descriptive title, both windows, T2 cutoff and separate extended T1. The crosses flag omitted ratios at T1 segments 8 and 9. Far T1 is explicit. The four plotted conditional losses are 265.9 / 260.3 / 237.4 / 68.2. The subtitle's +24.7 / +19.4 matches `wide_centers`. Adding “center-selected” would distinguish it from the overlap pair +24.7 / +19.3 at one decimal. |
| [3. Diagnostics](../../07_exoplanet_bio_w6/p2_bd05_4868_ab_reanalysis_v2/figures/fig3_detector_controls_nulls_and_systematics.png) | Both pipeline sky strips and source appear. All three control lines, five separate block points and the overlapping C histogram are visible. The 0/190 and 0/5 labels now use C and come from computed counts. The nine-reduction count is dynamic. The shift sign is labeled. |

[Prose checks](bd05_4868_review_r2/parity.py) matched 76 explicit strings or formatted quantities, including both timing rows, controls, eclipse, ratios and mineral losses. The removed priority field, stale 0.9774, 48σ formulation and coordinated-parallel MIRI+NIRSpec plan are absent. The follow-up now asks for an independently observed epoch with complete ingress and far egress, group-level checks, source-specific calibration, separate optical/NIR coverage or variability modeling across visits, and pre-specified predictions near 16, 19 and 23 µm. [JWST parallel geometry](https://jwst-docs.stsci.edu/jppom/parallel-observations/coordinated-parallel-observations) is respected.

## 7. Remaining blockers and exact retest

I applied the requested zero-import and zero-hardcoded-count tests literally to the submitted tree and rendered annotations. The numerical claims are consistent under the documented build. The following items prevent an unqualified certificate under the stricter instructions.

1. **Input-only replay and network boundary.** Supply a self-contained offline entry point for the raw-input test, or a separately sealed immutable runtime payload with its own manifest. A minimal run must validate its inputs, regenerate all four products, verify their bytes and return 0 with empty stderr without requiring prose or acquisition helpers. Retain the full distribution manifest for release integrity. Move `tools/priority_live_check.py` outside the offline tree, retaining the archived receipts and provenance. The two failed probes and one optional import are a single packaging issue. Modular scientific code itself is acceptable.
2. **Literal count strings.** In [plates.py](../../07_exoplanet_bio_w6/p2_bd05_4868_ab_reanalysis_v2/plates.py), line 193 fixes “three lower rows” even though the count should come from the controls. Lines 142 and 164 fix “four-segment” and “four red channels”. Use the selected block length and red-index count or omit the numbers. Line 27 fixes the page total `03` and line 207 fixes ticks [1,3,5]. Derive these from the output and block lists for complete compliance. The counts are correct today. The result-bearing trial totals at line 211 already pass. Clarifying the Figure 2 estimator is an editorial recommendation.

Any corrected release should receive fresh hashes and a cold rerun while preserving both existing versions. Under the README-only replay contract and a test confined to runtime imports and computed success counts, those narrower checks already pass. The scientific grades above apply exclusively to the re-scoped claims. The separate model-identity requirement in §4 remains unattested here.

**Custody at close.** SHA-256 comparison confirmed **111/111 v1** and **135/135 v2** files unchanged, including both manifests. [Round 2 evidence index](bd05_4868_review_r2/review.sha256) covers the scratch evidence. The review does not modify either release.

VERDICT: ASTRA_NEEDS_FIX
