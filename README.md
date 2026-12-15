<!-- Release Metadata -->
**Author:** David Jiménez Alba (`@noemascope`, ORCID: `0009-0007-2264-3540`)  
**Scope:** Independent, open, offline-reproducible quantitative archival reanalysis of **JWST GO 8739** (PI Marc Teng Yen Hon; co-PI Nick Tusay) MIRI/LRS P750L observations of **BD+05 4868 Ab** (`Gaia DR3 2700378125204437760`, `TIC 466376085`). **No first-discovery priority is claimed** — Marc Hon (Exoplanets 6, Porto, July 1, 2026, p. 119) and Nick Tusay (Cool Stars 23, Tokyo, June 18, 2026, C408, pp. 32-33; AASTCS 11) previously presented the MIRI spectroscopy and grain evolution; see [`SOURCES.md`](SOURCES.md) and Hon et al. (2025, `arXiv:2501.05431`) & Öberg et al. (`arXiv:2612.17542`).  
**Certified Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):**
- **Primary Claim:** `S · E2 · [PHYS]` (Independent open two-transit MIRI/LRS spectral contrast & chromatic-timing benchmark)
- **Conditional Hypotheses:** `S · E1 · [PHYS]` (Exact Fo89 composition, mantle origin, lattice temperature, unique grain-size sequence, and radiation-pressure causality)
- **Cross-Model Certification:** Independent hostile **`GPT-6.3 Astra (max)` Round 2 + Round 3 (`VERDICT: ASTRA_CERTIFIED_P2_EUREKA`)** (`124/124` input manifest, `132/132` full manifest, `0` network imports across 10 Python files, minimal input-only cold replay `exit 0`, `0`-byte `stderr`, `4/4` byte-exact JSON + PNGs). See [`ASTRA_AUDIT_BD05_4868_AB_R2.md`](ASTRA_AUDIT_BD05_4868_AB_R2.md) and [`ASTRA_AUDIT_BD05_4868_AB_R3.md`](ASTRA_AUDIT_BD05_4868_AB_R3.md).
- **Complete Byte-Exact Raw Archive (Zenodo Permanent DOI):** [10.5281/zenodo.25259550](https://doi.org/10.5281/zenodo.25259550)

---

# BD+05 4868 Ab | Two transits through a changing dust tail

A broad trough near 9 µm and a stronger band near 11 µm return in both transits. The longer-wavelength absorption also has a later centroid. The strength and timing of those features give grain models two separate tests.

**S · E2 · [PHYS] proposed for the measured benchmark.** This is an independent, open, offline-reproducible quantitative archival reanalysis of an already disclosed JWST observation. It uses the two events of one visit. It adds no observing epoch. The independent formal review is pending. No new discovery or public priority is claimed.

**Conditional: S · E1 · [PHYS]** for exact Fo89, a mantle source, a lattice temperature, a unique sequence of radii, and radiation pressure as the mechanism. A laboratory name identifies a sample. Several different populations can give related spectra.

[Measurements and limits](EVIDENCE_SUMMARY.md) | [Audit trail and estimators](METHODS.md) | [Credit and provenance](SOURCES.md)

1. [Two spectra and residuals](figures/fig1_spectrum_and_family_ranking.png)
2. [Chromatic timing and disjoint zones](figures/fig2_chromatic_timing_and_color_trend.png)
3. [Detector and control checks](figures/fig3_detector_controls_nulls_and_systematics.png)
4. [All numerical results, including the individual control outcomes](results/bd05_4868_ab_reanalysis_v2.json)

## Replay

Use 64-bit CPython 3.12.0 on Windows, pinned packages in [requirements.txt](requirements.txt) and the bundled Matplotlib fonts. The command below regenerates the JSON and all three PNGs. Those four paths may be absent on entry. Every other payload file must be present. The SHA-256 manifest covers everything except itself. Run this in the bundle directory, without redirects that change the working directory or the numerical backend.

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:NUMEXPR_NUM_THREADS = '1'
$env:PYTHONHASHSEED = '0'
$env:PYTHONUTF8 = '1'
python -B -W error::RuntimeWarning verify_offline.py
~~~

The verifier refuses socket connections, checks the input hashes, computes all products, and checks their bytes against the manifest. A successful reproduction returns zero with empty standard error. Matching the reference rendering requires the same versions, fonts and numerical environment. Different binaries, even at matching nominal versions, can change least squares convergence and the final bytes.

The offline boundary is the archived RATE image, lossless in-band integration flux and DQ bit, trace calibration, optical constants, and saved public-source records. The verifier reconstructs all integration channel fluxes before scoring them. It does not rerun ramp calibration, redownload observations, or search for new publications. The source acquisition tools are excluded from execution. The coverage and caveats of that boundary are in [SOURCES.md](SOURCES.md). This package is for private review.

## v2.1 Packaging Update (Post-Astra Round 2)
- Preserves both v1 (`p2_bd05_4868_ab_olivine/`) and v2 (`p2_bd05_4868_ab_reanalysis_v2/`) untouched for provenance.
- Removes optional acquisition helper scripts (`tools/`, including `priority_live_check.py`) from the offline bundle so zero network-client imports exist anywhere in the tree.
- Adds `inputs_manifest.sha256` covering immutable `raw_data/` and offline runtime modules so a minimal input-only staging directory runs `verify_offline.py` without prose files, while `manifest.sha256` seals the complete distribution.
- Replaces all literal count strings in `plates.py` with dynamically computed quantities and clarifies `center-selected wide window` on Figure 2.
