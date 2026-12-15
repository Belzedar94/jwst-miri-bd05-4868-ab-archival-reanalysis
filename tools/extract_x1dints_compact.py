"""Build the compact X1DINTS integration table frozen in raw_data/x1dints_compact/.

Not executed by verify_offline.py. It documents exactly how the frozen arrays were derived from the 40 public
per-segment MAST products jw08739001001_04103_<exp>-seg<nnn>_mirimage_x1dints.fits (JWST GO 8739, obs 001).
Usage: python extract_x1dints_compact.py <dir_with_40_x1dints_files> <output_dir>

Per segment and channel: rows with DQ bit 0 clear and finite flux in > 97% of integrations are kept; each row
is normalized by its segment median, values deviating by > 8 x 1.4826 x MAD from the row median are masked, and
the channel flux is the row-median-weighted mean of the normalized rows times the summed row medians.
The same collapse is applied to the BACKGROUND column.
"""
import glob
import hashlib
import json
import os
import re
import sys

import numpy as np
from astropy.io import fits

EDGES = list(np.round(np.arange(5.0, 11.75 + 1e-9, 0.25), 4)) + [12.30, 12.65]
CHANNELS = [(EDGES[i], EDGES[i + 1]) for i in range(len(EDGES) - 1)] + [(11.75, 12.00)]


def seg_key(fp):
    m = re.search(r"_(\d{5})-seg(\d{3})_", os.path.basename(fp))
    return int(m.group(1)), int(m.group(2))


def sha256(fp):
    h = hashlib.sha256()
    with open(fp, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def collapse(z, use):
    v = z[:, use]
    out = np.full(v.shape[0], np.nan)
    m = np.array([np.median(c[np.isfinite(c)]) for c in v.T])
    q = v / m[None, :]
    c = np.array([np.median(col[np.isfinite(col)]) for col in q.T])
    s = np.array([1.4826 * np.median(np.abs(col[np.isfinite(col)] - c[j])) for j, col in enumerate(q.T)])
    bad = ~np.isfinite(q) | (np.abs(q - c[None, :]) > 8.0 * s[None, :])
    q = np.where(bad, 0.0, q)
    w = np.where(bad, 0.0, m[None, :])
    wsum = w.sum(axis=1)
    ok = wsum > 0
    out[ok] = (q * w).sum(axis=1)[ok] / wsum[ok] * float(np.sum(m))
    return out


def main(src, dst):
    files = sorted(glob.glob(os.path.join(src, "*jw08739001001_04103_*-seg*_mirimage_x1dints.fits")), key=seg_key)
    assert len(files) == 40, len(files)
    os.makedirs(dst, exist_ok=True)
    F, S, T, U, SEG, INTN = [], [], [], [], [], []
    prov = []
    lam_ref = None
    for k, fp in enumerate(files):
        with fits.open(fp, memmap=False) as h:
            it = h["INT_TIMES"].data
            ex = h["EXTRACT1D"].data
            hdr = h["EXTRACT1D"].header
            lam = np.array(ex["WAVELENGTH"][0], dtype=float)
            if lam_ref is None:
                lam_ref = lam
                ystr, ystp = int(hdr["EXTRYSTR"]), int(hdr["EXTRYSTP"])
                h0 = h[0].header
                hdr_keep = {}
                for kk in ["EXTRXSTR", "EXTRXSTP", "EXTRYSTR", "EXTRYSTP", "SRCTYPE"]:
                    if kk in hdr:
                        hdr_keep["EXTRACT1D." + kk] = hdr[kk]
                for kk in ["CAL_VER", "CRDS_CTX", "R_EXTR1D", "R_SPCWCS", "S_EXTR1D", "S_BKDSUB", "SUBARRAY",
                           "SUBSTRT1", "SUBSTRT2", "SUBSIZE1", "SUBSIZE2", "PA_APER", "VPARITY", "TARGNAME",
                           "TARG_RA", "TARG_DEC", "PROGRAM", "OBSERVTN", "NGROUPS", "READPATT"]:
                    if kk in h0:
                        hdr_keep["PRIMARY." + kk] = h0[kk]
            assert np.max(np.abs(lam - lam_ref)) < 1e-4
            max_drift = max(globals().get("_drift", 0.0), float(np.max(np.abs(lam - lam_ref))))
            globals()["_drift"] = max_drift
            for lo, hi in CHANNELS:
                assert np.array_equal((lam >= lo) & (lam < hi), (lam_ref >= lo) & (lam_ref < hi))
            flux = np.array(ex["FLUX"], dtype=float)
            sky = np.array(ex["BACKGROUND"], dtype=float)
            dq = np.array(ex["DQ"])
            okp = ((dq & 1) == 0) & np.isfinite(flux)
            good = okp.mean(axis=0) > 0.97
            flux = np.where(okp, flux, np.nan)
            nint = flux.shape[0]
            Fk = np.zeros((nint, len(CHANNELS)))
            Sk = np.zeros((nint, len(CHANNELS)))
            for j, (lo, hi) in enumerate(CHANNELS):
                use = (lam >= lo) & (lam < hi) & good
                assert use.sum() > 0
                Fk[:, j] = collapse(flux, use)
                Sk[:, j] = collapse(sky, use)
            intnum = np.array(ex["INT_NUM"], dtype=int)
            tt = dict(zip(np.array(it["integration_number"], dtype=int), zip(it["int_mid_BJD_TDB"], it["int_mid_MJD_UTC"])))
            F.append(Fk)
            S.append(Sk)
            T.append(np.array([tt[i][0] for i in intnum]) + 2400000.5)
            U.append(np.array([tt[i][1] for i in intnum]))
            SEG.append(np.full(nint, k, dtype=np.int16))
            INTN.append(intnum.astype(np.int32))
            prov.append({"segment_index": k, "file": os.path.basename(fp).replace("jw_jw", "jw"),
                         "sha256": sha256(fp), "n_integrations": int(nint),
                         "n_good_rows": int(good.sum())})
            print(k, os.path.basename(fp), nint, flush=True)
    F = np.vstack(F)
    S = np.vstack(S)
    np.save(os.path.join(dst, "x1dints_channel_flux.npy"), F)
    np.save(os.path.join(dst, "x1dints_channel_background.npy"), S)
    np.save(os.path.join(dst, "x1dints_bjd_tdb.npy"), np.concatenate(T))
    np.save(os.path.join(dst, "x1dints_mjd_utc.npy"), np.concatenate(U))
    np.save(os.path.join(dst, "x1dints_segment_index.npy"), np.concatenate(SEG))
    np.save(os.path.join(dst, "x1dints_integration_number.npy"), np.concatenate(INTN))
    np.save(os.path.join(dst, "x1d_wavelength_rows.npy"), lam_ref)
    meta = {
        "description": "Channel-collapsed per-integration flux table derived from the 40 public per-segment X1DINTS products of JWST GO 8739 obs 001",
        "channels_um": [[float(a), float(b)] for a, b in CHANNELS],
        "channel_note": "Channels 0..28 are the spectral channels; channel 29 is the 11.75-12.00 um band used to complete the 8-12 um eclipse band",
        "extract1d_extrystr_extrystp_one_based": [ystr, ystp],
        "zero_based_detector_rows_of_wavelength_array": [ystr - 1, ystp - 1],
        "max_wavelength_drift_between_segments_um": float(globals().get("_drift", 0.0)),
        "channel_membership_identical_across_segments": True,
        "collapse": "rows with DQ bit0 clear and finite in >97% of integrations; 8 x MAD outlier mask on segment-normalized rows; row-median-weighted mean times summed row medians",
        "segment0_header_keywords": {k: (v if isinstance(v, (int, float, str)) else str(v)) for k, v in hdr_keep.items()},
        "sources": prov,
    }
    with open(os.path.join(dst, "x1dints_provenance.json"), "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(meta, indent=2, ensure_ascii=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
