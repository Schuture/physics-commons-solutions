# Rebuilding Data Bundles from Public Archives

The offline analysis script `analyze_damip_feedback.py` reads local files inside `data/`. Both binary bundles (`data/damip_bundle.npz` and `data/obs_sst_compact.npz`) are included directly in `data/` for immediate offline execution (~55 s on 1 CPU), and can be rebuilt from pinned public archives using the scripts in this folder:

## 1. CMIP6 DAMIP / DECK / RFMIP Bundle (`data/damip_bundle.npz`)

```bash
python3 scripts/build_damip_bundle.py --out data/damip_bundle.npz
```

- **Source:** Pangeo CMIP6 Google Cloud Storage archive (`gs://cmip6`), anonymous read access (`gcsfs`).
- **Pinned manifest:** `scripts/damip_manifest.json` pins every `(source_id, experiment_id, member_id, table_id, variable_id)` Zarr store URI (`zstore`) and exact CMIP6 release version (`vYYYYMMDD`) across all 10 models (`BCC-CSM2-MR`, `CESM2`, `CNRM-CM6-1`, `CanESM5`, `GFDL-ESM4`, `GISS-E2-1-G`, `HadGEM3-GC31-LL`, `IPSL-CM6A-LR`, `MIROC6`, `MRI-ESM2-0`).
- **Processing:** Annual equal-month global means (`tas`, `rsdt`, `rsut`, `rlut`) with exact spherical-band area weights; 2D surface temperature `ts` anomalies relative to `1850–1879`, ocean-masked with `sftlf < 1.0` where available, conservatively regridded to `2.5° × 2.5°`, and packed at `0.005 K` (`int16`, scale `200`).
- **Dependencies:** `numpy`, `xarray`, `zarr<3`, `gcsfs`, `cftime`.

## 2. Observed SST & HadCRUT5 Bundle (`data/obs_sst_compact.npz`)

```bash
python3 scripts/build_obs_sst_compact.py --out data/obs_sst_compact.npz
```

- **Pinned public archive sources (all clipped to complete calendar years $\le 2024$; SHA-256 of downloaded uncompressed NetCDF files):**
  - NOAA ERSSTv5 (`1854–2024`, 2° monthly): `ftp://ftp2.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc` (`sha256: 1ec6ff9f7ec0d3ca07c2993724de9d3d9a68791ae280637816ae1c8423ca5574`)
  - JMA COBE-SST v1 (`1891–2022`, 1° monthly): `ftp://ftp2.psl.noaa.gov/Datasets/COBE/sst.mon.mean.nc` (`sha256: 899bb289cb735077584f78ed642969530cd5a4d63e3fd6dad483f0e431e65417`)
  - JMA COBE-SST2 (`1850–2024`, 1° monthly): `ftp://ftp2.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc` (`sha256: a94653ce93649393b52660388fd43456ca0a7e685d047f7fbdcd7d355dea89bb`)
  - Kaplan Extended SST V2 (`1856–2022`, 5° monthly anomalies): `ftp://ftp2.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc` (`sha256: 6ac1782ffb21e3ceb9cdb33d704cd16f5a506a0fe0e58758166b46221674e02b`)
  - Met Office HadISST1 (`1870–2024`, 1° monthly): `https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz` (`sha256: e4f154aceebbdf5457a76ec0e500a801c1022908cc2521c51b85a2013ada1fdf`)
  - Met Office HadCRUT.5.2.0.0 analysis ensemble mean (`1850–2024`, 5° monthly): `https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.2.0.0/analysis/HadCRUT.5.2.0.0.analysis.anomalies.ensemble_mean.nc` (`sha256: 4abf66bddc99e30320afeed5a002d8a07468f0c4f38be100c691d1a2e62243e9`)
- **Processing:** Annual-mean anomalies relative to `1900–1929` (HadISST sea-ice cells `<-100 °C` masked as NaN; HadCRUT5 used as published anomalies); conservative area-weighted regridding to `2.5° × 2.5°` for ERSSTv5, COBE1, COBE2, HadISST (native `5.0°` kept for Kaplan and HadCRUT5), plus `1.25°` `1980–2014 minus 1950–1979` fields for COBE2 and HadISST resolution convergence checks.
- **Dependencies:** `numpy`, `xarray`, `netCDF4`.

## 3. Independent Offline Integrity Verification (`scripts/verify_submission.py`)

```bash
python3 scripts/verify_submission.py
```

Runs in ~1 s with zero network access and zero imports from `analyze_damip_feedback.py`, independently verifying SHA-256 checksums of all 9 files in `data/`, bundle array counts (`486` DAMIP + `31` observed-SST arrays), exact algebraic and forcing-free Green's-function closure bounds (`<= 1.79e-14` and `<= 1.11e-15`), independent re-derivations of the 7 Smith full-DAMIP `hist-nat` feedbacks, 7-model MMM bridge, and real-world 2L-EBM weights (`< 1e-10`), and document/figure integrity.

## 4. Bundled `data/` File Checksums (SHA-256)

| File | SHA-256 |
|---|---|
| `data/damip_bundle.npz` | `c46f78e94cb64d1deeeefffa7ea5f7931872d4266454011285e4c70c79be959e` |
| `data/obs_sst_compact.npz` | `9019de2dcf03a91b0c0b9364d1215778e3087e9952b512772a038b9c2cfb3d2c` |
| `data/gf_native.npz` | `1a184a3a07f3b7002dbec857f1f1927e9d1682db545c859eb5404f5bb9a479b0` |
| `data/AR6_ERF_1750-2019.csv` | `420e5b0bb96d6b19eed6bf1f1e890bf6f9e8548f29b6600c628c80a7e66ed63e` |
| `data/ERF_best_1750-2024.csv` | `8128bcd5ed5a59f9f57eca8e4fde6ed90f316e0d9962e5b978f28f01cbebdbd1` |
| `data/ERF_ssp245_pc05.csv` | `49ee66e205b6b3f4e4d85abcbc33f413fcfe1e28f5d8c373bdadc401912bc03b` |
| `data/ERF_ssp245_pc95.csv` | `b900f1d46d95bc10c3bb94912059c3554f7518d0cf01f0a511039592782c5f22` |
| `data/cmip6_twolayer.csv` | `16f11b8b90704485918a407c18d46394315bb0d10e643714ddcc7360b106915e` |
| `data/smith2020_rfmip.csv` | `619ae9624d65d37f9fdade2900df7720f8f93ee2203e004b5da196c46fede7fe` |
