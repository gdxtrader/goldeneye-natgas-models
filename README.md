# GoldenEye #NATGAS model desk (free, no AI)

Computes gas-weighted degree days (GWDD) for the U.S. lower 48 from four weather models after every run and
publishes `feed/natgas-models.json`, which the GoldenEye commodity dashboard (Cloudflare Worker,
`/api/natgas-models`) shows on the Natural Gas page.

| Model | Source (free) | Runs used | Horizon |
|---|---|---|---|
| GFS | NOAA, AWS Open Data `noaa-gfs-bdp-pds`, 0.25° | 00/06/12/18Z | 15 days |
| GEFS (ensemble mean) | NOAA, AWS Open Data `noaa-gefs-pds`, 0.5° | 00/06/12/18Z | 15 days |
| IFS | ECMWF open data (CC BY 4.0), 0.25° | 00/12Z (06/18Z only reach 6 days) | 14 days |
| AIFS | ECMWF open data (CC BY 4.0), 0.25° | 00/06/12/18Z | 14 days |

Only the 2 m temperature message is downloaded from each file (HTTP byte range from the file's index), ~1 minute per model.

## Method
- **Points/weights** (`data/points.json`, built by `build_static.py`): 65 airport points covering all lower-48 states + DC.
  HDD weight = state share of 2021–2025 average EIA residential + commercial gas deliveries; CDD weight = state share of
  gas delivered to electric power (power burn). Big states are split across 2–3 cities.
- **Daily temperature**: mean of 06Z/12Z/18Z/00Z 2 m temperature (≈ the U.S. calendar day), land-only bilinear
  interpolation (ocean cells excluded so coastal cities are not warmed by the sea).
- **GWDD** = gas-weighted HDD + power-weighted CDD, base 65 °F.
- **Normal**: NOAA NCEI 1991–2020 daily HDD/CDD normals at the same stations, same weights (`data/normals.json`).
- **Change**: latest run minus the model's previous published run over the same 10 calendar days (also vs the same cycle 24 h earlier).
  Positive = colder = bullish for NatGas.
- Levels are not identical to GasAlpha's (different weighting, normal period and day definition). Direction of
  run-to-run change is the signal; treat sub-2 GWDD moves as noise.

## Schedule
`.github/workflows/update.yml` runs every 4 hours (`40 */4 * * *` UTC). New runs are typically ready 4–8 h after the
cycle time (GFS ~4 h, GEFS ~5.5 h, AIFS ~6 h, IFS ~7–8 h). No secrets; the dashboard reads
`https://raw.githubusercontent.com/<owner>/<repo>/main/feed/natgas-models.json` (set as `NATGAS_FEED_URL` in the Worker's `wrangler.jsonc` vars).

## Run locally
```
pip install -r requirements.txt
python compute.py        # writes feed/natgas-models.json and history/<model>/<run>.json
```
