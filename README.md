# EB0-TURN-03 (2-Opp 67.1 AU Space+Ground Lock) + 20 Euclid DR1 β=0° 4-Band Space-IR TNOs (v1.0.0)

**Zenodo Permanent Archive (DOI):** `https://doi.org/10.5281/zenodo.25108527` (Concept DOI: `10.5281/zenodo.25108526`)  
**Repository:** `https://github.com/Belzedar94/euclid-dr1-eb0-turn03-2opp-and-20-tnos`

Offline-reproducible priority-lock release covering **21 newly verified outer Solar System worlds** (`104` astrometric epochs across ESA Euclid MPC Station `273` and CTIO 4m DECam MPC Station `W84`) from the completed `144/144`-visit (`561` prograde vs `0` reversed = `100.0%` purity) Euclid DR1 ecliptic survey.

## Highlights

- **`EB0-TURN-03` (`EB0T03`) — 6-Epoch, 2-Opposition (`283`-day) Space+Ground Orbit Lock:** Links 4 ESA Euclid L2 VIS epochs (`2023-12-24`, `19.5 mas` RMS, `Y+J+H = +18.6σ`, water-ice `J-H = -0.65`) to two CTIO DECam `2024B-416996` recoveries (`2024-10-01 N23 +7.09σ` & blind `2024-09-25 N29 +6.53σ`, `DECam RMS = 0.083"`, LONO holdouts `z = 1.05σ / 1.10σ`), locking **`r_now = 67.10 AU`**, **`a > 50.5 AU` (`> 3σ`, `p50 = 63.4 AU`)**, **`q = 29.5 AU`**, **`i = 17.81° ± 0.17°`** (honest Scattered-Disk/Extreme-`a` TNO near aphelion; `P(Sednoid) = 0.000`).
- **20 TRUE-ICRF 4-Band Space-IR Verified Extension Worlds (`18 EB0X` + `EB0-B01` + `EB0-B02`):** Led by **`EB0X-06`** (`r_min3σ = 54.1 AU`, `best_D = 220 AU`, `Y+J+H = +13.7σ, J-H = -0.84`), **`EB0X-18`** (`43.9 AU`), **`EB0-B01`** (`I_E = 24.31, 5.1 mas, +63.0σ`), **`EB0-B02`** (`I_E = 24.99, 34.5 AU, 6.4 mas, +17.2σ`), and sub-5-mas N-body collapses (`EB0X-14: 2.6 mas`, `EB0X-01: 2.9 mas`, `EB0X-11: 4.6 mas`).
- **100% Zero-Match Gate V0 Novelty (`21/21`)** across `Distant.txt` (TRUE-ICRF L2), live `MPChecker`, live IMCCE `SkyBoT`, `OrbitSift`, `SIMBAD`, and `Skydex` (`0` duplicates vs PR `#449`).

## Quickstart Offline Verification (< 15 seconds, Zero Network Required)

```bash
python3 scripts/reproduce_all_numbers.py
```
