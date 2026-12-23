# 🔭 TESS-BLS-Exoplanet-Hunter

An automated, 24/7 computational astrophysics pipeline written in Python to detect, vet, and visualize uncataloged exoplanet transit candidates and eclipsing binary systems using real photometric time-series data from **NASA's Transiting Exoplanet Survey Satellite (TESS)**.

### 📸 Sample Automated Vetting & Discovery Outputs
![Uncataloged Eclipsing Binary TIC 55535451](DISCOVERY_TIC_55535451_S80.png)
![4-Panel Vetting Report TIC 22578130](UNCLAIMED_4PANEL_TIC_22578130_S66.png)


---

## 🚀 Key Features

* **Direct NASA MAST Archive Integration:** Automatically queries and downloads calibrated light curves (`SPOC`, `QLP`, `TESS-SPOC`) from the Mikulski Archive for Space Telescopes (MAST) via `lightkurve`.
* **Adaptive Cadence & Outlier Filtering:** Applies sigma-clipping (`5σ`) and Savitzky-Golay flattening to remove cosmic-ray spikes and stellar variability while dynamically adapting phase-bin sizes to 2-minute or 30-minute observation cadences.
* **Box Least Squares (BLS) Transit Search:** Scans thousands of trial orbital periods (`0.8 – 12.0 days`) to detect periodic box-shaped brightness dips.
* **Automated Unclaimed Verification:** Cross-references every detected transit against the **NASA Exoplanet Archive** (`TOI` and `Confirmed Planets` tables) to filter out previously claimed targets.
* **4-Panel Automated Vetting & Satellite Imaging Report:**
  1. **Folded Transit Light Curve:** Phase-folded photometric curve highlighting transit depth and duration.
  2. **Odd vs. Even Transit Vetting Test:** Compares odd and even transit depths to rule out blended eclipsing binaries at half-periods.
  3. **Direct TESS Pixel Cutout:** Raw satellite camera snapshot (`TargetPixelFile` / `TESSCut`) to inspect nearby star contamination.
  4. **Optical Deep-Sky Survey (`DSS2 Red`):** High-resolution astronomical sky cutout retrieved from NASA GSFC SkyView.
* **Real-Time CSV Logging & Audio Alert:** Logs all unclaimed detections (`Period`, `Depth`, `Epoch BTJD`, `BLS SNR`, and direct `ExoFOP-TESS` verification links) into `unclaimed_candidates_log.csv` with an audible notification chime.

---

## 🛠️ Tech Stack

* **Language:** Python 3.12
* **Astrophysics & Data Science Libraries:** `lightkurve`, `astropy`, `astroquery`, `numpy`, `matplotlib`
* **Data Sources:** NASA TESS / MAST, NASA Exoplanet Archive, NASA GSFC SkyView (`DSS2 Red`), Caltech ExoFOP-TESS

---

## 📂 Project Structure

```text
riset-nasa/
├── bls_exoplanet_hunter.py        # Main 24/7 automated BLS hunter, vetting, & satellite imaging pipeline (V5)
├── pemburu_planet.py              # Targeted multi-star BLS transit scanner
├── cek_bintang.py                 # Single-target light curve & phase-folding analyzer (Pi Mensae c benchmark)
├── unclaimed_candidates_log.csv   # Automated CSV log of uncataloged transit detections
├── arsip_percobaan/               # Benchmark plots, vetting case studies, and initial discovery logs
│   ├── DISCOVERY_TIC_55535451_S80.png   # Uncataloged EA/EB eclipsing binary candidate (P = 6.3458 d)
│   ├── VETTING_TIC_90899561.png         # Odd/Even false-positive vetting case study
│   └── candidates_log.csv
└── README.md
```

---

## 🔬 Initial Pipeline Discoveries & Case Studies

1. **Benchmark Calibration — Pi Mensae c (`TIC 261136679`):** Successfully recovered the known Super-Earth transit signal (`P = 6.2679 d`) from raw TESS Sector 1 data.
2. **Hot Jupiter Recovery — WASP-126 b (`TIC 25155310`):** Independently detected a `3.2882-day` flat-bottomed transit matching the official NASA TOI-114.01 parameters (`3.289 d`).
3. **Uncataloged Eclipsing Binary Discovery — `TIC 55535451` (Sector 80):**
   * **Coordinates (J2000):** `RA 18h 53m 56.88s`, `Dec -00° 40' 01.23"`
   * **Period:** `6.3458 days` | **Eclipse Depth:** `10.64%`
   * **Catalog Status:** Verified `0 records` on both Caltech/NASA **ExoFOP-TESS** and **AAVSO VSX** at the time of discovery (December 23, 2026).
4. **False-Positive Vetting Case Study — `TIC 90899561` (Sector 92):** Detected an initial `0.27%` dip (`P = 6.3645 d`), which was subsequently identified via the **Odd/Even Transit Test** as a period-doubled (`12.7714 d`) eclipsing binary.

---

## ⚙️ Quick Start

1. **Install dependencies:**
   ```bash
   pip install lightkurve astropy astroquery numpy matplotlib
   ```

2. **Run the 24/7 automated scanner:**
   ```bash
   python bls_exoplanet_hunter.py
   ```

3. **Verify candidates:**
   Check generated `UNCLAIMED_4PANEL_TIC_*.png` reports and inspect the corresponding target page on [ExoFOP-TESS](https://caltech.edu).

---

## 👤 Author & Researcher

* **Hendika Arif M.**
* Citizen Scientist & Computational Astrophysics Enthusiast ([Zooniverse](https://zooniverse.org))
* *Date Initiated:* December 2026
