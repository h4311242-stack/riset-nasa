<div align="center">

<img src="https://capsule-render.vercel.app/api?type=rect&color=0:020204,50:0c0a09,100:291505&height=190&section=header&text=N%20A%20S%20A%20%20%20T%20E%20S%20S%20%20%20H%20U%20N%20T%20E%20R&fontSize=36&fontColor=FDE68A&fontAlignY=44&animation=fadeIn&desc=AUTONOMOUS%20EXOPLANET%20DETECTION%20PIPELINE%20%E2%80%A2%20V9.2&descAlignY=66&descSize=13&stroke=78350F&strokeWidth=1" width="100%" />

<img src="https://readme-typing-svg.demolab.com?font=Montserrat&weight=300&size=19&duration=6500&pause=2500&color=E2E8F0&center=true&vCenter=true&width=820&letterSpacing=3px&lines=Sooner+or+later%2C+either+we+find+them+or+they+find+us.;Hunting+Uncataloged+Worlds+in+Raw+NASA+TESS+Data;Independent+Exoplanet+Research+by+Hendika+Arif+M." alt="Typing SVG" />

<br/>

<img src="https://img.shields.io/badge/NASA_TESS-EXOPLANET_HUNTER_V9.2-09090b?style=flat-square&logo=nasa&logoColor=fbbf24&labelColor=000000" />
<img src="https://img.shields.io/badge/UNCATALOGED_CANDIDATES-3_LOGGED-09090b?style=flat-square&labelColor=000000" />
<img src="https://img.shields.io/badge/PYTHON-3.10%2B-09090b?style=flat-square&logo=python&logoColor=fbbf24&labelColor=000000" />

</div>



# 🔭 Automated NASA TESS Exoplanet & Eclipsing Binary Hunting Pipeline (V9.2)

> *"Sooner or later, either we find them or they find us."*

An autonomous Python transit-detection and false-positive vetting pipeline designed to sweep raw **NASA TESS** (*Transiting Exoplanet Survey Satellite*) light curves directly from the **MAST** archive, perform **Box Least Squares (BLS)** periodicity searches, and automatically filter out stellar rotation waves and deep eclipsing binaries.

Developed and maintained by **Hendika Arif M.** (`@masend1` / ExoFOP-TESS: `arifm`), Independent Exoplanet Researcher & Citizen Scientist.

---

## 🌟 Featured Uncataloged Candidates (Logged on NASA/Caltech ExoFOP-TESS)

All three candidates below were detected from recent TESS sectors with **0 TOIs** and **0 CTOIs** at the time of discovery, vetted for flat out-of-transit baselines and odd/even transit depth consistency, and officially logged on **ExoFOP-TESS** and **Planet Hunters TESS**:

| TIC ID | Host Star Type | TESS Sector | Orbital Period (P) | Transit Depth | Est. Radius | ExoFOP-TESS Status | Community Discussion |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **[TIC 286204798](https://caltech.edu)** | Solar-Type (`Tmag 10.62`, `5879 K`) | Sector 83 | `3.4184 d` | `~1.93%` | `~1.73 R_Jup` | Logged (`data tag 488776`) | [Planet Hunters TESS (Planets!)]([https://zooniverse.org](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4211139)) |
| **[TIC 142607687](https://caltech.edu)** | F-Type (`Tmag 11.48`, `6264 K`) | Sector 87 | `2.0996 d` | `~2.10%` | `~2.30 R_Jup` | Logged (`data tag 488732`) | [Planet Hunters TESS #4210726]([https://zooniverse.org](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4210726)) |
| **[TIC 78712480](https://caltech.edu)** | F-Type (`1.42 R_Sun`) | Sector 90 | `3.9022 d` | `~1.45%` | `~1.85 R_Jup` | Logged (`data tag 488631`) | [Planet Hunters TESS #4210517]([https://zooniverse.org](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4210517)) |

### 📊 4-Panel Vetting Plots

#### 1. TIC 286204798 (Sector 83 — Bright Solar-Type Host, Milky Way Plane)
![TIC 286204798 Vetting Plot](V9_CANDIDATE_TIC_286204798_S83.png)

#### 2. TIC 142607687 (Sector 87 — Milky Way Plane)
![TIC 142607687 Vetting Plot](V9_CANDIDATE_TIC_142607687_S87.png)

#### 3. TIC 78712480 (Sector 90 — Outer Galactic Sky)
![TIC 78712480 Vetting Plot](V9_CANDIDATE_TIC_78712480_S90.png)

---

## ⚙️ Key Features of `bls_exoplanet_hunter.py` (V9.2)

- **Multi-Region Autonomous Sky Sweep:** Alternates across both the **Milky Way Plane** and **Outer Galactic Sky**, targeting bright dwarf stars (`Tmag` 7.0–12.5, `Teff` 3000–6800 K, `log(g)` >= 4.0).
- **45-Second Network Timeout & Auto-Retry Guard:** Prevents stalled MAST downloads from freezing overnight runs while automatically recovering from transient network interruptions.
- **5-Stage Automated Vetting Gate:**
  1. **Outlier & Trend Cleaning:** Removes cosmic-ray outliers and flattens stellar variability (`window_length=101`).
  2. **BLS Periodogram Search:** Evaluates 2,500 trial periods between `0.5` and `20.0` days.
  3. **Flat Baseline & Center-vs-Wings Contrast:** Rejects sinusoidal stellar rotation waves and flat artifact dips.
  4. **Strict Odd-vs-Even Transit Depth Ratio (<= 1.25):** Eliminates obvious eclipsing binaries with mismatched primary/secondary eclipse depths.
  5. **Live NASA Exoplanet Archive Cross-Match:** Queries the official `pscomppars` table via `astroquery` to discard already confirmed planets (`DISCOVERY`) and flag uncataloged signals (`UNCLAIMED`).
- **4-Panel Diagnostic Report & CSV Logging:** Automatically generates a 4-panel vetting figure and appends parameters to `unclaimed_candidates_log.csv`.

---

## 🚀 Quick Start (Run on Any PC)

### 1. Clone the Repository
```bash
git clone https://github.com
cd riset-nasa
```

### 2. Install Dependencies (Python 3.10+)
```bash
pip install lightkurve astropy astroquery numpy matplotlib requests
```

### 3. Start the Automated Hunter
```bash
python bls_exoplanet_hunter.py
```

---

## ☕ Support This Independent Research

Running continuous light-curve sweeps, data analysis, and independent citizen science from Indonesia takes time, electricity, and computing resources. If you find this pipeline or its candidate discoveries useful, you can support the project via:

- **SociaBuzz Tribe (International & Indonesia):** [Support on SociaBuzz Tribe](https://sociabuzz.com/yokenn19/tribe)
- Or click the **Sponsor** button at the top of this GitHub repository.

---

## 📜 Disclaimer

All flagged signals in `unclaimed_candidates_log.csv` and the plots above represent **unconfirmed transit candidates** intended for community vetting, centroid analysis, and ground-based follow-up observations.
