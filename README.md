<div align="center">

<img src="interstellar_header.svg?v=3&sanitize=true" width="100%" />

<br/>

<img src="https://img.shields.io/badge/NASA_TESS-EXOPLANET_HUNTER_V10.0-09090b?style=flat-square&logo=nasa&logoColor=fbbf24&labelColor=020205" />
<img src="https://img.shields.io/badge/UNCATALOGED_CANDIDATES-3_LOGGED-09090b?style=flat-square&labelColor=020205" />
<img src="https://img.shields.io/badge/PYTHON-3.10%2B-09090b?style=flat-square&logo=python&logoColor=fbbf24&labelColor=020205" />
<a href="https://doi.org/10.5281/zenodo.25630241"><img src="https://zenodo.org/badge/github/1507850333.svg" alt="DOI" /></a>
<a href="https://orcid.org/0009-0006-9543-6975"><img src="https://img.shields.io/badge/ORCID-0009--0006--9543--6975-09090b?style=flat-square&logo=orcid&logoColor=A6CE39" alt="ORCID" /></a>

</div>

# Automated NASA TESS Exoplanet & Eclipsing Binary Hunting Pipeline (V10.0)

> *"Sooner or later, either we find them or they find us."*

An autonomous, open-source Python transit-detection and false-positive vetting pipeline designed to sweep raw **NASA TESS** (*Transiting Exoplanet Survey Satellite*) light curves directly from the **MAST** archive, execute multi-sector **Box Least Squares (BLS)** periodicity searches, and automatically filter out stellar rotation waves and deep eclipsing binaries.

Developed and maintained by **Hendika Arif M.** ([ORCID: `0009-0006-9543-6975`](https://orcid.org/0009-0006-9543-6975) | `@masend1` / ExoFOP-TESS: `arifm`), Independent Exoplanet Researcher & Citizen Scientist.

---

## Featured Candidate Diagnostic Plot (`TIC 286204798`)

<div align="center">
  <img src="V9_CANDIDATE_TIC_286204798_S83.png" alt="TIC 286204798 4-Panel Transit Diagnostic" width="92%" />
  <br/>
  <sub><b>Figure 1:</b> Multi-panel phase-folded transit detection, BLS periodogram peak (<code>P = 4.54418 d</code>), and odd/even eclipse vetting for uncataloged candidate <b>TIC 286204798</b> (Sector 83).</sub>
</div>

---

## Core Scientific Capabilities (V10.0)

* **Global NASA Archive Exclusion Shield:** Automatically cross-matches and excludes **4,578+ Confirmed Exoplanets** (`pscomppars`) and **7,841+ Official NASA TOIs** (`toi`) before downloading light curves to guarantee zero duplicate claims.
* **Multi-Sector Stitching & Detrending:** Combines multiple TESS observation sectors (`SPOC` & `QLP` cadences) via `lightkurve` and flattens intrinsic stellar variability using Savitzky-Golay filtering.
* **Habitable Zone & Extended Period Search (`0.6 ? 45 Days`):** Calculates planetary radius (`R_Earth`), stellar insolation, and equilibrium temperature (`180 K ? 325 K` liquid-water regime) directly from native TESS FITS stellar parameters (`TEFF`, `RADIUS`, `TESSMAG`).
* **3-Layer False-Positive Vetting:**
  1. *Odd vs. Even Transit Depth Consistency* (rejects blended or hierarchical eclipsing binaries).
  2. *Secondary Eclipse Detection at Phase 0.5* (eliminates self-luminous stellar companions).
  3. *Raw Optical Sky Aperture Inspection* (overlays the `21"` TESS pixel aperture onto archival `DSS2 Red` SkyView imagery).

---

## Pipeline Architecture

```text
[MAST TESS Sector Manifest] ---> [NASA Confirmed & TOI Blacklist] ---> [Multi-Sector Stitch & Flatten]
                                                                                   |
[Diagnostic Report & CSV]   <--- [Odd/Even & Phase 0.5 Vetting]   <--- [BLS Periodogram (0.6-45d)]
```

---

## Logged Uncataloged Candidates

| Target ID | TESS Sector | Orbital Period | Transit Depth | Diagnostic Plot | Status |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **TIC 286204798** | Sector 83 | `4.54418 d` | `~0.19%` | [`V9_CANDIDATE_TIC_286204798_S83.png`](V9_CANDIDATE_TIC_286204798_S83.png) | Submitted to ExoFOP-TESS (`ESD-4257`) |
| **TIC 142607687** | Sector 87 | `2.65184 d` | `~0.12%` | [`V9_CANDIDATE_TIC_142607687_S87.png`](V9_CANDIDATE_TIC_142607687_S87.png) | Logged & Publicly Archived |
| **TIC 78712480** | Sector 90 | `2.23892 d` | `~0.35%` | [`V9_CANDIDATE_TIC_78712480_S90.png`](V9_CANDIDATE_TIC_78712480_S90.png) | Logged & Publicly Archived |

---

## Execution & Reproducibility

```bash
pip install lightkurve astropy astroquery matplotlib numpy scipy
python bls_exoplanet_hunter.py
```

* **Telemetry & Output:** Validated candidates passing all false-positive checks are appended automatically to `v10_habitable_candidates_log.csv`, accompanied by multi-panel diagnostic figures (`V10_*.png`).

---

## Contributing, Follow-Up & Support

* **Astronomical Follow-Up:** Independent researchers, observatory operators, and citizen scientists are warmly invited to perform ground-based photometric or radial-velocity follow-up on any logged `TIC` targets.
* **Open-Source Contributions:** Feel free to open an **Issue** or submit a **Pull Request** on GitHub if you would like to contribute improved detrending algorithms, TTV (*Transit Timing Variation*) modules, or centroid shift checks.
* **Support This Research:** If you find this open-source pipeline useful for astronomy education or citizen science, consider giving this repository a **Star** on GitHub!

---

## Support & Sponsorship

Independent astronomical research and open-source pipeline development require continuous computing time, storage, and hardware upgrades. If you find this project valuable or wish to support my independent research journey:

* **Direct Research & Setup Support:** Help support my computing setup and ongoing TESS data analysis via [Ko-fi (`ko-fi.com/masend1`)](https://ko-fi.com/masend1). OR (https://sociabuzz.com/yokenn19/tribe)
* **Star & Share:** Give this repository a **Star** on [GitHub](https://github.com/masend1/riset-nasa) to help other researchers discover the pipeline.
* **Verify & Cite Researcher Profile:** Connect or view verified publications on [ORCID (`0009-0006-9543-6975`)](https://orcid.org/0009-0006-9543-6975).

<div align="left">
  <a href="https://ko-fi.com/masend1"><img src="https://img.shields.io/badge/KO--FI-SUPPORT_MY_RESEARCH-09090b?style=flat-square&logo=ko-fi&logoColor=ff5e5b&labelColor=020205" alt="Support on Ko-fi" /></a>
  <a href="https://github.com/masend1/riset-nasa"><img src="https://img.shields.io/badge/GITHUB-STAR_REPOSITORY-09090b?style=flat-square&logo=github&logoColor=fbbf24&labelColor=020205" alt="Star on GitHub" /></a>
  <a href="https://orcid.org/0009-0006-9543-6975"><img src="https://img.shields.io/badge/ORCID-0009--0006--9543--6975-09090b?style=flat-square&logo=orcid&logoColor=A6CE39&labelColor=020205" alt="ORCID" /></a>
</div>

---

## Citation

If you use, fork, or reference this pipeline in your research or projects, please cite the archived CERN/Zenodo release:

> Hendika Arif M. (2026). *Automated NASA TESS Exoplanet & Eclipsing Binary Hunting Pipeline (V10.0)*. Zenodo. https://doi.org/10.5281/zenodo.25630241

---

## Acknowledgments & Data Sources

This research makes public use of data collected by the **NASA TESS Mission** obtained from the **Mikulski Archive for Space Telescopes (MAST)** at the Space Telescope Science Institute (STScI), the **NASA Exoplanet Archive** (Caltech/IPAC), and the **Digitized Sky Survey (DSS2)** via NASA SkyView.
