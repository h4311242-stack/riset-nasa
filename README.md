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

An autonomous Python transit-detection and false-positive vetting pipeline designed to sweep raw **NASA TESS** (*Transiting Exoplanet Survey Satellite*) light curves directly from the **MAST** archive, perform multi-sector **Box Least Squares (BLS)** periodicity searches, and automatically filter out stellar rotation waves and deep eclipsing binaries.

Developed and maintained by **Hendika Arif M.** ([ORCID: `0009-0006-9543-6975`](https://orcid.org/0009-0006-9543-6975) | `@masend1` / ExoFOP-TESS: `arifm`), Independent Exoplanet Researcher & Citizen Scientist.

---

## Core Scientific Capabilities (V10.0)

* **Global NASA Archive Exclusion Shield:** Automatically cross-matches and excludes **4,578+ Confirmed Exoplanets** (`pscomppars`) and **7,841+ Official NASA TOIs** (`toi`) prior to downloading light curves.
* **Multi-Sector Stitching & Detrending:** Combines multiple TESS observation sectors (`SPOC` & `QLP` cadences) via `lightkurve` and removes stellar variability using Savitzky-Golay flattening.
* **Habitable Zone & Extended Period Search (`0.6 ? 45 Days`):** Computes stellar insolation, equilibrium temperature (`180 K ? 325 K`), and planetary radius (`<= 2.8 R_Earth`) directly from native TESS FITS stellar parameters (`TEFF`, `RADIUS`, `TESSMAG`).
* **3-Layer False-Positive Vetting:**
  1. *Odd vs. Even Transit Depth Consistency* (rejects blended/hierarchical eclipsing binaries).
  2. *Secondary Eclipse Detection at Phase 0.5* (eliminates self-luminous stellar companions).
  3. *Raw Optical Sky Aperture Inspection* (overlays `21"` TESS pixel scale onto archival `DSS2 Red` SkyView imagery).

---

## Pipeline Workflow

```text
[MAST Sector Manifest] ---> [NASA Confirmed & TOI Blacklist] ---> [Multi-Sector Stitch & Flatten]
                                                                             |
[6-Panel Report & CSV] <--- [Odd/Even & Phase 0.5 Vetting]   <--- [BLS Periodogram (0.6-45d)]
```

---

## Logged Uncataloged Candidates

| Target ID | TESS Sector | Orbital Period | Transit Depth | Diagnostic Plot | Status |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **TIC 286204798** | Sector 83 | `4.54418 d` | `~0.19%` | `V9_CANDIDATE_TIC_286204798_S83.png` | Submitted to ExoFOP-TESS (`ESD-4257`) |
| **TIC 142607687** | Sector 87 | `2.65184 d` | `~0.12%` | `V9_CANDIDATE_TIC_142607687_S87.png` | Logged & Publicly Archived |
| **TIC 78712480** | Sector 90 | `2.23892 d` | `~0.35%` | `V9_CANDIDATE_TIC_78712480_S90.png` | Logged & Publicly Archived |

---

## Quick Start & Installation

```bash
pip install lightkurve astropy astroquery matplotlib numpy scipy
python bls_exoplanet_hunter.py
```

---

## Citation

If you use or reference this pipeline, please cite the archived Zenodo release:

> Hendika Arif M. (2026). *Automated NASA TESS Exoplanet & Eclipsing Binary Hunting Pipeline (V10.0)*. Zenodo. https://doi.org
