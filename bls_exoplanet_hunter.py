import os, csv, socket, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor, TimeoutError
import numpy as np
import lightkurve as lk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import Catalogs
from astroquery.skyview import SkyView
from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive

warnings.filterwarnings("ignore")
lk.log.setLevel("ERROR")
socket.setdefaulttimeout(25)

def safe_print(msg):
    try:
        sys.__stdout__.write(str(msg) + "\n")
        sys.__stdout__.flush()
    except Exception:
        pass

def fetch_with_timeout(fn, timeout_sec=35):
    ex = ThreadPoolExecutor(max_workers=1)
    fut = ex.submit(fn)
    try:
        res = fut.result(timeout=timeout_sec)
        ex.shutdown(wait=False)
        return res
    except TimeoutError:
        ex.shutdown(wait=False)
        raise TimeoutError(f"Timeout (>{timeout_sec}s)")
    except Exception as e:
        ex.shutdown(wait=False)
        raise e

safe_print("=== BLS EXOPLANET HUNTER V10.0 (HABITABLE ZONE + 3-LAYER ZERO-CLAIM FILTER) ===")
safe_print("Loading global NASA Exoplanet Archive (Confirmed Planets + Official TOIs)...")

CONFIRMED_TICS = set()
OFFICIAL_TOIS = set()

try:
    tbl_conf = NasaExoplanetArchive.query_criteria(table="pscomppars", select="tic_id")
    for row in tbl_conf:
        val = str(row["tic_id"]).replace("TIC", "").strip()
        if val.isdigit():
            CONFIRMED_TICS.add(int(val))
    safe_print(f" -> Loaded {len(CONFIRMED_TICS)} Confirmed Planet TIC IDs.")
except Exception as e:
    safe_print(f" -> Warning loading pscomppars: {e}")

try:
    tbl_toi = NasaExoplanetArchive.query_criteria(table="tois", select="tid")
    for row in tbl_toi:
        val = str(row["tid"]).strip()
        if val.isdigit():
            OFFICIAL_TOIS.add(int(val))
    safe_print(f" -> Loaded {len(OFFICIAL_TOIS)} Official NASA TOI TIC IDs.")
except Exception as e:
    safe_print(f" -> Warning loading TOIs: {e}")

LOG_FILE = "v10_habitable_candidates_log.csv"
if not os.path.exists(LOG_FILE):
    with open(LOG_FILE, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "TIC_ID", "Classification", "Sectors", "Period_Days", "Epoch_BTJD",
            "Duration_Hrs", "Depth_Pct", "Est_Radius_REarth", "Est_Temp_K",
            "Insolation_Earth", "Host_Teff_K", "Host_Rad_RSun", "Tmag", "BLS_Power"
        ])

def compute_habitable_metrics(period_days, depth_frac, teff, r_star):
    if not teff or np.isnan(teff) or teff <= 0:
        teff = 4200.0
    if not r_star or np.isnan(r_star) or r_star <= 0:
        r_star = 0.65
    # Estimate stellar mass from main-sequence scaling M ~ R^1.15
    m_star = r_star ** 1.15
    # Semi-major axis in AU via Kepler's Third Law: a = (M * P_yr^2)^(1/3)
    p_yr = period_days / 365.25
    a_au = (m_star * (p_yr ** 2)) ** (1.0 / 3.0)
    # Stellar luminosity in L_Sun: L = (R/R_Sun)^2 * (Teff/5778)^4
    lum_sun = (r_star ** 2) * ((teff / 5778.0) ** 4)
    # Insolation flux relative to Earth
    insolation = lum_sun / (a_au ** 2) if a_au > 0 else 999.0
    # Equilibrium temperature (Bond albedo A=0.3): Teq = 278.5 * (S)^0.25
    t_eq = 278.5 * (insolation ** 0.25)
    # Planet radius in Earth radii (1 R_Sun = 109.076 R_Earth)
    rp_rearth = r_star * np.sqrt(max(depth_frac, 0)) * 109.076
    return rp_rearth, t_eq, insolation

def generate_6panel_report(tic_id, lc_raw, lc_flat, bls, best_per, best_t0, best_dur, best_depth,
                           rp_rearth, t_eq, insolation, teff, r_star, tmag, ra, dec, sectors_str, label):
    fig = plt.figure(figsize=(18, 10), dpi=150)
    fig.patch.set_facecolor("#0b0f19")

    # 1. Raw vs Flattened Stitched Light Curve
    ax1 = fig.add_subplot(2, 3, 1)
    ax1.set_facecolor("#111827")
    ax1.scatter(lc_flat.time.value, lc_flat.flux.value, s=1.5, color="#38bdf8", alpha=0.55)
    # Mark transit epochs
    t_min, t_max = np.nanmin(lc_flat.time.value), np.nanmax(lc_flat.time.value)
    n_start = int(np.floor((t_min - best_t0) / best_per))
    n_end = int(np.ceil((t_max - best_t0) / best_per))
    for n in range(n_start, n_end + 1):
        tt = best_t0 + n * best_per
        if t_min <= tt <= t_max:
            ax1.axvline(tt, color="#f59e0b", linestyle="--", alpha=0.45, linewidth=0.9)
    ax1.set_title(f"1. Stitched TESS Light Curve ({sectors_str})", color="#f8fafc", fontsize=10, fontweight="bold")
    ax1.set_xlabel("Time (BTJD)", color="#94a3b8", fontsize=8)
    ax1.set_ylabel("Normalized Flux", color="#94a3b8", fontsize=8)
    ax1.tick_params(colors="#94a3b8", labelsize=8)

    # 2. BLS Periodogram
    ax2 = fig.add_subplot(2, 3, 2)
    ax2.set_facecolor("#111827")
    ax2.plot(bls.period.value, bls.power.value, color="#a78bfa", linewidth=0.9)
    ax2.axvline(best_per, color="#fbbf24", linestyle="--", linewidth=1.2, label=f"P = {best_per:.5f} d")
    ax2.set_title("2. BLS Periodogram (0.5 - 45 Days)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax2.set_xlabel("Trial Period (Days)", color="#94a3b8", fontsize=8)
    ax2.set_ylabel("BLS Power", color="#94a3b8", fontsize=8)
    ax2.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#fde68a", fontsize=8)
    ax2.tick_params(colors="#94a3b8", labelsize=8)

    # 3. Raw Optical Sky Image (DSS2 Red + TESS 21" Pixel Aperture)
    ax3 = fig.add_subplot(2, 3, 3)
    ax3.set_facecolor("#020617")
    try:
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
        imgs = SkyView.get_images(position=coord, survey=["DSS2 Red"], radius=1.5 * u.arcmin, pixels=150)
        if imgs:
            img_data = imgs[0][0].data
            vmin, vmax = np.percentile(img_data, [5, 99.5])
            ax3.imshow(img_data, origin="lower", cmap="magma", vmin=vmin, vmax=vmax, extent=[-45, 45, -45, 45])
            circ = plt.Circle((0, 0), 21.0, color="#38bdf8", fill=False, linestyle="--", linewidth=1.4, label="TESS Pixel (21\")")
            ax3.add_patch(circ)
            ax3.scatter([0], [0], color="#fde047", marker="+", s=80, linewidths=1.5)
            ax3.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#38bdf8", fontsize=7)
    except Exception:
        ax3.text(0.5, 0.5, "DSS2 Raw Sky Image\nUnavailable", color="#94a3b8", ha="center", va="center", transform=ax3.transAxes)
    ax3.set_title(f"3. Raw DSS2 Optical Sky & TESS Aperture", color="#f8fafc", fontsize=10, fontweight="bold")
    ax3.set_xlabel("Offset RA (arcsec)", color="#94a3b8", fontsize=8)
    ax3.set_ylabel("Offset Dec (arcsec)", color="#94a3b8", fontsize=8)
    ax3.tick_params(colors="#94a3b8", labelsize=8)

    # 4. Phase-Folded Transit
    ax4 = fig.add_subplot(2, 3, 4)
    ax4.set_facecolor("#111827")
    folded = lc_flat.fold(period=best_per, epoch_time=best_t0)
    phase_hrs = folded.time.value * 24.0
    mask_zoom = np.abs(phase_hrs) <= max(best_dur * 3.5, 6.0)
    ax4.scatter(phase_hrs[mask_zoom], folded.flux.value[mask_zoom], s=4, color="#64748b", alpha=0.45, label="Raw Cadence")
    try:
        binned = folded.bin(time_bin_size=(best_dur / 8.0) * u.hour)
        b_hrs = binned.time.value * 24.0
        b_mask = np.abs(b_hrs) <= max(best_dur * 3.5, 6.0)
        ax4.scatter(b_hrs[b_mask], binned.flux.value[b_mask], s=28, color="#38bdf8", edgecolor="#ffffff", linewidth=0.5, zorder=5, label="Binned Trend")
    except Exception:
        pass
    ax4.axhline(1.0, color="#475569", linestyle=":", linewidth=1)
    ax4.axhline(1.0 - best_depth, color="#fbbf24", linestyle="--", linewidth=1, label=f"Depth: {best_depth*100:.3f}%")
    ax4.set_title(f"4. Phase-Folded Transit (Rp ~ {rp_rearth:.2f} R_Earth)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax4.set_xlabel("Hours from Mid-Transit", color="#94a3b8", fontsize=8)
    ax4.set_ylabel("Relative Flux", color="#94a3b8", fontsize=8)
    ax4.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#f8fafc", fontsize=7)
    ax4.tick_params(colors="#94a3b8", labelsize=8)

    # 5. Odd vs Even Transit Depth Vetting
    ax5 = fig.add_subplot(2, 3, 5)
    ax5.set_facecolor("#111827")
    cycle_num = np.round((lc_flat.time.value - best_t0) / best_per).astype(int)
    odd_mask = (cycle_num % 2 != 0)
    even_mask = (cycle_num % 2 == 0)
    if np.any(odd_mask):
        f_odd = lc_flat[odd_mask].fold(period=best_per, epoch_time=best_t0)
        ax5.scatter(f_odd.time.value * 24.0, f_odd.flux.value, s=5, color="#f43f5e", alpha=0.5, label="Odd Transits")
    if np.any(even_mask):
        f_even = lc_flat[even_mask].fold(period=best_per, epoch_time=best_t0)
        ax5.scatter(f_even.time.value * 24.0, f_even.flux.value, s=5, color="#10b981", alpha=0.5, label="Even Transits")
    ax5.set_xlim(-max(best_dur * 3.0, 5.0), max(best_dur * 3.0, 5.0))
    ax5.set_title("5. Odd vs Even Transit Vetting (EB Filter)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax5.set_xlabel("Hours from Mid-Transit", color="#94a3b8", fontsize=8)
    ax5.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#f8fafc", fontsize=8)
    ax5.tick_params(colors="#94a3b8", labelsize=8)

    # 6. Secondary Eclipse Check (Phase 0.5)
    ax6 = fig.add_subplot(2, 3, 6)
    ax6.set_facecolor("#111827")
    f_sec = lc_flat.fold(period=best_per, epoch_time=best_t0 + 0.5 * best_per)
    sec_hrs = f_sec.time.value * 24.0
    s_mask = np.abs(sec_hrs) <= max(best_dur * 3.0, 5.0)
    ax6.scatter(sec_hrs[s_mask], f_sec.flux.value[s_mask], s=5, color="#eab308", alpha=0.5)
    ax6.axhline(1.0, color="#38bdf8", linestyle="--", linewidth=1)
    ax6.set_title("6. Secondary Eclipse Check (Phase 0.5)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax6.set_xlabel("Hours from Phase 0.5", color="#94a3b8", fontsize=8)
    ax6.tick_params(colors="#94a3b8", labelsize=8)
    hz_tag = "HABITABLE ZONE (LIQUID WATER REGIME)" if (180 <= t_eq <= 325 and rp_rearth <= 2.8) else "UNCATALOGED TRANSIT CANDIDATE"
    fig.suptitle(
        f"TIC {tic_id} | {hz_tag} | P={best_per:.5f}d | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K | Tmag={tmag:.2f}",
        color="#fde047" if "HABITABLE" in hz_tag else "#38bdf8",
        fontsize=12, fontweight="bold", y=0.98
    )
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out_name = f"V10_{label}_TIC_{tic_id}.png"
    plt.savefig(out_name, facecolor=fig.get_facecolor())
    plt.close(fig)
    return out_name

sweep_count = 0
total_scanned = 0

while True:
    sweep_count += 1
    if sweep_count % 2 == 1:
        region = "HABITABLE_DWARF_DISK"
        l_gal = np.random.uniform(0, 360)
        b_gal = np.random.uniform(-12, 12)
        c = SkyCoord(l=l_gal * u.deg, b=b_gal * u.deg, frame="galactic").icrs
    else:
        region = "HABITABLE_OUTER_SKY"
        ra_rand = np.random.uniform(0, 360)
        dec_rand = np.degrees(np.arcsin(np.random.uniform(-0.95, 0.95)))
        c = SkyCoord(ra=ra_rand * u.deg, dec=dec_rand * u.deg, frame="icrs")

    safe_print(f"\n[{region}] Sweep #{sweep_count} -> Aiming at RA={c.ra.deg:.2f}, Dec={c.dec.deg:.2f}...")

    try:
        cat = fetch_with_timeout(lambda: Catalogs.query_region(c, radius=1.8 * u.deg, catalog="TIC"), timeout_sec=35)
        if cat is None or len(cat) == 0:
            continue

        mask = (
            (cat["Tmag"] >= 7.5) & (cat["Tmag"] <= 12.8) &
            (cat["Teff"] >= 2800) & (cat["Teff"] <= 5400) &
            (cat["logg"] >= 4.1)
        )
        targets = cat[mask]
        if len(targets) == 0:
            continue

        targets = targets[np.argsort(targets["Tmag"])][:120]
        safe_print(f" -> Locked onto {len(targets)} bright M/K dwarf stars (Teff 2800-5400K)!")

        for row in targets:
            tic_id = int(row["ID"])
            if tic_id in CONFIRMED_TICS or tic_id in OFFICIAL_TOIS:
                continue

            total_scanned += 1
            tmag = float(row["Tmag"])
            teff = float(row["Teff"]) if row["Teff"] else 4000.0
            r_star = float(row["rad"]) if row["rad"] else 0.60
            ra_star = float(row["ra"])
            dec_star = float(row["dec"])

            try:
                sr = fetch_with_timeout(
                    lambda: lk.search_lightcurve(f"TIC {tic_id}", author=("SPOC", "QLP")),
                    timeout_sec=25
                )
                if sr is None or len(sr) == 0:
                    continue

                sr_sub = sr[-2:] if len(sr) >= 2 else sr
                lcs = fetch_with_timeout(lambda: sr_sub.download_all(), timeout_sec=35)
                if lcs is None or len(lcs) == 0:
                    continue

                lc_raw = lcs.stitch().remove_nans().remove_outliers(sigma=5.0)
                if len(lc_raw) < 300:
                    continue

                sectors_used = sorted(list(set([int(x.sector) for x in lcs if hasattr(x, "sector")])))
                sectors_str = "S" + "+S".join(map(str, sectors_used)) if sectors_used else "Multi"

                lc_flat = lc_raw.flatten(window_length=151)
                periods = np.linspace(0.6, 45.0, 3500)
                bls = lc_flat.to_periodogram(method="bls", period=periods, duration=[0.04, 0.08, 0.14, 0.22])

                best_power = float(np.nanmax(bls.power.value))
                best_per = float(bls.period_at_max_power.value)
                best_t0 = float(bls.transit_time_at_max_power.value)
                best_dur = float(bls.duration_at_max_power.value) * 24.0
                best_depth = float(bls.depth_at_max_power)

                if best_power < 0.015 or best_depth < 0.0006 or best_depth > 0.04:
                    continue

                cycle_num = np.round((lc_flat.time.value - best_t0) / best_per).astype(int)
                folded = lc_flat.fold(period=best_per, epoch_time=best_t0)
                in_tr = np.abs(folded.time.value * 24.0) <= (best_dur * 0.45)

                odd_flux = folded.flux.value[in_tr & (cycle_num % 2 != 0)]
                even_flux = folded.flux.value[in_tr & (cycle_num % 2 == 0)]
                if len(odd_flux) < 3 or len(even_flux) < 3:
                    continue

                d_odd = 1.0 - np.nanmedian(odd_flux)
                d_even = 1.0 - np.nanmedian(even_flux)
                if d_odd <= 0 or d_even <= 0:
                    continue
                if (max(d_odd, d_even) / min(d_odd, d_even)) > 1.30:
                    continue

                f_sec = lc_flat.fold(period=best_per, epoch_time=best_t0 + 0.5 * best_per)
                in_sec = np.abs(f_sec.time.value * 24.0) <= (best_dur * 0.45)
                if np.any(in_sec):
                    if (1.0 - np.nanmedian(f_sec.flux.value[in_sec])) > (best_depth * 0.35):
                        continue

                rp_rearth, t_eq, insolation = compute_habitable_metrics(best_per, best_depth, teff, r_star)
                is_hz = (180.0 <= t_eq <= 325.0) and (rp_rearth <= 2.8)
                label = "HABITABLE_ZONE" if is_hz else "UNCLAIMED_TRANSIT"

                out_png = generate_6panel_report(
                    tic_id, lc_raw, lc_flat, bls, best_per, best_t0, best_dur, best_depth,
                    rp_rearth, t_eq, insolation, teff, r_star, tmag, ra_star, dec_star, sectors_str, label
                )

                with open(LOG_FILE, "a", newline="", encoding="utf-8") as f:
                    writer = csv.writer(f)
                    writer.writerow([
                        f"TIC {tic_id}", label, sectors_str, f"{best_per:.5f}", f"{best_t0:.5f}",
                        f"{best_dur:.2f}", f"{best_depth*100:.3f}%", f"{rp_rearth:.2f}", f"{t_eq:.0f}",
                        f"{insolation:.2f}", f"{teff:.0f}", f"{r_star:.2f}", f"{tmag:.2f}", f"{best_power:.4f}"
                    ])

                if is_hz:
                    safe_print(f" [*** HABITABLE ZONE JACKPOT ***] TIC {tic_id} ({sectors_str}) | P={best_per:.4f}d | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K -> Saved {out_png}")
                else:
                    safe_print(f" [NEW UNCLAIMED CANDIDATE] TIC {tic_id} ({sectors_str}) | P={best_per:.4f}d | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K -> Saved {out_png}")

            except TimeoutError:
                safe_print(f" [#{total_scanned}] TIC {tic_id} -> Fast timeout, moving on...")
            except Exception:
                pass

    except Exception as e:
        safe_print(f" -> Sweep network pause ({e}), retrying next sky patch in 5s...")
        time.sleep(5)
