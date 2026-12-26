import os, csv, socket, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import lightkurve as lk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.skyview import SkyView
from astroquery.mast import Observations
from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive

warnings.filterwarnings("ignore")
lk.log.setLevel("ERROR")
socket.setdefaulttimeout(20)

def safe_print(msg):
    try:
        sys.__stdout__.write(str(msg) + "\n")
        sys.__stdout__.flush()
    except Exception:
        pass

def fetch_with_timeout(fn, timeout_sec=20):
    ex = ThreadPoolExecutor(max_workers=1)
    fut = ex.submit(fn)
    try:
        res = fut.result(timeout=timeout_sec)
        ex.shutdown(wait=False)
        return res
    except Exception as e:
        ex.shutdown(wait=False)
        raise e

safe_print("=== BLS EXOPLANET HUNTER V11.0 (DEEP BIOSPHERE & HABITABILITY EDITION) ===")
safe_print("Syncing global NASA Exoplanet Archive (Confirmed Planets + Official TOIs)...")

CONFIRMED_TICS = set()
OFFICIAL_TOIS = set()

try:
    tbl_conf = fetch_with_timeout(lambda: NasaExoplanetArchive.query_criteria(table="pscomppars", select="tic_id"), timeout_sec=20)
    for row in tbl_conf:
        val = str(row["tic_id"]).replace("TIC", "").strip()
        if val.isdigit():
            CONFIRMED_TICS.add(int(val))
    safe_print(f" -> Blocked {len(CONFIRMED_TICS)} Confirmed Planet TIC IDs.")
except Exception as e:
    safe_print(f" -> Warning pscomppars: {e}")

try:
    tbl_toi = fetch_with_timeout(lambda: NasaExoplanetArchive.query_criteria(table="toi", select="tid"), timeout_sec=20)
    for row in tbl_toi:
        val = str(row["tid"]).strip()
        if val.isdigit():
            OFFICIAL_TOIS.add(int(val))
    safe_print(f" -> Blocked {len(OFFICIAL_TOIS)} Official NASA TOI TIC IDs.")
except Exception as e:
    safe_print(f" -> Warning TOI: {e}")

LOG_FILE = "v11_biosphere_candidates_log.csv"
if not os.path.exists(LOG_FILE):
    with open(LOG_FILE, "w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerow([
            "TIC_ID", "Classification", "ESI_Score", "Biosphere_Potential", "Sectors",
            "Period_Days", "Epoch_BTJD", "Duration_Hrs", "Depth_Pct", "Est_Radius_REarth",
            "Est_Mass_MEarth", "Est_Temp_K", "Insolation_Earth", "Escape_Vel_kms",
            "Host_Teff_K", "Host_Rad_RSun", "Tmag", "RA_Deg", "Dec_Deg", "BLS_Power"
        ])

def compute_astrobiology_metrics(period_days, depth_frac, teff, r_star):
    if not teff or np.isnan(teff) or teff <= 0:
        teff = 4600.0
    if not r_star or np.isnan(r_star) or r_star <= 0:
        r_star = 0.72
    m_star = r_star ** 1.15
    p_yr = period_days / 365.25
    a_au = (m_star * (p_yr ** 2)) ** (1.0 / 3.0)
    lum_sun = (r_star ** 2) * ((teff / 5778.0) ** 4)
    insolation = lum_sun / (a_au ** 2) if a_au > 0 else 999.0
    t_eq = 278.5 * (insolation ** 0.25)
    rp_rearth = r_star * np.sqrt(max(depth_frac, 0)) * 109.076

    if rp_rearth <= 1.5:
        mp_mearth = rp_rearth ** 3.6
    elif rp_rearth <= 4.0:
        mp_mearth = 2.69 * (rp_rearth ** 0.93)
    else:
        mp_mearth = 1.1 * (rp_rearth ** 1.8)

    v_esc = 11.186 * np.sqrt(mp_mearth / max(rp_rearth, 0.1))
    t_surf = t_eq + 33.0
    esi_r = 1.0 - abs((rp_rearth - 1.0) / (rp_rearth + 1.0))
    esi_s = 1.0 - abs((insolation - 1.0) / (insolation + 1.0))
    esi_t = 1.0 - abs((t_surf - 288.0) / (t_surf + 288.0))
    esi = (esi_r ** 0.57) * (esi_s ** 0.33) * (esi_t ** 0.70)

    if (0.5 <= rp_rearth <= 2.6) and (185.0 <= t_eq <= 335.0) and (v_esc >= 7.5):
        bio_status = "HIGH_MICROBIAL_POTENTIAL"
    elif (0.4 <= rp_rearth <= 3.5) and (160.0 <= t_eq <= 370.0):
        bio_status = "EXTREMOPHILE_POSSIBLE"
    else:
        bio_status = "NON_HABITABLE_THERMAL"
    return rp_rearth, mp_mearth, t_eq, insolation, v_esc, esi, bio_status
def generate_v11_hd_report(tic_id, lc_flat, bls, best_per, best_t0, best_dur, best_depth,
                           rp_rearth, mp_mearth, t_eq, insolation, v_esc, esi, bio_status,
                           teff, r_star, tmag, ra, dec, sectors_str, label):
    fig = plt.figure(figsize=(19, 10.5), dpi=180)
    fig.patch.set_facecolor("#060913")

    ax1 = fig.add_subplot(2, 3, 1)
    ax1.set_facecolor("#0f172a")
    ax1.scatter(lc_flat.time.value, lc_flat.flux.value, s=1.8, color="#38bdf8", alpha=0.6)
    t_min, t_max = np.nanmin(lc_flat.time.value), np.nanmax(lc_flat.time.value)
    for n in range(int(np.floor((t_min - best_t0) / best_per)), int(np.ceil((t_max - best_t0) / best_per)) + 1):
        tt = best_t0 + n * best_per
        if t_min <= tt <= t_max:
            ax1.axvline(tt, color="#fbbf24", linestyle="--", alpha=0.5, linewidth=0.9)
    ax1.set_title(f"1. TESS Multi-Sector Light Curve ({sectors_str})", color="#f8fafc", fontsize=10, fontweight="bold")
    ax1.set_xlabel("Time (BTJD)", color="#94a3b8", fontsize=8)
    ax1.set_ylabel("Normalized Flux", color="#94a3b8", fontsize=8)
    ax1.tick_params(colors="#94a3b8", labelsize=8)

    ax2 = fig.add_subplot(2, 3, 2)
    ax2.set_facecolor("#0f172a")
    ax2.plot(bls.period.value, bls.power.value, color="#c084fc", linewidth=1.0)
    ax2.axvline(best_per, color="#fde047", linestyle="--", linewidth=1.3, label=f"P = {best_per:.5f} d")
    ax2.set_title("2. High-Res BLS Periodogram (0.6 - 50 Days)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax2.set_xlabel("Orbital Period (Days)", color="#94a3b8", fontsize=8)
    ax2.set_ylabel("BLS Signal Power", color="#94a3b8", fontsize=8)
    ax2.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#fde047", fontsize=8)
    ax2.tick_params(colors="#94a3b8", labelsize=8)

    ax3 = fig.add_subplot(2, 3, 3)
    ax3.set_facecolor("#020617")
    try:
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
        imgs = SkyView.get_images(position=coord, survey=["DSS2 Red"], radius=1.2 * u.arcmin, pixels=300)
        if imgs:
            img_data = imgs[0][0].data
            vmin, vmax = np.percentile(img_data, [3, 99.7])
            ax3.imshow(img_data, origin="lower", cmap="inferno", vmin=vmin, vmax=vmax, extent=[-36, 36, -36, 36], interpolation="bicubic")
            ax3.add_patch(plt.Circle((0, 0), 21.0, color="#38bdf8", fill=False, linestyle="--", linewidth=1.5, label="TESS Pixel (21\")"))
            ax3.scatter([0], [0], color="#4ade80", marker="+", s=95, linewidths=1.6, label=f"TIC {tic_id}")
            ax3.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#f8fafc", fontsize=7)
    except Exception:
        ax3.text(0.5, 0.5, "HD Optical Sky Field\nUnavailable", color="#94a3b8", ha="center", va="center", transform=ax3.transAxes)
    ax3.set_title(f"3. HD Optical Sky Photo (RA {ra:.3f}°, Dec {dec:.3f}°)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax3.set_xlabel("Offset RA (arcsec)", color="#94a3b8", fontsize=8)
    ax3.set_ylabel("Offset Dec (arcsec)", color="#94a3b8", fontsize=8)
    ax3.tick_params(colors="#94a3b8", labelsize=8)

    ax4 = fig.add_subplot(2, 3, 4)
    ax4.set_facecolor("#0f172a")
    folded = lc_flat.fold(period=best_per, epoch_time=best_t0)
    phase_hrs = folded.time.value * 24.0
    mask_zoom = np.abs(phase_hrs) <= max(best_dur * 3.5, 6.0)
    ax4.scatter(phase_hrs[mask_zoom], folded.flux.value[mask_zoom], s=4.5, color="#64748b", alpha=0.45, label="Raw Cadence")
    try:
        binned = folded.bin(time_bin_size=(best_dur / 8.0) * u.hour)
        b_hrs = binned.time.value * 24.0
        b_mask = np.abs(b_hrs) <= max(best_dur * 3.5, 6.0)
        ax4.scatter(b_hrs[b_mask], binned.flux.value[b_mask], s=32, color="#4ade80", edgecolor="#ffffff", linewidth=0.6, zorder=5, label="Binned Transit")
    except Exception:
        pass
    ax4.axhline(1.0, color="#475569", linestyle=":", linewidth=1)
    ax4.axhline(1.0 - best_depth, color="#fbbf24", linestyle="--", linewidth=1.1, label=f"Depth: {best_depth*100:.3f}%")
    ax4.set_title(f"4. Phase-Folded Transit (Rp={rp_rearth:.2f} R_Earth | Mp~{mp_mearth:.1f} M_Earth)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax4.set_xlabel("Hours from Mid-Transit", color="#94a3b8", fontsize=8)
    ax4.set_ylabel("Relative Flux", color="#94a3b8", fontsize=8)
    ax4.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#f8fafc", fontsize=7)
    ax4.tick_params(colors="#94a3b8", labelsize=8)

    ax5 = fig.add_subplot(2, 3, 5)
    ax5.set_facecolor("#0f172a")
    cycle_num = np.round((lc_flat.time.value - best_t0) / best_per).astype(int)
    odd_mask, even_mask = (cycle_num % 2 != 0), (cycle_num % 2 == 0)
    if np.any(odd_mask):
        f_odd = lc_flat[odd_mask].fold(period=best_per, epoch_time=best_t0)
        ax5.scatter(f_odd.time.value * 24.0, f_odd.flux.value, s=5, color="#f43f5e", alpha=0.55, label="Odd Transits")
    if np.any(even_mask):
        f_even = lc_flat[even_mask].fold(period=best_per, epoch_time=best_t0)
        ax5.scatter(f_even.time.value * 24.0, f_even.flux.value, s=5, color="#22d3ee", alpha=0.55, label="Even Transits")
    ax5.set_xlim(-max(best_dur * 3.0, 5.0), max(best_dur * 3.0, 5.0))
    ax5.set_title("5. Odd vs Even Transit Consistency (EB Filter)", color="#f8fafc", fontsize=10, fontweight="bold")
    ax5.set_xlabel("Hours from Mid-Transit", color="#94a3b8", fontsize=8)
    ax5.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="#f8fafc", fontsize=8)
    ax5.tick_params(colors="#94a3b8", labelsize=8)
    ax6 = fig.add_subplot(2, 3, 6)
    ax6.set_facecolor("#0f172a")
    ax6.axis("off")
    summary_txt = (
        f"ASTROBIOLOGY & HABITABILITY REPORT (V11.0)\n"
        f"------------------------------------------\n"
        f"Earth Similarity Index (ESI) : {esi:.3f} / 1.000\n"
        f"Biosphere Potential          : {bio_status}\n"
        f"Equilibrium Temp (Teq)       : {t_eq:.0f} K ({t_eq - 273.15:.0f} C)\n"
        f"Stellar Insolation           : {insolation:.2f} x Earth\n"
        f"Est. Planetary Radius        : {rp_rearth:.2f} R_Earth\n"
        f"Est. Planetary Mass          : {mp_mearth:.2f} M_Earth\n"
        f"Atmospheric Escape Vel.      : {v_esc:.1f} km/s\n"
        f"Host Star (Teff / Radius)    : {teff:.0f} K / {r_star:.2f} R_Sun\n"
        f"Next Transit Epoch (BTJD)    : {best_t0 + best_per:.5f}\n"
        f"NASA Archive Status          : UNCATALOGED (0 TOI / 0 Planet)"
    )
    ax6.text(0.04, 0.94, summary_txt, transform=ax6.transAxes, fontsize=8.5,
             verticalalignment="top", family="monospace", color="#e2e8f0",
             bbox=dict(boxstyle="round,pad=0.6", facecolor="#1e293b", edgecolor="#38bdf8", linewidth=1.2))

    fig.suptitle(
        f"TIC {tic_id} | {label} | ESI={esi:.2f} | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K | P={best_per:.5f}d",
        color="#4ade80" if "HABITABLE" in label else "#38bdf8",
        fontsize=12.5, fontweight="bold", y=0.98
    )
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out_name = f"V11_{label}_TIC_{tic_id}.png"
    plt.savefig(out_name, facecolor=fig.get_facecolor())
    plt.close(fig)
    return out_name

def load_fast_allsky_sector():
    sector = int(np.random.randint(65, 99))
    safe_print(f"Syncing All-Sky TESS Sector {sector} (Milky Way + Extragalactic Fields)...")
    obs = fetch_with_timeout(
        lambda: Observations.query_criteria(
            obs_collection="TESS", dataproduct_type="timeseries",
            provenance_name="SPOC", sequence_number=sector
        ),
        timeout_sec=25
    )
    tics = list(dict.fromkeys([int(str(x).strip()) for x in obs["target_name"] if str(x).strip().isdigit()]))
    np.random.shuffle(tics)
    tics = tics[:400]
    safe_print(f" -> Loaded {len(tics)} active SPOC targets from Sector {sector}!")
    return tics

scanned_set = set()
target_pool = []

while True:
    if len(target_pool) == 0:
        try:
            target_pool = load_fast_allsky_sector()
        except Exception as e:
            safe_print(f" -> Switching sector ({e})...")
            time.sleep(2)
            continue

    tic_id = target_pool.pop()
    if tic_id in scanned_set or tic_id in CONFIRMED_TICS or tic_id in OFFICIAL_TOIS:
        continue
    scanned_set.add(tic_id)

    if len(scanned_set) % 10 == 0:
        safe_print(f"[V11 Fast-Sweep #{len(scanned_set)} | Probing TIC {tic_id}...]")

    try:
        sr = fetch_with_timeout(lambda: lk.search_lightcurve(f"TIC {tic_id}", author="SPOC"), timeout_sec=10)
        if sr is None or len(sr) == 0:
            continue

        sr_sub = sr[-2:] if len(sr) >= 2 else sr
        lcs = fetch_with_timeout(lambda: sr_sub.download_all(), timeout_sec=18)
        if lcs is None or len(lcs) == 0:
            continue

        hdr = lcs[0].meta
        tmag = float(hdr.get("TESSMAG", 11.0) or 11.0)
        if tmag > 13.0:
            continue
        teff = float(hdr.get("TEFF", 4600.0) or 4600.0)
        r_star = float(hdr.get("RADIUS", 0.75) or 0.75)
        ra_star = float(hdr.get("RA_OBJ", 0.0) or 0.0)
        dec_star = float(hdr.get("DEC_OBJ", 0.0) or 0.0)

        if r_star > 2.5:
            continue

        lc_raw = lcs.stitch().remove_nans().remove_outliers(sigma=5.0)
        if len(lc_raw) < 400:
            continue

        sectors_used = sorted(list(set([int(x.sector) for x in lcs if hasattr(x, "sector")])))
        sectors_str = "S" + "+S".join(map(str, sectors_used)) if sectors_used else "Multi"
        safe_print(f" -> Deep-Analyzing Dwarf Star TIC {tic_id} ({sectors_str} | Tmag={tmag:.2f}, Teff={teff:.0f}K, R*={r_star:.2f} R_Sun)...")

        lc_flat = lc_raw.flatten(window_length=151)
        periods = np.linspace(0.6, 50.0, 3200)
        bls = lc_flat.to_periodogram(method="bls", period=periods, duration=[0.04, 0.08, 0.14, 0.22])

        best_power = float(np.nanmax(bls.power.value))
        best_per = float(bls.period_at_max_power.value)
        best_t0 = float(bls.transit_time_at_max_power.value)
        best_dur = float(bls.duration_at_max_power.value) * 24.0
        best_depth = float(bls.depth_at_max_power)

        if best_power < 0.016 or best_depth < 0.0005 or best_depth > 0.03:
            continue

        cycle_num = np.round((lc_flat.time.value - best_t0) / best_per).astype(int)
        folded = lc_flat.fold(period=best_per, epoch_time=best_t0)
        in_tr = np.abs(folded.time.value * 24.0) <= (best_dur * 0.45)

        odd_flux = folded.flux.value[in_tr & (cycle_num % 2 != 0)]
        even_flux = folded.flux.value[in_tr & (cycle_num % 2 == 0)]
        if len(odd_flux) < 3 or len(even_flux) < 3:
            continue

        d_odd, d_even = 1.0 - np.nanmedian(odd_flux), 1.0 - np.nanmedian(even_flux)
        if d_odd <= 0 or d_even <= 0 or (max(d_odd, d_even) / min(d_odd, d_even)) > 1.28:
            continue

        f_sec = lc_flat.fold(period=best_per, epoch_time=best_t0 + 0.5 * best_per)
        in_sec = np.abs(f_sec.time.value * 24.0) <= (best_dur * 0.45)
        if np.any(in_sec) and (1.0 - np.nanmedian(f_sec.flux.value[in_sec])) > (best_depth * 0.30):
            continue

        rp_rearth, mp_mearth, t_eq, insolation, v_esc, esi, bio_status = compute_astrobiology_metrics(
            best_per, best_depth, teff, r_star
        )

        if rp_rearth > 16.0:
            continue

        is_hz = (180.0 <= t_eq <= 335.0) and (rp_rearth <= 2.8)
        label = "HABITABLE_BIOSPHERE" if is_hz else "UNCLAIMED_EXOPLANET"

        out_png = generate_v11_hd_report(
            tic_id, lc_flat, bls, best_per, best_t0, best_dur, best_depth,
            rp_rearth, mp_mearth, t_eq, insolation, v_esc, esi, bio_status,
            teff, r_star, tmag, ra_star, dec_star, sectors_str, label
        )

        with open(LOG_FILE, "a", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow([
                f"TIC {tic_id}", label, f"{esi:.3f}", bio_status, sectors_str,
                f"{best_per:.5f}", f"{best_t0:.5f}", f"{best_dur:.2f}", f"{best_depth*100:.3f}%",
                f"{rp_rearth:.2f}", f"{mp_mearth:.2f}", f"{t_eq:.0f}", f"{insolation:.2f}",
                f"{v_esc:.1f}", f"{teff:.0f}", f"{r_star:.2f}", f"{tmag:.2f}",
                f"{ra_star:.5f}", f"{dec_star:.5f}", f"{best_power:.4f}"
            ])

        if is_hz:
            safe_print(f" [*** BIOSPHERE HABITABLE JACKPOT ***] TIC {tic_id} ({sectors_str}) | ESI={esi:.2f} | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K -> Saved {out_png}")
        else:
            safe_print(f" [NEW UNCLAIMED EXOPLANET] TIC {tic_id} ({sectors_str}) | ESI={esi:.2f} | Rp={rp_rearth:.2f} R_Earth | Teq={t_eq:.0f}K -> Saved {out_png}")

    except Exception:
        pass
