import csv
import os
import socket
socket.setdefaulttimeout(25)
import time
import warnings
import winsound
import numpy as np
import lightkurve as lk
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import Catalogs
from astroquery.skyview import SkyView
from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive

warnings.filterwarnings("ignore")

print("=== BLS EXOPLANET HUNTER V8 (MILKY WAY + OUTER SKY + 20-DAY ORBIT) ===")
print("Press Ctrl + C in the terminal anytime to stop scanning.\n")

log_file = "unclaimed_candidates_log.csv"
if not os.path.exists(log_file):
    with open(log_file, mode="w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["TIC_ID", "Status", "Sector", "Period_Days", "Transit_Depth_Pct", "Transit_Epoch_BTJD", "BLS_SNR", "ExoFOP_Link"])

def check_unclaimed_nasa(tic_number):
    try:
        toi_hits = NasaExoplanetArchive.query_criteria(table="toi", where=f"tid={tic_number}")
        ps_hits = NasaExoplanetArchive.query_criteria(table="pscomppars", where=f"tic_id='TIC {tic_number}'")
        return (len(toi_hits) == 0) and (len(ps_hits) == 0)
    except Exception:
        return False

def play_discovery_alarm():
    try:
        for freq in (880, 1100, 1400):
            winsound.Beep(freq, 220)
    except Exception:
        print("\a")

scanned_tics = set()
total_scanned = 0

while True:
    try:
        # 50% dense Milky Way Galactic Plane (-15 to +15 deg), 50% cleaner Outer Sky (-80 to +80 deg)
        is_galactic_plane = np.random.rand() < 0.5
        gal_l = float(np.random.uniform(0, 360))
        gal_b = float(np.random.uniform(-15, 15)) if is_galactic_plane else float(np.random.uniform(-80, 80))
        zone_label = "MILKY WAY PLANE" if is_galactic_plane else "OUTER GALACTIC SKY"

        gal_coord = SkyCoord(l=gal_l * u.deg, b=gal_b * u.deg, frame="galactic").icrs
        print(f"[{zone_label}] Aiming telescope (l={gal_l:.1f}, b={gal_b:.1f} | RA={gal_coord.ra.deg:.1f}, Dec={gal_coord.dec.deg:.1f})...")

        tic_table = Catalogs.query_criteria(
            catalog="Tic",
            coordinates=gal_coord,
            radius=2.2 * u.deg,
            Tmag=[7.0, 11.5],
            rad=[0.3, 1.6],
            objType="STAR"
        )
        tic_ids = [str(x) for x in tic_table["ID"]]
        np.random.shuffle(tic_ids)
        print(f"  -> Locked onto {len(tic_ids)} verified bright dwarf stars! Scanning...\n")

        for tic_id in tic_ids:
            if tic_id in scanned_tics:
                continue
            scanned_tics.add(tic_id)
            total_scanned += 1

            print(f"[#{total_scanned}] Checking Dwarf Star TIC {tic_id} ({zone_label})...")
            search_result = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author=("SPOC", "QLP", "TESS-SPOC"))

            if len(search_result) == 0:
                print(f"  -> Not observed by TESS yet. Next...\n")
                continue

            spoc_hits = [r for r in search_result if "SPOC" in str(r.author[0])]
            target_info = spoc_hits[-1] if len(spoc_hits) > 0 else search_result[-1]
            sector = str(target_info.mission[0]).replace("TESS Sector ", "")
            author = str(target_info.author[0])

            print(f"  -> [FOUND] Sector {sector} ({author})! Downloading & scanning...")
            lc_raw = target_info.download()
            lc = lc_raw.remove_nans().remove_outliers(sigma=5).flatten(window_length=401)

            cadence_days = float(np.nanmedian(np.diff(lc.time.value)))
            adaptive_bin = max(0.015, cadence_days * 1.8)

            # Expanded orbital period range: 0.5 to 20.0 days
            trial_periods = np.linspace(0.5, 20.0, 3000)
            bls = lc.to_periodogram(method="bls", period=trial_periods, frequency_factor=500)

            best_period = float(bls.period_at_max_power.value)
            best_t0 = float(bls.transit_time_at_max_power.value)
            best_depth = float(bls.depth_at_max_power.value) * 100.0
            max_power = float(bls.max_power.value)

            lc_fold = lc.fold(period=best_period, epoch_time=best_t0)
            in_transit_pts = np.sum(np.abs(lc_fold.phase.value) < 0.04)
            baseline_pts = np.sum((np.abs(lc_fold.phase.value) >= 0.08) & (np.abs(lc_fold.phase.value) <= 0.25))

            if max_power > 55 and (0.04 <= best_depth <= 2.5) and in_transit_pts >= 6 and baseline_pts >= 30:
                baseline_flux = lc_fold[(np.abs(lc_fold.phase.value) >= 0.08) & (np.abs(lc_fold.phase.value) <= 0.25)].flux.value
                if np.nanstd(baseline_flux) > (best_depth / 100.0) * 0.45:
                    print(f"  -> Skipped Stellar Rotation Wave (Baseline not flat).\n")
                    continue

                odd_flux = lc_fold[(lc_fold.even_mask == False) & (np.abs(lc_fold.phase.value) < 0.03)].flux.value
                even_flux = lc_fold[(lc_fold.even_mask == True) & (np.abs(lc_fold.phase.value) < 0.03)].flux.value
                if len(odd_flux) < 3 or len(even_flux) < 3:
                    print("  -> Filtered out (Insufficient odd/even coverage).\n")
                    continue

                odd_drop = 1.0 - float(np.nanmedian(odd_flux))
                even_drop = 1.0 - float(np.nanmedian(even_flux))
                if odd_drop <= 0 or even_drop <= 0 or (max(odd_drop, even_drop) / min(odd_drop, even_drop) > 1.25):
                    print(f"  -> Rejected Odd/Even Mismatch (Odd: {odd_drop*100:.2f}%, Even: {even_drop*100:.2f}%).\n")
                    continue

                print(f"  [?] TRUE PLANET CANDIDATE on TIC {tic_id} (P={best_period:.4f}d, Depth={best_depth:.2f}%). Verifying NASA Archive...")
                if not check_unclaimed_nasa(tic_id):
                    print(f"  -> [ALREADY KNOWN] TIC {tic_id} is already in NASA Exoplanet Archive!\n")
                    continue

                play_discovery_alarm()
                exofop_url = f"https://caltech.edu{tic_id}"
                print(f"  [!!!] UNCLAIMED PLANET CANDIDATE ({zone_label}): TIC {tic_id} | P = {best_period:.4f} d | Depth = {best_depth:.2f}% | Power = {max_power:.1f}")

                fig, axes = plt.subplots(2, 2, figsize=(14, 10))
                y_min = max(0.95, 1.0 - (best_depth / 100.0) * 2.5)
                y_max = min(1.02, 1.0 + (best_depth / 100.0) * 1.5)

                lc_bin = lc_fold.bin(time_bin_size=adaptive_bin)
                lc_fold.scatter(ax=axes[0, 0], alpha=0.25, color="slategray", label="TESS Flux")
                axes[0, 0].plot(lc_bin.phase.value, lc_bin.flux.value, color="crimson", marker="o", markersize=4, lw=1.8, label=f"Transit (P={best_period:.4f}d)")
                axes[0, 0].set_xlim(-0.30, 0.30)
                axes[0, 0].set_ylim(y_min, y_max)
                axes[0, 0].set_title(f"1. {zone_label}: TIC {tic_id} (Depth: {best_depth:.2f}%)")
                axes[0, 0].legend(loc="lower right", fontsize=8)

                odd_bin = lc_fold[lc_fold.even_mask == False].bin(time_bin_size=adaptive_bin * 1.2)
                even_bin = lc_fold[lc_fold.even_mask == True].bin(time_bin_size=adaptive_bin * 1.2)
                axes[0, 1].plot(odd_bin.phase.value, odd_bin.flux.value, color="royalblue", marker="o", markersize=4, lw=1.6, label="Odd Transits")
                axes[0, 1].plot(even_bin.phase.value, even_bin.flux.value, color="darkorange", marker="s", markersize=4, lw=1.6, label="Even Transits")
                axes[0, 1].set_xlim(-0.30, 0.30)
                axes[0, 1].set_ylim(y_min, y_max)
                axes[0, 1].set_title("2. Odd vs Even Vetting (Passed)")
                axes[0, 1].legend(loc="lower right", fontsize=8)

                try:
                    tpf_search = lk.search_targetpixelfile(f"TIC {tic_id}", mission="TESS")
                    tpf = tpf_search[-1].download() if len(tpf_search) > 0 else lk.search_tesscut(f"TIC {tic_id}", sector=int(sector)).download(cutout_size=11)
                    tpf.plot(ax=axes[1, 0], title=f"3. TESS Camera Snapshot (Sector {sector})", show_colorbar=False)
                except Exception:
                    axes[1, 0].text(0.5, 0.5, "TESS Cutout Unavailable", ha="center", va="center")

                try:
                    ra_s, dec_s = float(lc_raw.ra), float(lc_raw.dec)
                    pos = SkyCoord(ra=ra_s * u.deg, dec=dec_s * u.deg)
                    imgs = SkyView.get_images(position=pos, survey=["DSS2 Red"], radius=2.5 * u.arcmin)
                    axes[1, 1].imshow(imgs[0][0].data, cmap="magma", origin="lower")
                    axes[1, 1].plot(imgs[0][0].data.shape[1] // 2, imgs[0][0].data.shape[0] // 2, "c+", markersize=15, markeredgewidth=2)
                    axes[1, 1].set_title(f"4. Optical Sky View (RA:{ra_s:.2f}, Dec:{dec_s:.2f})")
                except Exception:
                    axes[1, 1].text(0.5, 0.5, "Optical Survey Unavailable", ha="center", va="center")

                plt.tight_layout()
                img_name = f"V8_CANDIDATE_TIC_{tic_id}_S{sector}.png"
                plt.savefig(img_name, dpi=150)
                plt.close()

                with open(log_file, mode="a", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow([f"TIC {tic_id}", f"UNCLAIMED_{zone_label.replace(' ', '_')}", sector, f"{best_period:.5f}", f"{best_depth:.3f}%", f"{best_t0:.5f}", f"{max_power:.2f}", exofop_url])

                print(f"  -> [SAVED] {img_name} & logged to {log_file}\n")
            else:
                print(f"  -> No planet transit (Power: {max_power:.1f} | Depth: {best_depth:.2f}%).\n")

            time.sleep(0.2)

    except KeyboardInterrupt:
        print("\n=== SCAN STOPPED BY USER ===")
        break
    except Exception as e:
        print(f"  -> Retrying sweep: {e}\n")
        time.sleep(1)
