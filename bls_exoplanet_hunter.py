import csv, os, socket, sys, threading, time, warnings, winsound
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
socket.setdefaulttimeout(20)

def safe_print(msg):
    try:
        sys.__stdout__.write(str(msg) + "\n")
        sys.__stdout__.flush()
    except Exception:
        pass

safe_print("=== BLS EXOPLANET HUNTER V9.2 (SILENT DOWNLOAD + ANTI-CRASH GUARD) ===")
safe_print("Press Ctrl + C anytime to stop scanning.\n")

log_file = "unclaimed_candidates_log.csv"
io_lock = threading.Lock()

if not os.path.exists(log_file):
    with open(log_file, "w", newline="") as f:
        csv.writer(f).writerow(["TIC_ID", "Status", "Sector", "Period_Days", "Transit_Depth_Pct", "Transit_Epoch_BTJD", "BLS_SNR", "ExoFOP_Link"])

def check_unclaimed_nasa(tic_number):
    try:
        toi = NasaExoplanetArchive.query_criteria(table="toi", where=f"tid={tic_number}")
        ps = NasaExoplanetArchive.query_criteria(table="pscomppars", where=f"tic_id='TIC {tic_number}'")
        return (len(toi) == 0) and (len(ps) == 0)
    except Exception:
        return False

def play_alarm():
    try:
        for freq in (880, 1100, 1400):
            winsound.Beep(freq, 220)
    except Exception:
        pass

def analyze_star(tic_id, idx, zone):
    try:
        sr = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author=("SPOC", "QLP", "TESS-SPOC"))
        if len(sr) == 0:
            return f"[#{idx}] TIC {tic_id} -> No TESS data."

        fresh = [r for r in sr if int(str(r.mission[0]).replace("TESS Sector ", "")) >= 85]
        pool = fresh if len(fresh) > 0 else sr
        spoc = [r for r in pool if "SPOC" in str(r.author[0])]
        target = spoc[-1] if len(spoc) > 0 else pool[-1]
        sec = str(target.mission[0]).replace("TESS Sector ", "")

        lc_raw = target.download()
        lc = lc_raw.remove_nans().remove_outliers(sigma=5).flatten(window_length=401)
        cad = float(np.nanmedian(np.diff(lc.time.value)))
        abin = max(0.015, cad * 1.8)

        bls = lc.to_periodogram(method="bls", period=np.linspace(0.5, 20.0, 2500), frequency_factor=500)
        p, t0 = float(bls.period_at_max_power.value), float(bls.transit_time_at_max_power.value)
        depth, pwr = float(bls.depth_at_max_power.value) * 100.0, float(bls.max_power.value)

        lcf = lc.fold(period=p, epoch_time=t0)
        in_pts = np.sum(np.abs(lcf.phase.value) < 0.04)
        out_pts = np.sum((np.abs(lcf.phase.value) >= 0.08) & (np.abs(lcf.phase.value) <= 0.25))

        if not (pwr > 55 and (0.04 <= depth <= 2.5) and in_pts >= 6 and out_pts >= 30):
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Clear (Power: {pwr:.1f} | Depth: {depth:.2f}%)"

        base_flx = lcf[(np.abs(lcf.phase.value) >= 0.08) & (np.abs(lcf.phase.value) <= 0.25)].flux.value
        if np.nanstd(base_flx) > (depth / 100.0) * 0.45:
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Skipped Stellar Rotation Wave."

        c_flx = lcf[np.abs(lcf.phase.value) < 0.025].flux.value
        w_flx = lcf[(np.abs(lcf.phase.value) >= 0.12) & (np.abs(lcf.phase.value) <= 0.25)].flux.value
        if len(c_flx) < 4 or len(w_flx) < 10:
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Insufficient phase points."

        d_cen, d_wing = 1.0 - float(np.nanmedian(c_flx)), abs(1.0 - float(np.nanmedian(w_flx)))
        if d_cen <= 0 or d_cen < max(0.00035, 2.5 * d_wing):
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Rejected Flat Shift."

        o_flx = lcf[(lcf.even_mask == False) & (np.abs(lcf.phase.value) < 0.03)].flux.value
        e_flx = lcf[(lcf.even_mask == True) & (np.abs(lcf.phase.value) < 0.03)].flux.value
        if len(o_flx) < 3 or len(e_flx) < 3:
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Insufficient odd/even."

        o_drop, e_drop = 1.0 - float(np.nanmedian(o_flx)), 1.0 - float(np.nanmedian(e_flx))
        if o_drop <= 0 or e_drop <= 0 or (max(o_drop, e_drop) / min(o_drop, e_drop) > 1.25):
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> Rejected Odd/Even Mismatch."

        if not check_unclaimed_nasa(tic_id):
            return f"[#{idx}] TIC {tic_id} (S{sec}) -> [ALREADY KNOWN] In NASA Archive."

        with io_lock:
            play_alarm()
            url = f"https://caltech.edu{tic_id}"
            safe_print(f"\n  [!!!] UNCLAIMED CANDIDATE ({zone}): TIC {tic_id} | S{sec} | P={p:.4f}d | Depth={depth:.2f}% | Pwr={pwr:.1f}")

            fig, ax = plt.subplots(2, 2, figsize=(14, 10))
            ymin, ymax = max(0.95, 1.0 - (depth / 100.0) * 2.5), min(1.02, 1.0 + (depth / 100.0) * 1.5)

            lcb = lcf.bin(time_bin_size=abin)
            lcf.scatter(ax=ax[0, 0], alpha=0.25, color="slategray", label="TESS Flux")
            ax[0, 0].plot(lcb.phase.value, lcb.flux.value, color="crimson", marker="o", markersize=4, lw=1.8, label=f"Transit (P={p:.4f}d)")
            ax[0, 0].set_xlim(-0.30, 0.30); ax[0, 0].set_ylim(ymin, ymax)
            ax[0, 0].set_title(f"1. {zone}: TIC {tic_id} (Depth: {depth:.2f}%)"); ax[0, 0].legend(loc="lower right", fontsize=8)

            ob = lcf[lcf.even_mask == False].bin(time_bin_size=abin * 1.2)
            eb = lcf[lcf.even_mask == True].bin(time_bin_size=abin * 1.2)
            ax[0, 1].plot(ob.phase.value, ob.flux.value, color="royalblue", marker="o", markersize=4, lw=1.6, label="Odd")
            ax[0, 1].plot(eb.phase.value, eb.flux.value, color="darkorange", marker="s", markersize=4, lw=1.6, label="Even")
            ax[0, 1].set_xlim(-0.30, 0.30); ax[0, 1].set_ylim(ymin, ymax)
            ax[0, 1].set_title("2. Odd vs Even Vetting (Passed)"); ax[0, 1].legend(loc="lower right", fontsize=8)

            try:
                tpfs = lk.search_targetpixelfile(f"TIC {tic_id}", mission="TESS")
                tpf = tpfs[-1].download() if len(tpfs) > 0 else lk.search_tesscut(f"TIC {tic_id}", sector=int(sec)).download(cutout_size=11)
                tpf.plot(ax=ax[1, 0], title=f"3. TESS Camera (S{sec})", show_colorbar=False)
            except Exception:
                ax[1, 0].text(0.5, 0.5, "TESS Cutout Unavailable", ha="center", va="center")

            try:
                ra_s, dec_s = float(lc_raw.ra), float(lc_raw.dec)
                imgs = SkyView.get_images(position=SkyCoord(ra=ra_s * u.deg, dec=dec_s * u.deg), survey=["DSS2 Red"], radius=2.5 * u.arcmin)
                ax[1, 1].imshow(imgs[0][0].data, cmap="magma", origin="lower")
                ax[1, 1].plot(imgs[0][0].data.shape[1] // 2, imgs[0][0].data.shape[0] // 2, "c+", markersize=15, markeredgewidth=2)
                ax[1, 1].set_title(f"4. Optical Sky (RA:{ra_s:.2f}, Dec:{dec_s:.2f})")
            except Exception:
                ax[1, 1].text(0.5, 0.5, "Optical Unavailable", ha="center", va="center")

            plt.tight_layout()
            img_name = f"V9_CANDIDATE_TIC_{tic_id}_S{sec}.png"
            plt.savefig(img_name, dpi=150); plt.close()

            with open(log_file, "a", newline="") as f:
                csv.writer(f).writerow([f"TIC {tic_id}", f"UNCLAIMED_{zone.replace(' ', '_')}", sec, f"{p:.5f}", f"{depth:.3f}%", f"{t0:.5f}", f"{pwr:.2f}", url])
            safe_print(f"  -> [SAVED] {img_name} & logged!\n")
        return f"[#{idx}] TIC {tic_id} (S{sec}) -> [DISCOVERY SAVED!]"
    except Exception as e:
        return f"[#{idx}] TIC {tic_id} -> Skipped ({type(e).__name__})"

scanned, total = set(), 0
while True:
    try:
        is_mw = np.random.rand() < 0.5
        gl = float(np.random.uniform(0, 360))
        gb = float(np.random.uniform(-15, 15)) if is_mw else float(np.random.uniform(-80, 80))
        zone = "MILKY WAY PLANE" if is_mw else "OUTER GALACTIC SKY"
        coord = SkyCoord(l=gl * u.deg, b=gb * u.deg, frame="galactic").icrs
        safe_print(f"[{zone}] Aiming telescope (l={gl:.1f}, b={gb:.1f} | RA={coord.ra.deg:.1f}, Dec={coord.dec.deg:.1f})...")

        tbl = Catalogs.query_criteria(catalog="Tic", coordinates=coord, radius=2.2 * u.deg, Tmag=[7.0, 11.5], rad=[0.3, 1.6], objType="STAR")
        batch = []
        for x in tbl["ID"]:
            tid = str(x)
            if tid not in scanned:
                scanned.add(tid); total += 1; batch.append((tid, total))
        np.random.shuffle(batch)
        safe_print(f"  -> Locked onto {len(batch)} bright dwarf stars! Scanning cleanly...\n")

        ex = ThreadPoolExecutor(max_workers=2)
        for tid, idx in batch:
            fut = ex.submit(analyze_star, tid, idx, zone)
            try:
                safe_print(fut.result(timeout=45))
            except TimeoutError:
                safe_print(f"[#{idx}] TIC {tid} -> Timeout (>45s), skipping...")
                ex.shutdown(wait=False, cancel_futures=True)
                ex = ThreadPoolExecutor(max_workers=2)
        ex.shutdown(wait=False)
    except KeyboardInterrupt:
        safe_print("\n=== SCAN STOPPED BY USER ==="); break
    except Exception as e:
        safe_print(f"  -> Retrying sweep: {type(e).__name__}\n"); time.sleep(1)
