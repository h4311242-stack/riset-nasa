import lightkurve as lk
import numpy as np
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")

# Daftar ID bintang target pengamatan satelit NASA TESS (bisa kamu tambah atau ganti bebas!)
daftar_bintang = [
    "TIC 141914082",
    "TIC 25155310",
    "TIC 307210830",
    "TIC 441420236",
    "TIC 279741379"
]

print("=== MEMULAI PEMINDAIAN KANDIDAT EKSOPLANET NASA TESS ===\n")

for tic_id in daftar_bintang:
    try:
        print(f"Memeriksa {tic_id}...")
        pencarian = lk.search_lightcurve(tic_id, mission="TESS", author="SPOC")
        
        if len(pencarian) == 0:
            print(f"  -> Data tidak tersedia untuk {tic_id}.\n")
            continue
            
        # Unduh data sektor terbaru & ratakan kurva cahaya bintang
        lc = pencarian[0].download().remove_nans().flatten(window_length=401)
        
        # Jalankan algoritma Box Least Squares (BLS) untuk mencari sinyal transit planet
        periode_uji = np.linspace(0.5, 12.0, 5000)
        bls = lc.to_periodogram(method="bls", period=periode_uji, frequency_factor=500)
        
        periode_terbaik = bls.period_at_max_power.value
        t0_terbaik = bls.transit_time_at_max_power.value
        kekuatan_sinyal = bls.max_power.value
        
        print(f"  -> Periode terdeteksi: {periode_terbaik:.4f} hari | Kekuatan sinyal (BLS): {kekuatan_sinyal:.2f}")
        
        # Jika kekuatan sinyal cukup tinggi, lipat grafiknya & simpan gambar kandidat!
        if kekuatan_sinyal > 1000:
            print(f"  [!] KANDIDAT TRANSIT TERDETEKSI pada {tic_id}! Menyimpan grafik...")
            lc_lipat = lc.fold(period=periode_terbaik, epoch_time=t0_terbaik)
            lc_bin = lc_lipat.bin(time_bin_size=0.01)
            
            ax = lc_lipat.scatter(alpha=0.25, color="gray", label="Data TESS")
            lc_bin.plot(ax=ax, color="red", lw=2, label=f"Transit ({periode_terbaik:.3f} hari)")
            ax.set_xlim(-0.4, 0.4)
            ax.set_title(f"Kandidat Transit {tic_id} | Periode: {periode_terbaik:.4f} Hari")
            
            nama_file = f"kandidat_{tic_id.replace(' ', '_')}.png"
            plt.savefig(nama_file, dpi=150)
            plt.close()
            print(f"  -> Tersimpan: {nama_file}\n")
        else:
            print("  -> Sinyal terlalu lemah / tidak ada transit jelas.\n")
            
    except Exception as e:
        print(f"  -> Gagal memproses {tic_id}: {e}\n")

print("=== PEMINDAIAN SELESAI ===")
