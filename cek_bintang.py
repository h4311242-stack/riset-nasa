import lightkurve as lk
import matplotlib.pyplot as plt

print("Memuat data satelit NASA TESS...")
pencarian = lk.search_lightcurve("TIC 261136679", mission="TESS", author="SPOC")
data_cahaya = pencarian[0].download()

# 1. Ratakan variasi alami bintang agar transit planet terlihat jelas
data_rata = data_cahaya.remove_nans().flatten(window_length=401)

# 2. Lipat kurva cahaya berdasarkan periode orbit planet Pi Mensae c (6.2679 hari)
kurva_lipat = data_rata.fold(period=6.2679, epoch_time=1325.504)

# 3. Gabungkan titik data (binning) agar cekungan transitnya super tajam!
kurva_bin = kurva_lipat.bin(time_bin_size=0.01)

# 4. Gambar hasil akhir penemuan eksoplanet!
ax = kurva_lipat.scatter(label="Data Mentah Satelit TESS", alpha=0.3, color="gray")
kurva_bin.plot(ax=ax, label="Sinyal Transit Eksoplanet (Binned)", color="red", lw=2)
ax.set_xlim(-0.5, 0.5)
ax.set_title("Deteksi Transit Eksoplanet Pi Mensae c (Super-Earth) - Data NASA TESS")

plt.show()
