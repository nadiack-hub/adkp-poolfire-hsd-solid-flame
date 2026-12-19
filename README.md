# Pemodelan Pool Fire Tangki HSD dengan Solid Flame Model

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/nadiack-hub/adkp-poolfire-hsd-solid-flame/blob/main/notebooks/poolfire_hsd_solid_flame.ipynb)

**Tugas Pengganti UAS - Analisis Data Keselamatan Proses (ADKP)**
Program S2 Manajemen Keselamatan Proses, Universitas Indonesia
**Penyusun:** Nadia Citra Kanina

> **Catatan data.** Seluruh dimensi, tata letak, dan penerima bersifat **hipotetis** untuk tujuan pembelajaran. Repositori ini tidak memuat data internal fasilitas mana pun.

## 1. Ringkasan

Proyek ini membangun model komputasi **first principle** di Python untuk memprediksi radiasi termal dari **pool fire** bahan bakar HSD (*High Speed Diesel*) di dalam bund tangki penyimpanan. Hasilnya dipakai untuk menentukan **jarak zona bahaya** dan menilai paparan pada penerima di sekitar: tangki tetangga, switchyard, bangunan, dan permukiman.

Studi kasus ini termasuk domain keselamatan proses yang direkomendasikan pada tugas (perilaku kebakaran).

## 2. Pertanyaan yang dijawab

1. Berapa fluks radiasi termal (kW/m²) di sekitar pool fire HSD pada bund 50 × 50 m dengan angin 3 m/s?
2. Seberapa jauh zona dengan fluks ≥ 4; 12,5; dan 37,5 kW/m² dari tepi pool?
3. Penerima mana yang terpapar di atas ambang berbahaya?
4. Seberapa sensitif hasil terhadap kecepatan angin, ukuran pool, dan metode surface emissive power (SEP)?

## 3. Metode

| Tahap | Metode |
|---|---|
| Diameter pool | Diameter lingkaran ekuivalen dari luas bund |
| Laju pembakaran | Burgess/Babrauskas: m'' = m∞ (1 - e^(-kβD)) |
| Tinggi api | Korelasi Thomas (tanpa angin dan dengan angin) |
| Kemiringan api | Korelasi AGA berdasarkan u* |
| SEP | Mudan & Croce (utama) dan fraksi radiasi (pembanding) |
| Radiasi | **Solid flame model**: silinder miring, view factor dihitung **numerik** (± 7.000 elemen permukaan) |
| Atenuasi | Transmisivitas atmosfer Brzustowski & Sommer |
| Efek ke manusia | Probit Eisenberg (probabilitas fatalitas) |

Persamaan lengkap, asumsi, dan batasannya ada di bagian 3 notebook.

## 4. Cara menjalankan

**Di Google Colab (disarankan)**
1. Klik badge **Open in Colab** di atas.
2. Pilih **Runtime → Run all**. Waktu eksekusi sekitar 20-60 detik.

Notebook **berdiri sendiri**: seluruh kode model ditanam di dalam notebook dan data dibaca dengan urutan (1) folder `data/` lokal, (2) URL raw GitHub, (3) nilai bawaan notebook. Tidak ada path lokal yang diperlukan.

**Secara lokal**
```bash
git clone https://github.com/nadiack-hub/adkp-poolfire-hsd-solid-flame.git
cd adkp-poolfire-hsd-solid-flame
pip install -r requirements.txt jupyter
jupyter notebook notebooks/poolfire_hsd_solid_flame.ipynb
```

Modul yang sama tersedia sebagai pustaka: `from src.poolfire import Scenario, compute_flame, radiant_flux`.

## 5. Struktur repositori

```
adkp-poolfire-hsd-solid-flame/
├── README.md
├── requirements.txt
├── LICENSE
├── notebooks/
│   └── poolfire_hsd_solid_flame.ipynb   # notebook utama (sudah berisi keluaran)
├── src/
│   └── poolfire.py                      # modul model (identik dengan kode di notebook)
├── data/
│   ├── skenario_contoh.csv              # parameter skenario dan bahan bakar
│   └── penerima_contoh.csv              # koordinat penerima hipotetis
└── results/
    ├── peta_fluks_radiasi.png
    ├── sensitivitas.png
    ├── tabel_penerima.csv
    ├── jarak_zona_bahaya.csv
    └── sensitivitas_angin.csv
```

Untuk memakai skenario sendiri, ubah nilai di `data/skenario_contoh.csv` dan `data/penerima_contoh.csv` (koordinat dalam meter dari pusat pool; x ke timur, y ke utara, z ketinggian penerima).

## 6. Hasil utama (skenario dasar)

Bund 50 × 50 m (D ekuivalen 56,4 m), HSD, angin 3 m/s menuju timur, 30 °C, RH 75%.

| Besaran | Nilai |
|---|---|
| Mass burning flux | 0,045 kg/m²·s |
| Laju pelepasan kalor | ± 5.000 MW |
| Panjang api / kemiringan | 37,9 m / 40° |
| SEP (Mudan & Croce) | 20,1 kW/m² |

**Jarak dari tepi pool (ketinggian penerima 1,5 m)**

| Arah | 4 kW/m² | 12,5 kW/m² | 37,5 kW/m² |
|---|---|---|---|
| Downwind | 42 m | 13 m | tidak terlampaui |
| Crosswind | 20 m | 2 m | tidak terlampaui |
| Upwind | 10 m | tidak terlampaui | tidak terlampaui |

**Penerima hipotetis:** dinding tangki tetangga di sisi downwind menerima ± 12,7 kW/m² (kategori 12,5-37,5), dinding tangki di sisi crosswind ± 4,2 kW/m², sedangkan switchyard, bangunan, dan permukiman berada di bawah 4 kW/m². Tabel lengkap ada di `results/tabel_penerima.csv`.

![Peta fluks radiasi](results/peta_fluks_radiasi.png)

![Sensitivitas](results/sensitivitas.png)

**Sensitivitas.** Jarak di sisi crosswind dan upwind menurun seiring bertambahnya kecepatan angin, jarak downwind mencapai maksimum pada angin ± 3-5 m/s. Pilihan metode SEP paling menggeser hasil (jarak ambang 12,5 kW/m² berubah 3-4 kali), sehingga hasil dibaca sebagai rentang.

## 7. Verifikasi dan validasi

Notebook menjalankan empat pemeriksaan otomatis dan berhenti dengan error bila gagal:

| Pemeriksaan | Hasil |
|---|---|
| View factor numerik vs solusi analitik (cakram koaksial) | selisih < 0,1% |
| Integrasi permukaan vs *ray casting* Monte Carlo (api miring) | selisih absolut < 0,002 |
| Medan jauh vs pendekatan sumber titik | selisih < 2% |
| Konvergensi mesh (mesh 2x lebih halus) | selisih < 0,1% |

Pemeriksaan ini memverifikasi implementasi geometri dan integrasi. **Belum** ada validasi terhadap data eksperimen atau perangkat lunak acuan (ALOHA/PHAST); itu langkah lanjutan.

## 8. Keterbatasan

- Parameter bahan bakar (kalor pembakaran, burning flux, dll.) dan korelasi diambil dari literatur umum; verifikasi dengan sumber primer sebelum dipakai untuk keputusan rekayasa.
- Api dimodelkan sebagai silinder miring dengan SEP seragam: tanpa pulsasi, puffing, atau penghalang.
- Hanya pool fire dalam bund; tidak mencakup spray fire, boilover, frekuensi (QRA), atau respons termal tangki.
- Ambang radiasi dan probit bersifat indikatif.
- Seluruh data bersifat hipotetis.

## 9. Pengembangan lanjut

Pembandingan dengan ALOHA atau perhitungan spreadsheet, model respons termal dinding tangki untuk eskalasi domino, skenario spray fire di stasiun pompa, variasi arah angin (wind rose), dan analisis ketidakpastian Monte Carlo.

## 10. Referensi

1. Crowl, D.A. & Louvar, J.F. (2019). *Chemical Process Safety: Fundamentals with Applications*, 4th ed. Pearson.
2. CCPS (2000). *Guidelines for Chemical Process Quantitative Risk Analysis*, 2nd ed. AIChE/Wiley.
3. TNO (2005). *Methods for the Calculation of Physical Effects (Yellow Book)*, CPR 14E, 3rd ed.
4. Mudan, K.S. & Croce, P.A. (2016). Fire Hazard Calculations for Large Open Hydrocarbon Fires. Dalam *SFPE Handbook of Fire Protection Engineering*, 5th ed. Springer.
5. Babrauskas, V. (1983). Estimating Large Pool Fire Burning Rates. *Fire Technology*, 19(4), 251-261.
6. Thomas, P.H. (1963). The Size of Flames from Natural Fires. *9th Symposium (International) on Combustion*, 844-859.
7. Brzustowski, T.A. & Sommer, E.C. (1973). Predicting Radiant Heating from Flares. *API Midyear Meeting*.
8. Eisenberg, N.A., Lynch, C.J. & Breeding, R.J. (1975). *Vulnerability Model: A Simulation System for Assessing Damage Resulting from Marine Spills*. US Coast Guard, CG-D-136-75.
9. Lees, F.P. (2012). *Lees' Loss Prevention in the Process Industries*, 4th ed. Butterworth-Heinemann.
10. Inspirasi struktur proyek: [3DGasDispersionModel](https://github.com/riezqa/3DGasDispersionModel), [preHAZOP](https://github.com/TUDoAD/preHAZOP), [Hazop-Predict](https://github.com/Fardinmilani/Hazop-Predict), [Fire Model](https://github.com/nesono/fire).

*Pustaka perangkat lunak:* NumPy, pandas, Matplotlib.
