# FW-1 — Mühendislik Doğrulama Raporu

Sürüm A0 · 2026-11-01 · Tüm sayılar `params.yaml`, `analysis/results/` ve
`docs/VALIDATION.md` dosyalarından alınmıştır; türetilmiş hiçbir değer
uydurulmamıştır. Hangi sayının çözücü (XFOIL / AeroSandbox VLM / LLT /
NeuralFoil) hangisinin el hesabı veya model tahmini olduğu §8'de listelenmiştir.

## 1. Özet

| Parametre | Değer | Kaynak |
|---|---|---|
| Açıklık b | 1400 mm | params / CAD ölçümü |
| Kanat alanı S (projeksiyon) | 0.2593 m² (params 0.26) | CAD ölçümü |
| Kök / uç kirişi | 247.6 / 123.8 mm | params / CAD |
| Taper λ / AR | 0.50 / 7.54 | params |
| LE süpürme / dihedral / washout | 26° / 0° / 8° (lineer) | params |
| Profil (kök ve uç) | S5010 | D08, XFOIL çalışması |
| Elevon | y/s 0.25–0.95, %25 kiriş | params |
| Toplam kütle | 902.0 g (MTOW tasarımı 1.0 kg) | VALIDATION |
| CG (nominal batarya) | x = 188.69 mm | VALIDATION |
| Statik marj (nominal) | %7.07 (bant %5–8) | VALIDATION |
| x_np (VLM) / MAC | 202.3 / 192.6 mm | params, D17 |
| V_stall (MTOW, it2) | 10.84 m/s (@0.85 kg ≈ 10.2) | it2, D17 |
| Cruise | 13 m/s | params, D09 |
| L/D (cruise, it2, +CD0 0.010) | 11.76 | it2 |
| Trim sapması δ_cruise | −0.3° | it2 |
| Cn_beta (fin ölçekli) | +0.00075 /° (hedef ≥ 0.0007) | D20, lateral |
| Roll otoritesi pb/2V @15° | 0.266 (hedef ≥ 0.070) | lateral |
| Statik T/W (9×6E, MTOW) | 0.79 (tahmin) | propulsion |
| Endurance | 25.5 min (9×6E, L/D=8 varsayımıyla) | propulsion |

**Durum:** CAD doğrulaması **PASS** (0 hata, 0 uyarı); tüm parçalar baskı
zarfına sığar, çakışma ve ayna hatası yoktur.

## 2. Faz A — Gereksinimler ve boyutlandırma

### 2.1 Gereksinimler (`params.yaml` → `requirements`)

- Görev: hobi/eğitim + hafif FPV gözlem; elle fırlatma; karın inişi (tekerlek yok).
- MTOW tasarımı 1.00 kg (ilk bütçe ~0.8 kg üzerine ~%25 pay, D06).
- V_stall üst sınırı 9.5 m/s → **D17 ile 11.0 m/s'ye gevşetildi** (S=0.26 m² ve
  1.0 kg'da 9.5 ulaşılamıyor; 0.85 kg'da ~10.2 m/s).
- Cruise 13 m/s (D09; 14 m/s'de CL≈0.25, en iyi L/D'nin çok altında).
- Endurance ≥ 20 min (cruise, bataryanın %80'i).
- Statik marj bandı %5–8 (tasarım %6); statik T/W ≥ 0.60; n = 4; SF = 1.5.
- Elevon sapması: pitch yukarı 20°, aşağı 15°, kombine en çok 25°.

### 2.2 Boyutlandırma yöntemi

`analysis/results/phaseA_sizing_feasible.md` — parametrik planform taraması:

- Izgara: b = 1.1 / 1.2 / 1.3 / 1.4 m; S = 0.18…0.32 m² (0.01 adım);
  λ = 0.4 / 0.5 / 0.6; LE süpürme 25° sabit → **180 nokta**.
- Uygunluk ölçütleri: c_root ≤ 300 mm, MTOW'da V_stall ≤ 9.5 m/s,
  endurance ≥ 20 min, V_stall'da Re_tip ≥ 60 000, 5 ≤ AR ≤ 9.
- Sıralama: cruise L/D (m_total) azalan; **33 nokta uygun**.

### 2.3 Seçilen nokta (Faz A çıktısı)

| b [m] | S [m²] | λ | AR | c_root [mm] | m_tot [kg] | kanat yükü [g/dm²] | V_stall MTOW [m/s] | CL_cruise | L/D (m_tot) | L/D (MTOW) | P_el [W] | Endurance [min] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.40 | 0.26 | 0.50 | 7.54 | 247.6 | 0.789 | 30.3 | 9.38 | 0.248 | 7.99 | 9.55 | 29.8 | 39.4 |

**Varsayımlar / sınırlar:** Faz A kütlesi 0.789 kg'lık bir bütçe modelidir
(sağlam analiz edilmiş bileşen kütleleri + pay); V_stall ölçütü 9.5 m/s idi ve
D17'de gevşetildi. Faz A'nın aerodinamik sabitleri ve kütle modeli bu özette
ayrıntılı verilmemiştir (analiz betiklerinde); bu raporda yalnızca özet
dosyasındaki sayılar kullanılmıştır.

## 3. Faz B — Aerodinamik

### 3.1 Profil seçimi (XFOIL 6.99)

`analysis/results/airfoil_summary.md`: 12 profil, Re = 70k / 120k / 200k / 300k,
α = −6…+16° (0.5° adım), Ncrit = 9, PANE 160 düğüm, viskoz.

| Profil | cl_max @120k | cl_max @200k | stall_drop @200k | cm0 @200k | (L/D)max @200k | yakınsamayan α |
|---|---|---|---|---|---|---|
| **S5010** | **1.216** | **1.212** | **0.074** | **−0.008** | 63.1 | 9 / 180 |
| S5020 | 1.194 | 1.210 | 0.054 | −0.006 | 64.4 | 23 |
| Phoenix | 1.158 | 1.161 | 0.135 | −0.005 | 67.2 | 68 |
| MH45 | 1.177 | 1.177 | 0.142 | −0.013 | 60.7 | 1 |
| Clark Y | 1.370 | 1.397 | 0.064 | −0.091 | 73.1 | 6 |

Seçim (D08): S5010 — yüksek cl_max, yumuşak stall (düşüş 0.07–0.11), küçük
negatif cm0 (−0.008…−0.021), %9.8 t/c, az yakınsamayan nokta. NeuralFoil
(model_size="large") çapraz kontrolünde `|dcm| > 0.015` veya `|dcl| > 0.1`
bayrağı **yok**.

### 3.2 VLM doğrulaması (AeroSandbox 4.2.10)

`analysis/results/vlm_validation.json` — VLM, analitik (Helmbold CLα ve
çeyrek-kiriş x_np) ile karşılaştırıldı; rüzgâr izi akışa hizalı
(`align_trailing_vortices_with_wind=True`).

| Durum | CLα analitik [/rad] | CLα VLM [/rad] | Fark | x_np analitik [%MAC] | x_np VLM [%MAC] | Fark |
|---|---|---|---|---|---|---|
| Dikdörtgen b=1.2, c=0.2, AR 6 | 4.529 | 4.354 | −3.85 % | 25.00 | 24.32 | −1.37 mm |
| Konik+süpürme b=1.2, cr 0.26, ct 0.13, 25° | 4.320 | 4.283 | −0.86 % | 86.49 | 86.43 | −0.12 mm |

Ağ yakınsaması (konik durum, 12→48 span yönü panel): x_np 175.55 → 174.79 mm,
CLα sapması −0.04…−0.86 %. Varsayılan (+x) rüzgâr izi α>0'da ağ ile kaydığı
için hizalı iz seçildi; varsayılan izle konik durum x_np 173.70 mm (≈ −1.1 mm)
verir — duyarlılık JSON'da kayıtlı.

### 3.3 İterasyon 1 → red (D12)

It1'de **hiçbir nokta nötr elevonla trim olmadı**: δ_cruise −5…−19°,
V_stall 11.6–16.3 m/s. Kök neden: 0–5° washout S5010 + %8 SM için yetersiz
(Panknin el hesabı P2/26°'de ≈ 8.5° gerektiriyor). Sınırlayan faktör bölüm
stall'ı değil, trim otoritesiydi. It2: P2/P3, süpürme 26–32°, washout 4–8°,
SM 5/6/8 %.

### 3.4 İterasyon 2 ve seçim (D17)

`analysis/results/phaseB_longitudinal_it2.md`: 2 planform × 4 süpürme ×
5 washout × 3 SM = **120 nokta**, LLT 6 panel/bölüm, NeuralFoil "large",
2831 s. Elevon sert limiti δ ≥ −20°.

Seçilen: **P3 / süpürme 26° / washout 8° / SM %6**

| Büyüklük | Değer |
|---|---|
| x_cg / x_np | 190.7 / 202.3 mm |
| CLmax (trim, δ ≥ −20°) | 0.524, limit nedeni "trim-limited" |
| V_stall @MTOW | 10.84 m/s |
| Stall başlangıcı y/s | 0.24 (kök önce) |
| δ_cruise | −0.3° |
| Cruise L/D (+CD0 0.010) | 11.76 |
| Pitch otorite payı | 14.7° |
| Negatif stall oranı (CL 0.15) | 0.10 |

Karşılaştırma: SM %5 satırı V_stall 10.64 m/s, L/D 11.79, δ_cruise +0.5°.
Tüm ızgarada V_stall 10.64–12.80 m/s (medyan 11.65), L/D 9.68–11.80,
pitch payı 5.0–16.5°. Beş bayrağın tamamını geçen nokta **yok** (F1, 9.5 m/s
V_stall kapısı); D17 bu nedenle V_stall gereksinimini 11.0 m/s'ye çekti.
SM %6, tepsi bandının (%5–8) ortasında ve δ_cruise ≈ 0 olduğu için seçildi.

### 3.5 Yanal-yön (VLM + şerit teorisi)

`analysis/results/phaseB_lateral.md` (V = 13 m/s, α = 4°, β = ±2° merkezî fark):

| Fin ölçeği | Yükseklik [mm] | Cn_beta [/°] | Cl_beta [/°] |
|---|---|---|---|
| Finsiz | — | +0.000019 | +0.000129 |
| ×1.25 | 150 | +0.000633 | −0.000732 |
| ×1.375 (seçilen, 165 mm) | 165 | +0.00075 (ara değer, D20) | bilinmiyor (D20'de ara değer verilmedi) |
| ×1.50 | 180 | +0.000877 | −0.000930 |

Hedef Cn_beta ≥ +0.0007 /°: 165 mm fin (D20) sağlar; Cl_beta tüm ölçeklerde
negatif (dihedral stabil). Roll otoritesi (şerit teorisi): Cl_delta_a =
0.6422 /rad, %15 sapmada pb/2V = 0.266 ≫ 0.070 hedefi.

### 3.6 İtki (model tahmini — doğrulanmadı)

`analysis/results/propulsion.md`: X2212 V3 980KV için **üretici itki tablosu
yok**; motor sabiti modeli + jenerik statik pervane katsayıları.

| Pervane | rpm | Akım [A] | P_batt [W] | İtki [N] | T/W (MTOW) |
|---|---|---|---|---|---|
| 9×6E (seçilen) | 8937 | 15.84 | 176.4 | 7.79 | 0.79 |
| 9×4.5E | 9189 | 13.78 | 154.5 | 8.63 | 0.88 |
| 8×6E | 9522 | 11.07 | 125.1 | 5.52 | 0.56 |

Nominal 11.1 V, tam gaz. Cruise (9×6E): 6338 rpm, 45.9 W batarya gücü,
endurance 25.5 min — **L/D = 8.0 yer tutucu varsayımıyla**; gerçek L/D 11.76
olduğu için bu sayı muhafazakârdır. Tüm itki/akım sayıları tahmindir;
**wattmetre tezgâh testi zorunludur** (§7).

## 4. CAD mimarisi

- Tek doğruluk kaynağı `params.yaml` → Python üreticiler
  (`cad/fw1_build.py`, `fw1_lib.py`, `fw1_mount.py`, `fw1_pod.py`), FreeCAD 1.1.4
  headless → `cad/FW1.FCStd` (her parça tek `Part::Feature` katı + salt-okunur
  `Params` sayfası). Yalnızca sağ taraf modellenir, sol taraf aynalanır.
- Yüzey: S5010 kesitleri, kosinüs aralıklı ~120 nokta, TE 0.6 mm'ye kalınlaştırılır,
  burulma çeyrek-kiriş etrafında; ≤60 mm aralıkla ara istasyonlar ve loft.
- Bölme istasyonları |y| = 60 / 273.3 / 486.7 / 700 mm → merkez (0–60) +
  3 segment; her segment baskı zarfına sığar.
- Spar: Ø8×6 karbon, 0.28c hattında, tünel Ø8.3, uçta 660 mm'de kör biter.
  Merkezde PETG V-joiner (22×18 mm kesit, 55 mm soket).
- Pimler: kök Ø4 (20 mm/side), segment Ø3 (10 mm/side), fin Ø2 (10 mm/side),
  elevon çubuğu Ø2 (x/c 0.775, z ofset 0.8/0.2).
- Gövde: x −70…250, alt yüzey z=−37; POD_F/POD_R x=100'de bölünmüş; alt
  kapaklar (HATCH_F/HATCH_R) 4 kelebek vidayla.
- Motor: sabit duvar + sökülebilir plaka (4×M3, r=18), 16–19 mm yarıklar
  (D14); pervane düzlemi x=305, en yakın parçaya 20.46 mm.
- Dışa aktarma: 23 STEP + 23 STL + `FW1_assembly.step`.

## 5. Faz E — Doğrulama özeti

`docs/VALIDATION.md`, `cad/fw1_validate.py` (FreeCAD 1.1.4 headless):

**Sonuç: PASS — 0 hata, 0 uyarı.**

| Kontrol | Sonuç |
|---|---|
| 23 baskı parçası geçerli, tek katı | hepsi PASS |
| Baskı zarfı 240×240×240 (5° adım) | hepsi sığar |
| Baskı/baskı çakışması | 0 mm³ (64/253 çift kontrol) |
| REF/baskı çakışması | 0 mm³ |
| Ayna simetrisi (19 çift) | 0.000000 mm³ |
| Elevon kinematiği −25…+25° | en kötü 0.000403 mm³ (tolerans 0.5) |
| Elevon çubuğu tünel duvarı | min 0.60 mm (limit 0.45) |
| Servo: üst et / mil konumu | 3.56 mm / menteşenin 51.36 mm önünde |
| Servo kablo kanalı et kalınlığı | 4.85 mm (kanat) / 5.39 mm (merkez) |
| Fin pimi duvarı | 1.35 mm (Ø2 pim, Ø2.3 delik) |
| Pervane açıklığı | 20.46 mm ≥ 15 mm |
| Batarya tepsisi SM aralığı | %5.09…13.01 (5–8 bandı erişilebilir) |
| Aerodinamik yeniden kontrol | sapma ≤ %0.271 |

Aero yeniden kontrol: açıklık 1400.000 mm, kök 247.563, uç 123.781, süpürme
26.020°, projeksiyon alanı 259 276.7 mm² (params'a göre %0.015–0.271 sapma).

## 6. Kütle ve CG

| Grup | Kütle [g] |
|---|---|
| Basılan parçalar (23) | 432.98 |
| Karbon boru/çubuk/pim | 57.1 |
| Elektronik (batarya 172 g dahil) | 321.9 |
| Ödenekler (kablo 30, bağlantı 10, VTX 10, pervane 20, yapıştırıcı 20) | 90.0 |
| **Toplam** | **902.01 g** |

Toplam CG x = 188.69 mm (nominal batarya x=159). Batarya konumuna göre
(`VALIDATION.md`, D27):

| Batarya x [mm] | CG x [mm] | SM [%] |
|---|---|---|
| 139 | 184.87 | 9.05 |
| 159 | 188.69 | 7.07 |
| 179 | 192.50 | 5.09 |

Malzeme listesi ve hırdavat için `docs/BOM.md`; montaj adımları için
`docs/ASSEMBLY.md`.

## 7. Bilinen sınırlamalar ve açık maddeler

1. **İtki ve güç tahmindir.** X2212 980KV için üretici itki tablosu yok; motor
   sabiti + jenerik pervane katsayıları kullanıldı. Uçuş öncesi wattmetre
   tezgâh testi zorunlu (`propulsion.md`).
2. **LLT–VLM nötr nokta farkı.** LLT x_np, VLM'in +4…14 mm gerisindedir
   (süpürmeyle büyür); gerçek SM daha yüksek olabilir. CG'yi ilk uçuşta test
   süzülmesiyle doğrula; başlangıç SM ≈ %8.
3. **Servo geometrisi varsayımı.** Mil konumu gövde boyunun 1/4'ü, tab boyu
   6.0 mm, tab kalınlığı 1.5 mm varsayıldı; gerçek servo ile ölçülmeli.
4. **Motor cıvata deseni doğrulanmadı.** Resmî çizim yok; 16–19 mm radyal
   yarıklar iki olası deseni de karşılar (D14).
5. **Elevon cl_max etkisi yok.** XFOIL cl_max/cl_min temiz profil değerleridir;
   saptırılmış elevonun yerel cl_max ve menteşe hattı akışı modellenmedi.
6. **FEA yok.** Spar joiner yalnızca el hesabıdır (σ ≈ 6.5 MPa, n=4 × SF 1.5 →
   SF ≈ 3+); karbon boru ve kabuk bağlantıları analiz edilmedi.
7. **STL ağ bayrakları.** `FIN_L`, `FIN_R`, `MOTOR_MOUNT` non-manifold
   işaretli (yüzey kapalı); dilimleyicide onarım gerekebilir.
8. **it2 bilinen artefakt satırları.** Yaklaşık 4 satır (örn. P3/30/5/SM5,
   δ_cruise ≈ −24.8°, L/D ≈ 4.3) düzeltilmiş bir betik hatasından gelir ve
   yeniden üretilmedi (D19); seçilen P3/26/8 satırları etkilenmez.
9. **V_stall gereksinimi gevşetildi.** 9.5 → 11.0 m/s (D17); ulaşılan 10.84 m/s
   (MTOW), 0.85 kg'da ≈ 10.2 m/s.
10. **Gövde/pod iç yerleşimi** kütle tahmininde bileşen ağırlık merkezleri REF
    konumlarından alınır; kablolama ve VTX yerleşimi gerçek değil, ödenektir.

## 8. Sayıların kaynağı

**Çözücü çıktısı:**
- XFOIL 6.99: profil polarları, cl_max, cl_min, cm0, stall_drop, L/D (§3.1).
- AeroSandbox VLM 4.2.10: VLM doğrulama CLα ve x_np; it2 x_np; yanal türevler
  Cn_beta / Cl_beta / CY_beta (§3.2, §3.5).
- AeroSandbox LiftingLine + NeuralFoil: it2 trim, CLmax, δ_cruise, L/D, stall
  sırası, V_stall (§3.4).

**El hesabı / model tahmini:**
- İtki, akım, güç, endurance (§3.6) — motor sabiti modeli, jenerik Ct/Cp.
- Roll otoritesi pb/2V — şerit teorisi (VLM CLα ile).
- Statik marj / CG — CAD kütle modeli (`A·t_wall·ρ + V·infill·ρ`).
- Spar joiner mukavemeti — el hesabı, SF ≈ 3+.
- Faz A kütle bütçesi (0.789 kg) — bileşen kütleleri + pay.

**Geometriden hesaplanan (çözücü değil):** açıklık, kirişler, alan, süpürme,
kütle, CG, açıklıklar ve tüm Faz E kontrolleri.

## 9. Görseller

Üst görünüm (x aşağı/arkaya):

![FW-1 üst görünüm](render_top.png)

Yan görünüm:

![FW-1 yan görünüm](render_side.png)

İzometrik:

![FW-1 izometrik](render_iso.png)

Alt görünüm (pod ve kapaklar):

![FW-1 alt görünüm](render_bottom.png)
