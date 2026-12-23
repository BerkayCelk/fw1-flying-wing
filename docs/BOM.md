# FW-1 Malzeme Listesi (BOM)

Kaynaklar: `export/PRINT_TABLE.md` (baskı parçaları, kütleler), `docs/VALIDATION.md`
(karbon uzunlukları, toplam kütle/CG), `params.yaml` (`components`), `docs/DECISIONS.md`.
Tüm kütleler gram, uzunluklar mm'dir. Kütle tahmini `params.cad.print_settings`
ile yapılmıştır (katı hacim × yoğunluk **değil**): `m = A·t_wall_eff·ρ + V·infill·ρ`.

## 1. Basılan parçalar (23 adet, toplam 432.98 g)

| Parça | Malzeme | Adet | Kütle [g] | Not |
|---|---|---|---|---|
| CENTER_L | LW-PLA | 1 | 18.60 | orta bölüm, sol |
| CENTER_R | LW-PLA | 1 | 18.60 | orta bölüm, sağ |
| WING_L_S1 | LW-PLA | 1 | 47.46 | dış kanat, kök segmenti |
| WING_L_S2 | LW-PLA | 1 | 32.39 | dış kanat, orta segment |
| WING_L_S3 | LW-PLA | 1 | 24.76 | dış kanat, uç segmenti (fin pinleri burada) |
| WING_R_S1 | LW-PLA | 1 | 47.46 | ayna |
| WING_R_S2 | LW-PLA | 1 | 32.39 | ayna |
| WING_R_S3 | LW-PLA | 1 | 24.76 | ayna |
| ELEVON_L_1 | LW-PLA | 1 | 4.23 | elevon, iç parça |
| ELEVON_L_2 | LW-PLA | 1 | 7.84 | elevon, orta parça |
| ELEVON_L_3 | LW-PLA | 1 | 5.23 | elevon, dış parça |
| ELEVON_R_1 | LW-PLA | 1 | 4.23 | ayna |
| ELEVON_R_2 | LW-PLA | 1 | 7.84 | ayna |
| ELEVON_R_3 | LW-PLA | 1 | 5.23 | ayna |
| FIN_L | LW-PLA | 1 | 11.57 | kanat ucu dikey yüzeyi |
| FIN_R | LW-PLA | 1 | 11.57 | ayna |
| POD_F | LW-PLA | 1 | 20.08 | gövde ön (x −70…100) |
| POD_R | LW-PLA | 1 | 19.53 | gövde arka (x 100…250) |
| HATCH_F | LW-PLA | 1 | 3.08 | alt kapak, ön |
| HATCH_R | LW-PLA | 1 | 6.65 | alt kapak, arka |
| SPAR_JOINER | PETG %100 | 1 | 52.79 | V-şekilli kanat birleştirici |
| MOTOR_MOUNT | PETG %100 | 1 | 18.18 | sabit ateş duvarı + askı |
| MOTOR_PLATE | PETG %100 | 1 | 8.51 | sökülebilir motor plakası |
| **Toplam** | | **23** | **432.98** | |

Baskı yönleri `export/PRINT_TABLE.md` içindedir (kanat/orta/elevon parçaları iç uç
yüzüne dik, diğerleri düz). `FIN_L`, `FIN_R` ve `MOTOR_MOUNT` STL'lerinde
non-manifold bayrağı vardır (kapalı yüzey; dilimleyicide onarım gerekebilir).

## 2. Satın alınan bileşenler

Modeller ve kütleler `params.yaml` → `components` (üretici/datasheet değerleri).

| Bileşen | Model | Adet | Kütle [g] | Not |
|---|---|---|---|---|
| Motor | SunnySky X2212 V3 980KV (kısa mil) | 1 | 57 | Ø27.5 × 32.5, mil Ø3.175; resmî itki tablosu yok |
| ESC | Hobbywing Skywalker 30A V2 (30205351) | 1 | 33 | 60 × 25 × 8, BEC 5 V 3 A lineer |
| Servo | EMAX ES08MA II | 2 | 12 (her biri) | 23.0 × 11.5 × 24.0, 6 V'da 2.0 kg·cm |
| Uçuş kontrolcüsü | Matek F405-WTE (entegre ELRS RX) | 1 | 22 | 44 × 29 × 12.7, 25 mm M2 montaj |
| GPS | Matek M10Q-5883 | 1 | 8 | 20 × 20 × 12.4 |
| FPV kamera | Caddx Ratel 2 (micro) | 1 | 5.9 | 19 × 19 × 20 |
| Batarya | Gens ace 3S 2200 mAh 25C (G-Tech) | 1 | 172 | 108 × 34 × 22 (en çok 108 × 35 × 26), 24.4 Wh |
| VTX + anten | **model seçilmedi** | 1 | 10 (ödenek) | 10 g bütçe kalemi; model ve boyut bilinmiyor |
| Pervane + adaptör | 9×6E pusher (veya katlanır 9×6) | 1 | 20 (ödenek) | Ø228.6; 3.175 mm mil adaptörü |

Not: VTX modeli henüz seçilmediği için boyutu, montaj delikleri ve gerçek kütlesi
**bilinmiyor**; BOM'daki 10 g yalnızca bütçe ödeneğidir.

## 3. Karbon (CF) parçalar

Uzunluklar `docs/VALIDATION.md` içindeki REF cisimlerin hacminden hesaplandı
(kesit alanı × uzunluk). Uçlarında yapıştırma payı yoktur; kesim boyu verilmiştir.

| Parça | Kesit | Adet | Kesim boyu [mm] | Kullanım | Kütle [g] |
|---|---|---|---|---|---|
| Ana spar borusu | Ø8 × Ø6 | 2 | ~710 | her kanat yarısı, SPAR_JOINER yuvasına girer | 2 × 24.20 |
| Kök hücum önleme pimi | Ø4 | 2 | 40 | merkez/kanat arayüzü, her yana 20 mm | 2 × 0.78 |
| Elevon çubuğu | Ø2.0 | 2 | ~516 | 3 elevon parçasını taşır, yapıştırılır | 2 × 2.51 |
| Fin pimi | Ø2.0 | 4 | 20 | her finde 2 adet, 10 mm fin + 10 mm kanat | 4 × 0.10 |
| Segment birleşim pimi | Ø3.0 | 8 | 20 | S1–S2 ve S2–S3 ek yerleri, 2 pim × 2 ek × 2 yarı | 8 × 0.22 |
| **Toplam karbon** | | | | | **57.1** |

Not: `docs/AGENT_BRIEF.md` birleşim pimlerini Ø2 olarak anar; CAD'de ve
`params.yaml` içinde (`cad.joint_pin_d_mm`) bu pimler **Ø3.0 × 20 mm**'dir
(yuva Ø3.3). Bu liste CAD'i esas alır (bkz. rapor: çelişki notu).

## 4. Hırdavat

| Parça | Adet | Not |
|---|---|---|
| M3 naylon cıvata | 2 | kanat yarısı başına 1; merkez kök kaburgasından kanat kökü insert'ine (0.45c) |
| M3 ısı gömme insert (Ø4.0 × 6 mm) | 10 | kanat kökü 2 + motor duvarı 4 (r=18) + kapak kelebek vidası 4 |
| M3 naylon kelebek vida | 4 | alt kapaklar (2 kapak × 2); koordinatlar (−48.5, 0), (20, 22), (110, 23), (205, 23) |
| M3 × 30 cıvata + somun | 2 | sele bağlantısı (x=242, POD_R içinden geçer, somun cebine) |
| M3 vida (motor plakası) | 4 | MOTOR_PLATE → MOTOR_MOUNT, r=18 insert'lere |
| Motor vidaları | motor kiti ile | X2212 kitindeki M3 vidalar; adet/boy kaynaklarda yok |
| Ø6 × 3 mıknatıs | 0 | **kullanılmıyor** — alt kapaklar kelebek vidayla tutulur |
| Menteşe bandı | ~1.0 m | 2 × ~487 mm (elevon açıklığı); Blenderm veya cam elyaf bant |
| İtki çubuğu Ø1.2 çelik + clevis | 2 | servo kornası → elevon kornası; boy montajda ölçülür (CAD'de modellenmedi) |
| CA / epoksi | — | CA: elevon/segment ekleri ve pimler; epoksi: spar borusu ve joiner yuvası |
| Cırt cırt (velcro) batarya kayışı | 1 | batarya tepsisinde |
| Pervane adaptörü | 1 | 3.175 mm mil için |

**Sele cıvatası notu:** CAD'deki REF cıvata M3 × 35'tir ve 4.4 mm dışarı taşar;
bu nedenle **M3 × 30** kullanılmalıdır (somun cebi buna göre).

## 5. Toplam kütle tahmini

`docs/VALIDATION.md` (D27/D28 sonrası son denetim):

| Grup | Kütle [g] |
|---|---|
| Basılan parçalar | 433.0 |
| Karbon boru/çubuklar | 57.1 |
| Elektronik (batarya dahil) | 321.9 |
| Ödenekler (kablo, bağlantı, VTX, pervane, yapıştırıcı) | 90.0 |
| **Toplam** | **902.0** (VALIDATION: 902.01 g) |

Toplam CG: **x = 188.69 mm** (kök hücum kenarından), nominal batarya konumu
x = 159 mm'de statik marj **%7.07** (hedef %6; bant %5–8).
