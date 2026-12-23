# FW-1 Montaj Kılavuzu

Bu kılavuz `cad/FW1.FCStd`, `docs/VALIDATION.md` ve `docs/DECISIONS.md` (D13–D28)
sonuçlarına dayanır. Tüm ölçüler mm'dir; x kıç yönünde, y sağa (sancak), z yukarı,
orijin kök hücum kenarı (simetri düzlemi).

## 1. Baskı ayarları

| Malzeme | Parçalar | Nozzle | Duvar | Dolgu | Üst/alt katman | Not |
|---|---|---|---|---|---|---|
| LW-PLA (köpüren) | WING_*, CENTER_*, ELEVON_*, FIN_*, POD_*, HATCH_* | 230–240 °C | 1–2 duvar × 0.45 mm | %0–5 gyroid | Yalnızca birleşim kaburgalarında; diğer yüzeylerde kapalı katman yok | Aktif köpürme için sıcaklığı test baskısıyla doğrula; min duvar 0.45 mm |
| PETG %100 | SPAR_JOINER, MOTOR_MOUNT, MOTOR_PLATE | Üretici profilinde | — | %100 (katı) | — | Yük taşıyan parçalar; köpüren PLA kullanma |

Baskı yönleri (`export/PRINT_TABLE.md`): kanat, orta bölüm ve elevon parçaları
**iç uç yüzüne dik** (açıklık +Z) basılır; `CENTER_*` 315°, `WING_*_S1` 40°,
`S2` 20°, `S3` 245°, `ELEVON_*_1` 0°, `ELEVON_*_2/3` 270° döndürülür. Diğer
parçalar düz: `FIN_*` 0°, `HATCH_F` 0°, `HATCH_R` 315°, `POD_F/POD_R` 45°,
`SPAR_JOINER` 45°, `MOTOR_*` 0°.

Uyarı: `FIN_L`, `FIN_R` ve `MOTOR_MOUNT` STL'lerinde non-manifold bayrağı var
(yüzey kapalı). Dilimleyicide "onar" seçeneğiyle aç; ilk baskıda ölçüyü doğrula.
Tüm parçalar 240 × 240 × 240 mm zarfına sığar (P1S).

## 2. Kanat yarıları (S1 + S2 + S3)

1. Her yarının segmentlerini kuru provayla birleştir; ek yüzlerindeki Ø3.3 pim
   deliklerinin karşılıklı geldiğini doğrula.
2. Birleşim pimlerini (Ø3.0 × 20 mm, her yana 10 mm) CA ile S1–S2 ve S2–S3
   eklerine yapıştır. Her ekte iki pim vardır: 0.12c ve 0.62c.
3. Ana spar borusunu (Ø8 × Ø6, ~710 mm) segmentlerin Ø8.3 tünellerine geçir;
   boruyu segmentler yapıştırılırken **içeri sür** (tünel uçta kördür, sonradan
   takılamaz). Borunun kanat kökünden dışarı taşan kısmı joiner yuvasına girecek
   paydır (~52 mm).
4. Segment eklerini epoksi ile yapıştır ve boruyu ek yerlerinde epoksile.
   Boru uçta açıklık ucu −40 mm'de biter; boruyu zorlamayın.
5. Ek yerlerinde 1.6 mm birleşim kaburgası vardır; taşan epoksiyi bu yüzeyden
   temizle. Kanat yarısı bükülmeden düz olmalı (dihedral 0°).
6. Sağ ve sol yarıyı aynı şekilde üret (parçalar aynadır; L/R karıştırma).

## 3. Elevonlar

1. Elevon parçalarını (1–2–3) Ø2.0 × ~516 mm karbon çubuk üzerine diz; çubuk
   x/c 0.775 hattındaki Ø2.3 tüneldedir. Parçalar uç uca yapıştırılır.
2. Çubuğu tünellere CA ile yapıştır; üç parçanın hücum yüzleri tek bir hat
   oluşturacak şekilde hizala (çubuk hizalar).
3. **Pah alt taraftadır** (30° V-pah, menteşe hattında sıfır kalınlık). Üst yüzey
   düzdür ve kanat üst yüzeyiyle aynı hizaya gelir.
4. Menteşe: kanat üst yüzeyi ile elevon üst yüzeyini **tek parça bant** ile
   birleştir (Blenderm veya cam elyaf bant, ~487 mm). 1.0 mm menteşe boşluğu
   korunmalı; bant gergin ve hava kabarcıksız olmalı.
5. Serbest hareketi kontrol et: **±25°** engelsiz olmalı (CAD kinematiği −25…+25°
   aralığında çarpışmasız doğrulandı; en kötü durum 0.0004 mm³).
6. Elevon kornası, elevon alt yüzeyinde menteşenin 8 mm altında, elevon kirişinin
   %40'ındadır (Ø2 delik). Kornayı CA ile yapıştır.

## 4. Servolar

1. Servo yuvası kanat alt yüzünde açıktır; EMAX ES08MA II yassı (11.5 mm kalınlık
   yönünde) yatar. Gövde merkezi yerel kirişin %50'sinde, istasyon y = 245 mm.
2. Servoyu yuvaya yerleştir; çıkış mili **iç uçtan itibaren gövde boyunun 1/4'ü**
   konumundadır (CAD varsayımı — gerçek servo ile ölçerek doğrula, mil menteşenin
   51.4 mm önünde olmalı). Tab genişliği/kalınlığı da CAD'de varsayımdır
   (6.0 / 1.5 mm); gerçek servo farklıysa yuvayı baskıdan önce kontrol et.
3. Servoyu nötrde sabitle, kornayı tak. İtki çubuğunu (Ø1.2 çelik + clevis) servo
   kornasından elevon kornasına göre kes ve bağla; uzunluk montajda ölçülür.
4. Servo kablosunu Ø6 kanaldan kök yüzüne, oradan orta bölümdeki kanaldan
   (x=150, y=25'te kör uç) aşağı, ESC bölmesine geçir.
5. Her iki kanatta aynı işlemi yap; korna yönlerini aynalı monte et.

## 5. Finler

1. Her fin için iki Ø2.0 × 20 mm pim kullanılır (0.25c ve 0.35c). Pimler fin
   içine 10 mm, `WING_*_S3` içine 10 mm girer.
2. Pim deliklerini (Ø2.3) temizle, pimleri CA ile fine yapıştır.
3. Fin kökünü kanat ucu üst yüzeyine oturt (kök yüzü kanat yüzeyine uyumlu
   kesilmiştir); kök kaburgasını CA/epoksi ile yapıştır. Fin düşeydir, cant yok.
4. Fin ile elevon arasında 32.1 mm boşluk vardır; elevon tam sapmada bile
   fin temas etmez.

## 6. Orta bölüm

1. `SPAR_JOINER` (PETG, %100) parçasını `CENTER_R` içindeki cebe epoksi ile
   yerleştir; cepte 0.3 mm boşluk vardır. V-şekilli iki bacak, iki kanat yarısının
   spar hattıyla eş eksenli olmalı.
2. `CENTER_L` ve `CENTER_R` parçalarını simetri düzleminde birleştirip epoksi ile
   yapıştır; joiner iki yarının arasında kalır.
3. GPS'i (Matek M10Q-5883) orta bölümün önündeki cebe, alt taraftaki gövde
   bölmesinden ulaşarak yerleştir (x 12…32, kalın bölge). Kablo kanalını kullan.
4. Servo kabloları kanat kök yüzünden orta bölüme girer; kanalın kör ucu
   x=150, y=25'tedir ve buradan gövde ESC bölmesine düşer. Kabloyu geçir,
   sıkışma olmadığını kontrol et (kanal min et kalınlığı 4.85 / 5.39 mm).
5. M3 ısı gömme insert'leri kanat yarılarının kök kaburgasına takılır (2 adet);
   merkez kök kaburgasındaki Ø3.4 geçiş deliğinden geçen naylon cıvata bunlara girer.

## 7. Gövde (pod)

1. `POD_F` ve `POD_R` parçalarını x=100'de alın alına yapıştır (epoksi).
2. Gövdeyi orta bölümün alt yüzeyine yapıştır (x −70…250, genişlik 58 mm, alt
   yüzey z=−37).
3. Alt kapaklar `HATCH_F` / `HATCH_R` olarak ayrıdır. Her kapağa 2 adet M3 ısı
   gömme insert (Ø4.0 × 6 mm) tak: kapak üst yüzündeki Ø9 boss'lara. Toplam
   4 insert (koordinatlar (−48.5, 0), (20, 22), (110, 23), (205, 23)).
   Mıknatıs **kullanılmaz**.
4. ESC'yi (Skywalker 30A) bataryanın yanına, 8 mm kenarı üzerine yerleştir
   (x 130…190, y = +25 tarafı). Soğutma için gövde duvarına yakın olsun.
5. FC'yi (Matek F405-WTE) gövdenin önüne (x −42…2) 25 mm M2 deseniyle monte et.
6. Kamerayı (Caddx Ratel 2) gövde burnundaki 19 × 19 mm açıklığa, 15° yukarı
   açıyla tak; odağı ve açıyı yerde test et.
7. Batarya kayışını (cırt cırt) tepsiye yerleştir.

## 8. Motor

1. Motoru önce **tezgahta** `MOTOR_PLATE` üzerine bağla: plakadaki radyal
   yarıklar Ø16–Ø19 mm arasındadır ve M3 vidalarla 4 noktadan tutar
   (X2212 V3 için resmî desen yok; yarıklar iki deseni de karşılar).
2. Motor + plaka grubunu `MOTOR_MOUNT` üzerine 4 × M3 vida ile, r=18 mm'deki
   ısı gömme insert'lere bağla. Vida başları motorun yanından erişilebilir olmalı.
3. Montajı orta bölümün kıçına, gövde kuyusundan geçen 2 × M3 × 30 cıvata ve
   somunla bağla (sele bağlantısı, x=242). **M3 × 30 kullan**: CAD'deki M3 × 35
   referans cıvata 4.4 mm dışarı taşar.
4. Pervane adaptörünü 3.175 mm mile tak; pervaneyi (9×6E pusher) en son, motor
   testinden sonra bağla. Pervane düzlemi x=305; en yakın baskı parçasına
   mesafe 20.46 mm (gereksinim ≥ 15 mm).

## 9. Kanatların takılması

1. Kanat yarısını spar borusuyla `SPAR_JOINER` yuvasına (55 mm soket) kaydır.
   Boru elle kaymalı, zorlanmamalı.
2. Ø4 × 40 mm hücum önleme pimini kök arayüzüne yerleştir (her yana 20 mm).
3. M3 naylon cıvatayı merkez kök kaburgasından kanat kökündeki insert'e (0.45c)
   tak. Sıkma torku düşük tutulmalı (naylon cıvata).
4. İki yarının hücum hattının düz olduğunu ve elevonların serbest kaldığını
   kontrol et.

## 10. Batarya ve CG ayarı

Batarya tepsisi kullanılabilir aralık **x 99…179 mm**; nominal x = 159 mm
(3S 2200 mAh, 108 × 35 × 26 mm zarf). Ölçülen/kabul edilen değerler
(`docs/VALIDATION.md`, toplam 902 g):

| Batarya x [mm] | CG x [mm] | Statik marj [%] |
|---|---|---|
| 139 | 184.87 | 9.05 |
| 159 | 188.69 | 7.07 |
| 179 | 192.50 | 5.09 |

- İlk uçuş için **SM ≈ %8** hedefle: batarya x ≈ **150 mm**, CG x ≈ **186.9 mm**.
- CG noktasını kanadın alt yüzüne, kök hücum kenarından **~187 mm** geride
  işaretle (simetri düzleminde, her iki yarıda aynı hizada).
- Tartıyla doğrula: parmakla 187 mm noktasından dengede olmalı; bataryayı
  kaydırarak ince ayar yap. SM %5'in altına inme (kuyruk ağır).
- MAC 192.6 mm, x_np (VLM) 202.3 mm.

## 11. Kontrol yüzeyi hareketleri

| Eksen | Hareket | Expo |
|---|---|---|
| Pitch | Elevon yukarı **+20°**, aşağı **−15°** | %30 |
| Roll | Diferansiyel **±15°** | %30 |
| Ortak limit | Kombine sapma en çok 25° | — |

- Yönleri yerde doğrula: verici sağa → sağ elevon yukarı (roll sağa); verici
  çek → iki elevon yukarı (burun yukarı).
- Servo kollarını nötrde ayarla; trim payı için ±5° bırak.
- Mekanik sınırı ±25°'de tut (CAD kinematiği bu aralıkta temiz).

## 12. Uçuş öncesi kontroller

1. **Wattmetre tezgâh testi ZORUNLU**: motor + pervane ile akım, gerilim ve itki
   ölç. `analysis/results/propulsion.md` sayıları **tahmindir** (üretici itki
   tablosu yok); 9×6E için nominal 11.1 V'ta ~15.8 A / 176 W / 7.8 N beklenir.
   ESC 30 A, motor sürekli 26 A sınırıdır.
2. **ESC freni AÇIK** (pusher, elle fırlatma güvenliği): gaz kesildiğinde pervane
   katlanır/durur, inişte hasar riski azalır.
3. Menzil testi (ELRS) ve failsafe: alıcı kesildiğinde motor durmalı, elevonlar
   nötre dönmeli.
4. Tüm vidaları, insert'leri, menteşe bandını ve itki çubuklarını kontrol et.
5. CG'yi tekrar ölç; batarya kayışının sıkı olduğundan emin ol.
6. Ağırlık: hedef 902 g; MTOW tasarımı 1.0 kg.

## 13. İlk uçuş notları

- Elle fırlatma: **tam gaz**, hafif burun yukarı (~10–15°), kanatlar düz.
  Fırlatmadan sonra gazı koru, hızlanınca tırman.
- İlk uçuşta yüksek irtifa ve geniş alan seç; düşük hızda stall davranışını
  tanı (kök önce stall olur, y/s ≈ 0.24).
- Trim: pitch trim ile düz uçuşu ayarla; roll trimde kanat düşüklüğünü gider.
- İniş: gaz kes, süzülerek yaklaş, kanatlar düz, hafif burun yukarı; karın
  inişi (tekerlek yok).
- İlk uçuştan sonra CG'yi ve trimleri kaydet; gerekirse batarya konumunu
  %5–8 SM bandında kaydır.
