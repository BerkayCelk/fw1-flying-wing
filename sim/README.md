# FW-1 — FlightGear 2024.1 simülasyon paketi

Bu klasör, FW-1 uçan kanadı FlightGear'da uçurmak için gereken uçak paketini
ve başlatma betiğini içerir. Test edilen sürüm: Flatpak
`org.flightgear.FlightGear` **2024.1.7**.

## Dosyalar

| Yol | İçerik |
| --- | --- |
| `FW1/FW1-set.xml` | Uçak tanımı: FDM bağlantısı, 3B model, görüşler, başlangıç ayarları |
| `FW1/FW1.xml` | JSBSim uçuş modeli (FDM) |
| `FW1/Models/FW1.ac` | CAD'den üretilen 3B model (AC3D, metre) |
| `FW1/Models/FW1.xml` | Model sarmalayıcı: CG ofseti, elevon ve pervane animasyonları |
| `FW1/Input/Joysticks/RadioMaster-Pocket.xml` | RadioMaster Pocket için **örnek** joystick eşlemesi |
| `fly.sh` | FlightGear başlatıcı |
| `tools/export_visual.py` | `cad/FW1.FCStd` → `FW1.ac` dışa aktarma betiği |

## Hızlı başlangıç

```sh
./sim/fly.sh
```

Varsayılan: **EGKL** (Deanland, çim pist), pist **06**, **havada 50 ft AGL**
(116 ft MSL), **25 kt**, **öğlen**. Pencere açılır; `--launcher=0` ile FG başlatıcı ekranı
atlanır.

```sh
./sim/fly.sh --ground                    # pistte park halinde başla
./sim/fly.sh --airport=LTBA --runway=35L # başka meydan/pist
./sim/fly.sh --altitude=200 --vc=30      # 200 ft MSL (~134 ft AGL), 30 kt
./sim/fly.sh --geometry=1280x720         # pencere boyutu
./sim/fly.sh --duration=40 --log=/tmp/fw1.log   # test: 40 sn sonra kapan
./sim/fly.sh --help                      # tüm seçenekler
```

`fly.sh` içinde çalışan komut şudur:

```sh
flatpak run --filesystem=<repo>/sim:ro \
  --command=fgfs org.flightgear.FlightGear \
  --launcher=0 --aircraft=FW1 --fg-aircraft=<repo>/sim ...
```

`--altitude` fit (ft) **MSL** cinsindendir (FG'de 500 → 500 ft MSL
doğrulandı); `--vc` knot. EGKL meydan yüksekliği 66 ft olduğundan
50 ft AGL için 116 ft MSL gerekir (varsayılan). 50 ft ≈ 15 m,
25 kt ≈ 12.9 m/s.

## Görüşler

- **Görüş 0 — Chase View**: kuyruk arkasından takip görüşü; simülasyon bu
  görüşte başlar.
- **Görüş 1 — FW-1 FPV**: burun podundaki kamera; kokpit/panel yoktur.

Klavyeden `v` ile görüşler arasında geçiş yapılır.

## RadioMaster Pocket (EdgeTX) ile kumanda

### EdgeTX ayarı

1. Kumandada FW-1 simülasyonu için **ayrı bir model** oluşturun.
2. USB-C ile bağlayınca **"USB Joystick (HID)"** modunu seçin (şarj modu
   değil). Linux'ta cihaz bir joystick olarak görünür.
3. Modelde **hiçbir mix kullanmayın** (elevon karışımı yok). Kanal sırası
   **AETR**: 1 Aileron, 2 Elevator, 3 Throttle, 4 Rudder.
4. EdgeTX'te çubuk kalibrasyonunu ve nötr/trim ayarlarını yapın.

Gerçek uçakta elevon karışımını alıcı/verici yapar; simülasyonda karışımı
JSBSim FDM yapar. Bu yüzden sim modelinde mix kapalı olmalıdır: aileron ve
elevator kanalları doğrudan FG'ye gider.

### FlightGear'da joystick

- **File → Joystick Configuration** (2024.1) ile cihazı seçin. Bu ekran
  eksen numaralarını ve ham değerleri gösterir; eksen atamasını buradan
  değiştirebilir, ekseni ters çevirebilir (invert) veya kalibre edebilirsiniz.
- Varsayılan eşleme: **eksen 0 = aileron, 1 = elevator (ters), 2 = gaz,
  3 = rudder**. Rudder FW-1'de kullanılmaz.
- `FW1/Input/Joysticks/RadioMaster-Pocket.xml` **örnek/şablon** bir
  eşlemedir; FlightGear bunu kendiliğinden kurmaz. Cihaz adı EdgeTX'te
  görünen adla eşleşirse kullanmak için şu klasöre kopyalayın:

  ```sh
  mkdir -p ~/.var/app/org.flightgear.FlightGear/.fgfs/Input/Joysticks
  cp sim/FW1/Input/Joysticks/RadioMaster-Pocket.xml \
     ~/.var/app/org.flightgear.FlightGear/.fgfs/Input/Joysticks/
  ```

  Cihaz adı farklıysa dosyadaki `<name>` satırlarını buna göre düzenleyin
  veya FG'nin joystick ayar ekranını kullanın. Dosyadaki eşleme bir
  başlangıç noktasıdır; sizin EdgeTX modelinizin kanal sırası farklıysa
  FG ekranından düzeltin.

## Uçuş kontrolleri

- **Sol çubuk**: aileron (yatış) / elevator (yükseliş).
- **Sağ çubuk (dikey)**: gaz. FW-1 tek itici motorludur.
- **Rudder**: kullanılmıyor (dönüşler elevonlarla).
- Simülasyon havada 50 ft AGL / 25 kt başlar; gazı açıp uçuşa devam edin.
- Pisti terk ederken iniş için gazı kesin ve 25 kt civarında yaklaşın
  (gövde üstü iniş).

## Model hakkında

- Model `cad/FW1.FCStd` dosyasından üretilir:

  ```sh
  tools/freecadcmd sim/tools/export_visual.py
  ```

- **119.182 üçgen**: BODY 115.690, ELEVON_L 1.578, ELEVON_R 1.578,
  PROP 336. AC3D, metre birimi; REF grubu (elektronik, pil, motor, PROP_DISC
  vb.) dışa aktarılmaz.
- **Eksenler**: FlightGear model eksenleri x kıç, y sağ, z yukarı; CAD ile
  aynıdır. Ancak **AC3D dosya biçimi Y-up'tır**; FG yükleyici AC3D
  `(x, y, z)` koordinatlarını model eksenine `(x, -z, y)` olarak çevirir.
  Bu nedenle dışa aktarımda köşe noktaları `(x, z, -y)` olarak yazılır
  (`tools/export_visual.py`).
- Model `<offsets>` değerleri JSBSim CG'sine göre verilir:
  `-0.195680, -0.001105, -0.001603 m` (FDM'deki CG noktası).
- Animasyonlar:
  - Elevonlar: `/fdm/jsbsim/fcs/elevon-left-pos-rad` ve
    `.../elevon-right-pos-rad` (radyan; pozitif = kuyruk kenarı aşağı).
  - Pervane: `/engines/engine[0]/rpm` (spin animasyonu, 2 palli itici
    pervane, Ø228.6 mm, x = 305 mm).

## Bilinen durum / sorun giderme

- **İtki modeli**: FlightGear 2024.1'in gömülü JSBSim'i
  `brushless_dc_motor` tipini tanımaz, `electric_engine` ise 0 rpm'de NaN
  üretir. Bu yüzden itki ve motor torku `FW1.xml` içinde
  `<external_reactions>` olarak, gaz ve hıza bağlı tablolarla modellenir.
  Ayrıntı: `results/jsbsim_validation.md` §6 ve §7.
- **İlk açılış / sürüm güncellemesi**: FlightGear temel veri dosyalarını
  indirmek isteyen bir pencere açabilir; indirme bitmeden `fly.sh` uçuşu
  başlatamaz.
- **TerraSync uyarısı**: TerraSync önbelleği eksik olduğu için
  açılışta "Missing shared models" veya "Scenery downloaded via TerraSync
  is not loading correctly" uyarısı çıkabilir. Uyarı penceresini OK/Enter
  ile kapatın; uçuş devam eder. (FW-1 modeli ile ilgili değildir.)
- FG bir hata penceresi açıkken ana döngüyü durdurur; testlerde pencereyi
  kapatmadan log ilerlemez.
