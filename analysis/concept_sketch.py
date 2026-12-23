#!/usr/bin/env python3
"""FW-1 olcekli konsept cizimi (matplotlib, CAD degil).

Cikti: docs/concept_sketch.png

Geometri gorev tanimindan gelir (params.yaml geometry hala TBD); bilesen
olculeri ve kutleleri params.yaml "components" bolumunden okunur.
"""
from pathlib import Path

import numpy as np
import yaml
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from scipy.interpolate import PchipInterpolator

BASE = Path(__file__).resolve().parents[1]
PARAMS = yaml.safe_load((BASE / "params.yaml").read_text(encoding="utf-8"))
COMP = PARAMS["components"]

# --- gorevde verilen konsept geometrisi (mm) ---------------------------------
SPAN = 1300.0
SEMI = SPAN / 2.0
C_ROOT = 250.0
C_TIP = 150.0
SWEEP_DEG = 26.0
TAN_SWEEP = np.tan(np.radians(SWEEP_DEG))

BAT_X0, BAT_X1 = 1.0, 109.0          # batarya x araligi (merkez 55)
CAM_X0, CAM_X1 = -100.0, -80.0       # FPV kamera x araligi
POD_X0, POD_X1 = -110.0, 150.0       # burun podu x araligi
PROP_X = 295.0
PROP_R = 9.0 * 25.4 / 2.0            # 9 inc = 228.6 mm cap

# --- params.yaml bilesenleri -------------------------------------------------
bat = COMP["battery"]
BAT_L, BAT_W, BAT_H = [float(v) for v in bat["dims_max_mm"][:3]]        # 108, 35, 26

cam = COMP["fpv_camera"]
CAM_W, CAM_H, CAM_L = [float(v) for v in cam["dims_mm"][:3]]            # 19, 19, 20

fc = COMP["fc"]
FC_L, FC_W, FC_H = [float(v) for v in fc["dims_mm"][:3]]                # 44, 29, 12.7

gps = COMP["gps"]
GPS_L, GPS_W, GPS_H = [float(v) for v in gps["dims_mm"][:3]]            # 20, 20, 12.4

esc = COMP["esc"]
ESC_L, ESC_W, ESC_H = [float(v) for v in esc["dims_mm"][:3]]            # 60, 25, 8

servo = COMP["servo"]
SERVO_L, SERVO_W, SERVO_H = [float(v) for v in servo["body_mm"][:3]]    # 23, 11.5, 24

motor = COMP["motor"]
MOTOR_DIA = float(motor["dia_mm"])                                      # 27.5
MOTOR_LEN = float(motor["len_mm"])                                      # 32.5
MOTOR_X0 = C_ROOT + 5.0                                                 # 255
MOTOR_X1 = MOTOR_X0 + MOTOR_LEN                                         # 287.5

CAM_XC = 0.5 * (CAM_X0 + CAM_X1)
FC_XC = 0.35 * C_ROOT                                                   # 87.5
FC_X0 = FC_XC - FC_L / 2.0
GPS_XC = 140.0
GPS_X0 = GPS_XC - GPS_L / 2.0
ESC_XC = 190.0
ESC_X0 = ESC_XC - ESC_L / 2.0
SERVO_Y = 0.35 * SEMI                                                   # 227.5

# --- kanat geometrisi --------------------------------------------------------
def x_le(y):
    return np.abs(y) * TAN_SWEEP


def chord(y):
    return C_ROOT + (C_TIP - C_ROOT) * np.abs(y) / SEMI


def x_te(y):
    return x_le(y) + chord(y)


def spar_x(y):
    return x_le(y) + 0.30 * chord(y)


def servo_x(y):
    return x_le(y) + 0.60 * chord(y)


# --- kok profili s5010 -------------------------------------------------------
dat = np.loadtxt(BASE / "analysis/airfoils/s5010.dat", skiprows=1)
xdat = dat[:, 0]
ydat = dat[:, 1]
ile = int(np.argmin(xdat))
upper_x, upper_y = xdat[: ile + 1], ydat[: ile + 1]
lower_x, lower_y = xdat[ile:], ydat[ile:]


def make_curve(xs, zs):
    xs = np.asarray(xs, dtype=float)
    zs = np.asarray(zs, dtype=float)
    order = np.argsort(xs)
    xs, zs = xs[order], zs[order]
    ux, inv = np.unique(xs, return_inverse=True)
    if len(ux) != len(xs):
        zs = np.array([zs[inv == i].mean() for i in range(len(ux))])
    return PchipInterpolator(ux, zs)


upper_interp = make_curve(upper_x, upper_y)
lower_interp = make_curve(lower_x, lower_y)


def upper_z(x):
    return upper_interp(np.clip(np.asarray(x, dtype=float) / C_ROOT, 0.0, 1.0)) * C_ROOT


def lower_z(x):
    return lower_interp(np.clip(np.asarray(x, dtype=float) / C_ROOT, 0.0, 1.0)) * C_ROOT


def camber_z(x):
    return 0.5 * (upper_z(x) + lower_z(x))


# --- burun podu yan konturu (batarya + kamera + FC + GPS'i sarar) -----------
pod_x = np.array([-104, -100, -95, -80, -60, -40, -20, 0, 20, 40,
                  55, 60, 65, 72, 90, 108, 120, 130, 140, 150], dtype=float)
pod_zu = np.array([9.0, 12.5, 13.0, 13.0, 13.5, 14.5, 16.0, 18.5, 20.5, 23.0,
                   28.0, 32.0, 33.5, 34.5, 34.5, 34.0, 27.0, 18.0, 13.5,
                   float(upper_z(POD_X1))])
pod_zl = np.array([-9.0, -12.5, -13.0, -13.0, -13.5, -14.0, -15.0, -15.5, -15.0,
                   -13.5, -12.0, -10.5, -9.8, -9.3, -9.2, -8.3, -7.2, -6.0,
                   -4.9, float(lower_z(POD_X1))])
pod_up = PchipInterpolator(pod_x, pod_zu)
pod_lo = PchipInterpolator(pod_x, pod_zl)

xp = np.linspace(-104.0, POD_X1, 600)
pod_up_z = pod_up(xp)
pod_lo_z = pod_lo(xp)
theta_cap = np.linspace(np.pi / 2.0, 3.0 * np.pi / 2.0, 100)
cap_x = -104.0 + 6.0 * np.cos(theta_cap)
cap_z = 9.0 * np.sin(theta_cap)

# --- renkler ----------------------------------------------------------------
C_WING = "#f2f2f2"
C_EDGE = "#333333"
C_ELEV = "#f6c28b"
C_ELEV_EDGE = "#8a4b08"
C_POD = "#1f77b4"
C_BAT = "#d9edf7"
C_BAT_EDGE = "#1f77b4"
C_FC = "#c7e9c0"
C_FC_EDGE = "#2e7d32"
C_CAM = "#fde0dd"
C_CAM_EDGE = "#c51b8a"
C_GPS = "#fff7bc"
C_GPS_EDGE = "#b8860b"
C_ESC = "#e5d8f0"
C_ESC_EDGE = "#6a3d9a"
C_MOTOR = "#d9d9d9"
C_SERVO = "#ffeda0"
C_SERVO_EDGE = "#a6761d"
C_CG = "#d62728"
C_NP = "#1f77b4"
C_FIN = "#08306b"
C_SPAR = "#4d4d4d"

# --- sekil / eksenler -------------------------------------------------------
FIG_W, FIG_H = 16.0, 10.0
fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor="white")

# veri araliklari
X_LO, X_HI = -170.0, 490.0       # x (mm) - top view (tip TE ~467 mm)
SIDE_X_LO, SIDE_X_HI = -170.0, 340.0  # x (mm) - side view
Y_LO, Y_HI = -720.0, 720.0       # y (mm) - ust gorunum yatay
Z_LO, Z_HI = -135.0, 135.0       # z (mm) - yan gorunum

# ust gorunum: genisligi sayfaya sigdirmak icin yatay eksen y, dusey eksen x
TOP_W_FRAC = 0.80
top_w_in = FIG_W * TOP_W_FRAC
top_h_in = top_w_in * (X_HI - X_LO) / (Y_HI - Y_LO)
top_h_frac = top_h_in / FIG_H
top_bottom = 0.36
ax_top = fig.add_axes([0.03, top_bottom, TOP_W_FRAC, top_h_frac])
ax_top.set_xlim(Y_LO, Y_HI)
ax_top.set_ylim(X_HI, X_LO)          # x arkaya dogru asagi
ax_top.set_aspect("equal", adjustable="box")
ax_top.set_xlabel("y (mm, sağ yarı +)")
ax_top.set_ylabel("x (mm, arkaya; aşağı = artan x)")
ax_top.set_title("Üstten görünüm — açıklık 1300 mm, kök kirişi 250 mm, uç kirişi 150 mm, ok açısı 26°",
                 fontsize=10.5, pad=5)
ax_top.grid(True, color="0.88", linewidth=0.6)
ax_top.tick_params(labelsize=8)

# yan gorunum: ust gorunumle ayni mm olcegi
scale_in_per_mm = top_w_in / (Y_HI - Y_LO)
side_w_in = (SIDE_X_HI - SIDE_X_LO) * scale_in_per_mm
side_h_in = (Z_HI - Z_LO) * scale_in_per_mm
side_w_frac = side_w_in / FIG_W
side_h_frac = side_h_in / FIG_H
side_left = 0.5 - side_w_frac / 2.0
side_bottom = 0.055
ax_side = fig.add_axes([side_left, side_bottom, side_w_frac, side_h_frac])
ax_side.set_xlim(SIDE_X_LO, SIDE_X_HI)
ax_side.set_ylim(Z_LO, Z_HI)
ax_side.set_aspect("equal", adjustable="box")
ax_side.set_xlabel("x (mm, arkaya)")
ax_side.set_ylabel("z (mm, yukarı)")
ax_side.set_title("Yandan görünüm — kök profili s5010, kiriş 250 mm (aynı ölçek)",
                  fontsize=10.5, pad=6)
ax_side.grid(True, color="0.88", linewidth=0.6)
ax_side.tick_params(labelsize=8)

fig.suptitle("FW-1 konsept çizimi — ölçekli ön tahmin (Phase B öncesi, kesin değil)",
             fontsize=15, y=0.992)

# --- UST GORUNUM ------------------------------------------------------------
def top_plot(y, x, **kw):
    return ax_top.plot(y, x, **kw)


# kanat planformu
y_plan = np.array([0.0, SEMI, SEMI, 0.0, -SEMI, -SEMI, 0.0])
x_plan = np.array([0.0, x_le(SEMI), x_te(SEMI), C_ROOT, x_te(SEMI), x_le(SEMI), 0.0])
ax_top.add_patch(Polygon(np.column_stack([y_plan, x_plan]), closed=True,
                         facecolor=C_WING, edgecolor=C_EDGE, linewidth=1.3, zorder=1))

# elevonlar: y = 0.25..0.95 yari aciklik, yerel kirisin arka %25'i
y_ev0, y_ev1 = 0.25 * SEMI, 0.95 * SEMI


def elevon_polygon(sign):
    ys = np.array([sign * y_ev0, sign * y_ev1, sign * y_ev1, sign * y_ev0])
    xs = np.array([x_le(y_ev0) + 0.75 * chord(y_ev0),
                   x_le(y_ev1) + 0.75 * chord(y_ev1),
                   x_te(y_ev1), x_te(y_ev0)])
    return np.column_stack([ys, xs])


for s in (-1, 1):
    ax_top.add_patch(Polygon(elevon_polygon(s), closed=True, facecolor=C_ELEV,
                             edgecolor=C_ELEV_EDGE, linewidth=1.0, hatch="////",
                             zorder=4))
ax_top.text(400.0, 360.0, "elevon", fontsize=8, rotation=90, ha="center", va="center",
            zorder=30, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))

# karbon spar (yerel kirisin %30'u)
yy = np.linspace(0.0, SEMI, 250)
xx = spar_x(yy)
top_plot(yy, xx, linestyle="--", color=C_SPAR, linewidth=1.3, zorder=5)
top_plot(-yy, xx, linestyle="--", color=C_SPAR, linewidth=1.3, zorder=5)
ax_top.text(-500.0, 300.0, "karbon spar Ø8", fontsize=8, rotation=90, ha="center",
            va="center", zorder=30,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))

# uctaki finler (kiris boyunca kisa kalin cizgi)
for s in (-1, 1):
    top_plot([s * SEMI, s * SEMI], [x_le(SEMI), x_te(SEMI)], color=C_FIN,
             linewidth=7, solid_capstyle="butt", zorder=6)
ax_top.annotate("fin (boyut TBD)", xy=(SEMI, 450.0), xytext=(675.0, 400.0),
                fontsize=8, ha="center", va="center", rotation=90,
                arrowprops=dict(arrowstyle="-", lw=0.8, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)

# burun podu ust konturu: x -110..150, genislik 50 mm, yuvarlak burun
side_x_pod = np.linspace(POD_X1, -85.0, 80)
theta_nose = np.linspace(np.pi / 2.0, 3.0 * np.pi / 2.0, 100)
pod_top_y = np.r_[np.full(side_x_pod.shape, 25.0),
                  25.0 * np.sin(theta_nose),
                  np.full(side_x_pod.shape, -25.0), 25.0]
pod_top_x = np.r_[side_x_pod,
                  -85.0 + 25.0 * np.cos(theta_nose),
                  np.linspace(-85.0, POD_X1, side_x_pod.size), POD_X1]
top_plot(pod_top_y, pod_top_x, color=C_POD, linewidth=1.7, zorder=7)

# bilesenler (ust gorunum)
ax_top.add_patch(Rectangle((-BAT_W / 2.0, BAT_X0), BAT_W, BAT_L, facecolor=C_BAT,
                           edgecolor=C_BAT_EDGE, linewidth=1.2, zorder=8))
ax_top.text(0.0, 20.0, "batarya", fontsize=7.5, ha="center", va="center", zorder=25)

ax_top.add_patch(Rectangle((-CAM_W / 2.0, CAM_X0), CAM_W, CAM_L, facecolor=C_CAM,
                           edgecolor=C_CAM_EDGE, linewidth=1.2, zorder=9))
ax_top.add_patch(Rectangle((-FC_W / 2.0, FC_X0), FC_W, FC_L, facecolor=C_FC,
                           edgecolor=C_FC_EDGE, linewidth=1.0, zorder=10, alpha=0.95))
ax_top.text(0.0, FC_XC, "FC", fontsize=7.5, ha="center", va="center", zorder=25)
ax_top.add_patch(Rectangle((-GPS_W / 2.0, GPS_X0), GPS_W, GPS_L, facecolor=C_GPS,
                           edgecolor=C_GPS_EDGE, linewidth=1.1, zorder=9))
ax_top.text(0.0, GPS_XC, "GPS", fontsize=7, ha="center", va="center", zorder=25)
ax_top.add_patch(Rectangle((-ESC_W / 2.0, ESC_X0), ESC_W, ESC_L, facecolor=C_ESC,
                           edgecolor=C_ESC_EDGE, linewidth=1.1, zorder=9))
ax_top.text(0.0, ESC_XC, "ESC", fontsize=7, ha="center", va="center", zorder=25)
ax_top.add_patch(Rectangle((-MOTOR_DIA / 2.0, MOTOR_X0), MOTOR_DIA, MOTOR_LEN,
                           facecolor=C_MOTOR, edgecolor=C_EDGE, linewidth=1.1, zorder=9))

sv_x = servo_x(SERVO_Y)
for s in (-1, 1):
    ax_top.add_patch(Rectangle((s * SERVO_Y - SERVO_W / 2.0, sv_x - SERVO_L / 2.0),
                               SERVO_W, SERVO_L, facecolor=C_SERVO,
                               edgecolor=C_SERVO_EDGE, linewidth=1.0, zorder=9))

# pervane diski: y = +-114.3 mm, x = 295
top_plot([-PROP_R, PROP_R], [PROP_X, PROP_X], color="0.35", linewidth=1.6, zorder=8)

# bilesen etiketleri (ust gorunum)
ax_top.annotate("FPV kamera\n19×19×20 mm", xy=(0.0, CAM_XC), xytext=(90.0, -130.0),
                fontsize=7.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)
ax_top.annotate("motor Ø27.5×32.5 mm", xy=(0.0, 0.5 * (MOTOR_X0 + MOTOR_X1)),
                xytext=(70.0, 370.0), fontsize=7.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)
ax_top.annotate("servo (2×)\n23×11.5 mm", xy=(SERVO_Y, sv_x), xytext=(350.0, 240.0),
                fontsize=7.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)
ax_top.annotate("burun podu\n(genişlik 50 mm)", xy=(0.0, -70.0), xytext=(-120.0, -150.0),
                fontsize=7.5, ha="right", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)
ax_top.annotate("pervane 9 inç\n(Ø228.6 mm)", xy=(PROP_R, PROP_X), xytext=(150.0, 420.0),
                fontsize=7.5, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                zorder=30)

# batarya kaydirma oku: +-20 mm (x = 35..75)
ax_top.annotate("", xy=(0.0, 75.0), xytext=(0.0, 35.0),
                arrowprops=dict(arrowstyle="<->", lw=1.2, color="#7a3b00"), zorder=26)
ax_top.text(84.0, 55.0, "kaydırma\n±20 mm\n(CG ayarı)", fontsize=7.5, rotation=90,
            ha="center", va="center", zorder=30,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))

# NP / CG istasyonlari
for x_st, col, lab, txt_xy in [
    (196.0, C_NP, "NP (nötr nokta)\n≈ 196 mm", (120.0, 260.0)),
    (180.0, C_CG, "CG hedef\n≈ 180 mm", (120.0, 140.0)),
]:
    top_plot([-SEMI, SEMI], [x_st, x_st], linestyle="--", color=col, linewidth=1.1,
             alpha=0.9, zorder=12)
    top_plot([0.0], [x_st], marker="v", color=col, markersize=8, zorder=13)
    ax_top.annotate(lab, xy=(0.0, x_st), xytext=txt_xy, fontsize=7.5, ha="left",
                    va="center", color=col,
                    arrowprops=dict(arrowstyle="-", lw=0.7, color=col),
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                    zorder=30)

# --- YAN GORUNUM ------------------------------------------------------------
xa = np.linspace(0.0, C_ROOT, 500)
zu_a = upper_z(xa)
zl_a = lower_z(xa)
ax_side.fill(np.r_[xa, xa[::-1]], np.r_[zu_a, zl_a[::-1]], facecolor=C_WING,
             edgecolor="none", zorder=1)
ax_side.plot(xa, zu_a, color=C_EDGE, linewidth=1.2, zorder=2)
ax_side.plot(xa, zl_a, color=C_EDGE, linewidth=1.2, zorder=2)
ax_side.plot([0.0, C_ROOT], [0.0, 0.0], color="0.6", linewidth=0.7,
             linestyle=":", zorder=2)

# pod konturu
ax_side.fill(np.r_[xp, xp[::-1]], np.r_[pod_up_z, pod_lo_z[::-1]], facecolor=C_POD,
             edgecolor="none", alpha=0.07, zorder=3)
ax_side.plot(xp, pod_up_z, color=C_POD, linewidth=1.7, zorder=4)
ax_side.plot(xp, pod_lo_z, color=C_POD, linewidth=1.7, zorder=4)
ax_side.plot(cap_x, cap_z, color=C_POD, linewidth=1.7, zorder=4)

# batarya: yerel camber hattina gore z merkezli, 108 x 26 mm
xb = np.linspace(BAT_X0, BAT_X1, 240)
zbat_top = camber_z(xb) + BAT_H / 2.0
zbat_bot = camber_z(xb) - BAT_H / 2.0
bat_poly_side = np.column_stack([np.r_[xb, xb[::-1]], np.r_[zbat_top, zbat_bot[::-1]]])
ax_side.add_patch(Polygon(bat_poly_side, closed=True, facecolor=C_BAT,
                          edgecolor=C_BAT_EDGE, linewidth=1.3, zorder=10))

# FC: bataryanin ustunde
fc_z0 = float(camber_z(FC_XC)) + BAT_H / 2.0
ax_side.add_patch(Rectangle((FC_X0, fc_z0), FC_L, FC_H, facecolor=C_FC,
                            edgecolor=C_FC_EDGE, linewidth=1.1, zorder=11))

# FPV kamera (podun onunde)
ax_side.add_patch(Rectangle((CAM_X0, -CAM_H / 2.0), CAM_L, CAM_H, facecolor=C_CAM,
                            edgecolor=C_CAM_EDGE, linewidth=1.1, zorder=11))

# GPS
gps_z0 = float(camber_z(GPS_XC)) - GPS_H / 2.0
ax_side.add_patch(Rectangle((GPS_X0, gps_z0), GPS_L, GPS_H, facecolor=C_GPS,
                            edgecolor=C_GPS_EDGE, linewidth=1.0, zorder=11, alpha=0.95))

# ESC (kok icinde)
esc_z0 = float(camber_z(ESC_XC)) - ESC_H / 2.0
ax_side.add_patch(Rectangle((ESC_X0, esc_z0), ESC_L, ESC_H, facecolor=C_ESC,
                            edgecolor=C_ESC_EDGE, linewidth=1.0, zorder=11, alpha=0.95))

# motor
ax_side.add_patch(Rectangle((MOTOR_X0, -MOTOR_DIA / 2.0), MOTOR_LEN, MOTOR_DIA,
                            facecolor=C_MOTOR, edgecolor=C_EDGE, linewidth=1.1, zorder=11))

# pervane diski: z = +-114.3 mm, x = 295
ax_side.plot([PROP_X, PROP_X], [-PROP_R, PROP_R], color="0.35", linewidth=1.6, zorder=8)

# NP / CG istasyonlari (yan gorunumde dikey)
for x_st, col, lab, txt_xy in [
    (196.0, C_NP, "NP (nötr nokta) ≈ 196 mm", (175.0, 95.0)),
    (180.0, C_CG, "CG hedef ≈ 180 mm", (165.0, -75.0)),
]:
    ax_side.plot([x_st, x_st], [-125.0, 125.0], linestyle="--", color=col,
                 linewidth=1.1, alpha=0.9, zorder=12)
    ax_side.plot([x_st], [0.0], marker="v", color=col, markersize=8, zorder=13)
    ax_side.annotate(lab, xy=(x_st, 0.0), xytext=txt_xy, fontsize=7.5, ha="right",
                     va="center", color=col,
                     arrowprops=dict(arrowstyle="-", lw=0.7, color=col),
                     bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                     zorder=30)

# yan gorunum etiketleri
ax_side.annotate("FPV kamera\n19×19×20 mm", xy=(CAM_XC, 0.0), xytext=(-100.0, 38.0),
                 fontsize=7.5, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.7, color="0.35"),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                 zorder=30)
ax_side.annotate("burun podu (kontur)", xy=(-40.0, 14.5), xytext=(-50.0, 72.0),
                 fontsize=7.5, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.7, color=C_POD),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                 zorder=30)
ax_side.annotate("batarya 108×26 mm\n(172 g)", xy=(55.0, -6.0), xytext=(35.0, -45.0),
                 fontsize=7.5, ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.7, color=C_BAT_EDGE),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                 zorder=30)
ax_side.annotate("FC 44×29 mm\n(batarya üstünde)", xy=(FC_XC, fc_z0 + FC_H / 2.0),
                 xytext=(65.0, 45.0), fontsize=7.5, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.7, color=C_FC_EDGE),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9),
                 zorder=30)
ax_side.text(GPS_XC, gps_z0 + GPS_H / 2.0, "GPS", fontsize=7, ha="center",
             va="center", zorder=25)
ax_side.text(ESC_XC, esc_z0 + ESC_H / 2.0, "ESC", fontsize=7, ha="center",
             va="center", zorder=25)
ax_side.text(0.5 * (MOTOR_X0 + MOTOR_X1), 0.0, "motor", fontsize=7, ha="center",
             va="center", zorder=25)
ax_side.text(313.0, 0.0, "pervane 9 inç (Ø228.6 mm)", fontsize=7.5, rotation=90,
             ha="center", va="center", zorder=30,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))

# --- kutle kutusu -----------------------------------------------------------
mass_bat = float(bat["mass_g"])
mass_motor = float(motor["mass_g"])
mass_esc = float(esc["mass_g"])
mass_servo = float(servo["mass_g"])
mass_fc = float(fc["mass_g"])
mass_gps = float(gps["mass_g"])
mass_cam = float(cam["mass_g"])

mass_text = (
    "Kütleler (tahmini)\n"
    f"  batarya      {mass_bat:>5.0f} g\n"
    f"  motor        {mass_motor:>5.0f} g\n"
    f"  ESC          {mass_esc:>5.0f} g\n"
    f"  servo      2×{mass_servo:>4.0f} g\n"
    f"  FC           {mass_fc:>5.0f} g\n"
    f"  GPS          {mass_gps:>5.0f} g\n"
    f"  kamera       {mass_cam:>5.0f} g"
)
fig.text(0.845, 0.66, mass_text, fontsize=9, ha="left", va="top",
         family="monospace",
         bbox=dict(boxstyle="round,pad=0.5", fc="#fbfbfb", ec="0.6", lw=0.8))
fig.text(0.845, 0.77, "Ölçek 1:1 (mm)\nher iki görünüm aynı ölçekte",
         fontsize=8.5, ha="left", va="top",
         bbox=dict(boxstyle="round,pad=0.4", fc="#fbfbfb", ec="0.75", lw=0.8))
fig.text(0.845, 0.86,
         "Not: üst görünüm 16:10 sayfaya\nsığsın diye 90° döndürüldü;\nx ekseni aşağı = arkaya.",
         fontsize=8.5, ha="left", va="top",
         bbox=dict(boxstyle="round,pad=0.4", fc="#fbfbfb", ec="0.75", lw=0.8))
fig.text(0.845, 0.48,
         "Batarya 26 mm yüksek;\nprofil en kalın yeri ≈24.6 mm\n→ burun podu gerekli.",
         fontsize=8.5, ha="left", va="top",
         bbox=dict(boxstyle="round,pad=0.4", fc="#fbfbfb", ec="0.75", lw=0.8))

out = BASE / "docs" / "concept_sketch.png"
fig.savefig(out, dpi=150, facecolor="white")
print(f"wrote {out} ({out.stat().st_size} bytes)")
print(f"top view: {top_w_in:.2f} x {top_h_in:.2f} in, side: {side_w_in:.2f} x {side_h_in:.2f} in, scale {scale_in_per_mm:.6f} in/mm")
print(f"battery {BAT_L}x{BAT_W}x{BAT_H} mm, pod {POD_X0}..{POD_X1} mm, prop R {PROP_R} mm")
