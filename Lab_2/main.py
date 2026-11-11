import numpy as np
import matplotlib.pyplot as plt

P_bs = 46
P_ue = 24
G_bs = 21
L_pen = 15
IM = 1
f_MHz = 1800
BW_ul = 10e6
BW_dl = 20e6
NF_bs = 2.4
NF_ue = 6
SINR_ul = 4
SINR_dl = 2
MIMO = 3
feeder = 2 + 0.4 + 0.5
area_macro = 100
area_micro = 4

h_bs = 30
h_ms = 1.5
h_roof = 20
w_str = 20
b_bld = 40
phi = 30


def rx_sens(NF, BW, SINR):
    return NF + (-174 + 10 * np.log10(BW)) + SINR


sens_bs = rx_sens(NF_bs, BW_ul, SINR_ul)
sens_ue = rx_sens(NF_ue, BW_dl, SINR_dl)

MAPL_UL = P_ue - feeder + G_bs + MIMO - IM - L_pen - sens_bs
MAPL_DL = P_bs - feeder + G_bs + MIMO - IM - L_pen - sens_ue

print(f"RxSens BS (UL) = {sens_bs:.2f} дБм")
print(f"RxSens UE (DL) = {sens_ue:.2f} дБм")
print(f"MAPL_UL = {MAPL_UL:.2f} дБ")
print(f"MAPL_DL = {MAPL_DL:.2f} дБ")


def umi_nlos(d_km):
    return 26 * np.log10(f_MHz / 1000) + 22.7 + 36.7 * np.log10(d_km * 1000)

def hata_cost231(d_km, h=h_bs):
    A, B = 46.3, 33.9
    a = 3.2 * np.log10(11.75 * h_ms) ** 2 - 4.97
    s_far = 44.9 - 6.55 * np.log10(f_MHz)
    s_near = (47.88 + 13.9 * np.log10(f_MHz) - 13.9 * np.log10(h)) / np.log10(50)
    s = np.where(d_km >= 1, s_far, s_near)
    return A + B * np.log10(f_MHz) - 13.82 * np.log10(h) - a + s * np.log10(d_km)


def walfisch_ikegami(d_km):
    L0 = 32.44 + 20 * np.log10(f_MHz) + 20 * np.log10(d_km)
    L_ori = -10 + 0.354 * phi
    L2 = (-16.9 - 10 * np.log10(w_str) + 10 * np.log10(f_MHz)
          + 20 * np.log10(h_roof - h_ms) + L_ori)
    L11 = -18 * np.log10(1 + h_bs - h_roof)
    ka, kd = 54, 18
    kf = -4 + 0.7 * (f_MHz / 925 - 1)
    L1 = L11 + ka + kd * np.log10(d_km) + kf * np.log10(f_MHz) - 9 * np.log10(b_bld)
    return np.where(L1 + L2 > 0, L0 + L1 + L2, L0)


d_km = np.linspace(0.02, 5, 3000)
models = {
    "UMiNLOS": umi_nlos(d_km),
    "COST231-Hata": hata_cost231(d_km),
    "Walfisch-Ikegami (NLOS)": walfisch_ikegami(d_km),
}


def radius(PL, MAPL):
    if MAPL < PL[0] or MAPL > PL[-1]:
        raise ValueError("MAPL за пределами графика")

    return np.interp(MAPL, PL, d_km)


def draw(names):
    for name in names:
        plt.plot(d_km, models[name], label=name)

    plt.axhline(MAPL_UL, color="blue", linestyle="--", label=f"MAPL_UL = {MAPL_UL:.1f} дБ")
    plt.axhline(MAPL_DL, color="green", linestyle="--", label=f"MAPL_DL = {MAPL_DL:.1f} дБ")

    if len(names) == 1:
        PL = models[names[0]]

        R_ul = radius(PL, MAPL_UL)
        R_dl = radius(PL, MAPL_DL)

        plt.vlines(R_ul, 60, MAPL_UL, colors="blue", linestyles="--")
        plt.vlines(R_dl, 60, MAPL_DL, colors="green", linestyles="--")

        plt.scatter(R_ul, MAPL_UL, color="blue", zorder=5)
        plt.scatter(R_dl, MAPL_DL, color="green", zorder=5)

        plt.text(R_ul, 63, f"{R_ul:.2f} км", ha="center")
        plt.text(R_dl, 69, f"{R_dl:.2f} км", ha="center")

    plt.xlabel("Расстояние d, км")
    plt.ylabel("Потери PL, дБ")
    plt.ylim(60, 180)
    plt.grid(True)
    plt.legend()

plt.figure("Все модели")
draw(models)
plt.savefig("models.png", dpi=150)

for i, name in enumerate(models, 1):
    plt.figure(name)
    draw([name])
    plt.savefig(f"model_{i}.png", dpi=150)

    print(f"{name}: d_UL = {radius(models[name], MAPL_UL):.3f} км, "
          f"d_DL = {radius(models[name], MAPL_DL):.3f} км")

R = min(radius(models["COST231-Hata"], MAPL_UL), radius(models["COST231-Hata"], MAPL_DL))
S_site = 1.95 * R ** 2
print(f"\nМакро (Hata): R = {R:.2f} км, S сайта = {S_site:.3f} км^2, "
      f"БС: {int(np.ceil(area_macro / S_site))}")

Rm = min(radius(models["UMiNLOS"], MAPL_UL), radius(models["UMiNLOS"], MAPL_DL))
S_micro = 1.95 * Rm ** 2
print(f"Микро (UMiNLOS): R = {Rm * 1000:.0f} м, S сайта = {S_micro:.3f} км^2, "
      f"БС: {int(np.ceil(area_micro / S_micro))}")

h_arr = np.linspace(30, 200, 100)
d_grid = np.linspace(0.02, 30, 30000)

R_ul_h, R_dl_h = [], []
for h in h_arr:
    PL = hata_cost231(d_grid, h)
    R_ul_h.append(np.interp(MAPL_UL, PL, d_grid))
    R_dl_h.append(np.interp(MAPL_DL, PL, d_grid))
R_min_h = np.minimum(R_ul_h, R_dl_h)

fig, ax = plt.subplots( figsize=(8, 5), num="Зависимость от h_BS")
ax.plot(h_arr, R_ul_h, "b--", label="d_UL")
ax.plot(h_arr, R_dl_h, "g--", label="d_DL")
ax.plot(h_arr, R_min_h, "r--", linewidth=2, label="Cell Range")
ax.set_xlabel("высота антенны БС h_BS, м")
ax.set_ylabel("cell range, км")
ax.grid(True)
ax.legend()

fig.savefig("hbs_dependence.png", dpi=150)

plt.show()

