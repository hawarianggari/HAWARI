"""
Simulasi Dinamika Rotasi Mekanisme Slider-Crank (Mekanika Lagrangian)
---------------------------------------------------------------------
Mengikuti pemodelan pada laporan:
  Persamaan (3)-(4)  : kinematika slider-crank, rasio kinematik f_p, f_G, f_rod
  Persamaan (5)-(6)  : momen inersia ekuivalen I_eq(theta)
  Persamaan (7)      : I_eq*alpha + 1/2*(dI_eq/dtheta)*omega^2 = tau_ext(theta,t)

Keluaran:
  - hasil_simulasi_slider_crank.csv
  - grafik_slider_crank.png   (4 panel: Ieq(theta), omega(t), alpha(t), Trot(t))
  - Tabel cuplikan di terminal (tiap 0.1 s)

Kebutuhan: pip install numpy scipy matplotlib
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# =====================================================================
# 1. PARAMETER (ubah di sini, sesuaikan dengan data/skrip aslimu)
# =====================================================================
# --- Geometri ---
r = 0.05            # jari-jari engkol / crank radius        [m]
L = 0.15            # panjang connecting rod                 [m]
lG = 0.5 * L        # jarak pusat massa rod dari crank pin   [m]

# --- Massa & inersia ---
Ic = 0.0025         # momen inersia crankshaft               [kg.m^2]
m_rod = 0.30        # massa connecting rod                   [kg]
I_rod = 0.0004      # momen inersia rod terhadap pusat massa [kg.m^2]
m_p = 1.00          # massa piston                           [kg]

# --- Gaya piston eksternal (input matematis): Fp(t) = F0*sin(2*pi*fF*t) ---
F0 = 300.0          # amplitudo gaya piston                  [N]
fF = 12.0           # frekuensi gaya                         [Hz]
c_damp = 0.002      # redaman viskos poros (opsional)        [N.m.s/rad]

# --- Kondisi awal & waktu simulasi ---
theta0 = np.deg2rad(11.46)   # [rad]
omega0 = 15.0                # [rad/s]
t_end = 0.5                  # [s]
dt = 0.0005                  # [s] -> 1001 titik data


# =====================================================================
# 2. KINEMATIKA & MOMEN INERSIA EKUIVALEN
# =====================================================================
def beta_of(theta):
    """Sudut inklinasi rod: r sin(theta) = L sin(beta)."""
    return np.arcsin((r / L) * np.sin(theta))


def f_kinematik(theta):
    """Rasio kinematik f_p, f_G, f_rod (kecepatan = f * omega)."""
    beta = beta_of(theta)
    cb = np.cos(beta)
    dbeta = r * np.cos(theta) / (L * cb)                 # f_rod = d(beta)/d(theta)

    # piston: x = r cos(theta) + L cos(beta)  ->  f_p = dx/dtheta
    f_p = -r * np.sin(theta) - L * np.sin(beta) * dbeta

    # pusat massa rod: G = crank pin + lG*(cos(beta), -sin(beta))
    dxG = -r * np.sin(theta) - lG * np.sin(beta) * dbeta
    dyG = r * np.cos(theta) - lG * cb * dbeta
    f_G = np.hypot(dxG, dyG)
    return f_p, f_G, dbeta


def I_eq(theta):
    """Persamaan (6)."""
    f_p, f_G, f_rod = f_kinematik(theta)
    return Ic + m_rod * f_G**2 + I_rod * f_rod**2 + m_p * f_p**2


def dI_eq(theta, h=1e-6):
    """dIeq/dtheta (selisih terpusat)."""
    return (I_eq(theta + h) - I_eq(theta - h)) / (2 * h)


def F_piston(t):
    return F0 * np.sin(2 * np.pi * fF * t)


def tau_ext(theta, omega, t):
    """Gaya umum Q_theta = Fp * (dx/dtheta) dikurangi redaman."""
    f_p, _, _ = f_kinematik(theta)
    return F_piston(t) * f_p - c_damp * omega


# =====================================================================
# 3. PERSAMAAN GERAK (Euler-Lagrange), Pers. (7)
#    alpha = [ tau_ext - 1/2 * dIeq/dtheta * omega^2 ] / Ieq
# =====================================================================
def rhs(t, y):
    theta, omega = y
    alpha = (tau_ext(theta, omega, t) - 0.5 * dI_eq(theta) * omega**2) / I_eq(theta)
    return [omega, alpha]


# =====================================================================
# 4. INTEGRASI NUMERIK
# =====================================================================
t_eval = np.linspace(0.0, t_end, int(round(t_end / dt)) + 1)
sol = solve_ivp(rhs, (0.0, t_end), [theta0, omega0], t_eval=t_eval,
                method="DOP853", rtol=1e-10, atol=1e-12)

t = sol.t
theta = sol.y[0]
omega = sol.y[1]
Ieq = I_eq(theta)
alpha = np.array([rhs(ti, yi)[1] for ti, yi in zip(t, sol.y.T)])
Trot = 0.5 * Ieq * omega**2
theta_deg = np.rad2deg(theta) % 360.0

# =====================================================================
# 5. SIMPAN CSV
# =====================================================================
data = np.column_stack([t, theta_deg, Ieq, omega, alpha, Trot])
np.savetxt("hasil_simulasi_slider_crank.csv", data, delimiter=",",
           header="t_s,theta_mod360_deg,Ieq_kgm2,omega_rad_s,alpha_rad_s2,Trot_J",
           comments="", fmt="%.6f")

# =====================================================================
# 6. RINGKASAN DI TERMINAL (mirip Tabel I laporan)
# =====================================================================
print(f"Jumlah titik data : {len(t)}  (dt = {dt} s)")
print(f"Ieq   : min = {Ieq.min():.4f}, max = {Ieq.max():.4f} kg.m^2")
print(f"omega : min = {omega.min():.2f}, max = {omega.max():.2f} rad/s")
print(f"alpha : min = {alpha.min():.0f}, max = {alpha.max():.0f} rad/s^2")
print(f"Trot  : max = {Trot.max():.2f} J\n")
print(f"{'t(s)':>6} {'theta(deg)':>11} {'Ieq':>9} {'omega':>10} {'alpha':>11} {'Trot(J)':>9}")
for ts in np.arange(0.0, t_end + 1e-9, 0.1):
    i = int(np.argmin(np.abs(t - ts)))
    print(f"{t[i]:6.4f} {theta_deg[i]:11.2f} {Ieq[i]:9.6f} "
          f"{omega[i]:10.4f} {alpha[i]:11.2f} {Trot[i]:9.4f}")

# =====================================================================
# 7. GRAFIK OTOMATIS
# =====================================================================
th_scan = np.linspace(0, 2 * np.pi, 721)
fig, ax = plt.subplots(2, 2, figsize=(12, 8))

ax[0, 0].plot(np.rad2deg(th_scan), I_eq(th_scan), color="tab:blue")
ax[0, 0].set(title=r"(a) Momen inersia ekuivalen $I_{eq}(\theta)$",
             xlabel=r"$\theta$ (derajat)", ylabel=r"$I_{eq}$ (kg$\cdot$m$^2$)")
ax[0, 0].set_xlim(0, 360)
ax[0, 0].set_xticks(range(0, 361, 60))

ax[0, 1].plot(t, omega, color="tab:red")
ax[0, 1].axhline(0, color="k", lw=0.6)
ax[0, 1].set(title=r"(b) Kecepatan sudut $\omega(t)$",
             xlabel="t (s)", ylabel=r"$\omega$ (rad/s)")

ax[1, 0].plot(t, alpha, color="tab:green")
ax[1, 0].axhline(0, color="k", lw=0.6)
ax[1, 0].set(title=r"(c) Percepatan sudut $\alpha(t)$",
             xlabel="t (s)", ylabel=r"$\alpha$ (rad/s$^2$)")

ax[1, 1].plot(t, Trot, color="tab:purple")
ax[1, 1].set(title=r"(d) Energi kinetik rotasi $T_{rot}(t)$",
             xlabel="t (s)", ylabel=r"$T_{rot}$ (J)")

for a in ax.ravel():
    a.grid(alpha=0.3)

fig.suptitle("Simulasi Slider-Crank berbasis Mekanika Lagrangian", fontsize=13)
fig.tight_layout()
fig.savefig("grafik_slider_crank.png", dpi=200)
print("\nTersimpan: hasil_simulasi_slider_crank.csv dan grafik_slider_crank.png")
plt.show()
