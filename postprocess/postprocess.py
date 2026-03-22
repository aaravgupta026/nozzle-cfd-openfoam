
import numpy as np
import matplotlib.pyplot as plt
import os

gamma = 1.4
R = 287.0

def area_ratio(M):
    t = 1 + (gamma-1)/2 * M**2
    e = (gamma+1)/(gamma-1)
    return (1/M) * (2/(gamma+1) * t)**(0.5*e)

def mach_from_area(AR, supersonic=True):
    M = 2.5 if supersonic else 0.3
    for _ in range(2000):
        f  = area_ratio(M) - AR
        dM = 1e-7
        df = (area_ratio(M+dM) - area_ratio(M-dM))/(2*dM)
        if abs(df) < 1e-12:
            break
        M  = M - f/df
        M  = max(0.01, min(M, 5.0))
        if abs(f) < 1e-10:
            break
    return M

# Nozzle geometry matching blockMeshDict exactly
x_all = np.linspace(0.01, 0.79, 200)  # skip endpoints to avoid AR=infinity

def half_height(x):
    if x <= 0.4:
        return 0.150 - (0.150-0.055)*(x/0.4)
    else:
        return 0.055 + (0.150-0.055)*((x-0.4)/0.4)

H        = np.array([half_height(x) for x in x_all])
A_throat = 0.055
AR       = H / A_throat

M_theory = np.array([
    mach_from_area(ar, supersonic=(x >= 0.4))
    for ar, x in zip(AR, x_all)
])
T_theory = 300.0 / (1 + (gamma-1)/2 * M_theory**2)
p_theory = 101325.0 * (T_theory/300.0)**(gamma/(gamma-1))

# Read Ma field
case = os.path.expanduser("~/OpenFOAM/kalia-12/run/nozzleCFD/0.00132")
ma_vals = []
reading = False
with open(f"{case}/Ma") as f:
    for line in f:
        s = line.strip()
        if s == "(":
            reading = True
            continue
        if s == ")" and reading:
            break
        if reading and s:
            ma_vals.append(float(s))
Ma_all = np.array(ma_vals)

# Read cell centres
centres_path = os.path.expanduser(
    "~/OpenFOAM/kalia-12/run/nozzleCFD/0/C")
cx, cy = [], []
reading = False
with open(centres_path) as f:
    for line in f:
        s = line.strip()
        if s == "(":
            reading = True
            continue
        if s == ")" and reading:
            break
        if reading and s.startswith("("):
            vals = s.strip("()").split()
            cx.append(float(vals[0]))
            cy.append(float(vals[1]))
cx = np.array(cx)
cy = np.array(cy)

mask  = np.abs(cy) < 0.005
x_cl  = cx[mask]
Ma_cl = Ma_all[mask]
idx   = np.argsort(x_cl)
x_cl  = x_cl[idx]
Ma_cl = Ma_cl[idx]

# Plot
os.makedirs("results", exist_ok=True)
fig, axes = plt.subplots(1, 3, figsize=(15, 4))
fig.suptitle("De Laval Nozzle — CFD vs Isentropic Theory", fontsize=13)

axes[0].plot(x_all, M_theory, "--", color="steelblue", lw=2, label="Isentropic theory")
axes[0].plot(x_cl,  Ma_cl,    "-",  color="coral",     lw=2, label="OpenFOAM CFD")
axes[0].axvline(0.4, color="gray", lw=1, linestyle=":")
axes[0].text(0.41, 0.1, "throat", fontsize=9, color="gray")
axes[0].set_xlabel("Axial position (m)")
axes[0].set_ylabel("Mach number")
axes[0].set_title("Mach profile")
axes[0].legend()
axes[0].grid(True, alpha=0.3)
axes[0].set_ylim(0, 2.8)

axes[1].plot(x_all, p_theory/1000, "--", color="steelblue", lw=2, label="Isentropic theory")
axes[1].axvline(0.4, color="gray", lw=1, linestyle=":")
axes[1].set_xlabel("Axial position (m)")
axes[1].set_ylabel("Pressure (kPa)")
axes[1].set_title("Pressure profile")
axes[1].legend()
axes[1].grid(True, alpha=0.3)

axes[2].plot(x_all, T_theory, "--", color="steelblue", lw=2, label="Isentropic theory")
axes[2].axvline(0.4, color="gray", lw=1, linestyle=":")
axes[2].set_xlabel("Axial position (m)")
axes[2].set_ylabel("Temperature (K)")
axes[2].set_title("Temperature profile")
axes[2].legend()
axes[2].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("results/validation_plot.png", dpi=150, bbox_inches="tight")
print("Done — saved to results/validation_plot.png")
