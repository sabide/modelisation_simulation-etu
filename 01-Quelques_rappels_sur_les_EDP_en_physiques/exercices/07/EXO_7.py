import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# paramètres (doivent matcher le C++)
c = 2.0
L = 1.0
Nx = 50
Nt = 125
T = 1.0
dx = L / Nx
dt = T / Nt

def u_exact(x, t):
    return np.sin(np.pi * x / L) * np.cos(np.pi * c * t / L) \
         + 0.25 * np.sin(10*np.pi * x / L) * np.cos(10*np.pi * c * t / L)

# lecture
df = pd.read_csv("wave.csv")

# instants à tracer (sur une période)
times = [0.0, 0.25, 0.5, 0.75, 1.0]
# comme on a une discrétisation dt, on prend l'instant le plus proche
available_times = np.sort(df["t"].unique())

def closest_time(t):
    idx = np.argmin(np.abs(available_times - t))
    return float(available_times[idx])

plt.figure()
for t in times:
    tc = closest_time(t)
    sub = df[df["t"] == tc].copy()
    x = sub["x"].to_numpy()
    u_num = sub["u_num"].to_numpy()
    u_ex = u_exact(x, tc)

    plt.plot(x, u_num, marker="o", linestyle="-", label=f"num t={tc:.3f}")
    plt.plot(x, u_ex, linestyle="--", label=f"exact t={tc:.3f}")

plt.xlabel("x")
plt.ylabel("u(x,t)")
plt.title("Corde vibrante finie: exact vs numérique (sur une période)")
plt.legend(ncol=2, fontsize=8)
plt.grid(True)
plt.tight_layout()
plt.show()

# (option) erreur L2 en fonction du temps
errs = []
ts = available_times
for t in ts:
    sub = df[df["t"] == t]
    x = sub["x"].to_numpy()
    u_num = sub["u_num"].to_numpy()
    u_ex = u_exact(x, t)
    # norme L2 discrète
    err = np.sqrt(np.sum((u_num - u_ex)**2) * dx)
    errs.append(err)

plt.figure()
plt.plot(ts, errs)
plt.xlabel("t")
plt.ylabel("Erreur L2 discrète")
plt.title("Erreur numérique sur une période")
plt.grid(True)
plt.tight_layout()
plt.show()
