import numpy as np
import matplotlib.pyplot as plt

def load_csv(fname):
    # colonnes: k,t,u_exact,u_euler,u_rk4,err_euler,err_rk4
    data = np.genfromtxt(fname, delimiter=",", skip_header=1)
    t = data[:, 1]
    uex = data[:, 2]
    ue  = data[:, 3]
    ur  = data[:, 4]
    return t, uex, ue, ur

# charge les 2 cas
t24, uex24, ue24, ur24 = load_csv("ode_n24.csv")
t6,  uex6,  ue6,  ur6  = load_csv("ode_n6.csv")

plt.figure()
# Solution exacte (on trace une seule fois, la courbe est la même)
plt.plot(t24, uex24, label="Exacte $e^{-4t}$")

# n=24
plt.plot(t24, ue24, marker="o", linestyle="-", label="Euler, n=24 (h=1/8)")
plt.plot(t24, ur24, marker="s", linestyle="-", label="RK4, n=24 (h=1/8)")

# n=6
plt.plot(t6, ue6, marker="o", linestyle="--", label="Euler, n=6 (h=1/2)")
plt.plot(t6, ur6, marker="s", linestyle="--", label="RK4, n=6 (h=1/2)")

plt.xlabel("t")
plt.ylabel("u(t)")
plt.title("EDO $u'(t)=-4u(t)$, $u(0)=1$ : Exacte vs Euler vs RK4")
plt.grid(True)
plt.legend()
plt.show()
