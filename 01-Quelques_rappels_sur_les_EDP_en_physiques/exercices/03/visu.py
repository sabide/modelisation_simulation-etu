import numpy as np
import matplotlib.pyplot as plt

snapshots = [10, 20, 30, 40, 50]

plt.figure()

for n in snapshots:
    data = np.genfromtxt(f"conv_n{n}.csv", delimiter=",", skip_header=1)
    x = data[:, 0]
    u_num = data[:, 1]
    u_ex  = data[:, 2]

    plt.plot(x, u_num, marker="o", linestyle="-", label=f"Num n={n}")
    plt.plot(x, u_ex, linestyle="--", label=f"Exacte n={n}")

plt.xlabel("x")
plt.ylabel("u(x,t)")
plt.title("Convection 1D : schéma décentré vs solution exacte")
plt.grid(True)
plt.legend(ncol=2)
plt.show()
