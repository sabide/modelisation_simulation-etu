import numpy as np
import matplotlib.pyplot as plt

# Doit correspondre aux paramètres C++ (si tu changes Nx/Ny là-bas, change ici)
xmin, xmax = -4.0, 1.0
ymin, ymax = -4.0, 4.0
Nx, Ny = 800, 800

data = np.genfromtxt("stability_data.csv", delimiter=",", skip_header=1)

x = data[:, 0].reshape(Ny, Nx)
y = data[:, 1].reshape(Ny, Nx)
absGE   = data[:, 2].reshape(Ny, Nx)
absGRK2 = data[:, 3].reshape(Ny, Nx)
absGRK4 = data[:, 4].reshape(Ny, Nx)

plt.figure()

cE  = plt.contour(x, y, absGE,   levels=[1.0])
c2  = plt.contour(x, y, absGRK2, levels=[1.0])
c4  = plt.contour(x, y, absGRK4, levels=[1.0])

# Légende (on prend un handle par contour)
hE  = cE.legend_elements()[0][0]
h2  = c2.legend_elements()[0][0]
h4  = c4.legend_elements()[0][0]
plt.legend([hE, h2, h4], ["Euler explicite", "RK2", "RK4"], loc="best")

plt.axhline(0.0, linewidth=1)
plt.axvline(0.0, linewidth=1)
plt.xlim(xmin, xmax)
plt.ylim(ymin, ymax)
plt.gca().set_aspect("equal", adjustable="box")
plt.xlabel("Re(z)")
plt.ylabel("Im(z)")
plt.title("Frontières des domaines de stabilité : |G(z)| = 1")
plt.grid(True)

plt.show()

