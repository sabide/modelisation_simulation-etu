import numpy as np
import matplotlib.pyplot as plt

def load_csv(filename):
    # Lit un CSV avec en-tête: j,x,u_num,u_exact
    data = np.genfromtxt(filename, delimiter=",", names=True)
    x = data["x"]
    u_num = data["u_num"]
    u_ex = data["u_exact"]
    return x, u_num, u_ex

def plot_snapshot(filename, title):
    x, u_num, u_ex = load_csv(filename)
    err = u_num - u_ex

    # u exact vs numérique
    plt.figure()
    plt.plot(x, u_ex, label="u_exact")
    plt.plot(x, u_num, "--", label="u_num")
    plt.xlabel("x")
    plt.ylabel("u(x,t)")
    plt.title(title)
    plt.grid(True)
    plt.legend()

    # erreur
    plt.figure()
    plt.plot(x, err, label="u_num - u_exact")
    plt.xlabel("x")
    plt.ylabel("erreur")
    plt.title("Erreur : " + title)
    plt.grid(True)
    plt.legend()

# --- Tracés ---
plot_snapshot("wave_snapshot_t0.csv",  "t = 0")
plt.show()
plot_snapshot("wave_snapshot_t1T.csv", "t = T")
plt.show()
plot_snapshot("wave_snapshot_t2T.csv", "t = 2T")
plt.show()
