import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from math import erfc

kappa = 1.0
L = 1.0

# --------- Exact (domaine fini) ---------

def u_exact_finite_case1(x, t, us=1.0, K=20):
    """
    Cas (1): u(0,t)=u(L,t)=us, u(x,0)=0
    Série en sinus (k impairs), tronquée à K modes impairs.
    """
    x = np.asarray(x)
    if t <= 0:
        return np.zeros_like(x)

    s = np.zeros_like(x, dtype=float)
    for m in range(K):
        k = 2*m + 1  # 1,3,5,..., (2K-1)
        bk = -4.0 * us / (k*np.pi)
        s += bk * np.sin(k*np.pi*x/L) * np.exp(-kappa*(k*np.pi/L)**2 * t)
    return us + s

def u_exact_finite_case2(x, t):
    """
    Cas (2): u(0,t)=u(L,t)=0, u(x,0)=sin(pi x/L) + 1/4 sin(10 pi x/L)
    """
    x = np.asarray(x)
    return (np.sin(np.pi*x/L) * np.exp(-kappa*(np.pi/L)**2 * t)
            + 0.25*np.sin(10*np.pi*x/L) * np.exp(-kappa*(10*np.pi/L)**2 * t))

# --------- "Infini / semi-infini" (approx) ---------

def u_semi_infinite_left(x, t, us=1.0):
    """
    Mur semi-infini x>=0, u(0,t)=us, u(x,0)=0 :
    u = us * erfc( x / (2 sqrt(kappa t)) )
    """
    x = np.asarray(x)
    if t <= 0:
        return np.zeros_like(x)
    return us * np.vectorize(erfc)(x / (2*np.sqrt(kappa*t)))

def u_semi_infinite_right(x, t, us=1.0):
    """
    Même approx depuis le bord droit x=L (en miroir).
    """
    x = np.asarray(x)
    if t <= 0:
        return np.zeros_like(x)
    return us * np.vectorize(erfc)((L - x) / (2*np.sqrt(kappa*t)))

# --------- Helpers ---------

def l2_error(x, u_num, u_ref):
    x = np.asarray(x)
    dx = x[1] - x[0]
    return np.sqrt(np.sum((u_num - u_ref)**2) * dx)

def plot_case_separated(csvfile, cas, K=20, t_inf_max=0.05):
    """
    - Plot 1: NUM vs EXACT FINI (tous les instants dispo dans le CSV)
    - Plot 2: NUM vs "INFINI" (seulement t <= t_inf_max)
    """
    df = pd.read_csv(csvfile)
    times = np.sort(df["t"].unique())

    # --- Figure A: domaine fini ---
    plt.figure()
    errs = []
    for t in times:
        sub = df[df["t"] == t]
        x = sub["x"].to_numpy()
        u_num = sub["u_num"].to_numpy()

        if cas == 1:
            u_ref = u_exact_finite_case1(x, t, us=1.0, K=K)
        else:
            u_ref = u_exact_finite_case2(x, t)

        plt.plot(x, u_num, marker="o", linestyle="-", label=f"num t={t:.3g}")
        plt.plot(x, u_ref, linestyle="--", label=f"exact fini t={t:.3g}")
        errs.append(l2_error(x, u_num, u_ref))

    plt.xlabel("x")
    plt.ylabel("u(x,t)")
    plt.title(f"Chaleur — cas {cas} — comparaison domaine fini (exact vs num)")
    plt.grid(True)
    plt.legend(ncol=2, fontsize=8)
    plt.tight_layout()
    plt.show()

    # Erreur L2 vs temps (fini)
    plt.figure()
    plt.plot(times, errs, marker="o")
    plt.xlabel("t")
    plt.ylabel("Erreur L2 discrète (exact fini)")
    plt.title(f"Chaleur — cas {cas} — erreur vs exact fini")
    plt.grid(True)
    plt.tight_layout()
    plt.show()

    # --- Figure B: "infini" (pertinent surtout pour petits temps) ---
    if cas != 1:
        # Dans le cas 2 (bords nuls + sinus), l'approx "semi-infini erfc" n'est pas le bon modèle.
        print("Cas 2: pas de comparaison 'infini erfc' (modèle non pertinent avec bords nuls).")
        return

    small_times = [t for t in times if (t > 0 and t <= t_inf_max)]
    if len(small_times) == 0:
        print(f"Aucun instant t dans (0, {t_inf_max}] trouvé dans {csvfile}.")
        return

    plt.figure()
    errs_inf = []
    for t in small_times:
        sub = df[df["t"] == t]
        x = sub["x"].to_numpy()
        u_num = sub["u_num"].to_numpy()

        u_inf_L = u_semi_infinite_left(x, t, us=1.0)
        u_inf_R = u_semi_infinite_right(x, t, us=1.0)

        # Pour un mur fini chauffé aux deux bords, l'approx semi-infini "à 2 bords"
        # peut se faire via superposition "proche des bords" :
        # u ≈ u_inf_L + u_inf_R - us  (à t petit, évite de dépasser)
        u_inf_2 = u_inf_L + u_inf_R - 1.0

        plt.plot(x, u_num, marker="o", linestyle="-", label=f"num t={t:.3g}")
        plt.plot(x, u_inf_2, linestyle=":", label=f"approx infini (2 bords) t={t:.3g}")

        errs_inf.append(l2_error(x, u_num, u_inf_2))

    plt.xlabel("x")
    plt.ylabel("u(x,t)")
    plt.title(f"Chaleur — cas 1 — comparaison 'infini' (t ≤ {t_inf_max})")
    plt.grid(True)
    plt.legend(ncol=2, fontsize=8)
    plt.tight_layout()
    plt.show()

    plt.figure()
    plt.plot(small_times, errs_inf, marker="o")
    plt.xlabel("t")
    plt.ylabel("Erreur L2 discrète (approx infini)")
    plt.title("Cas 1 — erreur vs approx 'infini' (petits temps)")
    plt.grid(True)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    # Cas 1
    plot_case_separated("heat_case1.csv", cas=1, K=20, t_inf_max=0.05)
    # Cas 2
    plot_case_separated("heat_case2.csv", cas=2, K=20, t_inf_max=0.05)
