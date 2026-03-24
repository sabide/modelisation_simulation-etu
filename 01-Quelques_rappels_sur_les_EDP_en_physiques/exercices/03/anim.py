import numpy as np
import matplotlib.pyplot as plt

# Les fichiers exportés par ton C++
snapshots = [10, 20, 30, 40, 50]
files = [f"conv_n{n}.csv" for n in snapshots]

def load_profile(fname):
    data = np.genfromtxt(fname, delimiter=",", skip_header=1)
    x = data[:, 0]
    u_num = data[:, 1]
    u_ex  = data[:, 2]
    return x, u_num, u_ex

profiles = [load_profile(f) for f in files]
idx = 0  # frame courant

fig, ax = plt.subplots()
plt.subplots_adjust(bottom=0.2)

# Première frame
x, u_num, u_ex = profiles[idx]
(line_num,) = ax.plot(x, u_num, marker="o", linestyle="-", label="Numérique")
(line_ex,)  = ax.plot(x, u_ex,  linestyle="--", label="Exacte")

ax.set_xlabel("x")
ax.set_ylabel("u(x,t)")
ax.grid(True)
ax.legend(loc="best")

title = ax.set_title(f"Convection : cliché {idx+1}/{len(profiles)}  (n={snapshots[idx]})")

def update_frame():
    global idx
    x, u_num, u_ex = profiles[idx]
    line_num.set_data(x, u_num)
    line_ex.set_data(x, u_ex)
    ax.relim()
    ax.autoscale_view()
    title.set_text(f"Convection : cliché {idx+1}/{len(profiles)}  (n={snapshots[idx]})")
    fig.canvas.draw_idle()

def next_frame():
    global idx
    idx = (idx + 1) % len(profiles)
    update_frame()

def prev_frame():
    global idx
    idx = (idx - 1) % len(profiles)
    update_frame()

# --- Interaction ---
# 1) Clic souris : avance d'un cliché
def on_click(event):
    # clic dans la figure -> frame suivante
    if event.inaxes is not None:
        next_frame()

# 2) Clavier : droite/n = suivant, gauche/p = précédent
def on_key(event):
    if event.key in ["right", "n", " "] :
        next_frame()
    elif event.key in ["left", "p", "backspace"]:
        prev_frame()

fig.canvas.mpl_connect("button_press_event", on_click)
fig.canvas.mpl_connect("key_press_event", on_key)

plt.show()
