#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// Données du test (ℓ=1 dans l'exercice 4)
double u0(double x) {
    return std::sin(2.0 * PI * x) + 0.25 * std::sin(10.0 * PI * x);
}
double u1(double /*x*/) {
    return 0.0; // corde au repos
}

// Solution exacte pour ce cas particulier (u1=0, superposition de modes sinus)
double u_exact(double x, double t, double ell, double c) {
    // modes: sin(2π x/ℓ) et sin(10π x/ℓ) = sin(2π*5 x/ℓ)
    // u(x,t)=sin(2π x/ℓ) cos(2π c t/ℓ) + 0.25 sin(10π x/ℓ) cos(10π c t/ℓ)
    return std::sin(2.0 * PI * x / ell) * std::cos(2.0 * PI * c * t / ell)
         + 0.25 * std::sin(10.0 * PI * x / ell) * std::cos(10.0 * PI * c * t / ell);
}

int main() {
    // Paramètres de l'exercice
    const double ell = 1.0;
    const double c   = 2.0;

    // Choix numérique
    const int Nx = 50;       // essayer aussi 51
    const int Nt_per_period = 100; // pas de temps par période
    const int periods = 2;   // comparer après 1 et 2 périodes

    const double dx = ell / Nx;
    const double T  = ell / c;                  // période théorique (démontrée en 1)
    const double dt = T / Nt_per_period;

    const double s  = c * dt / dx;

    std::cout << "ell=" << ell << " c=" << c << "\n";
    std::cout << "Nx=" << Nx << " Nt_per_period=" << Nt_per_period << " periods=" << periods << "\n";
    std::cout << "dx=" << dx << " dt=" << dt << " s=" << s << " (stability requires s<=1)\n";

    if (s > 1.0) {
        std::cerr << "WARNING: s>1 => scheme is unstable (expect blow-up).\n";
    }

    // Grille en espace
    std::vector<double> x(Nx);
    for (int j = 0; j < Nx; ++j) x[j] = j * dx;

    // u^{n-1}, u^{n}, u^{n+1}
    std::vector<double> um(Nx), u(Nx), up(Nx);

    // Initialisation (1.44)
    for (int j = 0; j < Nx; ++j) {
        u[j]  = u0(x[j]);
        up[j] = u[j] + dt * u1(x[j]); // u^1
    }
    um = u; // on gardera um=u^0, u=u^1 ensuite (plus simple en itération)

    // Sauvegarde à t=0
    {
        std::ofstream f("wave_snapshot_t0.csv");
        f << "j,x,u_num,u_exact\n";
        double t = 0.0;
        for (int j = 0; j < Nx; ++j) {
            f << j << "," << std::setprecision(16) << x[j] << ","
              << u0(x[j]) << "," << u_exact(x[j], t, ell, c) << "\n";
        }
    }

    // Préparer la boucle : on veut que "u" soit u^1 et "um" soit u^0
    u  = up;        // u^1
    // um est déjà u^0

    const int total_steps = periods * Nt_per_period;
    int step_to_save_1T = Nt_per_period - 1;        // à la fin de la 1ère période (t=T)
    int step_to_save_2T = 2 * Nt_per_period - 1;    // à la fin de la 2ème période (t=2T)

    for (int n = 1; n <= total_steps; ++n) {
        // Calcul u^{n+1} via (1.45)
        for (int j = 0; j < Nx; ++j) {
            const int jm = (j - 1 + Nx) % Nx; // périodique
            const int jp = (j + 1) % Nx;      // périodique

            up[j] = 2.0 * (1.0 - s * s) * u[j]
                  + (s * s) * (u[jm] + u[jp])
                  - um[j];
        }

        // Avancer dans le temps : (um,u,up) <- (u,up,?)
        um.swap(u);
        u.swap(up);

        // Sauvegardes
        if (n == step_to_save_1T) {
            std::ofstream f("wave_snapshot_t1T.csv");
            f << "j,x,u_num,u_exact\n";
            double t = T;
            for (int j = 0; j < Nx; ++j) {
                f << j << "," << std::setprecision(16) << x[j] << ","
                  << u[j] << "," << u_exact(x[j], t, ell, c) << "\n";
            }
        }
        if (n == step_to_save_2T) {
            std::ofstream f("wave_snapshot_t2T.csv");
            f << "j,x,u_num,u_exact\n";
            double t = 2.0 * T;
            for (int j = 0; j < Nx; ++j) {
                f << j << "," << std::setprecision(16) << x[j] << ","
                  << u[j] << "," << u_exact(x[j], t, ell, c) << "\n";
            }
        }
    }

    std::cout << "Wrote wave_snapshot_t0.csv, wave_snapshot_t1T.csv, wave_snapshot_t2T.csv\n";
    std::cout << "Plot u_num vs u_exact to compare.\n";
    return 0;
}
