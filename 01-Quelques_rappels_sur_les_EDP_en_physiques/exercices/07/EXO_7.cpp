#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <iomanip>

int main() {
    const double c = 2.0;
    const double L = 1.0;
    const int Nx = 100;   // nombre d'intervalles -> Nx+1 points
    const int Nt = 2000;  // nombre de pas de temps sur une période

    const double T = 10.0;          // période temporelle commune (ici 1)
    const double dx = L / Nx;
    const double dt = T / Nt;
    const double r  = c * dt / dx;
    const double r2 = r * r;

    if (r > 1.0) {
        std::cerr << "Attention: CFL r = " << r << " > 1 (instable)\n";
        return 1;
    }

    auto u0 = [&](double x) {
        return std::sin(M_PI * x / L) + 0.25 * std::sin(10.0 * M_PI * x / L);
    };
    auto u1 = [&](double /*x*/) {
        return 0.0; // donné
    };

    std::vector<double> um1(Nx + 1, 0.0); // u^{n-1}
    std::vector<double> u  (Nx + 1, 0.0); // u^{n}
    std::vector<double> up1(Nx + 1, 0.0); // u^{n+1}

    // n = 0
    for (int i = 0; i <= Nx; ++i) {
        double x = i * dx;
        u[i] = u0(x);
    }
    u[0] = 0.0; u[Nx] = 0.0;

    // n = 1 (init d'ordre 2)
    up1[0] = 0.0; up1[Nx] = 0.0;
    for (int i = 1; i < Nx; ++i) {
        double x = i * dx;
        double lap_u0 = u[i+1] - 2.0*u[i] + u[i-1];
        up1[i] = u[i] + dt * u1(x) + 0.5 * r2 * lap_u0;
    }

    // Ouvre le CSV : colonnes t, x, u_num
    std::ofstream out("wave.csv");
    out << std::setprecision(17);
    out << "t,x,u_num\n";

    // Écrit l'état n=0
    {
        double t = 0.0;
        for (int i = 0; i <= Nx; ++i) {
            double x = i * dx;
            out << t << "," << x << "," << u[i] << "\n";
        }
    }

    // boucle temps
    // On va faire tourner: um1 <- u^0, u <- u^1, puis itérer
    um1 = u;
    u = up1;

    for (int n = 1; n < Nt; ++n) {
        double tnp1 = (n + 1) * dt;

        up1[0] = 0.0;
        up1[Nx] = 0.0;

        for (int i = 1; i < Nx; ++i) {
            up1[i] = 2.0*u[i] - um1[i]
                   + r2 * (u[i+1] - 2.0*u[i] + u[i-1]);
        }

        // écrit l'état n+1
        for (int i = 0; i <= Nx; ++i) {
            double x = i * dx;
            out << tnp1 << "," << x << "," << up1[i] << "\n";
        }

        // shift
        um1.swap(u);
        u.swap(up1);
    }

    std::cout << "OK: wave.csv ecrit (Nx=" << Nx << ", Nt=" << Nt
              << ", dx=" << dx << ", dt=" << dt << ", r=" << r << ")\n";
    return 0;
}
