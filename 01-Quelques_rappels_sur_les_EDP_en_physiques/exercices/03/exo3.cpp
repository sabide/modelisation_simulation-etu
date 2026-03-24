#include <cmath>
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>

// -------------------------
// Données du problème
// -------------------------
static inline double u0_fun(double x) { return x; }                       // u0(x)=x
static inline double w_fun(double t)  { return std::sin(10.0*M_PI*t); }   // w(t)=sin(10πt)

// Solution exacte (1.32) pour c>0 sur [a,b] avec condition au bord à x=a : u(a,t)=w(t)
std::vector<double> conv_exact(
    double a, double b, double c,
    const std::vector<double>& x,
    double T,
    const std::function<double(double)>& u0,
    const std::function<double(double)>& w
) {
    std::vector<double> uex(x.size());
    for (int j = 0; j < x.size(); ++j) {
        double xi = x[j];
        double xi_minus_cT = xi - c*T;
        if (xi_minus_cT > a) {
            uex[j] = u0(xi_minus_cT);
        } else {
            uex[j] = w(T - (xi - a)/c);
        }
    }
    return uex;
}

// Export CSV : colonnes x, u_num, u_ex
void write_csv_profile(
    const std::string& filename,
    const std::vector<double>& x,
    const std::vector<double>& u_num,
    const std::vector<double>& u_ex
) {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Impossible d'ouvrir " + filename);
    out << std::setprecision(17);
    out << "x,u_num,u_exact\n";
    for (std::size_t j = 0; j < x.size(); ++j) {
        out << x[j] << "," << u_num[j] << "," << u_ex[j] << "\n";
    }
}

int main() {

    // Paramètres (énoncé)
    const double a = 0.0, b = 1.0;
    const double c = 4.0;     // c>0
    const int N = 40;         // points: j=0..J => J+1 points
    const double dx = (b - a) / N;

    // CFL s = c dt / dx
    const double s = 0.8;     // puis tester s=1 et s=1.1
    const double dt = s * dx / c;

    // Nombre de pas : on doit au moins aller jusqu'à n=50
    const int Nmax = 50;

    std::cout << "Parametres:\n";
    std::cout << "  a=" << a << " b=" << b << " c=" << c << "\n";
    std::cout << "  N=" << N << " dx=" << dx << "\n";
    std::cout << "  s=" << s << " dt=" << dt << " (CFL)\n";

    // Grille en espace
    std::vector<double> x(N + 1);
    for (int j = 0; j <= N; ++j) 
        x[j] = a + j * dx;

    // Solution numérique : 2 niveaux de temps
    std::vector<double> u_prev(N + 1), u_curr(N + 1), u_next(N + 1);
    // Condition initiale (n=0)
    for (int j = 0; j <= N; ++j) 
        u_curr[j] = u0_fun(x[j]);

    // Export au temps n=0 si besoin
    {
        const double T = 0.0;
        auto uex = conv_exact(a, b, c, x, T, u0_fun, w_fun);
        write_csv_profile("conv_n0.csv", x, u_curr, uex);
    }

    // On va sauvegarder aux pas demandés
    const std::vector<int> snapshots = {10, 20, 30, 40, 50};

    // Boucle en temps : n=0..Nmax-1 calcule u^{n+1}
    for (int n = 0; n < Nmax; ++n) {
        const double t_np1 = (n + 1) * dt;

        // Condition au bord j=0 : u_0^{n+1} = w(t_{n+1})
        u_next[0] = w_fun(t_np1);

        // Intérieur j=1..J : schéma décentré amont (1.35) pour c>0
        for (int j = 1; j <= N; ++j) {
            u_next[j] = u_curr[j] - (c * dt / dx) * (u_curr[j] - u_curr[j - 1]);
        }

        // Avance : u^{n} <- u^{n+1}
        u_curr.swap(u_next);

        // Snapshot ?
        if (std::find(snapshots.begin(), snapshots.end(), n + 1) != snapshots.end()) {
            const double T = (n + 1) * dt;
            auto uex = conv_exact(a, b, c, x, T, u0_fun, w_fun);

            const std::string fname = "conv_n" + std::to_string(n + 1) + ".csv";
            write_csv_profile(fname, x, u_curr, uex);

            std::cout << "Export: " << fname << " (T=" << T << ")\n";
        }
    }

    std::cout << "Termine.\n";
    return 0;
}
