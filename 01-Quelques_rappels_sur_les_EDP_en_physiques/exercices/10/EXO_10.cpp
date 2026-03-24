#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <string>
#include <vector>

static double u0_case1(double /*x*/) {
    // mur initialement froid
    return 0.0;
}

static double u0_case2(double x, double L) {
    return std::sin(M_PI * x / L) + 0.25 * std::sin(10.0 * M_PI * x / L);
}

int main(int argc, char** argv) {
    const int cas = (argc >= 2) ? std::stoi(argv[1]) : 1;

    const double kappa = 1.0;
    const double L = 1.0;
    const int Nx = 50;          // "n_x=50 points" -> on prend Nx+1 points: j=0..Nx
    const double dx = L / Nx;

    // dt donné par la stabilité (égalité): kappa*dt/dx^2 = 1/2
    const double mu = 0.5;
    const double dt = mu * dx * dx / kappa;

    // temps de simulation (petit + grand)
    const double t_end = 0.5;                 // assez pour voir l'approche stationnaire
    const int Nt = static_cast<int>(std::ceil(t_end / dt));

    // instants à sauver
    std::vector<double> save_times = {0.0, 1e-3, 1e-2, 5e-2, 0.1, 0.2, 0.5};

    // convertit en indices proches
    std::set<int> save_n;
    for (double t : save_times) {
        int n = static_cast<int>(std::lround(t / dt));
        if (n < 0) n = 0;
        if (n > Nt) n = Nt;
        save_n.insert(n);
    }

    double us = 1.0;
    if (cas == 2) us = 0.0;

    std::string filename = (cas == 1) ? "heat_case1.csv" : "heat_case2.csv";
    std::ofstream out(filename);
    out << std::setprecision(17);
    out << "case,t,x,u_num\n";

    std::vector<double> u(Nx + 1, 0.0), unew(Nx + 1, 0.0);

    // init
    for (int j = 0; j <= Nx; ++j) {
        double x = j * dx;
        if (cas == 1) u[j] = u0_case1(x);
        else          u[j] = u0_case2(x, L);
    }

    // BC Dirichlet
    u[0]  = us;
    u[Nx] = us;

    auto dump = [&](int n, double t) {
        for (int j = 0; j <= Nx; ++j) {
            double x = j * dx;
            out << cas << "," << t << "," << x << "," << u[j] << "\n";
        }
    };

    if (save_n.count(0)) dump(0, 0.0);

    // time stepping
    for (int n = 0; n < Nt; ++n) {
        // update interior
        unew[0]  = us;
        unew[Nx] = us;
        for (int j = 1; j < Nx; ++j) {
            unew[j] = u[j] + mu * (u[j+1] - 2.0*u[j] + u[j-1]);
        }
        u.swap(unew);

        double t = (n + 1) * dt;
        if (save_n.count(n + 1)) dump(n + 1, t);
    }

    std::cout << "OK -> " << filename
              << " | dx=" << dx << " dt=" << dt
              << " mu=" << mu << " Nt=" << Nt << "\n";
    return 0;
}
