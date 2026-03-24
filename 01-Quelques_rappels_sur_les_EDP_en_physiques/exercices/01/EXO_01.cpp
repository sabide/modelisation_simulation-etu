#include <cmath>
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>

std::vector<double> EulerExp(
    const std::function<double(double,double)>& g,
    double u0, double t0, double t1, int n
) {
    std::vector<double> u(n + 1);
    u[0] = u0;
    const double h = (t1 - t0) / static_cast<double>(n);

    for (int k = 0; k < n; ++k) {
        const double tk = t0 + k * h;
        u[k + 1] = u[k] + h * g(tk, u[k]);
    }
    return u;
}

std::vector<double> RKutta4(
    const std::function<double(double,double)>& g,
    double u0, double t0, double t1, int n
) {
    std::vector<double> u(n + 1);
    u[0] = u0;
    const double h = (t1 - t0) / static_cast<double>(n);

    for (int k = 0; k < n; ++k) {
        const double tk = t0 + k * h;
        const double uk = u[k];

        const double k1 = g(tk, uk);
        const double k2 = g(tk + 0.5 * h, uk + 0.5 * h * k1);
        const double k3 = g(tk + 0.5 * h, uk + 0.5 * h * k2);
        const double k4 = g(tk + h,       uk + h * k3);

        u[k + 1] = uk + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    return u;
}

static inline double u_exact(double t) {
    return std::exp(-4.0 * t);
}

static void write_csv(
    const std::string& filename,
    double t0, double t1, int n,
    const std::vector<double>& u_euler,
    const std::vector<double>& u_rk4
) {
    const double h = (t1 - t0) / static_cast<double>(n);

    std::ofstream out(filename);
    if (!out) {
        throw std::runtime_error("Impossible d'ouvrir " + filename);
    }

    out << std::setprecision(17);
    out << "k,t,u_exact,u_euler,u_rk4,err_euler,err_rk4\n";

    for (int k = 0; k <= n; ++k) {
        const double t = t0 + k * h;
        const double ue = u_exact(t);
        const double ee = std::abs(ue - u_euler[k]);
        const double er = std::abs(ue - u_rk4[k]);

        out << k << "," << t << "," << ue << ","
            << u_euler[k] << "," << u_rk4[k] << ","
            << ee << "," << er << "\n";
    }
}

static double max_abs_error(
    double t0, double t1, int n,
    const std::vector<double>& u_num
) {
    const double h = (t1 - t0) / static_cast<double>(n);
    double emax = 0.0;
    for (int k = 0; k <= n; ++k) {
        const double t = t0 + k * h;
        emax = std::max(emax, std::abs(u_exact(t) - u_num[k]));
    }
    return emax;
}

int main() {
    const double t0 = 0.0, t1 = 3.0;
    const double u0 = 1.0;

    // u' = g(t,u) = -4u
    const auto g = [](double /*t*/, double u) { return -4.0 * u; };

    for (int n : {24, 6,128,256,512}) {
        const double h = (t1 - t0) / static_cast<double>(n);

        auto u_euler = EulerExp(g, u0, t0, t1, n);
        auto u_rk4   = RKutta4(g, u0, t0, t1, n);

        const double Emax_euler = max_abs_error(t0, t1, n, u_euler);
        const double Emax_rk4   = max_abs_error(t0, t1, n, u_rk4);

        std::cout << "n=" << n << "  h=" << h
                  << "  Emax(Euler)=" << Emax_euler
                  << "  Emax(RK4)="   << Emax_rk4 << "\n";

        const std::string fname = "ode_n" + std::to_string(n) + ".csv";
        write_csv(fname, t0, t1, n, u_euler, u_rk4);
        std::cout << "  -> export: " << fname << "\n";
    }

    return 0;
}
