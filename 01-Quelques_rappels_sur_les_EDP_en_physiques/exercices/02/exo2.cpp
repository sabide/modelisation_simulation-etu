#include <complex>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>

using cd = std::complex<double>;

cd G_E(const cd& z) {
    // Euler explicite : 1 + z
    return 1.0 + z;
}

cd G_RK2(const cd& z) {
    // RK2 (polynôme d'ordre 2) : 1 + z + z^2/2
    return 1.0 + z + (z * z) / 2.0;
}

cd G_RK4(const cd& z) {
    // RK4 (polynôme d'ordre 4) : 1 + z + z^2/2 + z^3/6 + z^4/24
    const cd z2 = z * z;
    const cd z3 = z2 * z;
    const cd z4 = z2 * z2;
    return 1.0 + z + z2 / 2.0 + z3 / 6.0 + z4 / 24.0;
}

int main() {
    // Domaine
    const double xmin = -4.0, xmax =  1.0;
    const double ymin = -4.0, ymax =  4.0;

    // Taille de grille (augmente pour plus de précision)
    const int Nx = 800;
    const int Ny = 800;

    const double dx = (xmax - xmin) / (Nx - 1);
    const double dy = (ymax - ymin) / (Ny - 1);

    std::ofstream out("stability_data.csv");
    if (!out) {
        std::cerr << "Erreur: impossible de creer stability_data.csv\n";
        return 1;
    }

    out << std::setprecision(17);
    out << "x,y,absGE,absGRK2,absGRK4\n";

    for (int j = 0; j < Ny; ++j) {
        const double y = ymin + j * dy;
        for (int i = 0; i < Nx; ++i) {
            const double x = xmin + i * dx;
            const cd z(x, y);

            const double aE  = std::abs(G_E(z));
            const double a2  = std::abs(G_RK2(z));
            const double a4  = std::abs(G_RK4(z));

            out << x << "," << y << "," << aE << "," << a2 << "," << a4 << "\n";
        }
    }

    std::cout << "OK -> stability_data.csv (Nx=" << Nx << ", Ny=" << Ny << ")\n";
    return 0;
}
