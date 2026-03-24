#include <Eigen/Sparse>
#include <Eigen/Dense>
#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>

// definition du problème de l'ailette
struct FinParams {
    double L;     // fin length
    double R;     // radius
    double k;     // conductivity
    double h;     // lateral convection coefficient
    double hL;    // tip convection coefficient
    double Tb;    // base temperature (Dirichlet)
    double Tinf;  // ambient temperature
    int n;        // number of finite volumes (cells)
};

// structure pour la solution
struct FinSolution {
    Eigen::VectorXd x_center; // cell centers
    Eigen::VectorXd T;        // temperature at centers
    double Q_base;            // heat rate at base (W)
};

FinSolution solve_fin_fvm(const FinParams& p)
{
    using SpMat   = Eigen::SparseMatrix<double>;
    using Triplet = Eigen::Triplet<double>;

    const int n = p.n;
    const double dx = p.L / n;

    // Geometry
    const double Asec = M_PI * p.R * p.R;     // section
    const double Pwet = 2.0 * M_PI * p.R;     // perimeter

    // RHS
    Eigen::VectorXd b(n);
    b.setZero();

    // -----------------------------
    // Face connectivity (your way)
    // faces: 0..n (n+1 faces)
    // cells: 0..n-1
    // tag: 0 interior, 1 left Dirichlet, 2 right Robin tip
    // -----------------------------
    struct face_nei_t { int w, e, tag; };
    std::vector<face_nei_t> faces_nei(n + 1);
    faces_nei[0] = {-1, 0, 1};
    for (int face = 1; face < n; ++face) faces_nei[face] = {face - 1, face, 0};
    faces_nei[n] = {n - 1, -1, 2};

    // (optional debug)
    // for(int face=0; face<n+1; ++face)
    //     std::cout << face << " " << faces_nei[face].w << " " << faces_nei[face].e
    //               << " " << faces_nei[face].tag << std::endl;

    // triplets pour stocker la matrice en format coordonné
    std::vector<Triplet> triplets;
    auto add_coeff = [&](int row, int col, double val) {
        triplets.emplace_back(row, col, val);
    };

    // ----------------------------------------
    // (1) Cell source term: lateral convection
    // Q_lat = h * Pwet * dx * (T_P - Tinf)
    // -> add S_lat to diagonal and S_lat*Tinf to RHS
    // ----------------------------------------
    const double S_lat = p.h * Pwet * dx;
    for (int P = 0; P < n; ++P) {
        add_coeff(P, P, S_lat);
        b(P) += S_lat * p.Tinf;
    }

    // ----------------------------------------
    // (2) Face contributions (diffusion + BC)
    // ----------------------------------------
    for (int f = 0; f < n + 1; ++f) {
        const int W   = faces_nei[f].w;
        const int E   = faces_nei[f].e;
        const int tag = faces_nei[f].tag;

        if (tag == 0) {
            // Interior face between cells W and E
            // diffusion coefficient a = k*A/d (d = dx here)
            const double a = p.k * Asec / dx;

            // Add symmetric contributions to both adjacent cells
            // Row W: +a*T_W - a*T_E
            add_coeff(W, W, +a);
            add_coeff(W, E, -a);

            // Row E: +a*T_E - a*T_W
            add_coeff(E, E, +a);
            add_coeff(E, W, -a);
        }
        else if (tag == 1) {
            // Left boundary face: Dirichlet T(0) = Tb
            // distance center->face = dx/2 => a = k*A/(dx/2) = 2kA/dx
            const int Pcell = E; // adjacent cell on the right (cell 0)
            const double a = p.k * Asec / (0.5 * dx);

            add_coeff(Pcell, Pcell, +a);
            b(Pcell) += a * p.Tb;
        }
        else if (tag == 2) {
            // Right boundary face: Robin tip convection
            // -k dT/dx = hL (T - Tinf) with T_face ~ T_P (last cell)
            // => adds hL*A to diagonal and hL*A*Tinf to RHS
            const int Pcell = W; // adjacent cell on the left (cell n-1)
            const double a = p.hL * Asec;

            add_coeff(Pcell, Pcell, +a);
            b(Pcell) += a * p.Tinf;
        }
        else {
            throw std::runtime_error("Unknown face tag.");
        }
    }

    // Build sparse matrix
    SpMat A_mat(n, n);
    A_mat.setFromTriplets(triplets.begin(), triplets.end());

    // Solve
    Eigen::ConjugateGradient<SpMat> solver;
    solver.compute(A_mat);
    Eigen::VectorXd T = solver.solve(b);
    // Cell centers
    Eigen::VectorXd xc(n);
    for (int i = 0; i < n; ++i) xc(i) = (i + 0.5) * dx;
    // Base heat rate (W)
    // Q_base = -kA dT/dx|_0 ≈ -kA (T0 - Tb)/(dx/2)
    const double Q_base = -p.k * Asec * (T(0) - p.Tb) / (0.5 * dx);

    return {xc, T, Q_base};
}
int main()
{
    
    FinParams params;
        params.L    = 0.10;    // 10 cm
        params.R    = 0.005;   // 5 mm
        params.k    = 200.0;   // W/m/K (e.g. aluminium-ish)
        params.h    = 100.0;    // W/m^2/K lateral
        params.hL   = 50.0;    // W/m^2/K tip
        params.Tb   = 373.15;  // K
        params.Tinf = 293.15;  // K
        params.n    = 100;      // number of cells

        auto sol = solve_fin_fvm(params);  

        std::cout << "Solved fin FVM with n=" << params.n << "\n";
        std::cout << "Base heat rate Q_base = " << sol.Q_base << " W\n";
        std::cout << "T(0.5*dx) = " << sol.T(0) << " K,  T(end) = " << sol.T(params.n - 1) << " K\n";

        // Write CSV: x, T
        std::ofstream out("fin_profile.csv");
        out << "x,T\n";
        for (int i = 0; i < params.n; ++i) {
            out << sol.x_center(i) << "," << sol.T(i) << "\n";
        }
        out.close();

        std::cout << "Wrote fin_profile.csv\n";
    return 0;
}