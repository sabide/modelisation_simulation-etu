#include <iostream>
#include "StructuredMesh2D.hpp"


#include <Eigen/Sparse>
#include <vector>
#include <functional>
#include <cmath>

using SpMat   = Eigen::SparseMatrix<double>;
using Triplet = Eigen::Triplet<double>;



inline void assemble_fv_diffusion_dirichlet(
    const StructuredMesh2D& mesh, // le maillage 
    SpMat& A, // la matrice sparse
    Eigen::VectorXd& b, // le vecteur second membre
    double kappa, // la diffusivité 
    const std::function<double(double,double,int /*boundary_id*/)> &gD, // condition aux limites analytique
    const std::function<double(double,double)> &f = nullptr)  // terme source analytique
{

  const int n = mesh.Ncells; // les inconnues sont cell-centered
  b = Eigen::VectorXd::Zero(n); // initialise à 0

  // Source volumique cell-centered (optionnel)
  if (f) {
    const double V = mesh.dx * mesh.dy;
    for (int c = 0; c < n; ++c) {
      auto cc = mesh.cell_center(c);
      b[c] += f(cc[0], cc[1]) * V;
    }
  }

  std::vector<Triplet> T;
  T.reserve(mesh.faces.size() * 4);

  auto add = [&](int i, int j, double v) {
    T.emplace_back(i, j, v); // Eigen additionnera les doublons
  };

  // itération sur les faces
  for (int fid = 0; fid < (int)mesh.faces.size(); ++fid) {
    const auto &face = mesh.faces[fid]; // je récupére la face 

    const double Af = mesh.face_length(fid); // aire de la face
    const auto  xf  = mesh.face_center(fid); // le barycentre de la face

    if (face.boundary_id == -1) { // si tu es une face interne on utilise un flux diffusif

     // ---------- Face interne : flux diff = -k Af (uR-uL)/d ----------
      const int L = face.cL;
      const int R = face.cR;

      auto xL = mesh.cell_center(L); // coords de la cellule de gauche
      auto xR = mesh.cell_center(R); // coords de la cellule de droite

      const double d = std::hypot(xR[0]-xL[0], xR[1]-xL[1]); // distance entre les deux barycentres

      const double a = kappa * Af / d; // 

      // Contribution sur L et R (matrice symétrique) // attention aux signes 
      add(L, L, +a) ; add(L, R, -a) ;
      add(R, R, +a) ; add(R, L, -a);

    } else {
      // ---------- Face frontière Dirichlet : flux = -k Af (g - uC)/d = - k Af g / d + uC/d ----------
      // => ajoute a*uC au diag et a*g au RHS
      const int C = (face.cL >= 0) ? face.cL : face.cR; // on récupére le n° de cellule 

      auto xC = mesh.cell_center(C);
      const double d = std::hypot(xf[0]-xC[0], xf[1]-xC[1]); 

      const double a = kappa * Af / d;
      const double g = gD(xf[0], xf[1], face.boundary_id); // on récupère la valeur à la frontiére.

      add(C, C, a);
      b[C] += a * g;
    }
  }

  A.resize(n, n);
  A.setFromTriplets(T.begin(), T.end(),
                    [](double a, double b){ return a + b; });
  A.makeCompressed();
}


int main() {
  StructuredMesh2D mesh(128,128, 0.0, 1.0, 0.0, 1.0);


SpMat A;
Eigen::VectorXd b;

auto scm = [&](double x, double y) {
  return 2*pow(2*M_PI,2)*cos(2*M_PI*x)*cos(2*M_PI*y);   
};

auto gD = [&](double x, double y, int bid) {
  // 0:left 1:right 2:bottom 3:top
  //if (bid == 0) return 1.0; // u=1 à gauche
  return cos(2*M_PI*x)*cos(2*M_PI*y);              // u=0 ailleurs
};



assemble_fv_diffusion_dirichlet(mesh, A, b, 1.0, gD, scm);

// Solve
Eigen::ConjugateGradient<SpMat, Eigen::Lower|Eigen::Upper> cg;
cg.compute(A);
Eigen::VectorXd u = cg.solve(b);

// conversion en vector
std::vector<double> v(u.size());
for (int i = 0; i < u.size(); ++i)
    v[i] = u[i];

tecplot_export_structuredmesh2d_cell(mesh, v, "phi_fequad.dat", "phi");


  std::cout << "Ncells=" << mesh.Ncells
            << " Nnodes=" << mesh.Nnodes
            << " Nfaces=" << mesh.faces.size() << "\n";

  int nb_faces = mesh.faces.size();   
  for (int face_id = 0; face_id  < nb_faces; ++face_id) {
    auto &face = mesh.faces[face_id];
   
    if (mesh.is_internal_face(face_id)) { // c'est une face intérieure
       int cL = face.cL;
       int cR = face.cR;

        auto coord_w = mesh.cell_center(cL);
        auto coord_e = mesh.cell_center(cR);
//          std::cout << face.cL <<" "<< face.cR  << std::endl;
//          std::cout << face_id << " " << coord_w[0] << " " << coord_w[1] << std::endl;
          
    }
    else{
        auto n=mesh.face_unit_normal(face_id);
         std::cout << face_id << " " << n[0] << " " << n[1] << std::endl;
  }
}


  for (int fid = 0; fid < (int)mesh.faces.size(); ++fid) {
    const auto &f = mesh.faces[fid];

    if (mesh.is_internal_face(fid)) {
      int c0 = f.cL;
      int c1 = f.cR;

      // Exemple: contribution type diffusion (très schématique)
      // A(c0,c0)+=k; A(c0,c1)-=k; A(c1,c1)+=k; A(c1,c0)-=k;
      // où k dépend de longueur face / distance centres, etc.
    } else {
      // BC selon f.boundary_id (0 left,1 right,2 bottom,3 top)
      // Exemple: Dirichlet/Neumann, ajout dans RHS ou diag
    }
  }
}