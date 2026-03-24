#pragma once
#include <vector>
#include <array>
#include <cassert>
#include <cmath>
#include <random>

struct StructuredMesh2D {
  // --------------------------
  // Types
  // --------------------------
  struct Face {
    int n0 = -1, n1 = -1;   // nodes (ordered)
    int cL = -1, cR = -1;   // left / right cells (-1 if boundary)
    int boundary_id = -1;   // 0:left 1:right 2:bottom 3:top, -1 internal
    // Optional: face normal/area/center can be derived or precomputed
  };

  // --------------------------
  // Public data
  // --------------------------
  int Nx = 0, Ny = 0;        // number of cells in x,y
  int Nnodes = 0, Ncells = 0;
  double x0 = 0, x1 = 1, y0 = 0, y1 = 1;
  double dx = 0, dy = 0;

  std::vector<double> x;     // node x coord, size Nnodes
  std::vector<double> y;     // node y coord, size Nnodes

  std::vector<std::array<int,4>> cell_nodes; // cell -> 4 node ids (Q1)
  std::vector<Face> faces;   // all faces (internal + boundary)

  // --------------------------
  // Construction
  // --------------------------
  StructuredMesh2D(int nx, int ny, double ax0, double ax1, double ay0, double ay1)
  : Nx(nx), Ny(ny), x0(ax0), x1(ax1), y0(ay0), y1(ay1)
  {
    assert(Nx > 0 && Ny > 0);
    dx = (x1 - x0) / double(Nx);
    dy = (y1 - y0) / double(Ny);

    build_nodes();
    build_cells();
    build_faces(); // face->nodes and face->cells
  }

  // --------------------------
  // Indexing helpers
  // --------------------------
  // Node (i,j) with i in [0..Nx], j in [0..Ny]
  inline int node_id(int i, int j) const {
    return i + (Nx + 1) * j;
  }
  // Cell (i,j) with i in [0..Nx-1], j in [0..Ny-1]
  inline int cell_id(int i, int j) const {
    return i + Nx * j;
  }

  // Optional: decode ids
  inline std::pair<int,int> cell_ij(int cid) const {
    int j = cid / Nx;
    int i = cid - j * Nx;
    return {i,j};
  }

  // --------------------------
  // Geometry utilities (lazy)
  // --------------------------
  inline std::array<double,2> node_xy(int nid) const {
    return {x[nid], y[nid]};
  }

  inline std::array<double,2> cell_center(int cid) const {
    auto ij = cell_ij(cid);
    double cx = x0 + (ij.first  + 0.5) * dx;
    double cy = y0 + (ij.second + 0.5) * dy;
    return {cx, cy};
  }

  inline std::array<double,2> face_center(int fid) const {
    const auto &f = faces[fid];
    double cx = 0.5 * (x[f.n0] + x[f.n1]);
    double cy = 0.5 * (y[f.n0] + y[f.n1]);
    return {cx, cy};
  }

  inline double face_length(int fid) const {
    const auto &f = faces[fid];
    double dx_ = x[f.n1] - x[f.n0];
    double dy_ = y[f.n1] - y[f.n0];
    return std::sqrt(dx_*dx_ + dy_*dy_);
  }

  // A consistent normal (not necessarily outward for both sides),
  // defined by rotating (n1-n0) by +90 degrees then normalizing.
  inline std::array<double,2> face_unit_normal(int fid) const {
    const auto &f = faces[fid];
    double tx = x[f.n1] - x[f.n0];
    double ty = y[f.n1] - y[f.n0];
    double nx_ = -ty;
    double ny_ =  tx;
    double L  = std::sqrt(nx_*nx_ + ny_*ny_);
    if (L == 0.0) return {0.0, 0.0};
    return {nx_/L, ny_/L};
  }

  // --------------------------
  // Iteration helpers
  // --------------------------
  inline bool is_boundary_face(int fid) const { return faces[fid].boundary_id != -1; }
  inline bool is_internal_face(int fid) const { return faces[fid].boundary_id == -1; }

private:
  void build_nodes() {
    Nnodes = (Nx + 1) * (Ny + 1);
    x.resize(Nnodes);
    y.resize(Nnodes);

    for (int j = 0; j <= Ny; ++j) {
      for (int i = 0; i <= Nx; ++i) {
        int nid = node_id(i,j);
        x[nid] = x0 + i * dx;
        y[nid] = y0 + j * dy;
      }
    }
    
/*
    std::mt19937 gen(42); // seed fixe pour reproductibilité
   std::uniform_real_distribution<double> dist(-0.5, 0.5);
  double epsx = 0.5 * dx;  // 10% de dx
  double epsy = 0.5 * dy;  // 10% de dy

for (int j = 0; j <= Ny; ++j) {
  for (int i = 0; i <= Nx; ++i) {

    int nid = node_id(i,j);

    double xx = x0 + i * dx;
    double yy = y0 + j * dy;

    if (i > 0 && i < Nx && j > 0 && j < Ny) {
      xx += epsx * dist(gen);
      yy += epsy * dist(gen);
    }

    x[nid] = xx;
    y[nid] = yy;
  }
}
  */
  
  }

  void build_cells() {
    Ncells = Nx * Ny;
    cell_nodes.resize(Ncells);

    // Node ordering per cell (counter-clockwise):
    // n00 = (i,  j)
    // n10 = (i+1,j)
    // n11 = (i+1,j+1)
    // n01 = (i,  j+1)
    for (int j = 0; j < Ny; ++j) {
      for (int i = 0; i < Nx; ++i) {
        int cid = cell_id(i,j);
        int n00 = node_id(i,   j);
        int n10 = node_id(i+1, j);
        int n11 = node_id(i+1, j+1);
        int n01 = node_id(i,   j+1);
        cell_nodes[cid] = {n00, n10, n11, n01};
      }
    }
  }

  void build_faces() {
    // We build:
    // 1) vertical faces (x-normal): (i, j) -- (i, j+1), i in [0..Nx], j in [0..Ny-1]
    // 2) horizontal faces (y-normal): (i, j) -- (i+1, j), i in [0..Nx-1], j in [0..Ny]
    //
    // Face adjacency:
    // - vertical face at (i,j) separates cell (i-1,j) and cell(i,j) when internal
    // - horizontal face at (i,j) separates cell (i,j-1) and cell(i,j) when internal
    faces.clear();
    faces.reserve( (Nx+1)*Ny + Nx*(Ny+1) );

    // Vertical faces
    for (int j = 0; j < Ny; ++j) {
      for (int i = 0; i <= Nx; ++i) {
        Face f;
        f.n0 = node_id(i, j);
        f.n1 = node_id(i, j+1);

        // left/right cells relative to increasing x
        int left  = (i > 0)  ? cell_id(i-1, j) : -1;
        int right = (i < Nx) ? cell_id(i,   j) : -1;
        f.cL = left;
        f.cR = right;

        if (i == 0)      f.boundary_id = 0; // left
        else if (i == Nx) f.boundary_id = 1; // right

        faces.push_back(f);
      }
    }

    // Horizontal faces
    for (int j = 0; j <= Ny; ++j) {
      for (int i = 0; i < Nx; ++i) {
        Face f;
        f.n0 = node_id(i,   j);
        f.n1 = node_id(i+1, j);

        // bottom/top cells relative to increasing y
        int bottom = (j > 0)  ? cell_id(i, j-1) : -1;
        int top    = (j < Ny) ? cell_id(i, j)   : -1;
        f.cL = bottom; // interpret cL="minus side"
        f.cR = top;    // interpret cR="plus side"

        if (j == 0)      f.boundary_id = 2; // bottom
        else if (j == Ny) f.boundary_id = 3; // top

        faces.push_back(f);
      }
    }
  }
};


#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <stdexcept>

inline void tecplot_export_structuredmesh2d_cell(
    const StructuredMesh2D& mesh,
    const std::vector<double>& phi,          // size = mesh.Ncells
    const std::string& filename,
    const std::string& varname = "phi",
    const std::string& title   = "StructuredMesh2D_FE")
{
  if ((int)phi.size() != mesh.Ncells)
    throw std::runtime_error("phi must have size mesh.Ncells (cell-centered).");

  std::ofstream out(filename);
  if (!out) throw std::runtime_error("Cannot open file: " + filename);

  out << std::setprecision(16);

  const int N = mesh.Nnodes;
  const int E = mesh.Ncells;

  out << "TITLE = \"" << title << "\"\n";
  out << "VARIABLES = \"X\" \"Y\" \"" << varname << "\"\n";

  out << "ZONE T=\"" << title << "\""
      << " N=" << N
      << " E=" << E
      << " DATAPACKING=BLOCK"
      << " ZONETYPE=FEQUADRILATERAL\n";

  // var #3 is per element
  out << "VARLOCATION=([3]=CELLCENTERED)\n";

  // X nodal
  for (int i = 0; i < N; ++i) out << mesh.x[i] << "\n";
  // Y nodal
  for (int i = 0; i < N; ++i) out << mesh.y[i] << "\n";
  // phi cell-centered (one per element)
  for (int c = 0; c < E; ++c) out << phi[c] << "\n";

  // Connectivity (Tecplot is 1-based)
  // mesh.cell_nodes[c] are 0-based indices
  for (int c = 0; c < E; ++c) {
    const auto& cn = mesh.cell_nodes[c]; // std::array<int,4>
    out << (cn[0] + 1) << " "
        << (cn[1] + 1) << " "
        << (cn[2] + 1) << " "
        << (cn[3] + 1) << "\n";
  }
}
