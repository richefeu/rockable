// Test of prepro/shapepack. The packings are read again from the conf-file, and every contact is computed with the
// functions of Rockable itself (Interaction::UpdateDispatcherPeriodic), by brute force on all the sub-elements: the
// contacts found by the packer are not trusted.
//
// Usage: test_ShapePacker shapes.txt

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

#include "Core/Interaction.hpp"
#include "Core/PeriodicCell.hpp"
#include "ShapePacker.hpp"

static int failures = 0;
static void check(bool ok, const std::string& what) {
  std::cout << (ok ? "  ok      " : "  FAILED  ") << what << '\n';
  if (!ok) failures++;
}

/// Counts the touching pairs of grains, walls excluded, and gives the largest overlap (walls included)
static size_t touchingPairs(const std::string& conf, const std::string& shp, bool periodic, double& maxOverlap) {
  std::map<std::string, Shape> shapes;
  std::ifstream is(shp);
  std::string token;
  while (is >> token) {
    if (token != "<") continue;
    Shape S;
    S.read(is);
    shapes[S.name] = S;
  }
  std::vector<Particle> P;
  PeriodicCell cell;
  size_t nDriven = 0;
  std::ifstream c(conf);
  std::string line;
  while (std::getline(c, line)) {
    std::istringstream l(line);
    l >> token;
    if (token == "h") l >> cell.h;
    if (token == "nDriven") l >> nDriven;
    if (token != "Particles") continue;
    while (std::getline(c, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream q(line);
      Particle p;
      std::string name;
      q >> name >> p.group >> p.cluster >> p.homothety >> p.pos >> p.vel >> p.acc >> p.Q >> p.vrot >> p.arot;
      p.shape = &shapes.at(name);
      P.push_back(p);
    }
  }
  if (periodic) cell.precomputeInverse();

  maxOverlap = 0.0;
  size_t nb = 0;
  for (size_t i = 0; i < P.size(); i++)
    for (size_t j = i + 1; j < P.size(); j++) {
      if (j < nDriven) continue;
      vec3r shift;
      if (periodic) shift = cell.getBranchCorrection(P[i].pos, P[j].pos);
      bool touch = false;
      auto test = [&](size_t a, size_t b, int type, size_t na, size_t nbb, const vec3r& sh) {
        for (size_t s = 0; s < na; s++)
          for (size_t t = 0; t < nbb; t++) {
            Interaction I(a, b, type, s, t, 0.0);
            I.jPeriodicShift = sh;
            if (!Interaction::UpdateDispatcherPeriodic[type](I, P[a], P[b]) || I.dn > 0.0) continue;
            touch = true;
            maxOverlap = std::max(maxOverlap, -I.dn);
          }
      };
      const Shape &A = *P[i].shape, &B = *P[j].shape;
      test(i, j, vvType, A.vertex.size(), B.vertex.size(), shift);
      test(i, j, veType, A.vertex.size(), B.edge.size(), shift);
      test(j, i, veType, B.vertex.size(), A.edge.size(), -shift);
      test(i, j, vfType, A.vertex.size(), B.face.size(), shift);
      test(j, i, vfType, B.vertex.size(), A.face.size(), -shift);
      test(i, j, eeType, A.edge.size(), B.edge.size(), shift);
      if (touch && i >= nDriven) nb++;
    }
  return nb;
}

static void packing(const std::string& title, const std::string& shapeFile, const std::string& options) {
  std::cout << title << '\n';
  ShapePacker P;
  std::istringstream is(options);
  P.target.read(is);
  P.target.shapeFile = shapeFile;
  P.target.verbose = false;
  P.init();
  P.run();
  P.saveConf("packed.conf", "packed.shp");
  const size_t wanted = (size_t)llround(0.5 * P.target.coordination * (double)P.size());

  double overlap = 0.0;
  const size_t nb = touchingPairs("packed.conf", "packed.shp", P.target.periodic, overlap);
  check(P.report.admissible, "admissible");
  // with a given cell, the solid fraction is only reached within the volume of one grain
  check(fabs(P.report.solidFraction - P.target.solidFraction) < (P.target.cellGiven ? 0.01 : 1e-9), "solid fraction");
  check(nb == P.report.nbPairs, "same touching pairs with the functions of Rockable: " + std::to_string(nb));
  check(nb + 2 >= wanted && nb <= wanted, "wanted number of touching pairs: " + std::to_string(wanted));
  check(overlap < 2.0e-5, "largest overlap: " + std::to_string(overlap));
  if (P.target.contactAnisoFree)
    std::cout << "          contact anisotropy (free): " << P.report.contactAniso << '\n';
  else
    check(fabs(P.report.contactAniso - P.target.contactAniso) < 0.25,
          "contact anisotropy: " + std::to_string(P.report.contactAniso));
  if (P.target.orientSpread >= 0.0) {
    // the grains only turn around their axis: the drawn orientations are kept
    check(fabs(P.report.orientSpread - P.report.orientSpreadInit) < 1e-6, "orientations kept");
    check(fabs(P.report.orientSpread - P.target.orientSpread) < 1.0 + 0.15 * P.target.orientSpread,
          "orientation spread: " + std::to_string(P.report.orientSpread) + " degrees");
  }
}

int main(int argc, char const* argv[]) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " shapes.txt\n";
    return 1;
  }
  try {
    packing("concave solids, periodic", argv[1],
            "shape ell 1 nbGrains 120 solidFraction 0.35 coordination 5 contactAnisotropy 0.8");
    packing("sheared periodic cell, jacks and cubes", argv[1],
            "shape jack 1 shape cube 1 h 5 1 0 0 5 0 0 0 5 solidFraction 0.3 coordination 4");
    packing("box with walls, polydisperse mixture", argv[1],
            "periodic 0 homothety 0.7 1.3 nbGrains 120 solidFraction 0.3 coordination 4");
    packing("aligned capsules, free contact anisotropy", argv[1],
            "shape capsule 1 nbGrains 120 solidFraction 0.45 coordination 3.5 orientationSpread 0 contactAnisotropy free");
    packing("concave solids, long axes spread around x", argv[1],
            "shape ell 1 nbGrains 120 solidFraction 0.35 coordination 4 orientationSpread 10 orientationAxis 1 0 0");
    packing("concave solids, with the local learning", argv[1],
            "shape ell 1 nbGrains 120 solidFraction 0.35 coordination 7 learning network learnGrains 60 learnPackings 20");
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
  std::cout << (failures ? "FAILED\n" : "PASSED\n");
  return failures ? 1 : 0;
}
