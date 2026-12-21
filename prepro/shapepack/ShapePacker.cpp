//  Copyright or © or Copr. Rockable
//
//  vincent.richefeu@3sr-grenoble.fr
//
//  This software is a computer program whose purpose is
//    (i)  to hold sphero-polyhedral shapes,
//    (ii) to manage breakable interfaces.
//  It is developed for an ACADEMIC USAGE
//
//  This software is governed by the CeCILL-B license under French law and
//  abiding by the rules of distribution of free software.  You can  use,
//  modify and/ or redistribute the software under the terms of the CeCILL-B
//  license as circulated by CEA, CNRS and INRIA at the following URL
//  "http://www.cecill.info".
//
//  As a counterpart to the access to the source code and  rights to copy,
//  modify and redistribute granted by the license, users are provided only
//  with a limited warranty  and the software's author,  the holder of the
//  economic rights,  and the successive licensors  have only  limited
//  liability.
//
//  In this respect, the user's attention is drawn to the risks associated
//  with loading,  using,  modifying and/or developing or reproducing the
//  software by the user in light of its specific status of free software,
//  that may mean  that it is complicated to manipulate,  and  that  also
//  therefore means  that it is reserved for developers  and  experienced
//  professionals having in-depth computer knowledge. Users are therefore
//  encouraged to load and test the software's suitability as regards their
//  requirements in conditions enabling the security of their systems and/or
//  data to be ensured and,  more generally, to use and operate it in the
//  same conditions as regards security.
//
//  The fact that you are presently reading this means that you have had
//  knowledge of the CeCILL-B license and that you accept its terms.

#include "ShapePacker.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>
#include <mutex>
#include <sstream>
#include <stdexcept>

#include "Core/ShapeSDF.hpp"

// The sums are made by blocks of fixed size, so that the result does not depend on the number of
// threads: a given seed always gives the same packing.
template <typename Func>
static double blockSum(size_t n, Func f) {
  const size_t B = 1024;
  const size_t nb = (n + B - 1) / B;
  std::vector<double> part(nb, 0.0);
#pragma omp parallel for schedule(static)
  for (size_t b = 0; b < nb; b++) {
    double s = 0.0;
    for (size_t k = b * B; k < std::min(n, (b + 1) * B); k++) s += f(k);
    part[b] = s;
  }
  double sum = 0.0;
  for (double p : part) sum += p;
  return sum;
}

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static double P2(double c) { return 0.5 * (3.0 * c * c - 1.0); }

// ==================================================================================================
//  INPUT / OUTPUT
// ==================================================================================================

bool PackTargets::set(const std::string& key, std::istream& is) {
  if (key == "shapeFile") {
    is >> shapeFile;
  } else if (key == "shape") {
    std::string name;
    double p;
    is >> name >> p;
    shapes.push_back({name, p});
  } else if (key == "homothety") {
    is >> hmin >> hmax;
  } else if (key == "periodic") {
    is >> periodic;
  } else if (key == "nbGrains") {
    is >> nbGrains;
  } else if (key == "solidFraction") {
    is >> solidFraction;
  } else if (key == "boxSize") {
    vec3r L;
    is >> L;
    h = mat9r(L.x, 0, 0, 0, L.y, 0, 0, 0, L.z);
    cellGiven = true;
  } else if (key == "h") {
    is >> h;
    cellGiven = true;
  } else if (key == "boxRatio") {
    is >> boxRatio;
  } else if (key == "coordination") {
    is >> coordination;
  } else if (key == "contactAnisotropy") {
    std::string v;
    is >> v;
    contactAnisoFree = (v == "free");
    if (!contactAnisoFree) {
      try {
        contactAniso = std::stod(v);
      } catch (...) {
        throw std::runtime_error("contactAnisotropy takes a number or 'free'");
      }
    }
  } else if (key == "orientation") {
    is >> orientAniso;
  } else if (key == "orientationSpread") {
    is >> orientSpread;
  } else if (key == "orientationAxis") {
    is >> orientAxis;
    orientAxisGiven = true;
  } else if (key == "orientationLock") {
    is >> orientLock;
  } else if (key == "shapeAxis") {
    is >> shapeAxis;
    if (shapeAxis != "long" && shapeAxis != "middle" && shapeAxis != "short")
      throw std::runtime_error("shapeAxis must be long, middle or short");
  } else if (key == "axis") {
    is >> axis;
  } else if (key == "connected") {
    is >> connected;
  } else if (key == "tolerance") {
    is >> tol;
  } else if (key == "margin") {
    is >> margin;
  } else if (key == "reach") {
    is >> reach;
  } else if (key == "rounds") {
    is >> rounds;
  } else if (key == "seed") {
    is >> seed;
  } else if (key == "learning") {
    is >> learning;
    if (learning != "none" && learning != "logistic" && learning != "network")
      throw std::runtime_error("learning must be none, logistic or network");
  } else if (key == "learnGrains") {
    is >> learnGrains;
  } else if (key == "learnPackings") {
    is >> learnPackings;
  } else if (key == "verbose") {
    is >> verbose;
  } else {
    return false;
  }
  if (is.fail()) throw std::runtime_error("cannot read the value of keyword '" + key + "'");
  return true;
}

void PackTargets::read(std::istream& is) {
  std::string key;
  while (is >> key) {
    if (key[0] == '#') {
      std::getline(is, key);
      continue;
    }
    if (!set(key, is)) throw std::runtime_error("unknown keyword '" + key + "'");
  }
}

void PackReport::write(std::ostream& os) const {
  os << "grown " << grown << '\n'
     << "admissible " << admissible << '\n'
     << "solidFraction " << solidFraction << '\n'
     << "coordination " << coordination << '\n'
     << "touchingPairs " << nbPairs << '\n'
     << "contacts " << nbContacts << '\n'
     << "wallContacts " << nbWallContacts << '\n'
     << "contactAnisotropy " << contactAniso << '\n'
     << "fabric " << fabric << '\n'
     << "nematicOrderInit " << nematicInit << '\n'
     << "nematicOrder " << nematic << '\n'
     << "orientationSpreadInit " << orientSpreadInit << '\n'
     << "orientationSpread " << orientSpread << '\n'
     << "maxOverlap " << maxOverlap << '\n'
     << "maxTouchingDistance " << maxGap << '\n'
     << "isolatedGrains " << isolated << '\n'
     << "clusters " << clusters << '\n'
     << "crossings " << crossings << '\n'
     << "learnOpen " << learnOpen << '\n'
     << "learnThreshold " << learnThreshold << '\n'
     << "timeLearning " << timeLearning << '\n'
     << "timeGrowth " << timeGrowth << '\n'
     << "time " << time << '\n';
}

void ShapePacker::log(const std::string& msg) const {
  if (target.verbose) std::cerr << "@shapepack, " << msg << std::endl;
}

// ==================================================================================================
//  INITIALISATION
// ==================================================================================================

// The mass properties that are not in the file are computed with rand() (Monte Carlo): the library is read once, so
// that the small packings of the learning, made in parallel, share the same shapes and the result does not depend on
// the threads
static std::vector<Shape> shapeLibrary(const std::string& file) {
  static std::mutex mutex;
  static std::map<std::string, std::vector<Shape> > cache;
  std::lock_guard<std::mutex> lock(mutex);
  auto it = cache.find(file);
  if (it != cache.end()) return it->second;

  std::ifstream is(file);
  if (!is) throw std::runtime_error("cannot read the shape file '" + file + "'");
  std::vector<Shape> lib;
  std::string token;
  while (is >> token) {
    if (token != "<") continue;
    Shape S;
    S.read(is);
    if (S.preCompDone == 'n') {
      S.massProperties();
      S.preCompDone = 'y';
    }
    lib.push_back(S);
  }
  cache[file] = lib;
  return lib;
}

void ShapePacker::loadBodies() {
  std::vector<Shape> lib = shapeLibrary(target.shapeFile);
  if (target.shapes.empty()) {
    for (const Shape& S : lib) target.shapes.push_back({S.name, 1.0});
  }

  bodies.clear();
  for (const auto& wanted : target.shapes) {
    auto it = std::find_if(lib.begin(), lib.end(), [&](const Shape& S) { return S.name == wanted.first; });
    if (it == lib.end()) throw std::runtime_error("shape '" + wanted.first + "' not found in " + target.shapeFile);
    if (it->vertex.empty() || it->radius <= 0.0 || it->volume <= 0.0)
      throw std::runtime_error("shape '" + wanted.first + "' needs vertices, a radius and a volume");

    Body B;
    B.shape = *it;
    const Shape& S = B.shape;
    B.bmin = B.bmax = S.vertex[0];
    for (const vec3r& v : S.vertex) {
      B.Rmax = std::max(B.Rmax, norm(v) + S.radius);
      for (int d = 0; d < 3; d++) {
        B.bmin[d] = std::min(B.bmin[d], v[d]);
        B.bmax[d] = std::max(B.bmax[d], v[d]);
      }
    }
    vec3r len = B.bmax - B.bmin;
    int longest = (len.x >= len.y && len.x >= len.z) ? 0 : (len.y >= len.z ? 1 : 2);
    B.longAxis.reset();
    B.longAxis[longest] = 1.0;
    // the shapes are written in their principal frame: I/m gives the moments of the axes x, y and z
    {
      const vec3r& I = S.inertia_mass;
      int order[3] = {0, 1, 2};
      std::sort(order, order + 3, [&](int a, int b) { return I[a] < I[b]; });
      const int pick = target.shapeAxis == "long" ? 0 : (target.shapeAxis == "middle" ? 1 : 2);
      const int ax = order[pick];
      B.mainAxis.reset();
      B.mainAxis[ax] = 1.0;
      // the axis is unique if its moment differs from the two others (1 %)
      B.oriented = true;
      for (int d = 0; d < 3; d++)
        if (d != ax && fabs(I[d] - I[ax]) <= 0.01 * std::max(I[d], I[ax])) B.oriented = false;
      if (I[ax] <= 0.0) B.oriented = false;
    }

    double shortestEdge = 1e300;
    for (const auto& e : S.edge) {
      vec3r a = S.vertex[e.first], b = S.vertex[e.second];
      B.ec.push_back(0.5 * (a + b));
      B.er.push_back(0.5 * norm(b - a));
      shortestEdge = std::min(shortestEdge, norm(b - a));
    }
    for (const auto& f : S.face) {
      FaceData D;
      vec3r c;
      for (size_t id : f) c += S.vertex[id];
      c /= (double)f.size();
      double r = 0.0;
      for (size_t id : f) r = std::max(r, norm(S.vertex[id] - c));
      B.fc.push_back(c);
      B.fr.push_back(r);
      // same frame as in Interaction.cpp
      D.p0 = S.vertex[f[0]];
      D.v1 = S.vertex[f[1]] - D.p0;
      D.v1.normalize();
      D.n = cross(D.v1, S.vertex[f.back()] - D.p0);
      D.n.normalize();
      D.v2 = cross(D.n, D.v1);
      for (size_t id : f) {
        D.a.push_back((S.vertex[id] - D.p0) * D.v1);
        D.b.push_back((S.vertex[id] - D.p0) * D.v2);
      }
      B.faces.push_back(D);
    }
    if (!S.edge.empty() && pow(shortestEdge * target.hmin, 4) < 1e-10)
      std::cerr << "@shapepack, WARNING: the edges of shape " << S.name << " are short (" << shortestEdge * target.hmin
                << "). Rockable ignores an edge-edge contact when |Ei|^2 |Ej|^2 sin^2 < 1e-12 (absolute value), so "
                   "some of the contacts will not be seen. Use a larger unit of length.\n";
    bodies.push_back(B);
  }
}

vec3r ShapePacker::randomDirectionWatson(double k, const vec3r& d, const std::function<double()>& u01) const {
  // rejection on c = cos(theta), p(c) ~ exp(k c^2)
  double c;
  if (k <= 50.0) {
    do {
      c = 2.0 * u01() - 1.0;
    } while (u01() > exp(k > 0.0 ? k * (c * c - 1.0) : k * c * c));
  } else {  // concentrated: |c| is drawn from exp(k (c - 1)) >= exp(k (c^2 - 1)), accepted with exp(-k c (1 - c))
    do {
      c = 1.0 + std::log(1.0 - u01() * (1.0 - exp(-k))) / k;
    } while (u01() > exp(-k * c * (1.0 - c)));
    if (u01() < 0.5) c = -c;
  }
  double s = sqrt(std::max(0.0, 1.0 - c * c)), phi = 2.0 * M_PI * u01();
  vec3r t = (fabs(d.x) < 0.9) ? vec3r(1, 0, 0) : vec3r(0, 1, 0);
  vec3r e1 = cross(d, t);
  e1.normalize();
  vec3r e2 = cross(d, e1);
  return c * d + s * cos(phi) * e1 + s * sin(phi) * e2;
}

/// <theta^2> for the density exp(k cos^2 theta) of an axis (theta in [0, pi/2])
static double meanTheta2(double k) {
  const int n = 20000;  // Simpson
  const double h = 0.5 * M_PI / n;
  double num = 0.0, den = 0.0;
  for (int i = 0; i <= n; i++) {
    double t = i * h, c = cos(t);
    double w = (i == 0 || i == n) ? 1.0 : (i % 2 ? 4.0 : 2.0);
    double f = w * exp(k > 0.0 ? k * (c * c - 1.0) : k * c * c) * sin(t);
    num += f * t * t;
    den += f;
  }
  return num / den;
}

/// The concentration k of the Watson density exp(k (u.e)^2) such that sqrt(<theta^2> / 2) = sigma (in radians).
/// For a small sigma, the two components of the tilt are Gaussian with the deviation sigma, and k = 1 / (2 sigma^2)
double ShapePacker::watsonFromSpread(double sigma) {
  const double kmax = 1.0e5;
  if (sqrt(0.5 * meanTheta2(kmax)) >= sigma) return 1.0 / (2.0 * sigma * sigma);
  double lo = std::log(1.0e-8), hi = std::log(kmax);  // sigma decreases as k increases
  for (int it = 0; it < 100; it++) {
    double mid = 0.5 * (lo + hi);
    if (sqrt(0.5 * meanTheta2(exp(mid))) > sigma)
      lo = mid;
    else
      hi = mid;
  }
  return exp(0.5 * (lo + hi));
}

void ShapePacker::init() {
  if (!target.contactAnisoFree && (target.contactAniso < -1.0 || target.contactAniso > 2.0))
    throw std::runtime_error("contactAnisotropy must be in [-1, 2], otherwise the density of normals is negative");
  if (target.hmin <= 0.0 || target.hmax < target.hmin) throw std::runtime_error("bad range of homothety");
  target.axis.normalize();
  if (!target.orientAxisGiven) target.orientAxis = target.axis;
  if (norm(target.orientAxis) == 0.0) throw std::runtime_error("orientationAxis is zero");
  target.orientAxis.normalize();
  const double sigmaIso = sqrt(0.5 * (M_PI - 2.0)) * 180.0 / M_PI;  // isotropic orientations: 43.3 degrees
  if (target.orientSpread >= 0.0 && target.orientAniso != 0.0)
    throw std::runtime_error("give either orientation or orientationSpread, not both");
  if (target.orientSpread >= sigmaIso)
    throw std::runtime_error("orientationSpread must be smaller than " + std::to_string(sigmaIso) +
                             " degrees (isotropic orientations)");
  loadBodies();
  const bool orient = target.orientSpread >= 0.0 || target.orientAniso != 0.0;
  double kOrient = target.orientAniso;
  if (target.orientSpread > 0.0) kOrient = watsonFromSpread(target.orientSpread * M_PI / 180.0);
  if (orient) {
    for (const Body& B : bodies)
      if (!B.oriented)
        std::cerr << "@shapepack, WARNING: the " << target.shapeAxis << " axis of shape " << B.shape.name
                  << " is not unique (equal moments of inertia): its orientation is left at random\n";
    std::ostringstream os;
    os << "orientation: " << target.shapeAxis << " axis, concentration k = " << kOrient
       << (target.orientSpread == 0.0 ? " (aligned)" : "");
    log(os.str());
  }
  lockAxis = orient && target.orientLock;

  std::mt19937_64 engine(target.seed);
  std::uniform_real_distribution<double> dist(0.0, 1.0);
  std::function<double()> u01 = [&]() { return dist(engine); };

  double sumP = 0.0;
  for (auto& s : target.shapes) sumP += s.second;

  if (target.cellGiven) {
    cellVolume = fabs(target.h.det());
    if (cellVolume <= 0.0) throw std::runtime_error("the cell has no volume");
    if (!target.periodic && (target.h.xy != 0 || target.h.xz != 0 || target.h.yx != 0 || target.h.yz != 0 ||
                             target.h.zx != 0 || target.h.zy != 0))
      throw std::runtime_error("a box with walls must be a cuboid");
  } else if (target.nbGrains == 0) {
    throw std::runtime_error("give at least two of: nbGrains, solidFraction, boxSize (or h)");
  }

  // draw the grains
  grains.clear();
  double Vs = 0.0;
  while (true) {
    if (target.nbGrains > 0 ? grains.size() >= target.nbGrains : Vs >= target.solidFraction * cellVolume) break;
    Grain G;
    double p = u01() * sumP;
    while (G.body + 1 < (int)bodies.size() && p > target.shapes[G.body].second) p -= target.shapes[G.body++].second;
    G.h0 = target.hmin + (target.hmax - target.hmin) * u01();
    const Body& B = bodies[G.body];
    Vs += B.shape.volume * G.h0 * G.h0 * G.h0;
    // an axis is drawn first, then the rotation around it
    const bool controlled = orient && B.oriented;
    const vec3r a = controlled ? B.mainAxis : B.longAxis;
    vec3r u;
    if (!controlled)
      u = randomDirectionWatson(0.0, target.axis, u01);
    else if (target.orientSpread == 0.0)
      u = (u01() < 0.5 ? 1.0 : -1.0) * target.orientAxis;
    else
      u = randomDirectionWatson(kOrient, target.orientAxis, u01);
    double half = M_PI * u01();
    quat spin(sin(half) * a, cos(half));
    quat swing;
    if (a * u > -0.999999999)
      swing.set_from_to(a, u);
    else
      swing = quat(cross(a, vec3r(a.y, a.z, a.x)), 0.0);
    G.Q = swing * spin;
    G.Q.normalize();
    grains.push_back(G);
  }
  if (grains.size() < 2) throw std::runtime_error("less than two grains");

  if (!target.cellGiven) {
    double k = cbrt(Vs / target.solidFraction / (target.boxRatio.x * target.boxRatio.y * target.boxRatio.z));
    target.h = mat9r(k * target.boxRatio.x, 0, 0, 0, k * target.boxRatio.y, 0, 0, 0, k * target.boxRatio.z);
    cellVolume = Vs / target.solidFraction;
  }
  h = target.h;
  hinv = h.get_inverse();
  scale = 1.0;
  meanRmax = 0.0;
  biggest = 0.0;
  smallestMinkowski = 1e300;
  for (size_t i = 0; i < grains.size(); i++) {
    meanRmax += Rm(i);
    biggest = std::max(biggest, Rm(i));
    smallestMinkowski = std::min(smallestMinkowski, R(i));
  }
  meanRmax /= (double)grains.size();

  vec3r width(1.0 / norm(vec3r(hinv.xx, hinv.xy, hinv.xz)), 1.0 / norm(vec3r(hinv.yx, hinv.yy, hinv.yz)),
              1.0 / norm(vec3r(hinv.zx, hinv.zy, hinv.zz)));
  double wmin = std::min(width.x, std::min(width.y, width.z));
  // With a width of 4 Rmax, a grain cannot touch two images of the same neighbour, and the image given by
  // PeriodicCell::getBranchCorrection is the good one
  if (target.periodic && wmin < 4.0 * biggest * (1.0 + 1e-6))
    throw std::runtime_error("the periodic cell is too small: its smallest width is " + std::to_string(wmin) +
                             " and it must be larger than 4 Rmax = " + std::to_string(4.0 * biggest));
  if (!target.periodic && wmin < 2.0 * biggest) throw std::runtime_error("the box is smaller than the largest grain");

  voff.assign(grains.size() + 1, 0);
  for (size_t i = 0; i < grains.size(); i++) voff[i + 1] = voff[i] + bodies[grains[i].body].shape.vertex.size();
  wv.resize(voff.back());
  axes.resize(grains.size());
  F.resize(grains.size());
  T.resize(grains.size());

  report = PackReport();
  report.solidFraction = Vs / cellVolume;
  std::ostringstream os;
  os << grains.size() << " grains, solid fraction " << report.solidFraction << ", smallest width of the cell "
     << wmin / meanRmax << " <Rmax>";
  log(os.str());

  placeDilute();
  report.nematicInit = nematicOrder();
  report.orientSpreadInit = orientationSpread();
}

/// Random sequential addition of the spheres of radius Rmax, with a size that makes it easy
void ShapePacker::placeDilute() {
  double Vspheres = 0.0;
  for (size_t i = 0; i < grains.size(); i++) Vspheres += 4.0 / 3.0 * M_PI * pow(Rm(i), 3);
  scale = std::min(0.95, cbrt(0.2 * cellVolume / Vspheres));

  std::mt19937_64 engine(target.seed + 1);
  std::uniform_real_distribution<double> u01(0.0, 1.0);

  std::vector<size_t> order(grains.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return Rm(a) > Rm(b); });

  while (true) {
    int nc[3];
    for (int d = 0; d < 3; d++) {
      vec3r row = (d == 0) ? vec3r(hinv.xx, hinv.xy, hinv.xz)
                           : (d == 1 ? vec3r(hinv.yx, hinv.yy, hinv.yz) : vec3r(hinv.zx, hinv.zy, hinv.zz));
      nc[d] = std::max(1, std::min(400, (int)floor(1.0 / norm(row) / (2.0 * biggest * scale))));
    }
    std::vector<std::vector<size_t> > cells((size_t)nc[0] * nc[1] * nc[2]);
    bool ok = true;
    for (size_t i : order) {
      bool placed = false;
      for (int trial = 0; trial < 2000 && !placed; trial++) {
        vec3r s(u01(engine), u01(engine), u01(engine));
        if (!target.periodic) {
          double m[3] = {Rm(i) / h.xx, Rm(i) / h.yy, Rm(i) / h.zz};
          for (int d = 0; d < 3; d++) s[d] = m[d] + (1.0 - 2.0 * m[d]) * s[d];
        }
        vec3r x = h * s;
        int c[3];
        for (int d = 0; d < 3; d++) c[d] = std::min(nc[d] - 1, (int)(s[d] * nc[d]));
        bool free = true;
        for (int dx = -1; dx <= 1 && free; dx++)
          for (int dy = -1; dy <= 1 && free; dy++)
            for (int dz = -1; dz <= 1 && free; dz++) {
              int q[3] = {c[0] + dx, c[1] + dy, c[2] + dz};
              bool out = false;
              for (int d = 0; d < 3; d++) {
                if (q[d] < 0 || q[d] >= nc[d]) {
                  if (!target.periodic) out = true;
                  q[d] = (q[d] + nc[d]) % nc[d];
                }
              }
              if (out) continue;
              for (size_t j : cells[((size_t)q[0] * nc[1] + q[1]) * nc[2] + q[2]]) {
                vec3r r = x - grains[j].x;
                if (target.periodic) {
                  vec3r sr = hinv * r;
                  r -= h * vec3r(std::round(sr.x), std::round(sr.y), std::round(sr.z));
                }
                if (norm2(r) < pow(Rm(i) + Rm(j), 2)) {
                  free = false;
                  break;
                }
              }
            }
        if (!free) continue;
        grains[i].x = x;
        cells[((size_t)c[0] * nc[1] + c[1]) * nc[2] + c[2]].push_back(i);
        placed = true;
      }
      if (!placed) {
        ok = false;
        break;
      }
    }
    if (ok) break;
    scale *= 0.9;
  }
  log("dilute state, size of the grains = " + std::to_string(scale));
}

// ==================================================================================================
//  GEOMETRY
// ==================================================================================================

void ShapePacker::updateFrames() {
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < grains.size(); i++) {
    const quat& Q = grains[i].Q;
    axes[i] = {Q * vec3r(1, 0, 0), Q * vec3r(0, 1, 0), Q * vec3r(0, 0, 1)};
    const double k = H(i);
    const auto& v = bodies[grains[i].body].shape.vertex;
    vec3r* w = &wv[voff[i]];
    for (size_t n = 0; n < v.size(); n++)
      w[n] = k * (v[n].x * axes[i][0] + v[n].y * axes[i][1] + v[n].z * axes[i][2]);
  }
}

/// Distance between two elements, with the definitions of Interaction::UpdateDispatcher.
/// Returns false when the contact does not exist, or when dn > cut
bool ShapePacker::hit(const Pair& p, const Sub& s, double cut, Hit& out) const {
  const size_t i = p.i, j = p.j;
  const vec3r D = grains[j].x + p.shift - grains[i].x;
  const double Ri = R(i), Rj = R(j), sum = Ri + Rj;
  const double far = sum + cut;
  const vec3r* vi = &wv[voff[i]];
  const vec3r* vj = &wv[voff[j]];

  // vertex P against edge (A, B); n from the edge to the vertex
  auto vertexEdge = [&](const vec3r& P, const vec3r& A, const vec3r& B, vec3r& n, double& d) {
    vec3r E = B - A;
    vec3r v = P - A;
    double r = (v * E) / (E * E);
    if (r <= 0.0 || r >= 1.0) return false;
    n = v - r * E;
    d = norm(n);
    if (d > far || d == 0.0) return false;
    n /= d;
    return true;
  };

  // vertex at P relative to the centre of grain g, against the face f of g
  auto vertexFace = [&](const vec3r& P, size_t g, size_t f, vec3r& n, double& d) {
    const auto& ax = axes[g];
    const FaceData& fd = bodies[grains[g].body].faces[f];
    const double k = 1.0 / H(g);
    vec3r q(k * (P * ax[0]) - fd.p0.x, k * (P * ax[1]) - fd.p0.y, k * (P * ax[2]) - fd.p0.z);
    double dist = q * fd.n;
    double sign = dist < 0.0 ? -1.0 : 1.0;
    d = sign * dist * H(g);
    if (d > far || d == 0.0) return false;
    double o1 = q * fd.v1, o2 = q * fd.v2;
    bool odd = false;
    size_t nb = fd.a.size();
    for (size_t a = 0, b = 1; a < nb; a++, b++) {
      if (b == nb) b = 0;
      double pa2 = fd.b[a], pb2 = fd.b[b];
      if ((pa2 < o2 && pb2 >= o2) || (pb2 < o2 && pa2 >= o2)) {
        if (fd.a[a] + (o2 - pa2) / (pb2 - pa2) * (fd.a[b] - fd.a[a]) < o1) odd = !odd;
      }
      if (b == 0) break;
    }
    if (!odd) return false;
    n = sign * (fd.n.x * ax[0] + fd.n.y * ax[1] + fd.n.z * ax[2]);
    return true;
  };

  double d = 0.0;
  vec3r n;
  switch (s.type) {
    case VV: {
      n = vi[s.isub] - D - vj[s.jsub];
      double d2 = norm2(n);
      if (d2 > far * far || d2 == 0.0) return false;
      d = sqrt(d2);
      n /= d;
      out.a = vi[s.isub] - n * (Ri + 0.5 * (d - sum));
    } break;
    case VE: {
      const auto& e = bodies[grains[j].body].shape.edge[s.jsub];
      if (!vertexEdge(vi[s.isub] - D, vj[e.first], vj[e.second], n, d)) return false;
      out.a = vi[s.isub] - n * (Ri + 0.5 * (d - sum));
    } break;
    case EV: {
      const auto& e = bodies[grains[i].body].shape.edge[s.isub];
      if (!vertexEdge(D + vj[s.jsub], vi[e.first], vi[e.second], n, d)) return false;
      out.a = D + vj[s.jsub] - n * (Rj + 0.5 * (d - sum));
      n = -n;
    } break;
    case VF: {
      if (!vertexFace(vi[s.isub] - D, j, s.jsub, n, d)) return false;
      out.a = vi[s.isub] - n * (Ri + 0.5 * (d - sum));
    } break;
    case FV: {
      if (!vertexFace(D + vj[s.jsub], i, s.isub, n, d)) return false;
      out.a = D + vj[s.jsub] - n * (Rj + 0.5 * (d - sum));
      n = -n;
    } break;
    case EE: {
      const auto& ei = bodies[grains[i].body].shape.edge[s.isub];
      const auto& ej = bodies[grains[j].body].shape.edge[s.jsub];
      vec3r Ei = vi[ei.second] - vi[ei.first];
      vec3r Ej = vj[ej.second] - vj[ej.first];
      vec3r v = vi[ei.first] - D - vj[ej.first];
      double c = Ei * Ei, dd = Ej * Ej, e = Ei * Ej;
      double f = c * dd - e * e;
      if (f <= 1.0e-12 * c * dd) return false;  // parallel edges: the contact is held by a vertex
      double a = Ei * v, b = Ej * v;
      double ss = (e * b - a * dd) / f;
      if (ss <= 0.0 || ss >= 1.0) return false;
      double t = (c * b - e * a) / f;
      if (t <= 0.0 || t >= 1.0) return false;
      n = v + ss * Ei - t * Ej;
      double d2 = norm2(n);
      if (d2 > far * far || d2 == 0.0) return false;
      d = sqrt(d2);
      n /= d;
      out.a = vi[ei.first] + ss * Ei - n * (Ri + 0.5 * (d - sum));
    } break;
  }
  out.dn = d - sum;
  out.n = n;
  return true;
}

double ShapePacker::pairGap(const Pair& p, Hit* best) const {
  double gap = 1e300;
  Hit H1;
  for (size_t k = p.first; k < p.first + p.count; k++) {
    if (hit(p, subs[k], gap < 1e299 ? gap : 1e150, H1) && H1.dn < gap) {
      gap = H1.dn;
      if (best) *best = H1;
    }
  }
  return gap;
}

// ==================================================================================================
//  NEIGHBOUR LIST
// ==================================================================================================

void ShapePacker::buildListIfNeeded(double margin) {
  age++;
  if (moved * 2.0 + margin >= skin) buildList(adaptedSkin(4.0 * margin));
}

/// The skin is chosen so that a list is used about 15 times. The numbers of evaluations are used instead of the
/// elapsed times, in order to keep the result reproducible
double ShapePacker::adaptedSkin(double smallest) const {
  double s = skin;
  if (age < 10) s *= 1.25;
  if (age > 25) s *= 0.8;
  return std::max(smallest, std::min(0.3 * meanRmax * scale, s));
}

void ShapePacker::buildList(double newSkin, bool keepSubs) {
  if (!selected.empty()) {  // measured with the previous list
    updateFrames();
    for (const Pair& p : pairs) {
      if (!p.selected) continue;
      auto it = selected.find({p.i, p.j});
      double gap = p.count > 0 ? pairGap(p) : p.gap;
      if (it != selected.end() && gap < 1e149) it->second = gap;
    }
  }
  double skinSelected = newSkin;
  for (const auto& s : selected) skinSelected = std::max(skinSelected, newSkin + s.second);
  skin = newSkin;
  moved = 0.0;
  age = 0;
  updateFrames();
  const size_t N = grains.size();
  const double reachMax = 2.0 * biggest * scale + skinSelected;

  // cells in reduced coordinates
  int nc[3];
  vec3r rows[3] = {vec3r(hinv.xx, hinv.xy, hinv.xz), vec3r(hinv.yx, hinv.yy, hinv.yz),
                   vec3r(hinv.zx, hinv.zy, hinv.zz)};
  for (int d = 0; d < 3; d++) nc[d] = std::max(1, std::min(400, (int)floor(1.0 / (norm(rows[d]) * reachMax))));
  auto cellOf = [&](size_t i, int c[3]) {
    vec3r s = hinv * grains[i].x;
    for (int d = 0; d < 3; d++) {
      if (target.periodic) s[d] -= floor(s[d]);
      c[d] = std::max(0, std::min(nc[d] - 1, (int)(s[d] * nc[d])));
    }
  };
  std::vector<size_t> start((size_t)nc[0] * nc[1] * nc[2] + 1, 0);
  std::vector<uint32_t> inCell(N);
  std::vector<size_t> cellId(N);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < N; i++) {
    int c[3];
    cellOf(i, c);
    cellId[i] = ((size_t)c[0] * nc[1] + c[1]) * nc[2] + c[2];
  }
  for (size_t i = 0; i < N; i++) start[cellId[i] + 1]++;
  for (size_t c = 1; c < start.size(); c++) start[c] += start[c - 1];
  std::vector<size_t> fill(start.begin(), start.end() - 1);
  for (size_t i = 0; i < N; i++) inCell[fill[cellId[i]]++] = (uint32_t)i;

  // separating axis test between the body-frame boxes enlarged by the skin
  auto boxesAreFar = [&](size_t i, size_t j, const vec3r& D, double sk) {
    const Body& Bi = bodies[grains[i].body];
    const Body& Bj = bodies[grains[j].body];
    vec3r ci, cj, hi, hj;
    for (int d = 0; d < 3; d++) {
      ci += 0.5 * H(i) * (Bi.bmin[d] + Bi.bmax[d]) * axes[i][d];
      cj += 0.5 * H(j) * (Bj.bmin[d] + Bj.bmax[d]) * axes[j][d];
      hi[d] = 0.5 * H(i) * (Bi.bmax[d] - Bi.bmin[d]);
      hj[d] = 0.5 * H(j) * (Bj.bmax[d] - Bj.bmin[d]);
    }
    vec3r t = D + cj - ci;
    double s = R(i) + R(j) + sk;  // the boxes hold the skeletons only
    auto separated = [&](const vec3r& L) {
      double w = 0.0;
      for (int d = 0; d < 3; d++) w += hi[d] * fabs(axes[i][d] * L) + hj[d] * fabs(axes[j][d] * L);
      return fabs(t * L) > w + s * norm(L);
    };
    for (int d = 0; d < 3; d++)
      if (separated(axes[i][d]) || separated(axes[j][d])) return true;
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++) {
        vec3r L = cross(axes[i][a], axes[j][b]);
        if (norm2(L) > 1e-8 && separated(L)) return true;
      }
    return false;
  };

  struct Element {
    uint32_t kind, id;
    vec3r c;
    double r;
  };
  // elements of grain g that may touch the box of the grain at position P (both relative to the centre of g)
  auto elementsNear = [&](size_t g, size_t other, const vec3r& P, double sk, std::vector<Element>& out) {
    out.clear();
    const Body& B = bodies[grains[g].body];
    const Body& O = bodies[grains[other].body];
    const double k = H(g), ko = H(other), s = R(g) + R(other) + sk;
    const size_t nAll = B.shape.vertex.size() + B.ec.size() + B.fc.size();
    auto tryAdd = [&](uint32_t kind, uint32_t id, const vec3r& c, double r) {
      if (nAll > 1) {
        vec3r q = c - P;
        double d2 = 0.0;
        for (int d = 0; d < 3; d++) {
          double x = q * axes[other][d], lo = ko * O.bmin[d], up = ko * O.bmax[d];
          double e = x < lo ? lo - x : (x > up ? x - up : 0.0);
          d2 += e * e;
        }
        if (d2 > (r + s) * (r + s)) return;
      }
      out.push_back({kind, id, c, r});
    };
    auto world = [&](const vec3r& c) { return k * (c.x * axes[g][0] + c.y * axes[g][1] + c.z * axes[g][2]); };
    for (size_t v = 0; v < B.shape.vertex.size(); v++) tryAdd(0, (uint32_t)v, wv[voff[g] + v], 0.0);
    for (size_t e = 0; e < B.ec.size(); e++) tryAdd(1, (uint32_t)e, world(B.ec[e]), k * B.er[e]);
    for (size_t f = 0; f < B.fc.size(); f++) tryAdd(2, (uint32_t)f, world(B.fc[f]), k * B.fr[f]);
  };

  const size_t BS = 128;
  const size_t nb = (N + BS - 1) / BS;
  std::vector<std::vector<Pair> > bp(nb);
  std::vector<std::vector<Sub> > bs(nb);

#pragma omp parallel
  {
    std::vector<uint32_t> neigh;
    std::vector<Element> Ei, Ej;
#pragma omp for schedule(dynamic)
    for (size_t b = 0; b < nb; b++) {
      for (size_t i = b * BS; i < std::min(N, (b + 1) * BS); i++) {
        int c[3];
        cellOf(i, c);
        neigh.clear();
        std::vector<size_t> seen;
        for (int dx = -1; dx <= 1; dx++)
          for (int dy = -1; dy <= 1; dy++)
            for (int dz = -1; dz <= 1; dz++) {
              int q[3] = {c[0] + dx, c[1] + dy, c[2] + dz};
              bool out = false;
              for (int d = 0; d < 3; d++) {
                if (q[d] < 0 || q[d] >= nc[d]) {
                  if (!target.periodic) out = true;
                  q[d] = (q[d] + nc[d]) % nc[d];
                }
              }
              if (out) continue;
              size_t id = ((size_t)q[0] * nc[1] + q[1]) * nc[2] + q[2];
              if (std::find(seen.begin(), seen.end(), id) != seen.end()) continue;  // less than 3 cells
              seen.push_back(id);
              for (size_t k = start[id]; k < start[id + 1]; k++)
                if (inCell[k] > i) neigh.push_back(inCell[k]);
            }
        std::sort(neigh.begin(), neigh.end());
        for (uint32_t j : neigh) {
          vec3r r = grains[i].x - grains[j].x;
          vec3r shift;
          if (target.periodic) {
            vec3r s = hinv * r;
            shift = h * vec3r(std::round(s.x), std::round(s.y), std::round(s.z));
          }
          vec3r D = shift - r;
          double d2 = norm2(D), sumR = Rm(i) + Rm(j);
          if (d2 > pow(sumR + skinSelected, 2)) continue;
          auto itSel = selected.find({(uint32_t)i, j});
          bool sel = itSel != selected.end();
          double sk = sel ? skin + std::max(0.0, itSel->second) : skin;
          if (d2 > pow(sumR + sk, 2)) continue;
          if (boxesAreFar(i, j, D, sk)) continue;
          elementsNear(i, j, D, sk, Ei);
          elementsNear(j, i, -D, sk, Ej);
          Pair P;
          P.i = (uint32_t)i;
          P.j = j;
          P.shift = shift;
          P.selected = sel;
          P.first = bs[b].size();
          const double s0 = R(i) + R(j) + sk;
          static const int typeOf[3][3] = {{VV, VE, VF}, {EV, EE, -1}, {FV, -1, -1}};
          for (const Element& a : Ei)
            for (const Element& e : Ej) {
              int type = typeOf[a.kind][e.kind];
              if (type < 0) continue;
              double lim = a.r + e.r + s0;
              if (norm2(a.c - D - e.c) > lim * lim) continue;
              bs[b].push_back({(uint32_t)type, a.id, e.id});
            }
          P.count = (uint32_t)(bs[b].size() - P.first);
          if (P.count > 0 && !keepSubs) {
            Hit H1;
            for (size_t k = P.first; k < bs[b].size(); k++)
              if (hit(P, bs[b][k], P.gap < 1e299 ? P.gap : 1e150, H1) && H1.dn < P.gap) {
                P.gap = H1.dn;
                P.n = H1.n;
              }
            bs[b].resize(P.first);
            P.count = 0;
            bp[b].push_back(P);
          } else if (P.count > 0) {
            bp[b].push_back(P);
          }
        }
      }
    }
  }

  std::vector<size_t> p0(nb + 1, 0), s0(nb + 1, 0);
  for (size_t b = 0; b < nb; b++) {
    p0[b + 1] = p0[b] + bp[b].size();
    s0[b + 1] = s0[b] + bs[b].size();
  }
  pairs.resize(p0[nb]);
  subs.resize(s0[nb]);
#pragma omp parallel for schedule(static)
  for (size_t b = 0; b < nb; b++) {
    for (size_t k = 0; k < bp[b].size(); k++) {
      pairs[p0[b] + k] = bp[b][k];
      pairs[p0[b] + k].first += s0[b];
    }
    std::copy(bs[b].begin(), bs[b].end(), subs.begin() + (long)s0[b]);
  }

  incStart.assign(N + 1, 0);
  for (const Pair& p : pairs) {
    incStart[p.i + 1]++;
    incStart[p.j + 1]++;
  }
  for (size_t i = 0; i < N; i++) incStart[i + 1] += incStart[i];
  std::vector<size_t> pos(incStart.begin(), incStart.end() - 1);
  incPair.resize(2 * pairs.size());
  for (size_t k = 0; k < pairs.size(); k++) {
    incPair[pos[pairs[k].i]++] = (uint32_t)(2 * k);
    incPair[pos[pairs[k].j]++] = (uint32_t)(2 * k + 1);
  }
  pF.resize(pairs.size());
  pTi.resize(pairs.size());
  pTj.resize(pairs.size());
}

// ==================================================================================================
//  RELAXATION
// ==================================================================================================

// Penalty energy: 1/2 sum (dn - target)^2. A pair that is not selected is only pushed, up to dn = margin. A selected
// pair is pushed up to dn = touch, and its smallest distance is also pulled down to touch.
double ShapePacker::forces(double margin, double touch, double& maxOverlap) {
  work++;
  updateFrames();
  const size_t B = 512;
  const size_t nb = (pairs.size() + B - 1) / B;
  std::vector<double> eb(nb, 0.0), ob(nb, 0.0);

#pragma omp parallel for schedule(dynamic)
  for (size_t b = 0; b < nb; b++) {
    for (size_t k = b * B; k < std::min(pairs.size(), (b + 1) * B); k++) {
      const Pair& p = pairs[k];
      const vec3r D = grains[p.j].x + p.shift - grains[p.i].x;
      vec3r f, ti, tj;
      const double ref = p.selected ? touch : margin;
      Hit best;
      best.dn = 1e150;
      Hit H1;
      auto add = [&](const Hit& c, double o) {
        vec3r fn = o * c.n;
        f += fn;
        ti += cross(c.a, fn);
        tj -= cross(c.a - D, fn);
        eb[b] += 0.5 * o * o;
      };
      for (size_t q = p.first; q < p.first + p.count; q++) {
        if (!hit(p, subs[q], p.selected ? std::max(ref, best.dn) : ref, H1)) continue;
        ob[b] = std::max(ob[b], -H1.dn);
        if (H1.dn < ref) add(H1, ref - H1.dn);
        if (H1.dn < best.dn) best = H1;
      }
      if (p.selected && best.dn > ref && best.dn < 1e149) add(best, -std::min(best.dn - ref, pull));
      pF[k] = f;
      pTi[k] = ti;
      pTj[k] = tj;
    }
  }

  const bool walls = !target.periodic;
  std::vector<double> ow(walls ? grains.size() : 0, 0.0), ew(walls ? grains.size() : 0, 0.0);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < grains.size(); i++) {
    vec3r f, t;
    for (size_t q = incStart[i]; q < incStart[i + 1]; q++) {
      size_t k = incPair[q] >> 1;
      if (incPair[q] & 1) {
        f -= pF[k];
        t += pTj[k];
      } else {
        f += pF[k];
        t += pTi[k];
      }
    }
    if (walls) {
      const double L[3] = {h.xx, h.yy, h.zz};
      for (size_t v = voff[i]; v < voff[i + 1]; v++)
        for (int d = 0; d < 3; d++)
          for (int side = 0; side < 2; side++) {
            double c = grains[i].x[d] + wv[v][d];
            double dn = (side ? L[d] - c : c) - R(i);
            ow[i] = std::max(ow[i], -dn);
            if (dn >= margin) continue;
            vec3r n;
            n[d] = side ? -1.0 : 1.0;
            vec3r fn = (margin - dn) * n;
            f += fn;
            t += cross(wv[v] - (R(i) + 0.5 * dn) * n, fn);
            ew[i] += 0.5 * (margin - dn) * (margin - dn);
          }
    }
    F[i] = f;
    T[i] = lockRotation(i, t);
  }
  maxOverlap = 0.0;
  double E = 0.0;
  for (size_t b = 0; b < nb; b++) {
    E += eb[b];
    maxOverlap = std::max(maxOverlap, ob[b]);
  }
  for (size_t i = 0; i < ow.size(); i++) {
    E += ew[i];
    maxOverlap = std::max(maxOverlap, ow[i]);
  }
  return E;
}

/// When the orientation is imposed, a grain may only turn around its principal axis, which keeps its direction
vec3r ShapePacker::lockRotation(size_t i, const vec3r& w) const {
  const Body& B = bodies[grains[i].body];
  if (!lockAxis || !B.oriented) return w;
  vec3r a = grains[i].Q * B.mainAxis;
  return (w * a) * a;
}

void ShapePacker::displace(const std::vector<vec3r>& u, const std::vector<vec3r>& w, double cap) {
  const size_t N = grains.size();
  double mx = 0.0;
#pragma omp parallel for schedule(static) reduction(max : mx)
  for (size_t i = 0; i < N; i++) {
    double len = norm(u[i]) + norm(w[i]) * Rm(i);
    double k = len > cap ? cap / len : 1.0;
    mx = std::max(mx, std::min(len, cap));
    grains[i].x += k * u[i];
    const vec3r wi = lockRotation(i, w[i]);
    double ang = k * norm(wi);
    if (ang > 0.0) {
      vec3r ax = wi / norm(wi);
      grains[i].Q = quat(sin(0.5 * ang) * ax, cos(0.5 * ang)) * grains[i].Q;
      grains[i].Q.normalize();
    }
  }
  moved += mx;
}

/// Fast inertial relaxation engine (Bitzek et al., PRL 2006). When growing, see grow()
double ShapePacker::fire(int nmax, double margin, double touch, double stopOverlap) {
  const size_t N = grains.size();
  std::vector<vec3r> V(N), W(N), u(N), w(N);
  double dt = 0.1, alpha = 0.1, ov = 0.0;
  int good = 0;
  for (int it = 0; it < nmax && work <= maxWork; it++) {
    buildListIfNeeded(std::max(margin, 0.0));
    forces(margin, touch, ov);
    if (selected.empty() && ov <= stopOverlap) return ov;
    auto ell2 = [&](size_t i) { return 0.4 * Rm(i) * Rm(i); };
    double P = blockSum(N, [&](size_t i) { return F[i] * V[i] + T[i] * W[i]; });
    double FF = blockSum(N, [&](size_t i) { return norm2(F[i]) + norm2(T[i]) / ell2(i); });
    double VV2 = blockSum(N, [&](size_t i) { return norm2(V[i]) + norm2(W[i]) * ell2(i); });
    if (FF == 0.0) return ov;
    if (P < 0.0 && it > 0) {
      dt = std::max(0.02, dt * 0.5);
      alpha = 0.1;
      good = 0;
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        V[i].reset();
        W[i].reset();
      }
    } else {
      double m = alpha * sqrt(VV2 / FF);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        V[i] = (1.0 - alpha) * V[i] + m * F[i];
        W[i] = (1.0 - alpha) * W[i] + (m / ell2(i)) * T[i];
      }
      if (++good > 5) {
        dt = std::min(0.4, dt * 1.1);
        alpha *= 0.99;
      }
    }
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; i++) {
      V[i] += dt * F[i];
      W[i] += (dt / ell2(i)) * T[i];
      u[i] = dt * V[i];
      w[i] = dt * W[i];
    }
    displace(u, w, 0.1 * smallestMinkowski * scale);
  }
  return ov;
}

/// The grains grow while they are relaxed. The size only increases when the overlaps are small compared with the
/// Minkowski radius, so that two skeletons cannot cross each other.
bool ShapePacker::grow() {
  const double margin = target.margin * meanRmax;
  const size_t N = grains.size();
  std::vector<vec3r> V(N), W(N), u(N), w(N);
  double dt = 0.1, ov = 0.0;
  int stuck = 0, it = 0, good = 0;
  double alpha = 0.1;
  const int stuckMax = 3000;
  while (scale < 1.0) {
    const double Rk = smallestMinkowski * scale;
    if (it == 0)
      buildList(0.15 * meanRmax * scale + 4.0 * margin);
    else
      buildListIfNeeded(margin);
    forces(margin, 0.0, ov);
    double ds = 0.0;
    if (ov < 0.15 * Rk) {
      ds = std::min(0.02 * scale, 0.05 * Rk / biggest * (1.0 - ov / (0.15 * Rk)) + 1e-9);
      ds = std::min(ds, 1.0 - scale);
    }
    if (ds > 1e-6)
      stuck = 0;
    else if (++stuck > stuckMax)
      return false;

    auto ell2 = [&](size_t i) { return 0.4 * Rm(i) * Rm(i); };
    double P = blockSum(N, [&](size_t i) { return F[i] * V[i] + T[i] * W[i]; });
    double FF = blockSum(N, [&](size_t i) { return norm2(F[i]) + norm2(T[i]) / ell2(i); });
    double VV2 = blockSum(N, [&](size_t i) { return norm2(V[i]) + norm2(W[i]) * ell2(i); });
    if (P < 0.0) {
      dt = std::max(0.02, dt * 0.5);
      alpha = 0.1;
      good = 0;
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        V[i].reset();
        W[i].reset();
      }
    } else if (FF > 0.0) {
      double m = alpha * sqrt(VV2 / FF);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        V[i] = (1.0 - alpha) * V[i] + m * F[i];
        W[i] = (1.0 - alpha) * W[i] + (m / ell2(i)) * T[i];
      }
      if (++good > 5) {
        dt = std::min(0.4, dt * 1.1);
        alpha *= 0.99;
      }
    }
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; i++) {
      V[i] += dt * F[i];
      W[i] += (dt / ell2(i)) * T[i];
      u[i] = dt * V[i];
      w[i] = dt * W[i];
    }
    displace(u, w, 0.1 * Rk);
    scale += ds;
    if (1.0 - scale < 1e-12) scale = 1.0;
    moved += ds * biggest;
    if (++it % 500 == 0) log("growth, iteration " + std::to_string(it) + ", size " + std::to_string(scale));
  }
  buildList(std::max(0.1 * meanRmax, 4.0 * margin));
  return true;
}

// The weights are those of the iteratively reweighted least squares: the energy of a gap r > pull is linear, so that a
// contact that cannot be closed does not disturb the other ones
void ShapePacker::rowsOf(double margin, double touch, std::vector<Row>& rows, double& energy,
                         double& maxOverlap) const {
  const size_t B = 512;
  const size_t nb = (pairs.size() + B - 1) / B;
  std::vector<std::vector<Row> > rb(nb);
#pragma omp parallel for schedule(dynamic)
  for (size_t b = 0; b < nb; b++) {
    for (size_t k = b * B; k < std::min(pairs.size(), (b + 1) * B); k++) {
      const Pair& p = pairs[k];
      const vec3r D = grains[p.j].x + p.shift - grains[p.i].x;
      const double ref = p.selected ? touch : margin;
      const double li = 1.0 / (0.63 * Rm(p.i)), lj = 1.0 / (0.63 * Rm(p.j));
      Hit best, H1;
      best.dn = 1e150;
      auto add = [&](const Hit& c) {
        Row r;
        r.i = (int)p.i;
        r.j = (int)p.j;
        r.n = c.n;
        r.gi = li * cross(c.a, c.n);
        r.gj = lj * cross(c.a - D, c.n);
        r.r = c.dn - ref;
        r.w = (r.r > pull) ? sqrt(pull / r.r) : 1.0;
        rb[b].push_back(r);
      };
      for (size_t q = p.first; q < p.first + p.count; q++) {
        if (!hit(p, subs[q], p.selected ? std::max(ref, best.dn) : ref, H1)) continue;
        if (H1.dn < ref) add(H1);
        if (H1.dn < best.dn) best = H1;
      }
      if (p.selected && best.dn > ref && best.dn < 1e149) add(best);
    }
  }
  rows.clear();
  for (auto& v : rb) rows.insert(rows.end(), v.begin(), v.end());
  std::vector<std::pair<double, Row> > walls;
  if (!target.periodic) {
    const double L[3] = {h.xx, h.yy, h.zz};
    for (size_t i = 0; i < grains.size(); i++)
      for (size_t v = voff[i]; v < voff[i + 1]; v++)
        for (int d = 0; d < 3; d++)
          for (int side = 0; side < 2; side++) {
            double c = grains[i].x[d] + wv[v][d];
            double dn = (side ? L[d] - c : c) - R(i);
            if (dn >= margin) continue;
            Row r;
            r.i = (int)i;
            r.j = -1;
            r.n[d] = side ? -1.0 : 1.0;
            r.gi = (1.0 / (0.63 * Rm(i))) * cross(wv[v] - (R(i) + 0.5 * dn) * r.n, r.n);
            r.r = dn - margin;
            r.w = 1.0;
            walls.push_back({-dn, r});
          }
  }
  // only the overlaps between grains matter for the crossings, the walls being half-spaces
  energy = 0.0;
  maxOverlap = 0.0;
  for (const Row& r : rows) {
    energy += (r.r > pull) ? pull * (r.r - 0.5 * pull) : 0.5 * r.r * r.r;
    maxOverlap = std::max(maxOverlap, -r.r);
  }
  for (const auto& w : walls) {
    energy += 0.5 * w.second.r * w.second.r;
    rows.push_back(w.second);
  }
}

/// Levenberg-Marquardt on the distances, the linear systems being solved by conjugate gradients. It converges much
/// faster than fire() once the contacts are nearly closed. Returns the number of iterations
int ShapePacker::newton(int nmax, double margin, double touch, double tolSel) {
  const size_t N = grains.size();
  std::vector<Row> rows, trial;
  double E = 0.0, ovl = 0.0;
  double lambda = 1e-3;
  int slow = 0;
  const double crossing = 0.5 * smallestMinkowski * scale;
  std::vector<vec3r> u(N), w(N), gu(N), gw(N), pu(N), pw(N), qu(N), qw(N);
  std::vector<double> y;
  std::vector<size_t> st;
  std::vector<uint32_t> inc;

  buildListIfNeeded(margin);
  updateFrames();
  rowsOf(margin, touch, rows, E, ovl);
  for (int it = 0; it < nmax && work <= maxWork; it++) {
    // converged when every selected pair touches and no other pair overlaps
    double worst = 0.0;
    for (const Row& r : rows) worst = std::max(worst, fabs(r.r));
    if (worst < tolSel) return it;

    st.assign(N + 1, 0);
    for (const Row& r : rows) {
      st[r.i + 1]++;
      if (r.j >= 0) st[r.j + 1]++;
    }
    for (size_t i = 0; i < N; i++) st[i + 1] += st[i];
    inc.resize(st[N]);
    std::vector<size_t> pos(st.begin(), st.end() - 1);
    for (size_t k = 0; k < rows.size(); k++) {
      inc[pos[rows[k].i]++] = (uint32_t)(2 * k);
      if (rows[k].j >= 0) inc[pos[rows[k].j]++] = (uint32_t)(2 * k + 1);
    }
    y.resize(rows.size());
    auto mulJ = [&](const std::vector<vec3r>& a, const std::vector<vec3r>& b) {
#pragma omp parallel for schedule(static)
      for (size_t k = 0; k < rows.size(); k++) {
        const Row& r = rows[k];
        y[k] = r.n * a[r.i] + r.gi * b[r.i];
        if (r.j >= 0) y[k] -= r.n * a[r.j] + r.gj * b[r.j];
        y[k] *= r.w * r.w;
      }
    };
    auto mulJt = [&](std::vector<vec3r>& a, std::vector<vec3r>& b) {
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        vec3r f, t;
        for (size_t q = st[i]; q < st[i + 1]; q++) {
          size_t k = inc[q] >> 1;
          if (inc[q] & 1) {
            f -= y[k] * rows[k].n;
            t -= y[k] * rows[k].gj;
          } else {
            f += y[k] * rows[k].n;
            t += y[k] * rows[k].gi;
          }
        }
        a[i] = f;
        b[i] = lockRotation(i, t);
      }
    };
    auto dot = [&](const std::vector<vec3r>& a, const std::vector<vec3r>& b, const std::vector<vec3r>& c,
                   const std::vector<vec3r>& d) {
      return blockSum(N, [&](size_t i) { return a[i] * c[i] + b[i] * d[i]; });
    };

    // (Jt J + lambda) x = -Jt r
    for (size_t k = 0; k < rows.size(); k++) y[k] = -rows[k].r * rows[k].w * rows[k].w;
    mulJt(gu, gw);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; i++) {
      u[i].reset();
      w[i].reset();
      pu[i] = gu[i];
      pw[i] = gw[i];
    }
    double rr = dot(gu, gw, gu, gw);
    const double rr0 = rr;
    for (int cg = 0; cg < 200 && rr > 1e-8 * rr0 && rr > 0.0; cg++) {
      work++;
      mulJ(pu, pw);
      mulJt(qu, qw);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        qu[i] += lambda * pu[i];
        qw[i] += lambda * pw[i];
      }
      double al = rr / dot(pu, pw, qu, qw);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        u[i] += al * pu[i];
        w[i] += al * pw[i];
        gu[i] -= al * qu[i];
        gw[i] -= al * qw[i];
      }
      double rn = dot(gu, gw, gu, gw);
      double be = rn / rr;
      rr = rn;
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < N; i++) {
        pu[i] = gu[i] + be * pu[i];
        pw[i] = gw[i] + be * pw[i];
      }
    }
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N; i++) w[i] *= 1.0 / (0.63 * Rm(i));

    std::vector<Grain> saved = grains;
    double Et = 0.0, ovt = 0.0;
    const double before = moved;
    displace(u, w, 0.1 * smallestMinkowski * scale);
    buildListIfNeeded(margin);
    updateFrames();
    rowsOf(margin, touch, trial, Et, ovt);
    if (Et < E && (ovt < crossing || ovt <= ovl)) {
      slow = (Et > 0.999 * E) ? slow + 1 : 0;
      E = Et;
      ovl = ovt;
      rows.swap(trial);
      lambda = std::max(1e-9, lambda * 0.2);
    } else {
      // Back to the previous positions, which are still covered by the list since 'moved' is not decreased
      grains.swap(saved);
      updateFrames();
      if (moved < before) {  // the list has been rebuilt around the rejected positions
        buildList(skin);
        rowsOf(margin, touch, rows, E, ovl);
      }
      lambda *= 8.0;
      if (lambda > 1e3) return it;
    }
    if (slow >= 3) return it;
  }
  return nmax;
}

// ==================================================================================================
//  CONTACTS
// ==================================================================================================

namespace {
struct UnionFind {
  std::vector<uint32_t> p;
  explicit UnionFind(size_t n) : p(n) { std::iota(p.begin(), p.end(), 0); }
  uint32_t find(uint32_t a) {
    while (p[a] != a) a = p[a] = p[p[a]];
    return a;
  }
  bool join(uint32_t a, uint32_t b) {
    a = find(a);
    b = find(b);
    if (a == b) return false;
    p[b] = a;
    return true;
  }
};
}  // namespace

/// Adds pairs to 'selected' until it holds 'wanted' of them. The pairs with the smallest gaps are preferred, the
/// number of pairs in each class of |cos(theta)| being set by the wanted anisotropy. Returns the number of added pairs
size_t ShapePacker::select(size_t wanted, const std::set<std::pair<uint32_t, uint32_t> >& banned) {
  const int nbins = 10;
  double prob[nbins], sum = 0.0;
  for (int b = 0; b < nbins; b++) {
    prob[b] = target.contactAnisoFree ? 1.0 : std::max(1e-3, 1.0 + target.contactAniso * P2((b + 0.5) / nbins));
    sum += prob[b];
  }
  double quota[nbins];
  for (int b = 0; b < nbins; b++) quota[b] = (double)wanted * prob[b] / sum;

  struct Candidate {
    double cost, gap;
    uint32_t k;
    int bin;
    bool used;
  };
  const double gapMax = reach * meanRmax;
  std::vector<Candidate> all(pairs.size());
#pragma omp parallel for schedule(dynamic, 256)
  for (size_t k = 0; k < pairs.size(); k++) {
    Hit best;
    double gap = pairs[k].gap;
    best.n = pairs[k].n;
    if (pairs[k].count > 0) gap = pairGap(pairs[k], &best);
    int bin = 0;
    if (gap < 1e149) bin = std::min(nbins - 1, (int)(fabs(best.n * target.axis) * nbins));
    all[k] = {(std::max(gap, 0.0) + 0.01 * meanRmax) * (sum / nbins) / prob[bin], gap, (uint32_t)k, bin, false};
  }

  UnionFind uf(grains.size());
  std::vector<int> degree(grains.size(), 0);
  std::vector<Candidate> cand;
  size_t have = 0, before = selected.size();
  for (const Candidate& c : all) {
    const Pair& p = pairs[c.k];
    if (selected.count({p.i, p.j})) {
      uf.join(p.i, p.j);
      degree[p.i]++;
      degree[p.j]++;
      quota[c.bin] -= 1.0;
      have++;
    } else if (c.gap < gapMax && !banned.count({p.i, p.j})) {
      cand.push_back(c);
    }
  }
  std::sort(cand.begin(), cand.end(),
            [](const Candidate& a, const Candidate& b) { return a.cost < b.cost || (a.cost == b.cost && a.k < b.k); });

  auto take = [&](Candidate& c) {
    const Pair& p = pairs[c.k];
    c.used = true;
    selected[{p.i, p.j}] = c.gap;
    degree[p.i]++;
    degree[p.j]++;
    quota[c.bin] -= 1.0;
    have++;
  };

  const bool tree = target.connected && target.coordination >= 2.0;
  if (tree) {  // a minimum spanning tree first
    for (Candidate& c : cand)
      if (have < wanted && uf.join(pairs[c.k].i, pairs[c.k].j)) take(c);
  } else {  // at least, no isolated grain
    for (Candidate& c : cand)
      if (have < wanted && (degree[pairs[c.k].i] == 0 && degree[pairs[c.k].j] == 0)) take(c);
    for (Candidate& c : cand)
      if (have < wanted && (degree[pairs[c.k].i] == 0 || degree[pairs[c.k].j] == 0)) take(c);
  }
  // then the quotas, with a number of neighbours as uniform as possible
  int d0 = (int)ceil(target.coordination);
  for (int pass = 0; pass < 12 && have < wanted; pass++) {
    const int dmax = d0 + pass / 2;
    const bool strict = pass < 8 && !target.contactAnisoFree;  // no quota when the anisotropy is free
    for (Candidate& c : cand) {
      if (have >= wanted) break;
      const Pair& p = pairs[c.k];
      if (c.used || degree[p.i] >= dmax || degree[p.j] >= dmax) continue;
      if (strict && quota[c.bin] < 0.5) continue;
      take(c);
    }
  }
  return selected.size() - before;
}

/// Removes selected pairs from the classes of |cos(theta)| that hold too many of them, the normals having rotated during
/// the closure. Returns the number of removed pairs
size_t ShapePacker::evict(size_t wanted) {
  if (target.contactAnisoFree) return 0;
  const int nbins = 10;
  double quota[nbins], sum = 0.0;
  for (int b = 0; b < nbins; b++) sum += quota[b] = std::max(0.0, 1.0 + target.contactAniso * P2((b + 0.5) / nbins));
  for (int b = 0; b < nbins; b++) quota[b] *= (double)wanted / sum;

  std::vector<int> degree(grains.size(), 0);
  std::vector<std::pair<uint32_t, int> > sel;
  for (size_t k = 0; k < pairs.size(); k++) {
    if (!pairs[k].selected) continue;
    Hit best;
    if (pairGap(pairs[k], &best) > 1e149) continue;
    int bin = std::min(nbins - 1, (int)(fabs(best.n * target.axis) * nbins));
    sel.push_back({(uint32_t)k, bin});
    quota[bin] -= 1.0;
    degree[pairs[k].i]++;
    degree[pairs[k].j]++;
  }
  // the most connected grains first
  std::stable_sort(sel.begin(), sel.end(), [&](const auto& a, const auto& b) {
    return std::min(degree[pairs[a.first].i], degree[pairs[a.first].j]) >
           std::min(degree[pairs[b.first].i], degree[pairs[b.first].j]);
  });
  size_t n = 0;
  for (const auto& c : sel) {
    const Pair& p = pairs[c.first];
    if (quota[c.second] > -1.0 || degree[p.i] < 2 || degree[p.j] < 2) continue;
    selected.erase({p.i, p.j});
    quota[c.second] += 1.0;
    degree[p.i]--;
    degree[p.j]--;
    n++;
  }
  return n;
}

void ShapePacker::relax(double margin, double touch, double tolSel) {
  // a strong pull brings the pairs together, then a weak one tells which of them cannot be closed
  pull = 0.1 * smallestMinkowski;
  fire(200, margin, touch, 0.0);
  pull = 0.01 * smallestMinkowski;
  newton(30, margin, touch, tolSel);
}

// Selects pairs up to the number 'goal', and looks farther when there are not enough neighbours (dilute packings)
size_t ShapePacker::addPairs(size_t goal, const std::set<std::pair<uint32_t, uint32_t> >& banned) {
  size_t added = select(goal, banned);
  while (selected.size() < goal && reach < 2.0) {
    reach *= 1.3;
    buildList((reach + 0.1) * meanRmax, false);
    added += select(goal, banned);
  }
  return added;
}

// ==================================================================================================
//  LEARNING WHICH GAPS CANNOT BE CLOSED
// ==================================================================================================

// The list must hold the sub-contacts. For each of the two grains: number of its other selected pairs, sum of their gaps,
// same sum projected on the normal of the pair, largest and smallest cosines between their normals and the one of the
// pair, number of close neighbours that are not selected, largest cosine with them, lever arm of the contact
std::vector<ContactSample> ShapePacker::describe(std::vector<std::pair<uint32_t, uint32_t> >& keys) const {
  const double close = 0.1 * meanRmax;
  std::vector<Hit> H1(pairs.size());
  std::vector<double> gap(pairs.size());
#pragma omp parallel for schedule(dynamic, 256)
  for (size_t k = 0; k < pairs.size(); k++) gap[k] = pairGap(pairs[k], &H1[k]);

  std::vector<std::vector<std::pair<size_t, double> > > around(grains.size());  // pair, sign of the outward normal
  std::vector<size_t> sel;
  for (size_t k = 0; k < pairs.size(); k++) {
    if (gap[k] > 1e149 || (!pairs[k].selected && gap[k] > close)) continue;
    around[pairs[k].i].push_back({k, -1.0});
    around[pairs[k].j].push_back({k, 1.0});
    if (pairs[k].selected) sel.push_back(k);
  }

  keys.resize(sel.size());
  std::vector<ContactSample> out(sel.size());
#pragma omp parallel for schedule(dynamic, 256)
  for (size_t m = 0; m < sel.size(); m++) {
    const size_t k = sel[m];
    const Pair& p = pairs[k];
    std::array<double, 8> f[2];
    for (int side = 0; side < 2; side++) {
      const vec3r outward = (side ? 1.0 : -1.0) * H1[k].n;
      double degree = 0, sum = 0, along = 0, cmax = -1, cmin = 1, others = 0, cother = -1;
      for (const auto& q : around[side ? p.j : p.i]) {
        if (q.first == k) continue;
        const double c = q.second * (H1[q.first].n * outward);
        if (pairs[q.first].selected) {
          const double g = gap[q.first] / meanRmax;
          degree++;
          sum += g;
          along += g * c;
          cmax = std::max(cmax, c);
          cmin = std::min(cmin, c);
        } else {
          others++;
          cother = std::max(cother, c);
        }
      }
      vec3r a = H1[k].a;
      if (side) a -= grains[p.j].x + p.shift - grains[p.i].x;
      f[side] = {degree, sum, along, cmax, cmin, others, cother, norm(cross(a, H1[k].n)) / meanRmax};
    }
    keys[m] = {p.i, p.j};
    out[m].x[0] = gap[k] / meanRmax;
    for (int e = 0; e < 8; e++) {
      out[m].x[1 + 2 * e] = std::min(f[0][e], f[1][e]);
      out[m].x[2 + 2 * e] = std::max(f[0][e], f[1][e]);
    }
  }
  return out;
}

std::vector<ContactSample> ShapePacker::sampleContacts() {
  std::vector<ContactSample> samples;
  if (!grow()) return samples;
  const double tol = target.tol * meanRmax, margin = target.margin * meanRmax;
  const double nearSkin = std::max(0.1 * meanRmax, 4.0 * margin);
  fire(5000, margin, 0.0, 0.1 * tol);
  reach = target.reach;
  selected.clear();
  buildList((reach + 0.1) * meanRmax, false);
  addPairs((size_t)llround(0.5 * target.coordination * (double)grains.size()), {});
  buildList(nearSkin);
  std::vector<std::pair<uint32_t, uint32_t> > keys;
  samples = describe(keys);
  relax(margin, -0.5 * tol, 0.4 * tol);
  buildList(nearSkin);
  std::map<std::pair<uint32_t, uint32_t>, double> gap;
  for (const Pair& p : pairs)
    if (p.selected) gap[{p.i, p.j}] = pairGap(p);
  for (size_t k = 0; k < keys.size(); k++) samples[k].open = gap[keys[k]] > 0.02 * smallestMinkowski;
  return samples;
}

// The pairs that have just been selected are judged before anything moves; those of 'kept' are known to be closed
size_t ShapePacker::replaceDoubtful(size_t goal, std::set<std::pair<uint32_t, uint32_t> >& banned,
                                    const std::map<std::pair<uint32_t, uint32_t>, double>& kept) {
  size_t replaced = 0;
  std::vector<std::pair<uint32_t, uint32_t> > keys;
  for (int it = 0; it < 8; it++) {
    buildList(std::max(0.1, 4.0 * target.margin) * meanRmax);
    const std::vector<double> p = model->predict(describe(keys));
    size_t bad = 0;
    for (size_t k = 0; k < keys.size(); k++) {
      if (p[k] <= threshold || kept.count(keys[k])) continue;
      selected.erase(keys[k]);
      banned.insert(keys[k]);
      bad++;
    }
    if (bad == 0) break;
    replaced += bad;
    buildList((reach + 0.1) * meanRmax, false);
    select(goal, banned);
  }
  return replaced;
}

// Small periodic packings with the same targets are made. Each selected pair gives an example (closed or not) to the
// model. The threshold is then the one that works best on a few larger packings, where 'no model' is also a candidate
void ShapePacker::learn() {
  const double t0 = now();
  PackTargets small = target;
  small.learning = "none";
  small.verbose = false;
  small.periodic = true;
  small.cellGiven = false;
  small.boxRatio = vec3r(1.0, 1.0, 1.0);
  small.solidFraction = report.solidFraction;
  small.nbGrains = std::max((size_t)2, target.learnGrains);

  // the number of grains is increased if the cell is too small
  for (int trial = 0;; trial++) {
    try {
      for (uint64_t s = 1; s <= 3; s++) {
        ShapePacker P;
        P.target = small;
        P.target.seed = target.seed + s;
        P.init();
      }
      break;
    } catch (const std::exception&) {
      if (trial == 12) throw;
      small.nbGrains += small.nbGrains / 3 + 1;
    }
  }

  std::vector<std::vector<ContactSample> > part(std::max(1, target.learnPackings));
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t k = 0; k < part.size(); k++) {
    try {
      ShapePacker P;
      P.target = small;
      P.target.seed = target.seed + 1000 + k;
      P.init();
      part[k] = P.sampleContacts();
    } catch (const std::exception&) {  // with several sizes, a cell may still be too small
    }
  }
  std::vector<ContactSample> samples;
  size_t open = 0;
  for (const auto& p : part) samples.insert(samples.end(), p.begin(), p.end());
  for (const ContactSample& s : samples) open += s.open;
  report.learnOpen = samples.empty() ? 0.0 : (double)open / (double)samples.size();
  std::ostringstream os;
  os << "learning: " << samples.size() << " pairs in packings of " << small.nbGrains << " grains, "
     << 100.0 * report.learnOpen << " % cannot be closed";
  log(os.str());
  if (open < 20 || report.learnOpen > 0.1) {
    log("learning: the model is not used (too few examples, or too many gaps that cannot be closed)");
    report.timeLearning = now() - t0;
    return;
  }

  auto M = std::make_shared<ContactModel>(target.learning == "network" ? 24 : 0);
  M->fit(samples, 1);

  const std::vector<double> thresholds = {0.0, 0.02, 0.03, 0.05, 0.1, 0.2, 0.4};  // 0: without the model
  const size_t nt = thresholds.size(), nv = 6;
  std::vector<ShapePacker> grown(nv);
  std::vector<char> ok(nv, 0);
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t v = 0; v < nv; v++) {
    try {
      grown[v].target = small;
      grown[v].target.nbGrains = 5 * small.nbGrains;
      grown[v].target.rounds = std::min(target.rounds, 20);
      grown[v].target.seed = target.seed + 5000 + v;
      grown[v].init();
      ok[v] = grown[v].grow();
      grown[v].fire(5000, small.margin * grown[v].meanRmax, 0.0, 0.1 * small.tol * grown[v].meanRmax);
    } catch (const std::exception&) {
    }
  }
  std::vector<double> quality(nt * nv, 0.0), cost(nt * nv, 0.0);
  auto test = [&](size_t k) {
    if (!ok[k % nv]) return;
    ShapePacker P = grown[k % nv];
    P.threshold = thresholds[k / nv];
    P.work = 0;
    if (k >= nv) {  // a model that needs more work than no model at all is stopped
      P.model = M;
      P.maxWork = (size_t)cost[k % nv];
    }
    P.closeGaps();
    quality[k] = P.score;
    cost[k] = (double)P.work;
  };
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t k = 0; k < nv; k++) test(k);
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t k = nv; k < nt * nv; k++) test(k);
  std::vector<double> q(nt, 0.0), c(nt, 0.0);
  for (size_t k = 0; k < nt * nv; k++) {
    q[k / nv] += quality[k] / nv;
    c[k / nv] += cost[k] / nv;
  }
  // the cheapest one among those that are as good as the best
  const double best = *std::max_element(q.begin(), q.end());
  size_t chosen = nt;
  for (size_t t = 0; t < nt; t++) {
    std::ostringstream ot;
    ot << "learning: threshold " << thresholds[t] << (t ? "" : " (no model)") << ", score " << q[t] << ", work " << c[t];
    log(ot.str());
    if (q[t] >= best - 0.002 && (chosen == nt || c[t] < c[chosen])) chosen = t;
  }
  report.learnThreshold = threshold = thresholds[chosen];
  if (threshold > 0.0) model = M;
  report.timeLearning = now() - t0;
  log("learning: threshold " + std::to_string(threshold) + " kept, in " + std::to_string(report.timeLearning) + " s");
}

void ShapePacker::closeGaps() {
  const double tol = target.tol * meanRmax;
  const double margin = target.margin * meanRmax;
  const double touch = -0.5 * tol;  // so that Rockable sees the contacts (dn < 0)
  const double nearSkin = std::max(0.1 * meanRmax, 4.0 * margin);
  reach = target.reach;
  const size_t wanted = (size_t)llround(0.5 * target.coordination * (double)grains.size());

  std::set<std::pair<uint32_t, uint32_t> > banned;
  std::vector<Grain> best = grains;  // the state without any contact is admissible
  std::map<std::pair<uint32_t, uint32_t>, double> bestSelected;
  double bestScore = 0.0;
  int stagnation = 0;
  size_t batch = wanted;  // number of pairs added at once, reduced when most of them cannot be closed
  selected.clear();

  // A state is admissible when each selected pair is closed and when there is no overlap. Otherwise, the pairs that are
  // open (or the half of them with the largest errors when there are many) are released and the others relaxed again
  auto repair = [&]() {
    size_t released = 0;
    for (int k = 0; k < 8; k++) {
      buildList(nearSkin);
      double worst = 0.0;
      std::vector<std::pair<double, std::pair<uint32_t, uint32_t> > > open;
      for (const Pair& p : pairs) {
        double gap = pairGap(p);
        worst = std::max(worst, -gap);
        if (p.selected && fabs(gap) > tol) open.push_back({gap, {p.i, p.j}});
      }
      if (open.empty() && worst <= tol) return std::make_pair(true, released);
      std::sort(open.begin(), open.end());
      size_t nrem = 0;  // those that resist to the weak pull
      for (const auto& o : open) nrem += o.first > 0.02 * smallestMinkowski;
      if (k >= 4) nrem = std::max(nrem, open.size());
      for (size_t q = 0; q < nrem; q++) {
        selected.erase(open[open.size() - 1 - q].second);
        banned.insert(open[open.size() - 1 - q].second);
        released++;
      }
      buildList(nearSkin);
      pull = 0.01 * smallestMinkowski;
      fire(60, margin, touch, 0.0);
      newton(40, margin, touch, 0.4 * tol);
    }
    return std::make_pair(false, released);
  };

  for (int round = 0; round < target.rounds && work <= maxWork; round++) {
    const size_t goal = std::min(wanted, selected.size() + batch);
    buildList(selected.size() < goal ? (reach + 0.1) * meanRmax : nearSkin, false);
    size_t added = addPairs(goal, banned);
    if (model) log("model: " + std::to_string(replaceDoubtful(goal, banned, bestSelected)) + " pairs replaced");
    buildList(nearSkin);
    relax(margin, touch, 0.4 * tol);
    auto res = repair();

    double sumP2 = 0.0;
    size_t n = 0;
    for (const Pair& p : pairs) {
      Hit H1;
      if (!p.selected || pairGap(p, &H1) > tol) continue;
      sumP2 += P2(H1.n * target.axis);
      n++;
    }
    const double aniso = n ? 5.0 * sumP2 / (double)n : 0.0;
    const double errAniso = target.contactAnisoFree ? 0.0 : fabs(aniso - target.contactAniso);
    std::ostringstream os;
    os << "round " << round + 1 << ": " << added << " pairs added, " << res.second << " released, " << n << "/" << wanted
       << " closed, anisotropy " << aniso << (res.first ? "" : " (not admissible)");
    log(os.str());

    const double current = wanted ? (double)n / (double)wanted - 0.2 * errAniso : 0.0;
    if (res.first && (bestSelected.empty() || current > bestScore + 0.002)) {
      bestScore = current;
      best = grains;
      bestSelected = selected;
      stagnation = 0;
    } else {
      stagnation++;
    }
    const bool good = errAniso < std::max(0.03, 5.0 * 0.45 / sqrt((double)std::max((size_t)1, n)) * 0.5);
    if (res.first && n >= wanted && good) break;
    const bool tooMany = 2 * res.second > added && added > 10;
    if (tooMany) {  // the contacts are no longer independent: go on with smaller batches
      batch = std::max((size_t)5, added / 4);
      banned.clear();
      stagnation = std::min(stagnation, 3);
    }
    if (stagnation >= 5) break;
    if (!res.first || tooMany || stagnation >= 2) {  // start again from the best state
      grains = best;
      selected = bestSelected;
    }
    if (!tooMany && (!good || n >= wanted)) {
      buildList(nearSkin);
      evict(wanted);
    }
  }
  grains = best;
  selected = bestSelected;
  score = bestScore;
}

// ==================================================================================================
//  MEASUREMENTS
// ==================================================================================================

// the shapes whose axis is not unique are left out
double ShapePacker::nematicOrder() const {
  double s = 0.0;
  size_t n = 0;
  for (const Grain& g : grains) {
    if (!bodies[g.body].oriented) continue;
    s += P2((g.Q * bodies[g.body].mainAxis) * target.orientAxis);
    n++;
  }
  return n ? s / (double)n : 0.0;
}

double ShapePacker::orientationSpread() const {
  double s = 0.0;
  size_t n = 0;
  for (const Grain& g : grains) {
    if (!bodies[g.body].oriented) continue;
    double t = acos(std::min(1.0, fabs((g.Q * bodies[g.body].mainAxis) * target.orientAxis)));
    s += t * t;
    n++;
  }
  return n ? sqrt(0.5 * s / (double)n) * 180.0 / M_PI : 0.0;
}

void ShapePacker::measure() {
  const double tol = target.tol * meanRmax;
  selected.clear();
  buildList(0.02 * meanRmax);
  UnionFind uf(grains.size());
  std::vector<int> degree(grains.size(), 0);
  report.nbPairs = report.nbContacts = report.nbWallContacts = 0;
  report.maxOverlap = report.maxGap = 0.0;
  report.fabric.reset();
  double sumP2 = 0.0;
  for (const Pair& p : pairs) {
    Hit best, H1;
    double gap = pairGap(p, &best);
    report.maxOverlap = std::max(report.maxOverlap, -gap);
    if (gap > tol) continue;
    report.maxGap = std::max(report.maxGap, fabs(gap));
    report.nbPairs++;
    for (size_t k = p.first; k < p.first + p.count; k++)
      if (hit(p, subs[k], 0.0, H1)) report.nbContacts++;
    uf.join(p.i, p.j);
    degree[p.i]++;
    degree[p.j]++;
    sumP2 += P2(best.n * target.axis);
    report.fabric += dyadic_product(best.n, best.n);
  }
  if (!target.periodic) {
    const double L[3] = {h.xx, h.yy, h.zz};
    for (size_t i = 0; i < grains.size(); i++)
      for (size_t v = voff[i]; v < voff[i + 1]; v++)
        for (int d = 0; d < 3; d++) {
          double c = grains[i].x[d] + wv[v][d];
          double dn = std::min(c, L[d] - c) - R(i);
          report.maxOverlap = std::max(report.maxOverlap, -dn);
          if (dn <= tol) report.nbWallContacts++;
        }
  }
  if (report.nbPairs > 0) {
    report.contactAniso = 5.0 * sumP2 / (double)report.nbPairs;  // since <P2> = a / 5
    report.fabric *= 1.0 / (double)report.nbPairs;
  }
  report.coordination = 2.0 * (double)report.nbPairs / (double)grains.size();
  report.isolated = (size_t)std::count(degree.begin(), degree.end(), 0);
  report.clusters = 0;
  for (size_t i = 0; i < grains.size(); i++)
    if (uf.find((uint32_t)i) == i) report.clusters++;
  report.nematic = nematicOrder();
  report.orientSpread = orientationSpread();
  report.crossings = countCrossings();
  report.admissible = report.grown && report.maxOverlap <= tol && report.crossings == 0;
}

/// The distances between the elements are not signed: this independent test makes sure that no grain went through
/// another one. It only means something for the shapes that enclose a volume, see ShapeSDF
size_t ShapePacker::countCrossings() const {
  std::vector<ShapeSDF> sdf;
  for (const Body& B : bodies) sdf.emplace_back(B.shape);
  std::vector<size_t> nb(pairs.size(), 0);
#pragma omp parallel for schedule(dynamic, 64)
  for (size_t k = 0; k < pairs.size(); k++) {
    const Pair& p = pairs[k];
    const vec3r D = grains[p.j].x + p.shift - grains[p.i].x;
    auto inside = [&](size_t g, const vec3r& P) {
      const Body& B = bodies[grains[g].body];
      if (!sdf[grains[g].body].isSolid()) return false;
      vec3r q = (1.0 / H(g)) * vec3r(P * axes[g][0], P * axes[g][1], P * axes[g][2]);
      for (int d = 0; d < 3; d++)
        if (q[d] <= B.bmin[d] || q[d] >= B.bmax[d]) return false;
      return sdf[grains[g].body].signedSkeletonDistance(q) < 0.0;
    };
    for (size_t v = voff[p.i]; v < voff[p.i + 1]; v++) nb[k] += inside(p.j, wv[v] - D);
    for (size_t v = voff[p.j]; v < voff[p.j + 1]; v++) nb[k] += inside(p.i, wv[v] + D);
  }
  return std::accumulate(nb.begin(), nb.end(), (size_t)0);
}

void ShapePacker::run() {
  double t0 = now();
  const double margin = target.margin * meanRmax;
  report.grown = grow();
  if (!report.grown) {
    // the largest admissible size is used, and the cell keeps its size
    log("the grains cannot reach their size: the solid fraction is too high for this method");
  }
  double ov = fire(5000, margin, 0.0, 0.1 * target.tol * meanRmax);
  // FIRE may be slow to remove the last overlaps
  if (ov > 0.1 * target.tol * meanRmax) newton(100, margin, 0.0, 0.5 * margin);
  report.timeGrowth = now() - t0;
  buildList(0.02 * meanRmax);
  log("size " + std::to_string(scale) + ", " + std::to_string(countCrossings()) + " crossings, reached in " + std::to_string(report.timeGrowth) + " s");

  if (!report.grown) {
    for (Grain& g : grains) g.h0 *= scale;
    report.solidFraction *= scale * scale * scale;
    scale = 1.0;
  }
  if (target.coordination > 0.0) {
    if (target.learning != "none") learn();
    closeGaps();
  }
  measure();
  report.time = now() - t0;
}

// ==================================================================================================
//  OUTPUT FILES
// ==================================================================================================

void ShapePacker::saveConf(const std::string& confName, const std::string& shapeName) const {
  std::ofstream shp(shapeName);
  for (const Body& B : bodies) {
    Shape S = B.shape;
    S.write(shp);
  }
  const bool walls = !target.periodic;
  const double Rw = 0.2 * meanRmax;
  vec3r L(h.xx, h.yy, h.zz);
  shp << std::scientific << std::setprecision(16);
  if (walls) {
    for (int d = 0; d < 3; d++) {
      vec3r e = 0.5 * L + vec3r(Rw, Rw, Rw);
      e[d] = 0.0;
      int a = (d + 1) % 3, b = (d + 2) % 3;
      vec3r ext = e + vec3r(Rw, Rw, Rw);
      shp << "<\nname " << "xyz"[d] << "-wall\nradius " << Rw << "\npreCompDone y\nvolume "
          << 8.0 * ext.x * ext.y * ext.z << "\nI/m 1 1 1\nobb.extent " << ext
          << "\nobb.center 0 0 0\nobb.e1 1 0 0\nobb.e2 0 1 0\nobb.e3 0 0 1\nnv 4\n";
      for (int k = 0; k < 4; k++) {
        vec3r v;
        v[a] = (k == 0 || k == 3) ? e[a] : -e[a];
        v[b] = (k < 2) ? e[b] : -e[b];
        shp << v << '\n';
      }
      shp << "ne 4\n0 1\n1 2\n2 3\n3 0\nnf 1\n4 0 1 2 3\n>\n";
    }
  }

  // Only the geometry matters here. The other parameters are placeholders to be set by the user
  std::ofstream os(confName);
  os << "Rockable 21-08-2022\nt 0\ntmax 1\ndt 1e-6\ninterVerlet 1e-5\ninterConf 1e-2\n";
  os << std::scientific << std::setprecision(16);
  os << "DVerlet " << 0.1 * meanRmax << "\ndVerlet " << 0.05 * meanRmax << '\n';
  os << "density 0 2700\ndensity 1 2700\ngravity 0 0 0\nforceLaw Default\n";
  for (const char* g : {"0 0", "0 1"})
    os << "knContact " << g << " 1e6\nen2Contact " << g << " 0.01\nktContact " << g << " 1e6\nmuContact " << g
       << " 0.3\nkrContact " << g << " 0\nmurContact " << g << " 0\n";
  if (target.periodic) os << "usePeriodicCell 1\nh " << h << "\nmh 0.05\n";
  os << "iconf 0\nnDriven " << (walls ? 6 : 0) << "\nshapeFile " << shapeName << "\nprecision 16\n";
  os << "Particles " << grains.size() + (walls ? 6 : 0) << '\n';
  os << "#name group cluster homothety pos vel acc Q vrot arot\n";
  size_t cl = 0;
  auto put = [&](const std::string& name, int group, double hom, const vec3r& x, const quat& Q) {
    os << name << ' ' << group << ' ' << cl++ << ' ' << hom << ' ' << x << " 0 0 0 0 0 0 " << Q << " 0 0 0 0 0 0\n";
  };
  if (walls)
    for (int d = 0; d < 3; d++)
      for (int side = 0; side < 2; side++) {
        vec3r x = 0.5 * L;
        x[d] = side ? L[d] + Rw : -Rw;
        put(std::string(1, "xyz"[d]) + "-wall", 1, 1.0, x, quat());
      }
  for (size_t i = 0; i < grains.size(); i++) {
    vec3r x = grains[i].x;
    if (target.periodic) {
      vec3r s = hinv * x;
      for (int d = 0; d < 3; d++) s[d] -= floor(s[d]);
      x = h * s;
    }
    put(bodies[grains[i].body].shape.name, 0, H(i), x, grains[i].Q);
  }
}

void ShapePacker::saveContacts(const std::string& name) const {
  std::ofstream os(name);
  os << "# i j dn nx ny nz (n from j to i, smallest distance of each touching pair)\n" << std::setprecision(10);
  for (const Pair& p : pairs) {
    Hit best;
    double gap = pairGap(p, &best);
    if (gap <= target.tol * meanRmax) os << p.i << ' ' << p.j << ' ' << gap << ' ' << best.n << '\n';
  }
}
