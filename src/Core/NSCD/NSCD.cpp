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

#include "NSCD.hpp"
#include "Core/Rockable.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// Largest eigenvalue of the symmetric 2x2 matrix [[a, b], [b, d]]
double largestEigenvalue(double a, double b, double d) {
  double hs = 0.5 * (a - d);
  return 0.5 * (a + d) + sqrt(hs * hs + b * b);
}

// Q.diag(d).Q^-1, i.e. a diagonal tensor of the body frame expressed in the world frame
mat9r rotateDiagonal(const quat& Q, const vec3r& d) {
  quat Qinv = Q.get_conjugated();
  mat9r M;
  for (size_t c = 0; c < 3; c++) {
    vec3r e;
    e[c] = 1.0;
    vec3r eb = Qinv * e;
    vec3r col = Q * vec3r(d.x * eb.x, d.y * eb.y, d.z * eb.z);
    M[c] = col.x;
    M[3 + c] = col.y;
    M[6 + c] = col.z;
  }
  return M;
}

// Solves A.x = b (n <= 6) with a Gauss elimination with partial pivoting; A and b are modified
void gaussSolve(int n, double A[6][6], double b[6], double x[6]) {
  for (int k = 0; k < n; k++) {
    int piv = k;
    for (int r = k + 1; r < n; r++) {
      if (fabs(A[r][k]) > fabs(A[piv][k])) piv = r;
    }
    if (piv != k) {
      for (int c = 0; c < n; c++) std::swap(A[k][c], A[piv][c]);
      std::swap(b[k], b[piv]);
    }
    for (int r = k + 1; r < n; r++) {
      double f = A[r][k] / A[k][k];
      for (int c = k; c < n; c++) A[r][c] -= f * A[k][c];
      b[r] -= f * b[k];
    }
  }
  for (int k = n - 1; k >= 0; k--) {
    double s = b[k];
    for (int c = k + 1; c < n; c++) s -= A[k][c] * x[c];
    x[k] = s / A[k][k];
  }
}


// Torque-free rotation of a rigid body over dt in the body frame (Euler equations I dw/dt = (I w) x w), integrated
// with the implicit midpoint rule (Newton iterations): the kinetic energy and the norm of the angular momentum are
// exactly conserved, and the scheme is stable whatever dt (the explicit scheme amplifies the precession of a
// spinning elongated body by sqrt(1 + (Omega dt)^2) at each step)
vec3r torqueFreeMidpoint(const vec3r& I, const vec3r& w0, double dt) {
  vec3r w1 = w0;
  for (int it = 0; it < 20; it++) {
    vec3r wm = 0.5 * (w0 + w1);
    vec3r Iwm = component_product(I, wm);
    vec3r G = component_product(I, w1 - w0) - dt * cross(Iwm, wm);
    // Jacobian: diag(I) - dt/2 (skew(I wm) - skew(wm) diag(I))
    const double Sa[3][3] = {{0.0, -Iwm.z, Iwm.y}, {Iwm.z, 0.0, -Iwm.x}, {-Iwm.y, Iwm.x, 0.0}};
    const double Sw[3][3] = {{0.0, -wm.z, wm.y}, {wm.z, 0.0, -wm.x}, {-wm.y, wm.x, 0.0}};
    double A[6][6], b[6], x[6];
    for (int r = 0; r < 3; r++) {
      for (int c = 0; c < 3; c++) A[r][c] = ((r == c) ? I[r] : 0.0) - 0.5 * dt * (Sa[r][c] - Sw[r][c] * I[c]);
      b[r] = -G[r];
    }
    gaussSolve(3, A, b, x);
    vec3r dw(x[0], x[1], x[2]);
    w1 += dw;
    if (norm(dw) <= 1e-14 * norm(w1)) break;
  }
  return w1;
}

}  // namespace

NSCD::NSCD(Rockable* rockable) : Rock(rockable) {
  idMuContact = Rock->dataTable.add("muContact");
  idMurContact = Rock->dataTable.add("murContact");
  idMutContact = Rock->dataTable.add("mutContact");
}

/**
 * Reads an NSCD parameter. The keyword is the one found in the input file (e.g. NSCD_en).
 */
void NSCD::read(const std::string& keyword, std::istream& is) {
  if (keyword == "NSCD_en") {
    is >> en;
  } else if (keyword == "NSCD_et") {
    is >> et;
  } else if (keyword == "NSCD_tol") {
    is >> tol;
  } else if (keyword == "NSCD_iterMin") {
    is >> iterMin;
  } else if (keyword == "NSCD_iterMax") {
    is >> iterMax;
  } else if (keyword == "NSCD_gapMax") {
    is >> gapMax;
  } else if (keyword == "NSCD_gapFactor") {
    is >> gapFactor;
  } else if (keyword == "NSCD_gapCorrection") {
    is >> gapCorrection;
  } else if (keyword == "NSCD_gapCorrectionTol") {
    is >> gapCorrectionTol;
  } else if (keyword == "NSCD_gapCorrectionVmax") {
    is >> gapCorrectionVmax;
  } else if (keyword == "NSCD_localIterMax") {
    is >> localIterMax;
    if (localIterMax < 1) localIterMax = 1;
  } else if (keyword == "NSCD_ordering") {
    is >> ordering;
  } else if (keyword == "NSCD_warmStart") {
    is >> warmStart;
  } else if (keyword == "NSCD_logEvery") {
    is >> logEvery;
  } else if (keyword == "NSCD_localSolver") {
    is >> localSolver;
  } else if (keyword == "NSCD_criterion") {
    std::string name;
    is >> name;
    if (name == "quadratic") {
      criterion = Quadratic;
    } else if (name == "C1") {
      criterion = C1;
    } else if (name == "C2") {
      criterion = C2;
    } else if (name == "C3") {
      criterion = C3;
    } else {
      Logger::warn("NSCD_criterion {} is unknown (quadratic, C1, C2 or C3), quadratic is used", name);
      criterion = Quadratic;
    }
  } else if (keyword == "NSCD_nIterAfterConv") {
    is >> nIterAfterConv;
    if (nIterAfterConv < 1) nIterAfterConv = 1;
  } else if (keyword == "NSCD_parallel") {
    is >> parallel;
  } else if (keyword == "NSCD_gyroscopic") {
    std::string name;
    is >> name;
    if (name == "explicit") {
      gyroscopic = GyroExplicit;
    } else if (name == "midpoint") {
      gyroscopic = GyroMidpoint;
    } else {
      Logger::warn("NSCD_gyroscopic {} is unknown (explicit or midpoint), midpoint is used", name);
      gyroscopic = GyroMidpoint;
    }
  } else if (keyword == "NSCD_dumpDelassus") {
    int b{0};
    is >> b;
    dumpDelassus = (b != 0);
  } else if (keyword == "NSCD_torqueCompliance") {
    is >> torqueCompliance;
  } else if (keyword == "NSCD_reducedRadius") {
    std::string name;
    is >> name;
    if (name == "sphere") {
      reducedRadius = EquivalentSphere;
    } else if (name == "minkowski") {
      reducedRadius = Minkowski;
    } else if (name == "curvature") {
      reducedRadius = Curvature;
    } else {
      Logger::warn("NSCD_reducedRadius {} is unknown (sphere, minkowski or curvature), sphere is used", name);
      reducedRadius = EquivalentSphere;
    }
  }
}

void NSCD::write(std::ostream& os) const {
  const char* radiusNames[] = {"sphere", "minkowski", "curvature"};
  os << "NSCD_en " << en << '\n';
  os << "NSCD_et " << et << '\n';
  const char* criterionNames[] = {"quadratic", "C1", "C2", "C3"};
  os << "NSCD_tol " << tol << '\n';
  os << "NSCD_criterion " << criterionNames[criterion] << '\n';
  os << "NSCD_nIterAfterConv " << nIterAfterConv << '\n';
  os << "NSCD_iterMin " << iterMin << '\n';
  os << "NSCD_iterMax " << iterMax << '\n';
  os << "NSCD_gapMax " << gapMax << '\n';
  os << "NSCD_gapFactor " << gapFactor << '\n';
  os << "NSCD_gapCorrection " << gapCorrection << '\n';
  os << "NSCD_gapCorrectionTol " << gapCorrectionTol << '\n';
  os << "NSCD_gapCorrectionVmax " << gapCorrectionVmax << '\n';
  os << "NSCD_localIterMax " << localIterMax << '\n';
  os << "NSCD_ordering " << ordering << '\n';
  os << "NSCD_warmStart " << warmStart << '\n';
  os << "NSCD_logEvery " << logEvery << '\n';
  os << "NSCD_localSolver " << localSolver << '\n';
  os << "NSCD_reducedRadius " << radiusNames[reducedRadius] << '\n';
  os << "NSCD_torqueCompliance " << torqueCompliance << '\n';
  os << "NSCD_parallel " << parallel << '\n';
  os << "NSCD_gyroscopic " << ((gyroscopic == GyroExplicit) ? "explicit" : "midpoint") << '\n';
}

/**
 * Some features of Rockable are not handled by NSCD. They must not be ignored silently: the computation is stopped
 * when it would be meaningless (periodic cell), and a warning is displayed otherwise.
 */
void NSCD::checkCompatibility() const {
#ifdef ROCKABLE_ENABLE_PERIODIC
  if (Rock->usePeriodicCell == 1) {
    Logger::error("The integrator NSCD does not handle the periodic cell (usePeriodicCell 1)");
    exit(-1);
  }
#endif
  if (Rock->useSoftParticles == 1) {
    Logger::warn("NSCD: the particles are rigid, the deformation of the soft particles is not updated");
  }
  for (const auto& interfaces : Rock->Interfaces) {
    if (!interfaces.empty()) {
      Logger::warn("NSCD: the breakable interfaces are ignored (the bonds are considered as frictional contacts)");
      break;
    }
  }
  if (!Rock->joints.empty()) {
    Logger::warn("NSCD: the spring joints are ignored");
  }
  if (Rock->numericalDampingCoeff > 0.0 || Rock->velocityBarrier > 0.0 || Rock->angularVelocityBarrier > 0.0) {
    Logger::warn("NSCD: the numerical damping and the velocity barriers are ignored");
  }
}

/**
 * One time step of the Moreau-Jean scheme. It replaces a time step of the explicit DEM.
 */
void NSCD::step() {
  if (Rock->System.ServoFunction != nullptr) Rock->System.ServoFunction(*Rock);

  prepareBodies();
  prepareContacts();
  solve();
  if (logEvery > 0 && (stepCount++ % logEvery) == 0) {
    if (!logFile.is_open()) logFile.open("NSCD.txt");
    logFile << Rock->t << ' ' << lastNbContacts << ' ' << lastNbIter << ' ' << lastCrit << ' ' << lastNbColors << ' '
            << lastNbInterface << ' ' << lastNbActive << ' ' << lastMeanLocalIter << '\n'
            << std::flush;
  }
  updateBodies();
}

/**
 * Inertia tensor of body k in the world frame
 */
mat9r NSCD::worldInertia(size_t k) const {
  const Particle& P = Rock->Particles[k];
  return rotateDiagonal(P.Q, P.inertia);
}

/**
 * Inverse masses and inertia, and free velocities (velocities at the end of the step without contact forces).
 * Driven bodies have infinite masses, except for the components that are controlled by a force or a moment.
 */
void NSCD::prepareBodies() {
  const size_t nb = Rock->Particles.size();
  const size_t nDriven = Rock->nDriven;
  const double dt = Rock->dt;
  v.resize(nb);
  w.resize(nb);
  invM.resize(nb);
  invI.resize(nb);

#pragma omp parallel for default(shared)
  for (size_t k = 0; k < nb; ++k) {
    Particle& P = Rock->Particles[k];
    v[k] = P.vel;
    w[k] = P.vrot;
    P.force.reset();
    P.moment.reset();
    if (k < nDriven) {
      invM[k].reset();
      invI[k].reset();
      continue;
    }

    invM[k].set(1.0 / P.mass);
    invI[k] = rotateDiagonal(P.Q, vec3r(1.0 / P.inertia.x, 1.0 / P.inertia.y, 1.0 / P.inertia.z));

    vec3r Fext = P.mass * Rock->gravity;
    vec3r Mext;
    if (Rock->bodyForce != nullptr) {
      vec3r f, m;
      Rock->bodyForce->getForceAndMoment(k, f, m);
      Fext += f;
      Mext += m;
      P.force = f;
      P.moment = m;
    }

    // gyroscopic term, computed in the body frame
    quat Qinv = P.Q.get_conjugated();
    vec3r wb = Qinv * P.vrot;
    v[k] += dt * component_product(invM[k], Fext);
    if (gyroscopic == GyroMidpoint) {
      w[k] = P.Q * torqueFreeMidpoint(P.inertia, wb, dt) + dt * (invI[k] * Mext);
    } else {
      vec3r Iwb(P.inertia.x * wb.x, P.inertia.y * wb.y, P.inertia.z * wb.z);
      vec3r gyro = P.Q * cross(Iwb, wb);
      w[k] += dt * (invI[k] * (Mext + gyro));
    }
  }

  // Controlled components of the driven bodies
  std::vector<vec3r> rotFree(nDriven);  // 1 for the rotation components controlled by a moment
  std::vector<vec3r> Mimp(nDriven);     // imposed moments
  for (const auto& C : Rock->System.controls) {
    const size_t k = C.i;
    if (k >= nDriven) continue;
    const Particle& P = Rock->Particles[k];
    switch (C.type) {
      case _x_Vel_: v[k].x = C.value; break;
      case _y_Vel_: v[k].y = C.value; break;
      case _z_Vel_: v[k].z = C.value; break;
      case _xrot_Vel_: w[k].x = C.value; break;
      case _yrot_Vel_: w[k].y = C.value; break;
      case _zrot_Vel_: w[k].z = C.value; break;
      case _xyzrot_Vel_: w[k] = C.vec_value; break;
      case _x_For_:
        invM[k].x = 1.0 / P.mass;
        v[k].x += dt * C.value / P.mass;
        break;
      case _y_For_:
        invM[k].y = 1.0 / P.mass;
        v[k].y += dt * C.value / P.mass;
        break;
      case _z_For_:
        invM[k].z = 1.0 / P.mass;
        v[k].z += dt * C.value / P.mass;
        break;
      case _xrot_Mom_:
        rotFree[k].x = 1.0;
        Mimp[k].x = C.value;
        break;
      case _yrot_Mom_:
        rotFree[k].y = 1.0;
        Mimp[k].y = C.value;
        break;
      case _zrot_Mom_:
        rotFree[k].z = 1.0;
        Mimp[k].z = C.value;
        break;
      case _xyzrot_Mom_:
        rotFree[k].set(1.0);
        Mimp[k] = C.vec_value;
        break;
      default:
        break;
    }
  }

  // For the rotations controlled by a moment, the inverse inertia is the inverse of the inertia
  // restricted to the free components (the other components are imposed)
  for (size_t k = 0; k < nDriven; ++k) {
    if (norm2(rotFree[k]) == 0.0) continue;
    mat9r Iw = worldInertia(k);
    mat9r A;
    for (size_t a = 0; a < 3; a++) {
      for (size_t b = 0; b < 3; b++) {
        A[3 * a + b] = rotFree[k][a] * rotFree[k][b] * Iw[3 * a + b];
      }
      if (rotFree[k][a] == 0.0) A[3 * a + a] = 1.0;
    }
    mat9r Ainv = A.get_inverse();
    for (size_t a = 0; a < 3; a++) {
      for (size_t b = 0; b < 3; b++) {
        invI[k][3 * a + b] = rotFree[k][a] * rotFree[k][b] * Ainv[3 * a + b];
      }
    }
    w[k] += dt * (invI[k] * Mimp[k]);
  }

  movable.resize(nb);
  for (size_t k = 0; k < nb; ++k) {
    movable[k] = (norm2(invM[k]) > 0.0 || !(invI[k] == mat9r())) ? 1 : 0;
  }
}

/**
 * Reduced radius used for the rolling and twisting resistances: R = Ri Rj / (Ri + Rj), with
 *   - EquivalentSphere: radius of the sphere having the same volume as the body, or infinite for a face,
 *   - Minkowski: Minkowski radius of the bodies,
 *   - Curvature: smallest radius of curvature of the sub-elements in contact (r for vertices and edges,
 *     infinite for faces).
 */
double NSCD::reducedRadiusOf(const Interaction& I) const {
  const double inf = std::numeric_limits<double>::infinity();
  const Particle& Pi = Rock->Particles[I.i];
  const Particle& Pj = Rock->Particles[I.j];
  double Ri = inf, Rj = inf;

  switch (reducedRadius) {
    case EquivalentSphere: {
      auto Req = [&](const Particle& P) {
        double h = P.homothety;
        return cbrt(3.0 * P.shape->volume * h * h * h / (4.0 * M_PI));
      };
      // a face is flat (infinite radius), which is in particular the case of the walls
      Ri = Req(Pi);
      Rj = (I.type == vfType) ? inf : Req(Pj);
    } break;
    case Minkowski: {
      Ri = Pi.MinkowskiRadius();
      Rj = Pj.MinkowskiRadius();
    } break;
    case Curvature: {
      // the sub-element of i is a vertex (vv, ve, vf) or an edge (ee),
      // the sub-element of j is a vertex (vv), an edge (ve, ee) or a face (vf)
      Ri = Pi.MinkowskiRadius();
      Rj = (I.type == vfType) ? inf : Pj.MinkowskiRadius();
    } break;
  }

  double invR = 1.0 / Ri + 1.0 / Rj;  // 1/inf = 0
  return (invR > 0.0) ? 1.0 / invR : 0.0;
}

/**
 * Velocity increments (relative velocity at the contact point and relative angular velocity)
 * produced by the impulse p and the impulsive torque m applied on i (and -p, -m on j)
 */
void NSCD::response(const Contact& c, const vec3r& p, const vec3r& m, vec3r& dU, vec3r& dOmega) const {
  vec3r dwi = invI[c.i] * (cross(c.ri, p) + m);
  vec3r dwj = invI[c.j] * (cross(c.rj, p) + m);
  dU = component_product(invM[c.i], p) + cross(dwi, c.ri) + component_product(invM[c.j], p) + cross(dwj, c.rj);
  dOmega = dwi + dwj;
}

/**
 * The impulse p and the impulsive torque m are applied on body i, and -p, -m on body j
 */
void NSCD::applyImpulse(const Contact& c, const vec3r& p, const vec3r& m) {
  // bodies whose motion is imposed are not written (several threads may share them)
  if (movable[c.i]) {
    v[c.i] += component_product(invM[c.i], p);
    w[c.i] += invI[c.i] * (cross(c.ri, p) + m);
  }
  if (movable[c.j]) {
    v[c.j] -= component_product(invM[c.j], p);
    w[c.j] -= invI[c.j] * (cross(c.rj, p) + m);
  }
}

/**
 * Domain decomposition: the movable bodies are distributed into slabs (one per thread) along the direction of
 * largest extent. A contact whose movable bodies belong to a single slab is an interior contact of this slab;
 * a contact between slabs m and m + 1 belongs to the interface m; the other contacts (between non-adjacent
 * slabs) are 'far' contacts. The contacts are sorted in this order: interiors of the slabs (nD ranges),
 * interfaces (nD - 1 ranges), far contacts (1 range). The interior contacts of the different slabs can be
 * solved in parallel, then the even interfaces in parallel, then the odd interfaces in parallel, and finally
 * the far contacts sequentially.
 */
void NSCD::decomposeDomains() {
  int nThreads = 1;
#ifdef _OPENMP
  nThreads = omp_get_max_threads();
#endif
  const size_t nD = (size_t)std::max(1, nThreads);
  const size_t nb = Rock->Particles.size();

  // direction of largest extent of the movable bodies
  vec3r pmin(1e300, 1e300, 1e300), pmax(-1e300, -1e300, -1e300);
  std::vector<size_t> mov;
  for (size_t k = 0; k < nb; ++k) {
    if (!movable[k]) continue;
    mov.push_back(k);
    const vec3r& p = Rock->Particles[k].pos;
    for (int a = 0; a < 3; a++) {
      pmin[a] = std::min(pmin[a], p[a]);
      pmax[a] = std::max(pmax[a], p[a]);
    }
  }
  vec3r ext = pmax - pmin;
  int axis = (ext.x >= ext.y && ext.x >= ext.z) ? 0 : ((ext.y >= ext.z) ? 1 : 2);
  std::sort(mov.begin(), mov.end(),
            [&](size_t a, size_t b) { return Rock->Particles[a].pos[axis] < Rock->Particles[b].pos[axis]; });
  std::vector<int> domain(nb, -1);
  for (size_t r = 0; r < mov.size(); ++r) domain[mov[r]] = (int)(r * nD / mov.size());

  // range of each contact: d (interior of slab d), nD + m (interface between m and m + 1), 2 nD - 1 (far)
  const size_t nRanges = 2 * nD;
  std::vector<size_t> dc(contacts.size());
  for (size_t ic = 0; ic < contacts.size(); ++ic) {
    int di = domain[contacts[ic].i], dj = domain[contacts[ic].j];
    if (di < 0) di = dj;
    if (dj < 0) dj = di;
    const int dmin = std::min(di, dj), dmax = std::max(di, dj);
    if (dmin == dmax) {
      dc[ic] = (size_t)dmin;
    } else if (dmax == dmin + 1) {
      dc[ic] = nD + (size_t)dmin;
    } else {
      dc[ic] = nRanges - 1;
    }
  }

  std::vector<size_t> count(nRanges + 1, 0);
  for (size_t d : dc) count[d + 1]++;
  for (size_t d = 0; d < nRanges; d++) count[d + 1] += count[d];
  colorStart = count;
  std::vector<Contact> sorted(contacts.size());
  for (size_t ic = 0; ic < contacts.size(); ++ic) sorted[count[dc[ic]]++] = contacts[ic];
  contacts.swap(sorted);
  lastNbColors = nD;
  lastNbInterface = colorStart[nRanges] - colorStart[nD];
}

/**
 * Greedy colouring of the contacts: two contacts sharing a movable body have different colours, so that
 * the contacts of a same colour can be solved in parallel. The contacts are sorted by colour.
 * If parallel is 0, a single colour is used (sequential Gauss-Seidel in the order of the neighbour list).
 */
void NSCD::colorContacts() {
  colorStart.clear();
  if (parallel == 0 || contacts.empty()) {
    colorStart.push_back(0);
    colorStart.push_back(contacts.size());
    lastNbColors = 1;
    return;
  }

  std::vector<std::vector<int>> usedColors(Rock->Particles.size());
  std::vector<int> color(contacts.size());
  int nColors = 0;
  std::vector<char> taken;
  for (size_t ic = 0; ic < contacts.size(); ++ic) {
    const Contact& c = contacts[ic];
    taken.assign(nColors + 1, 0);
    if (movable[c.i])
      for (int col : usedColors[c.i]) taken[col] = 1;
    if (movable[c.j])
      for (int col : usedColors[c.j]) taken[col] = 1;
    int col = 0;
    while (taken[col]) col++;
    color[ic] = col;
    if (col == nColors) nColors++;
    if (movable[c.i]) usedColors[c.i].push_back(col);
    if (movable[c.j]) usedColors[c.j].push_back(col);
  }

  // sort the contacts by colour (stable, so that the order of the neighbour list is kept within a colour)
  std::vector<size_t> count(nColors + 1, 0);
  for (int col : color) count[col + 1]++;
  for (int col = 0; col < nColors; col++) count[col + 1] += count[col];
  colorStart = count;
  std::vector<Contact> sorted(contacts.size());
  for (size_t ic = 0; ic < contacts.size(); ++ic) sorted[count[color[ic]]++] = contacts[ic];
  contacts.swap(sorted);
  lastNbColors = nColors;
}

/**
 * Local relative velocities (body i relative to body j) with the current iterated velocities:
 * velocity at the contact point (n, t1, t2) and angular velocity (n, t1, t2)
 */
void NSCD::localVelocity(const Contact& c, double U[6]) const {
  vec3r Ug = (v[c.i] + cross(w[c.i], c.ri)) - (v[c.j] + cross(w[c.j], c.rj));
  U[0] = Ug * c.n;
  U[1] = Ug * c.t1;
  U[2] = Ug * c.t2;
  if (c.ndof == 6) {
    vec3r Om = w[c.i] - w[c.j];
    U[3] = Om * c.n;
    U[4] = Om * c.t1;
    U[5] = Om * c.t2;
  }
}

/**
 * Update the geometry of all interactions of the neighbour list and select the ones
 * that are close enough to be (or to become during the step) a contact.
 */
void NSCD::prepareContacts() {
  const double dt = Rock->dt;
  // Maximum gap of the contacts handled during the step. Automatic value: a contact can only close if its gap
  // is smaller than dt times the relative velocity of its points, which is bounded by the sum of the bounds
  // |v| + |w| Rmax of the two bodies (at the beginning of the step and with the free velocities); a safety
  // factor accounts for the velocity changes due to the contacts during the step.
  double gmax = gapMax;
  const double gapTol = (gapCorrectionTol < 0.0) ? norm(Rock->gravity) * dt * dt : gapCorrectionTol;
  double vCorrMax = (gapCorrectionVmax < 0.0) ? sqrt(2.0 * norm(Rock->gravity) * gapTol) : gapCorrectionVmax;
  if (gapCorrection > 0.0 && vCorrMax <= 0.0 && !warnedGapCorrection) {
    warnedGapCorrection = true;
    Logger::warn("NSCD_gapCorrection: the maximum correction velocity is zero (no gravity?), set NSCD_gapCorrectionVmax");
  }
  if (gapMax < 0.0) {
    double smax = 0.0;
    for (size_t k = 0; k < Rock->Particles.size(); ++k) {
      const Particle& P = Rock->Particles[k];
      const double Rk = (P.shape != nullptr) ? P.shape->Rmax * P.homothety : 0.0;
      const double s0 = norm(P.vel) + norm(P.vrot) * Rk;
      const double s1 = norm(v[k]) + norm(w[k]) * Rk;
      smax = std::max(smax, std::max(s0, s1));
    }
    gmax = std::min(Rock->dVerlet, gapFactor * dt * 2.0 * smax);
  }

  // Geometric update (in parallel), then selection (sequential)
  auto& vecInter = Rock->m_vecInteractions;
  std::vector<std::vector<char>> valid(vecInter.size());
#pragma omp parallel for default(shared)
  for (size_t k = 0; k < vecInter.size(); ++k) {
    valid[k].resize(vecInter[k].size());
    for (size_t l = 0; l < vecInter[k].size(); ++l) {
      Interaction* I = vecInter[k][l];
      valid[k][l] = Interaction::UpdateDispatcher[I->type](*I, Rock->Particles[I->i], Rock->Particles[I->j]) ? 1 : 0;
    }
  }

  contacts.clear();
  std::vector<char> touching;  // contact closed, closing during the step, or loaded at the previous step
  for (size_t k = 0; k < vecInter.size(); ++k) {
    for (size_t l = 0; l < vecInter[k].size(); ++l) {
      Interaction* I = vecInter[k][l];
      if (!valid[k][l] || I->dn > gmax) {
        I->fn = 0.0;
        I->ft.reset();
        I->mom.reset();
        continue;
      }
      // no contact between two bodies whose motions are fully imposed
      if (!movable[I->i] && !movable[I->j]) continue;

      Contact c;
      c.I = I;
      c.i = I->i;
      c.j = I->j;
      c.n = I->n;
      c.ri = I->pos - Rock->Particles[c.i].pos;
      c.rj = I->pos - Rock->Particles[c.j].pos;

      const Particle& Pi = Rock->Particles[c.i];
      const Particle& Pj = Rock->Particles[c.j];
      c.mu = Rock->dataTable.get(idMuContact, Pi.group, Pj.group);
      double mur = Rock->dataTable.get(idMurContact, Pi.group, Pj.group);
      double mut = Rock->dataTable.get(idMutContact, Pi.group, Pj.group);
      c.ndof = (mur > 0.0 || mut > 0.0) ? 6 : 3;
      if (c.ndof == 6) {
        double R = reducedRadiusOf(*I);
        c.R = R;
        c.muRr = mur * R;
        c.muTr = mut * R;
      }

      // relative velocity at the beginning of the step (for the restitution law)
      vec3r U0 = (Pi.vel + cross(Pi.vrot, c.ri)) - (Pj.vel + cross(Pj.vrot, c.rj));
      double Un0 = U0 * c.n;
      vec3r Ut0 = U0 - Un0 * c.n;

      // local frame: t1 along the sliding velocity if any, otherwise arbitrary
      double nUt0 = norm(Ut0);
      if (nUt0 > 1e-12) {
        c.t1 = Ut0 / nUt0;
      } else {
        c.t1 = (fabs(c.n.x) < 0.9) ? cross(c.n, vec3r::unit_x()) : cross(c.n, vec3r::unit_y());
        c.t1.normalize();
      }
      c.t2 = cross(c.n, c.t1);

      // Delassus operator in the local frame, column by column
      const vec3r B[3] = {c.n, c.t1, c.t2};
      for (int b = 0; b < c.ndof; b++) {
        vec3r p, m, dU, dOm;
        if (b < 3) {
          p = B[b];
        } else {
          m = B[b - 3];
        }
        response(c, p, m, dU, dOm);
        for (int a = 0; a < c.ndof; a++) {
          c.W[a][b] = (a < 3) ? dU * B[a] : dOm * B[a - 3];
        }
      }

      // Targeted velocities.
      // Normal: if the gap is open and is not predicted to close during the step (with the free velocities),
      //         Signorini condition with anticipation (g + dt Un >= 0). Otherwise, Newton impact law
      //         (Un >= -en Un0), en being applied only to impacts (contacts that were not active and are closing).
      // Tangential: sticking (with a tangential restitution for impacts).
      // Rotations: no relative rotation when the rolling/twisting resistances are not exceeded.
      vec3r Uf = (v[c.i] + cross(w[c.i], c.ri)) - (v[c.j] + cross(w[c.j], c.rj));
      const bool closing = (I->dn + dt * std::min(Un0, Uf * c.n) <= 0.0);
      const bool impact = (I->fn == 0.0 && Un0 < 0.0);
      const double e_n = impact ? en : 0.0;
      const double e_t = impact ? et : 0.0;
      c.Utarget[0] = (I->dn > 0.0 && !closing) ? -I->dn / dt : -e_n * std::min(Un0, 0.0);
      // Correction of the interpenetration (Baumgarte-like stabilisation at the velocity level): the targeted
      // normal velocity is shifted so that a fraction beta of the interpenetration beyond a tolerance is removed
      // in one step. The Signorini graph is translated, not regularised. The correction velocity is limited, since
      // it is kept by the bodies after the correction (it is not stopped by the contact, f_n >= 0).
      if (gapCorrection > 0.0 && I->dn < -gapTol) {
        const double vCorr = std::min(vCorrMax, -gapCorrection * (I->dn + gapTol) / dt);
        c.Utarget[0] = std::max(c.Utarget[0], vCorr);
      }
      c.Utarget[1] = -e_t * (Ut0 * c.t1);
      c.Utarget[2] = -e_t * (Ut0 * c.t2);
      c.Utarget[3] = c.Utarget[4] = c.Utarget[5] = 0.0;

      // warm start from the forces of the previous step
      vec3r Pg = warmStart * dt * (I->fn * c.n + I->ft);
      vec3r Mg = warmStart * dt * I->mom;
      c.P[0] = Pg * c.n;
      c.P[1] = Pg * c.t1;
      c.P[2] = Pg * c.t2;
      c.P[3] = Mg * c.n;
      c.P[4] = Mg * c.t1;
      c.P[5] = Mg * c.t2;
      if (c.P[0] <= 0.0 || c.ndof == 3) c.P[3] = c.P[4] = c.P[5] = 0.0;
      if (c.P[0] <= 0.0) c.P[0] = c.P[1] = c.P[2] = 0.0;

      contacts.push_back(c);
      touching.push_back((I->dn <= 0.0 || closing || I->fn > 0.0) ? 1 : 0);
    }
  }

  // Rolling and twisting resistances are only applied to the pairs of bodies that touch each other through a
  // single contact: when a pair has several contacts (e.g. an edge or a face lying on a face), the relative
  // rotations are already resisted by the geometry of the contact (and the torques would be undetermined).
  std::map<std::pair<size_t, size_t>, int> nbTouching;
  for (size_t ic = 0; ic < contacts.size(); ++ic) {
    if (contacts[ic].ndof == 6 && touching[ic]) {
      nbTouching[std::minmax(contacts[ic].i, contacts[ic].j)]++;
    }
  }
  for (Contact& c : contacts) {
    if (c.ndof == 6 && nbTouching[std::minmax(c.i, c.j)] > 1) {
      c.ndof = 3;
      c.muRr = c.muTr = 0.0;
      c.P[3] = c.P[4] = c.P[5] = 0.0;
    }
  }

  for (const Contact& c : contacts) {
    applyImpulse(c, c.P[0] * c.n + c.P[1] * c.t1 + c.P[2] * c.t2, c.P[3] * c.n + c.P[4] * c.t1 + c.P[5] * c.t2);
  }
  lastNbContacts = contacts.size();
  if (dumpDelassus && !delassusDumped) {
    // one line per contact: i j ndof n t1 t2 ri rj W (row by row)
    delassusDumped = true;
    std::ofstream file("NSCD_delassus.txt");
    file.precision(15);
    for (const Contact& c : contacts) {
      file << c.i << ' ' << c.j << ' ' << c.ndof << ' ' << c.n << ' ' << c.t1 << ' ' << c.t2 << ' ' << c.ri << ' '
           << c.rj;
      for (int a = 0; a < c.ndof; a++) {
        for (int b = 0; b < c.ndof; b++) file << ' ' << c.W[a][b];
      }
      file << '\n';
    }
  }
  if (ordering == 1 && norm(Rock->gravity) > 0.0) {
    // contacts sorted from the top to the bottom (the sweeping direction being alternated, the weights are
    // transmitted downwards in one sweep, and the reactions upwards in the next one)
    const vec3r g = Rock->gravity;
    std::stable_sort(contacts.begin(), contacts.end(),
                     [&](const Contact& a, const Contact& b) { return (a.I->pos * g) < (b.I->pos * g); });
  }
  if (parallel == 2) {
    decomposeDomains();
  } else {
    colorContacts();
  }
}

/**
 * Solves the local problem of a contact, the other impulses being frozen.
 * U holds the current local relative velocities, obtained with the current impulses P (input),
 * and P is replaced by the solution. If torques is false, only the forces (Pn, Pt) are updated
 * (the torques being frozen), otherwise only the torques are updated (the forces being frozen).
 * The solution is the fixed point of a block Gauss-Seidel with projections:
 *   Pn  <- max(0, Pn - rho_n (Un - Untarget))
 *   Pt  <- proj_{|Pt| <= mu Pn}(Pt - rho_t (Ut - Uttarget))
 *   Ptw <- proj_{|Ptw| <= mu_t R Pn}(Ptw - rho_tw Omega_n)
 *   Pr  <- proj_{|Pr| <= mu_r R Pn}(Pr - rho_r Omega_t)
 * At convergence, the Signorini and Coulomb laws are exactly satisfied, with friction impulses (resp. torques)
 * opposed to the sliding velocity (resp. relative rotation).
 */
size_t NSCD::localSolve(const Contact& c, const double U[6], double P[6], bool torques) const {
  const int nd = c.ndof;
  double Uk[6];
  for (int a = 0; a < nd; a++) Uk[a] = U[a];

  auto changeP = [&](int b, double newValue) {
    double d = newValue - P[b];
    for (int a = 0; a < nd; a++) Uk[a] += c.W[a][b] * d;
    P[b] = newValue;
  };

  // projection of a 2D component (b, b+1) onto the disk of radius rmax, with the step rho
  // (eps is the compliance added to the velocity)
  auto diskUpdate = [&](int b, double rho, double rmax, double eps) {
    double x = P[b] - rho * (Uk[b] + eps * P[b] - c.Utarget[b]);
    double y = P[b + 1] - rho * (Uk[b + 1] + eps * P[b + 1] - c.Utarget[b + 1]);
    double r = sqrt(x * x + y * y);
    if (r > rmax) {
      double f = (r > 0.0) ? rmax / r : 0.0;
      x *= f;
      y *= f;
    }
    changeP(b, x);
    changeP(b + 1, y);
  };

  const double rhon = 1.0 / c.W[0][0];
  const double rhot = 1.0 / largestEigenvalue(c.W[1][1], c.W[1][2], c.W[2][2]);
  // The blocked relative rotations are regularised with a small compliance: Omega + eps P_torque = 0.
  // When a pair of bodies has several contacts, the torques would otherwise be undetermined, and some
  // admissible solutions produce spurious motions (e.g. through unbalanced normal forces and friction).
  double rhotw = 0.0, rhor = 0.0, epstw = 0.0, epsr = 0.0;
  if (nd == 6) {
    epstw = torqueCompliance * c.W[3][3];
    epsr = torqueCompliance * largestEigenvalue(c.W[4][4], c.W[4][5], c.W[5][5]);
    rhotw = 1.0 / (c.W[3][3] + epstw);
    rhor = 1.0 / (largestEigenvalue(c.W[4][4], c.W[4][5], c.W[5][5]) + epsr);
  }

  for (size_t k = 0; k < localIterMax; k++) {
    double Pprev[6];
    for (int a = 0; a < nd; a++) Pprev[a] = P[a];

    if (!torques) {
      double Pn = std::max(0.0, P[0] - rhon * (Uk[0] - c.Utarget[0]));
      changeP(0, Pn);
      diskUpdate(1, rhot, c.mu * Pn, 0.0);
    } else {
      double x = P[3] - rhotw * (Uk[3] + epstw * P[3] - c.Utarget[3]);
      double xmax = c.muTr * P[0];
      changeP(3, std::max(-xmax, std::min(xmax, x)));
      diskUpdate(4, rhor, c.muRr * P[0], epsr);
    }

    double d2 = 0.0, p2 = 0.0;
    for (int a = 0; a < nd; a++) {
      d2 += (P[a] - Pprev[a]) * (P[a] - Pprev[a]);
      p2 += P[a] * P[a];
    }
    if (d2 <= 1e-24 * p2) return k + 1;
  }
  return localIterMax;
}

/**
 * Local solver of Nezamabadi & Radjai: the sticking solution is computed with the full Delassus operator,
 * and the friction impulses and torques are then projected radially (the normal impulse is kept).
 * It is exact for spheres, but the friction is not opposed to the sliding velocity when W is not
 * isotropic in the tangent plane (non-spherical bodies). Kept for comparison purposes.
 */
void NSCD::localSolveRadial(const Contact& c, const double U[6], double P[6]) const {
  const int nd = c.ndof;
  double A[6][6], b[6], dP[6];
  for (int a = 0; a < nd; a++) {
    for (int bb = 0; bb < nd; bb++) A[a][bb] = c.W[a][bb];
    b[a] = c.Utarget[a] - U[a];
  }
  gaussSolve(nd, A, b, dP);
  for (int a = 0; a < nd; a++) P[a] += dP[a];

  if (P[0] <= 0.0) {
    for (int a = 0; a < nd; a++) P[a] = 0.0;
    return;
  }
  auto clampDisk = [&](int k, double rmax) {
    double r = sqrt(P[k] * P[k] + P[k + 1] * P[k + 1]);
    if (r > rmax) {
      P[k] *= rmax / r;
      P[k + 1] *= rmax / r;
    }
  };
  clampDisk(1, c.mu * P[0]);
  if (nd == 6) {
    double xmax = c.muTr * P[0];
    P[3] = std::max(-xmax, std::min(xmax, P[3]));
    clampDisk(4, c.muRr * P[0]);
  }
}

/**
 * Non-linear Gauss-Seidel iterations.
 * Each iteration is made of a sweep of the contacts for the forces, followed (if rolling or twisting resistances
 * are used) by a sweep for the torques. Solving the torques of a contact together with its forces lets the
 * rolling torques enforce the blocked relative rotations before the normal forces of the other contacts of
 * the same pair of bodies have acted, which leads to unbalanced (although admissible) solutions when a pair
 * has several contacts.
 *
 * Convergence criteria (P being the local impulses (Pn, Pt1, Pt2), k the iteration):
 *   Quadratic: sqrt(sum |P_k+1 - P_k|^2 / sum |P_k+1|^2) < tol (the torques divided by R are included)
 *   C1: | |<P_k+1>| - |<P_k>| | / |<P_k+1>| < tol, with <.> the mean over the contacts
 *   C2: | std(P_k+1) - std(P_k) | / std(P_k+1) < tol, with std(P) = sqrt(<|P|^2> - |<P>|^2)
 *   C3: max over the loaded contacts of | |P_k+1| - |P_k| | / |P_k+1| < tol
 * The iterations stop when the criterion is satisfied during nIterAfterConv consecutive iterations
 * (and after at least iterMin iterations).
 */
void NSCD::solve() {
  lastNbIter = 0;
  lastCrit = 0.0;
  lastNbActive = 0;
  lastMeanLocalIter = 0.0;
  if (contacts.empty()) return;

  bool withTorques = false;
  for (const Contact& c : contacts) {
    if (c.ndof == 6) {
      withTorques = true;
      break;
    }
  }

  const double nc = (double)contacts.size();
  double prevMeanNorm = 0.0, prevStd = 0.0;
  size_t nConverged = 0;
  const size_t nRanges = colorStart.size() - 1;  // colours, or domains + interface

  for (size_t iter = 0; iter < iterMax; iter++) {
    Accumulators acc;
    // the sweeping direction is alternated to reduce the bias of the ordering
    const bool forward = (iter % 2 == 0);

    for (int pass = 0; pass < (withTorques ? 2 : 1); pass++) {
      const bool torques = (pass == 1);

      if (parallel == 2) {
        // interior contacts of the domains (in parallel, one domain per thread), then the even interfaces
        // (in parallel), the odd interfaces (in parallel) and the far contacts
        const size_t nD = nRanges / 2;
        std::vector<Accumulators> accD(nD);
        auto sweep = [&](size_t range, Accumulators& a) {
          const size_t begin = colorStart[range], end = colorStart[range + 1];
          for (size_t k = begin; k < end; ++k) {
            solveContact(contacts[forward ? k : end - 1 - (k - begin)], torques, a);
          }
        };
#pragma omp parallel if (nD > 1)
        {
#pragma omp for schedule(static, 1)
          for (size_t d = 0; d < nD; ++d) sweep(d, accD[d]);
#pragma omp for schedule(static, 1)
          for (size_t m = 0; m < nD - 1; m += 2) sweep(nD + m, accD[m]);
#pragma omp for schedule(static, 1)
          for (size_t m = 1; m < nD - 1; m += 2) sweep(nD + m, accD[m]);
        }
        for (const Accumulators& a : accD) {
          acc.sumDP2 += a.sumDP2;
          acc.sumP2 += a.sumP2;
          acc.sumPx += a.sumPx;
          acc.sumPy += a.sumPy;
          acc.sumPz += a.sumPz;
          acc.sumNorm2 += a.sumNorm2;
          acc.maxRel = std::max(acc.maxRel, a.maxRel);
        }
        sweep(nRanges - 1, acc);  // far contacts
      } else {
        // colours (parallel = 1) or a single range (parallel = 0)
        double sumDP2 = 0.0, sumP2 = 0.0, sumPx = 0.0, sumPy = 0.0, sumPz = 0.0, sumNorm2 = 0.0, maxRel = 0.0;
#pragma omp parallel if (parallel == 1 && nRanges > 1) default(shared)
        for (size_t kc = 0; kc < nRanges; ++kc) {
          const size_t cc = forward ? kc : nRanges - 1 - kc;
          const size_t begin = colorStart[cc], end = colorStart[cc + 1];
#pragma omp for schedule(static) reduction(+ : sumDP2, sumP2, sumPx, sumPy, sumPz, sumNorm2) reduction(max : maxRel)
          for (size_t k = begin; k < end; ++k) {
            // within a single range (sequential case), the sweeping direction is also alternated
            const size_t ic = (nRanges == 1 && !forward) ? end - 1 - (k - begin) : k;
            Accumulators a;
            solveContact(contacts[ic], torques, a);
            sumDP2 += a.sumDP2;
            sumP2 += a.sumP2;
            sumPx += a.sumPx;
            sumPy += a.sumPy;
            sumPz += a.sumPz;
            sumNorm2 += a.sumNorm2;
            maxRel = std::max(maxRel, a.maxRel);
          }
        }
        acc.sumDP2 += sumDP2;
        acc.sumP2 += sumP2;
        acc.sumPx += sumPx;
        acc.sumPy += sumPy;
        acc.sumPz += sumPz;
        acc.sumNorm2 += sumNorm2;
        acc.maxRel = std::max(acc.maxRel, maxRel);
      }
    }

    const vec3r sumP(acc.sumPx, acc.sumPy, acc.sumPz);
    const double meanNorm = norm(sumP) / nc;
    const double stdP = sqrt(std::max(0.0, acc.sumNorm2 / nc - meanNorm * meanNorm));
    switch (criterion) {
      case C1:
        lastCrit = (iter == 0) ? 1.0 : ((meanNorm > 0.0) ? fabs(meanNorm - prevMeanNorm) / meanNorm : 0.0);
        break;
      case C2:
        lastCrit = (iter == 0) ? 1.0 : ((stdP > 0.0) ? fabs(stdP - prevStd) / stdP : 0.0);
        break;
      case C3:
        lastCrit = acc.maxRel;
        break;
      default:
        lastCrit = (acc.sumP2 > 0.0) ? sqrt(acc.sumDP2 / acc.sumP2) : 0.0;
        break;
    }
    prevMeanNorm = meanNorm;
    prevStd = stdP;

    lastNbIter = iter + 1;
    nConverged = (lastCrit < tol) ? nConverged + 1 : 0;
    if (lastNbIter >= iterMin && nConverged >= nIterAfterConv) break;
  }

  // monitoring
  size_t nIter = 0, nCalls = 0;
  lastNbActive = 0;
  for (const Contact& c : contacts) {
    nIter += c.nLocalIter;
    nCalls += c.nLocalCalls;
    if (c.P[0] > 0.0) lastNbActive++;
  }
  lastMeanLocalIter = (nCalls > 0) ? (double)nIter / (double)nCalls : 0.0;
}

/**
 * Local resolution of a contact (forces, or torques), update of the velocities of its bodies, and accumulation
 * of the quantities used by the convergence criteria
 */
void NSCD::solveContact(Contact& c, bool torques, Accumulators& acc) {
  if (torques && c.ndof == 3) return;

  double U[6], P[6];
  localVelocity(c, U);
  for (int a = 0; a < c.ndof; a++) P[a] = c.P[a];
  if (localSolver == 1) {
    if (torques) return;  // the radial solver handles all components at once
    localSolveRadial(c, U, P);
  } else {
    c.nLocalIter += localSolve(c, U, P, torques);
    c.nLocalCalls++;
  }

  double dP[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  for (int a = 0; a < c.ndof; a++) {
    dP[a] = P[a] - c.P[a];
    c.P[a] = P[a];
  }
  applyImpulse(c, dP[0] * c.n + dP[1] * c.t1 + dP[2] * c.t2, dP[3] * c.n + dP[4] * c.t1 + dP[5] * c.t2);

  if (!torques) {
    acc.sumPx += P[0];
    acc.sumPy += P[1];
    acc.sumPz += P[2];
    double n2 = P[0] * P[0] + P[1] * P[1] + P[2] * P[2];
    acc.sumNorm2 += n2;
    if (n2 > 0.0) {
      double nP = sqrt(n2);
      double nPold =
          sqrt((P[0] - dP[0]) * (P[0] - dP[0]) + (P[1] - dP[1]) * (P[1] - dP[1]) + (P[2] - dP[2]) * (P[2] - dP[2]));
      acc.maxRel = std::max(acc.maxRel, fabs(nP - nPold) / nP);
    }
  }

  // quadratic criterion: forces, and torques divided by the reduced radius
  const int a0 = torques ? 3 : 0;
  if (torques && c.R <= 0.0) return;
  const double scale = torques ? 1.0 / (c.R * c.R) : 1.0;
  for (int a = a0; a < a0 + 3; a++) {
    acc.sumDP2 += scale * dP[a] * dP[a];
    acc.sumP2 += scale * P[a] * P[a];
  }
}

/**
 * Store the contact forces in the interactions, and update the kinematics of the bodies
 */
void NSCD::updateBodies() {
  const double dt = Rock->dt;
  const double invDt = 1.0 / dt;
  const size_t nb = Rock->Particles.size();
  const size_t nDriven = Rock->nDriven;

  // The contact forces are added to the resultant forces and moments, which already hold the body forces (see
  // prepareBodies). As with the other integrators, the weight is not included in Particle::force.
  Rock->activeInteractions.clear();
  for (const Contact& c : contacts) {
    Interaction& I = *c.I;
    I.fn = c.P[0] * invDt;
    I.ft = (c.P[1] * c.t1 + c.P[2] * c.t2) * invDt;
    I.mom = (c.ndof == 6) ? (c.P[3] * c.n + c.P[4] * c.t1 + c.P[5] * c.t2) * invDt : vec3r();
    if (I.dn < 0.0 || I.fn > 0.0) Rock->activeInteractions.push_back(c.I);

    vec3r f = I.fn * I.n + I.ft;
    Rock->Particles[c.i].force += f;
    Rock->Particles[c.i].moment += cross(c.ri, f) + I.mom;
    Rock->Particles[c.j].force -= f;
    Rock->Particles[c.j].moment -= cross(c.rj, f) + I.mom;
  }

  // Free bodies
#pragma omp parallel for default(shared)
  for (size_t k = nDriven; k < nb; ++k) {
    Particle& P = Rock->Particles[k];
    P.acc = (v[k] - P.vel) * invDt;
    P.arot = (w[k] - P.vrot) * invDt;
    P.vel = v[k];
    P.vrot = w[k];
    P.pos += dt * P.vel;
    P.Q += ((P.Q.dot(P.vrot)) *= dt);
    P.Q.normalize();
  }

  // Components of the driven bodies that are controlled by a force or a moment
  for (const auto& C : Rock->System.controls) {
    const size_t k = C.i;
    if (k >= nDriven) continue;
    Particle& P = Rock->Particles[k];
    switch (C.type) {
      case _x_For_:
        P.vel.x = v[k].x;
        P.pos.x += dt * P.vel.x;
        break;
      case _y_For_:
        P.vel.y = v[k].y;
        P.pos.y += dt * P.vel.y;
        break;
      case _z_For_:
        P.vel.z = v[k].z;
        P.pos.z += dt * P.vel.z;
        break;
      case _xrot_Mom_:
        P.vrot.x = w[k].x;
        P.Q += ((P.Q.dot(P.vrot.x * vec3r::unit_x())) *= dt);
        P.Q.normalize();
        break;
      case _yrot_Mom_:
        P.vrot.y = w[k].y;
        P.Q += ((P.Q.dot(P.vrot.y * vec3r::unit_y())) *= dt);
        P.Q.normalize();
        break;
      case _zrot_Mom_:
        P.vrot.z = w[k].z;
        P.Q += ((P.Q.dot(P.vrot.z * vec3r::unit_z())) *= dt);
        P.Q.normalize();
        break;
      case _xyzrot_Mom_:
        P.vrot = w[k];
        P.Q += ((P.Q.dot(P.vrot)) *= dt);
        P.Q.normalize();
        break;
      case _xrot_Vel_: P.vrot.x = C.value; break;
      case _yrot_Vel_: P.vrot.y = C.value; break;
      case _zrot_Vel_: P.vrot.z = C.value; break;
      case _xyzrot_Vel_: P.vrot = C.vec_value; break;
      default:
        break;
    }
  }

  // Components controlled by a velocity (positions and orientations are moved with the imposed velocities)
  Rock->velocityControlledDrive();
}
