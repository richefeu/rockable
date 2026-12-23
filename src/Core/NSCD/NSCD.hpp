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

#ifndef NSCD_HPP
#define NSCD_HPP

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "mat9.hpp"
#include "vec3.hpp"

class Rockable;
class Interaction;

/**
 * Non-Smooth Contact Dynamics (Moreau-Jean) for sphero-polyhedra.
 *
 * Conventions are those of Rockable: for an interaction I between bodies i and j,
 * I.n points from j to i, the contact force applied on i is (fn * n + ft), and the contact torque applied on i
 * is I.mom (the opposite force and torque are applied on j).
 * The unknowns of the local problems are the impulses P = R * dt over the time step.
 * Each contact has 3 unknowns (normal and tangential forces), or 6 unknowns when rolling or twisting
 * resistances are used (torques about n, t1 and t2).
 * Body velocities are the end-of-step velocities (implicit scheme, theta = 1),
 * and positions are updated with them.
 */
class NSCD {
 public:
  /// Ways of computing the reduced radius used by rolling and twisting resistances
  enum ReducedRadius { EquivalentSphere = 0, Minkowski = 1, Curvature = 2 };

  /// Convergence criteria of the NLGS iterations (C1, C2, C3 are those of Nezamabadi & Radjai)
  enum Criterion { Quadratic = 0, C1 = 1, C2 = 2, C3 = 3 };

  /// Treatment of the gyroscopic term in the free angular velocities
  enum Gyroscopic { GyroExplicit = 0, GyroMidpoint = 1 };

  /// A contact handled by the solver during a time step.
  /// Local components: 0 = n, 1 = t1, 2 = t2 (forces), 3 = n, 4 = t1, 5 = t2 (torques)
  struct Contact {
    Interaction* I{nullptr};
    size_t i{0}, j{0};
    vec3r n, t1, t2;    // local frame (n from j to i)
    vec3r ri, rj;       // branch vectors from the body centres to the contact point
    int ndof{3};        // 3 (forces only) or 6 (forces and torques)
    double W[6][6];     // Delassus operator expressed in the local frame
    double Utarget[6];  // targeted local relative velocities (Signorini/restitution, sticking)
    double P[6];        // local impulses
    double mu{0.0};     // sliding friction coefficient
    double muRr{0.0};   // rolling friction coefficient times the reduced radius
    double muTr{0.0};   // twisting friction coefficient times the reduced radius
    double R{0.0};      // reduced radius (used to scale the torques in the convergence criterion)
    size_t nLocalIter{0};  // cumulated number of iterations of the local solver during the step (monitoring)
    size_t nLocalCalls{0}; // number of calls of the local solver during the step (monitoring)
  };

  Rockable* Rock{nullptr};

  // Parameters (they can be set in the input file with the keywords NSCD_*)
  double en{0.0};         ///< Normal restitution coefficient (Newton)
  double et{0.0};         ///< Tangential restitution coefficient
  double tol{1e-4};       ///< Convergence tolerance
  int criterion{Quadratic};  ///< Convergence criterion
  size_t nIterAfterConv{1};  ///< Number of consecutive iterations that must satisfy the criterion (N_iac)
  size_t iterMin{10};     ///< Minimum number of Gauss-Seidel iterations
  size_t iterMax{1000};   ///< Maximum number of Gauss-Seidel iterations
  double gapMax{-1.0};    ///< Maximum gap for a contact to be considered (negative means automatic, see gapFactor)
  double gapFactor{3.0};  ///< Automatic gapMax = gapFactor * dt * (bound of the relative velocities), at most dVerlet
  double gapCorrection{0.2};     ///< Fraction beta of the interpenetration removed in one step (0: no correction)
  double gapCorrectionTol{-1.0};  ///< Interpenetration not corrected (negative means |g| dt^2)
  /// Maximum correction velocity (negative means sqrt(2 |g| gapCorrectionTol): the jump after correction is then
  /// smaller than the tolerance). The correction velocity remains after the correction (f_n >= 0 cannot stop it).
  double gapCorrectionVmax{-1.0};
  size_t localIterMax{1};   ///< Maximum number of iterations of the local solver at each visit of a contact
  int ordering{0};        ///< Ordering of the contacts: 0 neighbour list, 1 sorted along the gravity
  double warmStart{1.0};  ///< Factor applied to the previous impulses to initiate the iterations
  size_t logEvery{0};     ///< Convergence data written in NSCD.txt every logEvery steps (0 means never)
  int localSolver{0};     ///< 0: projected block Gauss-Seidel, 1: radial projection of the sticking solution
  int reducedRadius{EquivalentSphere};  ///< Definition of the reduced radius (rolling and twisting)
  /// Parallel NLGS (OpenMP): 0 sequential; 1 colouring of the contacts, each colour being solved in parallel;
  /// 2 domain decomposition (one slab of bodies per thread, then sequential sweep of the interface contacts)
  int parallel{2};
  double torqueCompliance{1e-2};  ///< Relative compliance of the blocked relative rotations (uniqueness of torques)
  int gyroscopic{GyroMidpoint};  ///< Gyroscopic term: explicit, or torque-free rotation with the implicit midpoint rule
  /// If true, the Delassus operators of the first step are written in NSCD_delassus.txt (verification), not saved
  bool dumpDelassus{false};

  // Some data about the last solved step (for monitoring)
  size_t lastNbIter{0};
  double lastCrit{0.0};
  size_t lastNbContacts{0};
  size_t lastNbColors{0};   ///< number of colours (parallel = 1) or of domains (parallel = 2)
  size_t lastNbInterface{0};  ///< number of interface contacts (parallel = 2)
  size_t lastNbActive{0};     ///< number of contacts with a positive normal impulse at the end of the step
  double lastMeanLocalIter{0.0};  ///< mean number of iterations of the local solver per call

  explicit NSCD(Rockable* rockable);

  void checkCompatibility() const;  ///< Checks that the features used by the computation are handled by NSCD
  void step();
  void read(const std::string& keyword, std::istream& is);
  void write(std::ostream& os) const;

 private:
  size_t idMuContact{0};
  size_t idMurContact{0};
  size_t idMutContact{0};
  size_t stepCount{0};
  bool warnedGapCorrection{false};
  bool delassusDumped{false};
  std::ofstream logFile;

  std::vector<Contact> contacts;
  std::vector<vec3r> v;     // velocities (iterated)
  std::vector<vec3r> w;     // angular velocities (iterated)
  std::vector<vec3r> invM;  // inverse masses, component-wise (zero for imposed components)
  std::vector<mat9r> invI;  // inverse inertia in the global frame (zero for imposed components)
  std::vector<char> movable;        // 0 if the motion of the body is fully imposed
  std::vector<size_t> colorStart;   // contacts of colour (or domain) c are in [colorStart[c], colorStart[c + 1]);
                                    // with domains, the last range holds the interface contacts

  struct Accumulators {  // sums used by the convergence criteria
    double sumDP2{0.0}, sumP2{0.0}, sumPx{0.0}, sumPy{0.0}, sumPz{0.0}, sumNorm2{0.0}, maxRel{0.0};
  };

  void prepareBodies();
  void prepareContacts();
  void colorContacts();
  void decomposeDomains();
  void solveContact(Contact& c, bool torques, Accumulators& acc);
  void solve();
  void updateBodies();

  size_t localSolve(const Contact& c, const double U[6], double P[6], bool torques) const;
  void localSolveRadial(const Contact& c, const double U[6], double P[6]) const;
  void localVelocity(const Contact& c, double U[6]) const;
  void response(const Contact& c, const vec3r& p, const vec3r& m, vec3r& dU, vec3r& dOmega) const;
  void applyImpulse(const Contact& c, const vec3r& p, const vec3r& m);
  double reducedRadiusOf(const Interaction& I) const;
  mat9r worldInertia(size_t k) const;
};

#endif /* end of include guard: NSCD_HPP */
