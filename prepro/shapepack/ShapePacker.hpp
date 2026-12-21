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

#ifndef SHAPEPACKER_HPP
#define SHAPEPACKER_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "ContactModel.hpp"
#include "Core/Shape.hpp"
#include "mat9.hpp"
#include "quat.hpp"
#include "vec3.hpp"

/// What is asked to the packer (see README.md for the meaning of the keywords)
struct PackTargets {
  std::string shapeFile;
  std::vector<std::pair<std::string, double> > shapes;  ///< name, proportion in number (empty = all the shapes)
  double hmin{1.0}, hmax{1.0};                          ///< range of homothety (uniform distribution)

  bool periodic{true};
  size_t nbGrains{0};         ///< 0 = deduced from the cell and the solid fraction
  double solidFraction{0.4};  ///< ignored when both the cell and the number of grains are given
  bool cellGiven{false};
  mat9r h;                        ///< the cell; each column is a side (diagonal for a box)
  vec3r boxRatio{1.0, 1.0, 1.0};  ///< proportions of the cell when its size is deduced

  double coordination{4.0};  ///< mean number of touching neighbours (0 = no contact is imposed)
  double contactAniso{0.0};  ///< a in E(n) = (1 + a P2(n.d)) / 4pi, in [-1, 2]
  bool contactAnisoFree{false};  ///< no quota on the normals: a is measured, not imposed
  vec3r axis{0.0, 0.0, 1.0};  ///< the direction d

  /// orientation of the grains: a principal axis u of each shape (long, middle or short) is drawn around a direction
  double orientAniso{0.0};        ///< concentration k of p(u) ~ exp(k (u.e)^2)
  double orientSpread{-1.0};      ///< or the spread sigma, in degrees (< 0: not given), see README.md
  std::string shapeAxis{"long"};  ///< long, middle or short: the axis of smallest, middle or largest I/m
  vec3r orientAxis;               ///< the direction e (default: d)
  bool orientLock{true};          ///< the grains only turn around their principal axis, so the orientations are kept
  bool orientAxisGiven{false};
  bool connected{true};       ///< a single cluster is sought (needs coordination >= 2)

  double tol{1.0e-5};      ///< tolerance on the distances, relative to the mean Rmax
  double margin{1.0e-3};   ///< gap kept between the pairs that must not touch, relative to the mean Rmax
  double reach{0.6};       ///< largest gap that can be closed, relative to the mean Rmax (increased if needed)
  int rounds{60};          ///< maximum number of selection/closure rounds
  uint64_t seed{12345};

  std::string learning{"none"};  ///< none, logistic or network: foresees the gaps that cannot be closed
  size_t learnGrains{200};       ///< number of grains of the small packings used to learn
  int learnPackings{60};         ///< number of these packings
  bool verbose{true};

  bool set(const std::string& key, std::istream& is);  ///< returns false if the keyword is unknown
  void read(std::istream& is);
};

/// What has been obtained
struct PackReport {
  bool grown{false};          ///< the grains have reached their size, so the solid fraction is exact
  bool admissible{false};     ///< no overlap larger than the tolerance
  double solidFraction{0.0};
  double coordination{0.0};   ///< mean number of touching neighbours
  size_t nbPairs{0};          ///< number of touching pairs
  size_t nbContacts{0};       ///< number of contacts (a pair may have several ones)
  size_t nbWallContacts{0};
  double contactAniso{0.0};
  double contactAnisoInit{0.0};
  double nematic{0.0};        ///< <P2(u.e)> of the principal axes u
  double nematicInit{0.0};
  double orientSpread{0.0};   ///< sqrt(<theta^2> / 2), in degrees, with theta = acos|u.e|
  double orientSpreadInit{0.0};
  mat9r fabric;
  double maxOverlap{0.0};     ///< largest overlap (length)
  double maxGap{0.0};         ///< largest |dn| among the touching pairs
  size_t isolated{0};         ///< number of grains without contact
  size_t clusters{0};         ///< number of clusters
  size_t crossings{0};        ///< vertices found inside another solid (must be 0)
  double time{0.0};
  double timeGrowth{0.0};
  double timeLearning{0.0};
  double learnOpen{0.0};       ///< share of the gaps that cannot be closed, in the small packings
  double learnThreshold{0.0};  ///< a pair is replaced beyond this probability (0 = the model is not used)
  void write(std::ostream& os) const;
};

class ShapePacker {
 public:
  PackTargets target;
  PackReport report;

  /// Loads the shapes and sets the grains and the cell. Throws std::runtime_error when it is not possible
  void init();
  void run();

  /// Grows the grains, selects the pairs once and tries to close their gaps. For the learning
  std::vector<ContactSample> sampleContacts();

  void saveConf(const std::string& confName, const std::string& shapeName) const;
  void saveContacts(const std::string& name) const;

  size_t size() const { return grains.size(); }

  // ------------------------------------------------------------------------------------------------
  struct FaceData {
    vec3r p0, n, v1, v2;
    std::vector<double> a, b;  ///< in-plane coordinates of the vertices
  };

  /// The skeleton of a Shape, with what is needed to cull its elements (body frame)
  struct Body {
    Shape shape;
    std::vector<FaceData> faces;
    std::vector<vec3r> ec, fc;   ///< centres of the spheres bounding the edges and the faces
    std::vector<double> er, fr;  ///< their radii (Minkowski radius excluded)
    vec3r bmin, bmax;            ///< AABB, in the body frame, of the skeleton
    double Rmax{0.0};
    vec3r longAxis;       ///< longest side of the AABB (only used to draw isotropic orientations)
    vec3r mainAxis;       ///< the principal axis chosen with shapeAxis
    bool oriented{false};  ///< mainAxis is unique, so the orientation of this shape is controlled
    bool axisymmetric{false};
  };

  struct Grain {
    int body{0};
    double h0{1.0};  ///< homothety at the end of the growth
    vec3r x;
    quat Q;
  };

 private:
  /// types of sub-contacts; the last two are ve and vf with i and j swapped
  enum SubType : uint32_t { VV = 0, VE, VF, EE, EV, FV };
  struct Sub {
    uint32_t type, isub, jsub;
  };
  struct Pair {
    uint32_t i, j;
    vec3r shift;    ///< to be added to the position of j (image); constant between two updates of the list
    size_t first;   ///< sub-contacts [first, first + count)
    uint32_t count;
    bool selected;
    double gap{1e300};  ///< only set by buildList(skin, false)
    vec3r n;
  };
  struct Hit {
    double dn;
    vec3r n;  ///< from j to i
    vec3r a;  ///< contact position relative to the centre of i
  };
  /// A linearised distance: dn = r + n.(dxi - dxj) + gi.(li dthi) - gj.(lj dthj)
  struct Row {
    int i, j;  ///< j = -1 for a wall
    vec3r n, gi, gj;
    double r;
    double w;  ///< square root of the weight (less than 1 for the pairs that are far from being closed)
  };

  std::vector<Body> bodies;
  std::vector<Grain> grains;
  mat9r h, hinv;
  double cellVolume{0.0};
  double scale{1.0};     ///< current size of the grains / final size
  double meanRmax{0.0};  ///< at the final size
  double biggest{0.0};
  double smallestMinkowski{0.0};

  // per-grain data updated by updateFrames()
  std::vector<size_t> voff;
  std::vector<vec3r> wv;                    ///< vertices, rotated and scaled, relative to the centre
  std::vector<std::array<vec3r, 3> > axes;  ///< body axes in the global frame

  std::vector<Pair> pairs;
  std::vector<Sub> subs;
  std::vector<size_t> incStart;    ///< incidences grain -> pairs
  std::vector<uint32_t> incPair;   ///< 2 * pair + (grain is j)
  double skin{0.0}, moved{0.0};
  int age{0};           ///< number of evaluations since the list has been built
  double reach{0.0};    ///< current value of target.reach
  double pull{0.0};     ///< largest force that closes a gap (Huber penalty)
  std::shared_ptr<ContactModel> model;  ///< foresees the gaps that cannot be closed (may be null)
  double threshold{1.0};
  double score{0.0};  ///< quality of the best state found by closeGaps()
  size_t work{0};     ///< number of evaluations of the distances, or of products with their gradient
  size_t maxWork{SIZE_MAX};  ///< closeGaps() gives up beyond this value of work
  bool lockAxis{false};      ///< see lockRotation()
  std::map<std::pair<uint32_t, uint32_t>, double> selected;  ///< pairs that have to touch, and their gaps

  // forces
  std::vector<vec3r> F, T;
  std::vector<vec3r> pF, pTi, pTj;

  double H(size_t i) const { return scale * grains[i].h0; }
  double R(size_t i) const { return H(i) * bodies[grains[i].body].shape.radius; }
  double Rm(size_t i) const { return H(i) * bodies[grains[i].body].Rmax; }

  void log(const std::string& msg) const;
  void loadBodies();
  void placeDilute();
  vec3r randomDirectionWatson(double k, const vec3r& d, const std::function<double()>& u01) const;
  static double watsonFromSpread(double sigma);
  vec3r lockRotation(size_t i, const vec3r& w) const;

  void updateFrames();
  /// The skin of a selected pair is increased by its gap, so that its closest elements are always in the list
  /// Without the sub-contacts, the list only gives the gaps and the normals (much less memory for a large skin)
  void buildList(double newSkin, bool keepSubs = true);
  void buildListIfNeeded(double margin);
  double adaptedSkin(double smallest) const;
  bool hit(const Pair& p, const Sub& s, double cut, Hit& out) const;
  double pairGap(const Pair& p, Hit* best = nullptr) const;

  /// Forces of the penalty energy. Returns the energy
  double forces(double margin, double touch, double& maxOverlap);
  /// Moves the grains; u holds the translations and w the rotation vectors
  void displace(const std::vector<vec3r>& u, const std::vector<vec3r>& w, double cap);

  bool grow();
  double fire(int nmax, double margin, double touch, double stopOverlap);
  int newton(int nmax, double margin, double touch, double tolSel);
  void rowsOf(double margin, double touch, std::vector<Row>& rows, double& energy, double& maxOverlap) const;

  size_t addPairs(size_t goal, const std::set<std::pair<uint32_t, uint32_t> >& banned);
  std::vector<ContactSample> describe(std::vector<std::pair<uint32_t, uint32_t> >& keys) const;
  size_t replaceDoubtful(size_t goal, std::set<std::pair<uint32_t, uint32_t> >& banned,
                         const std::map<std::pair<uint32_t, uint32_t>, double>& kept);
  void learn();
  void closeGaps();
  void relax(double margin, double touch, double tolSel);
  size_t evict(size_t wanted);
  size_t select(size_t wanted, const std::set<std::pair<uint32_t, uint32_t> >& banned);
  double nematicOrder() const;
  double orientationSpread() const;
  void measure();
  size_t countCrossings() const;
};

#endif /* end of include guard: SHAPEPACKER_HPP */
