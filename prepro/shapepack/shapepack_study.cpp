// Study of what can be reached by shapepack, as a function of what is asked.
//
// Usage: shapepack_study campaign shapes.txt data.txt nbRuns [nbGrains]
//        shapepack_study learn data.txt [network.txt]
//
// 'campaign' makes many small periodic packings with random targets, most of them being too ambitious on purpose.
// 'learn' predicts what is obtained (solid fraction, coordination, anisotropy) from the targets and from a few
// descriptors of the shape. The neural network is compared with simpler models, on data that are not used to fit them:
//   - 5 folds (the shapes are known, the targets are new),
//   - one shape left out (the shape itself is new).

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "DeepNeuralNetwork.hpp"
#include "ShapePacker.hpp"

typedef std::vector<double> Vec;
typedef std::vector<Vec> Table;

static const int NX = 8;  // phi*, z*, a*, k, two aspect ratios, filling of the bounding box, R / Rmax
static const int NY = 3;  // phi, z, a

// ------------------------------------------------------------------------------------------------
//  CAMPAIGN
// ------------------------------------------------------------------------------------------------

static Vec descriptors(const Shape& S) {
  vec3r lo = S.vertex[0], up = S.vertex[0];
  double Rmax = 0.0;
  for (const vec3r& v : S.vertex) {
    Rmax = std::max(Rmax, norm(v) + S.radius);
    for (int d = 0; d < 3; d++) {
      lo[d] = std::min(lo[d], v[d]);
      up[d] = std::max(up[d], v[d]);
    }
  }
  Vec L(3);
  for (int d = 0; d < 3; d++) L[d] = up[d] - lo[d] + 2.0 * S.radius;
  std::sort(L.begin(), L.end());
  return {L[0] / L[2], L[1] / L[2], S.volume / (L[0] * L[1] * L[2]), S.radius / Rmax};
}

static int campaign(const std::string& shapeFile, const std::string& out, int nbRuns, int nbGrains) {
  std::vector<Shape> lib;
  std::ifstream is(shapeFile);
  std::string token;
  while (is >> token) {
    if (token != "<") continue;
    Shape S;
    S.read(is);
    if (S.preCompDone == 'n') {
      std::cerr << "run shapeSurvey on " << shapeFile << " first (shape " << S.name << " is not pre-computed)\n";
      return 1;
    }
    lib.push_back(S);
  }
  if (lib.empty()) {
    std::cerr << "no shape in " << shapeFile << '\n';
    return 1;
  }

  std::vector<std::string> lines(nbRuns);
  int done = 0;
  // Each packing uses a single thread (the parallel regions of ShapePacker are nested, hence inactive)
#pragma omp parallel for schedule(dynamic, 1)
  for (int r = 0; r < nbRuns; r++) {
    std::mt19937_64 eng(1000 + r);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const Shape& S = lib[r % lib.size()];
    ShapePacker P;
    P.target.shapeFile = shapeFile;
    P.target.shapes = {{S.name, 1.0}};
    P.target.nbGrains = nbGrains;
    P.target.solidFraction = 0.1 + 0.55 * u(eng);
    P.target.coordination = 1.0 + 8.0 * u(eng);
    P.target.contactAniso = -1.0 + 3.0 * u(eng);
    P.target.orientAniso = -5.0 + 10.0 * u(eng);
    P.target.rounds = 15;
    P.target.seed = 5000 + r;
    P.target.verbose = false;
    std::ostringstream os;
    try {
      P.init();
      P.run();
      os << S.name << ' ' << P.target.solidFraction << ' ' << P.target.coordination << ' ' << P.target.contactAniso
         << ' ' << P.target.orientAniso;
      for (double d : descriptors(S)) os << ' ' << d;
      os << ' ' << P.report.solidFraction << ' ' << P.report.coordination << ' ' << P.report.contactAniso << ' '
         << P.report.grown << ' ' << P.report.crossings << ' ' << P.report.maxOverlap << ' ' << P.report.time;
    } catch (const std::exception& e) {
      os << "# " << S.name << ' ' << e.what();
    }
    lines[r] = os.str();
#pragma omp critical
    {
      if (++done % 50 == 0) std::cerr << done << "/" << nbRuns << std::endl;
    }
  }
  std::ofstream file(out);
  file << "# shape phi* z* a* k s/l i/l filling R/Rmax | phi z a grown crossings maxOverlap time\n";
  for (const std::string& l : lines) file << l << '\n';
  return 0;
}

// ------------------------------------------------------------------------------------------------
//  MODELS
// ------------------------------------------------------------------------------------------------

struct Scaler {
  Vec m, s;
  void fit(const Table& X, const std::vector<int>& id) {
    const size_t n = X[0].size();
    m.assign(n, 0.0);
    s.assign(n, 0.0);
    for (int i : id)
      for (size_t k = 0; k < n; k++) m[k] += X[i][k] / (double)id.size();
    for (int i : id)
      for (size_t k = 0; k < n; k++) s[k] += pow(X[i][k] - m[k], 2) / (double)id.size();
    for (double& v : s) v = v > 1e-20 ? sqrt(v) : 1.0;
  }
  Vec to(const Vec& x) const {
    Vec y(x.size());
    for (size_t k = 0; k < x.size(); k++) y[k] = (x[k] - m[k]) / s[k];
    return y;
  }
  Vec from(const Vec& y) const {
    Vec x(y.size());
    for (size_t k = 0; k < y.size(); k++) x[k] = y[k] * s[k] + m[k];
    return x;
  }
};

/// Ridge regression on the monomials of degree 1, or 1 and 2
struct Ridge {
  int degree;
  Scaler sx, sy;
  Table W;
  explicit Ridge(int d) : degree(d) {}
  Vec phi(const Vec& x) const {
    Vec z = sx.to(x), f = {1.0};
    f.insert(f.end(), z.begin(), z.end());
    if (degree > 1)
      for (size_t a = 0; a < z.size(); a++)
        for (size_t b = a; b < z.size(); b++) f.push_back(z[a] * z[b]);
    return f;
  }
  void fit(const Table& X, const Table& Y, const std::vector<int>& id) {
    sx.fit(X, id);
    sy.fit(Y, id);
    const size_t n = phi(X[0]).size(), m = Y[0].size();
    Table A(n, Vec(n + m, 0.0));
    for (int i : id) {
      Vec f = phi(X[i]), t = sy.to(Y[i]);
      for (size_t a = 0; a < n; a++) {
        for (size_t b = 0; b < n; b++) A[a][b] += f[a] * f[b];
        for (size_t k = 0; k < m; k++) A[a][n + k] += f[a] * t[k];
      }
    }
    for (size_t a = 1; a < n; a++) A[a][a] += 1.0;
    for (size_t c = 0; c < n; c++) {  // Gauss-Jordan
      size_t p = c;
      for (size_t r = c + 1; r < n; r++)
        if (fabs(A[r][c]) > fabs(A[p][c])) p = r;
      std::swap(A[c], A[p]);
      for (size_t r = 0; r < n; r++) {
        if (r == c) continue;
        double k = A[r][c] / A[c][c];
        for (size_t q = c; q < n + m; q++) A[r][q] -= k * A[c][q];
      }
    }
    W.assign(n, Vec(m));
    for (size_t a = 0; a < n; a++)
      for (size_t k = 0; k < m; k++) W[a][k] = A[a][n + k] / A[a][a];
  }
  Vec predict(const Vec& x) const {
    Vec f = phi(x), y(W[0].size(), 0.0);
    for (size_t a = 0; a < f.size(); a++)
      for (size_t k = 0; k < y.size(); k++) y[k] += f[a] * W[a][k];
    return sy.from(y);
  }
};

/// The network of toofus, two hidden layers of 16 neurons
struct Net {
  Scaler sx, sy;
  DANN net{std::vector<unsigned>{NX, 16, 16, NY}};
  void fit(const Table& X, const Table& Y, std::vector<int> id, unsigned seed) {
    sx.fit(X, id);
    sy.fit(Y, id);
    std::mt19937 eng(seed);
    const int epochs = 600;
    for (int e = 0; e < epochs; e++) {
      Neuron::setLearningRate(0.01 * pow(0.02, (double)e / epochs));
      std::shuffle(id.begin(), id.end(), eng);
      for (int i : id) {
        net.feedForward(sx.to(X[i]));
        net.backProp(sy.to(Y[i]));
      }
    }
  }
  Vec predict(const Vec& x) {
    Vec y;
    net.feedForward(sx.to(x));
    net.getResults(y);
    return sy.from(y);
  }
};

// ------------------------------------------------------------------------------------------------
//  COMPARISON
// ------------------------------------------------------------------------------------------------

static int learn(const std::string& dataFile, const std::string& netFile) {
  Table X, Y;
  std::vector<std::string> name;
  std::ifstream is(dataFile);
  std::string line;
  while (std::getline(is, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream l(line);
    std::string n;
    Vec x(NX), y(NY);
    l >> n;
    for (double& v : x) l >> v;
    for (double& v : y) l >> v;
    if (!l) continue;
    name.push_back(n);
    X.push_back(x);
    Y.push_back(y);
  }
  const int N = (int)X.size();
  if (N < 50) {
    std::cerr << "not enough data in " << dataFile << '\n';
    return 1;
  }
  Neuron::setActivation("tanh", HIDDEN_LAYERS);
  Neuron::setActivation("none", OUTPUT_LAYER);
  Neuron::setWeightinitialization(0.6, 0.5);  // in [-0.3, 0.3]
  Neuron::setMomentum(0.5);
  srand(1);

  std::vector<int> all(N);
  std::iota(all.begin(), all.end(), 0);
  const std::vector<std::string> models = {"as asked", "mean", "linear", "quadratic", "network"};

  auto compare = [&](const std::string& title, const std::vector<int>& fold, int nfold) {
    std::vector<Vec> err(models.size(), Vec(NY, 0.0));
    for (int f = 0; f < nfold; f++) {
      std::vector<int> train, test;
      for (int i = 0; i < N; i++) (fold[i] == f ? test : train).push_back(i);
      Scaler mean;
      mean.fit(Y, train);
      Ridge R1(1), R2(2);
      R1.fit(X, Y, train);
      R2.fit(X, Y, train);
      Net net;
      net.fit(X, Y, train, 7 + f);
      for (int i : test) {
        const Table P = {{X[i][0], X[i][1], X[i][2]}, mean.m, R1.predict(X[i]), R2.predict(X[i]), net.predict(X[i])};
        for (size_t m = 0; m < P.size(); m++)
          for (int k = 0; k < NY; k++) err[m][k] += fabs(P[m][k] - Y[i][k]) / N;
      }
    }
    std::cout << title << " (" << N << " packings), mean absolute error\n";
    printf("  %-10s %8s %8s %8s\n", "model", "phi", "z", "a");
    for (size_t m = 0; m < models.size(); m++)
      printf("  %-10s %8.4f %8.3f %8.3f\n", models[m].c_str(), err[m][0], err[m][1], err[m][2]);
    fflush(stdout);
  };

  std::vector<int> fold(N);
  std::vector<int> order = all;
  std::mt19937 eng(3);
  std::shuffle(order.begin(), order.end(), eng);
  for (int i = 0; i < N; i++) fold[order[i]] = i % 5;
  compare("5 folds", fold, 5);

  std::map<std::string, int> id;
  for (int i = 0; i < N; i++) fold[i] = id.insert({name[i], (int)id.size()}).first->second;
  if (id.size() > 1) compare("one shape left out", fold, (int)id.size());

  if (!netFile.empty()) {
    Net net;
    net.fit(X, Y, all, 1);
    std::ofstream os(netFile);
    net.net.save(os);
    os.precision(17);
    for (const Vec& v : {net.sx.m, net.sx.s, net.sy.m, net.sy.s}) {  // means and deviations of the inputs and outputs
      for (double c : v) os << c << ' ';
      os << '\n';
    }
    os.close();
    std::ifstream back(netFile);
    DANN copy;
    if (!os || !copy.load(back)) {
      std::cerr << "cannot write or read again " << netFile << '\n';
      return 1;
    }
    double diff = 0.0;
    for (int i = 0; i < N; i++) {
      Vec a, b;
      net.net.feedForward(net.sx.to(X[i]));
      net.net.getResults(a);
      copy.feedForward(net.sx.to(X[i]));
      copy.getResults(b);
      for (int k = 0; k < NY; k++) diff = std::max(diff, fabs(a[k] - b[k]));
    }
    std::cout << "network saved in " << netFile << ", largest difference once read again: " << diff << '\n';
  }
  return 0;
}

// ------------------------------------------------------------------------------------------------
//  FROM SMALL TO LARGE PACKINGS (see ContactModel.hpp)
// ------------------------------------------------------------------------------------------------

// The gaps that cannot be closed are learnt on small packings, then foreseen on a large one. One line is written:
// shape phi z, share of these gaps in % (small, large), ranking quality on the large packing of: the gap alone, the
// logistic regression, the network (learnt on 5, then on all the small packings), the network learnt on another
// large packing. Then the loss of quality when the values of one quantity are shuffled (the gap, and the 8 quantities
// of the surroundings)
static int contacts(const std::string& shapeFile, const std::string& shape, double phi, double z, int nbSmall,
                    size_t nSmall, size_t nLarge) {
  auto sample = [&](size_t n, uint64_t seed) {
    ShapePacker P;
    P.target.shapeFile = shapeFile;
    P.target.shapes = {{shape, 1.0}};
    P.target.nbGrains = n;
    P.target.solidFraction = phi;
    P.target.coordination = z;
    P.target.seed = seed;
    P.target.verbose = false;
    P.init();
    return P.sampleContacts();
  };
  auto share = [](const std::vector<ContactSample>& s) {
    double n = 0;
    for (const ContactSample& c : s) n += c.open;
    return 100.0 * n / (double)s.size();
  };
  std::vector<std::vector<ContactSample> > part(nbSmall);
#pragma omp parallel for schedule(dynamic, 1)
  for (int k = 0; k < nbSmall; k++) part[k] = sample(nSmall, 1 + k);
  std::vector<ContactSample> few, all;
  for (int k = 0; k < nbSmall; k++) {
    all.insert(all.end(), part[k].begin(), part[k].end());
    if (k < 5) few.insert(few.end(), part[k].begin(), part[k].end());
  }
  const std::vector<ContactSample> other = sample(nLarge, 10001), large = sample(nLarge, 10002);

  std::vector<double> gap;
  for (const ContactSample& c : large) gap.push_back(c.x[0]);
  auto quality = [&](int hidden, const std::vector<ContactSample>& s) {
    ContactModel M(hidden);
    M.fit(s, 1);
    return rankingQuality(M.predict(large), large);
  };
  printf("%s %g %g  %.3f %.3f  %.3f %.3f %.3f %.3f %.3f ", shape.c_str(), phi, z, share(all), share(large),
         rankingQuality(gap, large), quality(0, all), quality(24, few), quality(24, all), quality(24, other));

  ContactModel M(24);
  M.fit(all, 1);
  const double ref = rankingQuality(M.predict(large), large);
  std::mt19937 eng(1);
  std::vector<size_t> order(large.size());
  std::iota(order.begin(), order.end(), 0);
  for (int q = 0; q < 9; q++) {
    std::shuffle(order.begin(), order.end(), eng);
    std::vector<ContactSample> mixed = large;
    for (size_t k = 0; k < large.size(); k++)
      for (int c = (q ? 2 * q - 1 : 0); c <= 2 * q; c++) mixed[k].x[c] = large[order[k]].x[c];
    printf(" %.3f", ref - rankingQuality(M.predict(mixed), large));
  }
  printf("\n");
  return 0;
}

int main(int argc, char const* argv[]) {
  const std::string cmd = argc > 1 ? argv[1] : "";
  if (cmd == "campaign" && argc >= 5) return campaign(argv[2], argv[3], atoi(argv[4]), argc > 5 ? atoi(argv[5]) : 200);
  if (cmd == "learn" && argc >= 3) return learn(argv[2], argc > 3 ? argv[3] : "");
  if (cmd == "contacts" && argc >= 6)
    return contacts(argv[2], argv[3], atof(argv[4]), atof(argv[5]), 60, 200, argc > 6 ? atoi(argv[6]) : 10000);
  std::cerr << "Usage: shapepack_study campaign shapes.txt data.txt nbRuns [nbGrains]\n"
               "       shapepack_study learn data.txt [network.txt]\n"
               "       shapepack_study contacts shapes.txt shapeName solidFraction coordination [nbGrains]\n";
  return 1;
}
