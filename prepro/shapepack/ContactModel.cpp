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

#include "ContactModel.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>

#include "DeepNeuralNetwork.hpp"

ContactModel::ContactModel(int hiddenNeurons) : nHidden(hiddenNeurons) {}
ContactModel::~ContactModel() {}

std::vector<double> ContactModel::scaled(const ContactSample& s) const {
  std::vector<double> z(ContactSample::NX);
  for (int k = 0; k < ContactSample::NX; k++) z[k] = (s.x[k] - mean[k]) / dev[k];
  return z;
}

// The two outputs (closed, open) go through softmax, so the cost is the cross-entropy and the second output is a
// probability. The weights are updated after each sample
void ContactModel::fit(const std::vector<ContactSample>& samples, unsigned seed) {
  const double n = (double)samples.size();
  mean.fill(0.0);
  dev.fill(0.0);
  for (const ContactSample& s : samples)
    for (int k = 0; k < ContactSample::NX; k++) mean[k] += s.x[k] / n;
  for (const ContactSample& s : samples)
    for (int k = 0; k < ContactSample::NX; k++) dev[k] += pow(s.x[k] - mean[k], 2) / n;
  for (double& d : dev) d = d > 1e-20 ? sqrt(d) : 1.0;

  Neuron::setActivation("tanh", HIDDEN_LAYERS);
  Neuron::setActivation("softmax", OUTPUT_LAYER);
  Neuron::setWeightinitialization(0.6, 0.5);  // in [-0.3, 0.3]
  Neuron::setMomentum(0.5);
  srand(seed);
  std::vector<unsigned> topology = {ContactSample::NX};
  if (nHidden > 0) topology.push_back(nHidden);
  topology.push_back(2);
  net.reset(new DANN(topology));

  std::vector<std::vector<double>> z(samples.size());
  for (size_t i = 0; i < samples.size(); i++) z[i] = scaled(samples[i]);
  const std::vector<double> target[2] = {{1.0, 0.0}, {0.0, 1.0}};
  std::vector<size_t> order(samples.size());
  std::iota(order.begin(), order.end(), 0);
  std::mt19937 engine(seed);
  const int epochs = 20;
  for (int e = 0; e < epochs; e++) {
    Neuron::setLearningRate(0.005 * pow(0.02, (double)e / epochs));
    std::shuffle(order.begin(), order.end(), engine);
    for (size_t i : order) {
      net->feedForward(z[i]);
      net->backProp(target[samples[i].open]);
    }
  }
}

std::vector<double> ContactModel::predict(const std::vector<ContactSample>& samples) const {
  std::vector<double> p(samples.size());
#pragma omp parallel
  {
    DANN copy = *net;  // the outputs are stored in the neurons
    std::vector<double> y;
#pragma omp for schedule(static)
    for (size_t i = 0; i < samples.size(); i++) {
      copy.feedForward(scaled(samples[i]));
      copy.getResults(y);
      p[i] = y[1];
    }
  }
  return p;
}

double rankingQuality(const std::vector<double>& p, const std::vector<ContactSample>& samples) {
  std::vector<size_t> order(p.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a] < p[b]; });
  double rank = 0.0, n = 0.0;
  for (size_t k = 0; k < order.size(); k++)
    if (samples[order[k]].open) {
      rank += (double)(k + 1);
      n++;
    }
  const double m = (double)p.size() - n;
  return n * m > 0.0 ? (rank - 0.5 * n * (n + 1.0)) / (n * m) : 0.5;
}
