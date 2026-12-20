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

#ifndef CONTACTMODEL_HPP
#define CONTACTMODEL_HPP

#include <array>
#include <memory>
#include <vector>

class DANN;

/// What is known about a pair of grains before its gap is closed. The quantities are local: the pair itself, then the
/// surroundings of its two grains, each given by its smallest and its largest value over the two grains. Nothing
/// depends on the number of grains, so what is learnt on small packings can be used on large ones
struct ContactSample {
  static const int NX = 17;
  std::array<double, NX> x;
  bool open{false};  ///< the gap could not be closed
};

/// Probability that a gap cannot be closed. It is a neural network (toofus) with one hidden layer, or a logistic
/// regression, which is the same network without hidden layer
class ContactModel {
 public:
  explicit ContactModel(int hiddenNeurons);
  ~ContactModel();

  void fit(const std::vector<ContactSample>& samples, unsigned seed);
  std::vector<double> predict(const std::vector<ContactSample>& samples) const;

 private:
  int nHidden;
  std::array<double, ContactSample::NX> mean, dev;
  std::unique_ptr<DANN> net;
  std::vector<double> scaled(const ContactSample& s) const;
};

/// Probability that an open pair is ranked before a closed one (0.5 = chance, 1 = perfect)
double rankingQuality(const std::vector<double>& p, const std::vector<ContactSample>& samples);

#endif /* end of include guard: CONTACTMODEL_HPP */
