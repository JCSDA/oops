/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_BASE_OBSERVATIONS_H_
#define OOPS_BASE_OBSERVATIONS_H_

#include <cstddef>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "oops/base/Departures.h"
#include "oops/base/ObsErrors.h"
#include "oops/base/ObsSpaces.h"
#include "oops/base/ObsVector.h"
#include "oops/interface/ObsDataVector.h"
#include "oops/util/Logger.h"
#include "oops/util/Printable.h"

namespace oops {

/// Observations Class.
/*!
 *  Contains observed values or their model equivalents
 */

// -----------------------------------------------------------------------------
template <typename OBS> class Observations : public util::Printable {
  typedef Departures<OBS>          Departures_;
  typedef ObsErrors<OBS>           ObsErrors_;
  typedef ObsSpace<OBS>            ObsSpace_;
  typedef ObsSpaces<OBS>           ObsSpaces_;
  typedef ObsVector<OBS>           ObsVector_;
  template <typename DATA> using ObsDataVec_ = std::vector<ObsDataVector<OBS, DATA>>;

 public:
/// \brief create Observations for all obs (read from ObsSpace if name is specified)
  explicit Observations(const ObsSpaces_ &, const std::string & name = "");

/// destructor and copy/move constructor/assignments
  ~Observations() = default;
  Observations(const Observations &);
  Observations(Observations &&);
  Observations & operator=(const Observations &);
  Observations & operator=(Observations &&);

/// Access
  std::size_t size() const {return obs_.size();}
  ObsVector_ & operator[](const std::size_t ii) {return obs_.at(ii);}
  const ObsVector_ & operator[](const std::size_t ii) const {return obs_.at(ii);}

/// Interactions with Departures
  Departures_ operator-(const Observations & other) const;
  Observations & operator+=(const Departures_ &);

/// Save/read observations values
  void save(const std::string &) const;
  void read(const std::string &);
  void readAppended(const std::string &);

/// Accumulator
  void zero();
  void accumul(const Observations &);
  Observations & operator*=(const double);

/// Perturbations
  void perturb(const ObsErrors_ &);

/// Mask out (set missing) observations for which \p qcflags is nonzero
  void mask(const ObsDataVec_<int> & qcflags);

  std::string info(const std::string & grep = "") const;
  std::string info(const ObsDataVec_<int> &, const std::string & grep = "") const;

 private:
  void print(std::ostream &) const;
  size_t nobs() const;

/// Data
  const ObsSpaces_ &      obsdb_;
  std::vector<ObsVector_> obs_;
};

// =============================================================================

template <typename OBS>
Observations<OBS>::Observations(const ObsSpaces_ & obsdb, const std::string & name)
  : obsdb_(obsdb), obs_()
{
  obs_.reserve(obsdb.size());
  for (const std::shared_ptr<ObsSpace_> & obspace : obsdb) {
    obs_.emplace_back(*obspace, name);
  }
  Log::trace() << "Observations created" << std::endl;
}
// -----------------------------------------------------------------------------
template <typename OBS>
Observations<OBS>::Observations(const Observations & other)
: obsdb_(other.obsdb_), obs_(other.obs_) {
}
// -----------------------------------------------------------------------------

template <typename OBS>
Observations<OBS>::Observations(Observations && other)
: obsdb_(other.obsdb_), obs_(std::move(other.obs_)) {
}
// -----------------------------------------------------------------------------
template <typename OBS>
Observations<OBS> & Observations<OBS>::operator=(const Observations & other) {
// only allow assignment for Observations created from the same ObsSpaces
  ASSERT(&obsdb_ == &other.obsdb_);
  obs_ = other.obs_;
  return *this;
}
// -----------------------------------------------------------------------------
template <typename OBS>
Observations<OBS> & Observations<OBS>::operator=(Observations && other) {
// only allow assignment for Observations created from the same ObsSpaces
  ASSERT(&obsdb_ == &other.obsdb_);
  obs_ = std::move(other.obs_);
  return *this;
}
// -----------------------------------------------------------------------------
template <typename OBS>
Departures<OBS> Observations<OBS>::operator-(const Observations & other) const {
  Departures_ diff(obsdb_);
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    diff[jj]  = obs_[jj];
    diff[jj] -= other[jj];
  }
  return diff;
}
// -----------------------------------------------------------------------------
template <typename OBS>
Observations<OBS> & Observations<OBS>::operator+=(const Departures_ & dy) {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj] += dy[jj];
  }
  return *this;
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::save(const std::string & name) const {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj].save(name);
  }
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::read(const std::string & name) {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj].read(name);
  }
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::zero() {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj].zero();
  }
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::accumul(const Observations & y) {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj] += y[jj];
  }
}
// -----------------------------------------------------------------------------
template <typename OBS>
Observations<OBS> & Observations<OBS>::operator *=(const double factor) {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj] *= factor;
  }
  return *this;
}
// -----------------------------------------------------------------------------
template<typename OBS>
size_t Observations<OBS>::nobs() const {
  size_t nobs = 0;
  for (size_t jj = 0; jj < obs_.size(); ++jj) {
    nobs += obs_[jj].nobs();
  }
  return nobs;
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::perturb(const ObsErrors_ & Rmat) {
  Departures_ ypert(obsdb_);
  Rmat.randomize(ypert);
  *this += ypert;
  Log::trace() << "Observations perturbed" << std::endl;
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::mask(const ObsDataVec_<int> & qcflags) {
  ASSERT(obs_.size() == qcflags.size());
  for (size_t ii = 0; ii < obs_.size(); ++ii) {
    obs_[ii].mask(qcflags[ii]);
  }
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::print(std::ostream & os) const {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) os << std::endl << obs_[jj];
}
// -----------------------------------------------------------------------------
template <typename OBS>
std::string Observations<OBS>::info(const std::string & grep) const {
  std::stringstream ss;
  for (size_t jj = 0; jj < obs_.size(); ++jj) {
    ss << obs_[jj].info(grep);
  }
  return ss.str();
}
// -----------------------------------------------------------------------------
template <typename OBS>
std::string Observations<OBS>::info(const ObsDataVec_<int> & qcflags,
                                    const std::string & grep) const {
  std::stringstream ss;
  for (size_t jj = 0; jj < obs_.size(); ++jj) {
    ss << obs_[jj].info(grep, qcflags[jj]);
  }
  return ss.str();
}
// -----------------------------------------------------------------------------
template <typename OBS>
void Observations<OBS>::readAppended(const std::string & name) {
  for (std::size_t jj = 0; jj < obs_.size(); ++jj) {
    obs_[jj].readAppended(name);
  }
  Log::trace() << "Observations::applyContDaUpdate, Observations appended" << std::endl;
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_OBSERVATIONS_H_
