/*
 * (C) Copyright 2023- UCAR
 * (C) Crown Copyright 2025 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "oops/base/FieldSet3D.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>
#include <unordered_map>

#include "atlas/array.h"

#include "eckit/exception/Exceptions.h"

#include "oops/base/Variable.h"
#include "oops/util/FieldSetHelpers.h"
#include "oops/util/FieldSetOperations.h"
#include "oops/util/for_each.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"
#include "oops/util/ParallelFieldSetIO.h"

namespace oops {

// -----------------------------------------------------------------------------

FieldSet3D initFieldSet3D(const FieldSet3D & other) {
  FieldSet3D copy(other.validTime(), other.commGeom());
  copy.allocateOnly(other.fieldSet());
  return copy;
}

// -----------------------------------------------------------------------------

FieldSet3D initFieldSet3D(const util::DateTime & validTime,
                          const eckit::mpi::Comm & comm,
                          const atlas::FieldSet & other) {
  FieldSet3D copy(validTime, comm);
  copy.allocateOnly(other);
  return copy;
}

// -----------------------------------------------------------------------------

FieldSet3D copyFieldSet3D(const FieldSet3D & other,
                          const bool & shallow) {
  FieldSet3D copy(other.validTime(), other.commGeom());
  if (shallow) {
    copy.shallowCopy(other.fieldSet());
  } else {
    copy.deepCopy(other.fieldSet());
  }
  return copy;
}


// -----------------------------------------------------------------------------

FieldSet3D copyFieldSet3D(const util::DateTime & validTime,
                          const eckit::mpi::Comm & comm,
                          const atlas::FieldSet & other,
                          const bool & shallow) {
  FieldSet3D copy(validTime, comm);
  if (shallow) {
    copy.shallowCopy(other);
  } else {
    copy.deepCopy(other);
  }
  return copy;
}

// -----------------------------------------------------------------------------

FieldSet3D randomFieldSet3D(const util::DateTime & validTime,
                            const eckit::mpi::Comm & comm,
                            const atlas::FunctionSpace & fspace,
                            const Variables & vars) {
  FieldSet3D random(validTime, comm);
  random.randomInit(fspace, vars);
  return random;
}

// -----------------------------------------------------------------------------

FieldSet3D::FieldSet3D(const util::DateTime & validTime,
                       const eckit::mpi::Comm & comm):
  fset_(), validTime_(validTime), comm_(comm), name_()
{}

// -----------------------------------------------------------------------------

FieldSet3D::FieldSet3D(const FieldSet3D & other):
  fset_(), validTime_(other.validTime_), comm_(other.comm_), name_(other.name_) {
  fset_ = other.fset_.clone();
}

// -----------------------------------------------------------------------------

void FieldSet3D::allocateOnly(const atlas::FieldSet & otherFset) {
  fset_.clear();
  for (const auto & otherField : otherFset) {
    // Create field
    atlas::Field field = otherField.functionspace().createField<double>(
      atlas::option::name(otherField.name()) | atlas::option::levels(otherField.shape(1)));

    // Copy metadata
    field.metadata() = otherField.metadata();

    // Add field
    fset_.add(field);
  }
}

// -----------------------------------------------------------------------------

void FieldSet3D::allocateOnly(const FieldSet3D & otherFset) {
  ASSERT(validTime_ == otherFset.validTime_);
  this->allocateOnly(otherFset.fset_);
}

// -----------------------------------------------------------------------------

namespace {

// True if fset holds the same fields as otherFset (names, order, data types, shapes and
// function spaces) and no other atlas handle refers to fset or its fields, so that copying the
// data and metadata into fset's fields is equivalent to replacing fset by a clone of otherFset.
bool canCopyInPlace(const atlas::FieldSet & fset, const atlas::FieldSet & otherFset) {
  if (fset.size() != otherFset.size() || fset.owners() != 1) {
    return false;
  }
  for (atlas::idx_t jj = 0; jj < fset.size(); ++jj) {
    const atlas::Field & field = fset[jj];
    const atlas::Field & otherField = otherFset[jj];
    if (field.owners() != 1 || field.name() != otherField.name()
        || field.datatype() != otherField.datatype() || field.shape() != otherField.shape()
        || field.functionspace().get() != otherField.functionspace().get()) {
      return false;
    }
  }
  return true;
}

}  // namespace

// -----------------------------------------------------------------------------

void FieldSet3D::deepCopy(const atlas::FieldSet & otherFset) {
  if (fset_.get() == otherFset.get()) {
    return;
  }
  // Copying into the existing arrays avoids freeing and reallocating every array
  if (canCopyInPlace(fset_, otherFset)) {
    for (atlas::idx_t jj = 0; jj < fset_.size(); ++jj) {
      atlas::Field & field = fset_[jj];
      const atlas::Field & otherField = otherFset[jj];
      field.array().copy(otherField.array());
      field.metadata() = otherField.metadata();
    }
    fset_.metadata() = otherFset.metadata();
  } else {
    fset_ = otherFset.clone();
  }
}

// -----------------------------------------------------------------------------

void FieldSet3D::deepCopy(const FieldSet3D & otherFset) {
  ASSERT(validTime_ == otherFset.validTime_);
  this->deepCopy(otherFset.fset_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::shallowCopy(const atlas::FieldSet & otherFset) {
  fset_.clear();
  for (const auto & otherField : otherFset) {
    fset_.add(otherField);
  }
}

// -----------------------------------------------------------------------------

void FieldSet3D::shallowCopy(const FieldSet3D & otherFset) {
  ASSERT(validTime_ == otherFset.validTime_);
  this->shallowCopy(otherFset.fset_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::init(const atlas::FunctionSpace & fspace,
                      const Variables & vars) {
  fset_ = util::createFieldSet(fspace, vars);
}

// -----------------------------------------------------------------------------

void FieldSet3D::init(const atlas::FunctionSpace & fspace,
                      const Variables & vars,
                      const double & value) {
  fset_ = util::createFieldSet(fspace, vars, value);
}

// -----------------------------------------------------------------------------

void FieldSet3D::randomInit(const atlas::FunctionSpace & fspace,
                            const Variables & vars) {
  fset_ = util::createRandomFieldSet(comm_, fspace, vars);
}

// -----------------------------------------------------------------------------

Variables FieldSet3D::currentVariables() const {
  Variables vars;
  for (const auto & field : fset_) {
    eckit::LocalConfiguration conf;
    conf.set("levels", field.shape(1));
    vars.push_back(Variable(field.name(), conf));
  }
  return vars;
}

// -----------------------------------------------------------------------------

const oops::Variables & FieldSet3D::variables() const {
  vars_ = currentVariables();
  return vars_;
}

// -----------------------------------------------------------------------------

void FieldSet3D::zero() {
  util::zeroFieldSet(fset_);
}

// -----------------------------------------------------------------------------

FieldSet3D & FieldSet3D::operator+=(const FieldSet3D & other) {
  util::addFieldSets(fset_, other.fset_);
  return *this;
}

// -----------------------------------------------------------------------------

FieldSet3D & FieldSet3D::operator-=(const FieldSet3D & other) {
  util::subtractFieldSets(fset_, other.fset_);
  return *this;
}

// -----------------------------------------------------------------------------

FieldSet3D & FieldSet3D::operator*=(const FieldSet3D & other) {
  util::multiplyFieldSets(fset_, other.fset_);
  return *this;
}

// -----------------------------------------------------------------------------

FieldSet3D & FieldSet3D::operator*=(const double & zz) {
  util::multiplyFieldSet(fset_, zz);
  return *this;
}

// -----------------------------------------------------------------------------

FieldSet3D & FieldSet3D::operator/=(const FieldSet3D & other) {
  util::divideFieldSets(fset_, other.fset_);
  return *this;
}

// -----------------------------------------------------------------------------

double FieldSet3D::dot_product_with(const FieldSet3D & other, const Variables & vars) const {
  return util::dotProductFieldSets(fset_, other.fieldSet(), vars.variables(), comm_);
}

// -----------------------------------------------------------------------------

double FieldSet3D::norm(const Variables & vars) const {
  return util::normFieldSet(fset_, vars.variables(), comm_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::sqrt() {
  util::sqrtFieldSet(fset_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::axpy(const double & a,
                      const FieldSet3D & fsetx) {
  util::axpyFieldSet(fset_, a, fsetx.fset_);
}


// -----------------------------------------------------------------------------

void FieldSet3D::read(const atlas::FunctionSpace & fspace,
                      const Variables & vars,
                      const eckit::LocalConfiguration & conf) {
  util::readFieldSet(comm_, fspace, vars, conf, fset_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::read(const atlas::FunctionSpace & fspace,
                      const Variables & vars,
                      const util::ParallelFieldSetIO & io,
                      const eckit::LocalConfiguration & conf) {
  FieldSet3D::init(fspace, vars);
  io.read(fset_, conf);
}

// -----------------------------------------------------------------------------

void FieldSet3D::write(const eckit::LocalConfiguration & conf) const {
  util::writeFieldSet(comm_, conf, fset_);
}

// -----------------------------------------------------------------------------

void FieldSet3D::write(const eckit::LocalConfiguration & conf,
                       const util::ParallelFieldSetIO & io) const {
  io.write(fset_, conf);
}

// -----------------------------------------------------------------------------

void FieldSet3D::print(std::ostream & os) const {
  os << std::endl << "Valid time: " << validTime();
  const size_t nflds = fset_.size();
  const size_t ntasks = comm_.size();
  std::vector<double> stats(4 * nflds);
  std::streamsize ss = os.precision();
  os << std::scientific << std::setprecision(6);
  const double missing = util::missingValue<double>();

// Local stats
  size_t jj = 0;
  for (const auto & field : fset_) {
    size_t npts = 0;
    double zrms = 0.0;
    double zmin = std::numeric_limits<double>::max();
    double zmax = std::numeric_limits<double>::lowest();
    const auto view = atlas::array::make_view<double, 2>(field);
    const auto ghostView = atlas::array::make_view<int, 1>(field.functionspace().ghost());
    for (int jnode = 0; jnode < field.shape(0); ++jnode) {
      for (int jlevel = 0; jlevel < field.shape(1); ++jlevel) {
        if (ghostView(jnode) == 0 && view(jnode, jlevel) != missing) {
          ++npts;
          zrms += view(jnode, jlevel) * view(jnode, jlevel);
          zmin = std::min(view(jnode, jlevel), zmin);
          zmax = std::max(view(jnode, jlevel), zmax);
        }
      }
    }
    stats[jj] = static_cast<double>(npts);
    stats[jj+1] = zrms;
    stats[jj+2] = zmin;
    stats[jj+3] = zmax;
    jj += 4;
  }

// Gather info
  std::vector<double> allstats(4 * nflds * ntasks);
  comm_.gather(stats, allstats, 0);

// Global stats
  jj = 0;
  for (const auto & field : fset_) {
    double zpts = 0.0;
    double zrms = 0.0;
    double zmin = std::numeric_limits<double>::max();
    double zmax = std::numeric_limits<double>::lowest();
    size_t joff = jj;
    for (size_t jp = 0; jp < comm_.size(); ++jp) {
      zpts += allstats[joff];
      zrms += allstats[joff + 1];
      zmin = std::min(allstats[joff + 2], zmin);
      zmax = std::max(allstats[joff + 3], zmax);
      joff += 4 * nflds;
    }
    jj += 4;
    if (zpts > 0.0) zrms /= zpts;

    if (zpts == 0.0) {
      os << std::endl << std::left << std::setw(42) << field.name() << std::right
         << ": No valid points.";
    } else {
      os << std::endl << std::left << std::setw(42) << field.name() << std::right
         << std::setw(0) << ": Min=" << std::setw(13) << zmin
         << std::setw(0) << ", Max=" << std::setw(13) << zmax
         << std::setw(0) << ", RMS=" << std::setw(13) << std::sqrt(zrms);
    }
  }
  os << std::setprecision(ss) << std::setw(0) << std::defaultfloat;
}

// -----------------------------------------------------------------------------

namespace {

// Returns true when every horizontal index of field is an owned point. Fields without a function
// space and spectral fields have no halo, and their function spaces provide no ghost field.
bool allPointsOwned(const atlas::Field & field) {
  return !field.functionspace() || field.functionspace().type() == "Spectral";
}

// Calls f(jnode) for each owned point of field, i.e. each horizontal index whose ghost flag is 0.
// As in util::for_each_value, a field whose halo all comes after its owned points (as recent
// Atlas versions report through Field::halo()) is walked as one range, without the ghost field.
template <typename Functor>
void forEachOwnedPoint(const atlas::Field & field, Functor && f) {
  if (allPointsOwned(field)) {
    for (atlas::idx_t jnode = 0; jnode < field.shape(0); ++jnode) {
      f(jnode);
    }
  } else if (util::details::hasContiguousOwnedPoints(field)) {
    const auto[iStart, iEnd] = util::details::getContiguousHorizontalIndexSpace(field, false);
    for (atlas::idx_t jnode = iStart; jnode < iEnd; ++jnode) {
      f(jnode);
    }
  } else {
    const auto ghost = atlas::array::make_view<int, 1>(field.functionspace().ghost());
    for (atlas::idx_t jnode = 0; jnode < field.shape(0); ++jnode) {
      if (ghost(jnode) == 0) {
        f(jnode);
      }
    }
  }
}

size_t countOwnedPoints(const atlas::Field & field) {
  if (allPointsOwned(field)) {
    return field.shape(0);
  }
  if (util::details::hasContiguousOwnedPoints(field)) {
    const auto[iStart, iEnd] = util::details::getContiguousHorizontalIndexSpace(field, false);
    return iEnd - iStart;
  }
  size_t nOwned = 0;
  forEachOwnedPoint(field, [&](const atlas::idx_t) { ++nOwned; });
  return nOwned;
}

}  // namespace

// -----------------------------------------------------------------------------

size_t FieldSet3D::serialSize() const {
  // size of valid time + number of variables
  size_t fset_size = validTime_.serialSize() + 1;
  for (const auto & field : fset_) {
    assert(field.rank() == 2);
    // size of field on owned points + dimension sizes (2) + variable name hash (1)
    fset_size += countOwnedPoints(field) * field.shape(1) + 3;
  }
  return fset_size;
}

// -----------------------------------------------------------------------------

void FieldSet3D::serialize(std::vector<double> & vect)  const {
  // Count the owned points of each field once, then allocate space
  std::vector<size_t> nOwned;
  nOwned.reserve(fset_.size());
  size_t fset_size = validTime_.serialSize() + 1;
  for (const auto & field : fset_) {
    assert(field.rank() == 2);
    nOwned.push_back(countOwnedPoints(field));
    fset_size += nOwned.back() * field.shape(1) + 3;
  }
  vect.reserve(vect.size() + fset_size);

  // serialize valid time and number of variables
  validTime_.serialize(vect);
  vect.push_back(fset_.size());

  static_assert(sizeof(double) == sizeof(size_t));
  // Serialize the fields on their owned points, including variable name hashes and sizes
  for (size_t jfield = 0; jfield < fset_.size(); ++jfield) {
    const atlas::Field & field = fset_[jfield];
    const size_t varname_hash = std::hash<std::string>{}(field.name());
    const double* varname_hash_asdouble = reinterpret_cast<const double*>(&varname_hash);
    vect.push_back(*varname_hash_asdouble);
    vect.push_back(nOwned[jfield]);
    vect.push_back(field.shape(1));
    size_t index = vect.size();
    vect.resize(vect.size() + nOwned[jfield] * field.shape(1));
    const auto view = atlas::array::make_view<double, 2>(field);
    forEachOwnedPoint(field, [&](const atlas::idx_t jnode) {
      for (atlas::idx_t jlevel = 0; jlevel < field.shape(1); ++jlevel) {
        vect[index++] = view(jnode, jlevel);
      }
    });
  }
}

// -----------------------------------------------------------------------------

void FieldSet3D::deserialize(const std::vector<double> & vect, size_t & index) {
  util::DateTime other_time;
  other_time.deserialize(vect, index);
  if (other_time != validTime_) {
    // All current use cases for this method are needed for fieldsets at different
    // times to handle 4D aspects in covariances: issue a warning that the dates are
    // different (may be useful for future use cases) but proceed.
    Log::warning() << "FieldSet3D::deserialize: valid times are different." << std::endl;
    Log::warning() << "This FieldSet3D valid time: " << validTime_ << std::endl;
    Log::warning() << "Valid time of the serialized FieldSet3D: " << other_time << std::endl;
  }
  const int other_nvars = vect[index++];
  if (other_nvars != fset_.size()) {
    Log::error() << "This FieldSet3D number of variables: " << fset_.size() << std::endl;
    Log::error() << "Serialized FieldSet3D number of variables: " << other_nvars << std::endl;
    throw eckit::BadParameter("FieldSet3D::deserialize failed: different number of variables",
                              Here());
  }
  // Deserialize the fields
  static_assert(sizeof(double) == sizeof(size_t));
  for (auto & field : fset_) {
    const size_t* other_varname_hash = reinterpret_cast<const size_t*>(&vect[index++]);
    if (*other_varname_hash != std::hash<std::string>{}(field.name())) {
      Log::error() << "This FieldSet3D variable " << field.name() << " does not match "
                         << "corresponding serialized FieldSet3D variable." << std::endl;
      throw eckit::BadParameter("FieldSet3D::deserialize failed: different variable name", Here());
    }
    const size_t nOwned = countOwnedPoints(field);
    const size_t other_nowned = vect[index++];
    const int other_field_shape_1 = vect[index++];
    if (other_nowned != nOwned || other_field_shape_1 != field.shape(1)) {
      Log::error() << "This FieldSet3D variable " << field.name() << " owned points, levels: "
                         << nOwned << ", " << field.shape(1) << std::endl;
      Log::error() << "Serialized FieldSet3D variable " << field.name()
                         << " owned points, levels: " << other_nowned << ", "
                         << other_field_shape_1 << std::endl;
      throw eckit::BadParameter("FieldSet3D::deserialize failed: different field shapes", Here());
    }
    auto view = atlas::array::make_view<double, 2>(field);
    forEachOwnedPoint(field, [&](const atlas::idx_t jnode) {
      for (atlas::idx_t jlevel = 0; jlevel < field.shape(1); ++jlevel) {
        view(jnode, jlevel) = vect[index++];
      }
    });
    // Only owned points were serialized, so a field with a halo is marked dirty to have the
    // next halo exchange refresh its halo.
    if (nOwned < static_cast<size_t>(field.shape(0))) {
      field.set_dirty(true);
    }
  }
}

// -----------------------------------------------------------------------------

void FieldSet3D::removeFields(const Variables & vars) {
  util::removeFieldsFromFieldSet(fset_, vars.variables());
}

// -----------------------------------------------------------------------------

bool FieldSet3D::compare_with(const FieldSet3D & other,
                              const double & tol,
                              const util::ToleranceType & tolType) const {
  return util::compareFieldSets(comm_, fset_, other.fset_, tol, tolType);
}

// -----------------------------------------------------------------------------

std::string FieldSet3D::getGridUid() const {
  return util::getGridUid(fset_);
}

// -----------------------------------------------------------------------------

}  // namespace oops
