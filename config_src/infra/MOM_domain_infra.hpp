#pragma once
/// @file MOM_domain_infra.hpp
/// @brief The MOM::Domain object is a thin wrapper over TIM::Domain (via composition).
///        The analogue of MOM6's MOM_domain_infra, which wraps FMS mpp domains.

#include <optional>

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_IndexType.H>
#include <AMReX_IntVect.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Periodicity.H>

#include "core/tim_domain.hpp"
#include "core/tim_stagger.hpp"

namespace MOM {

/// @brief The staggering (grid residency) of a field. An alias of TIM::Stagger
using Stagger = TIM::Stagger;

/// @brief Whether a field's points are at the given stagger.
/// @param mf The field.
/// @param stagger The stagger to check for.
/// @return True if the field's points are at that stagger.
inline bool has_stagger(const amrex::MultiFab &mf, const Stagger stagger) {
  return mf.ixType() == amrex::IndexType(TIM::nodality(stagger));
}

/// @brief The number of halo points a field has in i.
/// @param mf The field.
/// @return The field's halo width in i.
inline int ni_halo(const amrex::MultiFab &mf) { return mf.nGrowVect()[0]; }

/// @brief The number of halo points a field has in j.
/// @param mf The field.
/// @return The field's halo width in j.
inline int nj_halo(const amrex::MultiFab &mf) { return mf.nGrowVect()[1]; }

/// @brief A view of one box of a field, indexed as in MOM6.
///
/// Through this view, u(i) is the east face of cell i, as in MOM6, rather than
/// the west face, as in the AMReX storage. v and q points shift the same way.
/// The view uses the field's own memory and only shifts the index by one:
/// view(i) is storage(i+1). Nothing is copied. A u field shifts in i, a v
/// field in j, a q field in both, and an h field not at all, so the view of an
/// h field is the field itself.
///
/// Only loops need the view. Halo exchanges, copies and reductions use the
/// MultiFab.
/// @param a The storage of one box of the field.
/// @param ixType The field's index type, from MultiFab::ixType(). It tells the
///        view which directions to shift.
/// @return The same data, indexed as in MOM6.
template <class T>
amrex::Array4<T> mom_view(const amrex::Array4<T> &a, const amrex::IndexType ixType) {
  const amrex::IntVect shift = ixType.ixType();  // 1 in each direction that shifts
  const amrex::Dim3 lo = amrex::lbound(a);
  const amrex::Dim3 hi = amrex::ubound(a);
  return amrex::Array4<T>(a.p,
                          amrex::Dim3{lo.x - shift[0], lo.y - shift[1], lo.z - shift[2]},
                          amrex::Dim3{hi.x + 1 - shift[0], hi.y + 1 - shift[1], hi.z + 1 - shift[2]},
                          a.nComp());
}

/// @brief One box of a field, indexed as in MOM6; see mom_view.
/// @param mf The field.
/// @param mfi The box. The iterator can come from any field on the same
///        boxes, e.g. loop over an h field and get the view of a u field.
/// @return The view of the box's data, including its ghost cells.
inline amrex::Array4<amrex::Real> mom_array(amrex::MultiFab &mf, const amrex::MFIter &mfi) {
  return mom_view(mf.array(mfi), mf.ixType());
}

/// @brief The read-only MOM-convention view of one box of a field; see mom_view.
/// @param mf The field.
/// @param mfi The box. The iterator can come from any field on the same
///        boxes, e.g. loop over an h field and get the view of a u field.
/// @return The view of the box's data, including its ghost cells.
inline amrex::Array4<const amrex::Real> mom_const_array(const amrex::MultiFab &mf,
                                                        const amrex::MFIter &mfi) {
  return mom_view(mf.const_array(mfi), mf.ixType());
}

/// @brief The read-only view of one box of a field that may not exist, or an
/// empty view if the field was not created. The kernels take an empty view
/// for a field that an option leaves out.
/// @param mf The field, which may be empty (default-constructed).
/// @param mfi The box; see mom_const_array.
/// @return The view of the box's data, or an empty view.
inline amrex::Array4<const amrex::Real> mom_const_array_or_empty(const amrex::MultiFab &mf,
                                                                 const amrex::MFIter &mfi) {
  return mf.empty() ? amrex::Array4<const amrex::Real>{} : mom_const_array(mf, mfi);
}

/// @brief The view of one box of a field that may not exist, or an empty
/// view if the field was not created; the writable counterpart of
/// mom_const_array_or_empty.
/// @param mf The field, which may be empty (default-constructed).
/// @param mfi The box; see mom_array.
/// @return The view of the box's data, or an empty view.
inline amrex::Array4<amrex::Real> mom_array_or_empty(amrex::MultiFab &mf, const amrex::MFIter &mfi) {
  return mf.empty() ? amrex::Array4<amrex::Real>{} : mom_array(mf, mfi);
}

/// @brief The box to loop over when indexing a view.
///
/// A box from the storage, e.g. MFIter::validbox() of a u field, uses the
/// AMReX numbering. mom_box shifts it like the view, so a loop that indexes
/// the view covers the same points.
/// @param bx A box from the field's storage, e.g. MFIter::validbox().
/// @return The same points, numbered as in the view.
inline amrex::Box mom_box(const amrex::Box &bx) {
  const amrex::IntVect shift = bx.ixType().ixType();  // 1 in each direction that shifts
  return amrex::Box(bx.smallEnd() - shift, bx.bigEnd() - shift);
}

/// @brief A box grown by lo points on its low sides and hi points on its high
/// sides, in i and j, to give the points of a MOM6 loop.
///
/// With bx the valid h points is:ie, js:je, MOM6's loop do J=js-2,Jeq+1
/// covers mom_grow(bx, 2, 1), since Jeq = je in symmetric memory. The q
/// points IscB:IecB, JscB:JecB are mom_grow(bx, 1, 0).
/// @param bx The box to grow, e.g. MFIter::validbox() of an h field.
/// @param lo The number of points added on the low side in i and j.
/// @param hi The number of points added on the high side in i and j.
/// @return The grown box.
inline amrex::Box mom_grow(const amrex::Box &bx, const int lo, const int hi) {
  const amrex::Box grown = amrex::growLo(amrex::growLo(bx, 0, lo), 1, lo);
  return amrex::growHi(amrex::growHi(grown, 0, hi), 1, hi);
}

/// @brief The construction specification of a field. Passed to make_?_field().
/// nk defaults to an invalid value and is validated at field creation (runtime).
struct FieldSpec {
  /// @brief Number of vertical layers of the field: 1 for 2-D fields, NK
  /// for 3-D layer fields, NK+1 for interface fields. Must be positive.
  int nk = 0;
  int ncomp = 1;  ///< Number of field components. Must be positive.
  /// @brief Ghost-cell width of the field in the i-direction. The default
  /// (nullopt) is the domain's ni_halo.
  std::optional<int> nghost_i = std::nullopt;
  /// @brief Ghost-cell width of the field in the j-direction. The default
  /// (nullopt) is the domain's nj_halo.
  std::optional<int> nghost_j = std::nullopt;
};

/// @brief The construction specification of a Domain.
struct DomainSpec {
  int ni_global = 0;  ///< Number of global grid points in the i-direction (x).
  int nj_global = 0;  ///< Number of global grid points in the j-direction (y).
  int ni_halo = 0;    ///< Number of halo points in the i-direction.
  int nj_halo = 0;    ///< Number of halo points in the j-direction.
  bool reentrant_x = false;  ///< Whether the i-direction is periodic (reentrant).
  bool reentrant_y = false;  ///< Whether the j-direction is periodic (reentrant).
  bool tripolar_n = false;   ///< Whether the domain uses a tripolar grid at the
                             ///< northern boundary. Not implemented yet.
  /// @brief Number of boxes to decompose the domain into; nullopt (the
  /// default) means one box per rank.
  std::optional<int> n_boxes = std::nullopt;
};

/// @class Domain
/// @brief The computational domain of a model instance: global horizontal
/// extents, connectivity, halo metadata, and the horizontal decomposition.
///
/// Domain is a thin wrapper over TIM::Domain (the analogue of MOM6's
/// MOM_domain_infra module wrapping an FMS mpp domain2D): the decomposition
/// mechanics (the cell-centered amrex::BoxArray, the amrex::DistributionMapping
/// that assigns boxes to ranks, and the periodicity used for halo exchanges)
/// live in TIM. This class maps MOM's vocabulary (reentrant_{x|y}, tripolar_n)
/// onto TIM's plain connectivity flags and is the home for future MOM-specific
/// domain policy.
///
/// The Domain stays agnostic of the vertical grid: the decomposition and the
/// number of layers are combined at field-creation sites via box_array(),
/// like MOM6 combining G and GV at allocation. Halo widths are metadata to be
/// consumed at field creation (AMReX halos are per-field ghost cells), not
/// baked into the domain's index space.
///
/// Fields are stored the AMReX way: u point i is the west face of cell i, v
/// point j the south face of cell j, and q point (i,j) the southwest corner of
/// cell (i,j). MOM6 numbers them from the other side: the east face, the north
/// face and the northeast corner. Loops read and write fields through
/// mom_view, which renumbers the points to match MOM6, so code ported from
/// MOM6 keeps MOM6's indices. Halo exchanges and other operations on whole
/// fields don't depend on the numbering and use the fields directly.
class Domain {
public:
  /// @brief Construct the domain and its horizontal decomposition.
  /// @param spec The domain specification; see DomainSpec.
  /// @pre The infrastructure layer (MOM::Infra) is initialized.
  /// @pre The values are consistent (TIM aborts otherwise); the
  ///      configuration-driven path validates them in make_domain first.
  explicit Domain(const DomainSpec &spec);

  /// @brief Number of global grid points in the i-direction (x).
  /// @return The global i-extent.
  int ni_global() const { return domain_.ni_global(); }

  /// @brief Number of global grid points in the j-direction (y).
  /// @return The global j-extent.
  int nj_global() const { return domain_.nj_global(); }

  /// @brief Number of halo points in the i-direction.
  /// @return The i-direction halo width.
  int ni_halo() const { return domain_.ni_halo(); }

  /// @brief Number of halo points in the j-direction.
  /// @return The j-direction halo width.
  int nj_halo() const { return domain_.nj_halo(); }

  /// @brief The halo widths as a MultiFab ghost-cell vector. Horizontal-only:
  /// the k-component is always 0.
  /// @return {ni_halo, nj_halo, 0}.
  amrex::IntVect nghost() const { return domain_.nghost(); }

  /// @brief True if the i-direction is periodic (reentrant).
  /// @return The zonal reentrancy flag.
  bool reentrant_x() const { return domain_.periodic_x(); }

  /// @brief True if the j-direction is periodic (reentrant).
  /// @return The meridional reentrancy flag.
  bool reentrant_y() const { return domain_.periodic_y(); }

  /// @brief True if the domain uses a tripolar grid at the northern boundary.
  /// @return The tripolar connectivity flag.
  bool tripolar_n() const { return domain_.tripolar_n(); }

  /// @brief Cell-centered BoxArray covering the global domain.
  /// @param nk Number of vertical layers of the field to be created:
  ///        1 for 2-D fields, NK for 3-D layer fields, NK+1 for interface
  ///        fields, etc.
  /// @return The cell-centered BoxArray with the requested k-extent.
  amrex::BoxArray box_array(const int nk) const {
    return domain_.boxArray(nk);
  }

  /// @brief Number of boxes in the horizontal decomposition.
  /// @return The box count.
  int n_boxes() const { return domain_.n_boxes(); }

  /// @brief The assignment of the horizontal boxes to processors.
  /// @return The distribution mapping of the horizontal decomposition.
  const amrex::DistributionMapping &distribution_mapping() const {
    return domain_.distribution_mapping();
  }

  /// @brief Create a field at h points (cell centers) on this domain.
  /// @param spec The field specification; see FieldSpec. Aborts if the
  ///        required argument (nk) is unset or invalid.
  /// @return The newly created field.
  amrex::MultiFab make_h_field(const FieldSpec spec) const {
    return domain_.make_field({.stagger = Stagger::Cell, .nk = spec.nk,
                               .ncomp = spec.ncomp,
                               .nghost_i = spec.nghost_i, .nghost_j = spec.nghost_j});
  }

  /// @brief Create a field at u points on this domain.
  /// @param spec The field specification; see FieldSpec. Aborts if the
  ///        required argument (nk) is unset or invalid.
  /// @return The newly created field.
  amrex::MultiFab make_u_field(const FieldSpec spec) const {
    return domain_.make_field({.stagger = Stagger::XFace, .nk = spec.nk,
                               .ncomp = spec.ncomp,
                               .nghost_i = spec.nghost_i, .nghost_j = spec.nghost_j});
  }

  /// @brief Create a field at v points on this domain.
  /// @param spec The field specification; see FieldSpec. Aborts if the
  ///        required argument (nk) is unset or invalid.
  /// @return The newly created field.
  amrex::MultiFab make_v_field(const FieldSpec spec) const {
    return domain_.make_field({.stagger = Stagger::YFace, .nk = spec.nk,
                               .ncomp = spec.ncomp,
                               .nghost_i = spec.nghost_i, .nghost_j = spec.nghost_j});
  }

  /// @brief Create a field at q points (cell corners) on this domain.
  /// @param spec The field specification; see FieldSpec. Aborts if the
  ///        required argument (nk) is unset or invalid.
  /// @return The newly created field.
  amrex::MultiFab make_q_field(const FieldSpec spec) const {
    return domain_.make_field({.stagger = Stagger::Node, .nk = spec.nk,
                               .ncomp = spec.ncomp,
                               .nghost_i = spec.nghost_i, .nghost_j = spec.nghost_j});
  }

  /// @brief The domain's periodicity, for halo exchanges.
  /// @return The global extent in each periodic direction, 0 otherwise.
  amrex::Periodicity periodicity() const { return domain_.periodicity(); }

  /// @brief Apply halo exchange to a scalar field, based on domain periodicity.
  /// @param field The field whose halos are to be filled.
  void pass_var(amrex::MultiFab &field) const {
    domain_.pass_var(field);
  }

  /// @brief Apply halo exchange to several scalar fields at once, so that
  /// their exchanges overlap rather than run one after another.
  /// @param fields The fields whose halos are to be filled. They are exchanged
  ///        in no particular order, so none of them may depend on another.
  template <typename... MultiFabs>
  void pass_vars(MultiFabs&&... fields) const {
    domain_.pass_vars(std::forward<MultiFabs>(fields)...);
  }

  /// @brief Apply halo exchange to a vector field on the C-grid: its
  /// x-component at u points and its y-component at v points.
  /// @param u The x-component of the vector, at u points.
  /// @param v The y-component of the vector, at v points.
  void pass_vector(amrex::MultiFab &u, amrex::MultiFab &v) const {
    // todo: For now, we are basically calling pass_vars, i.e., exchanging u
    //       and v as two independent scalars. This is incorrect for tripolar
    //       grids because, across the northern fold, a halo point is filled
    //       from the other side of the grid, where the grid directions are
    //       reversed, so both components must change sign and their staggered
    //       indices shift. So this needs to be updated once we start
    //       supporting tripolar grids.
    if (tripolar_n()) {
      amrex::Abort("MOM::Domain::pass_vector: tripolar grids are not supported.");
    }
    pass_vars(u, v);
  }

private:
  /// @brief The underlying TIM domain: the decomposition mechanics.
  TIM::Domain domain_;
};

} // namespace MOM
