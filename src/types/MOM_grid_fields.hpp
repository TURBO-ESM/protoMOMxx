#pragma once
/// @file MOM_grid_fields.hpp
/// @brief The construction-phase counterpart of the horizontal grid: the
///        struct of grid fields that src/initialization computes and the
///        Grid constructor takes over. The analogue of MOM6's
///        MOM_dyn_horgrid (dyn_horgrid_type).

#include <AMReX_MultiFab.H>

namespace MOM {

// A note on unit descriptions in comments: MOM6 rescales units at runtime for
// dimensional consistency testing and annotates them like "[L ~> m]".
// protoMOMxx doesn't implement a unit scaling yet, so all values are in the
// MKS units on the right-hand side of "~>".

/// @brief The grid fields: the metrics at the four C-grid point types, the
/// bottom topography, the land/sea masks, and the Coriolis parameter. The
/// analogue of MOM6's dyn_horgrid_type.
///
/// This is the construction-phase counterpart of Grid: a plain
/// struct with no behavior of its own, so the setup functions in
/// src/initialization can fill it freely. Each field is empty until its
/// setup function creates and computes it. Once complete, the struct is
/// moved into the Grid constructor, which checks that every field is
/// created and becomes the read-only owner.
struct GridFields {
  amrex::MultiFab geoLatT;   ///< The geographic latitude at h points [degrees_N].
  amrex::MultiFab geoLonT;   ///< The geographic longitude at h points [degrees_E].
  amrex::MultiFab dxT;       ///< Delta x at h points [L ~> m].
  amrex::MultiFab dyT;       ///< Delta y at h points [L ~> m].
  amrex::MultiFab areaT;     ///< The area of an h-cell [L2 ~> m2].
  amrex::MultiFab bathyT;    ///< The ocean bottom depth at h points, positive below
                             ///< the surface [Z ~> m].
  amrex::MultiFab meanSL;    ///< The spatially varying time mean sea level, positive above
                             ///< the reference height, at h points [Z ~> m].
  amrex::MultiFab mask2dT;   ///< 0 for land points and 1 for ocean points at
                             ///< h points [nondim].
  amrex::MultiFab IdxT;      ///< 1/dxT, or 0 where dxT is 0 [L-1 ~> m-1].
  amrex::MultiFab IdyT;      ///< 1/dyT, or 0 where dyT is 0 [L-1 ~> m-1].
  amrex::MultiFab IareaT;    ///< 1/areaT, or 0 where areaT is 0 [L-2 ~> m-2].

  amrex::MultiFab geoLatCu;  ///< The geographic latitude at u points [degrees_N].
  amrex::MultiFab geoLonCu;  ///< The geographic longitude at u points [degrees_E].
  amrex::MultiFab dxCu;      ///< Delta x at u points [L ~> m].
  amrex::MultiFab dyCu;      ///< Delta y at u points [L ~> m].
  amrex::MultiFab areaCu;    ///< The areas of the u-grid cells [L2 ~> m2].
  amrex::MultiFab mask2dCu;  ///< 0 for boundary points and 1 for ocean points at
                             ///< u points [nondim].
  amrex::MultiFab dy_Cu;     ///< The open length of the u faces: dyCu, or 0 at
                             ///< land faces [L ~> m].
  amrex::MultiFab IdxCu;     ///< 1/dxCu, or 0 where dxCu is 0 [L-1 ~> m-1].
  amrex::MultiFab IdyCu;     ///< 1/dyCu, or 0 where dyCu is 0 [L-1 ~> m-1].
  amrex::MultiFab IdxCu_OBCmask;  ///< 1/dxCu, or 0 at land faces [L-1 ~> m-1]. MOM6
                                  ///< also sets it to 0 at open boundary faces.
  amrex::MultiFab IareaCu;   ///< 1/areaCu, or 0 at land faces [L-2 ~> m-2].

  amrex::MultiFab geoLatCv;  ///< The geographic latitude at v points [degrees_N].
  amrex::MultiFab geoLonCv;  ///< The geographic longitude at v points [degrees_E].
  amrex::MultiFab dxCv;      ///< Delta x at v points [L ~> m].
  amrex::MultiFab dyCv;      ///< Delta y at v points [L ~> m].
  amrex::MultiFab areaCv;    ///< The areas of the v-grid cells [L2 ~> m2].
  amrex::MultiFab mask2dCv;  ///< 0 for boundary points and 1 for ocean points at
                             ///< v points [nondim].
  amrex::MultiFab dx_Cv;     ///< The open length of the v faces: dxCv, or 0 at
                             ///< land faces [L ~> m].
  amrex::MultiFab IdxCv;     ///< 1/dxCv, or 0 where dxCv is 0 [L-1 ~> m-1].
  amrex::MultiFab IdyCv;     ///< 1/dyCv, or 0 where dyCv is 0 [L-1 ~> m-1].
  amrex::MultiFab IdyCv_OBCmask;  ///< 1/dyCv, or 0 at land faces [L-1 ~> m-1]. MOM6
                                  ///< also sets it to 0 at open boundary faces.
  amrex::MultiFab IareaCv;   ///< 1/areaCv, or 0 at land faces [L-2 ~> m-2].

  amrex::MultiFab geoLatBu;  ///< The geographic latitude at q points [degrees_N].
  amrex::MultiFab geoLonBu;  ///< The geographic longitude at q points [degrees_E].
  amrex::MultiFab dxBu;      ///< Delta x at q points [L ~> m].
  amrex::MultiFab dyBu;      ///< Delta y at q points [L ~> m].
  amrex::MultiFab areaBu;    ///< The area of a q-cell [L2 ~> m2].
  amrex::MultiFab IareaBu;   ///< 1/areaBu, or 0 where areaBu is 0 [L-2 ~> m-2].
  amrex::MultiFab IdxBu;     ///< 1/dxBu, or 0 where dxBu is 0 [L-1 ~> m-1].
  amrex::MultiFab IdyBu;     ///< 1/dyBu, or 0 where dyBu is 0 [L-1 ~> m-1].
  amrex::MultiFab mask2dBu;  ///< 0 for boundary points and 1 for ocean points at
                             ///< q points [nondim].

  amrex::MultiFab CoriolisBu;  ///< The Coriolis parameter at q points [T-1 ~> s-1].

  amrex::Real Rad_Earth_L = 0.0;  ///< The radius of the planet [L ~> m].
};

} // namespace MOM
