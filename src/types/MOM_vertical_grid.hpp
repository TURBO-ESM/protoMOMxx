#pragma once
/// @file MOM_vertical_grid.hpp
/// @brief The vertical ocean grid and the coordinate it carries: the number
///        of layers, the reduced gravities across interfaces, and the target
///        (coordinate) densities of layers. The analogue of MOM6's
///        MOM_verticalGrid (verticalGrid_type) as well as the coordinate values
///        set by MOM_coord_initialization (MOM_initialize_coord).

#include <vector>

#include <AMReX_REAL.H>

#include "MOM_file_parser.hpp"

namespace MOM {

// A note on unit descriptions in comments: MOM6 rescales units at runtime for
// dimensional consistency testing and annotates them like
// "[L2 Z-1 T-2 ~> m s-2]". protoMOMxx doesn't implement a unit scaling yet,
// so all values are in the MKS units on the right-hand side of "~>". The comments
// keep MOM6's notation so the annotations map one-to-one onto MOM6's.

/// @class VerticalGrid
/// @brief The vertical ocean grid of a model instance: the number of layers
/// (nk), the reduced gravity across each interface (g_prime), and the target
/// coordinate value (potential density) of each layer (Rlay), along with
/// the scalar constants they were built from.
class VerticalGrid {
public:
  /// @brief Construct the vertical grid from runtime parameters: read the
  /// vertical grid parameters (G_EARTH, RHO_0, BOUSSINESQ, ANGSTROM, NK, MAXIMUM_DEPTH)
  /// and the coordinate configuration (COORD_CONFIG, GFS, GINT, ...), and set
  /// up the coordinate values. The analogue of MOM6's verticalGridInit
  /// (MOM_verticalGrid.F90) + MOM_initialize_coord (MOM_coord_initialization.F90).
  /// @param params Runtime parameters.
  /// @throws logger::FatalError on an unsupported or an invalid configuration.
  explicit VerticalGrid(RuntimeParams &params);

  /// @brief Number of layers in the vertical (MOM6's GV%ke; parameter NK).
  /// @return The layer count.
  int nk() const { return nk_; }

  /// @brief Maximum depth of the ocean [Z ~> m].
  /// @return The maximum depth.
  amrex::Real max_depth() const { return max_depth_; }

  /// @brief Gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
  /// @return The gravitational acceleration.
  amrex::Real g_Earth() const { return g_Earth_; }

  /// @brief Mean ocean density used in the Boussinesq approximation
  /// [R ~> kg m-3].
  /// @return The Boussinesq reference density.
  amrex::Real Rho0() const { return Rho0_; }

  /// @brief Whether the Boussinesq approximation is made.
  /// @return True if the Boussinesq approximation is made.
  bool Boussinesq() const { return Boussinesq_; }

  /// @brief The minimum layer thickness in depth units [Z ~> m].
  /// @return The Angstrom thickness in depth units.
  amrex::Real Angstrom_Z() const { return Angstrom_Z_; }

  /// @brief The minimum layer thickness in thickness units [H ~> m or kg m-2].
  /// @return The Angstrom thickness in thickness units.
  amrex::Real Angstrom_H() const { return Angstrom_H_; }

  /// @brief A thickness so small that adding it to a thickness of one Angstrom
  /// or more doesn't change it [H ~> m or kg m-2].
  /// @return The subroundoff thickness.
  amrex::Real H_subroundoff() const { return H_subroundoff_; }

  /// @brief A height so small that adding it to a height of Angstrom_Z or
  /// 1e-17 m or more doesn't change it [Z ~> m]. The height equivalent of
  /// H_subroundoff.
  /// @return The subroundoff height.
  amrex::Real dZ_subroundoff() const { return dZ_subroundoff_; }

  /// @brief Converts thickness units to the units of depth [Z H-1 ~> 1 or m3 kg-1].
  /// @return The thickness-to-depth conversion factor.
  amrex::Real H_to_Z() const { return H_to_Z_; }

  /// @brief Converts depth units to thickness units [H Z-1 ~> 1 or kg m-3].
  /// @return The depth-to-thickness conversion factor.
  amrex::Real Z_to_H() const { return Z_to_H_; }

  /// @brief Converts thickness units to the units of mass per unit area
  /// [R Z H-1 ~> kg m-3 or 1].
  /// @return The thickness-to-mass conversion factor.
  amrex::Real H_to_RZ() const { return H_to_RZ_; }

  /// @brief Converts mass per unit area to thickness units [H R-1 Z-1 ~> m3 kg-1 or 1].
  /// @return The mass-to-thickness conversion factor.
  amrex::Real RZ_to_H() const { return RZ_to_H_; }

  /// @brief Converts meters to thickness units [H m-1 ~> 1 or kg m-3].
  /// @return The meter-to-thickness conversion factor.
  amrex::Real m_to_H() const { return m_to_H_; }

  /// @brief The number of layers at the top where the density does not track
  /// any target density.
  /// @return The number of variable-density layers.
  int nk_rho_varies() const { return nk_rho_varies_; }

  /// @brief The number of layers at the top that are treated as parts of a
  /// homogeneous region.
  /// @return The number of mixed layer layers.
  int nkml() const { return nkml_; }

  /// @brief Reduced gravity across each interface [L2 Z-1 T-2 ~> m s-2].
  /// The bottom value (index nk) does not matter physically and is set only
  /// to avoid an uninitialized value in output, as in MOM6.
  /// @return The nk+1 interface reduced gravities, surface first.
  const std::vector<amrex::Real> &g_prime() const { return g_prime_; }

  /// @brief Target coordinate value (potential density) of each layer
  /// [R ~> kg m-3].
  /// @return The nk layer target densities, surface first.
  const std::vector<amrex::Real> &Rlay() const { return Rlay_; }

private:
  int nk_ = 0;                        ///< Number of layers in the vertical.
  amrex::Real max_depth_ = 0.0;       ///< Maximum ocean depth [Z ~> m].
  amrex::Real g_Earth_ = 0.0;         ///< Gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
  amrex::Real Rho0_ = 0.0;            ///< Boussinesq reference density [R ~> kg m-3].
  bool Boussinesq_ = true;            ///< Whether the Boussinesq approximation is made.
  amrex::Real Angstrom_Z_ = 0.0;      ///< The minimum layer thickness [Z ~> m].
  amrex::Real Angstrom_H_ = 0.0;      ///< The minimum layer thickness [H ~> m or kg m-2].
  amrex::Real H_subroundoff_ = 0.0;   ///< A negligible thickness [H ~> m or kg m-2].
  amrex::Real dZ_subroundoff_ = 0.0;  ///< A negligible height [Z ~> m].
  amrex::Real H_to_Z_ = 0.0;          ///< Thickness to depth [Z H-1 ~> 1 or m3 kg-1].
  amrex::Real Z_to_H_ = 0.0;          ///< Depth to thickness [H Z-1 ~> 1 or kg m-3].
  amrex::Real H_to_RZ_ = 0.0;         ///< Thickness to mass per area [R Z H-1 ~> kg m-3 or 1].
  amrex::Real RZ_to_H_ = 0.0;         ///< Mass per area to thickness [H R-1 Z-1 ~> m3 kg-1 or 1].
  amrex::Real m_to_H_ = 0.0;          ///< Meters to thickness [H m-1 ~> 1 or kg m-3].
  int nk_rho_varies_ = 0;             ///< Number of variable-density layers at the top.
  int nkml_ = 0;                      ///< Number of mixed layer layers at the top.
  std::vector<amrex::Real> g_prime_;  ///< Interface reduced gravities (nk+1) [L2 Z-1 T-2 ~> m s-2].
  std::vector<amrex::Real> Rlay_;     ///< Layer target densities (nk) [R ~> kg m-3].
};

} // namespace MOM
