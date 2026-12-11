// SKILLS: 0.3.3
#pragma once
///
/// @file turbotmp_mom_pressureforce_tv.hpp
/// @brief The C mirrors of the thermodynamic variables and vertical grid constants used within the
///        PressureForce call tree, shared by the extern "C" bridges (temporary turbotmp layer).
///
#include "mom_eos_kernel.hpp"
#include "turbotmp_bridge_c_types.h"

/// @brief A container-based shadow of the thermo_var_ptrs fields used within the PressureForce
/// call tree. Field-for-field mirror of the Fortran `bind(C)` type `PressureForce_tv_C` -- order
/// and types must not change.
struct PressureForce_tv_C {
    struct RealArray_C T;        ///< Potential temperature [C ~> degC].
    struct RealArray_C S;        ///< Salinity [PSU] or [gSalt/kg], generically [S ~> ppt].
    struct RealArray_C varT;     ///< SGS variance of potential temperature [C2 ~> degC2].
    struct RealArray_C varS;     ///< SGS variance of salinity [S2 ~> ppt2].
    struct RealArray_C covarTS;  ///< SGS covariance of salinity and potential
                                 ///< temperature [C S ~> degC ppt].
    double             P_Ref;    ///< The coordinate-density reference pressure [R L2 T-2 ~> Pa].
                                 ///< This is the pressure used to calculate Rml from
                                 ///< T and S when eqn_of_state is associated.
    EOS_C eqn_of_state;          ///< Type that indicates the equation of state to use, with
                                 ///< form_of_EOS = 0 when there is no equation of state.
};

/// @brief The vertical grid constants read by the pressure force kernels and
/// Set_pbce_Bouss/_nonBouss. Field-for-field mirror of the Fortran `bind(C)` type
/// `PF_vgrid_consts_CS_C` -- order and types must not change.
struct PF_vgrid_consts_CS_C {
    double g_Earth;          ///< The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
    double Rho0;             ///< The density used in the Boussinesq approximation or nominal
                             ///< density used to convert depths into mass units [R ~> kg m-3].
    double H_to_Z;           ///< A constant that translates thickness units to the units of
                             ///< depth [Z H-1 ~> 1 or m3 kg-1].
    double Z_to_H;           ///< A constant that translates depth units to thickness units
                             ///< depth [H Z-1 ~> 1 or kg m-3].
    double H_to_RZ;          ///< A constant that translates thickness units to the units of
                             ///< mass per unit area [R Z H-1 ~> kg m-3 or 1].
    double H_subroundoff;    ///< A thickness that is so small that it can be added to a thickness
                             ///< of Angstrom or larger without changing it at the bit level
                             ///< [H ~> m or kg m-2]. If Angstrom is 0 or exceedingly small, this is
                             ///< negligible compared to 1e-17 m.
    double dZ_subroundoff;   ///< A thickness in height units that is so small that it can be added
                             ///< to a vertical distance of Angstrom_Z or 1e-17 m without changing
                             ///< it at the bit level [Z ~> m].  This is the height equivalent of
                             ///< H_subroundoff.
    int    nk_rho_varies;    ///< The number of layers at the top where the density does not track
                             ///< any target density.
    bool   semi_Boussinesq;  ///< If true, do non-Boussinesq pressure force calculations and use
                             ///< mass-based "thicknesses, but use Rho0 to convert layer thicknesses
                             ///< into certain height changes.  This only applies if BOUSSINESQ is
                             ///< false.
    struct RealArray_C Rlay_a;    ///< The target coordinate value (potential density) in each layer
                                  ///< [R ~> kg m-3].
    struct RealArray_C g_prime_a; ///< The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
};
