// SKILLS: 0.3.3
#pragma once
///
/// @file mom_eos_wright.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 equation of state using a poor
///        implementation (missing parenthesis and bugs) of the reduced range Wright 1997
///        expressions.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_eos_wright_kernel.hpp"

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief Calculates analytical and nearly-analytical integrals, in geopotential across layers, of
///        pressure anomalies, which are required for calculating the finite-volume form pressure
///        accelerations in a Boussinesq model.  There are essentially no free assumptions, apart
///        from the use of Boole's rule to do the horizontal integrals, and from a truncation in
///        the series for log(1-eps/1+eps) that assumes that |eps| < 0.34.
///
/// @param bxH0           The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0           The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0           The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface        h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T              Potential temperature relative to the surface [C ~> degC]
/// @param S              Salinity [S ~> PSU]
/// @param e              Height of interfaces [Z ~> m]
/// @param rho_ref        A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                       magnitude of each of the integrals. (The pressure is calculated as
///                       p~=-z*rho_0*G_e.)
/// @param rho_0          Density [R ~> kg m-3], that is used to calculate the pressure (as
///                       p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e            The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dpa            The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa       The integral through the thickness of the layer of the pressure anomaly
///                       relative to the anomaly at the top of the layer [R Z L2 T-2 ~> Pa m];
///                       may be unallocated (default-constructed Array4)
/// @param intx_dpa       The integral in x of the difference between the pressure anomaly at the
///                       top and bottom of the layer divided by the x grid spacing
///                       [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param inty_dpa       The integral in y of the difference between the pressure anomaly at the
///                       top and bottom of the layer divided by the y grid spacing
///                       [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param bathyT         The depth of the bathymetry [Z ~> m]; may be unallocated
///                       (default-constructed Array4)
/// @param SSH            The sea surface height [Z ~> m]; may be unallocated
///                       (default-constructed Array4)
/// @param dz_neglect     A miniscule thickness change [Z ~> m]
/// @param MassWghtInterp A flag indicating whether and how to use mass weighting to interpolate
///                       T/S in integrals
/// @param rho_scale      A multiplicative factor by which to scale density from kg m-3 to the
///                       desired units [R m3 kg-1 ~> 1]
/// @param pres_scale     A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
/// @param temp_scale     A multiplicative factor by which to scale temperature into degC
///                       [degC C-1 ~> 1]
/// @param saln_scale     A multiplicative factor to convert pressure into PSU [PSU S-1 ~> 1]
/// @param Z_0p           The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                       (default-constructed Array4)
///
void int_density_dz_wright(const Box& bxH0,
                           const Box& bxU0,
                           const Box& bxV0,
                           const Box& bxHface,
                           Array4<const Real> const& T,
                           Array4<const Real> const& S,
                           Array4<const Real> const& e,
                           const Real rho_ref,
                           const Real rho_0,
                           const Real G_e,
                           Array4<Real>       const& dpa,
                           Array4<Real>       const& intz_dpa,
                           Array4<Real>       const& intx_dpa,
                           Array4<Real>       const& inty_dpa,
                           Array4<const Real> const& bathyT,
                           Array4<const Real> const& SSH,
                           const Real dz_neglect,
                           const int MassWghtInterp,
                           const Real rho_scale,
                           const Real pres_scale,
                           const Real temp_scale,
                           const Real saln_scale,
                           Array4<const Real> const& Z_0p);

///
/// @brief Calculates analytical and nearly-analytical integrals, in pressure across layers, of
///        geopotential anomalies, which are required for calculating the finite-volume form
///        pressure accelerations in a non-Boussinesq model.  There are essentially no free
///        assumptions, apart from the use of Boole's rule to do the horizontal integrals, and from
///        a truncation in the series for log(1-eps/1+eps) that assumes that |eps| < 0.34.
///
/// @param bxH0           The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0           The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0           The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHdza         h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo, ks:ke],
///                       extended to [Isq:Ieq+1] in i if intx_dza is computed and to [Jsq:Jeq+1]
///                       in j if inty_dza is computed
/// @param T              Potential temperature relative to the surface [C ~> degC]
/// @param S              Salinity [S ~> PSU]
/// @param p              Interface pressures [R L2 T-2 ~> Pa]
/// @param spv_ref        A mean specific volume that is subtracted out to reduce the magnitude of
///                       each of the integrals [R-1 ~> m3 kg-1].  The calculation is
///                       mathematically identical with different values of spv_ref, but this
///                       reduces the effects of roundoff.
/// @param dza            The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza       The integral in pressure through the layer of the geopotential anomaly
///                       relative to the anomaly at the bottom of the layer
///                       [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (default-constructed Array4)
/// @param intx_dza       The integral in x of the difference between the geopotential anomaly at
///                       the top and bottom of the layer divided by the x grid spacing
///                       [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed Array4)
/// @param inty_dza       The integral in y of the difference between the geopotential anomaly at
///                       the top and bottom of the layer divided by the y grid spacing
///                       [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed Array4)
/// @param bathyP         The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                       (default-constructed Array4)
/// @param P_surf         The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be unallocated
///                       (default-constructed Array4)
/// @param dP_neglect     A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
/// @param MassWghtInterp A flag indicating whether and how to use mass weighting to interpolate
///                       T/S in integrals
/// @param SV_scale       A multiplicative factor by which to scale specific volume from m3 kg-1 to
///                       the desired units [kg m-3 R-1 ~> 1]
/// @param pres_scale     A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
/// @param temp_scale     A multiplicative factor by which to scale temperature into degC
///                       [degC C-1 ~> 1]
/// @param saln_scale     A multiplicative factor to convert pressure into PSU [PSU S-1 ~> 1]
///
void int_spec_vol_dp_wright(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHdza,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            Array4<const Real> const& p,
                            const Real spv_ref,
                            Array4<Real>       const& dza,
                            Array4<Real>       const& intp_dza,
                            Array4<Real>       const& intx_dza,
                            Array4<Real>       const& inty_dza,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_neglect,
                            const int MassWghtInterp,
                            const Real SV_scale,
                            const Real pres_scale,
                            const Real temp_scale,
                            const Real saln_scale);

///
/// @brief The parameters in the Wright equation of state using the reduced range formula, without any
///        rescaling of temperature or salinity.
///
/// @return The parameters a0-a2, b0-b5 and c0-c5
///
EOS_Wright_coeffs eos_wright_coeffs();

} // namespace MOM
