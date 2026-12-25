#ifndef GRHAYLHD_H_
#define GRHAYLHD_H_

#include "cctk.h"
#include "cctk_Parameters.h"
#include "cctk_Arguments.h"
#include "GRHayLib.h"

/* GRHayL's API is double precision. */
#ifndef CCTK_REAL_PRECISION_8
#error "GRHayLHD requires Cactus REAL_PRECISION=8 (double)"
#endif

// This is used to perturb data for testing
#define one_plus_pert(perturb) (1 + (perturb*(double)rand() / RAND_MAX))

// The inner two points of the interpolation function use
// the value of A_in, and the outer two points use A_out.
#define A_out -0.0625
#define A_in  0.5625
// Interpolates to the +1/2 face of point Var
#define COMPUTE_FCVAL(Varm1,Var,Varp1,Varp2) (A_out*(Varm1) + A_in*(Var) + A_in*(Varp1) + A_out*(Varp2))

// Computes 4th-order derivative
#define B_out -1.0/12.0
#define B_in  2.0/3.0
#define COMPUTE_DERIV(Varm2,Varm1,Varp1,Varp2) (B_in*(Varp1 - Varm1) + B_out*(Varp2 - Varm2))

void GRHayLHD_interpolate_metric_to_face(
      const cGH *cctkGH,
      const int i, const int j, const int k,
      const int flux_dirn,
      const CCTK_REAL *restrict lapse,
      const CCTK_REAL *restrict betax,
      const CCTK_REAL *restrict betay,
      const CCTK_REAL *restrict betaz,
      const CCTK_REAL *restrict gxx,
      const CCTK_REAL *restrict gxy,
      const CCTK_REAL *restrict gxz,
      const CCTK_REAL *restrict gyy,
      const CCTK_REAL *restrict gyz,
      const CCTK_REAL *restrict gzz,
      ghl_metric_quantities *restrict metric);

void GRHayLHD_compute_metric_derivs(
      const cGH *cctkGH,
      const int i, const int j, const int k,
      const int flux_dirn,
      const CCTK_REAL dxi,
      const CCTK_REAL *restrict lapse,
      const CCTK_REAL *restrict betax,
      const CCTK_REAL *restrict betay,
      const CCTK_REAL *restrict betaz,
      const CCTK_REAL *restrict gxx,
      const CCTK_REAL *restrict gxy,
      const CCTK_REAL *restrict gxz,
      const CCTK_REAL *restrict gyy,
      const CCTK_REAL *restrict gyz,
      const CCTK_REAL *restrict gzz,
      ghl_metric_quantities *restrict metric_derivs);

// Prints the location and local state of a GRHayL error and stops the run.
void GRHayLHD_report_and_abort(
      const cGH *cctkGH,
      const int index,
      const int flux_dir,
      const ghl_error_codes_t error,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_r,
      const ghl_primitive_quantities *restrict prims_l);

// Defined in Tabulated/evaluate_fluxes_rhs.c; TabulatedEntropy uses it too.
bool GRHayLHD_tabulated_face_eps_T(
      ghl_primitive_quantities *restrict prims,
      const CCTK_REAL rho_donor,
      const CCTK_REAL Y_e_donor,
      const CCTK_REAL press_donor,
      const CCTK_REAL temperature_donor,
      ghl_error_codes_t *restrict error);

#endif // GRHAYLHD_H_
