#include "GRHayLHDX.h"

// Prints where a GRHayL routine returned an error and the local state, then stops the run
// through ghl_abort_if_error.
// Cell center: flux_dir = -1 and prims_l = nullptr.
// Face at -1/2 of cell I in direction flux_dir: prims_r and prims_l are the reconstructed
// states on the side of this cell and of its lower neighbor.
// Until the table inversion of a side, its temperature is that of this cell.
// The conserved variables are the grid functions. prims_to_conservs calls this before it sets them.
void GRHayLHDX_report_and_abort(
      const cGH *cctkGH,
      const Loop::vect<int, Loop::dim> I,
      const int flux_dir,
      const ghl_error_codes_t error,
      const ghl_metric_quantities &metric,
      const ghl_primitive_quantities &prims_r,
      const ghl_primitive_quantities *prims_l) {
  DECLARE_CCTK_ARGUMENTS;

// With Cactus::presync_mode = "presync-only", the pointers from DECLARE_CCTK_ARGUMENTS are NULL for
// grid functions that the running routine does not declare. Those from CCTK_VarDataPtr are not.
#define GF(name) ((const CCTK_REAL *)CCTK_VarDataPtr(cctkGH, 0, name))

  // Only the first failing thread prints: ghl_abort_if_error exits inside this region.
#pragma omp critical(GRHayLHDX_report_and_abort)
  {
    const Loop::GF3D2layout layout(cctkGH, {1, 1, 1});
    const Loop::vect<int, Loop::dim> offset{flux_dir==0, flux_dir==1, flux_dir==2};

    char state[2048];
    int n = 0;
    for(int side=0; side<(prims_l ? 2 : 1); side++) {
      const ghl_primitive_quantities *prims = side ? prims_l : &prims_r;
      const int ind = layout.linear(I - side*offset);
      n += snprintf(state + n, sizeof(state) - n,
                    "\n  %s:\n"
                    "    rho = %.16e, P = %.16e, v^i = %.16e %.16e %.16e\n"
                    "    stored conserved variables (not yet set in prims_to_conservs):\n"
                    "    rho_star = %.16e, tau = %.16e, Stilde_i = %.16e %.16e %.16e",
                    !prims_l ? "state" : side ? "left state and lower neighbor" : "right state and this cell",
                    prims->rho, prims->press, prims->vU[0], prims->vU[1], prims->vU[2],
                    GF("GRHayLHDX::rho_star")[ind], GF("GRHayLHDX::tau")[ind], GF("GRHayLHDX::Stildex")[ind],
                    GF("GRHayLHDX::Stildey")[ind], GF("GRHayLHDX::Stildez")[ind]);
      if(ghl_params->evolve_entropy)
        n += snprintf(state + n, sizeof(state) - n, "\n    entropy = %.16e, ent_star = %.16e",
                      prims->entropy, GF("GRHayLHDX::ent_star")[ind]);
      if(ghl_eos->eos_type == ghl_eos_tabulated)
        n += snprintf(state + n, sizeof(state) - n, "\n    Y_e = %.16e, T = %.16e, Ye_star = %.16e",
                      prims->Y_e, prims->temperature, GF("GRHayLHDX::Ye_star")[ind]);
    }

    CCTK_VWARN(CCTK_WARN_ALERT,
               "GRHayL error in %s at iteration %d, time %.16e, refinement level %d\n"
               "  %s x,y,z = %.16e %.16e %.16e\n"
               "  lapse = %.16e, shift^i = %.16e %.16e %.16e\n"
               "  gamma_xx,xy,xz,yy,yz,zz = %.16e %.16e %.16e %.16e %.16e %.16e\n"
               "  psi^6 = %.16e%s",
               CCTK_ScheduleQueryCurrentFunction(cctkGH)->routine,
               cctk_iteration, cctk_time, cctkGH->cctk_level,
               prims_l ? "face" : "cell center",
               CCTK_ORIGIN_SPACE(0) + (cctk_lbnd[0] + I[0] - 0.5*offset[0])*CCTK_DELTA_SPACE(0),
               CCTK_ORIGIN_SPACE(1) + (cctk_lbnd[1] + I[1] - 0.5*offset[1])*CCTK_DELTA_SPACE(1),
               CCTK_ORIGIN_SPACE(2) + (cctk_lbnd[2] + I[2] - 0.5*offset[2])*CCTK_DELTA_SPACE(2),
               metric.lapse, metric.betaU[0], metric.betaU[1], metric.betaU[2],
               metric.gammaDD[0][0], metric.gammaDD[0][1], metric.gammaDD[0][2],
               metric.gammaDD[1][1], metric.gammaDD[1][2], metric.gammaDD[2][2],
               metric.sqrt_detgamma, state);
    ghl_abort_if_error(error);
  }
}
