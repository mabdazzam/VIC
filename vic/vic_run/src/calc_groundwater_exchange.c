/******************************************************************************
 * @section DESCRIPTION
 *
 * Calculate signed water exchange across the lower VIC soil boundary.
 *
 * Positive exchange removes water from VIC and recharges groundwater.
 * Negative exchange adds groundwater to the VIC soil column. Return values
 * are millimetres per runoff substep.
 *****************************************************************************/

#include <vic_run.h>

static bool
valid_exchange_inputs(const soil_con_struct *soil_con,
                      size_t                 lindex,
                      double                 liquid_moist_mm,
                      double                 ice_moist_mm,
                      double                 conductivity_mm_day,
                      double                 max_drain_fraction,
                      size_t                 runoff_steps_per_day)
{
    return soil_con != NULL &&
           lindex < MAX_LAYERS &&
           runoff_steps_per_day > 0 &&
           isfinite(liquid_moist_mm) &&
           isfinite(ice_moist_mm) &&
           isfinite(conductivity_mm_day) &&
           isfinite(max_drain_fraction) &&
           isfinite(soil_con->depth[lindex]) &&
           isfinite(soil_con->max_moist[lindex]) &&
           isfinite(soil_con->bubble[lindex]) &&
           isfinite(soil_con->expt[lindex]) &&
           isfinite(soil_con->resid_moist[lindex]) &&
           isfinite(liquid_moist_mm + ice_moist_mm) &&
           soil_con->depth[lindex] > 0.0 &&
           soil_con->max_moist[lindex] > 0.0 &&
           soil_con->bubble[lindex] > 0.0 &&
           soil_con->expt[lindex] > 3.0 &&
           conductivity_mm_day >= 0.0 &&
           max_drain_fraction > 0.0 &&
           max_drain_fraction <= 1.0;
}

static double
bottom_layer_pressure_head(const soil_con_struct *soil_con,
                           size_t                 lindex,
                           double                 liquid_moist_mm)
{
    const double min_relative_saturation = 1.e-8;
    double       relative_saturation;
    double       campbell_exponent;

    relative_saturation =
        liquid_moist_mm / soil_con->max_moist[lindex];
    relative_saturation =
        fmax(min_relative_saturation, fmin(1.0, relative_saturation));

    /*
     * VIC stores expt = 3 + 2 / lambda, while the Campbell retention
     * exponent is 1 / lambda. Bubbling pressure is a positive value in
     * centimetres; unsaturated pressure head is negative.
     */
    campbell_exponent = 0.5 * (soil_con->expt[lindex] - 3.0);
    return -0.01 * soil_con->bubble[lindex] *
           pow(relative_saturation, -campbell_exponent);
}

static double
limit_downward_exchange(const soil_con_struct *soil_con,
                        size_t                 lindex,
                        double                 liquid_moist_mm,
                        double                 ice_moist_mm,
                        double                 max_drain_fraction,
                        double                 exchange_mm)
{
    double available_above_residual_mm;
    double available_liquid_mm;
    double maximum_exchange_mm;

    if (exchange_mm <= 0.0) {
        return exchange_mm;
    }

    /*
     * resid_moist and liquid_moist_mm are both stored in millimetres.
     * Frozen water contributes to total storage above residual moisture,
     * but only liquid water can cross the interface.
     */
    available_above_residual_mm =
        fmax(0.0, liquid_moist_mm + ice_moist_mm -
             soil_con->resid_moist[lindex]);
    available_liquid_mm = fmax(0.0, liquid_moist_mm);
    maximum_exchange_mm =
        fmin(available_above_residual_mm, available_liquid_mm);
    maximum_exchange_mm =
        fmin(maximum_exchange_mm,
             max_drain_fraction * available_liquid_mm);

    return fmin(exchange_mm, maximum_exchange_mm);
}

/******************************************************************************
 * @brief Calculate exchange from a prescribed groundwater-table depth.
 *
 * Implements the below-soil-column formulation adapted from Scheidegger et
 * al. (2021), Eq. 3, and Niu et al. (2007). Depths are positive downward
 * from land surface.
 *****************************************************************************/
double
calc_groundwater_exchange(const soil_con_struct *soil_con,
                          size_t                 lindex,
                          double                 liquid_moist_mm,
                          double                 ice_moist_mm,
                          double                 groundwater_depth_m,
                          double                 hydraulic_reference_depth_m,
                          double                 aquifer_ksat_mm_day,
                          double                 max_drain_fraction,
                          size_t                 runoff_steps_per_day)
{
    const double eps = 1.e-12;
    double       pressure_head_m;
    double       exchange_mm_day;
    double       exchange_mm;

    if (!valid_exchange_inputs(soil_con, lindex, liquid_moist_mm,
                               ice_moist_mm, aquifer_ksat_mm_day,
                               max_drain_fraction,
                               runoff_steps_per_day) ||
        !isfinite(groundwater_depth_m) ||
        !isfinite(hydraulic_reference_depth_m) ||
        groundwater_depth_m <= hydraulic_reference_depth_m + eps) {
        log_err("Invalid depth-based groundwater-exchange inputs at layer %zu.",
                lindex);
    }

    pressure_head_m =
        bottom_layer_pressure_head(soil_con, lindex, liquid_moist_mm);
    exchange_mm_day =
        -aquifer_ksat_mm_day *
        (-groundwater_depth_m -
         (pressure_head_m - hydraulic_reference_depth_m)) /
        (groundwater_depth_m - hydraulic_reference_depth_m);
    exchange_mm = exchange_mm_day / (double) runoff_steps_per_day;

    if (!isfinite(exchange_mm)) {
        log_err("Non-finite depth-based groundwater exchange at layer %zu.",
                lindex);
    }

    return limit_downward_exchange(
        soil_con, lindex, liquid_moist_mm, ice_moist_mm,
        max_drain_fraction, exchange_mm);
}

/******************************************************************************
 * @brief Calculate exchange from an externally supplied groundwater head.
 *
 * Hydraulic heads use a land-surface-relative datum:
 *
 *     H_soil = pressure_head - hydraulic_reference_depth
 *     q = K_interface (H_soil - H_groundwater) / exchange_length
 *****************************************************************************/
double
calc_groundwater_exchange_head(const soil_con_struct *soil_con,
                               size_t                 lindex,
                               double                 liquid_moist_mm,
                               double                 ice_moist_mm,
                               double                 hydraulic_reference_depth_m,
                               double                 groundwater_head_m,
                               double                 exchange_length_m,
                               double                 interface_ksat_mm_day,
                               double                 max_drain_fraction,
                               size_t                 runoff_steps_per_day)
{
    const double eps = 1.e-12;
    double       pressure_head_m;
    double       soil_head_m;
    double       exchange_mm_day;
    double       exchange_mm;

    if (!valid_exchange_inputs(soil_con, lindex, liquid_moist_mm,
                               ice_moist_mm, interface_ksat_mm_day,
                               max_drain_fraction,
                               runoff_steps_per_day) ||
        !isfinite(hydraulic_reference_depth_m) ||
        !isfinite(groundwater_head_m) ||
        !isfinite(exchange_length_m) ||
        exchange_length_m <= eps) {
        log_err("Invalid head-based groundwater-exchange inputs at layer %zu.",
                lindex);
    }

    pressure_head_m =
        bottom_layer_pressure_head(soil_con, lindex, liquid_moist_mm);
    soil_head_m = pressure_head_m - hydraulic_reference_depth_m;
    exchange_mm_day =
        interface_ksat_mm_day *
        (soil_head_m - groundwater_head_m) / exchange_length_m;
    exchange_mm = exchange_mm_day / (double) runoff_steps_per_day;

    if (!isfinite(exchange_mm)) {
        log_err("Non-finite head-based groundwater exchange at layer %zu.",
                lindex);
    }

    return limit_downward_exchange(
        soil_con, lindex, liquid_moist_mm, ice_moist_mm,
        max_drain_fraction, exchange_mm);
}

/******************************************************************************
 * @brief Bound head-based exchange by unsaturated-flow limits.
 *
 * exchange_mm is the amount from calc_groundwater_exchange_head (mm per
 * runoff substep, positive downward). Two limits from the bottom-layer soil
 * apply. Both use VIC's Brooks-Corey conductivity,
 *
 *     K = Ksat Se^expt,  Se = (liquid - resid) / (max_moist - resid),
 *
 * which in terms of pressure head is K = Ksat (psi_b / psi)^n with
 * n = 2 expt / (expt - 3) and psi_b the bubbling pressure.
 *
 * Upward: a water table D metres below the hydraulic reference cannot
 * supply more than the steady capillary rise to a dry soil (Gardner, 1958):
 *
 *     q_up_max = A_n Ksat (psi_b / D)^n,  A_n = ((pi / n) / sin(pi / n))^n
 *
 * No upward bound applies when the water table is at or above the
 * reference; the saturated-soil rule handles a full column.
 *
 * Downward: the bottom layer cannot drain faster than under a unit
 * hydraulic gradient, Ksat Se^expt.
 *
 * Returns the bounded amount (mm per runoff substep, positive downward).
 *****************************************************************************/
double
bound_groundwater_exchange_head(const soil_con_struct *soil_con,
                                size_t                 lindex,
                                double                 liquid_moist_mm,
                                double                 hydraulic_reference_depth_m,
                                double                 groundwater_head_m,
                                size_t                 runoff_steps_per_day,
                                double                 exchange_mm)
{
    const double eps = 1.e-12;
    double       ksat_mm_day;
    double       expt;
    double       n;
    double       a_n;
    double       depth_below_reference_m;
    double       effective_saturation;
    double       limit_mm;

    if (soil_con == NULL || lindex >= MAX_LAYERS ||
        runoff_steps_per_day == 0 || !isfinite(exchange_mm) ||
        !isfinite(liquid_moist_mm) ||
        !isfinite(hydraulic_reference_depth_m) ||
        !isfinite(groundwater_head_m) ||
        !isfinite(soil_con->Ksat[lindex]) || soil_con->Ksat[lindex] < 0.0 ||
        !(soil_con->expt[lindex] > 3.0) ||
        !(soil_con->bubble[lindex] > 0.0) ||
        !(soil_con->max_moist[lindex] > soil_con->resid_moist[lindex])) {
        log_err("Invalid exchange-bound inputs at layer %zu.", lindex);
    }

    ksat_mm_day = soil_con->Ksat[lindex];
    expt = soil_con->expt[lindex];

    if (exchange_mm > 0.0) {
        effective_saturation =
            (liquid_moist_mm - soil_con->resid_moist[lindex]) /
            (soil_con->max_moist[lindex] - soil_con->resid_moist[lindex]);
        effective_saturation = fmax(0.0, fmin(1.0, effective_saturation));
        limit_mm = ksat_mm_day * pow(effective_saturation, expt) /
                   (double) runoff_steps_per_day;
        return fmin(exchange_mm, limit_mm);
    }

    if (exchange_mm < 0.0) {
        depth_below_reference_m =
            -groundwater_head_m - hydraulic_reference_depth_m;
        if (depth_below_reference_m <= eps) {
            return exchange_mm;
        }
        n = 2.0 * expt / (expt - 3.0);
        a_n = pow((CONST_PI / n) / sin(CONST_PI / n), n);
        limit_mm = a_n * ksat_mm_day *
                   pow(0.01 * soil_con->bubble[lindex] /
                       depth_below_reference_m, n) /
                   (double) runoff_steps_per_day;
        return fmax(exchange_mm, -limit_mm);
    }

    return exchange_mm;
}

/******************************************************************************
 * @brief Limit groundwater supply to a soil column that is full.
 *
 * requested_mm is the upward amount from calc_groundwater_exchange_head
 * (positive, mm per runoff substep). Water first fills the pore space still
 * available in all soil layers, at the requested rate. Ice counts against
 * pore space. After the column is full, the top of the column is treated as
 * an unponded surface at atmospheric pressure: more water leaves the soil
 * only when the groundwater head is above land surface, through the
 * interface resistance and the saturated layer resistances in series:
 *
 *     R = exchange_length / K_interface + sum(depth_i / Ksat_i)
 *     seepage = head_above_land / (R * steps_per_day)
 *
 * Only the part of the substep left after filling transmits seepage, and the
 * requested amount still bounds the total. With the water table at or below
 * land surface and the column full, the accepted amount is the pore space
 * that was available. Depths are in metres, conductivities in mm/day and
 * amounts in mm. Returns the accepted upward amount (mm, nonnegative).
 *****************************************************************************/
double
calc_groundwater_saturated_return(const soil_con_struct *soil_con,
                                  size_t                 nlayers,
                                  const double          *liquid_mm,
                                  const double          *ice_mm,
                                  double                 requested_mm,
                                  double                 head_above_land_m,
                                  double                 exchange_length_m,
                                  double                 interface_ksat_mm_day,
                                  size_t                 runoff_steps_per_day)
{
    double deficit_mm = 0.0;
    double resistance;
    double seepage_mm;
    size_t k;

    if (soil_con == NULL || liquid_mm == NULL || ice_mm == NULL ||
        nlayers == 0 || nlayers > MAX_LAYERS || runoff_steps_per_day == 0 ||
        !isfinite(requested_mm) || requested_mm < 0.0 ||
        !isfinite(head_above_land_m) || !isfinite(exchange_length_m) ||
        exchange_length_m <= 0.0 || !isfinite(interface_ksat_mm_day)) {
        log_err("Invalid saturated-return inputs.");
    }

    for (k = 0; k < nlayers; ++k) {
        deficit_mm += soil_con->max_moist[k] - liquid_mm[k] - ice_mm[k];
    }
    deficit_mm = fmax(0.0, deficit_mm);
    if (requested_mm <= deficit_mm) {
        return requested_mm;
    }
    if (head_above_land_m <= 0.0 || interface_ksat_mm_day <= 0.0) {
        return deficit_mm;
    }

    resistance = exchange_length_m / interface_ksat_mm_day;
    for (k = 0; k < nlayers; ++k) {
        if (soil_con->Ksat[k] <= 0.0) {
            return deficit_mm;
        }
        resistance += soil_con->depth[k] / soil_con->Ksat[k];
    }
    seepage_mm = head_above_land_m / (resistance * runoff_steps_per_day);
    return deficit_mm +
           (1.0 - deficit_mm / requested_mm) * fmin(seepage_mm, requested_mm);
}
