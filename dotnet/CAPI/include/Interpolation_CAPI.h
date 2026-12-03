/*
 * Author:
 * 2025/12/07 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#pragma once
#include "CAPIDefinitions.h"
#include "XYZ_CAPI.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Out-parameter convention: (T* out, int capacity) returning the required
 * element count; a too-small buffer is left untouched. See NurbsCurve_CAPI.h.
 */

LNLIB_CAPI_EXPORT double LNLIB_INTERPOLATION_get_total_chord_length(
        XYZ_C* through_points,
        int through_points_count
);

LNLIB_CAPI_EXPORT int     LNLIB_INTERPOLATION_get_chord_parameterization(
    XYZ_C* through_points,
    int through_points_count,
    double* out_params,
    int capacity
);

LNLIB_CAPI_EXPORT double  LNLIB_INTERPOLATION_get_centripetal_length(
    XYZ_C* through_points,
    int through_points_count);

LNLIB_CAPI_EXPORT int     LNLIB_INTERPOLATION_get_centripetal_parameterization(
    XYZ_C* through_points,
    int through_points_count,
    double* out_params,
    int capacity
);

LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_average_knot_vector(
    int degree,
    double* params,
    int params_count,
    double* out_knot_vector,
    int capacity
);

// Both buffers are exactly rows and cols long respectively; returns 1 on
// success and 0 on failure or when either buffer is too small.
LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_get_surface_mesh_parameterization(
    XYZ_C* through_points,
    int rows,
    int cols,
    double* params_u,
    int params_u_capacity,
    double* params_v,
    int params_v_capacity);

LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_compute_tangent_by_three_points(
    XYZ_C* through_points,
    int through_points_count,
    XYZ_C* out_tangents,
    int capacity
);


// Returns the required tangent count; 0 signals that the computation failed.
LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_compute_tangent_by_five_points(
    XYZ_C* through_points,
    int through_points_count,
    XYZ_C* out_tangents,
    int capacity
);


LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_computer_weight_for_rational_quadratic_interpolation(
    XYZ_C start_point,
    XYZ_C middle_control_point,
    XYZ_C end_point,
    double* out_weight
);

LNLIB_CAPI_EXPORT int LNLIB_INTERPOLATION_compute_knot_vector(
    int degree,
    int control_points_count,
    double* params,
    int params_count,
    double* out_knot_vector,
    int capacity
);


#ifdef __cplusplus
}
#endif
