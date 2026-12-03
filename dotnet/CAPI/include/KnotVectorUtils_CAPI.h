/*
 * Author:
 * 2025/11/27 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#pragma once
#include "CAPIDefinitions.h"

#ifdef __cplusplus
extern "C" {
#endif

LNLIB_CAPI_EXPORT int LNLIB_KV_get_continuity(
    int degree,
    const double* knot_vector,
    int knot_vector_count,
    double knot);

// `result` must hold exactly knot_vector_count doubles (the value count is
// unchanged by rescaling); nothing is written otherwise.
LNLIB_CAPI_EXPORT void LNLIB_KV_rescale(
    const double* knot_vector,
    int knot_vector_count,
    double min,
    double max,
    double* result);

LNLIB_CAPI_EXPORT int LNLIB_KV_is_uniform(
    const double* knot_vector,
    int knot_vector_count);

// Returns the number of distinct knots. out_keys and out_values are written
// only when `capacity` can hold all of them (see NurbsCurve_CAPI.h).
LNLIB_CAPI_EXPORT int LNLIB_KV_get_knot_multiplicity_map(
    const double* knot_vector,
    int knot_vector_count,
    double* out_keys,
    int* out_values,
    int capacity);

LNLIB_CAPI_EXPORT int LNLIB_KV_get_internal_knot_multiplicity_map(
    const double* knot_vector,
    int knot_vector_count,
    double* out_keys,
    int* out_values,
    int capacity);

#ifdef __cplusplus
}
#endif
