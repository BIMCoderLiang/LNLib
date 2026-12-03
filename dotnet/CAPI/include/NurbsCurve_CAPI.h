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
 #include "XYZ_CAPI.h"
 #include "XYZW_CAPI.h"
 #include "LNObject.h"
 #include "Matrix4d_CAPI.h"
 #include "LNEnums_CAPI.h"
 #include "LNObject_CAPI.h"

#ifdef __cplusplus
extern "C" {
#endif

    /*
     * Out-parameter convention
     * -----------------------
     * Functions that return a variable-length array take (T* out, int capacity)
     * and return the number of elements the result needs. Elements are written
     * only when `out` is non-null and `capacity` is large enough; a too-small
     * buffer is left untouched instead of being partially filled, so a caller
     * can never end up reading a half-written array. Passing (NULL, 0) is a
     * size query. Truncation is detected with `required > capacity`.
     *
     * Functions returning LN_NurbsCurve_C hand back a *view* whose pointers
     * belong to a per-thread slot pool (see ToCAPI below); the view stays valid
     * until that many further curves have been returned on the same thread.
     */

    typedef struct {
        int degree;
        const double* knot_vector;
        int knot_vector_count;
        const XYZW_C* control_points;
        int control_point_count;
    } LN_NurbsCurve_C;

    LNLIB_CAPI_EXPORT XYZ_C LNLIB_NURBSCUR_get_point_on_curve(LN_NurbsCurve_C curve, double param_t);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_compute_rational_curve_derivatives(
        LN_NurbsCurve_C curve,
        int derivative_order,
        double param_t,
        XYZ_C* out_derivatives,
        int capacity);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_can_compute_derivative(LN_NurbsCurve_C curve, double param_t);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_curvature(LN_NurbsCurve_C curve, double param_t);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_torsion(LN_NurbsCurve_C curve, double param_t);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_insert_knot(
        LN_NurbsCurve_C curve,
        double knot,
        int times,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT XYZ_C LNLIB_NURBSCUR_get_point_on_curve_by_corner_cut(LN_NurbsCurve_C curve, double param_t);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_refine_knot_vector(
        LN_NurbsCurve_C curve,
        const double* insert_knots,
        int insert_count,
        LN_NurbsCurve_C* out_curve);
    // Returns the total number of Bezier segments (which may exceed
    // max_segments); out_segments is filled only when it can hold them all.
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_decompose_to_beziers(
        LN_NurbsCurve_C curve,
        LN_NurbsCurve_C* out_segments,
        int max_segments);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_remove_knot(
        LN_NurbsCurve_C curve,
        double knot,
        int times,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_remove_excessive_knots(
        LN_NurbsCurve_C curve,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_elevate_degree(
        LN_NurbsCurve_C curve,
        int times,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_reduce_degree(
        LN_NurbsCurve_C curve,
        LN_NurbsCurve_C* out_curve);
    // out_points and out_knots must both hold `capacity` elements; the same
    // count is used for both because tessellation produces one knot per point.
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_equally_tessellate(
        LN_NurbsCurve_C curve,
        XYZ_C* out_points,
        double* out_knots,
        int capacity);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_is_closed(LN_NurbsCurve_C curve);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_get_param_on_curve(LN_NurbsCurve_C curve, XYZ_C given_point);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_create_transformed(
        LN_NurbsCurve_C curve,
        Matrix4d_C matrix,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_reparametrize(
        LN_NurbsCurve_C curve,
        double min_val,
        double max_val,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_reparametrize_linear_rational(
        LN_NurbsCurve_C curve,
        double alpha, double beta,
        double gamma, double delta,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_reverse(LN_NurbsCurve_C curve, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_split_at(
        LN_NurbsCurve_C curve,
        double param_t,
        LN_NurbsCurve_C* out_left,
        LN_NurbsCurve_C* out_right);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_extract(
        LN_NurbsCurve_C curve,
        double start_param,
        double end_param,
        LN_NurbsCurve_C* out_extract);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_merge(LN_NurbsCurve_C left, LN_NurbsCurve_C right, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_offset(LN_NurbsCurve_C curve, double offset, LNLIB_ENUMS_OffsetType_C type, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT LN_NurbsCurve_C LNLIB_NURBSCUR_create_line(XYZ_C start, XYZ_C end);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_create_cubic_hermite(
        const XYZ_C* through_points,
        int through_points_count,
        const XYZ_C* tangents,
        int tangents_count,
        LN_NurbsCurve_C* out_curve
    );
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_create_arc(
        XYZ_C center, XYZ_C x_axis, XYZ_C y_axis,
        double start_rad, double end_rad,
        double x_radius, double y_radius,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_create_one_conic_arc(XYZ_C start, XYZ_C start_tangent, XYZ_C end, XYZ_C end_tangent, XYZ_C point_on_conic, XYZ_C* out_project_point, double* out_project_point_weight);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_split_arc(XYZ_C start, XYZ_C project_point, double project_point_weight, XYZ_C end, XYZ_C* out_insert_point_at_start_side, XYZ_C* out_split_point, XYZ_C* out_insert_point_at_end_side, double* out_insert_weight);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_create_open_conic(
        XYZ_C start, XYZ_C start_tangent,
        XYZ_C end, XYZ_C end_tangent,
        XYZ_C point_on_conic,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_global_interpolation(
        int degree,
        const XYZ_C* points,
        int point_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_global_interpolation_with_tangents(
        int degree,
        const XYZ_C* points,
        const XYZ_C* tangents,
        double tangent_factor,
        int point_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_cubic_local_interpolation(
        const XYZ_C* points,
        int point_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_least_squares_approximation(
        int degree,
        const XYZ_C* points,
        int point_count,
        int control_point_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_weighted_constrained_least_squares(
        int degree,
        const XYZ_C* points,
        int point_count,
        const double* point_weights,
        const XYZ_C* tangents,
        const int* tangent_indices,
        const double* tangent_weights,
        int tangent_count,
        int control_point_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_computer_remove_knot_error_bound(LN_NurbsCurve_C curve, int removal_index);
    // Returns the number of errors the result needs (== params_count);
    // `out_errors` is written only when errors_capacity is large enough.
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_remove_knots_by_given_bound(LN_NurbsCurve_C curve, const double* params, int params_count, double maxError, double* out_errors, int errors_capacity, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_global_approximation_by_error_bound(
        int degree,
        const XYZ_C* points,
        int point_count,
        double max_error,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_fit_with_conic(const XYZ_C* through_points, int through_points_count, int start_point_index, int end_point_index, XYZ_C start_tangent, XYZ_C end_tangent, double max_error, XYZW_C* middle_control_points, int* out_size);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_fit_with_cubic(
        const XYZ_C* through_points,
        int through_points_count,
        int start_point_index,
        int end_point_index,
        const XYZ_C start_tangent,
        const XYZ_C end_tangent,
        double max_error,
        XYZW_C* middle_control_points,
        int* out_size);
    LNLIB_CAPI_EXPORT XYZ_C LNLIB_NURBSCUR_normal(LN_NurbsCurve_C curve, LNLIB_ENUMS_CurveNormal_C normal_type, double param_t);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_project_normal(LN_NurbsCurve_C curve, XYZ_C* out_normals, int capacity);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_control_point_reposition(
        LN_NurbsCurve_C curve,
        double param_t,
        int move_index,
        XYZ_C move_direction,
        double move_distance,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_weight_modification(
        LN_NurbsCurve_C curve,
        double param_t,
        int move_index,
        double move_distance,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_neighbor_weights_modification(
        LN_NurbsCurve_C curve,
        double param_t,
        int move_index,
        double move_distance,
        double scale,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_warping(
        LN_NurbsCurve_C curve,
        const double* warp_shape,
        int warp_shape_count,
        double warp_distance,
        XYZ_C plane_normal,
        double start_param,
        double end_param,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_flattening(
        LN_NurbsCurve_C curve,
        XYZ_C line_start,
        XYZ_C line_end,
        double start_param,
        double end_param,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_bending(
        LN_NurbsCurve_C curve,
        double start_param,
        double end_param,
        XYZ_C bend_center,
        double radius,
        double cross_ratio,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_constraint_based_modification(
        LN_NurbsCurve_C curve,
        const double* constraint_params,
        const XYZ_C* derivative_constraints,
        const int* applied_indices,
        const int* applied_degrees,
        const int* fixed_cp_indices,
        int constraint_count,
        int fixed_count,
        LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_is_clamp(LN_NurbsCurve_C curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_to_clamp_curve(LN_NurbsCurve_C curve, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_is_periodic(LN_NurbsCurve_C curve);
    LNLIB_CAPI_EXPORT void LNLIB_NURBSCUR_to_unclamp_curve(LN_NurbsCurve_C curve, LN_NurbsCurve_C* out_curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_is_linear(LN_NurbsCurve_C curve);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_is_arc(LN_NurbsCurve_C curve, LNLIB_ArcInfo_C* out_arc_info);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_approximate_length(LN_NurbsCurve_C curve, LNLIB_ENUMS_IntegratorType_C integrator_type);
    LNLIB_CAPI_EXPORT double LNLIB_NURBSCUR_get_param_by_length(LN_NurbsCurve_C curve, double given_length, LNLIB_ENUMS_IntegratorType_C integrator_type);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_get_params_by_equal_length(
        LN_NurbsCurve_C curve,
        double segment_length,
        LNLIB_ENUMS_IntegratorType_C integrator_type,
        double* out_params,
        int capacity);
    LNLIB_CAPI_EXPORT int LNLIB_NURBSCUR_tessellate(
        LN_NurbsCurve_C curve,
        XYZ_C* out_points,
        int capacity);

#ifdef __cplusplus

}
#endif

#ifdef __cplusplus

/*
 * Notes on the two conversions below:
 *
 * FromCAPI is inline and copies into a value. It tolerates the degenerate
 * "empty" struct (all pointers null, counts zero), which is what a caller
 * gets when an out-parameter was never filled in.
 *
 * ToCAPI is NOT inline any more: it draws its storage from a per-thread pool
 * of independent slots instead of one shared buffer. With a single buffer,
 * every LN_NurbsCurve_C handed back by one call aliased the same memory, so
 * split_at returned two structs pointing at the same data (the second
 * overwrote the first) and decompose_to_beziers returned N identical views of
 * the last segment. See CurveSlotPool in NurbsCurve_CAPI.cpp.
 */
inline LNLib::LN_NurbsCurve FromCAPI(LN_NurbsCurve_C c) {
    LNLib::LN_NurbsCurve s;
    s.Degree = c.degree;
    if (c.knot_vector != nullptr && c.knot_vector_count > 0) {
        s.KnotVector.assign(c.knot_vector, c.knot_vector + c.knot_vector_count);
    }
    if (c.control_points != nullptr && c.control_point_count > 0) {
        s.ControlPoints.resize(c.control_point_count);
        for (int i = 0; i < c.control_point_count; ++i) {
            XYZW_C cp = c.control_points[i];
            s.ControlPoints[i] = LNLib::XYZW(cp.wx, cp.wy, cp.wz, cp.w);
        }
    }
    return s;
}

LN_NurbsCurve_C ToCAPI(const LNLib::LN_NurbsCurve& curve);
#endif