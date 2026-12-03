/*
 * Author:
 * 2025/12/09 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

using System.Runtime.InteropServices;
using static LNLibSharp.LNLibDefinitions;

namespace LNLibSharp
{
    /// <summary>
    /// Chord/centripetal parameterization and knot vector construction.
    /// </summary>
    /// <remarks>
    /// Array-returning methods take a <c>capacity</c> argument and return the
    /// required element count; a buffer that is too small is left untouched.
    /// See <see cref="LNLibKnotVectorUtils"/> for the full convention.
    /// </remarks>
    public static partial class LNLibInterpolation
    {
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_get_total_chord_length")]
        public static extern double GetTotalChordLength(
        [In] XYZ[] through_points,
        int through_points_count);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_get_chord_parameterization")]
        public static extern int GetChordParameterization(
            [In] XYZ[] through_points,
            int through_points_count,
            [Out] double[] out_params,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_get_centripetal_length")]
        public static extern double GetCentripetalLength(
            [In] XYZ[] through_points,
            int through_points_count);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_get_centripetal_parameterization")]
        public static extern int GetCentripetalParameterization(
            [In] XYZ[] through_points,
            int through_points_count,
            [Out] double[] out_params,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_average_knot_vector")]
        public static extern int AverageKnotVector(
            int degree,
            [In] double[] parameters,
            int params_count,
            [Out] double[] out_knot_vector,
            int capacity);

        /// <summary>
        /// Computes surface mesh parameterization. <paramref name="params_u"/> must
        /// hold <paramref name="rows"/> values and <paramref name="params_v"/>
        /// <paramref name="cols"/> values.
        /// </summary>
        /// <returns>1 on success, 0 on failure or when either buffer is too small.</returns>
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_get_surface_mesh_parameterization")]
        public static extern int GetSurfaceMeshParameterization(
            [In] XYZ[] through_points,
            int rows,
            int cols,
            [Out] double[] params_u,
            int params_u_capacity,
            [Out] double[] params_v,
            int params_v_capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_compute_tangent_by_three_points")]
        public static extern int ComputeTangentByThreePoints(
            [In] XYZ[] through_points,
            int through_points_count,
            [Out] XYZ[] out_tangents,
            int capacity);

        /// <returns>The required tangent count, or 0 if the computation failed.</returns>
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_compute_tangent_by_five_points")]
        public static extern int ComputeTangentByFivePoints(
            [In] XYZ[] through_points,
            int through_points_count,
            [Out] XYZ[] out_tangents,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_computer_weight_for_rational_quadratic_interpolation")]
        public static extern int ComputerWeightForRationalQuadraticInterpolation(
            XYZ start_point,
            XYZ middle_control_point,
            XYZ end_point,
            out double out_weight);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_INTERPOLATION_compute_knot_vector")]
        public static extern int ComputeKnotVector(
            int degree,
            int control_points_count,
            [In] double[] parameters,
            int params_count,
            [Out] double[] out_knot_vector,
            int capacity);
    }
}
