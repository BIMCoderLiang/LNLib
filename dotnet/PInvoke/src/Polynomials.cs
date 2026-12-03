/*
 * Author:
 * 2025/11/30 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

using System;
using System.Runtime.InteropServices;
using static LNLibSharp.LNLibDefinitions;

namespace LNLibSharp
{
    /// <summary>
    /// Polynomial and basis function evaluation.
    /// </summary>
    /// <remarks>
    /// Two output styles are used. Methods taking a <c>capacity</c> argument
    /// write into a caller-provided array and return the required element count
    /// (a too-small array is left untouched). Methods returning
    /// <c>out IntPtr</c> allocate a native buffer that the caller owns and must
    /// release with <see cref="LNLibMemory.Free"/>; on failure those pointers
    /// are <see cref="System.IntPtr.Zero"/> and the sizes are 0.
    /// </remarks>
    public static partial class LNLibPolynomials
    {
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_horner")]
        public static extern double Horner(
        int degree,
        [In] double[] coefficients,
        int coeff_count,
        double param_t);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_bernstein")]
        public static extern double Bernstein(
            int index,
            int degree,
            double param_t);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_all_bernstein")]
        public static extern int AllBernstein(
            int degree,
            double param_t,
            [Out] double[] out_array,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_horner_uv")]
        public static extern void HornerUV(
            int degree_u,
            int degree_v,
            [In] double[] coefficients,
            UV uv,
            [Out] double[] out_horner);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_get_knot_multiplicity")]
        public static extern int GetKnotMultiplicity(
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_get_knot_span_index")]
        public static extern int GetKnotSpanIndex(
            int degree,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_basis_functions")]
        public static extern int BasisFunctions(
            int span_index,
            int degree,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t,
            [Out] double[] out_basis_functions,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_basis_functions_derivatives")]
        public static extern void BasisFunctionsDerivatives(
            int span_index,
            int degree,
            int derivative,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t,
            out IntPtr out_derivatives,
            out int out_rows,
            out int out_cols);

        /// <summary>
        /// First order basis function derivatives, laid out row-major as
        /// [2][degree + 1].
        /// </summary>
        /// <returns>The required element count, 2 * (degree + 1).</returns>
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_basis_functions_first_derivative")]
        public static extern int BasisFunctionsFirstDerivative(
            int span_index,
            int degree,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t,
            [Out] double[] out_derivatives,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_one_basis_function")]
        public static extern double OneBasisFunction(
            int span_index,
            int degree,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_one_basis_function_derivative")]
        public static extern void OneBasisFunctionDerivative(
            int span_index,
            int degree,
            int derivative,
            [In] double[] knot_vector,
            int knot_vector_count,
            double param_t,
            out IntPtr out_derivatives,
            out int out_size);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_all_basis_functions")]
        public static extern void AllBasisFunctions(
            int span_index,
            int degree,
            [In] double[] knot_vector,
            int knot_vector_count,
            double knot,
            out IntPtr out_basis_functions,
            out int out_rows,
            out int out_cols);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_bezier_to_power_matrix")]
        public static extern void BezierToPowerMatrix(
            int degree,
            out IntPtr out_matrix,
            out int out_rows,
            out int out_cols);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_POLY_power_to_bezier_matrix")]
        public static extern void PowerToBezierMatrix(
            int degree,
            [In] double[] matrix,
            out IntPtr out_matrix,
            out int out_rows,
            out int out_cols);
    }
}