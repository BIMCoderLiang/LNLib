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
    /// Knot vector utilities.
    /// </summary>
    /// <remarks>
    /// Where a method returns an array it also takes a <c>capacity</c> argument
    /// and returns the number of elements the result needs. Pass
    /// <c>array.Length</c> as the capacity: if it is smaller than the required
    /// count the array is left untouched (never partially filled), and the
    /// return value tells you how much room to allocate. Passing a zero-length
    /// array queries the size without writing anything.
    /// </remarks>
    public static partial class LNLibKnotVectorUtils
    {
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_KV_get_continuity")]
        public static extern int GetContinuity(
        int degree,
        [In] double[] knot_vector,
        int knot_vector_count,
        double knot);

        /// <summary>
        /// Rescales <paramref name="knot_vector"/> into [min, max].
        /// <paramref name="result"/> must hold <paramref name="knot_vector_count"/> values.
        /// </summary>
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_KV_rescale")]
        public static extern void Rescale(
            [In] double[] knot_vector,
            int knot_vector_count,
            double min,
            double max,
            [Out] double[] result);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_KV_is_uniform")]
        public static extern int IsUniform(
            [In] double[] knot_vector,
            int knot_vector_count);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_KV_get_knot_multiplicity_map")]
        public static extern int GetKnotMultiplicityMap(
            [In] double[] knot_vector,
            int knot_vector_count,
            [Out] double[] out_keys,
            [Out] int[] out_values,
            int capacity);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_KV_get_internal_knot_multiplicity_map")]
        public static extern int GetInternalKnotMultiplicityMap(
            [In] double[] knot_vector,
            int knot_vector_count,
            [Out] double[] out_keys,
            [Out] int[] out_values,
            int capacity);
    }
}
