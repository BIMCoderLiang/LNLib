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
    /// Helpers for the buffers that the native library allocates on the caller's
    /// behalf (the <c>out IntPtr</c> outputs of the polynomial and non-uniform
    /// scaling functions).
    /// </summary>
    /// <remarks>
    /// Those buffers are allocated with the C++ <c>operator new[]</c>, so they
    /// must be released by the library's own deallocator. <see cref="Marshal.FreeHGlobal"/>
    /// and <see cref="Marshal.FreeCoTaskMem"/> are the wrong heaps and will corrupt
    /// memory; always use <see cref="Free"/>.
    /// </remarks>
    public static partial class LNLibMemory
    {
        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_alloc")]
        private static extern IntPtr NativeAlloc(UIntPtr count, UIntPtr element_size);

        [DllImport(LNLIB_CAPI_DLL, CallingConvention = CallingConvention.Cdecl, EntryPoint = "LNLIB_free")]
        private static extern void NativeFree(IntPtr ptr);

        /// <summary>Releases a buffer previously returned by the native API.</summary>
        /// <param name="ptr">Buffer to release; <see cref="IntPtr.Zero"/> is ignored.</param>
        public static void Free(IntPtr ptr)
        {
            if (ptr != IntPtr.Zero)
            {
                NativeFree(ptr);
            }
        }

        /// <summary>Allocates a native buffer with the library's allocator.</summary>
        /// <returns>The buffer, or <see cref="IntPtr.Zero"/> if the request was empty or too large.</returns>
        public static IntPtr Alloc(ulong count, ulong elementSize)
        {
            return NativeAlloc(new UIntPtr(count), new UIntPtr(elementSize));
        }

        /// <summary>Copies a native buffer into a managed array and releases it.</summary>
        public static T[] CopyAndFree<T>(IntPtr ptr, int count) where T : struct
        {
            if (ptr == IntPtr.Zero || count <= 0)
            {
                return Array.Empty<T>();
            }
            try
            {
                var result = new T[count];
                var size = Marshal.SizeOf<T>();
                for (int i = 0; i < count; i++)
                {
                    result[i] = Marshal.PtrToStructure<T>(IntPtr.Add(ptr, i * size));
                }
                return result;
            }
            finally
            {
                Free(ptr);
            }
        }
    }
}
