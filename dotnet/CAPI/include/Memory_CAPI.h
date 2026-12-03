/*
 * Author:
 * 2025/11/26 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#pragma once
#include "CAPIDefinitions.h"

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

    /*
     * Allocation pair for buffers that the C API hands back to the caller
     * (see the LNLIB_POLY_* and LNLIB_NURBSSUR_non_uniform_scaling_query_size
     * functions). Every pointer returned through a `T**` out-parameter must be
     * released with LNLIB_free, and every pointer released with LNLIB_free must
     * have come from LNLIB_alloc.
     *
     * Do NOT free these with Marshal.FreeHGlobal / free(): they are allocated
     * with the C++ operator new[], so the matching deallocator is operator
     * delete[]. LNLIB_free is that deallocator.
     *
     * LNLIB_alloc(count, element_size) returns NULL when count or element_size
     * is zero, or when the total size overflows size_t.
     */
    LNLIB_CAPI_EXPORT void* LNLIB_alloc(size_t count, size_t element_size);
    LNLIB_CAPI_EXPORT void  LNLIB_free(void* ptr);

#ifdef __cplusplus
}
#endif
