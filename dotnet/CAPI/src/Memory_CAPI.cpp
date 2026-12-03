/*
 * Author:
 * 2025/11/26 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "Memory_CAPI.h"

#include <cstddef>
#include <limits>
#include <new>

// NOTE: operator new[] / operator delete[] (the global, non-typed forms) are
// used instead of `new double[n]` / `delete[] p` so that a single deallocator
// can serve buffers of any element type without a type tag. Casting an array
// allocated as `new double[n]` to `void*` and releasing it with
// `delete[] static_cast<char*>(p)` would be undefined behaviour; going through
// the untyped global operators avoids that entirely.

void* LNLIB_alloc(size_t count, size_t element_size)
{
    if (count == 0 || element_size == 0) {
        return nullptr;
    }
    if (count > (std::numeric_limits<size_t>::max)() / element_size) {
        return nullptr;
    }
    return ::operator new[](count * element_size, std::nothrow);
}

void LNLIB_free(void* ptr)
{
    // operator delete[] on a null pointer is a no-op, so no null check needed.
    ::operator delete[](ptr);
}
