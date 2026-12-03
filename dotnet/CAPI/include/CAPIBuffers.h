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

/*
 * C++-only helpers shared by the C API implementation files.
 *
 * Out-parameter convention used throughout this C API:
 *
 *     int LNLIB_xxx(..., T* out, int capacity)
 *
 * The return value is always the number of elements the result *needs*.
 * Elements are written only when `out` is non-null and `capacity` is at least
 * that number; a too-small buffer is left untouched rather than partially
 * filled, because a half-filled array cannot be interpreted by the caller.
 * Passing (nullptr, 0) therefore acts as a size query:
 *
 *     int n = LNLIB_xxx(..., nullptr, 0);
 *     std::vector<T> buf(n);
 *     LNLIB_xxx(..., buf.data(), n);
 *
 * Callers that pass a real buffer can detect truncation with
 * `required > capacity`.
 */

#include <cstddef>
#include <vector>

namespace lncapi
{

// Copies src into out, converting each element with `convert`.
template <typename TDst, typename TSrc, typename TConvert>
inline int copy_out(const std::vector<TSrc>& src, TDst* out, int capacity, TConvert convert)
{
    const int required = static_cast<int>(src.size());
    if (out != nullptr && capacity >= required) {
        for (int i = 0; i < required; ++i) {
            out[i] = convert(src[static_cast<std::size_t>(i)]);
        }
    }
    return required;
}

// Copies src into out when the element types match.
template <typename T>
inline int copy_out(const std::vector<T>& src, T* out, int capacity)
{
    const int required = static_cast<int>(src.size());
    if (out != nullptr && capacity >= required) {
        for (int i = 0; i < required; ++i) {
            out[i] = src[static_cast<std::size_t>(i)];
        }
    }
    return required;
}

} // namespace lncapi
