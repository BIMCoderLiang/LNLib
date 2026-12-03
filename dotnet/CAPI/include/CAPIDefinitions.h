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
 * Export/import macro for the LNLib C API (LNLibCApi.dll / libLNLibCApi.so).
 *
 * This deliberately does NOT reuse LNLIB_EXPORT. A translation unit of this
 * library both *defines* the C API and *consumes* the LNLib shared library at
 * the same time: it includes LNLib's own headers (XYZ.h, NurbsCurve.h, ...).
 * LNLIB_EXPORT is keyed off LNLIB_HOME, so defining LNLIB_HOME here to export
 * the C functions also flipped every LNLib class to __declspec(dllexport),
 * which is wrong (they live in the LNLib DLL and must be dllimport).
 * MSVC reported that as C4251/C4273 warnings on every translation unit.
 *
 * The build system defines LNLIB_CAPI_BUILD (PRIVATE) for this target only.
 */

#if defined(_WIN32) || defined(_WIN64)
    #if defined(LNLIB_CAPI_BUILD)
        #define LNLIB_CAPI_EXPORT __declspec(dllexport)
    #else
        #define LNLIB_CAPI_EXPORT __declspec(dllimport)
    #endif
#elif defined(__GNUC__) || defined(__clang__)
    #define LNLIB_CAPI_EXPORT __attribute__((visibility("default")))
#else
    #define LNLIB_CAPI_EXPORT
#endif
