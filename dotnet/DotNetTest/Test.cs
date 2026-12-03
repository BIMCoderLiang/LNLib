/*
 * Author:
 * 2026/01/17 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

using LNLibSharp;
using System;
using System.Reflection;
using System.Runtime.InteropServices;

// ---------------------------------------------------------------------------
// Binding self-check.
//
// Covers the two classes of defect the C# compiler cannot catch, both of which
// really shipped in this repository:
//
//   1. a DllImport entry point the native library does not export
//      (LNLIB_XYZreate, LNLIB_XYZross_product, LNLIB_UVreate, ...);
//   2. a native view that is silently overwritten by a later call
//      (LN_NurbsCurve_C used to borrow a single per-thread buffer, so holding
//      two curves at once, or getting two outputs from one call, gave garbage).
//
// Exits with a non-zero code if any check fails.
// ---------------------------------------------------------------------------

int failures = 0;

void Fail(string message)
{
    failures++;
    Console.Error.WriteLine("  FAIL " + message);
}

void Expect(string what, double actual, double expected, double tolerance = 1e-9)
{
    if (double.IsNaN(actual) || Math.Abs(actual - expected) > tolerance)
    {
        Fail($"{what}: expected {expected}, got {actual}");
    }
    else
    {
        Console.WriteLine($"  ok   {what} = {actual}");
    }
}

// --- 1. every declared entry point must exist in the native library ---------
var declared = new System.Collections.Generic.List<(string Entry, string Owner)>();
foreach (Type type in typeof(LNLibNurbsCurve).Assembly.GetTypes())
{
    foreach (MethodInfo method in type.GetMethods(BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Static))
    {
        if (!method.Attributes.HasFlag(MethodAttributes.PinvokeImpl))
        {
            continue;
        }

        DllImportAttribute import = method.GetCustomAttribute<DllImportAttribute>();
        if (import == null || string.IsNullOrEmpty(import.EntryPoint))
        {
            continue;
        }

        declared.Add((import.EntryPoint, type.Name + "." + method.Name));
    }
}

if (declared.Count == 0)
{
    Fail("reflection found no DllImport declarations at all");
}

if (!NativeLibrary.TryLoad("LNLibCApi.dll", out IntPtr nativeLibrary))
{
    Console.Error.WriteLine("  FAIL could not load LNLibCApi.dll (check the DLL search path)");
    return 1;
}

try
{
    foreach ((string entry, string owner) in declared)
    {
        if (!NativeLibrary.TryGetExport(nativeLibrary, entry, out _))
        {
            Fail($"missing native export '{entry}' (declared by {owner})");
        }
    }
}
finally
{
    NativeLibrary.Free(nativeLibrary);
}
Console.WriteLine($"  checked {declared.Count} entry points against LNLibCApi.dll");

// --- 2. the basic entry points that used to be misspelled -------------------
XYZ origin = LNLibXYZ.Create(0, 0, 0);
XYZ ex = LNLibXYZ.Create(1, 0, 0);
XYZ ey = LNLibXYZ.Create(0, 1, 0);

Expect("CrossProduct(ex, ey).z", LNLibXYZ.CrossProduct(ex, ey).z, 1.0);
Expect("DotProduct(ex, CreateRandomOrthogonal(ex))",
    LNLibXYZ.DotProduct(ex, LNLibXYZ.CreateRandomOrthogonal(ex)), 0.0);

// --- 3. two curves must be able to stay alive at the same time --------------
LN_NurbsCurve lineOne = LNLibNurbsCurve.CreateLine(origin, ex);
LN_NurbsCurve lineTwo = LNLibNurbsCurve.CreateLine(origin, LNLibXYZ.Create(2, 0, 0));
Expect("first of two held curves, t=1", LNLibNurbsCurve.GetPointOnCurve(lineOne, 1.0).x, 1.0);

// --- 4. a call with two curve outputs must not alias them ------------------
LN_NurbsCurve line = LNLibNurbsCurve.CreateLine(origin, LNLibXYZ.Create(10, 0, 0));
if (LNLibNurbsCurve.SplitAt(line, 0.5, out LN_NurbsCurve leftPart, out LN_NurbsCurve rightPart) == 0)
{
    Fail("SplitAt returned 0");
}
Expect("split: left part start", LNLibNurbsCurve.GetPointOnCurve(leftPart, 0.0).x, 0.0);
Expect("split: right part end", LNLibNurbsCurve.GetPointOnCurve(rightPart, 1.0).x, 10.0);

// --- 5. capacity-aware tessellation: query first, then fill ----------------
int required = LNLibNurbsCurve.Tessellate(line, Array.Empty<XYZ>(), 0);
if (required <= 0)
{
    Fail($"Tessellate size query returned {required}");
}

XYZ[] points = new XYZ[required];
int written = LNLibNurbsCurve.Tessellate(line, points, points.Length);
Expect("tessellation count", written, required);
if (written > 0)
{
    Expect("tessellation start", points[0].x, 0.0);
    Expect("tessellation end", points[written - 1].x, 10.0);
}

// A buffer that is smaller than the result must report the requirement instead
// of being overrun. (The pre-call contents cannot be observed from here: the
// marshaler zero-fills [Out] arrays, so an "unchanged" assertion would test the
// marshaler rather than the native code.)
XYZ[] tooSmall = new XYZ[1];
Expect("undersized buffer reports required count",
    LNLibNurbsCurve.Tessellate(line, tooSmall, tooSmall.Length), required);

// A buffer larger than the result must leave the tail alone. This is the real
// overrun check: the old contract wrote points.size() elements regardless of
// the buffer length.
XYZ[] padded = new XYZ[required + 2];
Expect("padded buffer reports required count",
    LNLibNurbsCurve.Tessellate(line, padded, padded.Length), required);
Expect("padded tail untouched (index required)", padded[required].x, 0.0);
Expect("padded tail untouched (index required + 1)", padded[required + 1].x, 0.0);

// --- 6. a curve struct the caller builds itself ----------------------------
XYZW[] controlPoints = new XYZW[]
{
    new XYZW { wx = 0, wy = 0, wz = 0, w = 1 },
    new XYZW { wx = 1, wy = 0, wz = 0, w = 1 }
};
double[] knots = new double[] { 0.0, 0.0, 1.0, 1.0 };

GCHandle controlPointHandle = GCHandle.Alloc(controlPoints, GCHandleType.Pinned);
GCHandle knotHandle = GCHandle.Alloc(knots, GCHandleType.Pinned);
try
{
    var callerCurve = new LN_NurbsCurve
    {
        degree = 1,
        knot_vector = knotHandle.AddrOfPinnedObject(),
        knot_count = knots.Length,
        control_points = controlPointHandle.AddrOfPinnedObject(),
        control_point_count = controlPoints.Length
    };

    int callerCurveCount = LNLibNurbsCurve.Tessellate(callerCurve, Array.Empty<XYZ>(), 0);
    XYZ[] callerPoints = new XYZ[callerCurveCount];
    LNLibNurbsCurve.Tessellate(callerCurve, callerPoints, callerPoints.Length);
    if (callerCurveCount > 0)
    {
        Expect("caller-built curve endpoint", callerPoints[callerCurveCount - 1].x, 1.0);
    }
}
finally
{
    if (controlPointHandle.IsAllocated)
    {
        controlPointHandle.Free();
    }
    if (knotHandle.IsAllocated)
    {
        knotHandle.Free();
    }
}

Console.WriteLine();
if (failures == 0)
{
    Console.WriteLine("All binding checks passed.");
    return 0;
}

Console.Error.WriteLine($"{failures} binding check(s) failed.");
return 1;
