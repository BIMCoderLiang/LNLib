#include "gtest/gtest.h"
#include <cmath>
#include "BezierCurve.h"
#include "BsplineSurface.h"
#include "NurbsCurve.h"
#include "NurbsSurface.h"
#include "NurbsVolume.h"
#include "UV.h"
#include "UVW.h"
#include "XYZ.h"
#include "XYZW.h"

using namespace LNLib;

TEST(Test_BugFixes, WeightModification)
{
	LN_NurbsCurve curve;
	curve.Degree = 2;
	curve.KnotVector = { 0,0,0,1,1,1 };
	curve.ControlPoints = { XYZW(XYZ(0, 0, 0), 1), XYZW(XYZ(1, 1, 0), 1), XYZW(XYZ(2, 0, 0), 1) };
	LN_NurbsCurve result;
	NurbsCurve::WeightModification(curve, 0.5, 1, 0.1, result);
	XYZ before = NurbsCurve::GetPointOnCurve(curve, 0.5);
	XYZ after = NurbsCurve::GetPointOnCurve(result, 0.5);
	EXPECT_TRUE(MathUtils::IsAlmostEqualTo(before.Distance(after), 0.1));
}
