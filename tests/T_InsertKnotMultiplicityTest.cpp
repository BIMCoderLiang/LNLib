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

TEST(Test_BugFixes, InsertKnotMultiplicity)
{
	LN_NurbsCurve curve;
	curve.Degree = 3;
	curve.KnotVector = { 0,0,0,0,1,1,1,1 };
	curve.ControlPoints = { XYZW(XYZ(0, 0, 0), 1), XYZW(XYZ(1, 2, 0), 1), XYZW(XYZ(3, 2, 0), 1), XYZW(XYZ(4, 0, 0), 1) };
	LN_NurbsCurve result;
	EXPECT_EQ(NurbsCurve::InsertKnot(curve, 0.5, 10, result), 4);
	EXPECT_EQ(result.KnotVector.size(), 12u);
	EXPECT_EQ(result.ControlPoints.size(), 8u);
	for (int i = 0; i <= 20; i++)
	{
		double t = static_cast<double>(i) / 20.0;
		EXPECT_TRUE(NurbsCurve::GetPointOnCurve(curve, t).IsAlmostEqualTo(NurbsCurve::GetPointOnCurve(result, t)));
	}
}
