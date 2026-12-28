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

TEST(Test_BugFixes, RationalQuadraticArc)
{
	XYZW p0(XYZ(0, 0, 0), 2);
	XYZW p1(XYZ(1, 1, 0), 2);
	XYZW p2(XYZ(2, 0, 0), 1);
	XYZ point = BezierCurve::GetPointOnQuadraticArc(p0, p1, p2, 0.5);
	EXPECT_TRUE(point.IsAlmostEqualTo(XYZ(6.0 / 7, 4.0 / 7, 0)));
	EXPECT_TRUE(BezierCurve::GetPointOnQuadraticArc(p0, p1, p2, 0.0).IsAlmostEqualTo(XYZ(0, 0, 0)));
	EXPECT_TRUE(BezierCurve::GetPointOnQuadraticArc(p0, p1, p2, 1.0).IsAlmostEqualTo(XYZ(2, 0, 0)));
}
