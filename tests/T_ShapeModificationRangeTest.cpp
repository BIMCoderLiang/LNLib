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

TEST(Test_BugFixes, FlatteningAndBending)
{
	LN_NurbsCurve curve;
	curve.Degree = 3;
	curve.KnotVector = { 0,0,0,0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1,1,1 };
	curve.ControlPoints = {
		XYZW(XYZ(-10,2,0),1), XYZW(XYZ(-8,1,0),1), XYZW(XYZ(-6,0,0),1), XYZW(XYZ(-4,-1,0),1),
		XYZW(XYZ(-2,-2,0),1), XYZW(XYZ(-1,-1,0),1), XYZW(XYZ(0,0,0),1), XYZW(XYZ(1,2,0),1),
		XYZW(XYZ(2,3,0),1), XYZW(XYZ(4,4,0),1), XYZW(XYZ(6,8,0),1), XYZW(XYZ(7,9,0),1),
		XYZW(XYZ(8,10,0),1)
	};

	LN_NurbsCurve flat;
	EXPECT_TRUE(NurbsCurve::Flattening(curve, XYZ(-10, 20, 0), XYZ(10, 20, 0), 0, 1, flat));
	for (int i = 0; i < static_cast<int>(flat.ControlPoints.size()); i++)
	{
		EXPECT_TRUE(MathUtils::IsAlmostEqualTo(flat.ControlPoints[i].ToXYZ(true).GetY(), 20.0));
	}

	LN_NurbsCurve bent;
	NurbsCurve::Bending(curve, 0, 1, XYZ(0, 50, 0), 10, 1.5, bent);
	EXPECT_FALSE(bent.ControlPoints.front().IsAlmostEqualTo(curve.ControlPoints.front()));
	EXPECT_FALSE(bent.ControlPoints.back().IsAlmostEqualTo(curve.ControlPoints.back()));
	for (int i = 0; i < static_cast<int>(bent.ControlPoints.size()); i++)
	{
		EXPECT_FALSE(bent.ControlPoints[i].IsAlmostEqualTo(curve.ControlPoints[i]));
	}
}
