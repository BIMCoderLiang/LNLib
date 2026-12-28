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

TEST(Test_BugFixes, RevolvedSurfaceNonUnitAxis)
{
	LN_NurbsCurve profile;
	profile.Degree = 1;
	profile.KnotVector = { 0,0,1,1 };
	profile.ControlPoints = { XYZW(XYZ(5,0,0),1), XYZW(XYZ(5,0,3),1) };
	LN_NurbsSurface surface;
	EXPECT_TRUE(NurbsSurface::CreateRevolvedSurface(XYZ(0,0,0), XYZ(0,0,2), Constants::Pi / 2, profile, surface));
	XYZ endPoint = NurbsSurface::GetPointOnSurface(surface, UV(1.0, 0.0));
	EXPECT_TRUE(endPoint.IsAlmostEqualTo(XYZ(0, 5, 0)));
}
