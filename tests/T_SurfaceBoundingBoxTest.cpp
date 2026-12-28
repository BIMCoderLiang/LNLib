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

TEST(Test_BugFixes, SurfaceBoundingBox)
{
	LN_NurbsSurface surface;
	surface.DegreeU = 2;
	surface.DegreeV = 1;
	surface.KnotVectorU = { 0,0,0,1,1,1 };
	surface.KnotVectorV = { 0,0,1,1 };
	surface.ControlPoints = std::vector<std::vector<XYZW>>(3, std::vector<XYZW>(2));
	for (int i = 0; i < 3; i++)
	{
		double z = (i == 1) ? 2.0 : 0.0;
		for (int j = 0; j < 2; j++)
		{
			surface.ControlPoints[i][j] = XYZW(i, j, z, 1);
		}
	}
	LN_BoundingBox3d box = NurbsSurface::GetBoundingBox(surface);
	EXPECT_TRUE(box.MinPoint.IsAlmostEqualTo(XYZ(0, 0, 0)));
	EXPECT_TRUE(box.MaxPoint.IsAlmostEqualTo(XYZ(2, 1, 2)));
	XYZ point = NurbsSurface::GetPointOnSurface(surface, UV(0.5, 0.5));
	EXPECT_TRUE(box.MinPoint.GetX() <= point.GetX() && point.GetX() <= box.MaxPoint.GetX());
	EXPECT_TRUE(box.MinPoint.GetY() <= point.GetY() && point.GetY() <= box.MaxPoint.GetY());
	EXPECT_TRUE(box.MinPoint.GetZ() <= point.GetZ() && point.GetZ() <= box.MaxPoint.GetZ());
}
