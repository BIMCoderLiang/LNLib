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

TEST(Test_BugFixes, SurfaceReverse)
{
	LN_NurbsSurface surface;
	surface.DegreeU = 2;
	surface.DegreeV = 2;
	surface.KnotVectorU = { 0,0,0,1,1,1 };
	surface.KnotVectorV = { 0,0,0,1,1,1 };
	surface.ControlPoints = {
		{ XYZW(XYZ(0,0,0),1), XYZW(XYZ(0,1,1),2), XYZW(XYZ(0,2,0),1) },
		{ XYZW(XYZ(1,0,2),2), XYZW(XYZ(1,1,3),1), XYZW(XYZ(1,2,2),2) },
		{ XYZW(XYZ(2,0,0),1), XYZW(XYZ(2,1,1),2), XYZW(XYZ(2,2,0),1) }
	};

	LN_NurbsSurface reversedU;
	NurbsSurface::Reverse(surface, SurfaceDirection::UDirection, reversedU);
	EXPECT_EQ(reversedU.KnotVectorV.size(), surface.KnotVectorV.size());
	EXPECT_EQ(reversedU.ControlPoints.size(), surface.ControlPoints.size());
	EXPECT_EQ(reversedU.ControlPoints[0].size(), surface.ControlPoints[0].size());
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double v = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(surface, UV(u, v)).IsAlmostEqualTo(NurbsSurface::GetPointOnSurface(reversedU, UV(1 - u, v))));
		}
	}

	LN_NurbsSurface reversedV;
	NurbsSurface::Reverse(surface, SurfaceDirection::VDirection, reversedV);
	EXPECT_EQ(reversedV.KnotVectorU.size(), surface.KnotVectorU.size());
	EXPECT_EQ(reversedV.ControlPoints.size(), surface.ControlPoints.size());
	EXPECT_EQ(reversedV.ControlPoints[0].size(), surface.ControlPoints[0].size());
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double v = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(surface, UV(u, v)).IsAlmostEqualTo(NurbsSurface::GetPointOnSurface(reversedV, UV(u, 1 - v))));
		}
	}

	LN_NurbsSurface reversedAll;
	NurbsSurface::Reverse(surface, SurfaceDirection::All, reversedAll);
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double v = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(surface, UV(u, v)).IsAlmostEqualTo(NurbsSurface::GetPointOnSurface(reversedAll, UV(1 - u, 1 - v))));
		}
	}
}
