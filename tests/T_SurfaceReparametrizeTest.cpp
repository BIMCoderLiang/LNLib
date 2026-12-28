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

TEST(Test_BugFixes, SurfaceReparametrize)
{
	LN_NurbsSurface surface;
	surface.DegreeU = 1;
	surface.DegreeV = 1;
	surface.KnotVectorU = { 0,0,1,1 };
	surface.KnotVectorV = { 0,0,1,1 };
	surface.ControlPoints = {
		{ XYZW(XYZ(0,0,0),1), XYZW(XYZ(0,1,0),1) },
		{ XYZW(XYZ(1,0,0),1), XYZW(XYZ(1,1,0),1) }
	};
	LN_NurbsSurface result;
	NurbsSurface::Reparametrize(surface, 0, 1, 0, 2, result);
	EXPECT_TRUE(MathUtils::IsAlmostEqualTo(result.KnotVectorV.back(), 2.0));
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double v = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(surface, UV(u, v)).IsAlmostEqualTo(NurbsSurface::GetPointOnSurface(result, UV(u, 2 * v))));
		}
	}
}
