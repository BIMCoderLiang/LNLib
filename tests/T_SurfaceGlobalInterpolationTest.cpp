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

TEST(Test_BugFixes, SurfaceGlobalInterpolation)
{
	std::vector<std::vector<XYZ>> points(4, std::vector<XYZ>(4));
	for (int i = 0; i < 4; i++)
	{
		for (int j = 0; j < 4; j++)
		{
			points[i][j] = XYZ(i, j, std::sin(static_cast<double>(i * j)));
		}
	}
	std::vector<double> paramsU = { 0, 0.1, 0.6, 1 };
	std::vector<double> paramsV = { 0, 0.25, 0.5, 1 };
	LN_NurbsSurface surface;
	NurbsSurface::GlobalInterpolation(points, 3, 3, surface, paramsU, paramsV);
	for (int i = 0; i < 4; i++)
	{
		for (int j = 0; j < 4; j++)
		{
			XYZ result = NurbsSurface::GetPointOnSurface(surface, UV(paramsU[i], paramsV[j]));
			EXPECT_TRUE(result.IsAlmostEqualTo(points[i][j]));
		}
	}
}
