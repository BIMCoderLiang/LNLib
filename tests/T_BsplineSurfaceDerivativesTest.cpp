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

TEST(Test_BugFixes, BsplineSurfaceAllDerivatives)
{
	std::vector<double> kvU = { 0,0,0,1,2,2,2 };
	std::vector<double> kvV = { 0,0,0,1,1,1 };
	std::vector<std::vector<XYZ>> controlPoints(4, std::vector<XYZ>(3));
	for (int i = 0; i < 4; i++)
	{
		for (int j = 0; j < 3; j++)
		{
			controlPoints[i][j] = XYZ(i * i * 0.5, j * j * 0.3 + i * 0.2, std::sin(static_cast<double>(i + j)));
		}
	}
	LN_BsplineSurface<XYZ> surface;
	surface.DegreeU = 2;
	surface.DegreeV = 2;
	surface.KnotVectorU = kvU;
	surface.KnotVectorV = kvV;
	surface.ControlPoints = controlPoints;
	UV uv(0.6, 0.4);
	for (int derivative = 1; derivative <= 2; derivative++)
	{
		std::vector<std::vector<XYZ>> expected = BsplineSurface::ComputeDerivatives(surface, derivative, uv);
		std::vector<std::vector<XYZ>> actual = BsplineSurface::ComputeDerivativesByAllBasisFunctions(surface, derivative, uv);
		for (int k = 0; k <= derivative; k++)
		{
			for (int l = 0; l <= derivative - k; l++)
			{
				EXPECT_TRUE(actual[k][l].IsAlmostEqualTo(expected[k][l]));
			}
		}
	}
}
