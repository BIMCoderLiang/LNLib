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

TEST(Test_BugFixes, TriangulateKnotRange)
{
	LN_NurbsSurface surface;
	surface.DegreeU = 1;
	surface.DegreeV = 1;
	surface.KnotVectorU = { 0,0,10,10 };
	surface.KnotVectorV = { 0,0,10,10 };
	surface.ControlPoints = {
		{ XYZW(XYZ(0,0,0),1), XYZW(XYZ(0,1,0),1) },
		{ XYZW(XYZ(1,0,0),1), XYZW(XYZ(1,1,0),1) }
	};
	LN_Mesh mesh = NurbsSurface::Triangulate(surface, 3, 3, false);
	bool hasMaxCorner = false;
	for (int i = 0; i < static_cast<int>(mesh.Vertices.size()); i++)
	{
		EXPECT_TRUE(mesh.Vertices[i].GetX() >= -Constants::DistanceEpsilon && mesh.Vertices[i].GetX() <= 1 + Constants::DistanceEpsilon);
		EXPECT_TRUE(mesh.Vertices[i].GetY() >= -Constants::DistanceEpsilon && mesh.Vertices[i].GetY() <= 1 + Constants::DistanceEpsilon);
		if (mesh.Vertices[i].IsAlmostEqualTo(XYZ(1, 1, 0)))
		{
			hasMaxCorner = true;
		}
	}
	EXPECT_TRUE(hasMaxCorner);
}
