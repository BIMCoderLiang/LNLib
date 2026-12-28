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

TEST(Test_BugFixes, VolumeExtract)
{
	LN_NurbsVolume volume;
	volume.DegreeU = 1;
	volume.DegreeV = 1;
	volume.DegreeW = 1;
	volume.KnotVectorU = { 0,0,1,1 };
	volume.KnotVectorV = { 0,0,1,1 };
	volume.KnotVectorW = { 0,0,1,1 };
	volume.ControlPoints = std::vector<std::vector<std::vector<XYZW>>>(2,
		std::vector<std::vector<XYZW>>(2, std::vector<XYZW>(2)));
	for (int i = 0; i < 2; i++)
	{
		for (int j = 0; j < 2; j++)
		{
			for (int k = 0; k < 2; k++)
			{
				volume.ControlPoints[i][j][k] = XYZW(XYZ(i, j, k), 1);
			}
		}
	}

	LN_NurbsSurface extractU;
	EXPECT_TRUE(NurbsVolume::Extract(volume, 0.5, VolumeDirection::U, extractU));
	EXPECT_EQ(extractU.ControlPoints.size(), 2u);
	EXPECT_EQ(extractU.ControlPoints[0].size(), 2u);
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double v = static_cast<double>(i) / 10.0;
			double w = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(extractU, UV(v, w)).IsAlmostEqualTo(NurbsVolume::GetPointOnVolume(volume, UVW(0.5, v, w))));
		}
	}

	LN_NurbsSurface extractV;
	EXPECT_TRUE(NurbsVolume::Extract(volume, 0.5, VolumeDirection::V, extractV));
	EXPECT_EQ(extractV.ControlPoints.size(), 2u);
	EXPECT_EQ(extractV.ControlPoints[0].size(), 2u);
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double w = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(extractV, UV(u, w)).IsAlmostEqualTo(NurbsVolume::GetPointOnVolume(volume, UVW(u, 0.5, w))));
		}
	}

	LN_NurbsSurface extractW;
	EXPECT_TRUE(NurbsVolume::Extract(volume, 0.5, VolumeDirection::W, extractW));
	EXPECT_EQ(extractW.ControlPoints.size(), 2u);
	EXPECT_EQ(extractW.ControlPoints[0].size(), 2u);
	for (int i = 0; i <= 10; i++)
	{
		for (int j = 0; j <= 10; j++)
		{
			double u = static_cast<double>(i) / 10.0;
			double v = static_cast<double>(j) / 10.0;
			EXPECT_TRUE(NurbsSurface::GetPointOnSurface(extractW, UV(u, v)).IsAlmostEqualTo(NurbsVolume::GetPointOnVolume(volume, UVW(u, v, 0.5))));
		}
	}

	LN_NurbsSurface boundary;
	EXPECT_TRUE(NurbsVolume::Extract(volume, 0.0, VolumeDirection::U, boundary));
	EXPECT_TRUE(NurbsSurface::GetPointOnSurface(boundary, UV(0.3, 0.7)).IsAlmostEqualTo(NurbsVolume::GetPointOnVolume(volume, UVW(0.0, 0.3, 0.7))));
}
