/*
 * Author:
 * 2023/06/08 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "XYZ.h"
#include "MathUtils.h"

#include <random>
#include <cmath>

using namespace LNLib;

// The trivial members are defined inline in XYZ.h so that they can be inlined
// into callers. Only the members that need MathUtils or <random> stay here.

bool LNLib::XYZ::IsZero(const double epsilon) const
{
	return SqrLength() <= epsilon * epsilon;
}

bool LNLib::XYZ::IsUnit(const double epsilon) const
{
	return std::fabs(SqrLength() - 1) < epsilon * epsilon;
}

bool LNLib::XYZ::IsAlmostEqualTo(const XYZ& another) const
{
	return MathUtils::IsAlmostEqualTo(m_xyz[0], another.m_xyz[0]) &&
		   MathUtils::IsAlmostEqualTo(m_xyz[1], another.m_xyz[1]) &&
		   MathUtils::IsAlmostEqualTo(m_xyz[2], another.m_xyz[2]);
}

double LNLib::XYZ::AngleTo(const XYZ& another) const
{
	XYZ ntTemp = const_cast<XYZ&>(*this).Normalize();
	XYZ naTemp = const_cast<XYZ&>(another).Normalize();

	if (ntTemp.IsZero() ||
		naTemp.IsZero())
	{
		return 0.0;
	}
	double dot = ntTemp.DotProduct(naTemp);
	dot = dot < -1.0 ? -1.0 : dot > 1.0 ? 1.0 : dot;
	return acos(dot);
}

XYZ LNLib::XYZ::CreateRandomOrthogonal(const XYZ& xyz)
{
	XYZ current = xyz;
	XYZ normal = current.Normalize();
	XYZ tangent = normal.CrossProduct(XYZ(-normal.GetZ(), normal.GetX(), normal.GetY()));
	XYZ bitangent = normal.CrossProduct(tangent);

	std::random_device rd;
	std::mt19937 gen(rd());
	std::uniform_int_distribution<> distrib(-Constants::Pi, Constants::Pi);
	double angle = distrib(gen);
	return (tangent * std::sin(angle) + bitangent * std::cos(angle)).Normalize();
}
