/*
 * Author:
 * 2023/06/08 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "UV.h"
#include "MathUtils.h"

#include <cmath>

using namespace LNLib;

// The trivial members are defined inline in UV.h so that they can be inlined
// into callers. Only the members that need MathUtils stay here.

bool LNLib::UV::IsZero(const double epsilon) const
{
	return SqrLength() <= epsilon * epsilon;
}

bool LNLib::UV::IsUnit(const double epsilon) const
{
	return std::fabs(SqrLength() - 1) < epsilon * epsilon;
}

bool LNLib::UV::IsAlmostEqualTo(const UV& another) const
{
	return MathUtils::IsAlmostEqualTo(m_uv[0], another.m_uv[0]) &&
		   MathUtils::IsAlmostEqualTo(m_uv[1], another.m_uv[1]);
}
