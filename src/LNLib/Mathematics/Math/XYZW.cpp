/*
 * Author:
 * 2023/06/08 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "XYZW.h"
#include "XYZ.h"
#include "MathUtils.h"

#include <cmath>

using namespace LNLib;

// The trivial members are defined inline in XYZW.h so that they can be inlined
// into callers. Only the members that need MathUtils stay here.

void LNLib::XYZW::SetW(const double w)
{
	XYZ origin = this->ToXYZ(true);
	*this = XYZW(origin, w);
}

XYZ LNLib::XYZW::ToXYZ(bool divideWeight)const
{
	if (divideWeight)
	{
		double w = m_xyzw[3];
		if (MathUtils::IsAlmostEqualTo(w, 0.0))
		{
			return XYZ(m_xyzw[0], m_xyzw[1], m_xyzw[2]);
		}
		else
		{
			return XYZ(m_xyzw[0] / w, m_xyzw[1] / w, m_xyzw[2] / w);
		}
	}
	else
	{
		return XYZ(m_xyzw[0], m_xyzw[1], m_xyzw[2]);
	}
}

bool LNLib::XYZW::IsAlmostEqualTo(const XYZW& another) const
{
	XYZW self = *this;
	XYZW temp = another;
	return  self.ToXYZ(true).IsAlmostEqualTo(temp.ToXYZ(true));
}

double LNLib::XYZW::Distance(const XYZW& another) const
{
	double squareValue = std::pow((another.GetWX() - m_xyzw[0]), 2) + std::pow((another.GetWY() - m_xyzw[1]), 2) + std::pow((another.GetWZ() - m_xyzw[2]), 2) + std::pow((another.GetW() - m_xyzw[3]), 2);
	return std::sqrt(squareValue);
}
