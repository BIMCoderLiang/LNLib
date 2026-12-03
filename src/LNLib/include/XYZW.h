/*
 * Author:
 * 2023/06/08 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#pragma once
#include "LNLibDefinitions.h"
#include "XYZ.h"
#include <cmath>

namespace LNLib
{
	/// <summary>
	/// Represents four-dimension location/vector/offset
	/// </summary>
	/// <remarks>
	/// Trivial members are inline for the same reason as in XYZ.h. XYZW is the
	/// control-point type of every curve and surface, so its accessors and
	/// operators sit in the innermost loops of the kernel.
	/// </remarks>
	class LNLIB_EXPORT XYZW
	{

	public:

		XYZW() : m_xyzw{ 0.0, 0.0, 0.0, 0.0 } {}

		XYZW(XYZ xyz, double w) : m_xyzw{ xyz.GetX() * w, xyz.GetY() * w, xyz.GetZ() * w, w } {}

		XYZW(double wx, double wy, double wz, double w) : m_xyzw{ wx, wy, wz, w } {}

	public:

		double GetWX() const { return m_xyzw[0]; }
		double GetWY() const { return m_xyzw[1]; }
		double GetWZ() const { return m_xyzw[2]; }

		void SetW(const double w);
		double GetW() const { return m_xyzw[3]; }

		double WX() const { return m_xyzw[0]; }
		double& WX() { return m_xyzw[0]; }
		double WY() const { return m_xyzw[1]; }
		double& WY() { return m_xyzw[1]; }
		double WZ() const { return m_xyzw[2]; }
		double& WZ() { return m_xyzw[2]; }
		double W() const { return m_xyzw[3]; }
		double& W() { return m_xyzw[3]; }

	public:

		XYZ ToXYZ(bool divideWeight)const;
		bool IsAlmostEqualTo(const XYZW& another) const;
		double Distance(const XYZW& another) const;

	public:

		double& operator[](int index) { return m_xyzw[index]; }
		const double& operator[](int index) const { return m_xyzw[index]; }

		XYZW  operator +(const XYZW& xyzw) const
		{
			return XYZW(m_xyzw[0] + xyzw.m_xyzw[0], m_xyzw[1] + xyzw.m_xyzw[1], m_xyzw[2] + xyzw.m_xyzw[2], m_xyzw[3] + xyzw.m_xyzw[3]);
		}

		XYZW  operator -(const XYZW& xyzw) const
		{
			return XYZW(m_xyzw[0] - xyzw.m_xyzw[0], m_xyzw[1] - xyzw.m_xyzw[1], m_xyzw[2] - xyzw.m_xyzw[2], m_xyzw[3] - xyzw.m_xyzw[3]);
		}

		XYZW& operator +=(const XYZW& xyzw)
		{
			m_xyzw[0] += xyzw.m_xyzw[0];
			m_xyzw[1] += xyzw.m_xyzw[1];
			m_xyzw[2] += xyzw.m_xyzw[2];
			m_xyzw[3] += xyzw.m_xyzw[3];
			return *this;
		}

	private:

		double m_xyzw[4];
	};

	inline XYZW operator *(const XYZW& source, const double d)
	{
		return XYZW(source.GetWX() * d, source.GetWY() * d, source.GetWZ() * d, source.GetW() * d);
	}

	inline XYZW operator *(const double& d, const XYZW& source)
	{
		return XYZW(source.GetWX() * d, source.GetWY() * d, source.GetWZ() * d, source.GetW() * d);
	}

	inline XYZW operator /(const XYZW& source, double d)
	{
		return XYZW(source.GetWX() / d, source.GetWY() / d, source.GetWZ() / d, source.GetW() / d);
	}
}
