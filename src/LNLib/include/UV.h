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

#include "Constants.h"
#include "LNLibDefinitions.h"

#include <cmath>

namespace LNLib
{
	/// <summary>
	/// Represents two-dimension location/vector/offset
	/// </summary>
	/// <remarks>
	/// Trivial members are inline for the same reason as in XYZ.h: UV is exported
	/// from a DLL, so an out-of-line body costs a call at every use site. The
	/// expressions are unchanged.
	/// </remarks>
	class LNLIB_EXPORT UV
	{

	public:

		UV() : m_uv{ 0.0, 0.0 } {}
		UV(double u, double v) : m_uv{ u, v } {}

	public:

		void SetU(const double x) { m_uv[0] = x; }
		double GetU() const { return m_uv[0]; }
		void SetV(const double y) { m_uv[1] = y; }
		double GetV() const { return m_uv[1]; }

		double U() const { return m_uv[0]; }
		double& U() { return m_uv[0]; }
		double V() const { return m_uv[1]; }
		double& V() { return m_uv[1]; }

	public:

		bool IsZero(const double epsilon = Constants::DoubleEpsilon) const;
		bool IsUnit(const double epsilon = Constants::DoubleEpsilon) const;
		bool IsAlmostEqualTo(const UV& another) const;

		double Length() const
		{
			return std::sqrt(m_uv[0] * m_uv[0] + m_uv[1] * m_uv[1]);
		}

		double SqrLength() const
		{
			return m_uv[0] * m_uv[0] + m_uv[1] * m_uv[1];
		}

		UV Normalize()
		{
			double length = Length();
			UV newUV = *this;
			if (length > 0)
			{
				double invLength = (double)(1.0 / length);
				newUV.m_uv[0] *= invLength;
				newUV.m_uv[1] *= invLength;
			}
			return newUV;
		}

		UV Add(const UV& another) const { return *this + another; }
		UV Substract(const UV& another) const { return *this - another; }

		UV Negative() const { return UV(-m_uv[0], -m_uv[1]); }

		double DotProduct(const UV& another) const
		{
			return m_uv[0] * another.m_uv[0] + m_uv[1] * another.m_uv[1];
		}

		double CrossProduct(const UV& another) const
		{
			return m_uv[0] * another[1] - another.m_uv[0] * m_uv[1];
		}

		double Distance(const UV& another) const
		{
			double squareValue = std::pow((another.GetU() - m_uv[0]), 2) + std::pow((another.GetV() - m_uv[1]), 2);
			return std::sqrt(squareValue);
		}

	public:

		UV& operator =(const UV& uv)
		{
			m_uv[0] = uv.m_uv[0];
			m_uv[1] = uv.m_uv[1];
			return *this;
		}

		double& operator[](int index) { return m_uv[index]; }
		const double& operator[](int index) const { return m_uv[index]; }

		UV operator +(const UV& uv) const
		{
			return LNLib::UV(m_uv[0] + uv.m_uv[0], m_uv[1] + uv.m_uv[1]);
		}

		UV operator -(const UV& uv) const
		{
			return LNLib::UV(m_uv[0] - uv.m_uv[0], m_uv[1] - uv.m_uv[1]);
		}

		double operator *(const UV& uv) const { return DotProduct(uv); }

		UV& operator *=(const double& d)
		{
			m_uv[0] *= d;
			m_uv[1] *= d;
			return *this;
		}

		UV& operator /=(const double& d)
		{
			m_uv[0] /= d;
			m_uv[1] /= d;
			return *this;
		}

		UV& operator +=(const UV& uv)
		{
			m_uv[0] += uv.m_uv[0];
			m_uv[1] += uv.m_uv[1];
			return *this;
		}

		UV& operator -=(const UV& uv)
		{
			m_uv[0] -= uv.m_uv[0];
			m_uv[1] -= uv.m_uv[1];
			return *this;
		}

		UV  operator-() const { return UV(-m_uv[0], -m_uv[1]); }

	private:

		double m_uv[2];
	};

	inline UV operator *(const UV& source, const double d)
	{
		return UV(source.GetU() * d, source.GetV() * d);
	}

	inline UV operator *(const double& d, const UV& source)
	{
		return UV(source.GetU() * d, source.GetV() * d);
	}

	inline double operator ^(const UV& uv1, const UV& uv2)
	{
		return uv1.CrossProduct(uv2);
	}

	inline UV operator /(const UV& source, double d)
	{
		return UV(source.GetU() / d, source.GetV() / d);
	}
}
