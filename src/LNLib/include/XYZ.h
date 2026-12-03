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
	/// Represents three-dimension location/vector/offset
	/// </summary>
	/// <remarks>
	/// The trivial members (constructors, accessors and arithmetic operators) are
	/// defined inline here on purpose. XYZ is exported from a DLL, so a member
	/// whose body lives in XYZ.cpp cannot be inlined into callers in other
	/// translation units: every coordinate read and every vector operation would
	/// cost a real function call. The bodies are byte-for-byte the same
	/// expressions as before, so results are unchanged.
	/// </remarks>
	class LNLIB_EXPORT XYZ
	{

	public:

		XYZ() : m_xyz{ 0.0, 0.0, 0.0 } {}
		XYZ(double x, double y, double z) : m_xyz{ x, y, z } {}

	public:

		void SetX(const double x) { m_xyz[0] = x; }
		double GetX() const { return m_xyz[0]; }
		void SetY(const double y) { m_xyz[1] = y; }
		double GetY() const { return m_xyz[1]; }
		void SetZ(const double z) { m_xyz[2] = z; }
		double GetZ() const { return m_xyz[2]; }

		double X() const { return m_xyz[0]; }
		double& X() { return m_xyz[0]; }
		double Y() const { return m_xyz[1]; }
		double& Y() { return m_xyz[1]; }
		double Z() const { return m_xyz[2]; }
		double& Z() { return m_xyz[2]; }

	public:

		bool IsZero(const double epsilon = Constants::DoubleEpsilon) const;
		bool IsUnit(const double epsilon = Constants::DoubleEpsilon) const;
		bool IsAlmostEqualTo(const XYZ& another) const;

		double Length() const
		{
			return std::sqrt(m_xyz[0] * m_xyz[0] + m_xyz[1] * m_xyz[1] + m_xyz[2] * m_xyz[2]);
		}

		double SqrLength() const
		{
			return m_xyz[0] * m_xyz[0] + m_xyz[1] * m_xyz[1] + m_xyz[2] * m_xyz[2];
		}

		double AngleTo(const XYZ& another) const;

		XYZ Normalize()
		{
			double length = Length();
			XYZ newXYZ = *this;
			if (length > 0)
			{
				double invLength = (double)(1.0 / length);
				newXYZ.m_xyz[0] *= invLength;
				newXYZ.m_xyz[1] *= invLength;
				newXYZ.m_xyz[2] *= invLength;
			}
			return newXYZ;
		}

		XYZ Add(const XYZ& another) const { return *this + another; }
		XYZ Substract(const XYZ& another) const { return *this - another; }

		XYZ Negative() const { return XYZ(-m_xyz[0], -m_xyz[1], -m_xyz[2]); }

		double DotProduct(const XYZ& another) const
		{
			return m_xyz[0] * another.m_xyz[0] + m_xyz[1] * another.m_xyz[1] + m_xyz[2] * another.m_xyz[2];
		}

		XYZ CrossProduct(const XYZ& another) const
		{
			return XYZ(m_xyz[1] * another.m_xyz[2] - another.m_xyz[1] * m_xyz[2],
					   m_xyz[2] * another.m_xyz[0] - another.m_xyz[2] * m_xyz[0],
					   m_xyz[0] * another.m_xyz[1] - another.m_xyz[0] * m_xyz[1]);
		}

		double Distance(const XYZ& another) const
		{
			double squareValue = std::pow((another.GetX() - m_xyz[0]), 2) + std::pow((another.GetY() - m_xyz[1]), 2) + std::pow((another.GetZ() - m_xyz[2]), 2);
			return std::sqrt(squareValue);
		}

	public:
		static XYZ CreateRandomOrthogonal(const XYZ& xyz);

	public:

		XYZ& operator =(const XYZ& xyz)
		{
			m_xyz[0] = xyz.m_xyz[0];
			m_xyz[1] = xyz.m_xyz[1];
			m_xyz[2] = xyz.m_xyz[2];
			return *this;
		}

		double& operator[](int index) { return m_xyz[index]; }
		const double& operator[](int index) const { return m_xyz[index]; }

		XYZ operator +(const XYZ& xyz) const
		{
			return XYZ(m_xyz[0] + xyz.m_xyz[0], m_xyz[1] + xyz.m_xyz[1], m_xyz[2] + xyz.m_xyz[2]);
		}

		XYZ operator -(const XYZ& xyz) const
		{
			return XYZ(m_xyz[0] - xyz.m_xyz[0], m_xyz[1] - xyz.m_xyz[1], m_xyz[2] - xyz.m_xyz[2]);
		}

		double operator *(const XYZ& xyz) const { return DotProduct(xyz); }

		XYZ& operator *=(const double& d)
		{
			m_xyz[0] *= d;
			m_xyz[1] *= d;
			m_xyz[2] *= d;
			return *this;
		}

		XYZ& operator /=(const double& d)
		{
			m_xyz[0] /= d;
			m_xyz[1] /= d;
			m_xyz[2] /= d;
			return *this;
		}

		XYZ& operator +=(const XYZ& xyz)
		{
			m_xyz[0] += xyz.m_xyz[0];
			m_xyz[1] += xyz.m_xyz[1];
			m_xyz[2] += xyz.m_xyz[2];
			return *this;
		}

		XYZ& operator -=(const XYZ& xyz)
		{
			m_xyz[0] -= xyz.m_xyz[0];
			m_xyz[1] -= xyz.m_xyz[1];
			m_xyz[2] -= xyz.m_xyz[2];
			return *this;
		}

		XYZ  operator-() const { return XYZ(-m_xyz[0], -m_xyz[1], -m_xyz[2]); }

	private:

		double m_xyz[3];

	};

	inline XYZ operator *(const XYZ& source, const double d)
	{
		return XYZ(source.GetX() * d, source.GetY() * d, source.GetZ() * d);
	}

	inline XYZ operator *(const double& d, const XYZ& source)
	{
		return XYZ(source.GetX() * d, source.GetY() * d, source.GetZ() * d);
	}

	inline XYZ operator ^(const XYZ& xyz1, const XYZ& xyz2)
	{
		return xyz1.CrossProduct(xyz2);
	}

	inline XYZ operator /(const XYZ& source, double d)
	{
		return XYZ(source.GetX() / d, source.GetY() / d, source.GetZ() / d);
	}
}
