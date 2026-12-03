/*
 * Author:
 * 2025/12/07 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "Interpolation_CAPI.h"
#include "CAPIBuffers.h"
#include "Interpolation.h"
#include "XYZ_CAPI.h"
#include <cstddef>
#include <vector>

using namespace LNLib;

namespace
{
	std::vector<XYZ> ToPointList(XYZ_C* through_points, int count)
	{
		std::vector<XYZ> pts(static_cast<std::size_t>(count));
		for (int i = 0; i < count; ++i) {
			pts[static_cast<std::size_t>(i)] = ToXYZ(through_points[i]);
		}
		return pts;
	}
}

double LNLIB_INTERPOLATION_get_total_chord_length(XYZ_C* through_points, int through_points_count)
{
	return Interpolation::GetTotalChordLength(ToPointList(through_points, through_points_count));
}

int LNLIB_INTERPOLATION_get_chord_parameterization(XYZ_C* through_points, int through_points_count, double* out_params, int capacity)
{
	std::vector<double> ps = Interpolation::GetChordParameterization(ToPointList(through_points, through_points_count));
	return lncapi::copy_out(ps, out_params, capacity);
}

double LNLIB_INTERPOLATION_get_centripetal_length(XYZ_C* through_points, int through_points_count)
{
	return Interpolation::GetCentripetalLength(ToPointList(through_points, through_points_count));
}

int LNLIB_INTERPOLATION_get_centripetal_parameterization(XYZ_C* through_points, int through_points_count, double* out_params, int capacity)
{
	std::vector<double> ps = Interpolation::GetCentripetalParameterization(ToPointList(through_points, through_points_count));
	return lncapi::copy_out(ps, out_params, capacity);
}

int LNLIB_INTERPOLATION_average_knot_vector(int degree, double* params, int params_count, double* out_knot_vector, int capacity)
{
	std::vector<double> input(static_cast<std::size_t>(params_count));
	for (int i = 0; i < params_count; ++i) {
		input[static_cast<std::size_t>(i)] = params[i];
	}

	std::vector<double> kv = Interpolation::AverageKnotVector(degree, input);
	return lncapi::copy_out(kv, out_knot_vector, capacity);
}

int LNLIB_INTERPOLATION_get_surface_mesh_parameterization(XYZ_C* through_points, int rows, int cols, double* params_u, int params_u_capacity, double* params_v, int params_v_capacity)
{
	std::vector<std::vector<XYZ>> pts(static_cast<std::size_t>(rows),
		std::vector<XYZ>(static_cast<std::size_t>(cols)));
	for (int i = 0; i < rows; ++i) {
		for (int j = 0; j < cols; ++j) {
			pts[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
				ToXYZ(through_points[i * cols + j]);
		}
	}

	std::vector<double> paramsU;
	std::vector<double> paramsV;
	if (!Interpolation::GetSurfaceMeshParameterization(pts, paramsU, paramsV)) {
		return 0;
	}

	// The output lengths are rows and cols by construction, so the caller can
	// size both buffers up front; insufficient capacity is a hard failure.
	const int requiredU = static_cast<int>(paramsU.size());
	const int requiredV = static_cast<int>(paramsV.size());
	if (params_u == nullptr || params_v == nullptr ||
		params_u_capacity < requiredU || params_v_capacity < requiredV) {
		return 0;
	}

	for (int i = 0; i < requiredU; ++i) {
		params_u[i] = paramsU[static_cast<std::size_t>(i)];
	}
	for (int i = 0; i < requiredV; ++i) {
		params_v[i] = paramsV[static_cast<std::size_t>(i)];
	}
	return 1;
}

int LNLIB_INTERPOLATION_compute_tangent_by_three_points(XYZ_C* through_points, int through_points_count, XYZ_C* out_tangents, int capacity)
{
	std::vector<XYZ> tangents = Interpolation::ComputeTangent(ToPointList(through_points, through_points_count));
	return lncapi::copy_out(tangents, out_tangents, capacity, [](const XYZ& v) { return FromXYZ(v); });
}

int LNLIB_INTERPOLATION_compute_tangent_by_five_points(XYZ_C* through_points, int through_points_count, XYZ_C* out_tangents, int capacity)
{
	std::vector<XYZ> tangents;
	const bool ok = Interpolation::ComputeTangent(ToPointList(through_points, through_points_count), tangents);
	if (!ok) {
		// Signal failure with 0 rather than returning a count the caller would
		// read as success; the out buffer is left untouched either way.
		return 0;
	}
	return lncapi::copy_out(tangents, out_tangents, capacity, [](const XYZ& v) { return FromXYZ(v); });
}

int LNLIB_INTERPOLATION_computer_weight_for_rational_quadratic_interpolation(XYZ_C start_point, XYZ_C middle_control_point, XYZ_C end_point, double* out_weight)
{
	double weight = 0.0;
	bool ok = Interpolation::ComputerWeightForRationalQuadraticInterpolation(
		ToXYZ(start_point), ToXYZ(middle_control_point), ToXYZ(end_point), weight);
	if (out_weight != nullptr) {
		*out_weight = weight;
	}
	return ok ? 1 : 0;
}

int LNLIB_INTERPOLATION_compute_knot_vector(int degree, int control_points_count, double* params, int params_count, double* out_knot_vector, int capacity)
{
	std::vector<double> input(static_cast<std::size_t>(params_count));
	for (int i = 0; i < params_count; ++i) {
		input[static_cast<std::size_t>(i)] = params[i];
	}

	std::vector<double> kv = Interpolation::ComputeKnotVector(degree, control_points_count, input);
	return lncapi::copy_out(kv, out_knot_vector, capacity);
}
