/*
 * Author:
 * 2025/11/27 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "KnotVectorUtils_CAPI.h"
#include "KnotVectorUtils.h"
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <map>
#include <vector>

namespace
{
	// Turns a knot -> multiplicity map into the two parallel arrays the C ABI
	// exposes, preserving the map's ascending knot order.
	int CopyMultiplicityMap(
		const std::map<double, int>& map,
		double* out_keys,
		int* out_values,
		int capacity)
	{
		const int required = static_cast<int>(map.size());
		if (out_keys == nullptr || out_values == nullptr || capacity < required) {
			return required;
		}

		int i = 0;
		for (const auto& pair : map) {
			out_keys[i] = pair.first;
			out_values[i] = pair.second;
			++i;
		}
		return required;
	}
}

int LNLIB_KV_get_continuity(
	int degree,
	const double* knot_vector,
	int knot_vector_count,
	double knot)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	return LNLib::KnotVectorUtils::GetContinuity(degree, kv, knot);
}

void LNLIB_KV_rescale(
	const double* knot_vector,
	int knot_vector_count,
	double min,
	double max,
	double* result)
{
	if (result == nullptr || knot_vector_count <= 0) {
		return;
	}
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	auto res = LNLib::KnotVectorUtils::Rescale(kv, min, max);
	// Rescale preserves the value count, so this never overruns the caller's
	// buffer. Guard anyway rather than trusting the invariant blindly.
	const std::size_t count = (std::min)(static_cast<std::size_t>(knot_vector_count), res.size());
	std::memcpy(result, res.data(), count * sizeof(double));
}

int LNLIB_KV_is_uniform(
	const double* knot_vector,
	int knot_vector_count)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	return LNLib::KnotVectorUtils::IsUniform(kv) ? 1 : 0;
}

int LNLIB_KV_get_knot_multiplicity_map(
	const double* knot_vector,
	int knot_vector_count,
	double* out_keys,
	int* out_values,
	int capacity)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	auto map = LNLib::KnotVectorUtils::GetKnotMultiplicityMap(kv);
	return CopyMultiplicityMap(map, out_keys, out_values, capacity);
}

int LNLIB_KV_get_internal_knot_multiplicity_map(
	const double* knot_vector,
	int knot_vector_count,
	double* out_keys,
	int* out_values,
	int capacity)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	auto map = LNLib::KnotVectorUtils::GetInternalKnotMultiplicityMap(kv);
	return CopyMultiplicityMap(map, out_keys, out_values, capacity);
}
