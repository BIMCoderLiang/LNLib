/*
 * Author:
 * 2025/11/29 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 *
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include "Polynomials_CAPI.h"
#include "CAPIBuffers.h"
#include "Memory_CAPI.h"
#include "Polynomials.h"
#include "LNObject.h"
#include "Constants.h"
#include <cstddef>
#include <cstring>
#include <vector>


double LNLIB_POLY_bernstein(int index, int degree, double param_t)
{
	return LNLib::Polynomials::Bernstein(index, degree, param_t);
}

int LNLIB_POLY_all_bernstein(int degree, double param_t, double* out_array, int capacity)
{
	auto result = LNLib::Polynomials::AllBernstein(degree, param_t);
	return lncapi::copy_out(result, out_array, capacity);
}

void LNLIB_POLY_horner_uv(
	int degree_u,
	int degree_v,
	const double* coefficients,
	const UV_C* uv,
	double* out_horner)
{
	std::vector<std::vector<double>> coeffs(degree_u + 1, std::vector<double>(degree_v + 1));
	for (int i = 0; i <= degree_u; ++i) {
		for (int j = 0; j <= degree_v; ++j) {
			coeffs[i][j] = coefficients[i * (degree_v + 1) + j];
		}
	}

	LNLib::UV cpp_uv{ uv->u, uv->v };
	double val = LNLib::Polynomials::Horner(degree_u, degree_v, coeffs, cpp_uv);
	*out_horner = val;
}

double LNLIB_POLY_horner(int degree, const double* coefficients, int coeff_count, double param_t)
{
	std::vector<double> coeffs(coefficients, coefficients + coeff_count);
	return LNLib::Polynomials::Horner(degree, coeffs, param_t);
}

int LNLIB_POLY_get_knot_span_index(int degree, const double* knot_vector, int knot_vector_count, double param_t)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	return LNLib::Polynomials::GetKnotSpanIndex(degree, kv, param_t);
}

int LNLIB_POLY_get_knot_multiplicity(const double* knot_vector, int knot_vector_count, double param_t)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	return LNLib::Polynomials::GetKnotMultiplicity(kv, param_t);
}

int LNLIB_POLY_basis_functions(
	int span_index,
	int degree,
	const double* knot_vector,
	int knot_vector_count,
	double param_t,
	double* out_basis_functions,
	int capacity
)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	std::vector<double> basis(static_cast<std::size_t>(degree) + 1);
	LNLib::Polynomials::BasisFunctions(span_index, degree, kv, param_t, basis.data());
	return lncapi::copy_out(basis, out_basis_functions, capacity);
}

void LNLIB_POLY_basis_functions_derivatives(
	int span_index,
	int degree,
	int derivative,
	const double* knot_vector,
	int knot_vector_count,
	double param_t,
	double** out_derivatives,
	int* out_rows,
	int* out_cols
)
{
	// Initialise every out-parameter up front: a caller that sees a NULL buffer
	// must never be handed an indeterminate size.
	if (out_derivatives != nullptr) {
		*out_derivatives = nullptr;
	}
	if (out_rows != nullptr) {
		*out_rows = 0;
	}
	if (out_cols != nullptr) {
		*out_cols = 0;
	}
	if (out_derivatives == nullptr) {
		return;
	}

	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	auto result = LNLib::Polynomials::BasisFunctionsDerivatives(span_index, degree, derivative, kv, param_t);

	if (result.empty()) {
		return;
	}

	const int rows = static_cast<int>(result.size());
	const int cols = static_cast<int>(result[0].size());
	for (int i = 0; i < rows; ++i) {
		if (static_cast<int>(result[static_cast<std::size_t>(i)].size()) != cols) {
			return;
		}
	}

	double* flat = static_cast<double*>(
		LNLIB_alloc(static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols), sizeof(double)));
	if (flat == nullptr) {
		return;
	}

	for (int i = 0; i < rows; ++i) {
		for (int j = 0; j < cols; ++j) {
			flat[i * cols + j] = result[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
		}
	}

	*out_derivatives = flat;
	if (out_rows != nullptr) {
		*out_rows = rows;
	}
	if (out_cols != nullptr) {
		*out_cols = cols;
	}
}

int LNLIB_POLY_basis_functions_first_derivative(
	int span_index,
	int degree,
	const double* knot_vector,
	int knot_vector_count,
	double param_t,
	double* out_derivatives,
	int capacity
)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);

	// The library fills a fixed [2][NURBSMaxDegree + 1] array. Zero-initialise
	// it so the unused tail cannot surface as stack garbage, then publish only
	// the [2][degree + 1] block the caller can actually interpret.
	double der[2][LNLib::Constants::NURBSMaxDegree + 1] = {};
	LNLib::Polynomials::BasisFunctionsFirstOrderDerivative(span_index, degree, kv, param_t, der);

	const int cols = degree + 1;
	const int required = 2 * cols;
	if (out_derivatives != nullptr && capacity >= required) {
		for (int i = 0; i < 2; ++i) {
			for (int j = 0; j < cols; ++j) {
				out_derivatives[i * cols + j] = der[i][j];
			}
		}
	}
	return required;
}

double LNLIB_POLY_one_basis_function(int span_index, int degree, const double* knot_vector, int knot_vector_count, double param_t)
{
	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	double val = LNLib::Polynomials::OneBasisFunction(span_index, degree, kv, param_t);
	return val;
}

void LNLIB_POLY_one_basis_function_derivative(
	int span_index,
	int degree,
	int derivative,
	const double* knot_vector,
	int knot_vector_count,
	double param_t,
	double** out_derivatives,
	int* out_size
)
{
	if (out_derivatives != nullptr) {
		*out_derivatives = nullptr;
	}
	if (out_size != nullptr) {
		*out_size = 0;
	}
	if (out_derivatives == nullptr) {
		return;
	}

	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);
	std::vector<double> result = LNLib::Polynomials::OneBasisFunctionDerivative(span_index, degree, derivative, kv, param_t);

	const int size = static_cast<int>(result.size());
	if (size != derivative + 1) {
		return;
	}

	double* data = static_cast<double*>(LNLIB_alloc(static_cast<std::size_t>(size), sizeof(double)));
	if (data == nullptr) {
		return;
	}

	for (int i = 0; i < size; ++i) {
		data[i] = result[static_cast<std::size_t>(i)];
	}

	*out_derivatives = data;
	if (out_size != nullptr) {
		*out_size = size;
	}
}

void LNLIB_POLY_all_basis_functions(
	int span_index,
	int degree,
	const double* knot_vector,
	int knot_vector_count,
	double knot,
	double** out_basis_functions,
	int* out_rows,
	int* out_cols
)
{
	if (out_basis_functions != nullptr) {
		*out_basis_functions = nullptr;
	}
	if (out_rows != nullptr) {
		*out_rows = 0;
	}
	if (out_cols != nullptr) {
		*out_cols = 0;
	}
	if (out_basis_functions == nullptr) {
		return;
	}

	std::vector<double> kv(knot_vector, knot_vector + knot_vector_count);

	auto result = LNLib::Polynomials::AllBasisFunctions(span_index, degree, kv, knot);

	if (result.empty()) {
		return;
	}

	const int rows = static_cast<int>(result.size());
	const int cols = static_cast<int>(result[0].size());

	for (int i = 0; i < rows; ++i) {
		if (static_cast<int>(result[static_cast<std::size_t>(i)].size()) != cols) {
			return;
		}
	}

	double* flat = static_cast<double*>(
		LNLIB_alloc(static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols), sizeof(double)));
	if (flat == nullptr) {
		return;
	}

	for (int i = 0; i < rows; ++i) {
		for (int j = 0; j < cols; ++j) {
			flat[i * cols + j] = result[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
		}
	}

	*out_basis_functions = flat;
	if (out_rows != nullptr) {
		*out_rows = rows;
	}
	if (out_cols != nullptr) {
		*out_cols = cols;
	}
}

void LNLIB_POLY_bezier_to_power_matrix(
	int degree,
	double** out_matrix,
	int* out_rows,
	int* out_cols)
{
	if (out_matrix != nullptr) {
		*out_matrix = nullptr;
	}
	if (out_rows != nullptr) {
		*out_rows = 0;
	}
	if (out_cols != nullptr) {
		*out_cols = 0;
	}
	if (out_matrix == nullptr) {
		return;
	}

	auto matrix = LNLib::Polynomials::BezierToPowerMatrix(degree);

	const int n = static_cast<int>(matrix.size());
	if (n == 0 || n != degree + 1) {
		return;
	}

	const int cols = n;
	for (int i = 0; i < n; ++i) {
		if (static_cast<int>(matrix[static_cast<std::size_t>(i)].size()) != cols) {
			return;
		}
	}

	double* flat = static_cast<double*>(
		LNLIB_alloc(static_cast<std::size_t>(n) * static_cast<std::size_t>(cols), sizeof(double)));
	if (flat == nullptr) {
		return;
	}

	for (int i = 0; i < n; ++i) {
		for (int j = 0; j < cols; ++j) {
			flat[i * cols + j] = matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
		}
	}

	*out_matrix = flat;
	if (out_rows != nullptr) {
		*out_rows = n;
	}
	if (out_cols != nullptr) {
		*out_cols = cols;
	}
}

void LNLIB_POLY_power_to_bezier_matrix(
	int degree,
	const double* matrix,
	double** out_matrix,
	int* out_rows,
	int* out_cols)
{
	if (out_matrix != nullptr) {
		*out_matrix = nullptr;
	}
	if (out_rows != nullptr) {
		*out_rows = 0;
	}
	if (out_cols != nullptr) {
		*out_cols = 0;
	}
	if (out_matrix == nullptr) {
		return;
	}

	const int n = degree + 1;
	const int total_size = n * n;

	std::vector<std::vector<double>> input(static_cast<std::size_t>(n), std::vector<double>(static_cast<std::size_t>(n)));
	for (int i = 0; i < n; ++i) {
		for (int j = 0; j < n; ++j) {
			input[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = matrix[i * n + j];
		}
	}

	auto result = LNLib::Polynomials::PowerToBezierMatrix(degree, input);
	if (static_cast<int>(result.size()) != n) {
		return;
	}
	for (int i = 0; i < n; ++i) {
		if (static_cast<int>(result[static_cast<std::size_t>(i)].size()) != n) {
			return;
		}
	}

	double* flat = static_cast<double*>(
		LNLIB_alloc(static_cast<std::size_t>(total_size), sizeof(double)));
	if (flat == nullptr) {
		return;
	}

	for (int i = 0; i < n; ++i) {
		for (int j = 0; j < n; ++j) {
			// NOTE: the source used to be out_matrix[i][j] -- the *output*
			// pointer-to-pointer, which is indeterminate on entry. Reading it
			// dereferenced whatever happened to be in the caller's slot.
			flat[i * n + j] = result[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
		}
	}

	*out_matrix = flat;
	if (out_rows != nullptr) {
		*out_rows = n;
	}
	if (out_cols != nullptr) {
		*out_cols = n;
	}
}
