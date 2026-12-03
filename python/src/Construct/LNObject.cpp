/*
 * Author:
 * 2025/11/23 - Yuqing Liang (BIMCoder Liang)
 * bim.frankliang@foxmail.com
 * 
 *
 * Use of this source code is governed by a LGPL-2.1 license that can be found in
 * the LICENSE file.
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "LNObject.h"
#include "XYZ.h"
#include "XYZW.h"
#include "UV.h"
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace py = pybind11;

/*
 * NOTE ON CONTAINER MEMBERS
 * -------------------------
 * The pybind11 STL caster turns a std::vector member into a fresh Python list
 * on every attribute read. Def_readwrite therefore supports whole-list
 * assignment, but NOT in-place mutation:
 *
 *     curve.ControlPoints.append(p)   # no effect
 *     curve.KnotVector = [0, 0, 1, 1] # works
 *
 * The explicit helpers bound below (append_control_point, set_knot, ...) mutate
 * the real container, and each class docstring spells the rule out.
 */

void cstrObject(py::module_&m)
{
    py::class_<LNLib::LN_BezierCurve<LNLib::XYZ>>(m, "LN_BezierCurve_XYZ",
        "Bezier curve of non-rational points.\n\n"
        "ControlPoints is exposed as a copy: assign the whole list to change it.")
        .def(py::init<>())
        .def_readwrite("Degree", &LNLib::LN_BezierCurve<LNLib::XYZ>::Degree)
        .def_readwrite("ControlPoints", &LNLib::LN_BezierCurve<LNLib::XYZ>::ControlPoints)
        .def("append_control_point", [](LNLib::LN_BezierCurve<LNLib::XYZ>& self, const LNLib::XYZ& cp) {
            self.ControlPoints.push_back(cp);
        }, py::arg("control_point"))
        .def("set_control_point", [](LNLib::LN_BezierCurve<LNLib::XYZ>& self, std::size_t index, const LNLib::XYZ& cp) {
            self.ControlPoints.at(index) = cp;
        }, py::arg("index"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BezierCurve<LNLib::XYZ>& self) {
            self.ControlPoints.clear();
        });

    py::class_<LNLib::LN_BezierCurve<LNLib::XYZW>>(m, "LN_BezierCurve_XYZW",
        "Bezier curve of rational (homogeneous) points.\n\n"
        "ControlPoints is exposed as a copy: assign the whole list to change it.")
        .def(py::init<>())
        .def_readwrite("Degree", &LNLib::LN_BezierCurve<LNLib::XYZW>::Degree)
        .def_readwrite("ControlPoints", &LNLib::LN_BezierCurve<LNLib::XYZW>::ControlPoints)
        .def("append_control_point", [](LNLib::LN_BezierCurve<LNLib::XYZW>& self, const LNLib::XYZW& cp) {
            self.ControlPoints.push_back(cp);
        }, py::arg("control_point"))
        .def("set_control_point", [](LNLib::LN_BezierCurve<LNLib::XYZW>& self, std::size_t index, const LNLib::XYZW& cp) {
            self.ControlPoints.at(index) = cp;
        }, py::arg("index"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BezierCurve<LNLib::XYZW>& self) {
            self.ControlPoints.clear();
        });

    // BezierSurface methods take a LN_BezierSurface<T>; without these bindings
    // no Python object could ever be passed in and every call raised TypeError.
    py::class_<LNLib::LN_BezierSurface<LNLib::XYZ>>(m, "LN_BezierSurface_XYZ",
        "Bezier surface of non-rational points.\n\n"
        "ControlPoints is a list of rows and is exposed as a copy.")
        .def(py::init<>())
        .def_readwrite("DegreeU", &LNLib::LN_BezierSurface<LNLib::XYZ>::DegreeU)
        .def_readwrite("DegreeV", &LNLib::LN_BezierSurface<LNLib::XYZ>::DegreeV)
        .def_readwrite("ControlPoints", &LNLib::LN_BezierSurface<LNLib::XYZ>::ControlPoints)
        .def("set_control_point", [](LNLib::LN_BezierSurface<LNLib::XYZ>& self, std::size_t row, std::size_t col, const LNLib::XYZ& cp) {
            self.ControlPoints.at(row).at(col) = cp;
        }, py::arg("row"), py::arg("col"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BezierSurface<LNLib::XYZ>& self) {
            self.ControlPoints.clear();
        });

    py::class_<LNLib::LN_BezierSurface<LNLib::XYZW>>(m, "LN_BezierSurface_XYZW",
        "Bezier surface of rational (homogeneous) points.\n\n"
        "ControlPoints is a list of rows and is exposed as a copy.")
        .def(py::init<>())
        .def_readwrite("DegreeU", &LNLib::LN_BezierSurface<LNLib::XYZW>::DegreeU)
        .def_readwrite("DegreeV", &LNLib::LN_BezierSurface<LNLib::XYZW>::DegreeV)
        .def_readwrite("ControlPoints", &LNLib::LN_BezierSurface<LNLib::XYZW>::ControlPoints)
        .def("set_control_point", [](LNLib::LN_BezierSurface<LNLib::XYZW>& self, std::size_t row, std::size_t col, const LNLib::XYZW& cp) {
            self.ControlPoints.at(row).at(col) = cp;
        }, py::arg("row"), py::arg("col"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BezierSurface<LNLib::XYZW>& self) {
            self.ControlPoints.clear();
        });

    py::class_<LNLib::LN_BsplineCurve<LNLib::XYZ>>(m, "LN_BsplineCurve_XYZ",
        "B-spline curve of non-rational points.\n\n"
        "KnotVector and ControlPoints are exposed as copies: assign the whole\n"
        "list, or use append_knot / append_control_point.")
        .def(py::init<>())
        .def_readwrite("Degree", &LNLib::LN_BsplineCurve<LNLib::XYZ>::Degree)
        .def_readwrite("KnotVector", &LNLib::LN_BsplineCurve<LNLib::XYZ>::KnotVector)
        .def_readwrite("ControlPoints", &LNLib::LN_BsplineCurve<LNLib::XYZ>::ControlPoints)
        .def("append_knot", [](LNLib::LN_BsplineCurve<LNLib::XYZ>& self, double knot) {
            self.KnotVector.push_back(knot);
        }, py::arg("knot"))
        .def("append_control_point", [](LNLib::LN_BsplineCurve<LNLib::XYZ>& self, const LNLib::XYZ& cp) {
            self.ControlPoints.push_back(cp);
        }, py::arg("control_point"))
        .def("clear", [](LNLib::LN_BsplineCurve<LNLib::XYZ>& self) {
            self.KnotVector.clear();
            self.ControlPoints.clear();
        });

    py::class_<LNLib::LN_BsplineCurve<LNLib::XYZW>>(m, "LN_NurbsCurve", py::module_local(),
        "NURBS curve (homogeneous control points).\n\n"
        "KnotVector and ControlPoints are exposed as copies: use whole-list\n"
        "assignment or the append_/set_ helpers, never list.append().")
        .def(py::init<>())
        .def_readwrite("Degree", &LNLib::LN_BsplineCurve<LNLib::XYZW>::Degree)
        .def_readwrite("KnotVector", &LNLib::LN_BsplineCurve<LNLib::XYZW>::KnotVector)
        .def_readwrite("ControlPoints", &LNLib::LN_BsplineCurve<LNLib::XYZW>::ControlPoints)
        .def("append_knot", [](LNLib::LN_BsplineCurve<LNLib::XYZW>& self, double knot) {
            self.KnotVector.push_back(knot);
        }, py::arg("knot"))
        .def("set_knot", [](LNLib::LN_BsplineCurve<LNLib::XYZW>& self, std::size_t index, double knot) {
            self.KnotVector.at(index) = knot;
        }, py::arg("index"), py::arg("knot"))
        .def("append_control_point", [](LNLib::LN_BsplineCurve<LNLib::XYZW>& self, const LNLib::XYZW& cp) {
            self.ControlPoints.push_back(cp);
        }, py::arg("control_point"))
        .def("set_control_point", [](LNLib::LN_BsplineCurve<LNLib::XYZW>& self, std::size_t index, const LNLib::XYZW& cp) {
            self.ControlPoints.at(index) = cp;
        }, py::arg("index"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BsplineCurve<LNLib::XYZW>& self) {
            self.KnotVector.clear();
            self.ControlPoints.clear();
        });

    // Every function in the NurbsSurface binding takes or returns
    // LN_NurbsSurface; without this registration the whole surface API raised
    // TypeError on every call.
    py::class_<LNLib::LN_BsplineSurface<LNLib::XYZW>>(m, "LN_NurbsSurface", py::module_local(),
        "NURBS surface (homogeneous control points).\n\n"
        "KnotVectorU/V and ControlPoints are exposed as copies: use whole-list\n"
        "assignment or the set_/append_ helpers.")
        .def(py::init<>())
        .def_readwrite("DegreeU", &LNLib::LN_BsplineSurface<LNLib::XYZW>::DegreeU)
        .def_readwrite("DegreeV", &LNLib::LN_BsplineSurface<LNLib::XYZW>::DegreeV)
        .def_readwrite("KnotVectorU", &LNLib::LN_BsplineSurface<LNLib::XYZW>::KnotVectorU)
        .def_readwrite("KnotVectorV", &LNLib::LN_BsplineSurface<LNLib::XYZW>::KnotVectorV)
        .def_readwrite("ControlPoints", &LNLib::LN_BsplineSurface<LNLib::XYZW>::ControlPoints)
        .def("append_knot_u", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self, double knot) {
            self.KnotVectorU.push_back(knot);
        }, py::arg("knot"))
        .def("append_knot_v", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self, double knot) {
            self.KnotVectorV.push_back(knot);
        }, py::arg("knot"))
        .def("set_knot_u", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self, std::size_t index, double knot) {
            self.KnotVectorU.at(index) = knot;
        }, py::arg("index"), py::arg("knot"))
        .def("set_knot_v", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self, std::size_t index, double knot) {
            self.KnotVectorV.at(index) = knot;
        }, py::arg("index"), py::arg("knot"))
        .def("set_control_point", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self, std::size_t row, std::size_t col, const LNLib::XYZW& cp) {
            self.ControlPoints.at(row).at(col) = cp;
        }, py::arg("row"), py::arg("col"), py::arg("control_point"))
        .def("clear", [](LNLib::LN_BsplineSurface<LNLib::XYZW>& self) {
            self.KnotVectorU.clear();
            self.KnotVectorV.clear();
            self.ControlPoints.clear();
        });

    py::class_<LNLib::LN_Mesh>(m, "LN_Mesh",
        "Triangulation result. All members are list-of-row copies; treat as read-only.")
        .def(py::init<>())
        .def_readwrite("Vertices", &LNLib::LN_Mesh::Vertices)
        .def_readwrite("Faces", &LNLib::LN_Mesh::Faces)
        .def_readwrite("UVs", &LNLib::LN_Mesh::UVs)
        .def_readwrite("UVIndices", &LNLib::LN_Mesh::UVIndices)
        .def_readwrite("Normals", &LNLib::LN_Mesh::Normals)
        .def_readwrite("NormalIndices", &LNLib::LN_Mesh::NormalIndices);

    py::class_<LNLib::LN_ArcInfo>(m, "LN_ArcInfo")
        .def(py::init<>())
        .def_readwrite("Radius", &LNLib::LN_ArcInfo::Radius)
        .def_readwrite("Center", &LNLib::LN_ArcInfo::Center)
        .def_readwrite("IsCircle", &LNLib::LN_ArcInfo::IsCircle);

    py::class_<LNLib::LN_BoundingBox3d>(m, "LN_BoundingBox3d")
        .def(py::init<>())
        .def_readwrite("MinPoint", &LNLib::LN_BoundingBox3d::MinPoint)
        .def_readwrite("MaxPoint", &LNLib::LN_BoundingBox3d::MaxPoint)
        .def("Intersects", &LNLib::LN_BoundingBox3d::Intersects);

    py::class_<LNLib::LN_OrientedBoundingBox3d>(m, "LN_OrientedBoundingBox3d")
        .def(py::init<>())
        .def_readwrite("Center", &LNLib::LN_OrientedBoundingBox3d::Center)
        .def_property("Axes",
            [](const LNLib::LN_OrientedBoundingBox3d& self) {
                return std::vector<LNLib::XYZ>{self.Axes[0], self.Axes[1], self.Axes[2]};
            },
            [](LNLib::LN_OrientedBoundingBox3d& self, const std::vector<LNLib::XYZ>& val) {
                if (val.size() != 3) throw std::runtime_error("Axes size must be 3");
                self.Axes[0] = val[0];
                self.Axes[1] = val[1];
                self.Axes[2] = val[2];
            })
        .def_property("HalfExtents",
            [](const LNLib::LN_OrientedBoundingBox3d& self) {
                return std::vector<double>{self.HalfExtents[0], self.HalfExtents[1], self.HalfExtents[2]};
            },
            [](LNLib::LN_OrientedBoundingBox3d& self, const std::vector<double>& val) {
                if (val.size() != 3) throw std::runtime_error("HalfExtents size must be 3");
                self.HalfExtents[0] = val[0];
                self.HalfExtents[1] = val[1];
                self.HalfExtents[2] = val[2];
            });
}
