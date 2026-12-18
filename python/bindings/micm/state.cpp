// Copyright (C) 2023-2026 University Corporation for Atmospheric Research
// SPDX-License-Identifier: Apache-2.0
#include "../common.hpp"

#include <musica/micm/micm.hpp>
#include <musica/micm/micm_c_interface.hpp>
#include <musica/micm/state.hpp>
#include <musica/micm/state_c_interface.hpp>

#include <pybind11/numpy.h>

#include <cstdint>

namespace py = pybind11;

namespace
{
  // A NumPy array of the values of a vector, without copying them. The array keeps `owner`
  // alive, which must own the vector.
  py::array_t<double> ViewOf(std::vector<double> &values, const py::object &owner)
  {
    return py::array_t<double>(
        { static_cast<py::ssize_t>(values.size()) }, { static_cast<py::ssize_t>(sizeof(double)) }, values.data(), owner);
  }
}  // namespace

void bind_micm_state(py::module_ &m)
{
  // The fields of a NumPy view of the conditions, named as the Python Conditions class names them
  PYBIND11_NUMPY_DTYPE_EX(micm::Conditions, temperature_, "temperature", pressure_, "pressure", air_density_, "air_density");

  py::class_<musica::State, std::unique_ptr<musica::State, std::function<void(musica::State *)>>>(m, "_State")
      .def("number_of_grid_cells", [](musica::State &state) { return state.NumberOfGridCells(); })
      .def_property(
          "conditions",
          [](musica::State &state) { return state.GetConditions(); },
          nullptr,
          // The view borrows the state's storage, so it must not outlive the state.
          py::keep_alive<0, 1>(),
          "view of conditions structs for each grid cell")
      .def_property(
          "concentrations",
          [](musica::State &state) -> std::vector<double> & { return state.GetOrderedConcentrations(); },
          nullptr,
          "native 1D list of concentrations, ordered by species and grid cell according to matrix type")
      .def_property(
          "user_defined_rate_parameters",
          [](musica::State &state) -> std::vector<double> & { return state.GetOrderedRateParameters(); },
          nullptr,
          "native 1D list of user-defined rate parameters, ordered by parameter and grid cell according to matrix type")
      .def(
          "concentrations_array",
          [](py::object self) { return ViewOf(self.cast<musica::State &>().GetOrderedConcentrations(), self); },
          "NumPy view of the native 1D list of concentrations. A solve can move the concentrations, so get the view "
          "again after a solve.")
      .def(
          "user_defined_rate_parameters_array",
          [](py::object self) { return ViewOf(self.cast<musica::State &>().GetOrderedRateParameters(), self); },
          "NumPy view of the native 1D list of user-defined rate parameters")
      .def(
          "conditions_array",
          [](py::object self)
          {
            std::span<micm::Conditions> conditions = self.cast<musica::State &>().GetConditions();
            return py::array_t<micm::Conditions>(
                { static_cast<py::ssize_t>(conditions.size()) },
                { static_cast<py::ssize_t>(sizeof(micm::Conditions)) },
                conditions.data(),
                self);
          },
          "NumPy view of the conditions of each grid cell, with the fields temperature, pressure and air_density")
      .def_property_readonly(
          "address",
          [](musica::State &state) { return reinterpret_cast<std::uintptr_t>(&state); },
          "address of the state, for functions of the MUSICA C API")
      .def("concentration_strides", [](musica::State &state) { return state.GetConcentrationsStrides(); })
      .def(
          "user_defined_rate_parameter_strides",
          [](musica::State &state) { return state.GetUserDefinedRateParametersStrides(); });
}