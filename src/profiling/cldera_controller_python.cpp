#include "cldera_controller_python.hpp"

#include "cldera_controller.hpp"
#include "cldera_profiling_context.hpp"
#include "cldera_profiling_archive.hpp"
#include "stats/cldera_field_single_rank.hpp"
#include "cldera_field.hpp"
#include "cldera_field_layout.hpp"
#include "cldera_data_type.hpp"
#include "cldera_profiling_types.hpp"
#include "cldera_time_stamp.hpp"
#include "cldera_annual_mean.hpp"

#include <ekat/ekat_assert.hpp>
#include <ekat/ekat_parameter_list.hpp>

#include <pybind11/embed.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <limits>
#include <memory>
#include <map>
#include <vector>

namespace py = pybind11;

namespace cldera {

static py::scoped_interpreter* py_guard = nullptr;

PYBIND11_EMBEDDED_MODULE(sctrctrl_bindings, m) {
  py::enum_<cldera::DataType>(m, "DataType")
    .value("Invalid", cldera::DataType::Invalid)
    .value("RealType", cldera::DataType::RealType)
    .value("IntType", cldera::DataType::IntType)
    .export_values();

  py::class_<cldera::FieldLayout>(m, "FieldLayout")
    .def("dims", &cldera::FieldLayout::dims)
    .def("names", &cldera::FieldLayout::names)
    .def("rank", &cldera::FieldLayout::rank)
    .def("size", &cldera::FieldLayout::size)
    .def("to_string", &cldera::FieldLayout::to_string);

  py::class_<cldera::Field>(m, "Field")
    .def("name", &cldera::Field::name)
    .def("layout", &cldera::Field::layout, py::return_value_policy::reference_internal)
    .def("data_type", &cldera::Field::data_type)
    .def("nparts", &cldera::Field::nparts)
    .def("part_dim", &cldera::Field::part_dim)
    .def("part_offset", &cldera::Field::part_offset)
    .def("committed", &cldera::Field::committed);

  py::class_<cldera::Controller>(m, "Controller")
    .def("is_ctrl_time", &cldera::Controller::is_ctrl_time)
    .def("is_interval_start", &cldera::Controller::is_interval_start)
    .def("get_ctrl_hist_at", &cldera::Controller::get_ctrl_hist_at)
    .def("get_intervals", &cldera::Controller::get_intervals, py::return_value_policy::reference_internal)
    .def("get_controllers", &cldera::Controller::get_controllers, py::return_value_policy::reference_internal)
    .def("get_inj_names", &cldera::Controller::get_inj_names)
    .def("get_inj_lats", &cldera::Controller::get_inj_lats)
    .def("get_inj_lons", &cldera::Controller::get_inj_lons)
    .def("get_inj_alts", &cldera::Controller::get_inj_alts)
    .def("get_inj_transfer_funcs", &cldera::Controller::get_inj_transfer_funcs)
    .def("get_feedback_stats", &cldera::Controller::get_feedback_stats)
    .def("get_start_ymd", &cldera::Controller::get_start_ymd)
    .def("get_start_tod", &cldera::Controller::get_start_tod)
    .def("get_end_ymd", &cldera::Controller::get_end_ymd)
    .def("get_end_tod", &cldera::Controller::get_end_tod)
    .def("get_case_start_ymd", &cldera::Controller::get_case_start_ymd)
    .def("get_case_start_tod", &cldera::Controller::get_case_start_tod)
    .def("has_case_start", &cldera::Controller::has_case_start)
    .def("get_start_mode", &cldera::Controller::get_start_mode)
    .def("get_start_years_after_case_start", &cldera::Controller::get_start_years_after_case_start)
    .def("get_filename", &cldera::Controller::get_filename)
    .def("is_first_call_of_run", &cldera::Controller::is_first_call_of_run)
    .def("get_run_start_ymd", &cldera::Controller::get_run_start_ymd)
    .def("get_run_start_tod", &cldera::Controller::get_run_start_tod)
    .def("run", &cldera::Controller::operator());

  py::class_<cldera::IntervalDef>(m, "IntervalDef")
    .def_readonly("name", &cldera::IntervalDef::name)
    .def_readonly("start_mmdd", &cldera::IntervalDef::start_mmdd)
    .def_readonly("end_mmdd", &cldera::IntervalDef::end_mmdd)
    .def_readonly("span_days", &cldera::IntervalDef::span_days);

  py::class_<cldera::ControllerDef>(m, "ControllerDef")
    .def_readonly("name", &cldera::ControllerDef::name)
    .def_readonly("interval", &cldera::ControllerDef::interval)
    .def_readonly("type", &cldera::ControllerDef::type)
    .def_readonly("const_val", &cldera::ControllerDef::const_val)
    .def_readonly("gains", &cldera::ControllerDef::gains)
    .def_readonly("field", &cldera::ControllerDef::field)
    .def_readonly("stat", &cldera::ControllerDef::stat)
    .def_readonly("refval", &cldera::ControllerDef::refval)
    .def_readonly("proj", &cldera::ControllerDef::proj)
    .def_readonly("ff_type", &cldera::ControllerDef::ff_type)
    .def_readonly("ff_val", &cldera::ControllerDef::ff_val)
    .def_readonly("cnstr_defs", &cldera::ControllerDef::cnstr_defs)
    .def_readonly("has_refval", &cldera::ControllerDef::has_refval)
    .def_readonly("ref_offset", &cldera::ControllerDef::ref_offset)
    .def_readonly("init_annual_mean", &cldera::ControllerDef::init_annual_mean)
    .def_readonly("ff_start_year", &cldera::ControllerDef::ff_start_year)
    .def_readonly("fb_start_year", &cldera::ControllerDef::fb_start_year)
    .def_readonly("min_out", &cldera::ControllerDef::min_out)
    .def_readonly("max_out", &cldera::ControllerDef::max_out)
    .def_readonly("min_coverage", &cldera::ControllerDef::min_coverage)
    // BMW Dec 2026 (ARISE): feedback stats (T0, T1, T2) and the numeric parameters
    .def_readonly("stats", &cldera::ControllerDef::stats)
    .def_readonly("arise_params", &cldera::ControllerDef::arise_params);

  py::class_<cldera::FieldSingleRank, std::shared_ptr<cldera::FieldSingleRank>>(m, "FieldSingleRank")
    .def("name", &cldera::FieldSingleRank::name)
    .def("type", &cldera::FieldSingleRank::type)
    .def("get_stat_field", &cldera::FieldSingleRank::get_stat_field,
         py::return_value_policy::reference_internal)
    .def("stat_data_real_view", [](const cldera::FieldSingleRank& s) {
      const auto& f = s.get_stat_field();
      EKAT_REQUIRE_MSG(f.committed(),
          "[CLDERA] Stat field must be committed before accessing data.\n");
      EKAT_REQUIRE_MSG(f.data_type() == cldera::RealType,
          "[CLDERA] Stat field data_type must be RealType.\n");
      EKAT_REQUIRE_MSG(f.nparts() == 1,
          "[CLDERA] Stat field must have a single part.\n");
      auto view = f.view<const cldera::Real>();
      const ssize_t n = view.extent(0);
      auto base = py::cast(&s, py::return_value_policy::reference);
      auto arr = py::array_t<cldera::Real>(
        {n},
        {static_cast<ssize_t>(sizeof(cldera::Real))},
        view.data(),
        base
      );
      arr.attr("setflags")(false);
      return arr;
    })
    .def("stat_data_int_view", [](const cldera::FieldSingleRank& s) {
      const auto& f = s.get_stat_field();
      EKAT_REQUIRE_MSG(f.committed(),
          "[CLDERA] Stat field must be committed before accessing data.\n");
      EKAT_REQUIRE_MSG(f.data_type() == cldera::IntType,
          "[CLDERA] Stat field data_type must be IntType.\n");
      EKAT_REQUIRE_MSG(f.nparts() == 1,
          "[CLDERA] Stat field must have a single part.\n");
      auto view = f.view<const int>();
      const ssize_t n = view.extent(0);
      auto base = py::cast(&s, py::return_value_policy::reference);
      auto arr = py::array_t<int>(
        {n},
        {static_cast<ssize_t>(sizeof(int))},
        view.data(),
        base
      );
      arr.attr("setflags")(false);
      return arr;
    });
}

void call_python_controller_hook (ProfilingContext& c,
                                  Controller& ctrl,
                                  const int ymd,
                                  const int tod,
                                  std::vector<double>& out_mass_inj)
{

  // Non-root ranks don't need to call controller
  const auto& comm = c.get_comm();
  if (!comm.am_i_root()) {
    return;
  }

  static constexpr const char* module_name = "sctrctrl";
  static constexpr const char* function_name = "run_controller";

  // Spin up Python interpreter (lifetime managed via controller_finalize_python()).
  if (!py_guard) {
    py_guard = new py::scoped_interpreter();
  }

  try {
    py::gil_scoped_acquire gil;
    py::module_::import("sctrctrl_bindings");
    py::module_ mod = py::module_::import(module_name);
    py::object func = mod.attr(function_name);

    using stat_ptr_t = std::shared_ptr<FieldStat>;
    using requests_t = std::map<std::string,std::vector<stat_ptr_t>>;
    std::vector<std::shared_ptr<FieldSingleRank>> singlerank_stats;

    if (c.has_data("requests")) {
      auto& requests = c.get<requests_t>("requests");
      for (auto& it : requests) {
        for (auto& stat : it.second) {
          if (stat->type() != "singlerank") {
            continue;
          }

          // Explicitly downcast from FieldStat so that pybind can access FieldSingleRank methods
          auto sr = std::dynamic_pointer_cast<FieldSingleRank>(stat);
          if (sr) {
            singlerank_stats.push_back(sr);
          }
        }
      }
    }

    // Append cached static SingleRank stats (gids/area) if available
    if (c.has_data("controller_static_singlerank")) {
      auto& cached = c.get<std::vector<std::shared_ptr<FieldSingleRank>>>("controller_static_singlerank");
      for (auto& s : cached) {
        if (s) { singlerank_stats.push_back(s); }
      }
    }

    // Pull SingleRankStat pointers into a Python list
    py::list singlerank_list;
    for (auto& sr : singlerank_stats) {
      singlerank_list.append(py::cast(sr));
    }

    // BMW: also pass the latest values of all (non-singlerank) stats as a plain dict
    //      {stat_name: list of floats}. Global stats such as masked integrals over the
    //      global mask (e.g. TREFHT_glb = global-mean 2m temperature) are already
    //      all-reduced, so they are identical on every rank and need no gather.
    //      Real stats only; int stats are skipped.
    py::dict stats_dict;
    if (c.has_data("requests")) {
      auto& requests = c.get<requests_t>("requests");
      for (auto& it : requests) {
        for (auto& stat : it.second) {
          if (stat->type() == "singlerank") {
            continue;
          }
          const auto& sf = stat->get_stat_field();
          if (not sf.committed() or sf.data_type()!=RealType or sf.nparts()!=1) {
            continue;
          }
          auto v = sf.view<const Real>();
          const int n = sf.layout().size();
          py::list vals;
          for (int i=0; i<n; ++i) {
            vals.append(v(i));
          }
          stats_dict[py::str(stat->name())] = vals;
        }
      }
    }

    // BMW (G6-1.5K-HiLLA): annual means of the controller feedback stats, keyed as
    //   "<stat>_annmean": {year, mean, nsamples, coverage}            (last CLOSED year)
    //   "<stat>_annmean_open": {year, nsamples, partial_mean}         (current, open year)
    // and the accumulator's time step and restart file (if one was read this run).
    py::dict annual;
    if (c.has_data("annual_mean")) {
      const auto& am = c.get<AnnualMeanAccumulator>("annual_mean");
      for (const auto& s : am.stats()) {
        py::dict closed;
        closed["year"] = s.closed_year;
        closed["mean"] = s.closed_mean;
        closed["nsamples"] = s.closed_nsamples;
        closed["coverage"] = s.closed_coverage;
        annual[py::str(s.name + "_annmean")] = closed;
        py::dict open;
        open["year"] = s.year;
        open["nsamples"] = s.nsamples;
        open["partial_mean"] = s.nsamples>0 ? s.sum/s.nsamples : std::numeric_limits<double>::quiet_NaN();
        annual[py::str(s.name + "_annmean_open")] = open;
      }
      annual["dt_seconds"] = am.dt_seconds();
      annual["restart_file_read"] = am.loaded_file();
      annual["history_start"] = am.history_start().to_string();
    }
    stats_dict["__annual__"] = annual;

    // Call controller interface, get back mass injections.
    // For backward compatibility, pass the stats dict as a keyword argument only if
    // the python function accepts it.
    py::object result;
    py::module_ inspect = py::module_::import("inspect");
    py::object sig = inspect.attr("signature")(func);
    py::object params = sig.attr("parameters");
    if (params.attr("__contains__")(py::str("stats")).cast<bool>()) {
      result = func(py::cast(&ctrl, py::return_value_policy::reference),
                    singlerank_list, ymd, tod, py::arg("stats")=stats_dict);
    } else {
      result = func(py::cast(&ctrl, py::return_value_policy::reference),
                    singlerank_list, ymd, tod);
    }
    if (!result.is_none()) {
      out_mass_inj = result.cast<std::vector<double>>();
    }
  } catch (const py::error_already_set& e) {
    EKAT_ERROR_MSG(std::string("[CLDERA] Python error in controller hook:\n") + e.what());
  }
}

void controller_finalize_python()
{
  if (py_guard) {
    delete py_guard;
    py_guard = nullptr;
  }
}

} // namespace cldera
