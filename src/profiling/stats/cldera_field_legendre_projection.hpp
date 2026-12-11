#ifndef CLDERA_FIELD_LEGENDRE_PROJECTION_HPP
#define CLDERA_FIELD_LEGENDRE_PROJECTION_HPP

#include "profiling/stats/cldera_field_stat.hpp"

#include <ekat/mpi/ekat_comm.hpp>
#include <ekat/ekat_parameter_list.hpp>

namespace cldera {

/*
 * BMW Dec 2026 (ARISE-like controller): area-weighted global mean of a horizontal field
 * times a Legendre polynomial of sin(lat),
 *
 *     stat = sum_i f_i P_n(sin lat_i) area_i / sum_i area_i ,
 *
 *   P0 = 1,  P1(x) = x,  P2(x) = (3 x^2 - 1)/2.
 *
 * With f = TREFHT this gives the ARISE/Kravitz et al. (2017) temperature metrics in their
 * "plain mean" form: T0 = <T>, T1 = <T sin(lat)>, T2 = <T P2(sin lat)>, the same as
 * sctr.utils_data.calc_projection_L0/L1/L2 used for the offline targets.
 *
 * Parameters:
 *   order : 0, 1 or 2 (required)
 * Aux fields: "lat" (radians, as registered by EAM) and "area" (any units; only ratios matter).
 * The field must be a Real field with layout (ncol) (one value per column). Result: a scalar
 * (one Real), identical on all ranks (all-reduced), as needed by the controller's
 * annual-mean accumulator.
 */
class FieldLegendreProjection : public FieldScalarStat
{
public:
  FieldLegendreProjection (const ekat::Comm& comm, const ekat::ParameterList& pl);

  std::string type () const override { return "legendre_projection"; }

  std::vector<std::string> get_aux_fields_names () const override {
    return {"lat", "area"};
  }

  DataType stat_data_type () const override { return DataType::RealType; }

  int order () const { return m_order; }

  // P_n(x), x = sin(lat)
  static Real legendre (const int n, const Real x);

protected:
  void set_aux_fields_impl () override;
  void compute_impl () override;

  int   m_order;
  Field m_lat, m_area;
  Real  m_total_area = 0;
};

} // namespace cldera

#endif // CLDERA_FIELD_LEGENDRE_PROJECTION_HPP
