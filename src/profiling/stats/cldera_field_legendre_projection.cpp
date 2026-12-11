#include "profiling/stats/cldera_field_legendre_projection.hpp"
#include "profiling/cldera_mpi_timing_wrappers.hpp"

#include <cmath>

namespace cldera {

FieldLegendreProjection::
FieldLegendreProjection (const ekat::Comm& comm, const ekat::ParameterList& pl)
 : FieldScalarStat (comm,pl)
 , m_order (pl.get<int>("order"))
{
  EKAT_REQUIRE_MSG (m_order>=0 and m_order<=2,
      "[FieldLegendreProjection] Error! 'order' must be 0, 1 or 2.\n"
      " - stat name: " + name() + "\n"
      " - order    : " + std::to_string(m_order) + "\n");
}

Real FieldLegendreProjection::
legendre (const int n, const Real x)
{
  switch (n) {
    case 0: return 1;
    case 1: return x;
    case 2: return 0.5*(3*x*x - 1);
  }
  EKAT_ERROR_MSG ("[FieldLegendreProjection] Error! Unsupported Legendre order " + std::to_string(n) + "\n");
}

void FieldLegendreProjection::
set_aux_fields_impl ()
{
  m_lat  = m_aux_fields.at("lat");
  m_area = m_aux_fields.at("area");

  EKAT_REQUIRE_MSG (m_field.nparts()==m_lat.nparts() and m_field.nparts()==m_area.nparts(),
      "[FieldLegendreProjection] Error! Field, lat and area must have the same number of parts.\n"
      " - stat name   : " + name() + "\n"
      " - field nparts: " + std::to_string(m_field.nparts()) + "\n"
      " - lat nparts  : " + std::to_string(m_lat.nparts()) + "\n"
      " - area nparts : " + std::to_string(m_area.nparts()) + "\n");
  EKAT_REQUIRE_MSG (m_field.layout().rank()==1 and m_field.layout().names()[0]=="ncol",
      "[FieldLegendreProjection] Error! The field must have layout (ncol).\n"
      " - stat name   : " + name() + "\n"
      " - field layout: " + m_field.layout().to_string() + "\n");
  EKAT_REQUIRE_MSG (m_field.data_type()==DataType::RealType,
      "[FieldLegendreProjection] Error! The field must be a Real field.\n"
      " - stat name: " + name() + "\n");

  // Total area (Kahan sum), all-reduced once: the denominator of the area-weighted mean
  Real sum = 0, c = 0, y, t;
  for (int p=0; p<m_area.nparts(); ++p) {
    const int ncols = m_area.part_layout(p).size();
    EKAT_REQUIRE_MSG (m_lat.part_layout(p).size()==ncols and m_field.part_layout(p).extent("ncol")==ncols,
        "[FieldLegendreProjection] Error! Field, lat and area have different sizes in part "
        + std::to_string(p) + ".\n - stat name: " + name() + "\n");
    const auto a = m_area.part_data<const Real>(p);
    for (int i=0; i<ncols; ++i) {
      y = a[i] - c;
      t = sum + y;
      c = (t - sum) - y;
      sum = t;
    }
  }
  track_mpi_all_reduce(m_comm,&sum,&m_total_area,1,MPI_SUM,name()+"_initialize");
  EKAT_REQUIRE_MSG (m_total_area>0,
      "[FieldLegendreProjection] Error! Total area must be positive.\n"
      " - stat name : " + name() + "\n");
}

void FieldLegendreProjection::
compute_impl ()
{
  EKAT_REQUIRE_MSG (m_aux_fields_set,
      "[FieldLegendreProjection] Error! lat/area aux fields not set.\n - stat name: " + name() + "\n");

  Real sum = 0, c = 0, y, t;
  for (int p=0; p<m_field.nparts(); ++p) {
    const int ncols = m_field.part_layout(p).extent("ncol");
    const auto f   = m_field.part_data<const Real>(p);
    const auto lat = m_lat.part_data<const Real>(p);
    const auto a   = m_area.part_data<const Real>(p);
    for (int i=0; i<ncols; ++i) {
      y = f[i]*legendre(m_order,std::sin(lat[i]))*a[i] - c;
      t = sum + y;
      c = (t - sum) - y;
      sum = t;
    }
  }
  Real global = 0;
  track_mpi_all_reduce(m_comm,&sum,&global,1,MPI_SUM,name());
  m_stat_field.data_nonconst<Real>()[0] = global / m_total_area;
}

} // namespace cldera
