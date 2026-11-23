#ifndef CLDERA_FIELD_STAT_HPP
#define CLDERA_FIELD_STAT_HPP

#include "profiling/cldera_field.hpp"
#include "profiling/cldera_profiling_types.hpp"

#include "timing/cldera_timing_session.hpp"

#include <ekat/util/ekat_factory.hpp>
#include <ekat/ekat_parameter_list.hpp>
#include <ekat/mpi/ekat_comm.hpp>

#include <sstream>

namespace cldera {

class FieldStat
{
public:
  FieldStat (const ekat::Comm& comm,
             const ekat::ParameterList& pl)
   : m_params (pl)
   , m_comm (comm)
  {
    m_name = m_params.get("name",pl.name());
  }

  virtual ~FieldStat () = default;

  // The name of this field stat
  std::string name () const { return m_name; }

  // Unlike the previous, this should be the same for all instances of the same type
  virtual std::string type () const = 0;

  // Given a field, return the layout that the computed stat will have
  virtual FieldLayout stat_layout (const FieldLayout& field_layout) const = 0;

  // If derived stats need auxiliary fields, they need to override this
  virtual std::vector<std::string> get_aux_fields_names () const { return {}; }

  void set_aux_fields (const std::map<std::string,Field>& fields);

  template<typename... Fs>
  void set_aux_fields (const Fs&... fields);

  void set_field (const Field& f);

  // Compute the stat field
  Field compute (const TimeStamp& timestamp);

  // NOTE: For most stats, the stat data type matches the field one, but it might not be.
  //       E.g., a stat that stores max location would have stat data type IntType,
  //       regardless of the field data type. So make method virtual, to allow flexibility.
  virtual DataType stat_data_type() const;

  const Field& get_stat_field () const { return m_stat_field; }

  const std::map<std::string,Field>& get_aux_fields () const { return m_aux_fields; }

  // Virtual, in case derived classes need to add more stuff
  virtual void create_stat_field ();

protected:
  // ------------------ Metadata of the stat field ------------------ //
  // These are used by set_stat_metadata to fill the attributes of m_stat_field
  // (units, long_name, history, cell_methods, source_field), which end up as
  // NetCDF variable attributes in the output files.

  // Units of the stat. Default: same as the input field. Return "" if unknown.
  virtual std::string compute_units () const { return m_field.units(); }

  // Long name of the stat. Default: same as the input field. Return "" if unknown.
  virtual std::string compute_long_name () const { return m_field.long_name(); }

  // Short description of the operation, including its key parameters,
  // e.g. "vertical_contraction[levels=0-71, weight=pdel, average]".
  virtual std::string describe () const { return type(); }

  // CF cell_methods entry for this operation (e.g. "lev: mean"), or "".
  virtual std::string cell_method () const { return ""; }

  // Sets units/long_name/history/cell_methods/source_field on m_stat_field.
  // Called at the end of create_stat_field (derived classes overriding
  // create_stat_field must call it, directly or via the base method).
  void set_stat_metadata ();

  // CF cell_methods entry for a reduction over all the dims of the input
  // field, e.g. "ncol: lev: mean"
  std::string all_dims_cell_method (const std::string& op) const {
    std::string cm;
    for (const auto& n : m_field.layout().names()) {
      cm += n + ": ";
    }
    return cm.empty() ? cm : cm + op;
  }

  // Some stats REQUIRE all aux fields to be present, while others can compute
  // an aux field if missing. Hence, we cannot check that all names in
  // get_aux_fields_names() are present in the map passed to set_aux_fields(),
  // since we don't know what the derived class can do. So instead, we offer
  // this method, which derived class can call passing the names of the
  // aux fields that were *absolutely* needed.
  void check_aux_fields (const std::vector<std::string>& names) const;

  // If derived classes need to perform some additional setup steps when setting the field,
  // they can override this method

  virtual void set_field_impl (const Field& /* f */) {}
  virtual void set_aux_fields_impl () {}
  virtual void compute_impl () = 0;

  ekat::ParameterList   m_params;
  ekat::Comm            m_comm;

  std::string           m_name;
  TimeStamp             m_timestamp;

  bool   m_aux_fields_set = false;
  Field  m_field;
  Field  m_stat_field;

  std::map<std::string,Field> m_aux_fields;
};

template<typename... Fs>
void FieldStat::set_aux_fields (const Fs&... fields) {
  EKAT_REQUIRE_MSG ((ekat::SameType<Field,Fs...>::value),
      "Error! FieldStats::set_aux_fields needs a variadic list of of fields as input.\n");

  std::vector<Field> v { {fields...} };
  std::map<std::string,Field> aux_fs;
  for (const auto& f : v) {
    aux_fs[f.name()] = f;
  }
  set_aux_fields(aux_fs);
}

// Product of two unit strings ("K" x "Pa" -> "K Pa").
// If either is unknown (empty), the result is unknown (empty).
inline std::string multiply_units (const std::string& a, const std::string& b) {
  if (a.empty() or b.empty()) return "";
  return a + " " + b;
}

// Append one entry to a cell_methods string. Per CF, entries are separated
// by a single space only (no ';' or ','), e.g.
//   "lev: mean ncol: mean where mask_glb time: mean"
// Empty entries are skipped.
inline std::string append_cell_method (const std::string& cm, const std::string& entry) {
  if (entry.empty()) return cm;
  return cm.empty() ? entry : cm + " " + entry;
}

// Format bounds as "[min,max]" for stat descriptions
template<typename T>
inline std::string bounds_str (const Bounds<T>& b) {
  std::ostringstream ss;
  ss << "[" << b.min << "," << b.max << "]";
  return ss.str();
}

// ================= FACTORY for stat creation ================== //
using StatFactory =
  ekat::Factory<FieldStat,
                std::string,
                std::shared_ptr<FieldStat>,
                const ekat::Comm&,
                const ekat::ParameterList&>;

template<typename StatType>
inline std::shared_ptr<FieldStat>
create_stat (const ekat::Comm& comm, const ekat::ParameterList& params) {
  return std::make_shared<StatType>(comm,params);
}

// Special case of stat, returning a scalar
class FieldScalarStat : public FieldStat
{
public:
  FieldScalarStat (const ekat::Comm& comm,
                   const ekat::ParameterList& pl)
   : FieldStat(comm,pl)
  { /* Nothing to do here */ }

  FieldLayout stat_layout (const FieldLayout& /*field_layout*/) const override {
    return FieldLayout();
  }
};

// Special case of stat, returning a single part field
class FieldSinglePartStat : public FieldStat
{
public:
  FieldSinglePartStat (const ekat::Comm& comm,
                       const ekat::ParameterList& pl)
   : FieldStat(comm,pl)
  { /* Nothing to do here */ }

  std::vector<int> compute_stat_strides(const FieldLayout& field_layout) const;

  int compute_stat_index(const int ipart, const int part_index,
                         const int field_rank, const int field_part_dim,
                         const std::vector<int>& part_dims,
                         const std::vector<int>& stat_strides) const;
};

} // namespace cldera

#endif // CLDERA_FIELD_STAT
