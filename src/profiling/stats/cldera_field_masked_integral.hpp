#ifndef CLDERA_FIELD_MASKED_INTEGRAL_HPP
#define CLDERA_FIELD_MASKED_INTEGRAL_HPP

#include "profiling/stats/cldera_field_stat.hpp"

namespace cldera {

class FieldMaskedIntegral : public FieldStat {
public:

  FieldMaskedIntegral (const ekat::Comm& comm,
                       const ekat::ParameterList& pl);

  std::string type () const override { return "masked_integral"; }

  std::vector<std::string> get_aux_fields_names () const override;

  FieldLayout stat_layout (const FieldLayout& fl) const override;

  // Since we may have weights, let's just always use Real for the result.
  DataType stat_data_type() const override { return DataType::RealType; }
protected:

  // Metadata (see FieldStat)
  std::string compute_units () const override;
  std::string describe () const override;
  std::string cell_method () const override;

  void set_aux_fields_impl () override;

  void compute_impl () override;

  template<typename T, int N>
  void do_compute_impl ();

  void load_mask_field (const Field& my_col_gids);

  // The mask field
  Field         m_mask_field;

  // Map every mask value to an index in [0,N), with N=number_of_mask_values
  std::map<int,int>   m_mask_val_to_stat_entry;
  
  // Optionally, we weigh the integrand by a weight field
  bool          m_use_weight = false;
  bool          m_average = false;
  Field         m_weight_field;
  Field         m_weight_integral;

  // Allows to have a stat that saves the mask field
  bool          m_output_mask_field;
};

} // namespace cldera

#endif // CLDERA_FIELD_MASKED_INTEGRAL_HPP
