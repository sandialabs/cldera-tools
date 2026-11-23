#include "cldera_field_single_rank.hpp"
#include "profiling/utils/cldera_subview_utils.hpp"
#include "profiling/cldera_mpi_timing_wrappers.hpp"

#include <mpi.h>
#include <type_traits>

namespace cldera
{

void FieldSingleRank::
create_stat_field () {

  EKAT_REQUIRE_MSG (m_field.committed(),
      "Error! Cannot create stat field until input field is set.\n"
      " - stat name: " + name() + "\n");

  // initialize to zero
  m_local_size = 0;
  m_global_size = 0;
  m_part_sizes = std::vector<int>();

  // first, find out how many columns we need in total
  const int nparts = m_field.nparts();
  const int part_dim = m_field.part_dim();
  auto non_part_layout = m_field.layout().strip_dim(part_dim);

  // loop over parts and grab part dims, counting the local size
  for (int p=0; p<nparts; ++p) {
    const auto& part_layout = m_field.part_layout(p);
    const int part_size = part_layout.dims()[part_dim];
    m_part_sizes.push_back(part_size);
    m_local_size += part_size;
  }

  // sum up local columns for global columns
  track_mpi_all_reduce(m_comm,&m_local_size,&m_global_size,1,MPI_SUM, name());

  // if we're root, we have a m_global_size columns, otherwise there's no data
  // TODO: if the data has other dimensions (e.g. lev, cmp) we need to make sure we allocate the right size
  if (m_comm.am_i_root()) {
    auto m_stat_layout = m_field.layout();
    // TODO: tweak this for the rank >=2 case
    m_stat_field = Field(name(),{m_global_size},{"ncol"},DataAccess::Copy,stat_data_type());
  } else {
    // Keep a consistent rank on non-root to avoid rank-check failures.
    // Size zero Fields are also not allowed
    m_stat_field = Field(name(),{1},{"ncol"},DataAccess::Copy,stat_data_type());
  }

  // commit the data, which allocates everything and finishes setup
  m_stat_field.commit();
  set_stat_metadata();

  // make sure this is only one part at most when we're done
  EKAT_REQUIRE_MSG (m_stat_field.nparts() <= 1,
      "[FieldSingleRank] SingleRankStat has too many parts.\n"
      " - field name: " + m_field.name() + "\n");

}

void FieldSingleRank::
compute_impl () {
  const auto dt = m_field.data_type();
  const int rank = m_field.layout().rank();

  // TODO: check this for the rank>=2 case
  EKAT_REQUIRE_MSG (rank<=1,
      "[FieldSingleRank] Unsupported field rank.\n"
      " - field name: " + m_field.name() + "\n"
      " - field rank: " + std::to_string(rank) + "\n");

  if (dt==IntType) {
    if (rank==1) {
      do_compute_impl<int,1>();
    }
  } else if (dt==RealType) {
    if (rank==1) {
      do_compute_impl<Real,1>();
    }
  } else {
    EKAT_ERROR_MSG (
        "[FieldSingleRank] Unrecognized/unsupported data type\n"
        " - field name: " + m_field.name() + "\n"
        " - data type : " + e2str(dt) + "\n");
  }
}

template<typename T, int N>
void FieldSingleRank::
do_compute_impl ()
{
  if (!m_stat_field.committed()) {
    this->create_stat_field();
  }
  auto stat_view = m_stat_field.nd_view_nonconst<T,N>();

  // fill a buffer with all part data combined to send to the root rank
  T* local_data; // TODO: there is likely a smarter way to do this with hijacking pointers to view data
  local_data = (T*)malloc(m_local_size*sizeof(T));

  T* root_data;
  if (m_comm.am_i_root()) {
    root_data = (T*)malloc(m_global_size*sizeof(T));
  }

  // first, find out how many columns we need in total
  const int nparts = m_field.nparts();
  const int part_dim = m_field.part_dim();
  auto non_part_layout = m_field.layout().strip_dim(part_dim);

  int offset = 0;

  // loop over parts and grab part dims
  for (int p=0; p<nparts; ++p) {
    const auto& part_layout = m_field.part_layout(p);
    const int part_size = part_layout.dims()[part_dim];
    auto fpart_view = m_field.part_nd_view<const T,N>(p);

    // copy each part to local_view.
    // NOTE: loop over part_size (the actual number of cols in this part), NOT
    //       fpart_view.extent(0), which is the *alloc* size (e.g., pcols in E3SM),
    //       and index the part view from 0 (it is a view of this part only).
    //       The previous code used extent(0) and fpart_view(part_offset+i), which
    //       over/under-runs buffers when nparts>1 or alloc size > part size.
    for (int i=0; i<part_size; ++i) {
      local_data[offset+i] = fpart_view(i);
    }
    offset += part_size;
  }

  // very standard MPI setup for the gatherv since ekat doesn't have a wrapper for it
  // send all local sizes to the root rank, compute offsets on the root rank based on the sizes
  int* recvcounts;
  int* displs;
  if (m_comm.am_i_root()) {
    recvcounts = (int*)malloc(m_comm.size() * sizeof(int));
    displs = (int*)malloc(m_comm.size() * sizeof(int));
  }
  // NOTE: use the context comm, NOT MPI_COMM_WORLD. In E3SM the atm comm is a
  //       subset of MPI_COMM_WORLD, and using the world comm would deadlock.
  MPI_Gather(&m_local_size, 1, MPI_INT, recvcounts, 1, MPI_INT, m_comm.root_rank(), m_comm.mpi_comm());
  if (m_comm.am_i_root()) {
    displs[0] = 0;
    for (int i=1; i<m_comm.size(); i++) {
      displs[i] = displs[i-1] + recvcounts[i-1];
    }
  }

  // send the buffer to the root rank and store it in stat_field
  MPI_Datatype mpi_type;
  if constexpr (std::is_same<T,int>::value) {
    mpi_type = MPI_INT;
  } else if constexpr (std::is_same<T,double>::value) {
    mpi_type = MPI_DOUBLE;
  } else {
    EKAT_ERROR_MSG ("[FieldSingleRank] mpi_type must be int or double");
  }
  MPI_Gatherv(local_data, m_local_size, mpi_type, root_data, recvcounts, displs, mpi_type, m_comm.root_rank(), m_comm.mpi_comm());

  // cleanup after MPI
  if (m_comm.am_i_root()) {
    free(recvcounts);
    free(displs);
  }
  free(local_data); // allocated on all ranks

  // finally, copy that information in the stat field if on root rank
  if (m_comm.am_i_root()) {
    // assume there is only one part for this stat since we checked earlier
    auto fpart_view = m_stat_field.part_nd_view_nonconst<T, N>(0);

    // copy data into the stat field
    for (int i=0; i<fpart_view.extent(0); ++i) {
      fpart_view(i) = root_data[i];
    }
  }

  // clean up any last memory leaks
  if (m_comm.am_i_root()) {
    free(root_data);
  }
}

} // namespace cldera
