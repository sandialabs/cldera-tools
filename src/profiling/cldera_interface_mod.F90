#include "cldera_config.f"

module cldera_interface_mod

  use iso_c_binding,   only: c_loc, r8 => c_double
  use iso_fortran_env, only: output_unit
  implicit none

  integer, parameter, public :: max_str_len = CLDERA_MAX_NAME_LEN

  ! BMW: SAI writer / controller interface
  public :: cldera_set_field_part_data_writable_real_2d, cldera_set_field_writable, &
            cldera_set_sai_storage_bottom_up, cldera_has_sai_writer, &
            cldera_get_controller_output

  ! Field metadata (units/long_name), written as NetCDF attributes
  public :: cldera_set_field_metadata

  integer :: iulog = output_unit
  logical :: masterproc = .false.

  interface f2c
    module procedure string_f2c, int_f2c
  end interface f2c
  interface c2f
    module procedure string_c2f
  end interface c2f

  interface cldera_set_field_part_data
    module procedure cldera_set_field_part_data_real_1d, &
                     cldera_set_field_part_data_real_2d, &
                     cldera_set_field_part_data_real_3d, &
                     cldera_set_field_part_data_int_1d
  end interface cldera_set_field_part_data
contains

  ! Initialize cldera context and main structures
  subroutine cldera_init (context_name, comm, case_t0_ymd, case_t0_tod, run_t0_ymd, run_t0_tod, stop_ymd, stop_tod)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: cldera_init_c
    integer, intent(in) :: comm, case_t0_ymd, case_t0_tod, run_t0_ymd, run_t0_tod, stop_ymd, stop_tod
    character (len=*), intent(in) :: context_name

    character (kind=c_char, len=max_str_len), target :: context_name_c

    context_name_c = f2c(context_name)

    call cldera_init_c(c_loc(context_name_c),f2c(comm),case_t0_ymd,case_t0_tod,run_t0_ymd,run_t0_tod,stop_ymd,stop_tod)
  end subroutine cldera_init

  ! Switches which cldera context is active
  subroutine cldera_switch_context (context_name)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: cldera_switch_context_c
    character (len=*), intent(in) :: context_name

    character (kind=c_char, len=max_str_len), target :: context_name_c

    context_name_c = f2c(context_name)

    call cldera_switch_context_c(c_loc(context_name_c))
  end subroutine cldera_switch_context

  subroutine cldera_set_log_unit (log_unit)
    integer, intent(in) :: log_unit

    iulog = log_unit
  end subroutine cldera_set_log_unit

  subroutine cldera_set_masterproc (am_i_master)
    logical, intent(in) :: am_i_master

    masterproc = am_i_master
  end subroutine cldera_set_masterproc

  ! Add a partitioned field to cldera data base
  subroutine cldera_add_partitioned_field(fname,rank,dims,dimnames,nparts,part_dim,part_dim_alloc_size,view,dtype)
    use iso_c_binding, only: c_char, c_int, c_bool, c_loc, c_ptr
    use cldera_interface_f2c_mod, only: capf_c => cldera_add_partitioned_field_c
    character (len=*), intent(in) :: fname
    character (len=*), intent(in) :: dimnames(:)
    integer, intent(in) :: rank,nparts,part_dim,part_dim_alloc_size
    integer, intent(in) :: dims(:)
    logical, intent(in), optional :: view
    character (len=*), intent(in), optional :: dtype

    type(c_ptr),allocatable :: c_dimnames_ptrs(:)

    integer :: i
    logical (kind=c_bool) view_c
    integer(kind=c_int), allocatable :: c_dims(:)
    character (kind=c_char, len=max_str_len), target :: fname_c
    character (kind=c_char, len=max_str_len), allocatable, target :: c_dimnames(:)
    character (kind=c_char, len=max_str_len), target :: dtype_c

    if (present(dtype)) then
      dtype_c = f2c(dtype)
    else
      dtype_c = f2c("real")
    endif

    if (masterproc) then
      write(iulog,fmt='(a)',advance='no') "[cldera profiling] Adding field "//trim(fname)//"("
      do i=1,rank-1
        write(iulog,fmt='(a)',advance='no') trim(dimnames(i))//","
      enddo
      write(iulog,fmt='(a)') trim(dimnames(rank))//")"
    endif

    fname_c = f2c(fname)

    allocate(c_dims(rank))
    allocate(c_dimnames(rank))
    allocate(c_dimnames_ptrs(rank))
    ! Flip dims,dimnames arrays, since in C the first is the slowest striding
    do i=1,rank
      c_dims(i) = f2c(dims(rank-i+1))
      c_dimnames(i) = f2c(dimnames(i))
      c_dimnames_ptrs(rank-i+1) = c_loc(c_dimnames(i))
    enddo

    ! We default to fields being views of Model data, but the user can
    ! override this, and register them as hard copies
    if (present(view)) then
      view_c = LOGICAL(view,kind=c_bool)
    else
      view_c = LOGICAL(.true.,kind=c_bool)
    endif

    ! print *, "capf, name="//trim(fname_c)//", dims:", c_dims, "part_dim:",part_dim
    call capf_c(c_loc(fname_c),f2c(rank),c_dims,c_dimnames_ptrs, &
                f2c(nparts),f2c(rank-part_dim),f2c(part_dim_alloc_size), &
                view_c,c_loc(dtype_c))
  end subroutine cldera_add_partitioned_field

  ! Set data of a particular field partition in the cldera data base
  subroutine cldera_set_field_part_extent (fname,part,part_extent)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfps_c => cldera_set_field_part_extent_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part, part_extent

    character (kind=c_char, len=max_str_len), target :: fname_c

    fname_c = f2c(fname)
    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfps_c(c_loc(fname_c),f2c(part-1),f2c(part_extent))
  end subroutine cldera_set_field_part_extent
  subroutine cldera_set_field_part_data_real_1d (fname,part,data)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfpd_c => cldera_set_field_part_data_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part
    real(r8), intent(in), target :: data(:)

    character (kind=c_char, len=max_str_len), target :: fname_c, dtype_c

    fname_c = f2c(fname)
    dtype_c = f2c("real")

    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfpd_c(c_loc(fname_c),f2c(part-1),c_loc(data(1)),c_loc(dtype_c))
  end subroutine cldera_set_field_part_data_real_1d
  subroutine cldera_set_field_part_data_real_2d (fname,part,data)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfpd_c => cldera_set_field_part_data_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part
    real(r8), intent(in), target :: data(:,:)

    character (kind=c_char, len=max_str_len), target :: fname_c, dtype_c

    fname_c = f2c(fname)
    dtype_c = f2c("real")
    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfpd_c(c_loc(fname_c),f2c(part-1),c_loc(data(1,1)),c_loc(dtype_c))
  end subroutine cldera_set_field_part_data_real_2d
  subroutine cldera_set_field_part_data_real_3d (fname,part,data)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfpd_c => cldera_set_field_part_data_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part
    real(r8), intent(in), target :: data(:,:,:)

    character (kind=c_char, len=max_str_len), target :: fname_c, dtype_c

    fname_c = f2c(fname)
    dtype_c = f2c("real")

    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfpd_c(c_loc(fname_c),f2c(part-1),c_loc(data(1,1,1)),c_loc(dtype_c))
  end subroutine cldera_set_field_part_data_real_3d
  subroutine cldera_set_field_part_data_int_1d (fname,part,data)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfpd_c => cldera_set_field_part_data_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part
    integer, intent(in), target :: data(:)

    character (kind=c_char, len=max_str_len), target :: fname_c, dtype_c

    fname_c = f2c(fname)
    dtype_c = f2c("int")

    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfpd_c(c_loc(fname_c),f2c(part-1),c_loc(data(1)),c_loc(dtype_c))
  end subroutine cldera_set_field_part_data_int_1d

  ! BMW: hand cldera a WRITABLE (non-const) pointer to a 2d EAM array part.
  !      The field must have been made writable with cldera_set_field_writable,
  !      right after cldera_add_partitioned_field (with view=.true.).
  subroutine cldera_set_field_part_data_writable_real_2d (fname,part,data)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: csfpdnc_c => cldera_set_field_part_data_nonconst_c
    character (len=*), intent(in) :: fname
    integer,  intent(in) :: part
    real(r8), intent(inout), target :: data(:,:)

    character (kind=c_char, len=max_str_len), target :: fname_c, dtype_c

    fname_c = f2c(fname)
    dtype_c = f2c("real")
    ! Subtract 1 to part, b/c of C-vs-Fortran index base
    call csfpdnc_c(c_loc(fname_c),f2c(part-1),c_loc(data(1,1)),c_loc(dtype_c))
  end subroutine cldera_set_field_part_data_writable_real_2d

  ! BMW: mark a field as writable (call before setting any part data)
  subroutine cldera_set_field_writable (fname)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: cldera_set_field_writable_c
    character (len=*), intent(in) :: fname
    character (kind=c_char, len=max_str_len), target :: fname_c

    fname_c = f2c(fname)
    call cldera_set_field_writable_c(c_loc(fname_c))
  end subroutine cldera_set_field_writable

  ! Set units and/or long_name of a field. These are written as NetCDF
  ! attributes for the field (if saved) and inherited by all its stats.
  ! Must be called after cldera_add_(partitioned_)field, and before
  ! cldera_commit_all_fields (when the stats are created).
  ! Strings longer than max_str_len-1 are truncated.
  subroutine cldera_set_field_metadata (fname, units, long_name)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: cldera_set_field_metadata_c
    character (len=*), intent(in) :: fname
    character (len=*), intent(in), optional :: units, long_name
    character (kind=c_char, len=max_str_len), target :: fname_c, units_c, long_name_c

    fname_c = f2c(fname)
    units_c = f2c("")
    long_name_c = f2c("")
    if (present(units)) then
      units_c = f2c(units(1:min(len_trim(units),max_str_len-1)))
    endif
    if (present(long_name)) then
      long_name_c = f2c(long_name(1:min(len_trim(long_name),max_str_len-1)))
    endif
    call cldera_set_field_metadata_c(c_loc(fname_c),c_loc(units_c),c_loc(long_name_c))
  end subroutine cldera_set_field_metadata

  ! BMW: tell the cldera SAI writer whether its target array is stored bottom-up
  !      (EAM tracer_data file%alt_data=.true.) or top-down (model order)
  subroutine cldera_set_sai_storage_bottom_up (bottom_up)
    use iso_c_binding, only: c_bool
    use cldera_interface_f2c_mod, only: cldera_set_sai_storage_bottom_up_c
    logical, intent(in) :: bottom_up

    call cldera_set_sai_storage_bottom_up_c(logical(bottom_up,kind=c_bool))
  end subroutine cldera_set_sai_storage_bottom_up

  ! BMW: .true. if the cldera yaml requested an SAI writer
  function cldera_has_sai_writer () result(has)
    use cldera_interface_f2c_mod, only: cldera_has_sai_writer_c
    logical :: has

    has = (cldera_has_sai_writer_c() .ne. 0)
  end function cldera_has_sai_writer

  ! BMW: latest controller output [Tg/yr per site] (diagnostics only; the SAI writer
  !      already applies it). has_value=.false. until the controller has run.
  subroutine cldera_get_controller_output (vals, nvals, has_value)
    use iso_c_binding, only: c_int, c_double
    use cldera_interface_f2c_mod, only: cldera_get_controller_output_c
    real(r8), intent(inout) :: vals(:)
    integer,  intent(out)   :: nvals
    logical,  intent(out)   :: has_value

    integer(kind=c_int) :: n, hv

    n = size(vals)
    call cldera_get_controller_output_c(vals, n, hv)
    nvals = n
    has_value = (hv .ne. 0)
  end subroutine cldera_get_controller_output

  ! Commit a single field
  subroutine cldera_commit_field (fname)
    use iso_c_binding, only: c_char, c_loc
    use cldera_interface_f2c_mod, only: cldera_commit_field_c

    character (len=*), intent(in) :: fname
    character (kind=c_char, len=max_str_len), target :: fname_c

    fname_c = f2c(fname)

    call cldera_commit_field_c(c_loc(fname_c))
  end subroutine cldera_commit_field

  ! Check all parts have been set in each field
  subroutine cldera_commit_all_fields ()
    use cldera_interface_f2c_mod, only: cldera_commit_all_fields_c

    call cldera_commit_all_fields_c()
  end subroutine cldera_commit_all_fields

  ! Compute all stats
  subroutine cldera_compute_stats (ymd, tod)
    use cldera_interface_f2c_mod, only: cldera_compute_stats_c
    integer, intent(in) :: ymd, tod

    call cldera_compute_stats_c(f2c(ymd),f2c(tod))
  end subroutine cldera_compute_stats

  ! Finalize any pending op (e.g., I/O) and clean up the cldera session
  subroutine cldera_clean_up ()
    use cldera_interface_f2c_mod, only: cldera_clean_up_c

    call cldera_clean_up_c()
  end subroutine cldera_clean_up

!--------------------------------------------------------!
!                   INTENRAL FUNCTIONS                   !
!--------------------------------------------------------!

  function string_f2c (f_string) result(c_string)
    use iso_c_binding, only: c_char, c_null_char
    character (len=*), intent(in) :: f_string

    character (kind=c_char,len=max_str_len) :: c_string

    c_string = trim(f_string) // c_null_char
  end function string_f2c

  function string_c2f (c_string) result(f_string)
    use iso_c_binding, only: c_char, c_null_char
    character (kind=c_char,len=*), intent(in) :: c_string

    character (len=max_str_len) :: f_string
    integer :: len

    len = index(c_string,c_null_char)-1
    f_string = trim(c_string(1:len))
  end function string_c2f

  function int_f2c (int_f) result(int_c)
    use iso_c_binding, only: c_int
    integer, intent(in) :: int_f
    integer(kind=c_int) :: int_c

    int_c = int_f
  end function int_f2c

end module cldera_interface_mod
