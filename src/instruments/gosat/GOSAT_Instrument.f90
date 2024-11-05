!> @brief GOSAT specific subroutines
!> @file GOSAT_Instrument.f90
!> @author Peter Somkuti
!>

module gosat_mod

  ! Modules
    use instruments_mod, only: generic_instrument
    use file_utils_mod, only: get_HDF5_dset_dims, check_hdf_error, &
         read_DP_hdf_dataset, read_SP_hdf_dataset, read_INT_hdf_dataset
    use control_mod, only: CS_general_t
  
    ! Third-party modules
    use stringifor
    use logger_mod, only: logger => master_logger
    use mod_datetime
  
    ! System modules
    use HDF5
    use OMP_LIB
    use, intrinsic:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan

  !> @brief OCO-2 instrument type, which is an extention of the
  !> (empty) generic instrument type.
  type, extends(generic_instrument), public :: gosat_instrument
  contains
    procedure, nopass :: gosat_scan_l1b_file

    !procedure, nopass :: calculate_dispersion
    !procedure, nopass :: calculate_noise
    !procedure, nopass :: check_radiance_valid
    !procedure, nopass :: convert_time_string_to_date
 
    !procedure, nopass :: read_sounding_ids
    !procedure, nopass :: read_sounding_qual_flag
    !procedure, nopass :: read_time_strings
    !procedure, nopass :: read_l1b_dispersion
    !procedure, nopass :: read_l1b_snr_coef
    !procedure, nopass :: read_ils_data
    !procedure, nopass :: read_all_spectra
    !procedure, nopass :: read_one_spectrum
    !procedure, nopass :: read_sounding_geometry
    !procedure, nopass :: read_sounding_location
    !procedure, nopass :: read_bad_sample_list
    !procedure, nopass :: read_spike_filter
    !procedure, nopass :: read_stokes_coef
    !procedure, nopass :: read_MET_data
  end type gosat_instrument

  contains

  !> @brief Scans the L1B file and extracts some global information
  !> @param l1b_file Path to L1B file
  !> @param CS_general Control-general object
  subroutine gosat_scan_l1b_file(l1b_file, CS_general)
    !! Checks whether this is indeed a valid OCO-2 l1b file that has all
    !! the required fields and variables..

    type(string), intent(in) :: l1b_file
    type(CS_general_t), intent(inout) :: CS_general

    character(len=*), parameter :: fname = "gosat_scan_l1b_file"
    character(len=999) :: msg
    integer(hid_t) :: file_id
    integer(8), allocatable :: n_frames_hdf(:), dim_spec(:)
    logical :: sounding_id_exists, radiance_o2_exists
    integer :: hdferr
    integer :: n_frames

    ! Open the HDF file
    call h5fopen_f(l1b_file%chars(), H5F_ACC_RDONLY_F, file_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening HDF file: " // trim(l1b_file%chars()))

    ! Let's start with the sounding IDs and have a look how many frames and footprints
    ! we actually have in this file. This only works for downlooking L1B files. Solar
    ! limb scans do not have the sounding_id field.

    call h5lexists_f(file_id, "/SoundingHeader/sounding_id", sounding_id_exists, hdferr)
    call h5lexists_f(file_id, "/SoundingSpectra/radiance_o2", radiance_o2_exists, hdferr)

    if (sounding_id_exists) then
       call get_HDF5_dset_dims(file_id, "/SoundingHeader/sounding_id", n_frames_hdf)
       if (size(n_frames_hdf) /= 1) then
          call logger%fatal(fname, "This array -n_frames_hdf- should be of size 1. But it isn't.")
          stop 1
       end if

       n_frames = int(n_frames_hdf(1))

    else if (radiance_o2_exists) then
       call get_HDF5_dset_dims(file_id, "/SoundingSpectra/radiance_o2", n_frames_hdf)
       if (size(n_frames_hdf) /= 3) then
          call logger%fatal(fname, "This array -n_frames_hdf- should be of size 3. But it isn't.")
          stop 1
       end if

       n_frames = int(n_frames_hdf(3))
    else
       call logger%fatal(fname, "Error in determining the frame/footprint file structure.")
       stop 1
    end if


    ! Let the user know how many
    ! In GOSAT-speak, we don't really talk of frames, but scenes.
    write(msg, "(A, G0.1, A, G0.1)") "Number of scenes: ", n_frames
    call logger%info(fname, trim(msg))

    ! Store the total number of soundings to be processed in the MCS. We need
    ! that later to allocate all those big arrays. For GOSAT, we say that we have N_fp = 1
    ! so we can keep the (frame, footprint) 
    CS_general%N_soundings = int(n_frames)
    CS_general%N_frame = int(n_frames)
    CS_general%N_fp = 1

    call get_HDF5_dset_dims(file_id, "/Metadata/SpectralChannel", dim_spec)
    ! For now, we should expect 3 bands..
    CS_general%N_bands = int(dim_spec(1))

    ! And we can grab the number of pixels per band individually
    allocate(CS_general%N_spec(CS_general%N_bands))
    CS_general%N_spec(:) = 1

    call get_HDF5_dset_dims(file_id, "/SoundingSpectra/radiance_o2", dim_spec)
    CS_general%N_spec(1) = int(dim_spec(1))
    call get_HDF5_dset_dims(file_id, "/SoundingSpectra/radiance_weak_co2", dim_spec)
    CS_general%N_spec(2) = int(dim_spec(1))
    call get_HDF5_dset_dims(file_id, "/SoundingSpectra/radiance_strong_co2", dim_spec)
    CS_general%N_spec(3) = int(dim_spec(1))

    ! Close this instance, as it will be loaded by "perform_retrievals" again
    call h5fclose_f(file_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error closing HDF file: " // trim(l1b_file%chars()))

  end subroutine gosat_scan_l1b_file




end module gosat_mod