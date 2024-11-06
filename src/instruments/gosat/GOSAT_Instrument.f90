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
 
    procedure, nopass :: gosat_read_sounding_ids
    !procedure, nopass :: read_sounding_qual_flag
    procedure, nopass :: gosat_read_time_strings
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
    procedure, nopass :: gosat_read_MET_data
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

  !> @brief Read the whole sounding ID array
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param sounding_ids Sounding ID array (fp, frame)
  subroutine gosat_read_sounding_ids(l1b_file_id, sounding_ids)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    integer(8), dimension(:,:), allocatable, intent(out) :: sounding_ids

    character(len=*), parameter :: fname = "oco2_read_sounding_ids"
    integer(hid_t) :: dset_id, filetype
    integer(hid_t), dimension(:), allocatable :: dset_dims
    integer :: hdferr

    call h5dopen_f(l1b_file_id, "/SoundingHeader/sounding_id", dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening: /SoundingHeader/sounding_id")

    call get_HDF5_dset_dims(l1b_file_id, "/SoundingHeader/sounding_id", dset_dims)

    ! For GOSAT, we set the footprint dimension (the first) to have one element only!
    allocate(sounding_ids(1, dset_dims(1)))
    ! sounding id's are 64bit little endian, but let's figure it out via this
    ! function anyway
    call h5dget_type_f(dset_id, filetype, hdferr)

    call h5dread_f(dset_id, filetype, sounding_ids(1,:), dset_dims, hdferr)
    call check_hdf_error(hdferr, fname, "Error reading in: /SoundingHeader/sounding_id")

  end subroutine gosat_read_sounding_ids

  !> @brief Read the basic meteorological data from the MET file
  !> @param met_file_id HDF File ID of the MET file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param observation_mode Observation mode
  !> @param met_P_levels Pressure levels from MET file (level, footprint, frame)
  !> @param met_T_profiles Temperature profiles (on p levels) from MET file (level, footprint, frame)
  !> @param met_SH_profiles Humidity profiles (on p levels) from MET file (level, footprint, frame)
  !> @param met_psurf Meteorological surface pressure (footprint, frame)
  subroutine gosat_read_MET_data(met_file_id, l1b_file_id, observation_mode, &
       met_P_levels, met_T_profiles, met_SH_profiles, met_psurf)

    integer(hid_t), intent(in) :: met_file_id
    integer(hid_t), intent(in) :: l1b_file_id
    type(string), intent(in) :: observation_mode

    double precision, allocatable, intent(inout) :: met_T_profiles(:,:,:)
    double precision, allocatable, intent(inout) :: met_P_levels(:,:,:)
    double precision, allocatable, intent(inout) :: met_SH_profiles(:,:,:)
    double precision, allocatable, intent(inout) :: met_psurf(:,:)

    double precision, allocatable :: met_profile_dummy(:,:,:,:)
    double precision, allocatable :: met_psurf_dummy(:,:,:)
    
    logical :: MET_exists, ECMWF_exists
    character(len=*), parameter :: fname = "gosat_read_MET_data"
    character(len=999) :: dset_name
    integer(hsize_t), allocatable :: dset_dims(:)
    integer :: hdferr

    ! MET data read-in is not required for space-solar observation modes

    ! NOTE
    ! GOSAT ACOS files have (in Fortran ordering), dimensions like
    ! (met levels, x, y, scene)
    ! where x and y might be related to polarization (x=2) and spectral bands (y=3), but
    ! those are only duplicates for some reason. So we have to read all MET profiles into
    ! a dummy variable first, and then extract the (:,1,1,:) elements and stick them into
    ! the (met_levels, 1, scene/frame) arrays. 
    
    if (observation_mode == "downlooking") then
       ! Get the necesary MET data profiles. OCO-like MET data can have either
       ! /Meteorology or /ECMWF (at least at the time of writing this). So we check
       ! which one exists (priority given to /Meteorology) and take it from there

       MET_exists = .false.
       ECMWF_exists = .false.

       call h5lexists_f(met_file_id, "/Meteorology", MET_exists, hdferr)
       if (.not. MET_exists) then
          call h5lexists_f(met_file_id, "/ECMWF", ECMWF_exists, hdferr)
       end if

       ! Let the user know which one we picked.
       if (MET_exists) then
          call logger%info(fname, "Taking MET data from /Meteorology")
       else if (ECMWF_exists) then
          call logger%info(fname, "Taking MET data from /ECMWF")
       else if ((.not. MET_exists) .and. (.not. ECMWF_exists)) then
          ! Uh-oh, neither /Meteorology nor /ECMWF are found in the
          ! MET file. Can't really go on without MET data.
          call logger%fatal(fname, "Neither /Meteorology nor /ECMWF exist in MET file.")
          stop 1
       end if

       ! Read the complete MET arrays from the corresponding HDF5 fields
       if (MET_exists) dset_name = "/Meteorology/vector_pressure_levels_met"
       if (ECMWF_exists) dset_name = "/ECMWF/vector_pressure_levels_ecmwf"
       call read_DP_hdf_dataset(met_file_id, dset_name, met_profile_dummy, dset_dims)
       allocate(met_P_levels(dset_dims(1), 1, dset_dims(4)))
       met_P_levels(:,1,:) = met_profile_dummy(:,1,1,:)
       deallocate(met_profile_dummy)
       call logger%trivia(fname, "Finished reading in pressure levels.")

       if (MET_exists) dset_name = "/Meteorology/temperature_profile_met"
       if (ECMWF_exists) dset_name = "/ECMWF/temperature_profile_ecmwf"
       call read_DP_hdf_dataset(met_file_id, dset_name, met_profile_dummy, dset_dims)
       allocate(met_T_profiles(dset_dims(1), 1, dset_dims(4)))
       met_T_profiles(:,1,:) = met_profile_dummy(:,1,1,:)
       deallocate(met_profile_dummy)       
       call logger%trivia(fname, "Finished reading in temperature profiles.")

       if (MET_exists) dset_name = "/Meteorology/specific_humidity_profile_met"
       if (ECMWF_exists) dset_name = "/ECMWF/specific_humidity_profile_ecmwf"
       call read_DP_hdf_dataset(met_file_id, dset_name, met_profile_dummy, dset_dims)
       allocate(met_SH_profiles(dset_dims(1), 1, dset_dims(4)))
       met_SH_profiles(:,1,:) = met_profile_dummy(:,1,1,:)
       deallocate(met_profile_dummy)
       call logger%trivia(fname, "Finished reading in specific humidity profiles.")

       if (MET_exists) dset_name = "/Meteorology/surface_pressure_met"
       if (ECMWF_exists) dset_name = "/ECMWF/surface_pressure_ecmwf"
       call read_DP_hdf_dataset(met_file_id, dset_name, met_psurf_dummy, dset_dims)
       allocate(met_psurf(1, dset_dims(3)))
       met_psurf(1,:) = met_psurf_dummy(1,1,:)
       deallocate(met_psurf_dummy)
       call logger%trivia(fname, "Finished reading in surface pressure.")
       
    end if

  end subroutine gosat_read_MET_data

  !> @brief Reads all sounding time strings flags in the L1B file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param time_strings Sounding time string array (fp, frame)
  subroutine gosat_read_time_strings(l1b_file_id, time_strings)

    implicit none
    integer(hid_t), intent(in) :: l1b_file_id
    character(len=25), dimension(:), allocatable, intent(out) :: time_strings
    ! OCO-2 time strings have 24 characters!
    character(len=*), parameter :: fname = "gosat_read_time_strings"
    integer :: hdferr
    integer(hid_t) :: dset_id, filetype
    integer(hid_t), dimension(:), allocatable :: dset_dims

    call h5dopen_f(l1b_file_id, "/SoundingHeader/sounding_time_string", dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening: /SoundingHeader/sounding_time_string")
    call get_HDF5_dset_dims(l1b_file_id, "/SoundingHeader/sounding_time_string", dset_dims)

    ! Difficult to figure out which kind of character-type we have in the HDF
    ! file, so let's just grab it.
    call h5dget_type_f(dset_id, filetype, hdferr)

    allocate(time_strings(dset_dims(1)))
    call h5dread_f(dset_id, filetype, time_strings, dset_dims, hdferr)
    !call h5dread_f(dset_id, H5T_NATIVE_CHARACTER, time_strings, dset_dims, hdferr)
    call check_hdf_error(hdferr, fname, "Error reading in: /FrameHeader/frame_time_string")

  end subroutine gosat_read_time_strings

  !> @brief Reads ILS tables for the entire L1B file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param ils_delta_lambda ILS delta lambda array
  !> @param ils_relative_response ILS relative response array
  subroutine gosat_read_ils_data(file_id, ils_delta_lambda, ils_relative_response)

    implicit none

    integer(hid_t), intent(in) :: file_id
    real, allocatable, intent(inout) :: ils_delta_lambda(:,:,:,:)
    real, allocatable, intent(inout) :: ils_relative_response(:,:,:,:)
    ! Output should be (wavelength, pixel, footprint, band)
    
    real, allocatable :: ils_delta_lambda_3d(:,:,:)
    real, allocatable :: ils_relative_response_3d(:,:,:)
    real, allocatable :: ils_delta_lambda_2d(:,:,:)
    real, allocatable :: ils_relative_response_2d(:,:,:)

    
    character(len=*), parameter :: fname = "oco2_read_ils_data(oco2)"
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    integer :: hdferr
    integer :: trunc_min, trunc_max


    ! We have to read in the ILSs for all three bands, and unfortunately,
    ! they are located in different HDF5 fields, and have different dimensions..




    

    call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_delta_lambda", &
         ils_delta_lambda, dset_dims)
    call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_relative_response", &
         ils_relative_response, dset_dims)


  end subroutine gosat_read_ils_data

  

end module gosat_mod
