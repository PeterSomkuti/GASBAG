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
    use scene_mod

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

    procedure, nopass :: gosat_calculate_dispersion
    procedure, nopass :: gosat_calculate_noise
    procedure, nopass :: gosat_check_radiance_valid
    procedure, nopass :: gosat_convert_time_string_to_date

    procedure, nopass :: gosat_read_sounding_ids
    procedure, nopass :: gosat_read_sounding_qual_flag
    procedure, nopass :: gosat_read_time_strings
    procedure, nopass :: gosat_read_l1b_dispersion
    !procedure, nopass :: read_l1b_snr_coef
    procedure, nopass :: gosat_read_ils_data
    !procedure, nopass :: read_all_spectra
    procedure, nopass :: gosat_read_one_spectrum
    procedure, nopass :: gosat_read_sounding_geometry
    procedure, nopass :: gosat_read_sounding_location
    !procedure, nopass :: read_bad_sample_list
    !procedure, nopass :: read_spike_filter
    !procedure, nopass :: read_stokes_coef
    procedure, nopass :: gosat_read_MET_data
    procedure, nopass :: gosat_read_cnv
    procedure, nopass :: gosat_read_gain_mode
    procedure, nopass :: gosat_read_L2CPr_file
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

    ! For now, we should expect 3 bands..
    CS_general%N_bands = 3

    ! And we can grab the number of pixels per band individually
    allocate(CS_general%N_spec(CS_general%N_bands))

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
    ! Note: for some reason, the GOSAT B11 L1B have a differently sized time string..
    ! time strings have 24 characters!
    character(len=24), dimension(:), allocatable :: tmp_time_strings
    character(len=*), parameter :: fname = "gosat_read_time_strings"
    integer :: hdferr
    integer(hid_t) :: dset_id, filetype
    integer(hid_t), dimension(:), allocatable :: dset_dims
    integer :: i

    call h5dopen_f(l1b_file_id, "/SoundingHeader/sounding_time_string", dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening: /SoundingHeader/sounding_time_string")
    call get_HDF5_dset_dims(l1b_file_id, "/SoundingHeader/sounding_time_string", dset_dims)

    ! Difficult to figure out which kind of character-type we have in the HDF
    ! file, so let's just grab it.
    call h5dget_type_f(dset_id, filetype, hdferr)

    allocate(tmp_time_strings(dset_dims(1)))
    allocate(time_strings(dset_dims(1)))
    call h5dread_f(dset_id, filetype, tmp_time_strings, dset_dims, hdferr)
    !call h5dread_f(dset_id, H5T_NATIVE_CHARACTER, time_strings, dset_dims, hdferr)
    call check_hdf_error(hdferr, fname, "Error reading in: /SoundingHeader/sounding_time_string")

    do i=1, dset_dims(1)
       time_strings(i) = trim(tmp_time_strings(i))
       !write(*,*) i, time_strings(i), tmp_time_strings(i)
       !read(*,*)
    end do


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
    real, allocatable :: ils_delta_lambda_2d(:,:)
    real, allocatable :: ils_relative_response_2d(:,:)

    real, allocatable :: knots(:)
    real, allocatable :: knots_2d(:,:)

    character(len=*), parameter :: fname = "oco2_read_ils_data(oco2)"
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    integer :: hdferr
    integer :: trunc_min, trunc_max
    real, allocatable :: delta_lambda(:), delta_wn_orig(:), delta_wn(:)
    real, allocatable :: wn_grid(:), wl_grid(:)
    real :: dispersion(3,2)
    integer :: band,i,j
    integer :: max_pixels
    integer :: num_pixels(3)
    integer :: idx1, idx2
    integer :: N_knots
    integer :: funit
    integer :: cutoff
    real :: f
    type(string) :: band_str(3)

    band_str(1) = "o2"
    band_str(2) = "weak_co2"
    band_str(3) = "strong_co2"

    ! Hard-coded dispersion for ILS generation only!
    ! This might not be the 100% correct way to do it, but I assume the ILS
    ! varies slowly, so this could be a good enough approximation.
    ! "Strictly speaking", one would probably have to perform the ILS interpolation
    ! after the dispersion calculation to make sure it matches the known wavelength
    ! assignment, but we do this tabulation since it's much faster.
    dispersion(1,1) = 12899.80850747
    dispersion(1,2) = 0.19949289
    dispersion(2,1) = 5799.85668369
    dispersion(2,2) = 0.19949289
    dispersion(3,1) = 4799.99833751
    dispersion(3,2) = 0.19949289


    ! The full ILS is too big, so we cut it off. `cutoff` tells you how many
    ! points we keep.
    cutoff = 1500

    ! We have to read in the ILSs for all three bands, and unfortunately,
    ! they are located in different HDF5 fields, and have different dimensions..

    ! Establish the hard-coded relative wavenumber grid
    allocate(delta_wn(2 * cutoff + 1))
    allocate(delta_wn_orig(10001))

    ! The original wavenumber grid
    do i = 1, 10001
       delta_wn_orig(i) = -50.0 + (i - 1) * 0.01
    enddo


    ! .. but we only keep a smaller section
    delta_wn(:) = delta_wn_orig(5000-cutoff:5000+cutoff)
    delta_wn(:) = delta_wn(2*cutoff+1:1:-1)

    ! Figure out the size of the full ILS table, which must be
    ! (delta wavelength=10001, spectral sample=variable, footprint=1, band=3)

    max_pixels = -1
    ! Check all three bands
    do band = 1, 3
       call get_HDF5_dset_dims(file_id, "SoundingSpectra/radiance_" // band_str(band), dset_dims)
       if (dset_dims(1) > max_pixels) max_pixels = dset_dims(1)
       num_pixels(band) = dset_dims(1)
    enddo

    ! Allocate the ILS tables (these are BIG!)
    allocate(ils_delta_lambda(2 * cutoff + 1, max_pixels, 1, 3))
    ils_delta_lambda(:,:,:,:) = 0.0

    allocate(ils_relative_response(2 * cutoff + 1, max_pixels, 1, 3))
    ils_relative_response(:,:,:,:) = 0.0

    ! Interpolate/Extrapolate the ILS given the provided knots in the files
    ! The problem here is that the ILS tables for band 1 (O2A) have 3 dimenions,
    ! whereas the other two bands come in 1-dimensional arrays.

    ! #################
    ! O2 A-band section
    ! #################

    call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_coef_o2", &
         ils_relative_response_3d, dset_dims)
    ! The O2A ILS are now at 'ils_relative_response_3d(:, :, 1 or 2)' (delta wn, center wn)
    call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_coef_center_wavenumber_o2", &
         knots_2d, dset_dims)
    N_knots = size(knots_2d, 1)
    ! The O2A knots are now here at `knots_2d(:,1)` or, equivalently, `knots_2d(:,2)`

    ! Generate the wn/wavelength grid for the O2 A-band
    allocate(wn_grid(num_pixels(1)))
    allocate(wl_grid(num_pixels(1)))

    do i = 1, num_pixels(1)
       wn_grid(i) = dispersion(1,1) + i * dispersion(1,2)
       wl_grid(i) = 1e4 / wn_grid(i)
    enddo

    ! Reverse both such that we have an increasing wavelength grid
    wn_grid(:) = wn_grid(num_pixels(1):1:-1)
    wl_grid(:) = wl_grid(num_pixels(1):1:-1)

    ! Also reverse the incoming ILS arrays and knots
    knots_2d(:,1) = knots_2d(N_knots:1:-1,1)
    knots_2d(:,2) = knots_2d(N_knots:1:-1,2)
    ils_relative_response_3d(:,:,1) = ils_relative_response_3d(:,N_knots:1:-1,1)
    ils_relative_response_3d(:,:,2) = ils_relative_response_3d(:,N_knots:1:-1,2)

   ! Loop through pixels and interpolate the ILS
    do i = 1, num_pixels(1)

       ! find closest index in knots
       idx1 = minloc(abs(knots_2d(:,1) - wn_grid(i)), dim=1)
       if (idx1 == 1) then
          idx2 = 2
       elseif (idx1 == N_knots) then
          idx2 = N_knots - 1
       else
          idx2 = idx1 + 1
       end if

       ! calculate the interpolation factor
       f = (wn_grid(i) - knots_2d(idx1,1)) / (knots_2d(idx2,1) - knots_2d(idx1,1))

       ! calculate the ILS value at the grid point
       ! (delta wavelength / wn, spectral sample, footprint=1, band=1)
       ils_relative_response(:,i,1,1) = (1 - f) * ils_relative_response_3d(5000-cutoff:5000+cutoff,idx1,1) + &
            f * ils_relative_response_3d(5000-cutoff:5000+cutoff,idx2,1)

       ! calculate the ILS delta wavelength (!) for this spectral sample!
       ! Keep in mind, we want to do wavelength, so the delta wavelength will
       ! change slightly since the ILS is originally given in delta wavenumber.
       ils_delta_lambda(:,i,1,1) = 1d4 / (wn_grid(i) + delta_wn(:)) - wl_grid(i)

    enddo

    ! Repeat this exercise for WCO2 and SCO2 (which have only 2d arrays for ILS and delta wavelength)

    do band = 2, 3

       call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_coef_" // band_str(band), &
         ils_relative_response_2d, dset_dims)
       call read_SP_hdf_dataset(file_id, "InstrumentHeader/ils_coef_center_wavenumber_" // band_str(band), &
         knots, dset_dims)
       N_knots = size(knots, 1)

       deallocate(wn_grid, wl_grid)
       ! Generate the wn/wavelength grid for the O2 A-band
       allocate(wn_grid(num_pixels(band)))
       allocate(wl_grid(num_pixels(band)))

       do i = 1, num_pixels(band)
          wn_grid(i) = dispersion(band,1) + i * dispersion(band,2)
          wl_grid(i) = 1e4 / wn_grid(i)
       enddo

       ! Reverse both such that we have an increasing wavelength grid
       wn_grid(:) = wn_grid(num_pixels(band):1:-1)
       wl_grid(:) = wl_grid(num_pixels(band):1:-1)

       ! Also reverse the incoming ILS arrays and knots
       knots(:) = knots(N_knots:1:-1)
       knots(:) = knots(N_knots:1:-1)
       ils_relative_response_2d(:,:) = ils_relative_response_2d(:,N_knots:1:-1)
       ils_relative_response_2d(:,:) = ils_relative_response_2d(:,N_knots:1:-1)

       ! Loop through pixels and interpolate the ILS
       do i = 1, num_pixels(band)

          ! find closest index in knots
          idx1 = minloc(abs(knots(:) - wn_grid(i)), dim=1)
          if (idx1 == 1) then
             idx2 = 2
          elseif (idx1 == N_knots) then
             idx2 = N_knots - 1
          else
             idx2 = idx1 + 1
          end if

          ! calculate the interpolation factor
          f = (wn_grid(i) - knots(idx1)) / (knots(idx2) - knots(idx1))

          ! calculate the ILS value at the grid point
          ! (delta wavelength / wn, spectral sample, footprint=1, band=band)
          ils_relative_response(:,i,1,band) = (1 - f) * ils_relative_response_2d(5000-cutoff:5000+cutoff,idx1) + &
               f * ils_relative_response_2d(5000-cutoff:5000+cutoff,idx2)

          ! calculate the ILS delta wavelength (!) for this spectral sample!
          ! Keep in mind, we want to do wavelength, so the delta wavelength will
          ! change slightly since the ILS is originally given in delta wavenumber.
          ils_delta_lambda(:,i,1,band) = 1d4 / (wn_grid(i) + delta_wn(:)) - wl_grid(i)

       enddo

    end do ! End band loop 2, 3
    ! All done!

  end subroutine gosat_read_ils_data

  !> @brief Reads all sounding quality flags in the L1B file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param sounding_qual_flag Sounding Quality flag array (fp, frame)
  subroutine gosat_read_sounding_qual_flag(l1b_file_id, sounding_qual_flag)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    integer, dimension(:,:), allocatable, intent(out) :: sounding_qual_flag

    character(len=*), parameter :: fname = "oco2_read_sounding_qual_flag(oco2)"
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    integer, dimension(:), allocatable :: tmp

    ! Get the 1D array
    call read_INT_hdf_dataset(l1b_file_id, "SoundingHeader/sounding_qual_flag", &
         tmp, dset_dims)

    ! Create the fake footprint dimension
    allocate(sounding_qual_flag(1, dset_dims(1)))
    sounding_qual_flag(1,:) = tmp(:)

    deallocate(tmp)

  end subroutine gosat_read_sounding_qual_flag

  !> @brief Read the dispersion coefficients from the L1B file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param dispersion_coeffs Unallocated array for dispersion coefficients (coef, fp, band)
  subroutine gosat_read_l1b_dispersion(l1b_file_id, dispersion_coeffs)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    double precision, allocatable, intent(out) :: dispersion_coeffs(:,:,:)

    integer(hsize_t), allocatable :: dset_dims(:)
    character(len=*), parameter :: fname = "gosat_read_l1b_dispersion"
    integer, parameter :: Npoly = 5
    double precision :: coeffs(3,2)
    type(string) :: band_str(3)
    integer :: band, num_pixel
    integer :: i,j
    double precision, allocatable :: wn_grid(:), wl_grid(:)
    double precision, allocatable :: adata(:,:), bdata(:,:)
    double precision, allocatable :: work(:)
    integer :: dgels_info


    band_str(1) = "o2"
    band_str(2) = "weak_co2"
    band_str(3) = "strong_co2"

    coeffs(1,1) = 12899.80850747
    coeffs(1,2) = 0.19949289
    coeffs(1,1) = coeffs(1,1) - 4 * coeffs(1,2) !UNCLEAR WHY I NEED THIS

    coeffs(2,1) = 5799.85668369
    coeffs(2,2) = 0.19949289
    coeffs(2,1) = coeffs(2,1) - 2.5 * coeffs(2,2) !UNCLEAR WHY I NEED THIS

    coeffs(3,1) = 4799.99833751
    coeffs(3,2) = 0.19949289
    coeffs(3,1) = coeffs(3,1) - coeffs(3,2) !UNCLEAR WHY I NEED THIS

    ! GOSAT-mode translates the spectra into wavelength space, so the 2-coefficient
    ! linear dispersion in wavenumbers will turn into a X-coefficient non-linear
    ! dispersion in wavelength.

    ! Coeffs, footprints, bands
    allocate(dispersion_coeffs(Npoly, 1, 3))

    do band = 1, 3

       call get_HDF5_dset_dims(l1b_file_id, "SoundingSpectra/radiance_" // band_str(band), dset_dims)
       num_pixel = dset_dims(1)

       if (allocated(wn_grid)) deallocate(wn_grid)
       if (allocated(wl_grid)) deallocate(wl_grid)

       allocate(wn_grid(num_pixel))
       allocate(wl_grid(num_pixel))

       ! Construct the wavelength grid
       do i = 1, num_pixel
          wn_grid(i) = coeffs(band,1) + i * coeffs(band,2)
          wl_grid(i) = 1d4 / wn_grid(i)
       end do

       ! Flip wavelength grid
       wl_grid(:) = wl_grid(num_pixel:1:-1)
       wn_grid(:) = wn_grid(num_pixel:1:-1)

       ! Fit coefficients to wavelength grid..
       if (allocated(adata)) deallocate(adata)
       allocate(adata(num_pixel, Npoly))
       if (allocated(bdata)) deallocate(bdata)
       allocate(bdata(num_pixel, 1))
       if (allocated(work)) deallocate(work)
       allocate(work(2 * num_pixel))
       adata(:,:) = 0
       bdata(:,:) = 0

       ! Feed the work matrices..
       do i = 1, num_pixel
          bdata(i,1) = wl_grid(i)
          adata(i,1) = 1
          do j = 1, Npoly - 1
             adata(i,j+1) = DBLE(i) ** j ! We fit 1-based dispersion
          end do
       end do

       call DGELS('N', &
            num_pixel, &
            Npoly, &
            1, &
            adata, &
            num_pixel, &
            bdata, &
            num_pixel, &
            work, &
            2 * num_pixel, &
            dgels_info)

       if (dgels_info /= 0) then
          call logger%fatal(fname, "Failed to fit dispersion in wavelength space.")
          stop 1
       end if

       ! Copy result into pre-allocated array
       dispersion_coeffs(1:Npoly,1,band) = bdata(1:Npoly,1)

    end do

  end subroutine gosat_read_l1b_dispersion

  !> @brief Read variables related to the sounding scene geometry from L1B
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param band Band number
  !> @param SZA SZA array (fp, frame)
  !> @param SAA SAA array (fp, frame)
  !> @param VZA VZA array (fp, frame)
  !> @param VAA VAA array (fp, frame)
  subroutine gosat_read_sounding_geometry(l1b_file_id, band, N_fp, N_fr, &
       observation_mode, SZA, SAA, VZA, VAA)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    integer, intent(in) :: band
    integer, intent(in) :: N_fp
    integer, intent(in) :: N_fr
    type(string), intent(in) :: observation_mode
    double precision, dimension(:,:), allocatable, intent(out) :: SZA, SAA, VZA, VAA

    character(len=*), parameter :: fname = "read_sounding_geometry(gosat)"
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    double precision, dimension(:,:,:), allocatable :: tmp_array3d
    double precision, dimension(:), allocatable :: tmp_array1d
    integer :: i

    call logger%debug(fname, "Trying to allocate sounding location arrays.")
    allocate(SZA(N_fp, N_fr))
    allocate(SAA(N_fp, N_fr))
    allocate(VZA(N_fp, N_fr))
    allocate(VAA(N_fp, N_fr))

    if (observation_mode == "downlooking") then

       ! FootprintGeometry fields are (Band, FP, Frame)
       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_solar_zenith", &
            tmp_array3d, dset_dims)
       SZA(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_solar_azimuth", &
            tmp_array3d, dset_dims)
       SAA(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_zenith", &
            tmp_array3d, dset_dims)
       VZA(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_azimuth", &
            tmp_array3d, dset_dims)
       VAA(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

    else

       call logger%error(fname, "Only -downlooking- observation mode implemented!")
       STOP 1

    end if

  end subroutine gosat_read_sounding_geometry

  !> @brief Reads sounding location data (lon, lat, alt, etc.) for the entire L1B file
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param band Instrument band index
  !> @param N_fp Number of footprints
  !> @param N_fr Number of frames
  !> @param observation_mode Observation mode
  !> @param lon Longitude
  !> @param lat Latitude
  !> @param altitude Altitude
  !> @param rel_vel Relative velocity (scene - spacecraft)
  !> @param rel_solar_vel Relative velocity (sun - scene)
  subroutine gosat_read_sounding_location(l1b_file_id, band, N_fp, N_fr, &
       observation_mode, &
       lon, lat, altitude, rel_vel, rel_solar_vel)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    integer, intent(in) :: band
    integer, intent(in) :: N_fp
    integer, intent(in) :: N_fr
    type(string) :: observation_mode

    double precision, allocatable, intent(out) :: lon(:,:)
    double precision, allocatable, intent(out) :: lat(:,:)
    double precision, allocatable, intent(out) :: altitude(:,:)
    double precision, allocatable, intent(out) :: rel_vel(:,:)
    double precision, allocatable, intent(out) :: rel_solar_vel(:,:)

    ! Local
    character(len=*), parameter :: fname = "read_sounding_location(gosat)"
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    double precision, dimension(:,:,:), allocatable :: tmp_array3d
    double precision, dimension(:), allocatable :: tmp_array1d
    integer :: i

    allocate(lon(N_fp, N_fr))
    allocate(lat(N_fp, N_fr))
    allocate(altitude(N_fp, N_fr))

    if (observation_mode == "downlooking") then

       ! FootprintGeometry fields are (Band, FP, Frame)
       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_longitude", &
            tmp_array3d, dset_dims)
       lon(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_latitude", &
            tmp_array3d, dset_dims)
       lat(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

       call read_DP_hdf_dataset(l1b_file_id, "FootprintGeometry/footprint_altitude", &
            tmp_array3d, dset_dims)
       altitude(1,:) = tmp_array3d(1,band,:)
       deallocate(tmp_array3d)

    else

       call logger%error(fname, "Only -downlooking- observation mode implemented!")
       STOP 1

    end if

    ! Keep these guys at zero for the time being?
    allocate(rel_vel(N_fp, N_fr))
    rel_vel(:,:) = 0.0d0
    allocate(rel_solar_vel(N_fp, N_fr))
    rel_solar_vel(:,:) = 0.0d0

  end subroutine gosat_read_sounding_location

  !> @brief Converts a time string to a date object
  !> @param time_string Sounding time string
  !> @param date Date object
  !> @param success Conversion successful?
  subroutine gosat_convert_time_string_to_date(time_string, date, success)

    ! Turn a GOSAT time string into a datetype object

    implicit none
    character(len=*), intent(in) :: time_string
    type(datetime), intent(out) :: date
    logical, intent(inout) :: success
    integer :: iostat
    integer :: year, month, day, hour, minute, second, millisecond

    success = .false.

    ! Grab the various fields/positions from the string and stick them into
    ! the corresponding date/time variables
    read(time_string(1:4), *, iostat=iostat) year
    if (iostat /= 0) return
    read(time_string(6:7), *, iostat=iostat) month
    if (iostat /= 0) return
    read(time_string(9:10), *, iostat=iostat) day
    if (iostat /= 0) return
    read(time_string(12:13), *, iostat=iostat) hour
    if (iostat /= 0) return
    read(time_string(15:16), *, iostat=iostat) minute
    if (iostat /= 0) return
    read(time_string(18:19), *, iostat=iostat) second
    if (iostat /= 0) return
    read(time_string(21:23), *, iostat=iostat) millisecond
    if (iostat /= 0) return

    ! Create datetime object
    date = datetime(year, month, day, hour, minute, &
         second, millisecond)

    success = .true.

  end subroutine gosat_convert_time_string_to_date


  !> @brief Read one single spectrum from the L1B data
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param i_fr Frame index
  !> @param i_fp Footprint index
  !> @param band Band number
  !> @param N_spec Number of spectral points
  !> @param spectrum Output spectral array
  subroutine gosat_read_one_spectrum(l1b_file_id, i_fr, i_fp, band, N_spec, spectrum)

    ! Select one (!) OCO-2 sounding via HDF5 hyperslab selection and feed it
    ! into the array "spectrum". The chosen spectrum is selected by the indices
    ! i_fr (frame index), i_fp (footprint index), and band (number)

    implicit none

    integer(hid_t) :: l1b_file_id
    integer, intent(in) :: i_fr, i_fp, band, N_spec
    double precision, allocatable, intent(inout) :: spectrum(:)

    character(len=*), parameter :: fname = "gosat_read_one_spectrum"
    character(len=999) :: dset_name
    integer(hid_t) :: dset_id, dspace_id, memspace_id
    real, allocatable :: spectrum_raw(:,:)
    integer(hsize_t) :: hs_offset(3), hs_count(3)
    integer(hsize_t) :: dim_mem(2)
    integer :: hdferr
    integer :: i

    ! Set dataset name according to the band we want
    if (band == 1) then
       dset_name = "/SoundingSpectra/radiance_o2"
    else if (band == 2) then
       dset_name = "/SoundingSpectra/radiance_weak_co2"
    else if (band == 3) then
       dset_name = "/SoundingSpectra/radiance_strong_co2"
    else
       call logger%fatal(fname, "Band number must be between 1 and 3!")
       stop 1
    end if

    ! Offset - where do we start our hyperslab? We read the full spectrum, so
    ! the first index is 0, the other two depenend on the indices.
    ! Remember the order in OCO-2 files: (spectral index, footprint, frame)
    ! .. as seen by Fortran

    hs_offset(1) = 0
    hs_offset(2) = 0
    hs_offset(3) = i_fr - 1

    ! We step N_spec in the spectral direction to get the full measurement,
    ! 2 in the polarization direction and 1 in the frame directions (convention)
    hs_count(1) = N_spec
    hs_count(2) = 2
    hs_count(3) = 1

    ! This is the size of the container that we will be writing the spectral
    ! data into.
    dim_mem(1) = N_spec
    dim_mem(2) = 2

    allocate(spectrum(N_spec))
    spectrum(:) = 0.0d0
    ! Spectrum raw still includes both polarizations..
    allocate(spectrum_raw(N_spec, 2))
    spectrum_raw(:,:) = 0.0d0

    ! So this is how a hyperslab selection in HDF5 works. First, get the
    ! dataspace corresponding to the dataset you want to grab from. Then
    ! call h5sselect_hyperslab, and using offset and count, select the
    ! data you want to grab. Now we have to create a memory space which has
    ! the exact same size (not shape necessarily) as the hyperslab selection.
    ! Now using h5dread, using both memory and dataspace id, the data can
    ! be read from the file.

    ! If we have OpenMP, lock this section of the code, to make sure
    ! only one thread at a time is reading in a spectrum.
    ! NOTE: HDF5 (without the parallel) is not designed for concurrent access,
    ! so we MUST restrict reading from a file to one thread/process at a time.
    ! HDF5 (at the moment) cannot be built in thread-safe mode with Fortran
    ! support, so we have to lock OpenMP down for the duration of these
    ! calls. This produces a fair amount of overhead!

!$OMP CRITICAL
    call h5dopen_f(l1b_file_id, dset_name, dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening spectra at: " // trim(dset_name))

    call h5dget_space_f(dset_id, dspace_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error getting dataspace id for " // trim(dset_name))

    call h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, &
         hs_offset, hs_count, hdferr)
    call check_hdf_error(hdferr, fname, "Error performing hyperslab selection.")

    call h5screate_simple_f(2, dim_mem, memspace_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error creating simple memory space.")

    call h5dread_f(dset_id, H5T_NATIVE_REAL, spectrum_raw, dim_mem, &
         hdferr, memspace_id, dspace_id)
    call check_hdf_error(hdferr, fname, "Error reading spectrum data from " // trim(dset_name))

    call h5dclose_f(dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error closing dataset id for " // trim(dset_name))
!$OMP END CRITICAL


    ! Average P and S polarizations
    do i = 1, N_spec
       spectrum(i) = 0.5 * (spectrum_raw(i,1) + spectrum_raw(i,2))
    end do

    ! Flip to make it in increasing wavelength order
    spectrum(:) = spectrum(N_spec:1:-1)


  end subroutine gosat_read_one_spectrum

  !> @brief Check if the radiance array within the bounds that we're interested in
  !> is actually valid.
  !> @param l1b_file_id HDF File ID of the L1B file
  !> @param radiance Radiance array, extracted from the L1B
  !> @param idx_start Starting index of radiance slice to check
  !> @param idx_end Last index of radiance slice to check
  subroutine gosat_check_radiance_valid(l1b_file_id, radiance, idx_start, idx_end, valid)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    double precision, dimension(:), intent(in) :: radiance
    integer, intent(in) :: idx_start, idx_end
    logical, intent(out) :: valid

    valid = .true.

    ! For OCO-2, "bad" radiance points might be flagged by
    ! -999999 values.
    if (COUNT(radiance == -999999.0d0) > 0) then
       valid = .false.
    end if

    if (any(ieee_is_nan(radiance))) then
       valid = .false.
    end if

  end subroutine gosat_check_radiance_valid

  !> @brief Calculate the dispersion array, based on the dispersion coefficients
  !> @param disp_coef dispersion_coefficients (coef, fp, band)
  !> @param dispersion dispersion array (pixel)
  !> @param band Band number
  !> @param fp Footprint number
  subroutine gosat_calculate_dispersion(disp_coef, dispersion, band, fp)

    implicit none

    double precision, intent(in) :: disp_coef(:)
    integer, intent(in) :: band
    integer, intent(in) :: fp
    double precision, intent(out) :: dispersion(:)

    ! Local variables
    integer :: pix, order

    dispersion(:) = 0.0d0

    do pix=1, size(dispersion)
       do order=1, size(disp_coef)
          dispersion(pix) = dispersion(pix) + (dble(pix) ** (order-1) * disp_coef(order))
       end do
    end do

  end subroutine gosat_calculate_dispersion



  subroutine gosat_read_gain_mode(l1b_file_id, gain)
    integer(hid_t), intent(in) :: l1b_file_id
    integer, allocatable, intent(inout):: gain(:)

    character(len=*), parameter :: fname = "gosat_read_gain_mode"
    character(len=6), dimension(:,:), allocatable :: tmp_array2d
    character(len=999) :: dset_name
    integer :: hdferr
    integer(hid_t) :: dset_id, filetype
    integer(hsize_t), dimension(:), allocatable :: dset_dims
    integer :: i


    call h5dopen_f(l1b_file_id, "/SoundingHeader/gain_swir", dset_id, hdferr)
    call check_hdf_error(hdferr, fname, "Error opening: /SoundingHeader/gain_swir")
    call get_HDF5_dset_dims(l1b_file_id, "/SoundingHeader/gain_swir", dset_dims)

    ! Difficult to figure out which kind of character-type we have in the HDF
    ! file, so let's just grab it.
    call h5dget_type_f(dset_id, filetype, hdferr)
    allocate(tmp_array2d(dset_dims(1), dset_dims(2)))

    call h5dread_f(dset_id, filetype, tmp_array2d, dset_dims, hdferr)
    call check_hdf_error(hdferr, fname, "Error reading in: /SoundingHeader/gain_swir")

    if (allocated(gain)) deallocate(gain)
    allocate(gain(dset_dims(2)))
    gain(:) = 0

    ! Assign gain mode: M will be 1, H will be 2
    do i = 1, dset_dims(2)
       if (tmp_array2d(1,i)(1:1) == "M") then
          gain(i) = 1
       else if (tmp_array2d(1,i)(1:1) == "H") then
          gain(i) = 2
       end if
    end do

  end subroutine gosat_read_gain_mode


  !> @brief Read the CNV coefficients needed for noise calculation
  !> @param l1b_file_id HDF file id for L1B file
  !> @param band Band number
  !> @param N_frame number of frames in orbit
  !> @param N_spec number of spectral elements for this band
  !> @param cnv_coefs Array to hold CNV coefs
  subroutine gosat_read_cnv(l1b_file_id, band, N_frame, N_spec, cnv_coefs)

    implicit none

    integer(hid_t), intent(in) :: l1b_file_id
    integer, intent(in) :: band
    integer, intent(in) :: N_frame
    integer, intent(in) :: N_spec
    double precision, allocatable, intent(inout) :: cnv_coefs(:,:,:,:)

    integer(hsize_t), dimension(:), allocatable :: dset_dims
    real, dimension(:,:,:), allocatable :: tmp_array3d
    real, dimension(:,:), allocatable :: noise_coefs

    character(len=999) :: dset_name_medium, dset_name_high, dset_name_noise
    integer(hid_t) :: dset_id, dtype
    integer :: hdferr
    integer :: i,j,k

    if (allocated(cnv_coefs)) deallocate(cnv_coefs)

    ! pixels, P=1 or S=2, frames, gain mode M=1 or H=2

    allocate(cnv_coefs(N_spec, 2, N_frame, 2))
    cnv_coefs(:,:,:,:) = 1e-10

    if (band == 1) then
       dset_name_medium = "/InstrumentHeader/cnv_coef_medgain_o2"
       dset_name_high = "/InstrumentHeader/cnv_coef_highgain_o2"
       dset_name_noise = "/SoundingSpectra/noise_o2_l1b"
    else if (band == 2) then
       dset_name_medium = "/InstrumentHeader/cnv_coef_medgain_weak_co2"
       dset_name_high = "/InstrumentHeader/cnv_coef_highgain_weak_co2"
       dset_name_noise = "/SoundingSpectra/noise_weak_co2_l1b"
    else if (band == 3) then
       dset_name_medium = "/InstrumentHeader/cnv_coef_medgain_strong_co2"
       dset_name_high = "/InstrumentHeader/cnv_coef_highgain_strong_co2"
       dset_name_noise = "/SoundingSpectra/noise_strong_co2_l1b"
    end if

    ! CAUTION!!!
    ! CNV coefficients and noise values in L1B file are single precision..

    ! Read noise coeffs
    call get_HDF5_dset_dims(l1b_file_id, trim(dset_name_noise), dset_dims)
    call h5dopen_f(l1b_file_id, trim(dset_name_noise), dset_id, hdferr)
    call h5dget_type_f(dset_id, dtype, hdferr)
    allocate(noise_coefs(dset_dims(1), dset_dims(2)))
    call h5dread_f(dset_id, dtype, noise_coefs, dset_dims, hdferr)

    ! Read Meidum gain

    call get_HDF5_dset_dims(l1b_file_id, trim(dset_name_medium), dset_dims)
    call h5dopen_f(l1b_file_id, trim(dset_name_medium), dset_id, hdferr)
    call h5dget_type_f(dset_id, dtype, hdferr)

    allocate(tmp_array3d(dset_dims(1), dset_dims(2), dset_dims(3)))
    call h5dread_f(dset_id, dtype, tmp_array3d, dset_dims, hdferr)
    cnv_coefs(:,:,:,1) = tmp_array3d(:,:,:)
    deallocate(tmp_array3d)

    ! Read gain
    call get_HDF5_dset_dims(l1b_file_id, trim(dset_name_high), dset_dims)
    call h5dopen_f(l1b_file_id, trim(dset_name_high), dset_id, hdferr)
    call h5dget_type_f(dset_id, dtype, hdferr)

    allocate(tmp_array3d(dset_dims(1), dset_dims(2), dset_dims(3)))
    call h5dread_f(dset_id, dtype, tmp_array3d, dset_dims, hdferr)
    cnv_coefs(:,:,:,2) = tmp_array3d(:,:,:)
    deallocate(tmp_array3d)

    ! NOTE
    ! The noise calculation is:
    ! noise = SoundingSpectra/noise_{bandname}_l1b * InstrumentHeader/cnv_coef_{gain}_{bandname}
    ! where {bandname} = o2, weak_co2, strong_co2 and {gain} = medgain, highgain.
    ! Here, we multiply the noise_{bandname}_l1 values into the cnv coefficients, so that the
    ! `cnv_coefs` array can be used to calculate the per-pixel noise later on.

    do i = 1, size(cnv_coefs, 1) ! loop over pixels
       do j = 1, size(cnv_coefs, 3) ! loop over frames/scenes
          do k = 1, 2 ! polarization P,S
             cnv_coefs(i,k,j,1) = cnv_coefs(i,k,j,1) * noise_coefs(1,j) ! med gain
             cnv_coefs(i,k,j,2) = cnv_coefs(i,k,j,2) * noise_coefs(2,j) ! high gain
          end do
       end do
    end do


  end subroutine gosat_read_cnv


  subroutine gosat_calculate_noise( &
       cnv_coefs, &
       i_fr, &
       idx_start, &
       gain, &
       noise &
    )

    double precision, allocatable, intent(in) :: cnv_coefs(:,:,:,:)
    integer, intent(in) :: i_fr
    integer, intent(in) :: idx_start
    integer, intent(in) :: gain(:)
    double precision, intent(inout) :: noise(:)
    integer :: i

    do i = 1, size(noise)

       noise(i) = 0.5 * sqrt( &
            cnv_coefs(i + idx_start - 1, 1, i_fr, gain(i_fr))**2 + & ! P-pol
            cnv_coefs(i + idx_start - 1, 2, i_fr, gain(i_fr))**2 & ! S-pol
            )

    end do

  end subroutine gosat_calculate_noise

subroutine gosat_read_L2CPr_file(file_id, prior_gas_profiles, prior_gas_profiles_pressures, gas_strings, atm)

    implicit none
    integer(hid_t), intent(in) :: file_id
    double precision, allocatable, intent(inout) :: prior_gas_profiles(:,:,:,:)
    double precision, allocatable, intent(inout) :: prior_gas_profiles_pressures(:,:,:)
    type(string), intent(in) :: gas_strings(:)
    type(atmosphere), intent(inout) :: atm

    ! Function name
    character(len=*), parameter :: fname = "gosat_read_L2CPr_file"
    character(len=99) :: gas_lower
    type(string) :: tmp_gas
    character(len=99) :: tmp_str
    integer :: num_gases
    integer :: num_levels
    integer :: num_scenes
    logical :: result_exists
    integer(hsize_t), allocatable :: dset_dims(:)
    double precision, allocatable :: tmp_array_2d(:,:), tmp_array_3d(:,:,:), tmp_array_4d(:,:,:,:)
    integer :: hdferr
    integer :: i

    ! If the atmosphere structure was already allocated, deallocate it first
    if (allocated(atm%p)) deallocate(atm%p)
    if (allocated(atm%T)) deallocate(atm%T)
    if (allocated(atm%sh)) deallocate(atm%sh)
    if (allocated(atm%sh_layers)) deallocate(atm%sh_layers)
    if (allocated(atm%gas_names)) deallocate(atm%gas_names)
    if (allocated(atm%gas_index)) deallocate(atm%gas_index)
    if (allocated(atm%gas_vmr)) deallocate(atm%gas_vmr)
    if (allocated(atm%altitude_levels)) deallocate(atm%altitude_levels)
    if (allocated(atm%altitude_layers)) deallocate(atm%altitude_layers)
    if (allocated(atm%grav)) deallocate(atm%grav)
    if (allocated(atm%grav_layers)) deallocate(atm%grav_layers)
    if (allocated(atm%ndry)) deallocate(atm%ndry)


    num_gases = size(gas_strings)
    num_levels = 0

    tmp_str = "/CO2Prior/co2_prior_profile_cpr"
    call get_HDF5_dset_dims(file_id, trim(tmp_str), dset_dims)
    num_levels = dset_dims(1) ! Store number of levels
    num_scenes = dset_dims(4) ! Store the number of scenes in this file


    allocate(atm%T(num_levels))
    allocate(atm%p(num_levels))
    allocate(atm%sh(num_levels))
    allocate(atm%sh_layers(num_levels - 1))
    allocate(atm%gas_names(num_gases))
    allocate(atm%gas_vmr(num_levels, num_gases))
    allocate(atm%gas_index(num_gases))
    allocate(atm%altitude_levels(num_levels))
    allocate(atm%altitude_layers(num_levels - 1))
    allocate(atm%grav(num_levels))
    allocate(atm%grav_layers(num_levels - 1))
    allocate(atm%ndry(num_levels))

    ! levels, gas, footprint, frame (we fix footprint to 1 for GOSAT)
    allocate(prior_gas_profiles(num_levels, num_gases, 1, num_scenes))
    ! levels, footprint, frame
    allocate(prior_gas_profiles_pressures(num_levels, 1, num_scenes))

    ! Read in the L2CPr pressure levels (can be different from MET data?)
    call read_DP_hdf_dataset(file_id, "/Meteorology/vector_pressure_levels_met", &
         tmp_array_4d, dset_dims)

    prior_gas_profiles_pressures(:,1,:) = tmp_array_4d(:,1,1,:)
    deallocate(dset_dims)
    deallocate(tmp_array_4d)

    do i = 1, size(gas_strings)

       atm%gas_names(i) = gas_strings(i)

       ! "gas_index" matches the column of the gas_vmr array to the gas/spectroscopy
       ! number in the config file. Here, the matching is easy (compared to the
       ! atmopshere text file), since we are looping over "gas_strings" which is
       ! already the order of gas objects.
       ! atm%gas_index(1) = 2 would mean that the gas corresponding to [gas-1] is
       ! stored in column 2 of the prior_gas_profiles(:,2,:,:) array, or
       ! gas_vmr(:,2) etc.
       ! The way we are reading this in, however,  means that it will always be
       ! matching exactly to the order of [gas-X] sections in the config..
       atm%gas_index(i) = i

       if (gas_strings(i)%lower() == "h2o") then
          call logger%debug(fname, "Skipping water vapor (will be taken from MET).")
          cycle
       end if

       if (gas_strings(i)%lower() == "o2") then
          call logger%debug(fname, "Skipping oxygen (will be set to 0.2095).")
          prior_gas_profiles(:, i, :, :) = 0.2095
          cycle
       end if


       call logger%debug(fname, "Loading prior profiles for gas: " // gas_strings(i)%chars())

       tmp_gas = gas_strings(i)%lower()
       write(tmp_str, '(A,A,A,A,A)') "/", gas_strings(i)%chars(), "Prior/", tmp_gas%chars(), "_prior_profile_cpr"
       call h5lexists_f(file_id, trim(tmp_str), result_exists, hdferr)

       call read_DP_hdf_dataset(file_id, trim(tmp_str), tmp_array_4d, dset_dims)
       prior_gas_profiles(:, i, 1, :) = tmp_array_4d(:,1,1,:)
       deallocate(tmp_array_4d)
       deallocate(dset_dims)

    end do

    atm%num_levels = num_levels
    atm%num_gases = num_gases

  end subroutine gosat_read_L2CPr_file


end module gosat_mod
