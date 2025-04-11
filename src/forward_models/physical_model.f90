!> @brief Physics-based retrieval method
!> @file physical_model.f90
!> @author Peter Somkuti
!>
!> @details
!> These are the subroutines required to do a physics-based retrieval. Just like the
!> guanter_model_mod, this module sets up some module-wide variables, and then loops
!> over all specified windows to perform the retrievals for all soundings according to
!> the retrieval options from the config file. All these module-wide variables are
!> then being accessed buy the physical_fm (physical forward model) subroutine. Obviously
!> this requires all the L1b and MET data (apart from the spectra) to be read into
!> memory, so the memory footprint is going to be a few GB. However, this makes it also
!> fairly fast.

module physical_model_mod

  ! User modules
  use scene_mod
  use physical_model_addon_mod

  use file_utils_mod, only: get_HDF5_dset_dims, check_hdf_error, write_DP_hdf_dataset, &
       read_DP_hdf_dataset, write_INT_hdf_dataset
  use control_mod, only: CS_t
  use instruments_mod, only: generic_instrument
  use gosat_mod
  use oco2_mod
  use solar_model_mod
  use math_utils_mod
  use misc_utils_mod
  use statevector_mod
  use Beer_Lambert_mod
  use XRTM_mod
  use absco_mod
  use gas_tau_mod
  use spectroscopy_utils_mod
  use smart_first_guess_mod
  use aerosols_mod
  use jacobians_mod
  use Rayleigh_mod

  ! Third-party modules
  use logger_mod, only: logger => master_logger
  use datetime_module
  use doppler_solar_module
  use stringifor

  ! System modules
  use ISO_FORTRAN_ENV
  use OMP_LIB
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan

  implicit none

  public :: physical_retrieval
  private :: physical_fm, calculate_dispersion_limits

  !> Spacing of the high-resolution wavelength grid in um
  double precision :: hires_spacing
  !> Padding (left and right) of the hires wl grid to accomodate ILS
  double precision :: hires_pad
  !> High resolution wavelength grid in um
  double precision, allocatable :: hires_grid(:)
  !> Number of gridpoints on the high resolution grid
  integer :: N_hires
  !> Results from previous GASBAG runs, if needed
  type(former_results_t) :: former_results
  !> Dispersion/wavelength array (detector pixel, footprint, band)
  double precision, allocatable :: dispersion(:,:,:)
  !> Sounding IDs (integer type 8 to accomodate OCO-2 for now), (footprint, frame)
  integer(8), allocatable :: sounding_ids(:,:)
  !> Sounding quality flag
  integer, allocatable :: sounding_qual_flag(:,:)
  !> Sounding IDs from MET file (integer type 8 to accomodate OCO-2 for now), (footprint, frame)
  integer(8), allocatable :: sounding_ids_met(:,:)
  !> Sounding time strings
  character(len=25), allocatable :: frame_time_strings(:)
  !> Solar zenith angles
  double precision, allocatable :: SZA(:,:)
  !> Solar azimuth angles
  double precision, allocatable :: SAA(:,:)
  !> Viewing/satellite zenith angles
  double precision, allocatable :: VZA(:,:)
  !> Viewing/satellite azimuth angles
  double precision, allocatable :: VAA(:,:)
  !> Sounding footprint longitudes
  double precision, allocatable :: lon(:,:)
  !> Sounding footprint latitudes
  double precision, allocatable :: lat(:,:)
  !> Sounding footprint altitudes
  double precision, allocatable :: altitude(:,:)
  !> Relative velocities between footprint on surface and spacecraft
  double precision, allocatable :: relative_velocity(:,:)
  !> Relative velocities between footprint on surface and the fixed sun
  double precision, allocatable :: relative_solar_velocity(:,:)

  !> ILS spectral dimension (delta wavelength, um), shape: (wl, pixel, footprint, band)
  real, allocatable :: ils_delta_lambda(:,:,:,:)
  !> ILS amplitude, shape: (wl, pixel, footprint, band)
  real, allocatable :: ils_relative_response(:,:,:,:)

  !> L1B gain mode (for GOSAT): we choose gain = 1 means "M", gain = 2 means "H"
  integer, allocatable :: gain(:)
  !> L1B dispersion coefficients (pixel, footprint, band)
  double precision, allocatable :: dispersion_coefs(:,:,:)
  !> L1B SNR coefficients needed for noise calculation (coefficient, pixel, footprint, band)
  double precision, allocatable :: snr_coefs(:,:,:,:)
  !> L1B CNV coefficients needed for noise calculation for GOSAT (pixel, P or S, frame, gain .. 1=medium, 2=high)
  double precision, allocatable :: cnv_coefs(:,:,:,:)
  !> L1B Stokes coefficients
  double precision, allocatable :: stokes_coef(:,:,:)
  !> List of 'bad'-flagged detector pixels
  integer, allocatable :: bad_sample_list(:,:,:)
  !> If required, an array to hold the spike value (pixel, footprint, band)
  integer, allocatable :: spike_list(:,:,:)
  !> For OCO-types, we need the maximally allowed radiance
  double precision, allocatable :: MaxMS(:)

  !> MET data temperature profiles (level, footprint, frame)
  double precision, allocatable :: met_T_profiles(:,:,:)
  !> MET data pressure levels (level, footprint, frame)
  double precision, allocatable :: met_P_levels(:,:,:)
  !> MET data specific humidity profiles (level, footprint, frame)
  double precision, allocatable :: met_SH_profiles(:,:,:)
  !> MET data surface pressure (footprint, frame)
  double precision, allocatable :: met_psurf(:,:)
  !> PRIOR gas profiles (level, gas, footprint, frame)
  double precision, allocatable :: prior_gas_profiles(:,:,:,:)
  !> PRIOR gas profile pressure levels (level, footprint, frame)
  double precision, allocatable :: prior_gas_profiles_pressures(:,:,:)

  !> Externally used surface albedo values (footprint, frame)
  double precision, allocatable :: external_surface_albedo(:,:)
  !> Externally used pressure levels (footprint, frame, level)
  double precision, allocatable :: external_pressure_levels(:,:,:)
  !> Externally used altitude levels (footprint, frame, level)
  double precision, allocatable :: external_altitude_levels(:,:,:)

  ! The initial atmosphere provided by the config file, this is the basis
  ! for all scene-dependent atmospheres. The pressure levels of initial_atm
  ! will be used for all retrievals, but the T and SH profiles are taken from
  ! the MET files (if they exist).

  !> Initial atmosphere as read from the text file
  type(atmosphere) :: initial_atm

  !> The solar (pseudo-transmittance) spectrum as read in from file (wavelength, transmission)
  double precision, allocatable :: solar_spectrum(:,:)
  !> The solar (pseudo-transmittance) spectrum on the regular wavelength grid (wavelength, transmission)
  double precision, allocatable :: solar_spectrum_regular(:,:)
  !> The solar continuum read from an OCO-like HDF-file (wavelegnth, radiance)
  double precision, allocatable :: solar_continuum_from_hdf(:,:)
  !> The number of solar spectrum points (as read from the file)
  integer :: N_solar

  !> On request, we can pre-load ALL spectra from the L1B file (pixel, footprint, frame)
  double precision, dimension(:,:,:), allocatable :: all_L1B_radiances
  !> Final modelled radiances (pixel, footprint, frame)
  double precision, dimension(:,:,:), allocatable :: final_radiance
  !> Measured radiances (pixel, footprint, frame)
  double precision, dimension(:,:,:), allocatable :: measured_radiance
  !> Calculated noise radiances (pixel, footprint, frame)
  double precision, dimension(:,:,:), allocatable :: noise_radiance
  !> Wavelength array (pixel, footprint, frame)
  double precision, dimension(:,:,:), allocatable :: wavelength_radiance

  !> Global state vector construct
  type(statevector) :: global_SV
  !> Result container
  type(result_container) :: results

  !> RT model Beer-Lambert
  integer, parameter :: RT_BEER_LAMBERT = 0
  !> RT model XRTM
  integer, parameter :: RT_XRTM = 1


contains

  !> @brief The physical_retrieval routine reads in all the necessary L1b and MET
  !> data and prepares for the forward model to be run.
  !> @param my_instrument Instrument entity
  !> @param CS Control structure entity
  !> @details
  !> The "physical_retrieval" subroutine is roughly set up in the following way.
  !>
  !> Set-up phase
  !> ------------
  !> First, the MET file is opened and read in (if required), along with some
  !> other L1B file variables. These variables are generally arrays which are
  !> to be accessed throughout every single retrieval, e.g. a temperature profile,
  !> or a surface pressure, or the stokes coefficients for a particular scene.
  !> To improve performance, all these variables are read in AT ONCE during this
  !> set-up phase and kept in memory for the duration of the retrieval process.
  !> This obviously places some burden on the memory resources, however memory
  !> is cheap and plentiful. For OCO-2-type granule sizes of ~60k scenes, the
  !> memory footprint does not seem to exceed a few GBs.
  !>
  !> Retrieval window loop
  !> ---------------------
  !> GASBAG is configured on a "window" basis, where "window" has the meaning
  !> of one (!) single-band retrieval configuration, consiting of all required
  !> parameters that define a retrieval. The user can populate the configuration
  !> file with many such configurations, and GASBAG will process all of them in
  !> order of labelling. After the set-up phase, the program enters the loop which
  !> iterates over all retrieval windows. For each window, GASBAG assesses which
  !> gases and aerosols are used and loads those into memory.  The spectroscopy
  !> data associated with each gas is processed and loaded, as is the solar model,
  !> and all other data which are to be accessed by every retrieved scene, such as
  !> sounding location and scene geometry, etc. Result containers are set up, and
  !> the initial state vector is populated.
  !>
  !> After all this is done, two inner loops within the retrieval window loop
  !> are executed, which iterates over footprint/frame (across-track, along-track).
  !> This double inner loop is threaded via OpenMP, allowing to spread the
  !> computation onto several physical and logical cores. The speed-up is not
  !> quite linear, as there is some overhead, depending on the retrieval set-up.
  !> If GASBAG is configured to read-in the L1B radiances one-by-one, then the
  !> bottleneck due to OMP_CRITICAL directives is significant. Since HDF5 does
  !> not allow for parallel access for read, we have to use OMP_CRITICAL to make
  !> sure that only one thread at a time is accessing and reading the L1B file.
  !> This means that the OpenMP scheduler has to keep other threads on hold.
  !> A feature was added to GASBAG to read-in the L1B spectra during the set-up
  !> phase, which should reduce that bottleneck. However a similar bottleneck is
  !> currently identified for the logger, where we also have to wait to make sure
  !> that only one thread at a time is writing to the logfile.
  !>
  !>
  subroutine physical_retrieval(my_instrument, CS)

    implicit none
    class(generic_instrument), intent(in) :: my_instrument
    type(CS_t), intent(inout) :: CS

    ! HDF5 file handlers for the L1b file and the MET file
    integer(hid_t) :: l1b_file_id, met_file_id, prior_file_id, arp_file_id, output_file_id
    integer(hid_t) :: tmp_file_id
    ! Variable to hold group ID
    integer(hid_t) :: result_gid
    ! Does a spike/bad_sample data field exist?
    logical :: spike_exists, bad_sample_exists, result_exists, met_sounding_exists
    ! Dimensions for the read-in of MET/L1b data
    integer(hsize_t), allocatable :: dset_dims(:)
    ! HDF error variable
    integer :: hdferr
    ! Holders for temporary strings and dataset names to grab L1b/MET data
    character(len=999) :: dset_name, tmp_str
    ! Name of this function for debugging
    character(len=*), parameter :: fname = "physical_retrieval"
    ! What are the dimensions of the ABSCO file used?
    integer :: absco_dims
    ! What are the smallest and largest values of all ILSs in the L1b file
    ! for this given band? Needed to calculate hires_pad
    double precision :: ils_min_wl, ils_max_wl
    ! Number of frames, footprints, detector pixels and bands
    ! required vor various loops
    integer :: num_frames, num_fp, num_pixel, num_band
    ! Loop variables
    integer :: i, j, i_fp, i_fr, i_win, band
    ! Thread number for openMP
    integer :: this_thread
    ! Return value of physical_fm, tells us whether this one has converged or not
    logical :: this_converged
    ! Number of iterations used by physical_fm
    integer :: this_iterations
    integer :: retr_count
    integer :: total_number_todo
    ! CPU time stamps and mean duration for performance analysis
    double precision :: cpu_time_start, cpu_time_stop
    integer :: frame_start, frame_skip, frame_stop

    double precision, allocatable :: land_fraction(:,:)

    ! Open up the MET file
    if (CS%algorithm%observation_mode == "downlooking") then
       call h5fopen_f(CS%input%met_filename%chars(), &
            H5F_ACC_RDONLY_F, CS%input%met_file_id, hdferr)
       call check_hdf_error(hdferr, fname, "Error opening MET file: " &
            // trim(CS%input%met_filename%chars()))
       ! Store HDF file handler for more convenient access
       met_file_id = CS%input%met_file_id
    else
       call logger%debug(fname, "Not loading MET data.")
    end if

    ! If a profile file is supplied, open it up
    if (CS%input%prior_filename /= "") then
       call h5fopen_f(CS%input%prior_filename%chars(), &
            H5F_ACC_RDONLY_F, CS%input%prior_file_id, hdferr)
       call check_hdf_error(hdferr, fname, "Error opening prior file: " &
            // trim(CS%input%prior_filename%chars()))
       ! Store HDF file handler for more convenient access
       prior_file_id = CS%input%prior_file_id
    end if

    ! If an ARP file is supplied, open it up
    if (CS%input%arp_filename /= "") then
       call h5fopen_f(CS%input%arp_filename%chars(), &
            H5F_ACC_RDONLY_F, CS%input%arp_file_id, hdferr)
       call check_hdf_error(hdferr, fname, "Error opening ARP file: " &
            // trim(CS%input%arp_filename%chars()))
       ! Store HDF file handler for more convenient access
       arp_file_id = CS%input%arp_file_id
    end if

    ! Store HDF file handler for more convenient access
    l1b_file_id = CS%input%l1b_file_id
    output_file_id = CS%output%output_file_id
    this_thread = 0

    ! Grab number of frames and footprints
    num_frames = CS%general%N_frame
    num_fp = CS%general%N_fp
    ! Grab number of bands
    num_band = CS%general%N_bands

    !---------------------------------------------------------------------
    ! INSTRUMENT-DEPENDENT SET UP OF L1B AND MET DATA
    !---------------------------------------------------------------------

    ! Read in MET and L1B data, this is instrument-dependent, so we need to
    ! make our instrument select here as well.
    select type(my_instrument)
    type is (oco2_instrument)

       call my_instrument%oco2_read_MET_data(met_file_id, l1b_file_id, &
            CS%algorithm%observation_mode, &
            met_P_levels, met_T_profiles, met_SH_profiles, met_psurf)

       ! Pressure levels of p=0 don't agree well with the rest of the code,
       ! especially when logarithms are calculated. So I'm replacing them
       ! right here with a small value.
       ! (This really shouldn't occur anyway)
       if (allocated(met_P_levels)) then
           where (met_P_levels < 1d-10) met_P_levels = 1d-10
       end if

       if (CS%algorithm%observation_mode == "downlooking") then
          ! These here also only make sense in a downlooking position.
          ! Read in the sounding id's
          call my_instrument%oco2_read_sounding_ids(l1b_file_id, sounding_ids)

          ! We can check if the MET and L1B match up by comparing the sounding_id
          ! field in both files - which should be identical!
          call h5lexists_f(met_file_id, "/SoundingGeometry/sounding_id", &
               met_sounding_exists, hdferr)
          if (met_sounding_exists) then
             call my_instrument%oco2_read_sounding_ids(met_file_id, sounding_ids_met)

             !if (all(sounding_ids == sounding_ids_met)) then
             !   call logger%debug(fname, "L1B and MET have same Sounding IDs - good.")
             !else
             !   call logger%error(fname, "L1B and MET have differing Sounding IDs!")
             !   stop 1
             !end if
          else
             call logger%debug(fname, "MET does not have Sounding IDs - cannot verify if files match.")
          end if

          if (allocated(land_fraction)) deallocate(land_fraction)
          dset_name = "/SoundingGeometry/sounding_land_fraction"
          call read_DP_hdf_dataset(l1b_file_id, dset_name, land_fraction, dset_dims)
          call logger%trivia(fname, "Finished reading in land fraction.")
       end if

       ! Reads the MaxMS field needed to calculate noise levels
       if (allocated(MaxMS)) deallocate(MaxMS)
       dset_name = "/InstrumentHeader/measureable_signal_max_observed"
       call read_DP_hdf_dataset(l1b_file_id, dset_name, MaxMS, dset_dims)

       ! Grab the SNR coefficients for noise calculations
       call my_instrument%oco2_read_l1b_snr_coef(l1b_file_id, snr_coefs)
       ! Read the time strings
       call my_instrument%oco2_read_time_strings(l1b_file_id, frame_time_strings)

       ! Read in the instrument ILS data
       ! If an ARP file is supplied, we need to prioritize that
       if (CS%input%arp_filename /= "") then
          call my_instrument%oco2_read_ils_data(arp_file_id, ils_delta_lambda, &
               ils_relative_response)
       else
          ! Otherwise, just read from the L1B file..
          call my_instrument%oco2_read_ils_data(l1b_file_id, ils_delta_lambda, &
               ils_relative_response)
       end if
       ! Read in bad sample list (if it exists)
       call h5lexists_f(l1b_file_id, "/InstrumentHeader/bad_sample_list", &
            bad_sample_exists, hdferr)
       if (bad_sample_exists) then
          call my_instrument%oco2_read_bad_sample_list(l1b_file_id, bad_sample_list)
       end if

       ! Read dispersion coefficients and create dispersion array
       call my_instrument%oco2_read_l1b_dispersion(l1b_file_id, dispersion_coefs)

       ! Read sounding quality flags
       call my_instrument%oco2_read_sounding_qual_flag(l1b_file_id, sounding_qual_flag)

       ! Grab the number of spectral pixels in this band - we need to grab the largest value
       ! of all bands here. TODO: This will cause problems if we have different number of
       ! pixels for the different bands!
       num_pixel = 0
       do band=1, num_band
          if (CS%general%N_spec(band) > num_pixel) then
             num_pixel = CS%general%N_spec(band)
          end if
       end do

       allocate(dispersion(num_pixel, num_fp, num_band))

       do band=1, num_band
          do i_fp=1, num_fp
             call my_instrument%oco2_calculate_dispersion(dispersion_coefs(:, i_fp, &
                  band), dispersion(:, i_fp, band), band, i_fp)
          end do
       end do
       ! End OCO-2 type

    type is (gosat_instrument)

       call my_instrument%gosat_read_MET_data(met_file_id, l1b_file_id, &
            CS%algorithm%observation_mode, &
            met_P_levels, met_T_profiles, met_SH_profiles, met_psurf)

       ! Pressure levels of p=0 don't agree well with the rest of the code,
       ! especially when logarithms are calculated. So I'm replacing them
       ! right here with a small value.
       ! (This really shouldn't occur anyway)
       if (allocated(met_P_levels)) then
           where (met_P_levels < 1d-10) met_P_levels = 1d-10
       end if

       ! Sounding IDs
       call my_instrument%gosat_read_sounding_ids(l1b_file_id, sounding_ids)
       ! Read the time strings
       call my_instrument%gosat_read_time_strings(l1b_file_id, frame_time_strings)
       ! Read the ILS
       call my_instrument%gosat_read_ils_data(l1b_file_id, ils_delta_lambda, &
            ils_relative_response)
       ! Read dispersion coefs
       call my_instrument%gosat_read_l1b_dispersion(l1b_file_id, dispersion_coefs)
       ! Read quality flags
       call my_instrument%gosat_read_sounding_qual_flag(l1b_file_id, sounding_qual_flag)
       ! Read gain mode
       call my_instrument%gosat_read_gain_mode(l1b_file_id, gain)

       ! Grab the number of spectral pixels in this band - we need to grab the largest value
       ! of all bands here. TODO: This will cause problems if we have different number of
       ! pixels for the different bands!
       num_pixel = 0
       do band=1, num_band
          if (CS%general%N_spec(band) > num_pixel) then
             num_pixel = CS%general%N_spec(band)
          end if
       end do
       allocate(dispersion(num_pixel, num_fp, num_band))

       do band=1, num_band
          do i_fp=1, num_fp
             call my_instrument%gosat_calculate_dispersion(dispersion_coefs(:, i_fp, &
                  band), dispersion(:, i_fp, band), band, i_fp)
          end do
       end do


    end select

    ! We can also read in the aerosol data right here, as they are the same for
    ! all retrieval windows.
    do i=1, MAX_AEROSOLS
       if (.not. CS%aerosol(i)%used) cycle
       call ingest_aerosol_files(CS%aerosol(i))
    end do

    ! Create the HDF group in which all the results go in the end
    call h5lexists_f(l1b_file_id, "/RetrievalResults", result_exists, hdferr)
    if (.not. result_exists) then
       call h5gcreate_f(output_file_id, "RetrievalResults", result_gid, hdferr)
       call check_hdf_error(hdferr, fname, "Error. Could not create group: RetrievalResults")
    end if

    call h5gcreate_f(output_file_id, "/RetrievalResults/physical", result_gid, hdferr)
    call check_hdf_error(hdferr, fname, "Error. Could not create group: RetrievalResults/physical")


    !---------------------------------------------------------------------
    !---------------------------------------------------------------------
    !
    !
    !
    ! MAIN RETRIEVAL WINDOW LOOP
    !
    !
    !
    !---------------------------------------------------------------------
    !---------------------------------------------------------------------

    ! Loop over all potential user-defined retrieval windows.
    do i_win=1, MAX_WINDOWS

       ! Just skip unused windows
       if (.not. CS%window(i_win)%used) cycle

       call logger%info(fname,  "---------------------------")
       write(tmp_str, '(A, A)') "Processing retrieval window: ", CS%window(i_win)%name%chars()
       call logger%info(fname, trim(tmp_str))
       call logger%info(fname,  "---------------------------")

       ! At the beginning, we check which gases were defined for this window,
       ! and see if a gas with the corresponding name has been defined.
       call MCS_find_gases(CS%window, CS%gas, i_win)

       ! Same for aerosols
       call MCS_find_aerosols(CS%window, CS%aerosol, i_win)

       ! We also check what type of gas priors the user wants to have
       !call MCS_find_gas_priors(CS%window, CS%gas, i_win)

       ! If available, we can try to open up a GASBAG prior file
       if (CS%window(i_win)%GASBAG_prior_file /= "") then
          call logger%info(fname, "Opening up GASBAG prior file: " // CS%window(i_win)%GASBAG_prior_file%chars())

          call h5fopen_f(CS%window(i_win)%GASBAG_prior_file%chars(), H5F_ACC_RDONLY_F, &
               CS%window(i_win)%GASBAG_prior_id, hdferr)
          call check_hdf_error(hdferr, fname, "Error opening GASBAG prior HDF file: " &
               // trim(CS%window(i_win)%GASBAG_prior_file%chars()))
       end if

       ! If we have gases, we want to read in the corresponding spectroscopy data
       ! We have to do this for every microwindow since the cross sections are being
       ! re-gridded for every microwindow.
       if (CS%window(i_win)%num_gases > 0) then
          ! Read in the spectroscopy data, depending on the type
          do i=1, size(CS%window(i_win)%gases)
             ! Which gas are we reading in? As in 'index of CS%gases'
             j = CS%window(i_win)%gas_index(i)

             if (CS%gas(j)%type%lower() == "absco") then
                call logger%info(fname, "Reading in ABSCO-type gas: " // CS%window(i_win)%gases(i))

                call read_absco_HDF( &
                     CS%gas(j)%filename%chars(), &
                     CS%gas(j), &
                     CS%gas(j)%hitran_index, &
                     absco_dims &
                     )
             else
                call logger%fatal(fname, "Spectroscopy type: " // CS%gas(j)%type &
                     // " not implemented!")
                stop 1
             end if
          end do

          ! Read the atmosphere file (if present) and populate the initial_atm structure
          ! with the contents of said file. It is cross-referenced against the gases in the
          ! list of gases in this window. This is non-optional obviously, so the program is
          ! going to stop if it cannot find the specified file.

          ! If a prior file is supplied, the "read_atmosphere portion should be overridden.
          if (CS%input%prior_filename == "") then

             call logger%debug(fname, "Looking into atmosphere file.")
             call read_atmosphere_file(&
                  CS%window(i_win)%atmosphere_file%chars(), &
                  CS%window(i_win)%gases, &
                  initial_atm)

          else

             call logger%debug(fname, "Reading L2Cpr prior atmosphere")

             ! Here, the "atm" object is being allocated, and gas prior profiles are
             ! loaded into memory (prior_gas_profiles). Since pressure profiles are
             ! different for ALL scenes, we do not actually put gas profile values
             ! into the atmosphere object, but that will be done inside the
             ! forward model subroutine.

             select type(my_instrument)
             type is (oco2_instrument)

                call oco2_read_L2CPr_file(&
                     CS%input%prior_file_id, &
                     prior_gas_profiles, &
                     prior_gas_profiles_pressures, &
                     CS%window(i_win)%gases, &
                     initial_atm)

             type is (gosat_instrument)

                call gosat_read_L2CPr_file(&
                     CS%input%prior_file_id, &
                     prior_gas_profiles, &
                     prior_gas_profiles_pressures, &
                     CS%window(i_win)%gases, &
                     initial_atm)

             end select

          end if


          ! If externally supplemented surface albedos are used, read them in
          ! here.

          if (CS%window(i_win)%external_surface_albedo /= "") then

             call h5fopen_f(CS%window(i_win)%external_surface_albedo%chars(), &
                  H5F_ACC_RDONLY_F, tmp_file_id, hdferr)
             call read_DP_hdf_dataset(tmp_file_id, "albedo_order_0", &
                  external_surface_albedo, dset_dims)

          end if

          if (CS%window(i_win)%external_altitude_pressure /= "") then

             call h5fopen_f(CS%window(i_win)%external_altitude_pressure%chars(), &
                  H5F_ACC_RDONLY_F, tmp_file_id, hdferr)
             call read_DP_hdf_dataset(tmp_file_id, "vector_pressure_levels", &
                  external_pressure_levels, dset_dims)
             call read_DP_hdf_dataset(tmp_file_id, "vector_altitude_levels", &
                  external_altitude_levels, dset_dims)

          end if

       end if

       ! The currently used band / spectrometer number
       band = CS%window(i_win)%band
       ! Grab the number of spectral pixels in this band
       num_pixel = CS%general%N_spec(band)

       ! If solar footprint averaging is required - we MUST preload the
       ! spectra here.
       if (CS%algorithm%solar_footprint_averaging .and. &
            .not. CS%input%preload_spectra) then
          call logger%warning(fname, "We will be preloading spectra, regardless of user request.")
          CS%input%preload_spectra = .true.
       end if

       ! We are reading in the sounding geometry and location on a
       ! per-band basis. This might not be necessary for all instruments,
       ! but why not make use of per-band data (like for OCO-2).
       select type(my_instrument)
       type is (oco2_instrument)

          ! If requested - read ALL spectra from the L1B file!
          if (CS%input%preload_spectra) then
             call logger%info(fname, "Reading in all radiances into memory.")
             if (allocated(all_L1B_radiances)) deallocate(all_L1B_radiances)
             call my_instrument%oco2_read_all_spectra(l1b_file_id, band, all_L1B_radiances)
          end if

          ! Read in the measurement geometries - per band
          call my_instrument%oco2_read_sounding_geometry(l1b_file_id, band, &
               CS%general%N_fp, CS%general%N_frame, CS%algorithm%observation_mode, &
               SZA, SAA, VZA, VAA)
          ! Read in the measurement location
          call my_instrument%oco2_read_sounding_location(l1b_file_id, band, &
               CS%general%N_fp, CS%general%N_frame, CS%algorithm%observation_mode, &
               lon, lat, altitude, relative_velocity, relative_solar_velocity)
          ! Grab the L1B stokes coefficients
          call my_instrument%oco2_read_stokes_coef(l1b_file_id, band, &
               CS%general%N_fp, CS%general%N_frame, &
               CS%algorithm%observation_mode, stokes_coef)

          ! Read in Spike filter data, if it exists in this file
          call h5lexists_f(l1b_file_id, "/SpikeEOF", spike_exists, hdferr)
          if (spike_exists) then
             if (allocated(spike_list)) deallocate(spike_list)
             call my_instrument%oco2_read_spike_filter(l1b_file_id, spike_list, band)
          end if

       type is (gosat_instrument)

          ! Read in the measurement geometries - per band
          call my_instrument%gosat_read_sounding_geometry(l1b_file_id, band, &
               CS%general%N_fp, CS%general%N_frame, CS%algorithm%observation_mode, &
               SZA, SAA, VZA, VAA)

          ! Read in the measurement location
          call my_instrument%gosat_read_sounding_location(l1b_file_id, band, &
               CS%general%N_fp, CS%general%N_frame, CS%algorithm%observation_mode, &
               lon, lat, altitude, relative_velocity, relative_solar_velocity)

          ! Manually set the Stokes coefs for GOSAT
          allocate(stokes_coef(4, CS%general%N_fp, CS%general%N_frame))
          stokes_coef(:,:,:) = 0.0
          stokes_coef(1,:,:) = 1.0

          ! Read in the band-dependent noise coefficients (CNV)
          call my_instrument%gosat_read_cnv(l1b_file_id, &
               band, &
               CS%general%N_frame, &
               CS%general%N_spec(band), &
               cnv_coefs &
          )

       end select

       ! Find the smallest and largest delta-lambda values for all ILSs
       ! in this given band to calculate hires_pad.
       ils_min_wl = minval(ils_delta_lambda(1,:,:,band))
       ils_max_wl = maxval(ils_delta_lambda(size(ils_delta_lambda, 1),:,:,band))

       ! This is the amount by which we have to pad the hi-resolution grid in order to
       ! allow for ILS protrusion. (and add small percentage to be on the safe side)
       hires_pad = (ils_max_wl - ils_min_wl) * 1.005d0

       ! TODO:
       ! Add an option here to use the native spectroscopy spacing. If we undersample
       ! the spectroscopy by a lot, this simple way of re-gridding might actually
       ! create rather large errors!

       ! Grab the desired high-resolution wavelength grid spacing
       hires_spacing = CS%window(i_win)%wl_spacing

       ! .. and construct the high-resolution grid from the supplied
       ! microwindow range.
       N_hires = ceiling((CS%window(i_win)%wl_max - CS%window(i_win)%wl_min + 2*hires_pad) &
            / hires_spacing)

       write(tmp_str, '(A,G0.1)') "Number of hires spectral points: ", N_hires
       call logger%info(fname, trim(tmp_str))

       allocate(hires_grid(N_hires))
       do i=1, N_hires
          hires_grid(i) = CS%window(i_win)%wl_min - hires_pad + dble(i-1) * hires_spacing
       end do

       ! For a faster gas-OD calculation, we re-grid the spectroscopy data
       ! as well, such that we do not have to interpolate in the wavelength
       ! dimension every single time.

       if (CS%window(i_win)%num_gases > 0) then
          ! Read in the spectroscopy data, depending on the type
          do i=1, size(CS%window(i_win)%gases)

             j = CS%window(i_win)%gas_index(i)
             call regrid_spectroscopy(CS%gas(j), hires_grid)

          end do
       end if


       ! Read in the solar model - we do this for every band, the reason being
       ! the following. Since the re-gridding procedure is fairly costly, we want
       ! to keep the solar spectrum data as small as possible.

       if (CS%algorithm%solar_type == "toon") then
          call read_toon_solar_spectrum(CS%algorithm%solar_file%chars(), &
               solar_spectrum, &
               CS%window(i_win)%wl_min - hires_pad, &
               CS%window(i_win)%wl_max + hires_pad)

       else if (CS%algorithm%solar_type == "oco_hdf") then

          call read_oco_hdf_solar_spectrum(CS%algorithm%solar_file%chars(), &
               band, &
               solar_spectrum, &
               solar_continuum_from_hdf, &
               CS%window(i_win)%wl_min - hires_pad, &
               CS%window(i_win)%wl_max + hires_pad)


          ! The solar continuum is in units of ph/s/m2/um, but if we are doing GOSAT
          ! retrievals, we must convert to appropriate units of W/m2/um
          solar_continuum_from_hdf(:,2) = solar_continuum_from_hdf(:,2) * &
               SPEED_OF_LIGHT / solar_continuum_from_hdf(:,1) * PLANCK_CONST

       else
          call logger%fatal(fname, "Sorry, solar model type " &
               // CS%algorithm%solar_type%chars() &
               // " is not known.")
       end if

       ! Need this
       N_solar = size(solar_spectrum, 1)

       ! And we also need the solar spectrum on our user-defined
       ! high-resolution wavelength grid.
       allocate(solar_spectrum_regular(N_hires, 2))
       solar_spectrum_regular(:,1) = hires_grid

       call logger%debug(fname, "Re-gridding solar transmission spectrum")
       call pwl_value_1d_v2( &
            N_solar, &
            solar_spectrum(:,1), solar_spectrum(:,2), &
            N_hires, &
            solar_spectrum_regular(:,1), solar_spectrum_regular(:,2))

       call logger%debug(fname, "Finished re-gridding solar transmission spectrum.")
       ! Note that at this point, the solar spectrum is still normalised


       ! Allocate containers to hold the radiances and noise values - if requested!
       if (CS%output%save_radiances) then
          allocate(final_radiance(num_pixel, num_fp, num_frames))
          allocate(measured_radiance(num_pixel, num_fp, num_frames))
          allocate(noise_radiance(num_pixel, num_fp, num_frames))
          allocate(wavelength_radiance(num_pixel, num_fp, num_frames))

          ! We fill these with NaNs. This makes plotting a bit easier, since
          ! most plotting routines (at least Matplotlib does it) just skip NaNs,
          ! so you will only see the values that are populated / used.
          final_radiance(:,:,:) = IEEE_VALUE(1D0, IEEE_QUIET_NAN)
          measured_radiance(:,:,:) = IEEE_VALUE(1D0, IEEE_QUIET_NAN)
          noise_radiance(:,:,:) = IEEE_VALUE(1D0, IEEE_QUIET_NAN)
          wavelength_radiance(:,:,:) = IEEE_VALUE(1D0, IEEE_QUIET_NAN)
       end if

       ! ----------------------------------
       !
       ! Set up state vector structure here
       !
       ! ----------------------------------

       ! We can do this once for every window, and simply clear the contents
       ! of the state vectors inside the loop later on. Might not save an awful
       ! lot, but every little helps, I guess.

       ! At the moment, we can do following state vectors:
       !
       ! Lambertian surface albedo, arbitrary (?) polynomial order
       ! Zero-level offset / SIF (constant)
       ! Instrument disperison, arbitrary (?) polynomial order
       ! Surface pressure
       ! Solar shift and stretch
       ! Gas scalar factor defined on level ranges
       ! ILS stretch/squeeze, arbitrary (?) polynomial order
       ! Aerosol AOD
       ! Aerosol height
       ! Temperature offset
       ! Solar irradiance scaling, arbitrary(?) polyomial order

       ! Parsing the statevector string, that was passed in the window
       ! section and initialize the state vector SV accordingly. This subroutine
       ! needs to access plenty of things in the CS, so we only pass the
       ! window index, and the routine takes care of arranging the rest.

       ! For the beginning, we start by initialising it with the number of levels
       ! as obtained from the initial_atm

       call parse_and_initialize_SV( &
            size(initial_atm%p), &
            CS%window(i_win), &
            CS%gas, &
            CS%aerosol, &
            global_SV)

       call logger%info(fname, "Initialised SV structure")

       ! And now set up the result container with the appropriate sizes for arrays
       call create_result_container( &
            results, &
            num_frames, &
            num_fp, &
            size(global_SV%svap), &
            initial_atm%num_gases, &
            initial_atm%num_levels)

       ! Create the SV names corresponding to the SV indices
       call assign_SV_names_to_result(results, global_SV, CS%window(i_win))

       ! Read-in of some former retrieval results for use as new prior
       call preload_former_results( &
            CS%window(i_win), &
            CS%general, &
            global_SV, &
            former_results)

       call logger%info(fname, "Starting main retrieval loop!")

       if ((CS%algorithm%solar_footprint_averaging) .and. &
            (CS%algorithm%observation_mode%lower() == "space_solar")) then
          frame_start = 1
          frame_skip = 1
          frame_stop = 1
       else
          frame_start = 1
          frame_skip = CS%window(i_win)%frame_skip
          frame_stop = num_frames
       end if

       ! retr_count keeps track of the number of retrievals processed
       ! so far, and the mean_duration keeps track of the average
       ! processing time.
       total_number_todo = (num_fp * frame_stop / frame_skip) / &
            (CS%window(i_win)%frame_skip * CS%window(i_win)%footprint_skip)

       ! If the user wants to run in step-through mode, then that decision takes
       ! higher priority than the number of requested OpenMP threads.
       ! So we force the number of threads to be one.
       ! Step-Through mode would crash GASBAG because it tries to
       ! write to the same file from different threads - NOT thread-safe!

#ifdef _OPENMP
       if (CS%algorithm%step_through) then

          if (OMP_GET_MAX_THREADS() > 1) then
             call logger%warning(fname, "User requested STEP-THROUGH mode.")
             write(tmp_str, '(A, G0.1, A)') "Setting OpenMP threads to 1 (from ", &
                  OMP_GET_MAX_THREADS(), ")."
             call logger%warning(fname, trim(tmp_str))
             call OMP_SET_NUM_THREADS(1)
          end if

       end if
#endif

       ! At the moment, OpenMP is implemented to spread the loop over many threads,
       ! and should be maxed out at the number of available cores on the same machine.
       ! This could be further expanded to use MPI, but at the moment, this seems fast
       ! enough for my humble purposes.
       ! As you can see, it does not require much, whereas MPI would be more effort.
       ! Note that other modules in GASBAG have some OMP directives to make sure that
       ! only one thread at a time is accessing and reading from the HDF5 file.
       ! (notably: reading spectra, writing to a logfile)

       !frame_start = 300
       !frame_start = 3225
       !frame_stop = 50

       ! For OpenMP, we set some private and shared variables, as well as set the
       ! scheduling type. Right now, it's set to DYNAMIC, so the assignment of
       ! soundings to each thread is constantly re-visited. It probably takes a tiny
       ! performance hit compared to a static scheduling, however we probably regain
       ! the lost time later on. With static scheduling, some threads might finish
       ! earlier (less total iterations to process) and will then just sit idle, whereas
       ! those threads can be assigned new soundings with dynamic scheduling.

       retr_count = 0
       total_number_todo = num_frames * num_fp

       !$OMP PARALLEL DO COLLAPSE(2) SHARED(retr_count, total_number_todo) &
       !$OMP SCHEDULE(dynamic) &
       !$OMP PRIVATE(i_fp, i_fr, &
       !$OMP         cpu_time_start, cpu_time_stop, &
       !$OMP         this_thread, this_converged, this_iterations)

       do i_fr=frame_start, frame_stop, frame_skip
          do i_fp=1, num_fp !, CS%window(i_win)%footprint_skip

             cpu_time_start = get_cpu_time()

             ! Depending on user input, and whether land fraction data is available,
             ! we can skip certain scenes.
             if (allocated(land_fraction)) then
                if ( &
                     (land_fraction(i_fp, i_fr) > &
                     CS%window(i_win)%maximum_land_fraction) .or. &
                     (land_fraction(i_fp, i_fr) < &
                     CS%window(i_win)%minimum_land_fraction) &
                     ) then

                   write(tmp_str, '(A, G0.1, A, G0.1, A)') "Scene (", i_fr, "/", i_fp, &
                        ") skipped due to land fraction constraint."
                   call logger%info(fname, trim(tmp_str))
                   retr_count = retr_count + 1
                   cycle
                end if
             end if

             if (sounding_qual_flag(i_fp, i_fr) /= 0) then
                write(tmp_str, '(A, G0.1, A, G0.1, A)') "Scene (", i_fr, "/", i_fp, &
                     ") skipped due to bad quality flag."
                call logger%info(fname, trim(tmp_str))
                retr_count = retr_count + 1
                cycle
             end if


             ! ---------------------------------------------------------------------
             ! Do the retrieval for this particular sounding -----------------------
             this_converged = physical_FM( &
                  my_instrument, &
                  i_fp, &
                  i_fr, &
                  band, &
                  i_win, &
                  CS, &
                  this_iterations &
                  )
             ! ---------------------------------------------------------------------

             retr_count = retr_count + 1

             cpu_time_stop = get_cpu_time()

             ! Calculate the retrieval duration time
             results%processing_time(i_fp, i_fr) = cpu_time_stop - cpu_time_start

             write(tmp_str, '(A, G0.1, A, G0.1, A, F6.2, A, F10.5, A, L1, A, G0.1, A, F6.2)') &
                  "Frame/FP: ", i_fr, "/", i_fp, " ( ", &
                  dble(100 * dble(retr_count) / dble(total_number_todo)), "%) - ", &
                  results%processing_time(i_fp, i_fr), " sec. - ", &
                  this_converged, ", #It: ", this_iterations, &
                  ", Chi2: ", results%chi2(i_fp, i_fr)

             call logger%info(fname, trim(tmp_str))


          end do
       end do
       !$OMP END PARALLEL DO

       ! This writes the results into the HDF file
       call write_results_into_hdf_output( &
            CS%window(i_win), &
            CS%general, &
            CS%output, &
            output_file_id, &
            results, &
            met_psurf, &
            final_radiance, &
            measured_radiance, &
            noise_radiance, &
            wavelength_radiance)

       ! Also deallocate containers holding the radiances
       if (CS%output%save_radiances) then

          deallocate(final_radiance)
          deallocate(measured_radiance)
          deallocate(noise_radiance)
          deallocate(wavelength_radiance)

       end if

       !---------------------------------------------------------------------
       !
       ! CLEAN UP PHASE
       !
       !
       ! We need to deallocate / destroy a few arrays here, so
       ! they can be freshly reallocated for the next retrieval microwindow.
       !---------------------------------------------------------------------

       ! Deallocate arrays that are allocated on per-window basis
       deallocate(solar_spectrum_regular, solar_spectrum, hires_grid)
       if (allocated(solar_continuum_from_hdf)) deallocate(solar_continuum_from_hdf)

       ! Clear and deallocate the SV structure to be ready for the next window.
       ! We really shouldn't need to check if this is deallocated already or not,
       ! since parse_and_initialize_SV should have successfully allocated
       ! all fields in SV.
       call clear_SV(global_SV)
       call logger%info(fname, "Clearing up SV structure")

       ! Clear up sounding geometry
       deallocate(SZA, SAA, VZA, VAA)
       deallocate(lon, lat, altitude, relative_velocity, relative_solar_velocity)

       ! If present, deallocate a bad sample list as well as the spike filter list
       if (allocated(bad_sample_list)) deallocate(bad_sample_list)
       if (allocated(spike_list)) deallocate(spike_list)
       if (allocated(stokes_coef)) deallocate(stokes_coef)

       ! If prior gas profiles were loaded, deallocate them here
       if (allocated(prior_gas_profiles)) deallocate(prior_gas_profiles)
       if (allocated(prior_gas_profiles_pressures)) deallocate(prior_gas_profiles_pressures)

       if (allocated(external_surface_albedo)) deallocate(external_surface_albedo)
       if (allocated(external_pressure_levels)) deallocate(external_pressure_levels)
       if (allocated(external_altitude_levels)) deallocate(external_altitude_levels)

       ! Clear and deallocate the result container
       call logger%info(fname, "Clearing up results container.")
       call destroy_result_container(results)

       ! Clear former GASBAG results container
       call destroy_former_results(former_results)

       ! We also de-allocate ABSCO-related fields for safety. The ABSCO read routine
       ! will overwrite the data anyway, but you know .. bad practice.
       do i=1, size(CS%gas)
          ! Skip over unused
          if (.not. CS%gas(i)%used) cycle

          if (allocated(CS%gas(i)%cross_section)) deallocate(CS%gas(i)%cross_section)
          if (allocated(CS%gas(i)%wavelength)) deallocate(CS%gas(i)%wavelength)
          if (allocated(CS%gas(i)%T)) deallocate(CS%gas(i)%T)
          if (allocated(CS%gas(i)%p)) deallocate(CS%gas(i)%p)
          if (allocated(CS%gas(i)%H2O)) deallocate(CS%gas(i)%H2O)

       end do

       ! End of loop over windows
    end do

  end subroutine physical_retrieval

  !> @brief Physical-type forward model / retrieval
  !> @param my_instrument Instrument instance
  !> @param i_fp Footprint index
  !> @param i_fr Frame index
  !> @param i_win Window index for CS
  !> @param band Band number
  !> @param CS_win Control structure for this(!) retrieval window
  !> @param CS_gas Control structure for all gases
  !> @param this_iterations The number of iterations this retrieval took
  !> @param converged Whether this retrieval has converged or not
  !>
  !> This function performs the full physical retrieval, and returns whether
  !> it converged or not. It accesses all the L1B/MET arrays defined in the module
  !> for fast readout and processing. The OE scheme is based on Rodgers (2000),
  !> and so far we are doing the LM-modification to the Gauss-Newton scheme.
  function physical_FM( &
       my_instrument, &
       i_fp, &
       i_fr, &
       band, &
       i_win, &
       CS, &
       this_iterations) result(converged)

    implicit none

    class(generic_instrument), intent(in) :: my_instrument
    integer, intent(in) :: i_fr
    integer, intent(in) :: i_fp
    integer, intent(in) :: band
    integer, intent(in) :: i_win
    type(CS_t), intent(in) :: CS
    integer, intent(inout) :: this_iterations
    logical :: converged

    ! --- LOCAL VARAIBLES FROM HEREON ---


    ! CS window object
    type(CS_window_t) :: CS_win
    ! HDF file id handlers for L1B and output file
    integer(hid_t) :: l1b_file_id, output_file_id

    ! Radiances and noise arrays. We need a few of these to hold
    ! the TOA radiances for high and low-res calculations. And then
    ! some 'temp' arrays to hold radiances from e.g. perturbation or
    ! linear prediction.
    double precision, allocatable :: radiance_l1b(:)
    double precision, allocatable :: radiance_tmp_work(:)
    double precision, allocatable :: radiance_meas_work(:)
    double precision, allocatable :: radiance_calc_work(:)
    double precision, allocatable :: radiance_tmp_hi_nosif_nozlo(:,:) ! This has Stokes parameters
    double precision, allocatable :: radiance_calc_work_hi(:)
    double precision, allocatable :: radiance_calc_work_hi_stokes(:,:) ! This has Stokes parameters
    double precision, allocatable :: noise_work(:)

    ! Number of stokes elements
    integer :: n_stokes

    ! For e.g. XRTM, we need containers for the derivatives w.r.t.
    ! (spectral, parameter, stokes)
    double precision, allocatable :: dI_dgas(:,:,:)
    double precision, allocatable :: dI_dsurf(:,:,:)
    double precision, allocatable :: dI_dtaugas(:,:,:)
    ! (spectral, stokes)
    double precision, allocatable :: dI_dTemp(:,:)
    double precision, allocatable :: dI_dpsurf(:,:)
    ! (spectral, aerosol, stokes)
    double precision, allocatable :: dI_dAOD(:,:,:)
    double precision, allocatable :: dI_dAHeight(:,:,:)


    ! Radiative transfer models - which one are we using?
    integer :: RT_model

    ! Dispersion/wavelength indices - these tell us, where in the L1B radiance array
    ! we can extract the spectra to match the user-defined wavelength ranges.
    integer :: l1b_wl_idx_min, l1b_wl_idx_max

    ! Sounding time stuff
    double precision :: doy_dp ! Day of year as double precision

    ! Instrument stuff
    ! Instrument doppler shift based on relative motion between ground footprint
    ! and spacecraft velocity.
    double precision :: instrument_doppler
    ! Dispersion arrays to hold the wavelength-per-pixel values, as well as the
    ! arrays to hold the polynomial coefficents to create them. Also needs "tmp"
    ! and "pert" versions for perturbed values if dispersion is retrieved.
    double precision, allocatable :: this_dispersion(:)
    double precision, allocatable :: this_dispersion_tmp(:)
    double precision, allocatable :: this_dispersion_coefs(:)
    double precision, allocatable :: this_dispersion_coefs_pert(:)

    ! For some SV elements, Jacobians are calculated separately from the
    ! main Jacobian convolution loop. This varaible indicates whether this
    ! loop iteration should be skipped.
    logical :: skip_jacobian

    ! Number of spectral points for low-res and hires grid,
    ! number of state vector elements.
    integer :: N_spec, N_spec_hi, N_sv
    integer :: center_pixel, center_pixel_hi

    ! Solar stuff
    ! Solar distance, solar relative velocity, earth relative velocity, and
    ! solar doppler shift - which happens because of the relative motion between
    ! the moving and rotating Earth and the fixed sun.
    double precision :: solar_dist
    double precision :: solar_rv
    double precision :: solar_doppler
    ! This solar is the full solar spectrum, i.e. the pseudo-transmittance multiplied
    ! by the solar continuum / irradiance
    double precision, dimension(:,:), allocatable :: this_solar
    ! Solar irradiance / continuum, derivative of solar spectrum with respect to wavelength
    ! (needed for the solar shift and stretch Jacobians)
    double precision, allocatable :: solar_irrad(:)
    double precision, allocatable :: dsolar_dlambda(:)
    double precision, allocatable :: solar_tmp(:)
    ! Per-iteration values for the solar shift value and the solar stretch factor
    double precision :: this_solar_shift
    double precision :: this_solar_stretch
    ! Unscaled solar irradiance if we retrieve solar irradiance scale factor
    double precision, allocatable :: solar_unscaled(:)
    ! This is for footprint averaging. Keeps track of the mean radiance along
    ! the frame dimension
    double precision, allocatable :: solar_mean_rads(:)
    ! Lower and upper limit for solar footprint averaging
    double precision :: solar_lower_limit
    double precision :: solar_upper_limit
    integer :: solar_frame_counter


    ! Scene object
    type(scene) :: scn

    ! Atmosphere stuff
    ! ----------------
    ! Number of gases, total levels, and number of active levels
    ! (changes with surface pressure)
    integer :: num_levels
    integer :: num_active_levels

    ! Per-iteration-and-per-gas VMR profile for OD calculation (level)
    double precision, allocatable :: this_vmr_profile(:,:)
    double precision, allocatable :: prior_vmr_profile(:,:)

    ! Start and end positions in the atmosphere of the gas scalar
    integer :: s_start(global_SV%num_gas)
    integer :: s_stop(global_SV%num_gas)
    ! Is this gas H2O?
    logical :: is_H2O
    ! Tropopause pressure
    double precision :: ptropo

    ! Albedo
    ! ----------------
    ! Prior albedo value estimated from the radiances
    double precision :: albedo_apriori

    ! Do we need/want to calculate surface pressure Jacobians?
    logical :: do_psurf_jac

    ! SIF
    ! ----------------
    ! Per-iteration SIF radiance
    double precision :: this_sif_radiance

    ! ZLO - this is now a polynomial, and thus
    ! possibly wavelength dependent
    double precision, allocatable :: this_zlo_radiance(:)

    ! Temperature
    double precision :: this_temp_offset
    double precision, allocatable :: this_temp_profile(:)

    ! Gases
    ! ----------------
    ! Do we want to calculate gas Jacobians
    logical :: do_gas_jac
    ! Was the calculation of gas ODs successful?
    logical :: success_gas
    ! Was the subcolumn boundary calculation successful?
    logical :: success_scale_levels
    double precision, allocatable :: scale_first_guess(:)

    ! Aerosols (num_aero)
    ! Generic type for aerosol
    class(generic_aerosol), allocatable :: scene_aerosols(:)

    ! Retrieval quantities
    ! ---------------------
    type(statevector) :: SV
    ! User-defined value to scale the dsigma_sq value that essentially
    ! controls convergence. A higher value will lead to faster convergence.
    double precision :: dsigma_scale
    ! disgma_sq: see Rodgers Eq. 5.29 (change in SV as fraction of Shat_inv)
    double precision :: dsigma_sq
    ! Jacobian matrices for high-res and lowres spectral grids
    ! they have the shape (N_spec_hi, N_sv) and (N_spec, N_sv)
    double precision, allocatable :: K_hi(:,:), K_hi_stokes(:,:,:), K(:,:)
    ! Noise covariance, prior covariance (and its inverse), shape: (N_sv, N_sv)
    double precision, allocatable :: Se_inv(:,:), Sa(:,:), Sa_inv(:,:)
    ! Posterior covariance matrix and its inverse (N_sv, N_sv)
    double precision, allocatable :: Shat(:,:), Shat_inv(:,:)
    ! Correlation matrix of Shat
    double precision, allocatable :: Shat_corr(:,:)

    ! Temporary matrices and vectors for computation
    double precision, allocatable :: tmp_m1(:,:), tmp_m2(:,:)
    double precision, allocatable :: tmp_v1(:), tmp_v2(:), tmp_v3(:)
    double precision, allocatable :: KtSeK(:,:), gain_matrix(:,:), AK(:,:)
    ! Was the matrix inversion operation successful?
    logical :: success_inv_mat
    ! Was the convolution operation successful?
    logical :: ILS_success
    ! Was the time string conversion successful?
    logical :: success_time_convert
    ! Are the radiances proper and valid?
    logical :: radiance_OK

    ! ILS stuff
    double precision, allocatable :: this_ILS_stretch(:)
    real, allocatable :: this_ILS_delta_lambda(:,:)

    ! The SV from last iteration, as well as last successful (non-divergent) iteration
    ! shape (N_sv)
    double precision, allocatable :: old_sv(:), last_successful_sv(:)
    ! Pressure weighting function (N_sv)
    double precision, allocatable :: pwgts(:)
    ! Levenberg-Marquart gamma, per-iteration
    double precision :: lm_gamma
    ! Chi2-related variables. Chi2 of last and this current iteration,
    ! chi2 calculated from a linear prediction, and the chi2 ratio needed
    ! to adjust lm_gamma and determine a divergent step.
    double precision :: old_chi2
    double precision :: this_chi2
    double precision :: linear_prediction_chi2
    double precision :: chi2_ratio
    double precision :: chi2_rel_change
    double precision :: last_successful_chi2

    ! Iteration-related
    ! Current iteration number (starts at 1), number of divergent steps allowed.
    integer :: iteration, num_divergent_steps
    ! Variable to determine if we keep doing the iteration loop
    logical :: keep_iterating
    ! Has last iteration been a divergent one?
    logical :: divergent_step

    ! XRTM Radiative Transfer stuff
    ! Was the call to XRTM successful?
    logical :: xrtm_success

    ! Miscellaneous stuff
    ! String to hold various names etc.
    character(len=999) :: tmp_str
    ! Function name
    character(len=*), parameter :: fname = "physical_FM"
    ! Loop variables
    integer :: i, j, l, m, q
    ! File unit for debugging
    integer :: funit

    ! CPU time counters to measure durations
    double precision :: cpu_conv_start, cpu_conv_stop
    double precision :: cpu_gas_start, cpu_gas_stop
    double precision :: cpu_iter_start, cpu_iter_stop

    ! BLAS
    double precision, external :: ddot

    ! Random number stuff
    integer :: seed_size
    integer, allocatable :: seed(:)
    double precision :: random_psurf

    ! ----------
    !
    ! Initialize
    !
    ! ----------

    CS_win = CS%window(i_win)
    converged = .false.
    this_iterations = 0

    ! Grab a copy of the state vector for local use
    SV = global_SV

    num_levels = -1
    num_active_levels = -1

    ! Take a local copy of the HDF file ID handlers
    l1b_file_id    = CS%input%l1b_file_id
    output_file_id = CS%output%output_file_id

    ! Ingest scene geometry and store them into the scene object
    scn%SZA = SZA(i_fp, i_fr)
    scn%VZA = VZA(i_fp, i_fr)

    scn%mu0 = cos(DEG2RAD * scn%SZA)
    scn%mu  = cos(DEG2RAD * scn%VZA)

    scn%SAA = SAA(i_fp, i_fr)
    scn%VAA = VAA(i_fp, i_fr)

    scn%lon = lon(i_fp, i_fr)
    scn%lat = lat(i_fp, i_fr)
    scn%alt = altitude(i_fp, i_fr)

    ! This is the tropopause pressure calculation based
    ! on the method by T. Reichler et al.
    call twmo( &
         size(met_P_levels, 1), & ! Number of layers
         met_T_profiles(:, i_fp, i_fr), & ! T profile
         met_P_levels(:, i_fp, i_fr), & ! P levels
         45000.0d0, & ! "Upper" tropopause limit
         7500.0d0, & ! "Lower" tropopause limit
         -0.002d0, & ! "Gamma" value in K/m
         ptropo)

    write(tmp_str, '(A, F15.2, A)') "Tropopause pressure: ", ptropo, " Pa"
    call logger%debug(fname, trim(tmp_str))

    ! -------------------------------------
    !
    ! Set the used radiative transfer model
    !
    ! -------------------------------------

    if (CS_win%RT_model%lower() == "beer-lambert") then
       RT_model = RT_BEER_LAMBERT
       ! Beer-Lambert is intensity-only right now
       n_stokes = 1
       ! If the user requested polarization, let them know that they're
       ! asking for something 'wrong'
       if (CS_win%do_polarization) then
           call logger%debug(fname, "BEER-LAMBERT is scalar only! Change config file!")
       end if
    else if (CS_win%RT_model%lower() == "xrtm") then
       RT_model = RT_XRTM
       ! Depending on a user choice, we can run XRTM with polarization
       ! enabled or not.
       if (CS_win%do_polarization) then
          n_stokes = 3
       else
          n_stokes = 1
       end if

    else
       call logger%error(fname, "RT Method: " // CS_win%RT_model%chars() // " unknown.")
       stop 1
    end if

    ! --------------------------------------------------
    !
    ! Use user-supplied value for convergence critertion
    !
    ! --------------------------------------------------

    dsigma_scale = CS_win%dsigma_scale
    if (dsigma_scale < 0.0d0) then
       call logger%warning(fname, "Requested dsigma_scale is < 0, setting to 1.0.")
       dsigma_scale = 1.0d0
    end if

    ! -------------------------------------------------
    !
    ! Read L1B spectra / spectrum from the L1B
    !
    ! Either a single spectrum is read from the L1B
    ! using a hyperslab selection, or the corresponding
    ! slice from the "all_L1B_radiances" is copied over
    ! for use in this particular retrieval.
    !
    ! -------------------------------------------------

    select type(my_instrument)
    type is (oco2_instrument)

       if (CS%input%preload_spectra) then
          ! We have all radiances in memory, just grab it
          allocate(radiance_l1b(CS%general%N_spec(band)))
          radiance_l1b(:) = 0.0d0

          ! Maybe we don't want this anymore .. ?
          if (CS%algorithm%solar_footprint_averaging) then

             ! In solar measurement mode, and footprint averaging, we follow
             ! Kang Sun's procedure:
             ! Drop the lowest and highest 5%, and average the rest up but only
             ! the specific footprint. Then perform the retrieval on this one
             ! aggregated measurement.

             call logger%debug(fname, "Averaging solar measurements!")

             ! Procedure:
             ! Loop through all spectral points, and loop through all frames

             allocate(solar_mean_rads(CS%general%N_spec(band)))
             do j = 1, CS%general%N_spec(band)

                ! For every spectral point, we figure out which is the 5% and 95% value
                ! that help us remove the outliers
                solar_lower_limit = percentile(all_L1B_radiances(j, i_fp, :), 5.0d0)
                solar_upper_limit = percentile(all_L1B_radiances(j, i_fp, :), 95.0d0)
                solar_frame_counter = 0

                do i = 1, CS%general%N_frame

                   if ( &
                        (all_L1B_radiances(j, i_fp, i) > solar_lower_limit) .and. &
                        (all_L1B_radiances(j, i_fp, i) < solar_upper_limit) &
                        ) then

                      ! Perform a cumulative moving average over all
                      ! radiances for a given spectral index "j".
                      radiance_l1b(j) = radiance_l1b(j) + &
                           (all_L1B_radiances(j, i_fp, i) - radiance_l1b(j)) &
                           / (solar_frame_counter + 1)

                      solar_frame_counter = solar_frame_counter + 1

                   end if
                end do
             end do

          else
             ! Normal radiance mode - just grab the index
             radiance_l1b(:) = all_L1B_radiances(:, i_fp, i_fr)
          end if
       else
          ! Read the L1B spectrum for this one measurement in normal mode!
          call my_instrument%oco2_read_one_spectrum( &
               l1b_file_id, &
               i_fr, &
               i_fp, &
               band, &
               CS%general%N_spec(band), &
               radiance_l1b)
       end if

    type is (gosat_instrument)

       ! Read the L1B spectrum for this one measurement in normal mode!
       call my_instrument%gosat_read_one_spectrum( &
            l1b_file_id, &
            i_fr, &
            i_fp, &
            band, &
            CS%general%N_spec(band), &
            radiance_l1b)

    end select


    ! ----------------------------------------------------------
    !
    ! Grab the date and time of the retrieval and turn it into a
    ! datatime object. This is required to calculate the solar
    ! irradiance mostly via solar doppler and solar angular size.
    !
    ! ----------------------------------------------------------

    select type(my_instrument)
    type is (oco2_instrument)
       ! Convert the date-time-string object in the L1B to a date-time-object "date"
       call my_instrument%oco2_convert_time_string_to_date(&
            frame_time_strings(i_fr), &
            scn%date, success_time_convert)
    type is (gosat_instrument)
       ! Convert the date-time-string object in the L1B to a date-time-object "date"
       call my_instrument%gosat_convert_time_string_to_date(&
            frame_time_strings(i_fr), &
            scn%date, success_time_convert)
    end select

    ! If extraction of the date-time fails, abort and return. Date and time is
    ! needed for the solar doppler calculation.
    if (.not. success_time_convert) then
       call logger%error(fname, "Time string conversion error!")
       return
    end if



    ! Calculate the day of the year into a full fractional value
    doy_dp = dble(scn%date%yearday()) + dble(scn%date%getHour()) / 24.0d0

    ! Epoch is needed by the MS3 solar doppler code
    scn%epoch(:) = 0
    scn%epoch(1) = scn%date%getYear()
    scn%epoch(2) = scn%date%getMonth()
    scn%epoch(3) = scn%date%getDay()
    scn%epoch(4) = scn%date%getHour()
    scn%epoch(5) = scn%date%getMinute()
    scn%epoch(6) = scn%date%getSecond()

    ! The "instrument doppler shift" is caused by the relative velocity
    ! between the point on the surface and the spacecraft. Obviously, this
    ! contribution is zero for space-solar geometries.

    call logger%debug(fname, "Calculating initial solar Doppler shift.")
    solar_doppler = 0.0d0
    if (CS%algorithm%observation_mode == "downlooking") then
       instrument_doppler = relative_velocity(i_fp, i_fr) / SPEED_OF_LIGHT

       ! THIS IS "BORROWED" FROM THE MS3 CODE
       call solar_doppler_velocity(scn%SZA, scn%SAA, &
            scn%epoch, scn%lat, scn%alt, solar_rv, solar_dist)
       solar_doppler = solar_rv / SPEED_OF_LIGHT

    else if (CS%algorithm%observation_mode == "space_solar") then

       ! For space-solar observation mode, the doppler is obviously different
       ! so we need to change the calculation slightly.
       call solar_distance_and_velocity_v2(scn%epoch, solar_dist, solar_rv)

       instrument_doppler = 0.0d0
       solar_doppler = solar_rv / SPEED_OF_LIGHT
    end if

    ! ----------------------------------------------------------
    !
    ! Estimate a smart first guess for the gas scale factor,
    ! if the user supplied values for expected delta tau etc.
    !
    ! This technique, when used with SENSIBLE VALUES, provides
    ! a speed-up for non-scattering retrievals, as the retrieval
    ! has a good first guess to start the inversion.
    ! Otherwise, the iteration numbers will be increased for
    ! e.g. CO2 single band retrievals that have undergone
    ! strong scattering due to clouds for example.
    !
    ! ----------------------------------------------------------

    if ( &
         allocated(CS_win%smart_scale_first_guess_wl_in) .and. &
         allocated(CS_win%smart_scale_first_guess_wl_out) &
         ) then

       allocate(scale_first_guess(size(CS_win%smart_scale_first_guess_wl_in)))

       call estimate_first_guess_scale_factor(&
            dispersion(:, i_fp, band), &
            radiance_l1b, &
            CS_win%smart_scale_first_guess_wl_in(:), &
            CS_win%smart_scale_first_guess_wl_out(:), &
            CS_win%smart_scale_first_guess_delta_tau(:), &
            scn%SZA, scn%VZA, scale_first_guess)
    else
       ! Otherwise just start with 1.0
       allocate(scale_first_guess(1))
       scale_first_guess(1) = 1.0d0
    end if

    ! ----------------------------------------------
    !
    ! Print out some debug information for the scene
    !
    ! ----------------------------------------------

    write(tmp_str, "(A, A)") "Date: ", scn%date%isoformat()
    call logger%debug(fname, trim(tmp_str))

    write(tmp_str, "(A, F5.1)") "Day of the year: ", doy_dp
    call logger%debug(fname, trim(tmp_str))

    write(tmp_str, "(A, F6.2, A, F6.2, A, F6.2, A, F6.2)") &
         "SZA: ", scn%SZA, &
         " - SAA: ", scn%SAA, &
         " - VZA: ", scn%VZA, &
         " - VAA: ", scn%VAA
    call logger%debug(fname, trim(tmp_str))

    write(tmp_str, "(A, F8.2, A, F8.2, A, ES15.3)") &
         "Lon.: ", scn%lon, &
         " Lat.: ", scn%lat, &
         " Alt.: ", scn%alt
    call logger%debug(fname, trim(tmp_str))

    if (allocated(met_psurf)) then
       write(tmp_str, "(A, F15.2, A)") "MET surface pressure: ", met_psurf(i_fp, i_fr), " Pa"
       call logger%debug(fname, trim(tmp_str))
    end if

    write(tmp_str, "(A, 4F8.2)") "Stokes coefficients for this scene: ", stokes_coef(:, i_fp, i_fr)
    call logger%debug(fname, trim(tmp_str))

    ! -------------------------------------------------------
    !
    ! Allocation for arrays that are determined pre-retrieval
    !
    ! These array sizes stay constant, regardless of the
    ! retrieval iteration outcomes
    !
    ! -------------------------------------------------------

    ! Set up retrieval quantities:
    N_sv = size(SV%svap)
    N_spec_hi = N_hires

    ! Need one copy of the state vector the save last iteration's
    ! values, as well as the last successful iteration.
    allocate(old_sv(size(SV%svsv)))
    allocate(last_successful_sv(size(SV%svsv)))

    ! Set the initial LM-Gamma parameter
    ! This parameter can potentiall be changed throughout the retrieval,
    ! so we take a local copy.
    lm_gamma = CS_win%lm_gamma

    ! Dispersion array that contains the wavelenghts per pixel
    allocate(this_dispersion(size(radiance_l1b)))
    allocate(this_dispersion_tmp(size(radiance_l1b)))

    ! The dispersion coefficients use to generate this soundings' dispersion
    ! has the same size as the L1b dispersion coefficient array
    allocate(this_dispersion_coefs(size(dispersion_coefs, 1)))
    allocate(this_dispersion_coefs_pert(size(dispersion_coefs, 1)))

    ! Allocate the micro-window bounded solar arrays
    allocate(this_solar(N_hires, 2))
    allocate(dsolar_dlambda(N_hires))

    ! Allocate radiance arrays
    allocate(radiance_calc_work_hi(N_spec_hi))
    allocate(radiance_calc_work_hi_stokes(N_spec_hi, n_stokes))
    allocate(radiance_tmp_hi_nosif_nozlo(N_spec_hi, n_stokes))

    ! Allocate ZLO radiance
    allocate(this_zlo_radiance(N_spec_hi))
    this_zlo_radiance(:) = 0.0d0

    ! Output-resolution K is allocated within the loop, as the
    ! number of pixels might change, while the hi-res K stays the same
    allocate(K_hi(N_spec_hi, N_sv))
    K_hi(:,:) = 0.0d0
    ! We need to have one version of the hi-res Jacobians to hold
    ! the various Stokes parameters
    allocate(K_hi_stokes(N_spec_hi, N_sv, n_stokes))
    K_hi_stokes(:,:,:) = 0.0d0

    ! Allocate OE-related matrices here
    call logger%debug(fname, "Allocating and initializing OE matrices.")

    allocate(Sa(N_sv, N_sv))
    Sa(:,:) = 0.0d0
    allocate(Sa_inv(N_sv, N_sv))
    Sa_inv(:,:) = 0.0d0

    allocate(Shat_inv(N_sv, N_sv))
    allocate(Shat(N_sv, N_sv))
    allocate(Shat_corr(N_sv, N_sv))
    allocate(tmp_m1(N_sv, N_sv), tmp_m2(N_sv, N_sv))
    allocate(tmp_v1(N_sv), tmp_v2(N_sv), tmp_v3(N_spec_hi))
    allocate(KtSeK(N_sv, N_sv))
    allocate(AK(N_sv, N_sv))!!

    ! ------------------------------------------------------------------
    !
    ! Separate function to populate the prior covariance - this contains
    ! a good number of hard-coded values, which in future should be
    ! given through the config file.
    !
    ! ------------------------------------------------------------------

    call populate_prior_covariance(SV, CS_win, &
         percentile(radiance_l1b, 98.0d0), &
         Sa, Sa_inv)

    ! -----------------------------------------------------------------------
    !
    ! Get the albedo prior estimated through the L1B radiances using a simple
    ! Lambertian model. Also, use this opportunity to pre-allocate the solar
    ! continuum arrays and downsample it.
    !
    ! -----------------------------------------------------------------------

    albedo_apriori = -1.0d0

    if (allocated(external_surface_albedo)) then
       ! If external surface albedo is given, we can just supply the value here
       albedo_apriori = external_surface_albedo(i_fp, i_fr)

    else

       allocate(solar_irrad(N_hires))

       if (CS%algorithm%solar_type == "toon") then
          ! Allocate Solar continuum (irradiance) array. We do this here already,
          ! since it's handy to have it for estimating the albedo

          call calculate_solar_planck_function(6500.0d0, solar_dist, &
               solar_spectrum_regular(:,1), solar_irrad)

       else if (CS%algorithm%solar_type == "oco_hdf") then
          ! The OCO-HDF-type spectrum needs to be first re-gridded here
          call pwl_value_1d_v2( &
               N_solar, &
               solar_continuum_from_hdf(:,1), solar_continuum_from_hdf(:,2), &
               N_hires, &
               solar_spectrum_regular(:,1), solar_irrad(:))

          solar_irrad(:) = solar_irrad(:) / ((solar_dist / AU_UNIT )** 2)


       else
          call logger%error(fname, "Solar type: " // CS%algorithm%solar_type%chars() // "is unknown.")
       end if

       ! Otherwise, if we use an OCO/HDF-like solar spectrum, that already
       ! comes with its own irradiance
       ! Also take that into account Stokes coef of instrument for the
       ! incoming solar irradiance
       albedo_apriori = PI * maxval(radiance_l1b) / &
            (maxval(solar_irrad) * scn%mu0) / stokes_coef(1, i_fp, i_fr)

    end if

    ! XRTM will NOT allow an unphysical albedo, so might as well just quit here
    if (RT_MODEL == RT_XRTM) then
       if ((albedo_apriori <= 0.0d0) .or. (albedo_apriori >= 1.0d0)) then
          call logger%error(fname, "Apriori albedo for XRTM out of range [0,1].")
          return
       end if
    end if


    ! -------------------------------------------------------
    !
    ! Populate the prior / first guess state vector
    !
    ! This section of the code is very explicit, however
    ! we do not have any fancy templating in GASBAG, so
    ! there always will be explicit branches. I have thought
    ! about creating state vector element TYPEs that could
    ! be called through a generic function, but that would
    ! also require a "SELECT TYPE" case guard which needs to
    ! be explictly written out for each type.
    ! The current way looks verbose, but is also easy to
    ! understand and change.
    !
    ! ------------------------------------------------------

    call logger%debug(fname, "Populating the state vector with priors.")

    ! Set slope etc. to zero always (why would we ever want to have a prior slope?)
    if (SV%num_albedo > 0) then
       call logger%debug(fname, "Inserting albedo priors")
       SV%svap(SV%idx_albedo(1)) = albedo_apriori
       do i=2, SV%num_albedo
          SV%svap(SV%idx_albedo(i)) = 0.0d0
       end do
    end if

    if (SV%num_solar_irrad_scale > 0) then
       call logger%debug(fname, "Inserting solar irradiance scaling priors")
       SV%svap(SV%idx_solar_irrad_scale(1)) =  mean(radiance_l1b) &
            / (mean(solar_irrad) * stokes_coef(1, i_fp, i_fr))
       do i=2, SV%num_solar_irrad_scale
          SV%svap(SV%idx_solar_irrad_scale(i)) = 0.0d0
       end do
    end if

    ! Solar shift is set to zero
    if (SV%num_solar_shift == 1) then
       call logger%debug(fname, "Inserting solar shift priors")
       SV%svap(SV%idx_solar_shift(1)) = 0.0d0
    end if

    ! Solar stretch factor is set to one
    if (SV%num_solar_stretch == 1) then
       call logger%debug(fname, "Inserting solar stretch priors")
       SV%svap(SV%idx_solar_stretch(1)) = 1.0d0
    end if

    ! Start SIF with zero
    if (SV%num_sif > 0) then
       call logger%debug(fname, "Inserting SIF priors")
       SV%svap(SV%idx_sif(1)) = 0.0d0
    end if

    ! ZLO starts with zero too
    if (SV%num_zlo > 0) then
       call logger%debug(fname, "Inserting ZLO priors")
       SV%svap(SV%idx_zlo(1)) = 0.0d0
       do i=2, SV%num_zlo
          SV%svap(SV%idx_zlo(i)) = 0.0d0
       end do
    end if

    ! Temperature offset starts with zero
    if (SV%num_temp > 0) then
       call logger%debug(fname, "Inserting temperature shift priors")
       SV%svap(SV%idx_temp(1)) = 0.0d0
    end if

    ! Dispersion prior is taken from L1B
    if (SV%num_dispersion > 0) then
       call logger%debug(fname, "Inserting dispersion priors")
       ! Start with the L1b dispersion values as priors
       do i = 1, SV%num_dispersion
          SV%svap(SV%idx_dispersion(i)) = dispersion_coefs(i, i_fp, band)
       end do
    end if

    ! ILS stretch - we assume the L1B is unstretched
    if (SV%num_ils_stretch > 0) then
       call logger%debug(fname, "Inserting ILS stretch priors")

       ! If the user provides a prior ILS stretch factor, we
       ! can insert them here as prior. However that only makes
       ! sense if the order is the same.
       if (allocated(CS_win%ils_stretch_prior_0)) then
          if (SV%num_ils_stretch < 1) then
             write(tmp_str, '(A, G0.1, A, G0.1)') "You provded ILS stretch priors of order 0", &
                  " but the state vector is set to order ", &
                  SV%num_ils_stretch
             call logger%fatal(fname, trim(tmp_str))
             stop 1
          else
             ! Slot the corresponding value in
             SV%svap(SV%idx_ils_stretch(1)) = CS_win%ils_stretch_prior_0(i_fp)
          end if
       else
          ! Otherwise, just set the first coefficient to 1.0d0, i.e. no stretch
          SV%svap(SV%idx_ils_stretch(1)) = 1.0d0
          do i = 2, SV%num_ils_stretch
             ! And set all other coefficients to zero at first
             SV%svap(SV%idx_ils_stretch(i)) = 0.0d0
          end do
       end if
    end if

    ! Surface pressure is taken from the MET data
    if (SV%num_psurf == 1) then
       call logger%debug(fname, "Inserting surface pressure priors")
       SV%svap(SV%idx_psurf(1)) = met_psurf(i_fp, i_fr)
    end if

    ! Aerosol AOD taken from SV string
    if (SV%num_aerosol_aod > 0) then
       call logger%debug(fname, "Inserting aerosol AOD priors")
       do i = 1, SV%num_aerosol_aod
          if (CS_win%aerosol_retrieve_aod(SV%aerosol_aod_idx_lookup(i))) then
             SV%svap(SV%idx_aerosol_aod(i)) = CS_win%aerosol_prior_aod(SV%aerosol_aod_idx_lookup(i))
          end if
       end do
    end if

    if (SV%num_aerosol_height > 0) then
       call logger%debug(fname, "Inserting aerosol height priors")
       do i = 1, SV%num_aerosol_height
          if (CS_win%aerosol_retrieve_height(SV%aerosol_height_idx_lookup(i))) then
             SV%svap(SV%idx_aerosol_height(i)) = CS_win%aerosol_prior_height(SV%aerosol_height_idx_lookup(i))
          end if
       end do
    end if

    ! Gases. Scale factors are set to one in the beginning.
    if (SV%num_gas > 0) then
       call logger%debug(fname, "Inserting gas scale factor priors")
       do i = 1, SV%num_gas
          if (CS_win%gas_retrieve_scale(sv%gas_idx_lookup(i))) then
             ! Smart guesses can be NaNs, so let's do a mean that ignores them

             SV%svap(SV%idx_gas(i,1)) = nanmean(scale_first_guess(:))
             ! And in case all of them are
             if (IEEE_IS_NAN(SV%svap(SV%idx_gas(i,1)))) then
                SV%svap(SV%idx_gas(i,1)) = 1.0
             end if
             if (SV%svap(SV%idx_gas(i,1)) < 1e-3) then
                SV%svap(SV%idx_gas(i,1)) = 1.0
             end if
          end if
       end do
    end if

    ! -----------------------------------------------------------------
    ! If the user wants, replace the SV prior value from an earlier run
    ! -----------------------------------------------------------------

    if (CS_win%GASBAG_prior_file /= "") then
       call replace_statevector_with_former(former_results, i_fp, i_fr, SV)
    end if

    ! -----------------------------------------------------------------
    ! Set these variables before the iteration loop is executed.
    ! -----------------------------------------------------------------

    iteration = 0
    num_divergent_steps = 0
    keep_iterating = .true.
    divergent_step = .false.

    ! Regardless of whether they are retrieved or not, the solar shift and stretch
    ! are set to 'default' values here. If we retrieve them, this value is then just
    ! updated from the state vector.
    this_solar_shift = 0.0d0
    this_solar_stretch = 1.0d0

    ! -----------------------------------------------------------------
    !
    !
    !      Retrival inversion iteration loop
    !
    !
    ! -----------------------------------------------------------------


    call logger%debug(fname, "Starting iteration loop.")

    ! Main iteration loop for the retrieval process.
    do while (keep_iterating)

       cpu_iter_start = get_cpu_time()

       ! Increase iteration count. If last iteration was divergent,
       ! do not increase. The iteration count only counts successful
       ! iterations, similar to how the UoL-FP / OCO (?) code does it.
       if (.not. divergent_step) then
          iteration = iteration + 1
       end if


       write(tmp_str, '(A, G0.1)') "Current iteration number: ", iteration
       call logger%debug(fname, trim(tmp_str))
       ! Copy over the initial atmosphere, but only if an atmosphere
       ! actually exists

       if (CS_win%num_gases > 0) then

          scn%atm = initial_atm

          ! An atmosphere is only required if there are gases present in the
          ! microwindow.
          scn%atm%psurf = met_psurf(i_fp, i_fr)

          if (CS%input%prior_filename /= "") then

             ! We have to re-sample the full L2CPr atmosphere structure
             ! in order to use a different pressure grid. Due to the way
             ! how GASBAG is set up, we can really only do it here when
             ! the actual values of tropopause pressure and surface
             ! pressure are available.

             ! This function overwrite the gas VMR content in the
             ! scn%atm%gas_vmr array, according to whatever gases
             ! are present in the prior file.

             if (allocated(external_pressure_levels)) then

                call rearrange_atmosphere_with_external( &
                     scn%atm, &
                     external_pressure_levels(:, i_fp, i_fr), &
                     prior_gas_profiles_pressures(:, i_fp, i_fr), &
                     prior_gas_profiles(:, :, i_fp, i_fr) &
                     )
             else

                !scn%atm%p(:) = prior_gas_profiles_pressures(:, i_fp, i_fr)
                !do i = 1, size(scn%atm%gas_names)
                !   if (scn%atm%gas_names(i)%lower() == "h2o") cycle
                !   scn%atm%gas_vmr(:,i) = prior_gas_profiles(:, i, i_fp, i_fr)
                !end do

                call rearrange_atmosphere_with_scheme( &
                     scn%atm, &
                     ptropo, &
                     prior_gas_profiles_pressures(:, i_fp, i_fr), &
                     prior_gas_profiles(:, :, i_fp, i_fr) &
                     )

             end if


          end if

          scn%atm%ndry(:) = 0.0d0

          ! Keep some useful values in the scene object, so we don't
          ! have to pass them through the entire program all the time
          scn%num_levels = scn%atm%num_levels
          scn%num_gases = scn%atm%num_gases
          scn%num_aerosols = CS_win%num_aerosols

       end if

       ! Allocate the optical property containers for the scene
       call allocate_optical_properties(scn, N_hires, CS_win%num_gases)

       scn%num_stokes = n_stokes
       ! Put hires grid into scene container for easy access later on
       scn%op%wl(:) = hires_grid
       ! Store linear interpolation coefficients
       scn%op%aer_frac(:) = (scn%op%wl(:) - scn%op%wl(1)) / &
            (scn%op%wl(size(scn%op%wl)) - scn%op%wl(1))
       scn%num_active_levels = -1

       if (CS_win%num_gases > 0) then

          ! Number of levels in the model atmosphere
          ! AS GIVEN BY THE ATMOSPHERE FILE
          ! After accounting for surface pressure - refer to num_active_levels
          num_levels = scn%num_levels

          if (scn%atm%psurf < 1.0d-10) then
             call logger%error(fname, "MET surface pressure is almost 0.")
             return
          end if

          if (CS%input%prior_filename == "") then
             ! And get the T and SH MET profiles onto our new atmosphere grid. We are
             ! sampling it on a log(p) grid.
             call logger%debug(fname, "Resampling MET profiles.")

             call pwl_value_1d_v2( &
                  size(met_P_levels, 1), &
                  log(met_P_levels(:,i_fp,i_fr)), met_T_profiles(:,i_fp,i_fr), &
                  size(scn%atm%p), &
                  log(scn%atm%p), scn%atm%T)

             call pwl_value_1d_v2( &
                  size(met_P_levels, 1), &
                  log(met_P_levels(:,i_fp,i_fr)), met_SH_profiles(:,i_fp,i_fr), &
                  size(scn%atm%p), &
                  log(scn%atm%p), scn%atm%sh)

          else

             call pwl_value_1d_v2( &
                  size(met_P_levels, 1), &
                  log(met_P_levels(:,i_fp,i_fr)), met_T_profiles(:,i_fp,i_fr), &
                  size(scn%atm%p), &
                  log(scn%atm%p), scn%atm%T)

             call pwl_value_1d_v2( &
                  size(met_P_levels, 1), &
                  log(met_P_levels(:,i_fp,i_fr)), met_SH_profiles(:,i_fp,i_fr), &
                  size(scn%atm%p), &
                  log(scn%atm%p), scn%atm%sh)

             scn%atm%psurf = met_psurf(i_fp,i_fr)


             ! We have to map the indices and gas names accordingly
             do i = 1, scn%atm%num_gases

                scn%atm%gas_index(i) = i
                scn%atm%gas_names(i) = CS%window(i_win)%gases(i)

             end do

             scn%atm%p(num_levels) = scn%atm%psurf + 10.0d0

          end if

          ! Obtain the number of active levels.
          call calculate_active_levels(scn)
          num_active_levels = scn%num_active_levels


          ! Should SH drop below 0 for whatever reason, shift it back
          ! some tiny value.
          where (scn%atm%sh < 0.0d0) scn%atm%sh = 1.0d-10

          ! If psurf > BOA p level, we have a problem and thus can't go on.
          if (num_active_levels > num_levels) then
             write(tmp_str, '(A, F10.3, A, F10.3)') "Psurf at ", scn%atm%psurf, &
                  " is larger than p(BOA) at ", scn%atm%p(size(scn%atm%p))
             call logger%error(fname, trim(tmp_str))
             return
          end if

          do i=1, CS_win%num_gases

             if (CS_win%gases(i)%lower() == "h2o") then
                ! If H2O needs to be retrieved, take it from the MET atmosphere
                ! specific humidty directly, rather than the H2O column of the
                ! atmosphere text file.
                !scn%atm%gas_vmr(:,i) = scn%atm%sh / (1.0d0 - scn%atm%sh) * SH_H2O_CONV
                scn%atm%gas_vmr(:,i) = scn%atm%sh * DRY_AIR_MASS / (H2Om + scn%atm%sh * (DRY_AIR_MASS - H2Om))

             end if
          end do

          if (num_levels < 0) then
             call logger%error(fname, "Error in calculating the total number of atmospheric levels.")
             return
          end if

          if (num_active_levels < 0) then
             call logger%error(fname, "Error in calculating the active number of atmospheric levels.")
             return
          end if

       else

          ! If we don't do gases, just set this variable to zero, mainly to avoid
          ! potential problems .. nasty segfaults etc.
          scn%num_active_levels = 0
          num_active_levels = 0

       end if




       if (iteration == 1) then

          ! ----------------------------------------------
          ! Here we set up quantities that need to be done
          ! for the very first iteration.
          ! ----------------------------------------------

          call logger%debug(fname, "First iteration - setting some initial values.")
          divergent_step = .false.
          ! Initialise Chi2 and related vars with an insanely large value
          this_chi2 = 9.9d9
          old_chi2 = 9.9d10
          linear_prediction_chi2 = 9.9d9
          last_successful_chi2 = this_chi2

          ! For the first iteration, we want to use the prior albedo
          scn%op%albedo(:) = albedo_apriori
          ! and the first guess state vector is the prior
          SV%svsv = SV%svap

          results%sv_prior(i_fp, i_fr, :) = SV%svap
          last_successful_sv(:) = SV%svap
          old_sv(:) = SV%svap

       else
          ! This is not the very first iteration!

          ! Save the old state vector (iteration - 1'st state vector)
          if (divergent_step) then
             call logger%debug(fname, "Last iteration a divergent step!")
             old_chi2 = last_successful_chi2
             old_sv(:) = last_successful_sv(:)
             SV%svsv(:) = old_sv(:)
          else
             old_sv(:) = SV%svsv(:)
          end if

          ! We MUST check for NaNs in the state vector
          ! If a NaN appears here, something went terribly wrong
          if (any(ieee_is_nan(SV%svsv))) then
             call logger%error(fname, "NaNs found in state vector. Skipping this scene.")
             return
          end if


          ! If this is not the first iteration, we grab forward model values from the
          ! current state vector.

          ! Albedo coefficients grabbed from the SV and used to construct
          ! new albedo(:) array for high-resolution grid. Reminder: albedo slope is
          ! defined with respect to the center pixel (and higher orders).
          if (SV%num_albedo > 0) then
             scn%op%albedo(:) = 0.0d0
             do i=1, SV%num_albedo
                scn%op%albedo(:) = scn%op%albedo(:) + SV%svsv(SV%idx_albedo(i)) &
                     * ((scn%op%wl(:) - scn%op%wl(center_pixel_hi)) ** (dble(i-1)))
             end do
          else
             ! If we don't have albedo in the state vector, we must replace it by the prior
             ! value here.
             scn%op%albedo(:) = albedo_apriori
          endif


          ! Set this to 0.0 regardless
          this_zlo_radiance(:) = 0.0d0

          ! Similar to the albedo polynomial, we produce the ZLO radiance
          if (SV%num_zlo > 0) then
             do i=1, SV%num_zlo
                this_zlo_radiance(:) = this_zlo_radiance(:) + SV%svsv(SV%idx_zlo(i)) &
                     * ((scn%op%wl(:) - scn%op%wl(center_pixel_hi)) ** (dble(i-1)))
             end do
          end if


          ! If solar parameters are retrieved, update the solar shift and stretch from the
          ! state vector. Otherwise the values stay at 0/1 respectively.
          if (SV%num_solar_shift == 1) this_solar_shift = SV%svsv(SV%idx_solar_shift(1))
          if (SV%num_solar_stretch == 1) this_solar_stretch = SV%svsv(SV%idx_solar_stretch(1))

          ! If we are retrieving surface pressure, we need to re-calculate the
          ! "last" layer if the surface pressure jumps to the next layer.
          if (SV%num_psurf == 1) then
             scn%atm%psurf = SV%svsv(SV%idx_psurf(1))

             ! The number of active levels has to be inferred for every
             ! iteration if we are retrieving surface pressure
             call calculate_active_levels(scn)
             num_active_levels = scn%num_active_levels

             write(tmp_str, '(A, G0.1, A, G0.1)') "Number of levels: ", num_levels, &
                  " / Number of active levels: ", num_active_levels
             call logger%debug(fname, trim(tmp_str))

             ! If psurf > BOA p level, we have a problem and thus can't go on.
             if (num_active_levels == -1) then
                write(tmp_str, '(A, F12.3, A, F12.3)') "Psurf at ", scn%atm%psurf, &
                     " is larger than p(BOA) at ", scn%atm%p(scn%atm%num_levels)
                call logger%error(fname, trim(tmp_str))
                return
             end if

          end if
       endif

       if (CS_win%num_gases > 0) then
          ! Calculate mid-layer pressures
          call calculate_layer_pressure(scn)
          ! Calculate the scene gravity and altitude for levels
          call scene_altitude(scn, CS_win%N_sublayers)

          if (allocated(external_altitude_levels)) then
             ! Inject altitude levels

             scn%atm%altitude_levels(:) = external_altitude_levels(:, i_fp, i_fr)

             do i = 1, scn%num_levels
                scn%atm%grav(i) = jpl_gravity(scn%lat, scn%atm%altitude_levels(i))
             end do

             do i = 1, scn%num_levels - 1
                scn%atm%grav_layers(i) = 0.5d0 * (scn%atm%grav(i) + scn%atm%grav(i+1))
             end do

             ! This provides effective 1 / mu0
             call chapman_factors(scn, scn%mu0, EARTH_EQUATORIAL_RADIUS, scn%atm%chapman_solar)
             ! This provides effective 1 / mu
             call chapman_factors(scn, scn%mu, EARTH_EQUATORIAL_RADIUS, scn%atm%chapman_viewing)
          end if

       end if

       K_hi(:,:) = 0.0d0
       K_hi_stokes(:,:,:) = 0.0d0

       ! NOTE
       ! SIF and ZLO are (right now) exactly the same, i.e. an additive radiance
       ! contribution that is constant w.r.t. wavelength.

       ! SIF is a radiance, and we want to keep the value for this given
       ! iteration handy for calculations.
       if (SV%num_sif > 0) then
          this_sif_radiance = SV%svsv(SV%idx_sif(1))
       else
          this_sif_radiance = 0.0d0
       end if

       ! Heavy bit - calculate the optical properties given an atmosphere with gases
       ! and their VMRs. This branch of the code will only be entered if we have at least
       ! one gas present. Otherwise, gas_tau will stay unallocated.

       if ((CS_win%num_gases > 0) .and. (CS%algorithm%observation_mode == "downlooking")) then


          call logger%debug(fname, "Gases present in atmosphere - starting gas calculations.")
          cpu_gas_start = get_cpu_time()

          ! For the gas calculations, we need to use a "current" VMR profile for
          ! a specific gas. The prior VMR profiles are needed later for the scaling
          ! AKs.
          allocate(this_vmr_profile(num_levels, CS_win%num_gases))
          allocate(prior_vmr_profile(num_levels, CS_win%num_gases))

          this_vmr_profile(:,:) = 0.0d0
          prior_vmr_profile(:,:) = 0.0d0

          ! Allocate these containers only if XRTM is used
          if (RT_model == RT_XRTM) then

             ! When the statevector returns us a negative or zero
             ! surface albedo - we can terminate right here, as XRTM
             ! is not going to allow a calculation anyway. It'll save
             ! us some time as we don't have to go into the gas
             ! calculations or further.
             ! Same goes for albedo > 1.0

             if (count(scn%op%albedo(:) < 0.0) > 0) then
                call logger%error(fname, "Negative surface albedo. XRTM does not allow that.")
                return
             end if

             if (count(scn%op%albedo(:) > 1.0d0) > 0) then
                call logger%error(fname, "Surface albedo > 1.0. XRTM does not allow that.")
                return
             end if

             ! For dI/dtau and dI/domega, we need one element for
             ! a) Every retrieved gas subcolumn
             ! b) One temperature jacobian
             ! c) Every retrieved albedo parameter
             ! d) Every retrieved aerosol OD
             ! e) Every retrieved aerosol height
             ! f) One surface pressure jacobian
             ! g) One per-layer for dI/dVMR
             !    (this will only be produced if gas column AKs are needed)

             if (SV%num_gas > 0) then
                allocate(dI_dgas(N_hires, SV%num_gas, n_stokes))
             end if

             if (SV%num_albedo > 0) then
                allocate(dI_dsurf(N_hires, SV%num_albedo, n_stokes))
             end if

             if (SV%num_temp == 1) then
                allocate(dI_dTemp(N_hires, n_stokes))
             end if

             if (SV%num_aerosol_aod > 0) then
                allocate(dI_dAOD(N_hires, SV%num_aerosol_aod, n_stokes))
             end if

             if (SV%num_aerosol_height > 0) then
                allocate(dI_dAHeight(N_hires, SV%num_aerosol_height, n_stokes))
             end if

             if (SV%num_psurf == 1) then
                allocate(dI_dpsurf(N_hires, n_stokes))
             end if

             if (CS%output%gas_averaging_kernels) then
                allocate(dI_dtaugas(N_hires, num_active_levels - 1, n_stokes))
             end if

          end if

          ! If we retrieve surface pressure, grab it from the state vector,
          ! otherwise, grab it from the MET data.

          if (SV%num_psurf == 1) then
             scn%atm%psurf = SV%svsv(SV%idx_psurf(1))
             do_psurf_jac = .true.
          else
             scn%atm%psurf = met_psurf(i_fp, i_fr)
             do_psurf_jac = .false.
          end if

          if (scn%atm%psurf < 0) then
             call logger%error(fname, "Psurf negative!")
             return
          end if

          do j=1, CS_win%num_gases
             ! Main gas loop. This loops over all present gases in the
             ! microwindow, and depending on whether we want to retrieve
             ! this gas or not, the code determines the partial column
             ! segment, and applies the retrieved scale factor to it.

             ! Copy over this gases' VMR profile

             this_vmr_profile(:,j) = scn%atm%gas_vmr(:,j)
             do_gas_jac = .false.

             ! Enter this branch if we have at least one retrieved gas
             if (SV%num_gas > 0) then

                if ((iteration == 1) .or. (SV%num_psurf == 1)) then

                   ! From the user SV input, determine which levels belong to the
                   ! gas subcolumn retrieval.
                   call set_gas_scale_levels( &
                        SV, &
                        j, &
                        CS_win, &
                        scn%atm, &
                        scn%atm%psurf, &
                        s_start, &
                        s_stop, &
                        do_gas_jac, &
                        success_scale_levels)

                   if (.not. success_scale_levels) then
                      call logger%error(fname, "Error calculating subcolumn boundaries.")
                      return
                   end if
                end if

                do i=1, SV%num_gas
                   if (SV%gas_idx_lookup(i) == j) then
                      ! Finally, apply the scaling factor to the corresponding
                      ! sections of the VMR profile.
                      this_vmr_profile(s_start(i):s_stop(i), j) = &
                           this_vmr_profile(s_start(i):s_stop(i), j) &
                           * SV%svsv(SV%idx_gas(i,1))

                   end if
                end do

             end if

             ! H2O is treated differently in the gas absorption calculations,
             ! hence we figure out whether this gas is water or not.
             ! CAUTION! This obviously requires that water is actually labelled
             ! H2O, and nothing else. "Standard names" like this need to be
             ! mentioned in the documentation / user guide.
             if (CS_win%gases(j) == "H2O") then
                is_H2O = .true.
             else
                is_H2O = .false.
             end if

             if (SV%num_temp == 1) then
                this_temp_offset = SV%svsv(SV%idx_temp(1))
             else
                this_temp_offset = 0.0d0
             end if

             ! TODO:
             ! It would be nice if the temperature jacobians could efficiently
             ! be calculated within the calculate_gas_tau function, rather than
             ! having to do it via finite differencing.

             allocate(this_temp_profile(scn%num_active_levels))

             if (SV%num_temp == 1) then
                ! First, we calculate gas OD's with a 1K temperature perturbation, but we only need
                ! to do this if we retrieve the T offset.

                this_temp_profile(:) = scn%atm%T(1:num_active_levels) + this_temp_offset + 1.0d0

                call calculate_gas_tau( &
                     .true., & ! We are using pre-gridded spectroscopy!
                     is_H2O, & ! Is this gas H2O?
                     num_levels, & ! Number of levels
                     num_active_levels, & ! Number of active levels
                     N_hires, & ! Number of hires spectral points
                     scn%op%wl, & ! The high-resolution wavelength grid
                     this_vmr_profile(:,j), & ! The gas VMR profile for this gas with index j
                     scn%atm%psurf, & ! Surface pressure
                     scn%atm%p(:), & ! Atmospheric profile pressures
                     this_temp_profile(:), & ! Atmospheric T profile plus 1K perturbation
                     scn%atm%sh(:), & ! Atmospheric profile humidity
                     scn%atm%grav(:), & ! Gravity per level
                     CS%gas(CS_win%gas_index(j)), & ! CS_gas object for this given gas
                     CS_win%N_sublayers, & ! Number of sublayers for numeric integration
                     do_psurf_jac, & ! Do we require surface pressure jacobians?
                     scn%op%gas_tau_dtemp(:,:,j), & ! Output: Gas ODs
                     scn%op%gas_tau_dpsurf(:,:,j), & ! Output: dTau/dPsurf
                     scn%op%gas_tau_dvmr(:,:,:,j), & ! Output: dTau/dVMR
                     success_gas) ! Output: Was the calculation successful?

             end if

             this_temp_profile(:) = scn%atm%T(1:num_active_levels) + this_temp_offset

             ! Call the function that calculates the gas optical depths
             call calculate_gas_tau( &
                  .true., & ! We are using pre-gridded spectroscopy!
                  is_H2O, & ! Is this gas H2O?
                  num_levels, & ! Number of levels
                  num_active_levels, & ! Number of active levels
                  N_hires, & ! Number of hires spectral points
                  scn%op%wl, & ! The high-resolution wavelength grid
                  this_vmr_profile(:,j), & ! The gas VMR profile for this gas with index j
                  scn%atm%psurf, & ! Surface pressure
                  scn%atm%p(:), & ! Atmospheric profile pressures
                  this_temp_profile(:), & ! Atmospheric T profile
                  scn%atm%sh(:), & ! Atmospheric profile humidity
                  scn%atm%grav(:), & ! Gravity per level
                  CS%gas(CS_win%gas_index(j)), & ! CS_gas object for this given gas
                  CS_win%N_sublayers, & ! Number of sublayers for numeric integration
                  do_psurf_jac, & ! Do we require surface pressure jacobians?
                  scn%op%gas_tau(:,:,j), & ! Output: Gas ODs
                  scn%op%gas_tau_dpsurf(:,:,j), & ! Output: dTau/dPsurf
                  scn%op%gas_tau_dvmr(:,:,:,j), & ! Output: dTau/dVMR
                  success_gas) ! Output: Was the calculation successful?

             deallocate(this_temp_profile)

             ! -----------------------------------------
             !
             ! Calculate dTau/dTemp as finite difference
             !
             ! -----------------------------------------

             if (SV%num_temp == 1) then

                scn%op%gas_tau_dtemp(:,:,j) = &
                     scn%op%gas_tau_dtemp(:,:,j) - scn%op%gas_tau(:,:,j)

             end if

             ! If the calculation goes wrong, we exit as we can't go on
             if (.not. success_gas) then
                call logger%error(fname, "Error calculating gas optical depths.")
                return
             end if

          end do

          ! ----------------------------------------------------------
          ! Rayleigh optical depth calculations are done here as well,
          ! and reside in a matrix for all  and layers
          ! The depolarization factors depend on wavelength only
          ! ----------------------------------------------------------

          call calculate_rayleigh_tau_MS3( &
               scn%op%wl, &
               scn%atm%p, &
               scn%atm%grav, &
               scn%atm%sh, &
               scn%atm%T, &
               scn%op%ray_tau &
               )

          !scn%op%ray_tau(:,:) = scn%op%ray_tau(:,:) * 1.25d0
          !scn%op%ray_tau(:,:) = 1.0d-15

          ! ---------------------------------------------------------------
          ! If there are aerosols in the scene, calculate the aerosol
          ! extinction and scattering profiles here. This section contains
          ! more 'type-selection' bits, hoping that one day it will be
          ! easy enough to extend it to incorporate more aerosol distribution
          ! shapes (triangle, block, some other profiles?)
          ! ---------------------------------------------------------------

          ! Calculate vertical distribution and optical depths that
          ! enter the RT calculations
          if (scn%num_aerosols > 0) then

             ! Initialize first

             ! Calculate layer-independent quantities, which don't depend on the
             ! aerosol distribution type. This mainly parses e.g. the miemom contents
             ! and puts them into the context of the retrieval window.
             call aerosol_init(scn, i_win, CS_win, CS%aerosol)

             ! Let us allocate the scene aerosol type according to the type
             ! supplied on the configuration file.
             if (allocated(scene_aerosols)) deallocate(scene_aerosols)

             if (CS_win%aerosol_distribution_shape%lower() == "gauss") then
                allocate(gauss_aerosol :: scene_aerosols(scn%num_aerosols))
             else
                call logger%fatal(fname, "Unknown aerosol distribution shape: " &
                     // CS_win%aerosol_distribution_shape%chars())
                call logger%fatal(fname, "Only known: gauss")
                stop 1
             end if

             ! Take the scene aerosols, and insert them into the scene.
             call insert_aerosols_in_scene(SV, CS_win, CS%aerosol, scn, scene_aerosols)

          end if

          ! ---------------------------------------------------------------
          ! Optical depth cleanup
          ! (Calculate some quantities and check for bad values)
          ! ---------------------------------------------------------------

          call optical_depth_cleanup(scn)

          ! ----------------------------------
          !
          ! END SECTION FOR GASES / ATMOSPHERE
          !
          ! ----------------------------------

          cpu_gas_stop = get_cpu_time()
          write(tmp_str, '(A, F10.7)') "Gas and aerosol calc. time (s): ", cpu_gas_stop - cpu_gas_start
          call logger%debug(fname, trim(tmp_str))
       end if


       ! Grab a copy of the dispersion coefficients from the L1B
       this_dispersion_coefs(:) = dispersion_coefs(:, i_fp, band)

       ! .. and if required, replace L1B dispersion coefficients by state vector
       ! elements from the retrieval process
       if (SV%num_dispersion > 0) then
          do i=1, SV%num_dispersion
             this_dispersion_coefs(i) = SV%svsv(SV%idx_dispersion(i))
          end do
       end if

       ! Calculate the wavelength grid using those dispersion coefficients
       select type(my_instrument)
       type is (oco2_instrument)
          call my_instrument%oco2_calculate_dispersion(this_dispersion_coefs, &
               this_dispersion(:), band, i_fp)
       type is (gosat_instrument)
          call my_instrument%gosat_calculate_dispersion(this_dispersion_coefs, &
               this_dispersion(:), band, i_fp)
       end select

       ! Stretch the (total) dispersion according to the instrument doppler shift
       this_dispersion = this_dispersion / (1.0d0 - instrument_doppler)

       ! Here we grab the index limits for the radiances for
       ! the choice of our microwindow and the given dispersion relation
       call calculate_dispersion_limits(this_dispersion, CS_win, &
            l1b_wl_idx_min, l1b_wl_idx_max)

       ! Number of spectral points in the output resolution
       N_spec = l1b_wl_idx_max - l1b_wl_idx_min + 1

       center_pixel = int(N_spec / 2)
       center_pixel_hi = int(N_spec_hi / 2)

       ! Allocate various arrays that depend on N_spec
       allocate(K(N_spec, N_sv))
       allocate(gain_matrix(N_sv, N_spec))
       allocate(radiance_meas_work(N_spec))
       allocate(radiance_calc_work(N_spec))
       allocate(radiance_tmp_work(N_spec))
       allocate(noise_work(N_spec))

       !---------------------------------------------------------------------
       !
       !                RT CALCULATIONS
       !
       !---------------------------------------------------------------------

       ! One last check if the radiances (measured) are valid

       select type(my_instrument)
       type is (oco2_instrument)
          call my_instrument%oco2_check_radiance_valid(l1b_file_id, radiance_l1b, &
               l1b_wl_idx_min, l1b_wl_idx_max, radiance_OK)
       type is (gosat_instrument)
          call my_instrument%gosat_check_radiance_valid(l1b_file_id, radiance_l1b, &
               l1b_wl_idx_min, l1b_wl_idx_max, radiance_OK)
       end select

       if (radiance_OK .eqv. .false.) then
          write(tmp_str, '(A,G0.1,A,G0.1,A)') "Sounding (", i_fr, ",", i_fp, &
               ") has invalid L1B radiances. Skipping."
          call logger%error(fname, trim(tmp_str))
          return
       end if

       select case (RT_model)
       case (RT_BEER_LAMBERT)


          if (CS%algorithm%observation_mode == "downlooking") then
             call calculate_BL_radiance(scn, &
                  radiance_calc_work_hi_stokes(:, 1))
          else if (CS%algorithm%observation_mode == "space_solar") then
             radiance_calc_work_hi_stokes(:, 1) = 1.0d0
          end if

       case (RT_XRTM)

          ! This function produces the full radiances and Jacobians, any fancy
          ! fast RT methods are done within.

          call solve_RT_problem_XRTM( &
               CS_win, & ! The microwindow structure
               CS%general, & ! The CS general structure
               CS%aerosol, & ! The CS aerosol structure
               SV, & ! The statevector
               scn, & ! The retrieval scene
               n_stokes, & ! Number of Stokes parameters to calculate
               radiance_calc_work_hi_stokes, & ! Radiance results
               dI_dgas, &  ! Jacobian results
               dI_dsurf, &  ! Jacobian results
               dI_dTemp, &  ! Jacobian results
               dI_dAOD, &  ! Jacobian results
               dI_dAHeight, & ! Jacobian results
               dI_dpsurf, & ! Jacobian results
               dI_dtaugas, & ! Jacobian results
               CS%output%gas_averaging_kernels, & ! Need gas AKs?
               xrtm_success & ! Any errors?
               )

          ! If XRTM failed, no need to continue and move on to next retrieval.
          if (.not. xrtm_success) return

          if (any(ieee_is_nan(radiance_calc_work_hi_stokes))) then
             call logger%fatal(fname, "NaN(s) in radiance_calc_work_hi_stokes")
          end if

       end select

       ! Take a copy of the solar spectrum and re-adjust the solar spectrum wavelength grid
       ! According to both pre-computed solar shift as well as potentially retrieved
       ! solar stretch and shift.
       this_solar(:,1) = this_solar_shift + &
            this_solar_stretch * solar_spectrum_regular(:, 1) / (1.0d0 - solar_doppler)

       if (CS%algorithm%solar_type == "toon") then
          call calculate_solar_planck_function(6500.0d0, solar_dist, &
               this_solar(:,1), solar_irrad)
          ! And multiply to get the full solar irradiance in physical units
          this_solar(:,2) = solar_spectrum_regular(:, 2) * solar_irrad(:)
       else if (CS%algorithm%solar_type == "oco_hdf") then

          ! Have to manually re-allocate solar_irrad, which is done in the
          ! calculate_solar_planck_function subroutine.
          if (allocated(solar_irrad)) deallocate(solar_irrad)
          allocate(solar_irrad(size(this_solar, 1)))

          call pwl_value_1d_v2( &
               N_solar, &
               solar_continuum_from_hdf(:,1), solar_continuum_from_hdf(:,2), &
               size(this_solar, 1), &
               this_solar(:,1), solar_irrad(:))

          solar_irrad(:) = solar_irrad(:) / ((solar_dist / AU_UNIT )** 2)
          this_solar(:,2) = solar_spectrum_regular(:,2) * solar_irrad(:)

       end if

       ! If solar irradiance scaling is retrieved, apply it here.
       if (SV%num_solar_irrad_scale > 0) then

          if (allocated(solar_unscaled)) deallocate(solar_unscaled)

          allocate(solar_unscaled, mold=solar_irrad)
          allocate(solar_tmp(N_hires))

          solar_tmp(:) = 0.0d0

          do i = 1, SV%num_solar_irrad_scale
             solar_tmp(:) = solar_tmp(:) + &
                  this_solar(:,2) * SV%svsv(SV%idx_solar_irrad_scale(i)) &
                  * ((scn%op%wl(:) - scn%op%wl(center_pixel_hi)) ** (dble(i-1)))
          end do

          solar_unscaled(:) = this_solar(:,2)
          this_solar(:,2) = solar_tmp(:)

          deallocate(solar_tmp)
       end if


       ! If we retrieve either solar shift or stretch (or both), then we
       ! need to know the partial derivative of the solar spectrum w.r.t.
       ! wavelength: dsolar_dlambda
       if ((SV%num_solar_shift == 1) .or. (SV%num_solar_stretch == 1)) then

          allocate(solar_tmp(N_hires))
          call calculate_solar_jacobian(this_solar(:,1), this_solar(:,2), &
               solar_irrad, scn%op%wl, solar_tmp, dsolar_dlambda)

          this_solar(:,2) = solar_tmp(:)
          deallocate(solar_tmp)

       end if


       ! Multiply with the solar spectrum for physical units and add SIF and ZLO contributions.
       ! For various Jacobian calculations we also need the radiance MINUS the additive
       ! contributions, so we store them in a separate array.

       do q=1, n_stokes
          radiance_tmp_hi_nosif_nozlo(:,q) = this_solar(:,2) * radiance_calc_work_hi_stokes(:,q)

          if (q == 1) then
             radiance_calc_work_hi_stokes(:,q) = radiance_tmp_hi_nosif_nozlo(:,q) &
                  + this_sif_radiance + this_zlo_radiance
          else
             radiance_calc_work_hi_stokes(:,q) = radiance_calc_work_hi_stokes(:,q) &
                  * radiance_calc_work_hi_stokes(:,1)
          end if
       end do

       !----------------------------------------------------------------
       ! JACOBIAN CALCULATIONS - FOR HIGH-RES SPECTRA BEFORE CONVOLUTION
       !----------------------------------------------------------------

       ! Solar jacobians - these are independent of the RT model, since the solar
       ! transmittance is just multiplied onto the TOA spectrum after RT calls

       ! Solar shift jacobian
       if (SV%num_solar_shift == 1) then
          do q=1, n_stokes
             K_hi_stokes(:, SV%idx_solar_shift(1), q) = -radiance_tmp_hi_nosif_nozlo(:,q) &
                  / this_solar(:,2) * dsolar_dlambda(:)
          end do
       end if

       ! Solar stretch jacobian
       if (SV%num_solar_stretch == 1) then
          do q=1, n_stokes
             K_hi_stokes(:, SV%idx_solar_stretch(1), q) = -radiance_tmp_hi_nosif_nozlo(:,q) &
                  / this_solar(:,2) * dsolar_dlambda(:) * solar_spectrum_regular(:,1) &
                  / (1.0d0 - solar_doppler)
          end do
       end if

       ! Calculate the ZLO polynomial coeff Jacobian
       if (SV%num_zlo > 0) then
          do i=1, SV%num_zlo
                K_hi_stokes(:, SV%idx_zlo(i), 1) = ((scn%op%wl(:) - scn%op%wl(center_pixel_hi)) ** dble(i-1))
                ! Apply the Stokes coefficient
                !K_hi_stokes(:, SV%idx_zlo(i), 1) = K_hi_stokes(:, SV%idx_zlo(i), 1) &
                !     * stokes_coef(1, i_fp, i_fr)
          end do
       end if


       ! Surface pressure Jacobian
       if (SV%num_psurf == 1) then
          ! This equation requires the TOA radiance before SIF is added, so if we have
          ! SIF in it, take it out beforehand.
          select case (RT_model)
          case (RT_BEER_LAMBERT)
             call calculate_BL_psurf_jacobian(radiance_tmp_hi_nosif_nozlo(:,1), &
                  scn, K_hi_stokes(:, SV%idx_psurf(1),1))
          case (RT_XRTM)
             do q=1, n_stokes
                K_hi_stokes(:, SV%idx_psurf(1), q) = this_solar(:,2) * dI_dpsurf(:, q)
             end do
          case default
             call logger%error(fname, "Surface pressure Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if

       ! Temperature offset Jacobian
       if (SV%num_temp == 1) then
          select case (RT_model)
          case (RT_BEER_LAMBERT)
             call calculate_BL_temp_jacobian(radiance_tmp_hi_nosif_nozlo(:,1), &
                  scn,  K_hi_stokes(:, SV%idx_temp(1), 1))
          case (RT_XRTM)
             do q=1, n_stokes
                K_hi_stokes(:, SV%idx_temp(1), q) = this_solar(:,2) * dI_dTemp(:, q)
             end do
          case default
             call logger%error(fname, "Temperature offset Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if

       ! Gas jacobians
       if (SV%num_gas > 0) then
          do i=1, SV%num_gas
             ! Jacobian for a scalar-type gas retrieval
             if (CS_win%gas_retrieve_scale(sv%gas_idx_lookup(i))) then
                select case (RT_model)
                case (RT_BEER_LAMBERT)
                   call calculate_BL_gas_subcolumn_jacobian(radiance_tmp_hi_nosif_nozlo(:,1), &
                        scn, s_start(i), s_stop(i)-1, SV%gas_idx_lookup(i), &
                        SV%svsv(SV%idx_gas(i,1)), K_hi_stokes(:, SV%idx_gas(i,1), 1))

                case (RT_XRTM)
                   do q=1, n_stokes
                      K_hi_stokes(:, SV%idx_gas(i,1), q) = this_solar(:,2) * dI_dgas(:,i,q)
                   end do
                case default
                   call logger%error(fname, "Gas sub-column Jacobian not implemented " &
                        // "for RT Model: " // CS_win%RT_model%chars())
                end select
             end if
          end do
       end if

       ! Aerosol jacobians
       if (SV%num_aerosol_aod > 0) then
          select case (RT_model)
          case (RT_XRTM)
             do i=1, SV%num_aerosol_aod
                do q=1, n_stokes
                   K_hi_stokes(:, SV%idx_aerosol_aod(i), q) = this_solar(:,2) * dI_dAOD(:,i,q)
                end do
             end do
          case default
             call logger%error(fname, "AOD Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if

       if (SV%num_aerosol_height > 0) then
          select case (RT_model)
          case (RT_XRTM)

             do i=1, SV%num_aerosol_height
                do q=1, n_stokes
                   K_hi_stokes(:, SV%idx_aerosol_height(i), q) = this_solar(:,2) * dI_dAHeight(:,i,q)
                end do
             end do

          case default
             call logger%error(fname, "Aerosol height Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if

       ! Albedo Jacobians
       if (SV%num_albedo > 0) then
          select case (RT_model)
          case (RT_BEER_LAMBERT)
             do i=1, SV%num_albedo

                call calculate_BL_albedo_jacobian(radiance_tmp_hi_nosif_nozlo(:,1), &
                     scn, center_pixel_hi, i, K_hi_stokes(:, SV%idx_albedo(i), 1))
             end do
          case (RT_XRTM)
             do i=1, SV%num_albedo
                do q=1, n_stokes
                   K_hi_stokes(:, SV%idx_albedo(i), q) = this_solar(:,2) * dI_dsurf(:,i,q)
                end do
             end do
          case default
             call logger%error(fname, "Albedo Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if

       ! Solar irradiance scaling Jacobians
       if (SV%num_solar_irrad_scale > 0) then
          select case (RT_model)
          case (RT_BEER_LAMBERT)

             do i=1, SV%num_solar_irrad_scale
                call calculate_BL_solar_irrad_scale_jacobian(&
                     solar_unscaled(:) * radiance_calc_work_hi_stokes(:,1) / this_solar(:,2), &
                     scn, center_pixel_hi, i, &
                     K_hi_stokes(:, SV%idx_solar_irrad_scale(i), 1))
             end do
          case default
             call logger%error(fname, "Solar irradiance scaling Jacobian not implemented " &
                  // "for RT Model: " // CS_win%RT_model%chars())
             stop 1
          end select
       end if


       ! -------------------------------------------------------------
       ! Apply instrument Stokes coefficients to obtain total radiance
       ! -------------------------------------------------------------

       radiance_calc_work_hi(:) = 0.0d0
       K_hi(:,:) = 0.0d0

       do q=1, n_stokes
          radiance_calc_work_hi(:) = radiance_calc_work_hi(:) &
               + radiance_calc_work_hi_stokes(:, q) * stokes_coef(q, i_fp, i_fr)
          K_hi(:,:) = K_hi(:,:) + K_hi_stokes(:,:,q) * stokes_coef(q, i_fp, i_fr)
       end do

       ! Grab a copy of the L1b radiances, but subset to the pixels that we use
       radiance_meas_work(:) = radiance_l1b(l1b_wl_idx_min:l1b_wl_idx_max)

       ! These are the 'trivial' Jacobians that don't really need their own functions
       ! We add the SIF jacobian AFTER the K matrix is allocated.

       ! NOTE: Remember that these Jacobians ALSO need to to be multiplied by the
       ! Stokes coefficients in order to match the rest.

       if (SV%num_sif > 0) then
          ! Plug in the Jacobians (SIF is easy)
          K(:, SV%idx_sif(1)) = 1.0d0 * stokes_coef(1, i_fp, i_fr)
       end if

       ! Now calculate the noise-equivalent radiances
       select type(my_instrument)
       type is (oco2_instrument)

          call my_instrument%oco2_calculate_noise( &
               snr_coefs, radiance_meas_work, &
               noise_work, i_fp, band, MaxMS(band), &
               l1b_wl_idx_min, l1b_wl_idx_max)

          if (any(ieee_is_nan(noise_work))) then
             call logger%error(fname, "NaNs in noise-equivalent-radiance.")
             return
          end if

          if (CS%algorithm%solar_footprint_averaging) then

             noise_work(:) = noise_work(:) !/ sqrt(real(int(CS%general%N_frame * 0.9d0)))

          else

             ! Pixels flagged with a spike need noise inflation, so
             ! that they are not really considered in the fit. This should
             ! save otherwise good spectra with just a few distorted
             ! radiance values.

             if (allocated(spike_list)) then
                do i=1, N_spec
                   ! Remember: spike_list is in full l1b size, but noise work
                   ! is bounded by our window choice, thus needs to be offset
                   ! TODO: This threshold value should be user-supplied, as well
                   ! as the noise inflation factor.
                   ! -127 is a fill value of some sort, so ignore that one

                   if ((spike_list(i + l1b_wl_idx_min - 1, i_fp, i_fr) >= 5) .and. &
                        (spike_list(i + l1b_wl_idx_min - 1, i_fp, i_fr) /= -127)) then
                      ! For now .. use the maximally allowed radiance? Is that too low?
                      noise_work(i) = huge(0.0d0) !10.0d0 * MaxMS(band)
                   end if
                end do
             end if

             if (allocated(bad_sample_list)) then
                do i = 1, N_spec
                   if (bad_sample_list(i + l1b_wl_idx_min - 1, i_fp, band) /= 0) then
                      noise_work(i) = huge(0.0d0) !10.0d0 * MaxMS(band)
                   end if
                end do
             end if


          end if
       type is (gosat_instrument)

          ! Calculate noise equiv. radiance for GOSAT using the
          ! CNVs for the full detector range..
          call my_instrument%gosat_calculate_noise(&
               cnv_coefs, &
               i_fr, &
               l1b_wl_idx_min, &
               gain, &
               noise_work &
               )

          !write(*,*) noise_work(100:200)

          !noise_work(:) = 1e-8

       end select


       allocate(Se_inv(N_spec, N_spec))

       ! Inverse noise covariance, we keep it diagonal, as usual
       Se_inv(:,:) = 0.0d0
       do i=1, N_spec
          Se_inv(i,i) = 1.0d0 / (noise_work(i) ** 2)
       end do

       ! Allocate ILS stretch factor (pixel dependent)
       allocate(this_ILS_stretch(N_spec))
       this_ILS_stretch(:) = 0.0d0

       ! --------------------------------
       !
       ! Build the ILS stretch polynomial
       !
       ! --------------------------------

       if (SV%num_ils_stretch > 0) then
          do i=1, N_spec
             do j=1, SV%num_ils_stretch
                this_ILS_stretch(i) = this_ILS_stretch(i) &
                     + (dble(i - center_pixel) ** (j-1) * SV%svsv(SV%idx_ils_stretch(j)))
             end do
          end do
       else
          if (allocated(CS_win%ils_stretch_prior_0) .or. &
               allocated(CS_win%ils_stretch_prior_1)) then


             ! We check here if the ILS stretch priors have the
             ! correct number of elements.
             if (allocated(CS_win%ils_stretch_prior_0)) then
                write(tmp_str, '(A, ES15.5)') "ILS stretch prior 0: ", CS_win%ils_stretch_prior_0(i_fp)
                call logger%debug(fname, trim(tmp_str))

                if (size(CS_win%ils_stretch_prior_0) /= CS%general%N_fp) then
                   call logger%fatal(fname, "Number of ILS stretch prior 0 entries is not " &
                        // "equal to the number of footprints.")
                   stop 1
                end if
             end if

             if (allocated(CS_win%ils_stretch_prior_1)) then
                write(tmp_str, '(A, ES15.5)') "ILS stretch prior 1: ", CS_win%ils_stretch_prior_1(i_fp)
                call logger%debug(fname, trim(tmp_str))

                if (size(CS_win%ils_stretch_prior_1) /= CS%general%N_fp) then
                   call logger%fatal(fname, "Number of ILS stretch prior 1 entries is not " &
                        // "equal to the number of footprints.")
                   stop 1
                end if
             end if

             ! If we have a user-supplied prior, use them here instead
             do i=1, N_spec

                if (allocated(CS_win%ils_stretch_prior_0)) then
                   this_ILS_stretch(i) = CS_win%ils_stretch_prior_0(i_fp)
                end if

                if (allocated(CS_win%ils_stretch_prior_1)) then
                   this_ILS_stretch(i) = this_ILS_stretch(i) &
                        + (dble(i - center_pixel) * CS_win%ils_stretch_prior_1(i_fp))
                end if

             end do
          end if
       end if

       ! Allocate the CURRENTLY USED ILS wavelength array
       allocate(this_ILS_delta_lambda(size(ils_delta_lambda, 1), N_spec))
       this_ILS_delta_lambda(:,:) = ils_delta_lambda(:,l1b_wl_idx_min:l1b_wl_idx_max,i_fp,band)

       ! If we retrieve an ILS stretch, or have a user-supplied prior,
       ! then apply the stretch factor to the ILS delta lambda data here.

       if ((SV%num_ils_stretch > 0) .or. &
            allocated(CS_win%ils_stretch_prior_0) .or. &
            allocated(CS_win%ils_stretch_prior_1)) then
          do i=1, N_spec
             this_ILS_delta_lambda(:,i) = this_ILS_delta_lambda(:,i) * this_ILS_stretch(i)
          end do
       end if

       ! Convolution with the instrument line shape function(s)
       ! Note: we are only passing the ILS arrays that correspond to the
       ! actual pixel boundaries of the chosen microwindow.

       cpu_conv_start = get_cpu_time()

       !select type(my_instrument)
       !type is (oco2_instrument)


          ! Convolution of the TOA radiances
          call logger%debug(fname, "Convolving TOA radiances.")
          call oco_type_convolution(&
               scn%op%wl,&
               radiance_calc_work_hi, &
               this_ILS_delta_lambda(:,:), &
               ils_relative_response(:,l1b_wl_idx_min:l1b_wl_idx_max,i_fp,band), &
               this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max), &
               radiance_calc_work, &
               ILS_success)

          if (.not. ILS_success) then
             call logger%error(fname, "ILS convolution error.")
             return
          end if

          if (any(ieee_is_nan(radiance_calc_work))) then
             call logger%error(fname, "NaNs in convolved radiance.")
             !return
          end if

          ! Convolution of any high-res Jacobians
          do i=1, N_sv

             ! We decide whether we want to go ahead to call the convolution routine
             ! on the various Jacobians. Some Jacobians (SIF, ZLO, albedo, dispersion)
             ! do not require or work with high-res spectra.
             skip_jacobian = .false.

             do j=1, SV%num_dispersion
                ! This is a dispersion Jacobian! Maybe there's a smart way of doing
                ! this analytically, but for now we just perform finite
                ! differencing in a separate loop. So skip this Jacobian.
                if (i == SV%idx_dispersion(j)) then
                   skip_jacobian = .true.
                end if
             end do

             ! SIF and Jacobians does not need convolution, since it's just 1.0
             if (i == SV%idx_sif(1)) skip_jacobian = .true.

             ! If we have any reason to skip this Jacobian index for convolution,
             ! do it now.
             if (skip_jacobian) cycle

             ! Otherwise just convolve the other Jacobians and save the result in
             ! the low-resolution Jacobian matrix 'K'
             call oco_type_convolution(scn%op%wl, K_hi(:,i), &
                  this_ILS_delta_lambda(:,:), &
                  ils_relative_response(:,l1b_wl_idx_min:l1b_wl_idx_max,i_fp,band), &
                  this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max), K(:,i), &
                  ILS_success)

             ! Again - check whether convolution was successful.
             if (.not. ILS_success) then
                call logger%error(fname, "ILS convolution error (Jacobians).")
                return
             end if

          end do
       !end select

       !---------------------------------------------------------------------
       ! JACOBIAN CALCULATIONS - FOR SPECTRA AFTER CONVOLUTION
       !---------------------------------------------------------------------

       ! Calculate disperion Jacobians
       if (SV%num_dispersion > 0) then
          do i=1, SV%num_dispersion
             call calculate_dispersion_jacobian(my_instrument, &
                  CS%general, CS_win, i, &
                  this_dispersion_coefs, band, i_win, i_fp, N_spec, &
                  this_ILS_delta_lambda, ILS_relative_response, &
                  l1b_wl_idx_min, l1b_wl_idx_max, &
                  instrument_doppler, scn%op%wl, radiance_calc_work, &
                  radiance_calc_work_hi, K(:, SV%idx_dispersion(i)))
          end do
       end if


       ! ILS Jacobians are produced via finite differencing
       if (SV%num_ILS_stretch > 0) then
          ! Loop over all required ILS stretch orders
          do i=1, SV%num_ils_stretch
             call calculate_ILS_stretch_jacobian(my_instrument, &
                  CS_win, i, SV, &
                  band, i_win, i_fp, N_spec, &
                  ils_delta_lambda(:,l1b_wl_idx_min:l1b_wl_idx_max,i_fp,band), &
                  ILS_relative_response(:,l1b_wl_idx_min:l1b_wl_idx_max,i_fp,band), &
                  this_ILS_stretch, this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max), &
                  l1b_wl_idx_min, l1b_wl_idx_max, &
                  scn%op%wl, center_pixel, radiance_calc_work, &
                  radiance_calc_work_hi, K(:, SV%idx_ils_stretch(i)))
          end do
       end if

       cpu_conv_stop = get_cpu_time()

       write(tmp_str, '(A, F10.7)') "Total convolution time (s): ", cpu_conv_stop - cpu_conv_start
       call logger%debug(fname, trim(tmp_str))


       !---------------------------------------------------------------------
       ! INVERSE SOLVER
       !---------------------------------------------------------------------

       if (CS_win%inverse_method%lower() == "imap") then
          ! Use iterative maximum a-posteriori solution (linear retrieval)
          ! (IMAP) as done by Christian Frankenberg

          ! K^T Se^-1 K
          KtSeK(:,:) = matmul(matmul(transpose(K), Se_inv), K)

          tmp_m1 = Sa_inv + KtSeK
          call invert_matrix(tmp_m1, tmp_m2, success_inv_mat)
          if (.not. success_inv_mat) then
             call logger%error(fname, "Failed to invert K^T Se K")
             return
          end if

          tmp_v2 = matmul(matmul(matmul(tmp_m2, transpose(K)), Se_inv), &
               radiance_meas_work - radiance_calc_work + matmul(K, SV%svsv - SV%svap))

          ! Update state vector
          SV%svsv = SV%svap + tmp_v2

       else if (CS_win%inverse_method%lower() == "lm") then
          ! Levenberg-Marquardt extension to Gauss-Newton

          ! K^T Se^-1 K
          KtSeK(:,:) = matmul(matmul(transpose(K), Se_inv), K)
          ! (1+gamma) * Sa^-1 + (K^T Se^-1 K)
          tmp_m1 = (1.0d0 + lm_gamma) * Sa_inv + KtSeK

          call invert_matrix(tmp_m1, tmp_m2, success_inv_mat)
          if (.not. success_inv_mat) then
             call logger%error(fname, "Failed to invert (1+gamma) * Sa^-1 + K^T Se K")
             return
          end if

          tmp_v1 = matmul(matmul(transpose(K), Se_inv), radiance_meas_work - radiance_calc_work)
          tmp_v2 = matmul(Sa_inv, SV%svsv - SV%svap)
          SV%svsv = SV%svsv + matmul(tmp_m2, tmp_v1 - tmp_v2)
       else
          call logger%error(fname, "Inverse method: " &
               // CS_win%inverse_method%lower() // ", not known!")
          stop 1
       end if

       ! Statevector clamping - for select elements of the state vector, we
       ! want them to NOT change until a certain iteration is reached.

       ! In the case of retrieving gases - we have to adjust the retrieved state vector
       ! if the retrieval wants to push it below 0. Also, we do not allow the gas scale
       ! factors to drop below 50% of the last iteration's value.
       do i=1, SV%num_gas
          do j=1, size(sv%idx_gas(i,:))
             if (SV%idx_gas(i,j) /= -1) then
                if (SV%svsv(sv%idx_gas(i, j)) < (0.5d0 * old_sv(sv%idx_gas(i, j)))) then
                   SV%svsv(sv%idx_gas(i, j)) = (0.5d0 * old_sv(sv%idx_gas(i, j)))
                end if
                if (SV%svsv(sv%idx_gas(i, j)) < 0.01d0) then
                   SV%svsv(sv%idx_gas(i, j)) = 0.01d0
                end if
             end if
          end do
       end do

       ! We limit the retrieved albedo, but only in downlooking mode
       if (CS%algorithm%observation_mode == "downlooking") then
          if (SV%num_albedo > 0) then
             if (SV%svsv(SV%idx_albedo(1)) <= 0.0d0) then
                SV%svsv(SV%idx_albedo(1)) = 1.0d-4
             end if
          end if
       end if

       ! Calculate Shat_inv
       Shat_inv = KtSeK + Sa_inv

       ! Calculate Shat from Shat_inverse
       call invert_matrix(Shat_inv, Shat, success_inv_mat)

       if (.not. success_inv_mat) then
          call logger%error(fname, "Failed to invert Shat^-1")
          return
       end if

       ! Calculate the averaging kernel
       AK(:,:) = matmul(Shat, KtSeK)

       ! Check delta sigma square for this iteration
       dsigma_sq = ddot(N_sv, &
            old_sv - SV%svsv, 1, &
            matmul(Shat_inv, old_sv - SV%svsv), 1)

       ! Calculate the chi2 of this iteration
       !this_chi2 = calculate_chi2(radiance_meas_work, radiance_calc_work, &
       !     noise_work, N_spec - N_sv)
       this_chi2 = calculate_chi2(radiance_meas_work, radiance_calc_work, &
            noise_work, N_spec)

       chi2_rel_change = abs(this_chi2 - old_chi2) / old_chi2

       ! Now we check for convergence! Iterations are stopped when either ..
       if ( &
            (iteration >= CS_win%min_iterations) .and. ( & ! We must have at least reached the minimum number of iterations
            (dsigma_sq < dble(N_sv) * dsigma_scale) .or. & ! Dsigma squire criterion is fulfilled
            (iteration >= CS_win%max_iterations) .or. & ! Number of iterations reach max value
            ((chi2_rel_change < 0.01) .and. (chi2_rel_change >= 0.0d0)) .or. & ! Relative change in CHI2 is smaller than some value
            (num_divergent_steps > 1) & ! Number of divergent steps is reached
            ) &
            ) then

          call logger%debug(fname, "Halting iterations!")

          ! Stop iterating - we've either coverged or exeeded the max. number of
          ! iterations or max. number of divergences.
          keep_iterating = .false.

          if (num_divergent_steps > 1) then
             call logger%debug(fname, "Exceeded max. allowed number of divergent steps.")
             converged = .false.
             results%converged(i_fp, i_fr) = 0
          else if (iteration <= CS_win%max_iterations) then
             converged = .true.
             results%converged(i_fp, i_fr) = 1
          end if

          ! Calculate the Gain matrix
          gain_matrix(:,:) = matmul(matmul(Shat(:,:), transpose(K)), Se_inv)

          ! Calculate the XGAS for every retreived gas only, same as above with the
          ! gas OD calculation, we loop through all gases, apply the gas scaling
          ! factor from the state vector, and calculate the pressure weighting function
          ! as well as the XGAS.

          ! Calculate state vector element uncertainties from Shat
          do i=1, N_sv
             SV%sver(i) = sqrt(Shat(i,i))
          end do

          if (SV%num_gas > 0) then

             ! We also want to have the corresponding number of molecules of dry air
             ! for the various sections of the atmopshere.
             results%ndry(i_fp, i_fr) = sum(scn%atm%ndry)

             ! Based on this 'current' retrieved VMR profile
             call pressure_weighting_function( &
                  num_active_levels, &
                  scn%atm%p, &
                  scn%atm%psurf, &
                  scn%atm%sh_layers, &
                  scn%atm%grav_layers, &
                  scn%atm%pwgts)

             do i = 1, num_active_levels
                results%pwgts(i_fp, i_fr, i) = scn%atm%pwgts(i)
             end do

             results%xgas_uncertainty(i_fp, i_fr, :) = 0.0d0
             do j=1, CS_win%num_gases

                ! Allocate array for pressure weights
                if (allocated(pwgts)) deallocate(pwgts)
                allocate(pwgts(num_active_levels))

                ! Skip this gas is not retrieved
                if (.not. CS_win%gas_retrieved(j)) cycle

                ! Here we need to do the same thing as before when calculating
                ! gas OD's. Take local copy of VMR profile, and re-scale the portions
                ! of the profile which, according to the retrieval, have changed.
                !
                ! Even though this is calculated just before the GAS OD portion, we
                ! need to have the final SV update to work into the final XGAS.
                this_vmr_profile(:, j) = scn%atm%gas_vmr(:, j)
                prior_vmr_profile(:, j) = scn%atm%gas_vmr(:, j)

                do i=1, SV%num_gas
                   if (SV%gas_idx_lookup(i) == j) then

                      ! Finally, apply the scaling factor to the corresponding
                      ! sections of the VMR profile.
                      this_vmr_profile(s_start(i):s_stop(i), j) = &
                           this_vmr_profile(s_start(i):s_stop(i), j) &
                           * SV%svsv(SV%idx_gas(i, 1))

                      prior_vmr_profile(s_start(i):s_stop(i), j) = &
                           prior_vmr_profile(s_start(i):s_stop(i), j) &
                           * SV%svap(SV%idx_gas(i, 1))

                   end if
                end do

                ! Store the gas profile VMRs (prior and retrieved)
                results%vmr_prior(i_fp, i_fr, j, 1:num_active_levels) = &
                     prior_vmr_profile(1:num_active_levels, j)
                results%vmr_retrieved(i_fp, i_fr, j, 1:num_active_levels) = &
                     this_vmr_profile(1:num_active_levels, j)
                ! Store the corresponding pressure levels
                results%pressure_levels(i_fp, i_fr, 1:num_active_levels) = &
                     scn%atm%p(1:num_active_levels)

                ! Compute XGAS as the sum of pgwts times GAS VMRs.
                results%xgas(i_fp, i_fr, j) = ddot( &
                     num_active_levels, &
                     scn%atm%pwgts, 1, &
                     results%vmr_retrieved(i_fp, i_fr, j, 1:num_active_levels), 1 &
                     )

                ! Compute XGAS as the sum of pgwts times GAS VMRs.
                results%xgas_prior(i_fp, i_fr, j) = ddot( &
                     num_active_levels, &
                     scn%atm%pwgts, 1, &
                     prior_vmr_profile(:, j), 1 &
                     )

                ! Compute the XGAS uncertainty

                ! Use this temp vector to construct dxgas/ds_i, which is needed to calculate the XGAS uncertainty
                ! as dxgas/dx = ( 0,0,,..,dxgas/ds1, dxgas/ds2, ..) and finally
                ! dxgas/dx * Shat * dxgas/dx

                tmp_v1(:) = 0 ! This will be dxgas/dx, has length of state vector

                do i=1, SV%num_gas

                   if (SV%gas_idx_lookup(i) == j) then
                      ! Sum up all contributions (variances) from the partial columns
                      ! posterior variance on the gas column is (x .. state vector):
                      ! dxgas / dx * S * dxgas / dx
                      !
                      ! For the scaling retrieval, dxgas / dscale_factor = xgas_prior
                      ! since xgas_retrieved = xgas_prior * scale_factor

                      !results%xgas_uncertainty(i_fp, i_fr, j) = results%xgas_uncertainty(i_fp, i_fr, j) + &
                      !     results%xgas_prior(i_fp, i_fr, j) * results%xgas_prior(i_fp, i_fr, j) &
                      !     * Shat(SV%idx_gas(i, 1), SV%idx_gas(i, 1))

                     !sum( &
                     !(scn%atm%pwgts(s_start(i):s_stop(i)) ** 2) &
                     !* (SV%sver(SV%idx_gas(i, 1)) ** 2) &
                     !* (this_vmr_profile(s_start(i):s_stop(i), j) ** 2) &
                     !)

                      do l = s_start(i), s_stop(i)

                         tmp_v1(SV%idx_gas(i,1)) = tmp_v1(SV%idx_gas(i,1)) + &
                              prior_vmr_profile(l, j) * scn%atm%pwgts(l)

                      end do ! End level loop
                   end if

                end do

                results%xgas_uncertainty(i_fp, i_fr, j) = &
                     ddot(N_sv, &
                     tmp_v1, &
                     1, &
                     MATMUL(Shat, tmp_v1), &
                     1 &
                     )

                ! Return the uncertainty rather than variance
                results%xgas_uncertainty(i_fp, i_fr, j) = sqrt(results%xgas_uncertainty(i_fp, i_fr, j))

             end do


             if (CS%output%gas_averaging_kernels) then
                ! Averaging kernels for gases are computationally slightly costly,
                ! (repeated convolutions), thus we skip this part if not requested.

                select case (RT_model)
                case (RT_BEER_LAMBERT)

                   call calculate_BL_scale_AK_corr( &
                        radiance_calc_work_hi(:), &
                        scn, &
                        SV, &
                        gain_matrix(:,:), &
                        this_ILS_delta_lambda(:,:), &
                        ils_relative_response(:,l1b_wl_idx_min:l1b_wl_idx_max, i_fp, band), &
                        this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max), &
                        scn%atm%psurf, &
                        num_active_levels, &
                        N_spec, &
                        s_start, &
                        s_stop, &
                        results%col_ak(i_fp, i_fr, :, :) &
                        )

                case (RT_XRTM)

                   call calculate_XRTM_scale_AK_corr( &
                        this_solar(:,2), &
                        dI_dtaugas(:,:,:), &
                        stokes_coef(:, i_fp, i_fr), &
                        scn, &
                        SV, &
                        gain_matrix(:,:), &
                        this_ILS_delta_lambda(:,:), &
                        ils_relative_response(:,l1b_wl_idx_min:l1b_wl_idx_max, i_fp, band), &
                        this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max), &
                        scn%atm%psurf, &
                        num_active_levels, &
                        n_stokes, &
                        N_spec, &
                        s_start, &
                        s_stop, &
                        results%col_ak(i_fp, i_fr, :, :) &
                        )

                end select

             end if

          end if

          ! Save the final dSigma-squared value (in case anyone needs it)
          results%dsigma_sq(i_fp, i_fr) = dsigma_sq

          ! Put the SV uncertainty into the result container
          results%sv_uncertainty(i_fp, i_fr, :) = SV%sver(:)

          ! ---------------
          ! ATTENTION AGAIN
          ! ---------------
          !
          ! For SV elements that are in absolute radiances (ZLO, SIF), the uncertainties here
          ! are obviously in units of "after instrument Stokes". In order to make sense of them,
          ! we scale them back to "before instrument Stokes". So the result container now
          ! has them in the right "units", and thus the final output file should be sensible,
          ! such that sigma(SIF) can automatically scale according to the instrument
          ! Stokes coefficients.

          ! Addendum:
          ! I think this is wrong .. you should not need this fudge factor
          ! since the forward model lives in "true radiance before polarizer"-space
          ! right until the comparison with the measurement..

          !if (SV%num_zlo == 1) then
          !   results%sv_uncertainty(i_fp, i_fr, SV%idx_zlo(1)) = &
          !        results%sv_uncertainty(i_fp, i_fr, SV%idx_zlo(1)) / stokes_coef(1, i_fp, i_fr)
          !end if

          !if (SV%num_sif == 1) then
             !results%sv_uncertainty(i_fp, i_fr, SV%idx_sif(1)) = &
             !     results%sv_uncertainty(i_fp, i_fr, SV%idx_sif(1)) / stokes_coef(1, i_fp, i_fr)
          !end if

          ! Save retrieved CHI2 (before the last update)
          results%chi2(i_fp, i_fr) = this_chi2

          ! Save the residual RMS
          results%residual_rms(i_fp, i_fr) = sqrt(mean((radiance_meas_work - radiance_calc_work)**2))

          ! Get an SNR (mean and std) estimate
          results%SNR(i_fp, i_fr) = mean(radiance_meas_work / noise_work)
          results%SNR_std(i_fp, i_fr) = std(radiance_meas_work / noise_work)

          ! Save also the continuum level radiance, but REMEMBER!
          ! We need to use the stokes coefficient here to scale the value
          ! back to "before the light hits the instrument" reference.
          results%continuum(i_fp, i_fr) = percentile(radiance_meas_work, 99.0d0) / stokes_coef(1, i_fp, i_fr)

          ! Save statevector at last iteration
          results%sv_retrieved(i_fp, i_fr, :) = SV%svsv(:)

          ! Save the number of iterations, remember we start counting at 1,
          ! so the first update is the 2nd iteration etc.
          results%num_iterations(i_fp, i_fr) = iteration

          if (CS%output%save_radiances) then

             ! Save the radiances and noises - if required by the user
             final_radiance(l1b_wl_idx_min:l1b_wl_idx_max, i_fp, i_fr) = &
                  radiance_calc_work(:) ! model radiances
             measured_radiance(l1b_wl_idx_min:l1b_wl_idx_max, i_fp, i_fr) = &
                  radiance_meas_work(:) ! measured radiances
             noise_radiance(l1b_wl_idx_min:l1b_wl_idx_max, i_fp, i_fr) = &
                  noise_work(:) ! noise-equiv radiances
             wavelength_radiance(l1b_wl_idx_min:l1b_wl_idx_max, i_fp, i_fr) = &
                  this_dispersion(l1b_wl_idx_min:l1b_wl_idx_max) ! wavelengths

          end if

          ! Write a debug message
          write(tmp_str, '(A,G3.1,A,F6.1,A,G2.1,A,F10.2,A,F10.2)') &
               "Iteration: ", iteration , &
               ", Chi2: ",  results%chi2(i_fp, i_fr), &
               ", Active Levels: ", num_active_levels, &
               ", Psurf: ", scn%atm%psurf, &
               ", SNR: ", results%SNR(i_fp, i_fr)
          call logger%debug(fname, trim(tmp_str))

       else
          ! Not converged yet - change LM-gamma according to the chi2_ratio.
          ! See Rogers (2000) Section 5.7 - if Chi2 increases as a result of the iteration,
          ! we revert to the last state vector, and increase lm_gamma

          if (iteration == 1) then
             chi2_ratio = 0.5d0
             ! For very first iteration, we set R in the trust region, so
             ! lm_gamma will not be changed.
          else
             ! Otherwise R is ratio between linear forecast value and actual computed Chi2
             chi2_ratio = (old_chi2 - this_chi2) / (old_chi2 - linear_prediction_chi2)
          end if

          ! Make linear prediction of CHI2 for the next iteration
          radiance_tmp_work(:) = radiance_calc_work(:) + matmul(K, SV%svsv(:) - old_sv(:))
          linear_prediction_chi2 = calculate_chi2(radiance_meas_work, radiance_tmp_work, &
               noise_work, N_spec - N_sv)

          if (CS_win%allow_divergences) then
             ! Do we allow for divergent steps and the per-iteration adjustment of
             ! the LM-gamma parameter?

             if (chi2_ratio > 0.75d0) then
                ! If fit is much better than predicted / fairly linear - decrese gamma by a bit
                lm_gamma = lm_gamma * 0.5d0
                divergent_step = .false.
                ! If we have a successful iteration, we want to store the last
                ! successful one here as well.
                last_successful_sv(:) = SV%svsv(:)
                last_successful_chi2 = this_chi2
             else if ((chi2_ratio < 0.25d0) .and. (chi2_ratio > 1.0d-4)) then
                ! Fit is not as good as predicted so increase gamma
                lm_gamma = lm_gamma * 10.0d0
                divergent_step = .false.
                ! If we have a successful iteration, we want to store the last
                ! successful one here as well.
                last_successful_sv(:) = SV%svsv(:)
                last_successful_chi2 = this_chi2
             else if (chi2_ratio <= 1.0d-4) then
                ! We consider this a divergence, since the new CHI2 is worse than the old one.
                divergent_step = .true.
                num_divergent_steps = num_divergent_steps + 1

                lm_gamma = lm_gamma * 10.0d0

                call logger%debug(fname, "Divergent step!")

             else
                ! Otherweise, we are in the trust region, do nothing with gamma
                divergent_step = .false.
             end if
          end if

       end if


       cpu_iter_stop = get_cpu_time()

       !---------------------------------------------------------------------
       ! STEP-THROUGH MODE
       !---------------------------------------------------------------------

       ! If the user requests a step-through, then we print a bunch of debug information about
       ! the retrieval for each iteration and wait for a return by the user.
       ! Also, various variables (SV, spectra, AK, gain matrix etc.) are written out.

       if (CS%algorithm%step_through) then

          call logger%debug(fname, "---------------------------------")
          write(tmp_str, '(A,G0.1,A,G0.1)') "Frame: ", i_fr, ", Footprint: ", i_fp
          call logger%debug(fname, trim(tmp_str))
          write(tmp_str, '(A, G0.1)') "Sounding ID: ", sounding_ids(i_fp, i_fr)
          call logger%debug(fname, trim(tmp_str))
          write(tmp_str, '(A, F10.3)') "SNR: ", mean(radiance_meas_work / noise_work)
          call logger%debug(fname, trim(tmp_str))


          ! Write out some atmopsheric properties for the first spectral index
          call logger%debug(fname, "Pressure mid-layer, ndry, Rayleigh OD, total gas OD, SSA")
          do i=1, num_active_levels - 1
             write(tmp_str, '(I3.3, ES15.5, ES15.5, ES15.5, ES15.5, F8.3)') i, 0.5d0 * (scn%atm%p(i+1) + scn%atm%p(i)), &
                  scn%atm%ndry(i),scn%op%ray_tau(1, i), sum(scn%op%gas_tau(1, i, :)), scn%op%layer_omega(1,i)
             call logger%debug(fname, trim(tmp_str))
          end do


          ! Gain matrix and AK are normally just calculated after convergence, so
          ! we need to compute them here per-iteration

          ! Calculate the Gain matrix
          gain_matrix(:,:) = matmul(matmul(Shat(:,:), transpose(K)), Se_inv)

          ! Calculate the averaging kernel
          AK(:,:) = matmul(Shat, KtSeK) !matmul(gain_matrix, K) ! - these should be the same?

          ! Correlation matrix from the posterior covariance
          do i=1, N_sv
             do j=1, N_sv
                Shat_corr(i,j) = Shat(i,j) / sqrt(Shat(i,i) * Shat(j,j))
             end do
          end do

          open(file="shat_corr.dat", newunit=funit)
          do i=1, N_sv
             write(funit,*) (Shat_corr(i, j), j=1, N_sv)
          end do
          close(funit)
          call logger%debug(fname, "Written file: shat_corr.dat (statevector x statevector)")

          open(file="shat.dat", newunit=funit)
          do i=1, N_sv
             write(funit,*) (Shat(i, j), j=1, N_sv)
          end do
          close(funit)
          call logger%debug(fname, "Written file: shat.dat (statevector x statevector)")

          open(file='sv_names.dat', newunit=funit)
          do i=1, N_sv
             write(funit, *) results%sv_names(i)%chars()
          end do
          close(funit)
          call logger%debug(fname, "Written file: sv_names.dat (statevector)")

          open(file="jacobian.dat", newunit=funit)
          do i=1, N_spec
             write(funit,*) (K(i, j), j=1, N_sv)
          end do
          close(funit)
          call logger%debug(fname, "Written file: jacobian.dat (spectral x statevector)")

          open(file="jacobian_hi.dat", newunit=funit)
          do i=1, N_hires
             write(funit,*) (K_hi(i, j), j=1, N_sv)
          end do
          close(funit)
          call logger%debug(fname, "Written file: jacobian_hi.dat (spectral hi-res x statevector)")

          open(file="ak_matrix.dat", newunit=funit)
          do i=1, N_sv
             write(funit,*) (AK(i, j), j=1, N_sv)
          end do
          close(funit)
          call logger%debug(fname, "Written file: ak_matrix.dat (statevector x statevector)")

          open(file="gain_matrix.dat", newunit=funit)
          do i=1, N_sv
             write(funit,*) (gain_matrix(i, j), j=1, N_spec)
          end do
          close(funit)
          call logger%debug(fname, "Written file: gain_matrix.dat (spectral x statevector)")

          open(file="atmosphere_gases_prior.dat", newunit=funit)
          do i=1, scn%num_active_levels
             write(funit, *) (scn%atm%gas_vmr(i, j), j=1, scn%num_gases)
          end do
          close(funit)


          open(file="spectra.dat", newunit=funit)
          do i=1, N_spec
             write(funit,*) this_dispersion(i+l1b_wl_idx_min-1), radiance_meas_work(i), &
                  radiance_calc_work(i), noise_work(i)
          end do
          close(funit)
          call logger%debug(fname, "Written file: spectra.dat (wavelength, measured, modelled, noise)")

          open(file="hires_spectra.dat", newunit=funit)
          do i=1, N_hires
             write(funit, *) scn%op%wl(i), radiance_calc_work_hi(i), &
                  (radiance_calc_work_hi_stokes(i, q), q=1, n_stokes), this_solar(i, 2)
          end do
          close(funit)
          call logger%debug(fname, "Written file: hires_spectra.dat (wl, radiance, stokes, solar)")

          if (CS_win%num_gases > 0) then
             open(file="total_tau.dat", newunit=funit)
             do i=1, N_hires
                write(funit, *) scn%op%total_tau(i)
             end do
             close(funit)
             call logger%debug(fname, "Written file: total_tau.dat (modelled)")
          end if

          call logger%debug(fname, "---------------------------------")

          write(tmp_str, '(A,G0.1,A,G0.1)') "Iteration: ", iteration, " / divergent: ", num_divergent_steps
          call logger%debug(fname, trim(tmp_str))

          if ((iteration == 1) .and. allocated(scale_first_guess)) then
             do i=1, size(scale_first_guess)
                write(tmp_str, '(A,G0.1,A,F15.5)') "Scale factor first guess #", &
                     i, ": ", scale_first_guess(i)
                call logger%debug(fname, trim(tmp_str))
             end do
          end if

          write(tmp_str,*) "SV index, SV name, SV prior, SV last iteration, " &
               // "SV current, SV delta, prior cov., posterior cov., diagonal of AK"
          call logger%debug(fname, trim(tmp_str))

          do i=1, N_sv
             write(tmp_str, '(I3.1,A30,ES15.6,ES15.6,ES15.6,ES15.6,ES15.6,ES15.6,ES15.6)') &
                  i, results%sv_names(i)%chars(), SV%svap(i), old_sv(i), SV%svsv(i), &
                  SV%svsv(i) - old_sv(i), sqrt(Sa(i,i)), sqrt(Shat(i,i)), AK(i,i)
             call logger%debug(fname, trim(tmp_str))
          end do

          do i=1, CS_win%num_gases

             write(tmp_str, '(A,A,A,ES15.6,A,ES15.6)') "X", CS%gas(CS_win%gas_index(i))%name%chars(), ": ", results%xgas(i_fp,i_fr,i), &
                  " +/-", results%xgas_uncertainty(i_fp,i_fr,i)
             call logger%debug(fname, trim(tmp_str))

          end do

          call logger%debug(fname, "---------------------------------")

          write(tmp_str, '(A, ES15.5)') "Residual RMS: ", sqrt(mean((radiance_meas_work - radiance_calc_work)**2))
          call logger%debug(fname, trim(tmp_str))


          call logger%debug(fname, "---------------------------------")

          write(tmp_str, '(A,F10.3)') "Chi2 (linear prediction): ", linear_prediction_chi2
          call logger%debug(fname, trim(tmp_str))

          call logger%debug(fname, "---------------------------")
          write(tmp_str, '(A,F10.3)') "Chi2 (this iteration):    ", this_chi2
          call logger%debug(fname, trim(tmp_str))
          call logger%debug(fname, "---------------------------")

          write(tmp_str, '(A,F10.3)') "Chi2 (last iteration):    ", old_chi2
          call logger%debug(fname, trim(tmp_str))
          write(tmp_str, '(A,F10.3)') "Chi2 (relative change):   ", abs(this_chi2 - old_chi2) / old_chi2
          call logger%debug(fname, trim(tmp_str))

          write(tmp_str, '(A,ES15.6,A,ES15.6)') "Dsigma-squared / convergence threshold: ", &
               dsigma_sq, ' / ', dble(N_sv) * dsigma_scale

          call logger%debug(fname, trim(tmp_str))
          if (CS_win%inverse_method%lower() == "lm") then
             write(tmp_str, '(A,ES15.5)') "LM-gamma: ", lm_gamma
             call logger%debug(fname, trim(tmp_str))

             write(tmp_str, '(A,F10.3)') "Chi2 ratio (R): ", chi2_ratio
             call logger%debug(fname, trim(tmp_str))
          end if

          call logger%debug(fname, "-----------------------------------")
          write(tmp_str, '(A, F15.7)') "Iteration time (s): ", cpu_iter_stop - cpu_iter_start
          call logger%debug(fname, trim(tmp_str))

          ! Halt the execution here and wait for user keypress
          call logger%debug(fname, "-----------------------------------")
          call logger%debug(fname, "Press ENTER to continue")


          !do i = 1, scn%num_active_levels
          !   write(*,*) scn%atm%altitude_levels(i), scn%atm%p(i)
          !end do

          read(*,*)

       end if

       ! These quantities are all allocated within the iteration loop, and
       ! hence need explicit de-allocation.
       deallocate( &
            radiance_meas_work, &
            radiance_calc_work, &
            radiance_tmp_work, &
            noise_work, &
            Se_inv, &
            K, &
            gain_matrix, &
            solar_irrad, &
            this_ILS_stretch, &
            this_ILS_delta_lambda &
            )

       ! Deallocate scene optical property arrays
       call destroy_optical_properties(scn)

       if (scn%num_aerosols > 0) then
          call destroy_aerosol(scn)
       end if

       ! Deallocate the arrays that are used again in the next iteration
       if (allocated(this_vmr_profile)) deallocate(this_vmr_profile)
       if (allocated(prior_vmr_profile)) deallocate(prior_vmr_profile)

       if (allocated(dI_dgas)) deallocate(dI_dgas)
       if (allocated(dI_dtaugas)) deallocate(dI_dtaugas)
       if (allocated(dI_dsurf)) deallocate(dI_dsurf)
       if (allocated(dI_dTemp)) deallocate(dI_dTemp)
       if (allocated(dI_dAOD)) deallocate(dI_dAOD)
       if (allocated(dI_dAHeight)) deallocate(dI_dAHeight)
       if (allocated(dI_dpsurf)) deallocate(dI_dpsurf)

       if (.not. divergent_step) then
          ! Make sure we keep the 'old' Chi2 only from a valid iteration
          old_chi2 = this_chi2
       end if

       ! Keeping track of performed iterations (valid or not)
       this_iterations = this_iterations + 1

    end do


  end function physical_FM


  !> @brief Set the entries of the prior covariance matrix (and inverse)
  !>
  !> @param SV State vector object
  !> @param continuum Continuum level radiance (needed for SIF prior cov)
  !> @param i_win Window index for MCS
  !> @param Sa Prior covariance matrix
  !> @param Sa_inv Inverse of prior covariance matrix
  subroutine populate_prior_covariance(SV, CS_win, continuum, Sa, Sa_inv)

    implicit none

    type(statevector), intent(in) :: SV
    type(CS_window_t), intent(in) :: CS_win
    double precision, intent(in) :: continuum
    double precision, intent(inout) :: Sa(:,:)
    double precision, intent(inout) :: Sa_inv(:,:)


    ! Local variables
    integer :: i,j
    character(len=*), parameter :: fname = "populate_prior_covariance"
    logical :: success_inv_mat

    ! Make the albedo essentially unconstrained. We keep this larger than 1, simply
    ! because we can end up with effective albedos much larger than 1.0 due to
    ! non-Lambertian BRDFs.
    if (SV%num_albedo > 0) then
       do i=1, SV%num_albedo

          if (allocated(CS_win%albedo_cov)) then
             Sa(SV%idx_albedo(i), SV%idx_albedo(i)) = CS_win%albedo_cov(i)
          else
             call logger%debug(fname, "No user-supplied albedo covariance - using 1.0d0.")
             Sa(SV%idx_albedo(i), SV%idx_albedo(i)) = 1.0d0 !* SV%svap(SV%idx_albedo(i))
          end if
       end do
    end if

    if (SV%num_solar_irrad_scale > 0) then
       do i=1, SV%num_solar_irrad_scale
          if (i==1) then
             Sa(SV%idx_solar_irrad_scale(i), SV%idx_solar_irrad_scale(i)) = 0.1d0
          else
             Sa(SV%idx_solar_irrad_scale(i), SV%idx_solar_irrad_scale(i)) = 0.1d0
          end if
       end do
    end if

    if (SV%num_solar_shift == 1) then
       Sa(SV%idx_solar_shift(1), SV%idx_solar_shift(1)) = 1.0d-2
    end if

    if (SV%num_solar_stretch == 1) then
       Sa(SV%idx_solar_stretch(1), SV%idx_solar_stretch(1)) = 1.0d0
    end if

    if (SV%num_sif > 0) then
       ! Put SIF prior covariance at the continuum level of the band
       Sa(SV%idx_sif(1), SV%idx_sif(1)) = (1.00d0 * continuum) ** 2
    end if

    if (SV%num_zlo > 0) then
       ! Put ZLO prior covariance at the continuum level of the band
       do i=1, SV%num_zlo
          Sa(SV%idx_zlo(i), SV%idx_zlo(i)) = continuum * continuum
       end do
    end if

    if (SV%num_temp > 0) then
       ! Set temperature covariance to some value (10K?)
       Sa(SV%idx_temp(1), SV%idx_temp(1)) = 100.0d0
    end if

    if (SV%num_psurf == 1) then
       Sa(SV%idx_psurf(1), SV%idx_psurf(1)) = CS_win%psurf_cov * CS_win%psurf_cov
    end if

    ! Make the dispersion prior covariance about ten times the perturbation value
    if (SV%num_dispersion > 0) then
       do i=1, SV%num_dispersion
          Sa(SV%idx_dispersion(i), SV%idx_dispersion(i)) = &
               CS_win%dispersion_cov(i)**2
               !(10.0d0 * MCS%window(i_win)%dispersion_pert(i))**2
       end do
    end if

    ! Make the ILS stretch prior covariance about ten times the perturbation value
    if (SV%num_ils_stretch > 0) then
       do i=1, SV%num_ils_stretch
          Sa(SV%idx_ils_stretch(i), SV%idx_ils_stretch(i)) = &
               CS_win%ils_stretch_cov(i)**2
               !(10.0d0 * MCS%window(i_win)%ils_stretch_pert(i))**2
       end do
    end if


    ! Aerosol AOD covariances come from MCS
    do i = 1, SV%num_aerosol_aod
       if (CS_win%aerosol_retrieve_aod(sv%aerosol_aod_idx_lookup(i))) then
          Sa(SV%idx_aerosol_aod(i), SV%idx_aerosol_aod(i)) = &
               CS_win%aerosol_aod_cov(sv%aerosol_aod_idx_lookup(i)) ** 2
       end if
    end do

    ! Aerosol height covariances come from MCS
    do i = 1, SV%num_aerosol_height
       if (CS_win%aerosol_retrieve_height(sv%aerosol_height_idx_lookup(i))) then
          Sa(SV%idx_aerosol_height(i), SV%idx_aerosol_height(i)) = &
               CS_win%aerosol_height_cov(sv%aerosol_height_idx_lookup(i)) ** 2
       end if
    end do

    ! The scale factor covariances are taken from the configuration file / MCS
    ! Diagonal entries
    do i=1, SV%num_gas
       if (CS_win%gas_retrieve_scale(sv%gas_idx_lookup(i))) then

          Sa(SV%idx_gas(i,1), SV%idx_gas(i,1)) = &
               (SV%gas_retrieve_scale_cov(i) * SV%gas_retrieve_scale_cov(i))

       end if
    end do

    ! Off-diagonal entries for gas scalers when multiple subcolumns are retrieved
    do i=1, SV%num_gas
       do j=1, SV%num_gas
          if ( CS_win%gas_retrieve_scale(sv%gas_idx_lookup(i)) .and. &
               CS_win%gas_retrieve_scale(sv%gas_idx_lookup(j)) ) then
             if (sv%gas_idx_lookup(i) == sv%gas_idx_lookup(j)) then

                Sa(SV%idx_gas(i,1), SV%idx_gas(j,1)) = &
                     SV%gas_retrieve_scale_cov(i) * SV%gas_retrieve_scale_cov(j) * (0.75)**(abs(i-j))

             end if
          end if
       end do
    end do

    ! At the moment, Sa will be diagonal, so inverting is trivial
    !do i=1, size(Sa, 1)
    !   Sa_inv(i,i) = 1.0d0 / Sa(i,i)
    !end do

    !! If at some point we want to have non-diagonal elements in
    !! Sa, just uncomment the lines below and a proper inversion is being done.

    call invert_matrix(Sa, Sa_inv, success_inv_mat)
    if (.not. success_inv_mat) then
       call logger%error(fname, "Failed to invert Sa")
       return
    end if

  end subroutine populate_prior_covariance






end module physical_model_mod
