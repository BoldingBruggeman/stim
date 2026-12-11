!> Variables common to all ice models.
!>
!> Not all variables are used by all models.
!>
!> authors: Karsten Bolding

   MODULE stim_variables

   use, intrinsic :: iso_fortran_env

   IMPLICIT NONE

   public set_stim_state, init_stim_variables, clean_stim_variables

   integer, parameter, public :: rk=real64
   real(rk), public :: ice_cord = 1._rk
   real(rk), public :: Cw = 4.18e+6_rk
     !! volumetric heat capacity of water (J K-1 m-3)
   real(rk), public :: L_ice = 333500._rk
     !! latent heat of freezing (J kg-1)
   real(rk), public :: K_ice = 2.1_rk
     !! ice heat conduction coefficient (W m-1 K-1)
   real(rk), public :: lambda_ice = 5._rk !
   real(rk), public :: rho_ice = 910._rk
     !! kg m-3

   real(rk), public :: init_ice_energy = 0._rk    !
   real(rk), target, public :: z0i = 0.01_rk

   type, public :: type_stim_state
      !! The state of the ice in one water column: everything an ice model changes
      !! during a run. The physical constants above are shared by all columns.
      !! The module-level names below point into the *current* state, so the models
      !! use them unchanged; [[set_stim_state]] makes another column's state current.
      integer  :: ice_cover = 0
        !! 0: no ice, 1: frazil, 2: ice
      real(rk) :: surface_ice_energy = 0._rk
      real(rk) :: bottom_ice_energy = 0._rk
      real(rk) :: Tf = 0._rk
      real(rk) :: Tice_surface = 0._rk
      real(rk) :: Tice(2) = 0._rk
      real(rk) :: Hfrazil = 0._rk
      real(rk) :: Hsnow = 0._rk
      real(rk) :: Hice = 0._rk
      real(rk) :: dHis = 0._rk
      real(rk) :: dHib = 0._rk
      real(rk) :: albedo_ice = 0._rk
      real(rk) :: attenuation_ice = 0._rk
      real(rk) :: melt_rate = 0._rk
      real(rk) :: T_melt = 0._rk
      real(rk) :: S_melt = 0._rk
      real(rk) :: ocean_ice_flux = 0._rk
      real(rk) :: ocean_ice_heat_flux = 0._rk
      real(rk) :: ocean_ice_salt_flux = 0._rk
      real(rk) :: transmissivity = 1._rk
      real(rk) :: fdd = 0._rk
   end type type_stim_state

   type (type_stim_state), public, target, save :: default_stim_state
      !! The state used by a single simulation (and the initial current state)
   type (type_stim_state), public, pointer :: current_stim_state => default_stim_state
      !! The state that the module-level names point to

   real(rk), pointer, public :: surface_ice_energy => default_stim_state%surface_ice_energy
   real(rk), pointer, public :: bottom_ice_energy => default_stim_state%bottom_ice_energy
   real(rk), pointer, public :: Tf => default_stim_state%Tf
     !! freezing temperature
   real(rk), pointer, public :: Tice_surface => default_stim_state%Tice_surface
   real(rk), pointer, public :: Tice(:) => default_stim_state%Tice
     !! ice layer temperatures (Winton)
   real(rk), pointer, public :: Hfrazil => default_stim_state%Hfrazil
     !! Total frazil ice thickness
   real(rk), pointer, public :: Hsnow => default_stim_state%Hsnow
     !! Total snow thickness
   real(rk), pointer, public :: Hice => default_stim_state%Hice
     !! Total ice thickness
   real(rk), pointer, public :: dHis => default_stim_state%dHis
     !! surface ice growth
   real(rk), pointer, public :: dHib => default_stim_state%dHib
     !! bottom ice growth
   real(rk), pointer, public :: albedo_ice => default_stim_state%albedo_ice
   real(rk), pointer, public :: attenuation_ice => default_stim_state%attenuation_ice
   real(rk), pointer, public :: melt_rate => default_stim_state%melt_rate
      !! ice melt rate [m/y] !KB why?????
   real(rk), pointer, public :: T_melt => default_stim_state%T_melt
     !! melt layer temperature
   real(rk), pointer, public :: S_melt => default_stim_state%S_melt
     !! melt layer salinity
   real(rk), pointer, public :: ocean_ice_flux => default_stim_state%ocean_ice_flux
     !! downward water flux [kg/m2]
   real(rk), pointer, public :: ocean_ice_heat_flux => default_stim_state%ocean_ice_heat_flux
     !! upward heat flux [W/m2]
   real(rk), pointer, public :: ocean_ice_salt_flux => default_stim_state%ocean_ice_salt_flux
     !! upward salinity flux [(m/s)*(g/kg)]
   real(rk), pointer, public :: transmissivity => default_stim_state%transmissivity

   ! Lebedev
   real(rk), pointer, public :: fdd => default_stim_state%fdd
!-----------------------------------------------------------------------

   contains

!-----------------------------------------------------------------------
   SUBROUTINE init_stim_variables(ice_model)

   integer, intent(in)     :: ice_model
!-------------------------------------------------------------------------

   END SUBROUTINE init_stim_variables

!-----------------------------------------------------------------------
   SUBROUTINE set_stim_state(state)
     !! Make `state` the current state: the module-level names point to its
     !! variables. `state` must be a target that outlives its use.

   type (type_stim_state), target, intent(inout) :: state
!-----------------------------------------------------------------------
   current_stim_state => state
   surface_ice_energy => state%surface_ice_energy
   bottom_ice_energy => state%bottom_ice_energy
   Tf => state%Tf
   Tice_surface => state%Tice_surface
   Tice => state%Tice
   Hfrazil => state%Hfrazil
   Hsnow => state%Hsnow
   Hice => state%Hice
   dHis => state%dHis
   dHib => state%dHib
   albedo_ice => state%albedo_ice
   attenuation_ice => state%attenuation_ice
   melt_rate => state%melt_rate
   T_melt => state%T_melt
   S_melt => state%S_melt
   ocean_ice_flux => state%ocean_ice_flux
   ocean_ice_heat_flux => state%ocean_ice_heat_flux
   ocean_ice_salt_flux => state%ocean_ice_salt_flux
   transmissivity => state%transmissivity
   fdd => state%fdd
   END SUBROUTINE set_stim_state

!-----------------------------------------------------------------------
   SUBROUTINE clean_stim_variables()
     !! Back to the initial state, so that a next simulation in the same
     !! process starts as the first did
!-----------------------------------------------------------------------
   default_stim_state = type_stim_state()
   call set_stim_state(default_stim_state)
   END SUBROUTINE clean_stim_variables

!-----------------------------------------------------------------------

   END MODULE stim_variables

!-----------------------------------------------------------------------
! Copyright (C) 2019 - Karsten Bolding (BB)                            !
!-----------------------------------------------------------------------
