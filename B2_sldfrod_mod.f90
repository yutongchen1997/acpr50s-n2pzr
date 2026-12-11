! ------------------------------------------------------------------
! Programmer(s): Yutong. Chen @ CGN::CNPRI::SRD::HX
! ------------------------------------------------------------------
! 
! This module defines type :: sldfrod (fuel rod)
! 
! ------------------------------------------------------------------
module sldfrod_mod
  !======= Inclusions =========
  use corrsub_mod
  use fuel_mod
  use ggap_mod
  use clad_mod
  !======= Declarations =========
  implicit none

  type :: sldfrod
    !=== Member Variables ===
    ! required input parameters ------------------------------------
    ! id string of fuel rod, fuel pellet, gas gap, cladding 
    character(len=20) :: id, id_f, id_g, id_c
    ! id string of coupling fluid pipe component
    character(len=20) :: id_pipe
    ! coupling fluid pipe node, multiplier (fuel rod number)
    integer(c_int) :: nz, mltpl
    ! fuel pellet
    type(fuel) :: fuel
    ! gasgap
    type(ggap) :: ggap
    ! cladding
    type(clad) :: clad
  contains
    !=== Member Procedures ===
    procedure :: init_sldfrod
    procedure :: calc_res_sldfrod

  end type sldfrod

contains
  subroutine init_sldfrod(self)
    !======= Declarations =========
    implicit none
    !=== I/0 variables ===
    class(sldfrod), intent(inout) :: self

  end subroutine init_sldfrod

  subroutine calc_res_sldfrod(self)
    !======= Declarations =========
    implicit none
    !=== I/0 variables ===
    class(sldfrod), intent(inout) :: self
    
  end subroutine calc_res_sldfrod


end module sldfrod_mod