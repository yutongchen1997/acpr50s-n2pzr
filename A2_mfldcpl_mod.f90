! ------------------------------------------------------------------
! Programmer(s): Yutong. Chen @ CGN::CNPRI::SRD::HX
! ------------------------------------------------------------------
! 
! This module defining subroutines that calculate multi-field
! coupling effects.
! 
! ------------------------------------------------------------------
module mfldcpl_mod
  !======= Inclusions ===========
  use sysdomn_mod

  !======= Declarations =========
  implicit none

contains
! ----------------------------------------------------------------------
! mfldcpl_cal: a subroutine that serves as the driver program that 
! controls multi-field coupling calculation
! ----------------------------------------------------------------------
  subroutine mfldcpl_cal()
    !======= Declarations =========
    implicit none
    !======= Internals ============



  end subroutine mfldcpl_cal

! ----------------------------------------------------------------------
! qflux_w_to_f: a subroutine that calculates conjugate wall-to-fluid
! convective heat flux
! ----------------------------------------------------------------------
  subroutine qflux_w_to_f()
    !======= Declarations =========
    implicit none
    !======= Internals ============

    
  end subroutine qflux_w_to_f
  
  ! ----------------------------------------------------------------------
! qw_cal: a subroutine to calculate wall-to-fluid heat flux
! input  - flow field information
! output - wall heat flux [W/m^2], heat transfer mode
! ----------------------------------------------------------------------
  subroutine qw_cal(mat_f, inp, qw, htcmod)
    !======= Declarations =========
    implicit none
    !== input variables ==
    character(len=20), intent(in) :: mat_f
    real(c_double)   , intent(in) :: inp(:)
    !== output variables ==
    real(c_double), intent(out):: qw
    integer(c_int), intent(out):: htcmod
    !== local variables ==

    !======= Internals ============


  end subroutine qw_cal
  
  
end module mfldcpl_mod