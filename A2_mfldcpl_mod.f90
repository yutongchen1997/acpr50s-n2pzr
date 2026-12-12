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
! qdot_flu_sld: a subroutine that controls the coupling calculation
! procedure of conjugate fluid-solid heat transfer
! ----------------------------------------------------------------------
  subroutine qdot_flu_sld()
    !======= Declarations =========
    implicit none
    !======= Internals ============

    ! qsos
    
  end subroutine qdot_flu_sld  

! ----------------------------------------------------------------------
! qdot_nkth: a subroutine that controls the coupling calculation 
! procedure of nuclear-kinetics and thermal-hydraulics
! ----------------------------------------------------------------------
  subroutine qdot_nkth()
    !======= Declarations =========
    implicit none
    !======= Internals ============

  end subroutine qdot_nkth

! ----------------------------------------------------------------------
! qw_cal: a subroutine that judges wall-to-fluid heat transfer mode and 
! calculates wall-to-fluid heat flux at 'coupling' thermal boundaries
! input  - thermal boundary object
! output - wall-to-fluid heat flux [W/m^2]
! ----------------------------------------------------------------------
  subroutine qw_cal(thbc, qw, htcmod)
    !======= Declarations =========
    implicit none
    !== input variables ==
    type(sldthbc), intent(in) :: thbc
    !== output variables ==
    real(c_double), intent(out) :: qw
    integer(c_int), intent(out) :: htcmod
    !== local variables ==
    real(c_double) :: re, pr, pf, tf, tw, dh, kf
    !======= Internals ============


  end subroutine qw_cal
  


end module mfldcpl_mod