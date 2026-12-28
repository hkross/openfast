module test_AD_RotorType

use testdrive, only: new_unittest, unittest_type, error_type, check
use AeroDyn, only: ResolveAeroProjMod
use AeroDyn_Types
use BEMT_Types, only: BEMMod_2D, BEMMod_3D

implicit none

private
public :: test_AD_RotorType_suite

contains

!> Collect all exported unit tests
subroutine test_AD_RotorType_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [new_unittest("test_ResolveAeroProjMod", test_ResolveAeroProjMod)]
end subroutine

subroutine test_ResolveAeroProjMod(error)
   type(error_type), allocatable, intent(out) :: error

   ! Axial-flow rotors follow BEM_Mod
   call check(error, ResolveAeroProjMod(RotorType_AxialFlow, BEMMod_2D, -1), APM_BEM_NoSweepPitchTwist); if (allocated(error)) return
   call check(error, ResolveAeroProjMod(RotorType_AxialFlow, BEMMod_3D, -1), APM_BEM_Polar);             if (allocated(error)) return
   call check(error, ResolveAeroProjMod(RotorType_AxialFlow, 0, -1), -1);                                if (allocated(error)) return

   ! Cross-flow and other rotors use the lifting line, whatever BEM_Mod is
   call check(error, ResolveAeroProjMod(RotorType_CrossFlow, BEMMod_2D, -1), APM_LiftingLine); if (allocated(error)) return
   call check(error, ResolveAeroProjMod(RotorType_Other,     BEMMod_3D, -1), APM_LiftingLine); if (allocated(error)) return

   ! An explicit request from the caller is kept
   call check(error, ResolveAeroProjMod(RotorType_AxialFlow, BEMMod_2D, APM_LiftingLine), APM_LiftingLine); if (allocated(error)) return
   call check(error, ResolveAeroProjMod(RotorType_CrossFlow, BEMMod_2D, APM_BEM_Polar), APM_BEM_Polar)
end subroutine

end module
