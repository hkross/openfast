module test_AD_RotorType

use testdrive, only: new_unittest, unittest_type, error_type, check
use NWTC_Library
use AeroDyn, only: ResolveAeroProjMod, DiskAvgValues
use AeroDyn_IO, only: Calc_Chi0_CrossFlow, Calc_RefArea, Calc_MaxRadius
use AeroDyn_Types
use BEMT_Types, only: BEMMod_2D, BEMMod_3D

implicit none

private
public :: test_AD_RotorType_suite

contains

!> Collect all exported unit tests
subroutine test_AD_RotorType_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [new_unittest("test_ResolveAeroProjMod", test_ResolveAeroProjMod), &
                new_unittest("test_DiskAvgValues", test_DiskAvgValues), &
                new_unittest("test_Calc_Chi0_CrossFlow", test_Calc_Chi0_CrossFlow), &
                new_unittest("test_Calc_RefArea", test_Calc_RefArea), &
                new_unittest("test_Calc_MaxRadius_tilted", test_Calc_MaxRadius_tilted)]
end subroutine

!> Rotor with a horizontal rotation axis along global y and undeflected blade nodes at (axial, radius, azimuth)
subroutine SetRotor(RotorType, s, r, azimuth, p, u)
   integer(IntKi),         intent(in)  :: RotorType
   real(R8Ki),             intent(in)  :: s(:,:), r(:,:)  !< (node, blade)
   real(R8Ki),             intent(in)  :: azimuth(:)      !< (blade)
   type(RotParameterType), intent(out) :: p
   type(RotInputType),     intent(out) :: u
   real(R8Ki), parameter :: axis(3) = [0, 1, 0], e1(3) = [0, 0, 1], e2(3) = [1, 0, 0]
   real(R8Ki), parameter :: hub(3)  = [1, 2, 3]
   integer :: j, k

   p%RotorType = RotorType
   p%NumBlNds  = size(s,1)
   p%NumBlades = size(s,2)
   allocate(u%HubMotion%Position(3,1), u%HubMotion%RefOrientation(3,3,1), u%HubMotion%Orientation(3,3,1))
   u%HubMotion%Position(:,1)          = real(hub, ReKi)
   u%HubMotion%RefOrientation(1,:,1)  = axis
   u%HubMotion%RefOrientation(2,:,1)  = e1
   u%HubMotion%RefOrientation(3,:,1)  = e2
   u%HubMotion%Orientation            = u%HubMotion%RefOrientation
   allocate(u%BladeMotion(p%NumBlades))
   do k=1,p%NumBlades
      allocate(u%BladeMotion(k)%Position(3,p%NumBlNds))
      do j=1,p%NumBlNds
         u%BladeMotion(k)%Position(:,j) = real(hub + s(j,k)*axis + r(j,k)*(cos(azimuth(k))*e1 + sin(azimuth(k))*e2), ReKi)
      end do
   end do
end subroutine

subroutine test_Calc_RefArea(error)
   type(error_type), allocatable, intent(out) :: error
   type(RotParameterType) :: p
   type(RotInputType)     :: u
   integer, parameter     :: N = 101
   real(R8Ki), parameter  :: R = 2.0_R8Ki, H = 3.0_R8Ki
   real(R8Ki)             :: s(2,4), rad(2,4), sCurve(N,2), rCurve(N,2)
   real(ReKi), parameter  :: Tol = 1.0e-4_ReKi
   integer :: j

   ! Two overlapping straight blades (count once), a strut (no area), and a smaller blade beyond a gap
   s(:,1) = [-H/2, H/2];  rad(:,1) = R
   s(:,2) = [-H/2, H/2];  rad(:,2) = R
   s(:,3) = [ H/2, H/2];  rad(:,3) = [0.0_R8Ki, R]
   s(:,4) = [  H,  H+1];  rad(:,4) = 0.5_R8Ki
   call SetRotor(RotorType_CrossFlow, s, rad, [0.0_R8Ki, 3.0_R8Ki, 1.0_R8Ki, 2.0_R8Ki], p, u)
   call check(error, Calc_RefArea(p, u, real(R, ReKi)), real(2*R*H + 2*0.5_R8Ki*1.0_R8Ki, ReKi), thr=Tol); if (allocated(error)) return

   ! Curved blades, r = R (1 - (2s/H)^2), have a frontal area of 4 R H / 3
   do j=1,N
      sCurve(j,:) = -H/2 + H*(j-1)/(N-1)
      rCurve(j,:) = R*(1.0_R8Ki - (2*sCurve(j,:)/H)**2)
   end do
   call SetRotor(RotorType_CrossFlow, sCurve, rCurve, [0.0_R8Ki, 2.0_R8Ki], p, u)
   call check(error, Calc_RefArea(p, u, real(R, ReKi)), real(4*R*H/3, ReKi), thr=1.0e-3_ReKi); if (allocated(error)) return

   ! Other rotor types: disk for axial-flow, undefined for other
   p%RotorType = RotorType_AxialFlow
   call check(error, Calc_RefArea(p, u, real(R, ReKi)), real(acos(-1.0_R8Ki)*R**2, ReKi), thr=Tol); if (allocated(error)) return
   p%RotorType = RotorType_Other
   call check(error, Calc_RefArea(p, u, real(R, ReKi)), 0.0_ReKi, thr=Tol)
end subroutine

!> A tilted platform must not change the radius of a cross-flow rotor
subroutine test_Calc_MaxRadius_tilted(error)
   type(error_type), allocatable, intent(out) :: error
   type(RotParameterType) :: p
   type(RotInputType)     :: u
   real(R8Ki)             :: s(2,1), rad(2,1), tilt(3,3)

   s(:,1) = [-5.0_R8Ki, 5.0_R8Ki];  rad(:,1) = 1.0_R8Ki
   call SetRotor(RotorType_CrossFlow, s, rad, [0.0_R8Ki], p, u)
   tilt = reshape([1.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki,   0.0_R8Ki, cos(0.3_R8Ki), -sin(0.3_R8Ki),   0.0_R8Ki, sin(0.3_R8Ki), cos(0.3_R8Ki)], [3,3])
   u%HubMotion%Orientation(:,:,1) = matmul(u%HubMotion%RefOrientation(:,:,1), tilt)

   call check(error, Calc_MaxRadius(p, u), 1.0_ReKi, thr=1.0e-5_ReKi)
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

!> One-bladed rotor, so that the blade velocity due to spin doesn't cancel in the disk average
subroutine test_DiskAvgValues(error)
   type(error_type), allocatable, intent(out) :: error
   real(R8Ki) :: AxisVertical(3,3), AxisHorizontal(3,3)

   ! rows are the hub x (rotation axis), y and z axes in global coordinates
   AxisVertical   = reshape([0, 1, 0,   0, 0, 1,   1, 0, 0], [3,3])
   AxisHorizontal = reshape([0, 0, 1,   1, 0, 0,   0, 1, 0], [3,3])

   ! Inflow (3,0,4) and platform velocity (0.2,0.1,0) give a relative inflow of (2.8,-0.1,4)
   call CheckDiskAvg(error, RotorType_CrossFlow, AxisVertical,   sqrt(2.8_ReKi**2 + 0.1_ReKi**2)); if (allocated(error)) return
   call CheckDiskAvg(error, RotorType_CrossFlow, AxisHorizontal, sqrt(2.8_ReKi**2 + 4.0_ReKi**2)); if (allocated(error)) return
   call CheckDiskAvg(error, RotorType_Other,     AxisVertical,   0.0_ReKi)
end subroutine

subroutine CheckDiskAvg(error, RotorType, HubOrientation, ExpectedSpeed)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), intent(in) :: RotorType
   real(R8Ki),     intent(in) :: HubOrientation(3,3)
   real(ReKi),     intent(in) :: ExpectedSpeed

   type(RotParameterType) :: p
   type(RotInputType)     :: u
   type(RotInflowType)    :: RotInflow
   type(RotMiscVarType)   :: m
   real(R8Ki) :: x_hat(3), y_hat(3), z_hat(3), Azimuth(1), axis(3), r(3)
   real(ReKi), parameter :: Wind(3)     = [3.0_ReKi, 0.0_ReKi, 4.0_ReKi]
   real(ReKi), parameter :: Platform(3) = [0.2_ReKi, 0.1_ReKi, 0.0_ReKi]
   real(ReKi), parameter :: Tol = 1.0e-5_ReKi
   integer :: j

   p%RotorType = RotorType
   p%NumBlades = 1
   p%NumBlNds  = 2
   p%RotDir    = 1
   axis = HubOrientation(1,:)

   allocate(u%HubMotion%Position(3,1), u%HubMotion%TranslationDisp(3,1), u%HubMotion%RotationVel(3,1), u%HubMotion%Orientation(3,3,1))
   allocate(u%BladeMotion(1), u%BladeRootMotion(1), RotInflow%Blade(1))
   allocate(u%BladeMotion(1)%Position(3,2), u%BladeMotion(1)%TranslationDisp(3,2), u%BladeMotion(1)%TranslationVel(3,2))
   allocate(u%BladeRootMotion(1)%Orientation(3,3,1))
   allocate(RotInflow%Blade(1)%InflowVel(3,2), m%DisturbedInflow(3,2,1))

   u%HubMotion%Position(:,1)          = [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]
   u%HubMotion%TranslationDisp        = 0.0_R8Ki
   u%HubMotion%RotationVel(:,1)       = real(5.0_R8Ki * axis, ReKi)
   u%HubMotion%Orientation(:,:,1)     = HubOrientation
   u%BladeRootMotion(1)%Orientation(:,:,1) = HubOrientation
   do j=1,2
      r = 0.5_R8Ki * HubOrientation(2,:) + (0.2_R8Ki * j - 0.3_R8Ki) * axis
      u%BladeMotion(1)%Position(:,j)        = u%HubMotion%Position(:,1) + real(r, ReKi)
      u%BladeMotion(1)%TranslationDisp(:,j) = 0.0_R8Ki
      u%BladeMotion(1)%TranslationVel(:,j)  = real(cross_product(5.0_R8Ki * axis, r), ReKi) + Platform
      RotInflow%Blade(1)%InflowVel(:,j)     = Wind
      m%DisturbedInflow(:,j,1)              = Wind
   end do

   call DiskAvgValues(p, u, RotInflow, m, x_hat, y_hat, z_hat, Azimuth)

   call check(error, m%V_dot_x, ExpectedSpeed, thr=Tol); if (allocated(error)) return
   ! the disk axes are unit vectors, perpendicular to the rotation axis and to each other
   call check(error, real(TwoNorm(y_hat),        ReKi), 1.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(TwoNorm(z_hat),        ReKi), 1.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(y_hat, x_hat), ReKi), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(z_hat, x_hat), ReKi), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(y_hat, z_hat), ReKi), 0.0_ReKi, thr=Tol)
end subroutine

subroutine test_Calc_Chi0_CrossFlow(error)
   type(error_type), allocatable, intent(out) :: error
   real(R8Ki), parameter :: axis(3) = [0.0_R8Ki, 0.0_R8Ki, 1.0_R8Ki]
   real(ReKi), parameter :: Tol = 1.0e-5_ReKi
   real(ReKi) :: angle

   angle = asin(0.8_ReKi)
   call check(error, Calc_Chi0_CrossFlow([3.0_ReKi, 0.0_ReKi,  4.0_ReKi], axis),  angle,   thr=Tol); if (allocated(error)) return
   call check(error, Calc_Chi0_CrossFlow([3.0_ReKi, 0.0_ReKi, -4.0_ReKi], axis), -angle,   thr=Tol); if (allocated(error)) return
   call check(error, Calc_Chi0_CrossFlow([3.0_ReKi, 0.0_ReKi,  0.0_ReKi], axis), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, Calc_Chi0_CrossFlow([0.0_ReKi, 0.0_ReKi,  0.0_ReKi], axis), 0.0_ReKi, thr=Tol)
end subroutine

end module
