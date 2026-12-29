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
                new_unittest("test_CrossFlowAzimuth", test_CrossFlowAzimuth), &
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

!> Rotate the reference geometry about the global x axis through the hub
subroutine TiltRotor(u, angle)
   type(RotInputType), intent(inout) :: u
   real(R8Ki),         intent(in)    :: angle
   real(R8Ki) :: Q(3,3), hub(3)
   integer :: j, k

   Q = reshape([1.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki,   0.0_R8Ki, cos(angle), sin(angle),   0.0_R8Ki, -sin(angle), cos(angle)], [3,3])
   hub = u%HubMotion%Position(:,1)
   u%HubMotion%RefOrientation(:,:,1) = matmul(u%HubMotion%RefOrientation(:,:,1), transpose(Q))
   do k=1,size(u%BladeMotion)
      do j=1,size(u%BladeMotion(k)%Position,2)
         u%BladeMotion(k)%Position(:,j) = real(hub + matmul(Q, u%BladeMotion(k)%Position(:,j) - hub), ReKi)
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

   ! A flat rotor on a tilted axis has exactly no area: round-off along the axis must not count
   s(:,:) = 0.0_R8Ki;  rad(1,:) = 0.3_R8Ki;  rad(2,:) = R
   call SetRotor(RotorType_CrossFlow, s, rad, [0.1_R8Ki, 1.7_R8Ki, 3.3_R8Ki, 4.9_R8Ki], p, u)
   call TiltRotor(u, 0.37_R8Ki)
   call check(error, Calc_RefArea(p, u, real(R, ReKi)) <= 0.0_ReKi, "flat rotor has a non-zero area"); if (allocated(error)) return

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
   integer, parameter :: RotorTypes(3) = [RotorType_AxialFlow, RotorType_CrossFlow, RotorType_Other]
   integer, parameter :: BEM_Mods(2)   = [BEMMod_2D, BEMMod_3D]
   integer, parameter :: Requests(3)   = [APM_BEM_NoSweepPitchTwist, APM_BEM_Polar, APM_LiftingLine]
   ! rows: RotorType, columns: BEM_Mod
   integer, parameter :: Automatic(3,2) = reshape([APM_BEM_NoSweepPitchTwist, APM_LiftingLine, APM_LiftingLine,  &
                                                   APM_BEM_Polar,             APM_LiftingLine, APM_LiftingLine], [3,2])
   integer :: i, j, k

   do i=1,3
      do j=1,2
         call check(error, ResolveAeroProjMod(RotorTypes(i), BEM_Mods(j), -1), Automatic(i,j)); if (allocated(error)) return
         ! An explicit request from the caller is kept (invalid combinations are rejected later)
         do k=1,3
            call check(error, ResolveAeroProjMod(RotorTypes(i), BEM_Mods(j), Requests(k)), Requests(k)); if (allocated(error)) return
         end do
      end do
   end do
   ! An unknown BEM_Mod is left unresolved for input validation to report
   call check(error, ResolveAeroProjMod(RotorType_AxialFlow, 0, -1), -1)
end subroutine

!> One and three blade rotors; with one blade, the velocity due to spin doesn't cancel in the disk average
subroutine test_DiskAvgValues(error)
   type(error_type), allocatable, intent(out) :: error
   real(R8Ki) :: AxisVertical(3,3), AxisHorizontal(3,3)
   integer    :: nB

   ! rows are the hub x (rotation axis), y and z axes in global coordinates
   AxisVertical   = reshape([0, 1, 0,   0, 0, 1,   1, 0, 0], [3,3])
   AxisHorizontal = reshape([0, 0, 1,   1, 0, 0,   0, 1, 0], [3,3])

   ! Inflow (3,0,4) and platform velocity (0.2,0.1,0) give a relative inflow of (2.8,-0.1,4)
   ! Cross-flow: the same speed with one, two or three blades
   do nB=1,3
      call CheckDiskAvg(error, RotorType_CrossFlow, nB, AxisVertical,   sqrt(2.8_ReKi**2 + 0.1_ReKi**2)); if (allocated(error)) return
      call CheckDiskAvg(error, RotorType_CrossFlow, nB, AxisHorizontal, sqrt(2.8_ReKi**2 + 4.0_ReKi**2)); if (allocated(error)) return
   end do
   ! Axial-flow: the component along the axis
   call CheckDiskAvg(error, RotorType_AxialFlow, 1, AxisVertical,    4.0_ReKi); if (allocated(error)) return
   call CheckDiskAvg(error, RotorType_AxialFlow, 3, AxisHorizontal, -0.1_ReKi); if (allocated(error)) return
   call CheckDiskAvg(error, RotorType_Other,     1, AxisVertical,    0.0_ReKi)
end subroutine

subroutine CheckDiskAvg(error, RotorType, NumBlades, HubOrientation, ExpectedSpeed)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), intent(in) :: RotorType
   integer,        intent(in) :: NumBlades       !< evenly spaced about the axis
   real(R8Ki),     intent(in) :: HubOrientation(3,3)
   real(ReKi),     intent(in) :: ExpectedSpeed

   type(RotParameterType) :: p
   type(RotInputType)     :: u
   type(RotInflowType)    :: RotInflow
   type(RotMiscVarType)   :: m
   real(R8Ki) :: x_hat(3), y_hat(3), z_hat(3), axis(3), r(3), psi
   real(R8Ki) :: Azimuth(NumBlades)
   real(ReKi), parameter :: Wind(3)     = [3.0_ReKi, 0.0_ReKi, 4.0_ReKi]
   real(ReKi), parameter :: Platform(3) = [0.2_ReKi, 0.1_ReKi, 0.0_ReKi]
   real(ReKi), parameter :: Tol = 1.0e-5_ReKi
   integer :: j, k

   p%RotorType = RotorType
   p%NumBlades = NumBlades
   p%NumBlNds  = 2
   p%RotDir    = 1
   axis = HubOrientation(1,:)

   allocate(u%HubMotion%Position(3,1), u%HubMotion%TranslationDisp(3,1), u%HubMotion%RotationVel(3,1), u%HubMotion%Orientation(3,3,1))
   allocate(u%BladeMotion(NumBlades), u%BladeRootMotion(NumBlades), RotInflow%Blade(NumBlades))
   allocate(m%DisturbedInflow(3,2,NumBlades))

   u%HubMotion%Position(:,1)          = [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]
   u%HubMotion%TranslationDisp        = 0.0_R8Ki
   u%HubMotion%RotationVel(:,1)       = real(5.0_R8Ki * axis, ReKi)
   u%HubMotion%Orientation(:,:,1)     = HubOrientation
   do k=1,NumBlades
      allocate(u%BladeMotion(k)%Position(3,2), u%BladeMotion(k)%TranslationDisp(3,2), u%BladeMotion(k)%TranslationVel(3,2))
      allocate(u%BladeRootMotion(k)%Orientation(3,3,1), RotInflow%Blade(k)%InflowVel(3,2))
      u%BladeRootMotion(k)%Orientation(:,:,1) = HubOrientation
      psi = 2.0_R8Ki * acos(-1.0_R8Ki) * (k-1) / NumBlades
      do j=1,2
         r = 0.5_R8Ki * (cos(psi)*HubOrientation(2,:) + sin(psi)*HubOrientation(3,:)) + (0.2_R8Ki * j - 0.3_R8Ki) * axis
         u%BladeMotion(k)%Position(:,j)        = u%HubMotion%Position(:,1) + real(r, ReKi)
         u%BladeMotion(k)%TranslationDisp(:,j) = 0.0_R8Ki
         u%BladeMotion(k)%TranslationVel(:,j)  = real(cross_product(5.0_R8Ki * axis, r), ReKi) + Platform
         RotInflow%Blade(k)%InflowVel(:,j)     = Wind
         m%DisturbedInflow(:,j,k)              = Wind
      end do
   end do

   call DiskAvgValues(p, u, RotInflow, m, x_hat, y_hat, z_hat, Azimuth)

   call check(error, m%V_dot_x, ExpectedSpeed, thr=Tol); if (allocated(error)) return
   ! x_hat is the rotation axis; the other disk axes are unit vectors, perpendicular to it and to each other
   call check(error, real(maxval(abs(x_hat - axis)), ReKi), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(TwoNorm(y_hat),        ReKi), 1.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(TwoNorm(z_hat),        ReKi), 1.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(y_hat, x_hat), ReKi), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(z_hat, x_hat), ReKi), 0.0_ReKi, thr=Tol); if (allocated(error)) return
   call check(error, real(dot_product(y_hat, z_hat), ReKi), 0.0_ReKi, thr=Tol)
end subroutine

!> Cross-flow azimuth is found from the mid-span position: 0 where the blade moves into the flow, 90 deg furthest upstream.
!! Checked for a straight blade parallel to the axis and a curved blade whose ends are on the axis.
subroutine test_CrossFlowAzimuth(error)
   type(error_type), allocatable, intent(out) :: error
   ! vertical rotation axis (hub x = global z) and wind along global x, so these are 0, 90, 180 and 270 deg
   real(R8Ki), parameter :: Directions(3,4) = reshape([ 0, 1, 0,   -1, 0, 0,   0, -1, 0,   1, 0, 0], [3,4])
   real(R8Ki), parameter :: Height(3) = [-0.5_R8Ki, 0.0_R8Ki, 0.5_R8Ki]
   real(R8Ki), parameter :: Straight(3) = [0.5_R8Ki, 0.5_R8Ki, 0.5_R8Ki]
   real(R8Ki), parameter :: Curved(3)   = [0.0_R8Ki, 0.5_R8Ki, 0.0_R8Ki]
   integer :: i

   do i=1,4
      call CheckAzimuth(error, Directions(:,i), Straight, Height, 90.0_R8Ki*(i-1)); if (allocated(error)) return
      call CheckAzimuth(error, Directions(:,i), Curved,   Height, 90.0_R8Ki*(i-1)); if (allocated(error)) return
   end do
end subroutine

subroutine CheckAzimuth(error, Direction, Radius, Height, ExpectedDeg)
   type(error_type), allocatable, intent(out) :: error
   real(R8Ki), intent(in) :: Direction(3), Radius(3), Height(3), ExpectedDeg

   type(RotParameterType) :: p
   type(RotInputType)     :: u
   type(RotInflowType)    :: RotInflow
   type(RotMiscVarType)   :: m
   real(R8Ki) :: x_hat(3), y_hat(3), z_hat(3), Azimuth(1), diff
   integer :: j

   p%RotorType = RotorType_CrossFlow
   p%NumBlades = 1
   p%NumBlNds  = 3
   p%RotDir    = 1
   allocate(u%HubMotion%Position(3,1), u%HubMotion%TranslationDisp(3,1), u%HubMotion%RotationVel(3,1), u%HubMotion%Orientation(3,3,1))
   allocate(u%BladeMotion(1), u%BladeRootMotion(1), RotInflow%Blade(1))
   allocate(u%BladeMotion(1)%Position(3,3), u%BladeMotion(1)%TranslationDisp(3,3), u%BladeMotion(1)%TranslationVel(3,3))
   allocate(RotInflow%Blade(1)%InflowVel(3,3), m%DisturbedInflow(3,3,1))

   u%HubMotion%Position          = 0.0_ReKi
   u%HubMotion%TranslationDisp   = 0.0_R8Ki
   u%HubMotion%RotationVel       = 0.0_ReKi
   u%HubMotion%Orientation(:,:,1) = reshape([0, 1, 0,   0, 0, 1,   1, 0, 0], [3,3])
   do j=1,3
      u%BladeMotion(1)%Position(:,j)        = real(Radius(j)*Direction + Height(j)*[0, 0, 1], ReKi)
      u%BladeMotion(1)%TranslationDisp(:,j) = 0.0_R8Ki
      u%BladeMotion(1)%TranslationVel(:,j)  = 0.0_ReKi
      RotInflow%Blade(1)%InflowVel(:,j)     = [1.0_ReKi, 0.0_ReKi, 0.0_ReKi]
      m%DisturbedInflow(:,j,1)              = [1.0_ReKi, 0.0_ReKi, 0.0_ReKi]
   end do

   call DiskAvgValues(p, u, RotInflow, m, x_hat, y_hat, z_hat, Azimuth)

   ! difference wrapped to (-180, 180] degrees
   diff = Azimuth(1) - ExpectedDeg * acos(-1.0_R8Ki) / 180.0_R8Ki
   diff = atan2(sin(diff), cos(diff))
   call check(error, real(diff, ReKi), 0.0_ReKi, thr=1.0e-5_ReKi)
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
