!
! This file is part of ONCVPSP.
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! Where the bound-state radial solvers start their inward integration
! (the "practical infinity" beyond which the orbital is set to zero).
!
! Previously every solver used nin = mch + 2.3/al, i.e. ten times the
! classical turning point r_t.  For shallow, compact states (e.g. the 3d
! of Cu in a 3d10 4s1 reference) the orbital has not decayed there, and
! the all-electron and pseudo solvers cut the same state at different
! radii (the pseudo turning point lies beyond the projector radius).  The
! resulting AE/pseudo valence-density mismatch is unscreened into V_loc:
! it shows up as a step in r*V_loc + Z beyond the AE cut and as a small
! Hartree-like error in V_loc everywhere inside.
!
! Now:
!   r_nin = max( r_t * exp(tail_floor),  r_t + ln(1/tail_tol)/kappa ),
!   kappa = sqrt(2|E|),
! capped at the mesh end, so the amplitude has decayed to ~tail_tol
! whatever sets the turning point.  tail_floor = 2.3 keeps the old 10x r_t
! as a minimum, so deep states are unchanged.
!
! In addition, when the valence densities used for unscreening are built,
! the driver records the radius where the AE solver zeroed each state
! (rnin_force) and the pseudo solver (lschvkbb) starts its inward
! integration at the same radius, so AE and pseudo valence densities are
! truncated identically.
!
! Environment variables (for testing only):
!   ONCV_TAIL_TOL         default 1e-8
!   ONCV_TAIL_FLOOR       default 2.3 (= old 10x turning point)
!   ONCV_TAIL_CONSISTENT  default 1; 0 disables the forced pseudo radius
!
 module tailcut_m
  implicit none
  private
  integer, parameter :: dp=kind(1.0d0)

  real(dp), public :: rnin_force=-1.0d0
  real(dp) :: tail_tol=1.0d-8, tail_floor=2.3d0
  logical :: tail_consistent=.true.
  logical :: initialized=.false.

  public :: tail_nin, tail_last_nonzero

 contains

  subroutine tail_init()
   character(len=64) :: s
   integer :: n, st
   if(initialized) return
   initialized=.true.
   call get_environment_variable('ONCV_TAIL_TOL',s,n,st)
   if(st==0 .and. n>0) read(s,*) tail_tol
   call get_environment_variable('ONCV_TAIL_FLOOR',s,n,st)
   if(st==0 .and. n>0) read(s,*) tail_floor
   call get_environment_variable('ONCV_TAIL_CONSISTENT',s,n,st)
   if(st==0 .and. n>0) tail_consistent=(s(1:1)/='0')
  end subroutine tail_init

! mesh index at which to start the inward integration
! mch       classical turning point index
! ee        energy (Ha)
! use_force .true. only in the pseudo solver (lschvkbb)
  integer function tail_nin(mch,ee,rr,mmax,use_force)
   integer, intent(in) :: mch,mmax
   real(dp), intent(in) :: ee,rr(mmax)
   logical, intent(in) :: use_force
   real(dp) :: rt,rnin
   integer :: ii

   call tail_init()
   rt=rr(mch)
   rnin=rt*exp(tail_floor)
   if(ee<0.0d0) rnin=max(rnin, rt+log(1.0d0/tail_tol)/sqrt(-2.0d0*ee))
   if(use_force .and. tail_consistent .and. &
&     rnin_force>rr(min(mch+10,mmax))) rnin=rnin_force
   ii=mch
   do while(ii<mmax-4 .and. rr(ii)<rnin*(1.0d0-1.0d-12))
     ii=ii+1
   end do
   tail_nin=min(ii,mmax-4)
  end function tail_nin

! radius of the last nonzero point of a radial function (-1 if all zero)
  real(dp) function tail_last_nonzero(uu,rr,mmax)
   integer, intent(in) :: mmax
   real(dp), intent(in) :: uu(mmax),rr(mmax)
   integer :: jj
   tail_last_nonzero=-1.0d0
   do jj=mmax,1,-1
     if(uu(jj)/=0.0d0) then
       tail_last_nonzero=rr(jj)
       return
     end if
   end do
  end function tail_last_nonzero

 end module tailcut_m
