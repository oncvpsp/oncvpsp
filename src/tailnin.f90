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
 subroutine tailnin(mch,ee,rr,mmax,rforce,nin)

! Finds the mesh point at which the bound-state solvers start their
! inward integration, beyond which the radial function is set to zero.
! The point is chosen so that the bound state has decayed to tail_tol of
! its amplitude at the turning point, but is never closer than the former
! 10*(classical turning point).  See doc/tail_cut.md.

!mch  matching mesh point (classical turning point) of the solver
!ee  bound-state energy, current estimate
!rr  log radial mesh
!mmax  size of log grid
!rforce  if beyond rr(mch+10), the inward integration starts at this
!        radius instead (lschvkbb uses this to cut a pseudo state at the
!        same radius as the all-electron state); pass 0.0d0 otherwise
!nin  output mesh point at which to start the inward integration

 implicit none
 integer, parameter :: dp=kind(1.0d0)

!Input variables
 integer :: mch,mmax
 real(dp) :: ee,rforce
 real(dp) :: rr(mmax)

!Output variables
 integer :: nin

!Local variables
 real(dp) :: rtp,rnin
 integer :: ii

! relative amplitude of the bound state at the cut
 real(dp), parameter :: tail_tol=1.0d-8
! minimum cut, log(10): the former rule nin=mch+2.3/al
 real(dp), parameter :: tail_floor=2.3d0

 rtp=rr(mch)

! former rule, kept as a minimum so deep states are unchanged
 rnin=rtp*exp(tail_floor)

! beyond the turning point a bound state decays as exp(-kappa*r),
! kappa=sqrt(2|ee|); go far enough for it to fall to tail_tol
 if(ee<0.0d0) then
   rnin=max(rnin, rtp+log(1.0d0/tail_tol)/sqrt(-2.0d0*ee))
 end if

! radius imposed by the caller (all-electron cut of the same state)
 if(rforce>rr(min(mch+10,mmax))) rnin=rforce

! first mesh point at or beyond rnin, leaving room for the 5-point start
 ii=mch
 do while(ii<mmax-4 .and. rr(ii)<rnin*(1.0d0-1.0d-12))
   ii=ii+1
 end do
 nin=min(ii,mmax-4)

 return
 end subroutine tailnin
