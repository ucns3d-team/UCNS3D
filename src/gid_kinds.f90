! Integer kind for global mesh identifiers.
! Global cell and vertex numbers, and global cell/vertex totals, use kind "gid".
! The width is chosen when the code is built:
!    make ...             gid is the default (32-bit) integer: meshes up to 2**31-1 cells and vertices
!    make ... BIGMESH=1   gid is 64-bit (-DBIGMESH): meshes beyond that size
! A normal build stops at start-up, with a message, if it is given a mesh that needs BIGMESH=1.
! Local (per-rank) indices, per-rank counts and MPI count/displacement arguments
! remain default 32-bit integers: do not compile with -i8.
! Every MPI message that carries values of kind "gid" must use datatype gid_mpi.
module gid_kinds
   use mpi
   use iso_fortran_env, only: int64
   implicit none
   private
   public :: gid, gid_mpi, gid_local, gid_is_wide, gid_from_file
#ifdef BIGMESH
   integer, parameter :: gid = int64
   integer, parameter :: gid_mpi = MPI_INTEGER8
   logical, parameter :: gid_is_wide = .true.
#else
   integer, parameter :: gid = kind(0)
   integer, parameter :: gid_mpi = MPI_INTEGER
   logical, parameter :: gid_is_wide = .false.
#endif
contains
   ! Checked narrowing of a gid value that must fit a default (per-rank) integer.
   integer function gid_local(value, what) result(narrow)
      implicit none
      integer(gid), intent(in) :: value
      character(len=*), intent(in) :: what
      integer :: ierr
      if (value > int(huge(0), gid) .or. value < -int(huge(0), gid)) then
         write(*, '(3A,I0)') 'Global-ID error: ', what, ' does not fit a 32-bit local integer: ', value
         call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
         error stop
      end if
      narrow = int(value)
   end function

   ! A global ID or count read from a file (always handled as 64-bit) converted to kind gid.
   integer(gid) function gid_from_file(value) result(id)
      implicit none
      integer(int64), intent(in) :: value
      integer :: ierr
      if (value > int(huge(0_gid), int64) .or. value < -int(huge(0_gid), int64)) then
         write(*, '(A,I0,A)') 'Global-ID error: the mesh holds the value ', value, &
            ', beyond 2^31-1: rebuild the code with BIGMESH=1 (make ... BIGMESH=1 clean all)'
         call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
         error stop
      end if
      id = int(value, gid)
   end function
end module gid_kinds
