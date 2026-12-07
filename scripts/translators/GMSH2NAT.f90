program gmsh_translate
!> Gmsh .msh (format 2.2 or 4.1, ASCII or binary, 2D or 3D) -> native UCNS3D GRID.cel / GRID.vrt / GRID.bnd.
!>
!> build (from this folder):
!>    gfortran -O2 ../../src/gmsh_reader.f90 GMSH2NAT.f90 -o gmsh2nat
!> run:
!>    ./gmsh2nat mesh.msh          (default: grid.msh)
!>
!> boundary conditions are taken from the names of the physical groups, which must start with
!> inflow, inlet, outflow, outlet, symmetry, slip, wall, periodic or farfield.
   use gmsh_reader, only: gmsh_to_native, is_gmsh_file
   implicit none
   character(len=1024) :: msh_file
   msh_file = 'grid.msh'
   if (command_argument_count() >= 1) call get_command_argument(1, msh_file)
   if (msh_file == '-h' .or. msh_file == '--help') then
      print '(a)', 'usage: gmsh2nat [mesh.msh]'
      stop
   end if
   if (.not. is_gmsh_file(trim(msh_file))) then
      print '(a)', 'gmsh2nat: '//trim(msh_file)//' is missing or is not a Gmsh file (it must start with $MeshFormat)'
      error stop 1
   end if
   call gmsh_to_native(trim(msh_file))
end program gmsh_translate
