program ugrid_translate
!> AFLR3 binary UGRID -> native UCNS3D GRID.cel / GRID.vrt / GRID.bnd (binary).
!>
!> build (from this folder):
!>    gfortran -O2 ../../src/ugrid_stream.f90 UGRID2NAT.f90 -o ugrid2nat
!>    ifort    -O2 ../../src/ugrid_stream.f90 UGRID2NAT.f90 -o ugrid2nat
!> no -r8 / -i4 option is needed.
!>
!> run:
!>    ./ugrid2nat                        reads grid.ugrid and grid.mapbc
!>    ./ugrid2nat mesh.lb8.ugrid         reads mesh.mapbc if it exists, otherwise grid.mapbc
!>    ./ugrid2nat mesh.b8.ugrid my.mapbc
!>    ./ugrid2nat ... --ids 8            force 8-byte IDs in the native files (automatic above 2^31-1)
!>
!> byte order, integer width and real width of the UGRID file are detected automatically.
!> the mesh is converted in small blocks, so memory use does not grow with the mesh size.
   use ugrid_stream, only: ugrid_to_native
   implicit none
   character(len=1024) :: arg, ugrid_file, mapbc_file
   integer :: i, nargs, id_bytes, positional, ios, dot
   logical :: there

   ugrid_file = 'grid.ugrid'
   mapbc_file = ''
   id_bytes = 0
   positional = 0
   nargs = command_argument_count()
   i = 1
   do while (i <= nargs)
      call get_command_argument(i, arg)
      if (arg == '--ids') then
         i = i + 1
         call get_command_argument(i, arg)
         read (arg, *, iostat=ios) id_bytes
         if (ios /= 0 .or. (id_bytes /= 4 .and. id_bytes /= 8)) stop 'usage: ugrid2nat [file.ugrid] [file.mapbc] [--ids 4|8]'
      else if (arg == '-h' .or. arg == '--help') then
         print '(a)', 'usage: ugrid2nat [file.ugrid] [file.mapbc] [--ids 4|8]'
         stop
      else
         positional = positional + 1
         if (positional == 1) ugrid_file = arg
         if (positional == 2) mapbc_file = arg
      end if
      i = i + 1
   end do

   if (mapbc_file == '') then
      ! mesh.b8.ugrid -> mesh.mapbc ; fall back to grid.mapbc
      mapbc_file = ugrid_file
      dot = index(mapbc_file, '.ugrid', back=.true.)
      if (dot > 0) mapbc_file = mapbc_file(1:dot - 1)
      dot = index(mapbc_file, '.', back=.true.)
      if (dot > 0) then
         select case (trim(mapbc_file(dot + 1:)))
         case ('b8', 'lb8', 'b8l', 'lb8l', 'b4', 'lb4', 'b4l', 'lb4l')
            mapbc_file = mapbc_file(1:dot - 1)
         end select
      end if
      mapbc_file = trim(mapbc_file)//'.mapbc'
      inquire (file=mapbc_file, exist=there)
      if (.not. there) mapbc_file = 'grid.mapbc'
   end if

   call ugrid_to_native(trim(ugrid_file), trim(mapbc_file), id_bytes)
end program ugrid_translate
