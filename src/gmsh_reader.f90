module gmsh_reader
!> @brief
!> translator from Gmsh .msh files to the native binary GRID.cel / GRID.vrt / GRID.bnd.
!>
!> accepted: MSH format 2.2 and 4.1, ASCII or binary, 2D or 3D, first-order elements
!> (lines, triangles, quadrilaterals, tetrahedra, hexahedra, prisms, pyramids).
!> the dimension is detected from the elements: 3D if the file holds volume elements.
!>
!> boundary conditions come from the names of the physical groups (Physical Curve in 2D,
!> Physical Surface in 3D). the name must start with one of (case-insensitive):
!>    inflow, inlet -> 1    outflow, outlet -> 2    symmetry, slip -> 3
!>    wall -> 4             periodic -> 5           farfield -> 6
!> every cell must belong to a physical group as well (Gmsh only saves elements of physical
!> groups as soon as one is defined).
!>
!> the result is the same as Tutorials/tools/gmsh2ucns3d.py: cells with positive area/volume,
!> only the vertices used by cells, periodic vertex pairs made to coincide exactly.
!> unlike the UGRID translator the mesh is held in memory (Gmsh numbers and orders its
!> entities freely), which limits it to meshes below 2^31-1 cells and vertices.
   use iso_fortran_env, only: int8, int32, int64, real64, error_unit
   implicit none
   private
   public :: gmsh_to_native, is_gmsh_file

   integer, parameter :: buffer_bytes = 1048576, line_length = 4096
   integer, parameter :: chunk_records = 65536
   ! nodes per Gmsh element type (first-order types only; 15 is a point)
   integer, parameter :: nodes_of_type(15) = [2, 3, 4, 4, 8, 6, 5, 0, 0, 0, 0, 0, 0, 0, 1]

   ! buffered reader shared by the text and binary parts of a file
   integer :: unit_in
   integer(int64) :: file_pos, file_size, buffer_start
   integer :: buffer_fill
   character(len=buffer_bytes), allocatable :: buffer

contains

   logical function is_gmsh_file(name)
      implicit none
      character(len=*), intent(in) :: name
      character(len=11) :: head
      integer :: u, ios
      is_gmsh_file = .false.
      open (newunit=u, file=name, form='unformatted', access='stream', status='old', action='read', iostat=ios)
      if (ios /= 0) return
      head = ''
      read (u, iostat=ios) head
      close (u)
      is_gmsh_file = ios == 0 .and. head == '$MeshFormat'
   end function is_gmsh_file

   subroutine fail(message)
      implicit none
      character(len=*), intent(in) :: message
      write (error_unit, '(2a)') 'Gmsh translator: ', trim(message)
      error stop 1
   end subroutine fail

   ! ------------------------------------------------------------------ file access
   subroutine next_line(line, eof)
      implicit none
      character(len=line_length), intent(out) :: line
      logical, intent(out) :: eof
      integer :: offset, idx, n, take, ios
      line = ''; n = 0; eof = .false.
      do
         if (file_pos > file_size) then
            eof = n == 0
            exit
         end if
         if (buffer_fill == 0 .or. file_pos < buffer_start .or. file_pos >= buffer_start + buffer_fill) then
            buffer_start = file_pos
            buffer_fill = int(min(int(buffer_bytes, int64), file_size - file_pos + 1))
            read (unit_in, pos=buffer_start, iostat=ios) buffer(1:buffer_fill)
            if (ios /= 0) call fail('read error')
         end if
         offset = int(file_pos - buffer_start) + 1
         idx = index(buffer(offset:buffer_fill), achar(10))
         if (idx > 0) then
            take = min(idx - 1, line_length - n)
            if (take > 0) line(n + 1:n + take) = buffer(offset:offset + take - 1)
            n = n + take
            file_pos = file_pos + idx
            exit
         end if
         take = min(buffer_fill - offset + 1, line_length - n)
         if (take > 0) line(n + 1:n + take) = buffer(offset:offset + take - 1)
         n = n + take
         file_pos = buffer_start + buffer_fill
      end do
      if (n > 0) then
         if (line(n:n) == achar(13)) line(n:n) = ' '
      end if
   end subroutine next_line

   subroutine data_line(line)
      implicit none
      character(len=line_length), intent(out) :: line
      logical :: eof
      call next_line(line, eof)
      if (eof) call fail('unexpected end of file')
   end subroutine data_line

   subroutine get_i4(a)
      implicit none
      integer(int32), intent(out) :: a(:)
      integer :: ios
      if (size(a) == 0) return
      read (unit_in, pos=file_pos, iostat=ios) a
      if (ios /= 0) call fail('unexpected end of binary data')
      file_pos = file_pos + 4_int64 * size(a)
   end subroutine get_i4

   subroutine get_i8(a)
      implicit none
      integer(int64), intent(out) :: a(:)
      integer :: ios
      if (size(a) == 0) return
      read (unit_in, pos=file_pos, iostat=ios) a
      if (ios /= 0) call fail('unexpected end of binary data')
      file_pos = file_pos + 8_int64 * size(a)
   end subroutine get_i8

   subroutine get_r8(a)
      implicit none
      real(real64), intent(out) :: a(:)
      integer :: ios
      if (size(a) == 0) return
      read (unit_in, pos=file_pos, iostat=ios) a
      if (ios /= 0) call fail('unexpected end of binary data')
      file_pos = file_pos + 8_int64 * size(a)
   end subroutine get_r8

   integer function small(value, what)
      implicit none
      integer(int64), intent(in) :: value
      character(len=*), intent(in) :: what
      if (value < 0 .or. value > int(huge(0_int32) - 8, int64)) call fail(what//' beyond 2^31-1 is not supported')
      small = int(value)
   end function small

   integer function boundary_code(name)
      implicit none
      character(len=*), intent(in) :: name
      character(len=len(name)) :: low
      character(len=8), parameter :: keys(9) = [character(len=8) :: 'inflow', 'inlet', 'outflow', 'outlet', &
         'symmetry', 'slip', 'wall', 'periodic', 'farfield']
      integer, parameter :: codes(9) = [1, 1, 2, 2, 3, 3, 4, 5, 6]
      integer :: i, c, k
      low = adjustl(name)
      do i = 1, len(low)
         c = iachar(low(i:i))
         if (c >= iachar('A') .and. c <= iachar('Z')) low(i:i) = achar(c + 32)
      end do
      boundary_code = -1
      do k = 1, size(keys)
         if (index(low, trim(keys(k))) == 1) then
            boundary_code = codes(k)
            return
         end if
      end do
   end function boundary_code

   ! ------------------------------------------------------------------ translator
   subroutine gmsh_to_native(msh_file, quiet)
      implicit none
      character(len=*), intent(in) :: msh_file
      logical, intent(in), optional :: quiet
      character(len=line_length) :: line, key
      logical :: eof, talk, binary, have_nodes, have_elements
      integer :: version, ios, i, j, k, d, nphys, nn, ne, dim, nc, nb, nused, et, npe
      real(real64) :: version_number
      integer :: file_type, data_size
      integer(int32) :: one(1)
      integer, allocatable :: phys_dim(:), phys_tag(:)
      character(len=128), allocatable :: phys_name(:)
      integer, allocatable :: ent_tag(:, :), ent_phys(:, :)   ! (entity, dim+1)
      integer :: ent_count(4)
      integer(int64), allocatable :: node_tag(:)
      real(real64), allocatable :: x(:, :)
      integer, allocatable :: el_type(:), el_phys(:), el_node(:, :), lut(:)
      integer, allocatable :: cells(:, :), faces(:, :), face_code(:), renumber(:), tags(:)
      integer :: count_type(7), ntags
      character(len=14), parameter :: type_name(7) = [character(len=14) :: 'lines', 'triangles', 'quadrilaterals', &
         'tetrahedra', 'hexahedra', 'prisms', 'pyramids']
      character(len=8), parameter :: code_name(6) = [character(len=8) :: 'inflow', 'outflow', 'symmetry', 'wall', &
         'periodic', 'farfield']
      integer(int64) :: max_tag
      integer :: exterior

      talk = .true.
      if (present(quiet)) talk = .not. quiet

      inquire (file=msh_file, size=file_size, iostat=ios)
      if (ios /= 0 .or. file_size < 20) call fail('cannot read '//trim(msh_file))
      open (newunit=unit_in, file=msh_file, form='unformatted', access='stream', status='old', action='read', iostat=ios)
      if (ios /= 0) call fail('cannot open '//trim(msh_file))
      if (.not. allocated(buffer)) allocate (buffer)
      file_pos = 1; buffer_fill = 0; buffer_start = 0

      version = 0; binary = .false.; have_nodes = .false.; have_elements = .false.
      nphys = 0; ent_count = 0; nn = 0; ne = 0
      allocate (phys_dim(0), phys_tag(0), phys_name(0))
      do
         call next_line(line, eof)
         if (eof) exit
         key = adjustl(line)
         select case (trim(key))
         case ('$MeshFormat')
            call data_line(line)
            read (line, *, iostat=ios) version_number, file_type, data_size
            if (ios /= 0) call fail('cannot read the $MeshFormat line')
            if (version_number >= 2.0_real64 .and. version_number < 3.0_real64) then
               version = 2
            else if (abs(version_number - 4.1_real64) < 1.0e-6_real64) then
               version = 4
            else
               call fail('only MSH formats 2.2 and 4.1 are supported (save with  -format msh2  or  -format msh41)')
            end if
            if (data_size /= 8) call fail('only files with 8-byte reals are supported')
            binary = file_type == 1
            if (binary) then
               call get_i4(one)
               if (one(1) /= 1) call fail('binary file written on a machine with the other byte order')
            end if
         case ('$PhysicalNames')
            call data_line(line)
            read (line, *, iostat=ios) nphys
            if (ios /= 0) call fail('cannot read $PhysicalNames')
            deallocate (phys_dim, phys_tag, phys_name)
            allocate (phys_dim(nphys), phys_tag(nphys), phys_name(nphys))
            do i = 1, nphys
               call data_line(line)
               read (line, *, iostat=ios) phys_dim(i), phys_tag(i)
               if (ios /= 0) call fail('cannot read a physical name')
               j = index(line, '"'); k = index(line, '"', back=.true.)
               phys_name(i) = ''
               if (k > j + 1) phys_name(i) = line(j + 1:k - 1)
            end do
         case ('$Entities')
            if (version == 4) call read_entities(binary, ent_count, ent_tag, ent_phys)
         case ('$Nodes')
            if (version == 0) call fail('$MeshFormat missing')
            call read_nodes(version, binary, nn, node_tag, x)
            have_nodes = .true.
         case ('$Elements')
            if (.not. have_nodes) call fail('$Elements found before $Nodes')
            call read_elements(version, binary, ent_count, ent_tag, ent_phys, ne, el_type, el_phys, el_node)
            have_elements = .true.
         end select
         if (have_nodes .and. have_elements) exit
      end do
      close (unit_in)
      deallocate (buffer)
      if (.not. have_nodes .or. .not. have_elements .or. nn == 0 .or. ne == 0) call fail('no nodes/elements found in '// &
         trim(msh_file))

      ! node tag -> position in the file
      max_tag = maxval(node_tag)
      if (minval(node_tag) < 1) call fail('node tags must be positive')
      allocate (lut(small(max_tag, 'a node tag')))
      lut = 0
      do i = 1, nn
         lut(node_tag(i)) = i
      end do
      deallocate (node_tag)
      do i = 1, ne
         do j = 1, nodes_of_type(el_type(i))
            if (el_node(j, i) < 1 .or. el_node(j, i) > max_tag) call fail('an element uses an undefined node')
            el_node(j, i) = lut(el_node(j, i))
            if (el_node(j, i) == 0) call fail('an element uses an undefined node')
         end do
      end do
      deallocate (lut)

      count_type = 0
      do i = 1, ne
         if (el_type(i) <= 7) count_type(el_type(i)) = count_type(el_type(i)) + 1
      end do
      dim = 2
      if (sum(count_type(4:7)) > 0) dim = 3
      if (dim == 2) then
         nc = count_type(2) + count_type(3); nb = count_type(1)
      else
         nc = sum(count_type(4:7)); nb = count_type(2) + count_type(3)
      end if
      if (nc == 0) call fail('no cells found: define a Physical Surface (2D) or Physical Volume (3D)')
      if (nb == 0) call fail('no boundary elements found: define Physical Curves (2D) / Physical Surfaces (3D)')

      ! ---- cells, in the order triangles, quadrilaterals (2D) or tetrahedra, hexahedra, prisms, pyramids (3D)
      allocate (cells(2**dim, nc))
      k = 0
      do et = merge(2, 4, dim == 2), merge(3, 7, dim == 2)
         do i = 1, ne
            if (el_type(i) /= et) cycle
            k = k + 1
            call oriented_cell(et, el_node(:, i), x, cells(:, k))
         end do
      end do
      if (dim == 2) then
         if (maxval(x(3, pack(cells, .true.))) - minval(x(3, pack(cells, .true.))) > 1.0e-12_real64 * &
            max(1.0_real64, maxval(abs(x)))) call fail('a 2D mesh must lie in a plane z = constant')
      end if

      ! ---- boundary faces, grouped by element type and then by physical tag
      allocate (faces(4, nb), face_code(nb))
      k = 0
      do et = merge(1, 2, dim == 2), merge(1, 3, dim == 2)
         call distinct_tags(pack(el_phys, el_type == et), tags)
         do ntags = 1, size(tags)
            d = 0
            do i = 1, nphys
               if (phys_dim(i) == dim - 1 .and. phys_tag(i) == tags(ntags)) d = i
            end do
            if (d == 0) then
               write (error_unit, '(a,i0,a)') 'Gmsh translator: boundary elements of physical group ', tags(ntags), &
                  ' have no name'
               call fail('give every boundary a named physical group')
            end if
            j = boundary_code(phys_name(d))
            if (j < 0) call fail('physical group name "'//trim(phys_name(d))//'" is not recognised as a boundary type; '// &
               'names must start with inflow, inlet, outflow, outlet, symmetry, slip, wall, periodic or farfield')
            npe = 0
            do i = 1, ne
               if (el_type(i) /= et .or. el_phys(i) /= tags(ntags)) cycle
               k = k + 1; npe = npe + 1
               select case (et)
               case (1); faces(:, k) = [el_node(1, i), el_node(2, i), 0, 0]
               case (2); faces(:, k) = [el_node(1, i), el_node(2, i), el_node(3, i), el_node(3, i)]
               case (3); faces(:, k) = el_node(1:4, i)
               end select
               face_code(k) = j
            end do
            if (talk) write (*, '(a,a24,a,i0,a,a8,a,i0,a)') '   boundary ', phys_name(d)(1:24), ' -> code ', j, ' (', &
               code_name(j), ')  ', npe, ' faces'
         end do
      end do
      deallocate (el_type, el_phys, el_node)

      ! ---- keep only the vertices used by cells
      allocate (renumber(nn))
      renumber = 0
      do i = 1, nc
         renumber(cells(:, i)) = 1
      end do
      nused = 0
      do i = 1, nn
         if (renumber(i) == 1) then
            nused = nused + 1
            renumber(i) = nused
            x(:, nused) = x(:, i)
         end if
      end do
      do i = 1, nc
         cells(:, i) = renumber(cells(:, i))
      end do
      do i = 1, nb
         do j = 1, 4
            if (faces(j, i) == 0) cycle
            faces(j, i) = renumber(faces(j, i))
            if (faces(j, i) == 0) call fail('a boundary element uses a node that belongs to no cell')
         end do
      end do
      deallocate (renumber)

      call snap_periodic(dim, nused, x, faces, face_code, talk)
      call count_exterior(dim, cells, exterior)

      call write_native(dim, nused, x, cells, faces, face_code)

      if (talk) then
         write (*, '(a,a,i0,a,i0,a,i0,a)') ' '//trim(msh_file), ': ', dim, 'D, ', nused, ' vertices, ', nc, ' cells'
         do et = 2, 7
            if (count_type(et) > 0 .and. (et > 3 .eqv. dim == 3)) write (*, '(a,i0,1x,a)') '   ', count_type(et), &
               trim(type_name(et))
         end do
         if (exterior /= nb) write (*, '(a,i0,a,i0,a)') '   WARNING: ', exterior, ' exterior faces but ', nb, &
            ' boundary elements: some boundary has no physical group'
         write (*, '(a)') ' GRID.cel, GRID.vrt and GRID.bnd written'
      end if
   end subroutine gmsh_to_native

   subroutine read_entities(binary, ent_count, ent_tag, ent_phys)
!> MSH 4: physical group of each geometrical entity (the first one if it belongs to several)
      implicit none
      logical, intent(in) :: binary
      integer, intent(out) :: ent_count(4)
      integer, allocatable, intent(out) :: ent_tag(:, :), ent_phys(:, :)
      character(len=line_length) :: line
      integer(int64) :: counts(4), n8(1)
      integer(int32) :: tag(1)
      integer(int32), allocatable :: list(:)
      real(real64) :: box(6)
      integer :: d, i, np, ios, first

      if (binary) then
         call get_i8(counts)
      else
         call data_line(line)
         read (line, *, iostat=ios) counts
         if (ios /= 0) call fail('cannot read $Entities')
      end if
      do d = 1, 4
         ent_count(d) = small(counts(d), 'the number of entities')
      end do
      allocate (ent_tag(max(1, maxval(ent_count)), 4), ent_phys(max(1, maxval(ent_count)), 4))
      ent_tag = 0; ent_phys = 0
      do d = 1, 4
         do i = 1, ent_count(d)
            first = 0
            if (binary) then
               call get_i4(tag)
               call get_r8(box(1:merge(3, 6, d == 1)))
               call get_i8(n8)
               allocate (list(small(n8(1), 'a count')))
               call get_i4(list)
               if (size(list) > 0) first = list(1)
               deallocate (list)
               if (d > 1) then
                  call get_i8(n8)
                  allocate (list(small(n8(1), 'a count')))
                  call get_i4(list)
                  deallocate (list)
               end if
            else
               call data_line(line)
               read (line, *, iostat=ios) tag(1), box(1:merge(3, 6, d == 1)), np
               if (ios /= 0) call fail('cannot read an entity')
               if (np > 0) read (line, *, iostat=ios) tag(1), box(1:merge(3, 6, d == 1)), np, first
            end if
            ent_tag(i, d) = tag(1)
            ent_phys(i, d) = abs(first)
         end do
      end do
   end subroutine read_entities

   subroutine read_nodes(version, binary, nn, node_tag, x)
      implicit none
      integer, intent(in) :: version
      logical, intent(in) :: binary
      integer, intent(out) :: nn
      integer(int64), allocatable, intent(out) :: node_tag(:)
      real(real64), allocatable, intent(out) :: x(:, :)
      character(len=line_length) :: line
      integer(int64) :: head(4), n8(1)
      integer(int32) :: block(3)
      integer(int8), allocatable :: raw(:)
      real(real64), allocatable :: values(:)
      integer :: ios, i, k, done, m, nblocks, ib, nbk, width

      if (version == 2) then
         call data_line(line)
         read (line, *, iostat=ios) nn
         if (ios /= 0 .or. nn < 1) call fail('cannot read the number of nodes')
         allocate (node_tag(nn), x(3, nn))
         if (binary) then
            allocate (raw(28 * chunk_records))
            done = 0
            do while (done < nn)
               m = min(chunk_records, nn - done)
               read (unit_in, pos=file_pos, iostat=ios) raw(1:28 * m)
               if (ios /= 0) call fail('unexpected end of binary nodes')
               file_pos = file_pos + 28_int64 * m
               do i = 1, m
                  k = 28 * (i - 1)
                  node_tag(done + i) = int(transfer(raw(k + 1:k + 4), 0_int32), int64)
                  x(:, done + i) = transfer(raw(k + 5:k + 28), 0.0_real64, 3)
               end do
               done = done + m
            end do
         else
            do i = 1, nn
               call data_line(line)
               read (line, *, iostat=ios) node_tag(i), x(:, i)
               if (ios /= 0) call fail('cannot read a node line')
            end do
         end if
      else
         if (binary) then
            call get_i8(head)
         else
            call data_line(line)
            read (line, *, iostat=ios) head
            if (ios /= 0) call fail('cannot read the $Nodes header')
         end if
         nblocks = small(head(1), 'the number of node blocks'); nn = small(head(2), 'the number of nodes')
         allocate (node_tag(nn), x(3, nn))
         done = 0
         do ib = 1, nblocks
            if (binary) then
               call get_i4(block)
               call get_i8(n8)
            else
               call data_line(line)
               read (line, *, iostat=ios) block, n8(1)
               if (ios /= 0) call fail('cannot read a node block header')
            end if
            nbk = small(n8(1), 'a node block')
            if (done + nbk > nn) call fail('inconsistent node counts')
            width = 3
            if (block(3) /= 0) width = 3 + block(1) ! parametric coordinates follow x y z
            if (binary) then
               call get_i8(node_tag(done + 1:done + nbk))
               allocate (values(width * nbk))
               call get_r8(values)
               do i = 1, nbk
                  x(:, done + i) = values(width * (i - 1) + 1:width * (i - 1) + 3)
               end do
               deallocate (values)
            else
               do i = 1, nbk
                  call data_line(line)
                  read (line, *, iostat=ios) node_tag(done + i)
                  if (ios /= 0) call fail('cannot read a node tag')
               end do
               do i = 1, nbk
                  call data_line(line)
                  read (line, *, iostat=ios) x(:, done + i)
                  if (ios /= 0) call fail('cannot read node coordinates')
               end do
            end if
            done = done + nbk
         end do
         if (done /= nn) call fail('inconsistent node counts')
      end if
   end subroutine read_nodes

   subroutine read_elements(version, binary, ent_count, ent_tag, ent_phys, ne, el_type, el_phys, el_node)
!> every element is stored with its type, its physical group and its node tags; points are skipped
      implicit none
      integer, intent(in) :: version, ent_count(4)
      logical, intent(in) :: binary
      integer, allocatable, intent(in) :: ent_tag(:, :), ent_phys(:, :)
      integer, intent(out) :: ne
      integer, allocatable, intent(out) :: el_type(:), el_phys(:), el_node(:, :)
      character(len=line_length) :: line
      integer(int64) :: head(4), n8(1)
      integer(int64), allocatable :: w8(:)
      integer(int32) :: block(3)
      integer(int32), allocatable :: w4(:)
      integer :: values(64)
      integer :: ios, i, k, total, et, nt, npe, follow, ib, nblocks, nbk, phys, width, seen

      ne = 0
      if (version == 2) then
         call data_line(line)
         read (line, *, iostat=ios) total
         if (ios /= 0 .or. total < 1) call fail('cannot read the number of elements')
         allocate (el_type(total), el_phys(total), el_node(8, total))
         el_node = 0
         if (binary) then
            seen = 0
            do while (seen < total)
               call get_i4(block)
               et = block(1); follow = block(2); nt = block(3)
               npe = element_nodes(et)
               width = 1 + nt + npe
               allocate (w4(width * follow))
               call get_i4(w4)
               do i = 1, follow
                  k = width * (i - 1)
                  phys = 0
                  if (nt > 0) phys = w4(k + 2)
                  call store(et, phys, int(w4(k + 2 + nt:k + 1 + nt + npe)))
               end do
               deallocate (w4)
               seen = seen + follow
            end do
         else
            do i = 1, total
               call data_line(line)
               read (line, *, iostat=ios) values(1:3)
               if (ios /= 0) call fail('cannot read an element line')
               et = values(2); nt = values(3)
               npe = element_nodes(et)
               if (3 + nt + npe > size(values)) call fail('too many tags on an element line')
               read (line, *, iostat=ios) values(1:3 + nt + npe)
               if (ios /= 0) call fail('cannot read an element line')
               phys = 0
               if (nt > 0) phys = values(4)
               call store(et, phys, values(4 + nt:3 + nt + npe))
            end do
         end if
      else
         if (binary) then
            call get_i8(head)
         else
            call data_line(line)
            read (line, *, iostat=ios) head
            if (ios /= 0) call fail('cannot read the $Elements header')
         end if
         nblocks = small(head(1), 'the number of element blocks'); total = small(head(2), 'the number of elements')
         allocate (el_type(total), el_phys(total), el_node(8, total))
         el_node = 0
         do ib = 1, nblocks
            if (binary) then
               call get_i4(block)
               call get_i8(n8)
            else
               call data_line(line)
               read (line, *, iostat=ios) block, n8(1)
               if (ios /= 0) call fail('cannot read an element block header')
            end if
            nbk = small(n8(1), 'an element block')
            et = block(3)
            npe = element_nodes(et)
            phys = 0
            if (block(1) >= 0 .and. block(1) <= 3 .and. allocated(ent_tag)) then
               do i = 1, ent_count(block(1) + 1)
                  if (ent_tag(i, block(1) + 1) == block(2)) phys = ent_phys(i, block(1) + 1)
               end do
            end if
            if (binary) then
               allocate (w8((1 + npe) * nbk))
               call get_i8(w8)
               do i = 1, nbk
                  k = (1 + npe) * (i - 1)
                  if (maxval(w8(k + 2:k + 1 + npe)) > int(huge(0_int32), int64)) call fail('node tags beyond 2^31-1')
                  call store(et, phys, int(w8(k + 2:k + 1 + npe)))
               end do
               deallocate (w8)
            else
               do i = 1, nbk
                  call data_line(line)
                  read (line, *, iostat=ios) values(1:1 + npe)
                  if (ios /= 0) call fail('cannot read an element line')
                  call store(et, phys, values(2:1 + npe))
               end do
            end if
         end do
      end if
   contains
      integer function element_nodes(et)
         implicit none
         integer, intent(in) :: et
         element_nodes = 0
         if (et >= 1 .and. et <= size(nodes_of_type)) element_nodes = nodes_of_type(et)
         if (element_nodes == 0) then
            write (error_unit, '(a,i0,a)') 'Gmsh translator: element type ', et, ' is not supported'
            call fail('only first-order elements are supported: set Mesh.ElementOrder = 1')
         end if
      end function element_nodes

      subroutine store(et, phys, nodes)
         implicit none
         integer, intent(in) :: et, phys, nodes(:)
         if (et == 15) return ! point elements carry no mesh information
         ne = ne + 1
         el_type(ne) = et; el_phys(ne) = phys
         el_node(1:size(nodes), ne) = nodes
      end subroutine store
   end subroutine read_elements

   subroutine oriented_cell(et, nodes, x, cell)
!> native node list of one cell, reversed where needed so that its area or volume is positive
      implicit none
      integer, intent(in) :: et, nodes(:)
      real(real64), intent(in) :: x(:, :)
      integer, intent(out) :: cell(:)
      integer :: c(8), npe, third, top
      real(real64) :: a(3), b(3), t(3), measure

      npe = nodes_of_type(et)
      c = 0
      c(1:npe) = nodes(1:npe)
      if (et <= 3) then
         a = x(:, c(2)) - x(:, c(1)); b = x(:, c(npe)) - x(:, c(1))
         measure = a(1) * b(2) - a(2) * b(1)
         if (measure < 0.0_real64) c(1:npe) = c(npe:1:-1)
         if (et == 2) then
            cell = c([1, 2, 3, 3])
         else
            cell = c(1:4)
         end if
      else
         select case (et)
         case (4); third = 3; top = 4
         case (5); third = 4; top = 5
         case (6); third = 3; top = 4
         case default; third = 4; top = 5
         end select
         a = x(:, c(2)) - x(:, c(1)); b = x(:, c(third)) - x(:, c(1)); t = x(:, c(top)) - x(:, c(1))
         measure = (a(2) * b(3) - a(3) * b(2)) * t(1) + (a(3) * b(1) - a(1) * b(3)) * t(2) + (a(1) * b(2) - a(2) * b(1)) * t(3)
         if (measure < 0.0_real64) then
            select case (et)
            case (4); c(1:4) = c([1, 3, 2, 4])
            case (5); c(1:8) = c([1, 4, 3, 2, 5, 8, 7, 6])
            case (6); c(1:6) = c([1, 3, 2, 4, 6, 5])
            case default; c(1:5) = c([1, 4, 3, 2, 5])
            end select
         end if
         select case (et)
         case (4); cell = c([1, 2, 3, 3, 4, 4, 4, 4])
         case (5); cell = c(1:8)
         case (6); cell = c([1, 2, 3, 3, 4, 5, 6, 6])
         case default; cell = c([1, 2, 3, 4, 5, 5, 5, 5])
         end select
      end if
   end subroutine oriented_cell

   subroutine distinct_tags(values, tags)
      implicit none
      integer, intent(in) :: values(:)
      integer, allocatable, intent(out) :: tags(:)
      integer, allocatable :: work(:)
      integer :: i, j, n, v
      allocate (work(0))
      n = 0
      do i = 1, size(values)
         if (any(work(1:n) == values(i))) cycle
         work = [work(1:n), values(i)]
         n = n + 1
      end do
      do i = 2, n ! insertion sort: a handful of tags
         v = work(i); j = i - 1
         do while (j >= 1)
            if (work(j) <= v) exit
            work(j + 1) = work(j); j = j - 1
         end do
         work(j + 1) = v
      end do
      allocate (tags(n))
      tags = work(1:n)
   end subroutine distinct_tags

   recursive subroutine sort_by_key(key, idx, lo, hi)
!> sorts idx(lo:hi) by key(idx), ties by idx
      implicit none
      real(real64), intent(in) :: key(:)
      integer, intent(inout) :: idx(:)
      integer, intent(in) :: lo, hi
      integer :: i, j, p, t
      if (lo >= hi) return
      p = idx((lo + hi) / 2); i = lo; j = hi
      do
         do while (before(idx(i), p)); i = i + 1; end do
         do while (before(p, idx(j))); j = j - 1; end do
         if (i <= j) then
            t = idx(i); idx(i) = idx(j); idx(j) = t
            i = i + 1; j = j - 1
         end if
         if (i > j) exit
      end do
      call sort_by_key(key, idx, lo, j)
      call sort_by_key(key, idx, i, hi)
   contains
      logical function before(a, b)
         implicit none
         integer, intent(in) :: a, b
         before = key(a) < key(b) .or. (key(a) == key(b) .and. a < b)
      end function before
   end subroutine sort_by_key

   subroutine snap_periodic(dim, nv, x, faces, face_code, talk)
!> the solver pairs periodic faces by coordinates with a very small tolerance, so the vertices of
!> the two sides of every periodic direction are made to coincide exactly
      implicit none
      integer, intent(in) :: dim, nv, faces(:, :), face_code(:)
      real(real64), intent(inout) :: x(:, :)
      logical, intent(in) :: talk
      logical, allocatable :: on_periodic(:)
      integer, allocatable :: a(:), b(:), order(:)
      real(real64) :: lo(3), hi(3), tol, span, best, dist, window
      integer :: i, j, d, o1, o2, na, nb, first, last, mid, pick, fixed

      allocate (on_periodic(nv))
      on_periodic = .false.
      do i = 1, size(faces, 2)
         if (face_code(i) /= 5) cycle
         do j = 1, 4
            if (faces(j, i) > 0) on_periodic(faces(j, i)) = .true.
         end do
      end do
      if (.not. any(on_periodic)) return
      lo = 0.0_real64; hi = 0.0_real64
      do d = 1, dim
         lo(d) = minval(x(d, 1:nv)); hi(d) = maxval(x(d, 1:nv))
      end do
      span = maxval(hi - lo); tol = 1.0e-8_real64 * span; window = 1.0e-6_real64 * span
      if (maxval(abs(lo(1:dim))) > tol) call fail('a periodic domain must have its lower corner at the origin')
      fixed = 0
      do d = 1, dim
         a = pack([(i, i=1, nv)], on_periodic .and. abs(x(d, 1:nv)) < tol)
         b = pack([(i, i=1, nv)], on_periodic .and. abs(x(d, 1:nv) - hi(d)) < tol)
         na = size(a); nb = size(b)
         if (na == 0 .and. nb == 0) cycle
         if (na /= nb) call fail('the two periodic sides normal to '//'xyz'(d:d)//' have different numbers of nodes')
         o1 = merge(2, 1, d == 1)
         o2 = merge(2, 3, d == 3)
         if (dim == 2) o2 = o1
         x(d, a) = 0.0_real64; x(d, b) = hi(d)
         ! side a sorted along the first tangential direction; candidates of each b vertex by bisection
         order = a
         call sort_by_key(x(o1, :), order, 1, na)
         do i = 1, nb
            first = 1; last = na
            do while (first < last)
               mid = (first + last) / 2
               if (x(o1, order(mid)) < x(o1, b(i)) - window) then
                  first = mid + 1
               else
                  last = mid
               end if
            end do
            best = huge(1.0_real64); pick = 0
            do j = first, na
               if (x(o1, order(j)) > x(o1, b(i)) + window) exit
               dist = (x(o1, order(j)) - x(o1, b(i)))**2
               if (dim == 3) dist = dist + (x(o2, order(j)) - x(o2, b(i)))**2
               if (dist < best .or. (dist == best .and. order(j) < pick)) then
                  best = dist; pick = order(j)
               end if
            end do
            if (pick == 0 .or. sqrt(best) > window) call fail('the periodic sides normal to '//'xyz'(d:d)// &
               ' do not match: use Periodic Curve / Periodic Surface in the .geo file')
            x(o1, b(i)) = x(o1, pick)
            if (dim == 3) x(o2, b(i)) = x(o2, pick)
            fixed = fixed + 1
         end do
      end do
      if (talk) write (*, '(a,i0,a)') '   periodic: ', fixed, ' node pairs made to coincide exactly'
   end subroutine snap_periodic

   subroutine count_exterior(dim, cells, exterior)
!> number of cell faces that belong to one cell only: it must equal the number of boundary elements
      implicit none
      integer, intent(in) :: dim, cells(:, :)
      integer, intent(out) :: exterior
      integer, parameter :: quad(4, 6) = reshape([1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 6, 5, 2, 3, 7, 6, 3, 4, 8, 7, 4, 1, 5, 8], [4, 6])
      integer, allocatable :: keys(:, :), order(:)
      integer :: i, k, n, f(4), j, m, t, distinct

      allocate (keys(4, merge(4, 6, dim == 2) * size(cells, 2)))
      n = 0
      do i = 1, size(cells, 2)
         if (dim == 2) then
            do k = 1, 4
               f = [cells(k, i), cells(mod(k, 4) + 1, i), 0, 0]
               if (f(1) == f(2)) cycle
               if (f(1) > f(2)) f(1:2) = f([2, 1])
               n = n + 1; keys(:, n) = f
            end do
         else
            do k = 1, 6
               f = cells(quad(:, k), i)
               do j = 2, 4 ! sort four values
                  t = f(j); m = j - 1
                  do while (m >= 1)
                     if (f(m) <= t) exit
                     f(m + 1) = f(m); m = m - 1
                  end do
                  f(m + 1) = t
               end do
               distinct = 1 + count(f(2:4) /= f(1:3))
               if (distinct < 3) cycle ! collapsed face of a tetrahedron, pyramid or prism
               if (distinct == 3) then ! triangle: (0, a, b, c)
                  do j = 4, 2, -1
                     if (f(j) == f(j - 1)) then
                        f(2:j) = f(1:j - 1); f(1) = 0
                        exit
                     end if
                  end do
               end if
               n = n + 1; keys(:, n) = f
            end do
         end if
      end do
      allocate (order(n))
      order = [(i, i=1, n)]
      call sort_rows(keys, order, 1, n)
      exterior = 0
      i = 1
      do while (i <= n)
         j = i
         do while (j < n)
            if (any(keys(:, order(j + 1)) /= keys(:, order(i)))) exit
            j = j + 1
         end do
         if (j == i) exterior = exterior + 1
         i = j + 1
      end do
   end subroutine count_exterior

   recursive subroutine sort_rows(keys, idx, lo, hi)
      implicit none
      integer, intent(in) :: keys(:, :)
      integer, intent(inout) :: idx(:)
      integer, intent(in) :: lo, hi
      integer :: i, j, t, p(4)
      if (lo >= hi) return
      p = keys(:, idx((lo + hi) / 2)); i = lo; j = hi
      do
         do while (less(keys(:, idx(i)), p)); i = i + 1; end do
         do while (less(p, keys(:, idx(j)))); j = j - 1; end do
         if (i <= j) then
            t = idx(i); idx(i) = idx(j); idx(j) = t
            i = i + 1; j = j - 1
         end if
         if (i > j) exit
      end do
      call sort_rows(keys, idx, lo, j)
      call sort_rows(keys, idx, i, hi)
   contains
      logical function less(a, b)
         implicit none
         integer, intent(in) :: a(4), b(4)
         integer :: k
         less = .false.
         do k = 1, 4
            if (a(k) /= b(k)) then
               less = a(k) < b(k)
               return
            end if
         end do
      end function less
   end subroutine sort_rows

   subroutine write_native(dim, nv, x, cells, faces, face_code)
!> sequential unformatted records with 4-byte markers and 4-byte integers, in the byte order of this machine
      implicit none
      integer, intent(in) :: dim, nv, cells(:, :), faces(:, :), face_code(:)
      real(real64), intent(in) :: x(:, :)
      integer(int32), allocatable :: obuf(:, :)
      integer :: u, ios, w, marker, done, m, k, n, npc

      ! vertices: marker, ID, dim reals, marker
      w = 3 + 2 * dim; marker = 4 + 8 * dim
      allocate (obuf(w, chunk_records))
      open (newunit=u, file='GRID.vrt', form='unformatted', access='stream', status='replace', action='write', iostat=ios)
      if (ios /= 0) call fail('cannot create GRID.vrt')
      done = 0
      do while (done < nv)
         m = min(chunk_records, nv - done)
         do k = 1, m
            obuf(1, k) = marker; obuf(w, k) = marker
            obuf(2, k) = done + k
            obuf(3:w - 1, k) = transfer(x(1:dim, done + k), obuf, 2 * dim)
         end do
         write (u) obuf(:, 1:m)
         done = done + m
      end do
      close (u)
      deallocate (obuf)

      ! cells: marker, ID, 2**dim vertex IDs, marker
      npc = 2**dim; n = size(cells, 2)
      w = 3 + npc; marker = 4 * (1 + npc)
      allocate (obuf(w, chunk_records))
      open (newunit=u, file='GRID.cel', form='unformatted', access='stream', status='replace', action='write', iostat=ios)
      if (ios /= 0) call fail('cannot create GRID.cel')
      done = 0
      do while (done < n)
         m = min(chunk_records, n - done)
         do k = 1, m
            obuf(1, k) = marker; obuf(w, k) = marker
            obuf(2, k) = done + k
            obuf(3:w - 1, k) = cells(:, done + k)
         end do
         write (u) obuf(:, 1:m)
         done = done + m
      end do
      close (u)
      deallocate (obuf)

      ! boundary faces: marker, ID, four vertex IDs, boundary code, marker
      n = size(faces, 2)
      allocate (obuf(8, chunk_records))
      open (newunit=u, file='GRID.bnd', form='unformatted', access='stream', status='replace', action='write', iostat=ios)
      if (ios /= 0) call fail('cannot create GRID.bnd')
      done = 0
      do while (done < n)
         m = min(chunk_records, n - done)
         do k = 1, m
            obuf(1, k) = 24; obuf(8, k) = 24
            obuf(2, k) = done + k
            obuf(3:6, k) = faces(:, done + k)
            obuf(7, k) = face_code(done + k)
         end do
         write (u) obuf(:, 1:m)
         done = done + m
      end do
      close (u)
   end subroutine write_native

end module gmsh_reader
