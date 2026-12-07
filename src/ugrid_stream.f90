module ugrid_stream
!> @brief
!> streaming translator from AFLR3 binary UGRID to the native binary GRID.cel / GRID.vrt / GRID.bnd.
!>
!> the mesh is never held in memory: every section of the UGRID file is read, converted and
!> written in blocks of chunk_records records, so the footprint is a few MB whatever the mesh size.
!>
!> input variants are detected from the header and the file size, no option is needed:
!>    b8 / lb8     big / little endian, 32-bit integers, 64-bit reals
!>    b8l / lb8l   big / little endian, 64-bit integers, 64-bit reals
!>    b4 / lb4, b4l / lb4l   the same with 32-bit reals
!>
!> the native files are sequential unformatted files with 4-byte record markers, written in the
!> byte order of this machine. integers are 4 bytes unless the mesh has more than 2^31-1 cells or
!> vertices (or 8-byte IDs are requested), in which case every integer of the three files is 8 bytes.
!> the solver recognises either width from the record length.
   use iso_fortran_env, only: int8, int32, int64, real32, real64, error_unit
   implicit none
   private
   public :: ugrid_to_native

   integer, parameter :: chunk_records = 65536
   integer(int64), parameter :: max32 = int(huge(0_int32), int64)

contains

   subroutine ugrid_to_native(ugrid_file, mapbc_file, id_bytes, quiet)
      implicit none
      character(len=*), intent(in) :: ugrid_file, mapbc_file
      integer, intent(in), optional :: id_bytes !< 4 or 8 forces the integer width of the native files; 0/absent = automatic
      logical, intent(in), optional :: quiet
      integer(int64) :: counts(7), fsize, nn, ntri, nquad, ntet, npyr, nprz, nhex, ncell, nface
      integer(int64) :: p_nodes, p_tri, p_quad, p_tag, p_tet, p_pyr, p_prz, p_hex, first_id
      integer :: isz, rsz, ob, uin, ios
      logical :: swap, talk
      integer, allocatable :: code_of(:)
      ! node order of each UGRID element inside the 8-node native record
      integer, parameter :: map_tet(8) = [1, 2, 3, 3, 4, 4, 4, 4]
      integer, parameter :: map_pyr(8) = [1, 4, 5, 2, 3, 3, 3, 3]
      integer, parameter :: map_prz(8) = [1, 2, 3, 3, 4, 5, 6, 6]
      integer, parameter :: map_hex(8) = [1, 2, 3, 4, 5, 6, 7, 8]

      talk = .true.
      if (present(quiet)) talk = .not. quiet

      inquire (file=ugrid_file, size=fsize, iostat=ios)
      if (ios /= 0 .or. fsize < 28) call fail('cannot read '//trim(ugrid_file))
      open (newunit=uin, file=ugrid_file, form='unformatted', access='stream', status='old', action='read', iostat=ios)
      if (ios /= 0) call fail('cannot open '//trim(ugrid_file))
      call detect_layout(uin, fsize, counts, isz, rsz, swap)
      nn = counts(1); ntri = counts(2); nquad = counts(3)
      ntet = counts(4); npyr = counts(5); nprz = counts(6); nhex = counts(7)
      ncell = ntet + npyr + nprz + nhex
      nface = ntri + nquad
      if (nface > max32) call fail('more than 2^31-1 boundary faces is not supported by the solver')

      ob = 4
      if (nn > max32 .or. ncell > max32) ob = 8
      if (present(id_bytes)) then
         if (id_bytes == 8) ob = 8
         if (id_bytes == 4 .and. ob == 8) call fail('this mesh needs 8-byte IDs')
         if (id_bytes /= 0 .and. id_bytes /= 4 .and. id_bytes /= 8) call fail('id_bytes must be 0, 4 or 8')
      end if

      if (talk) then
         write (*, '(a,a)') ' UGRID file      : ', trim(ugrid_file)
         write (*, '(a,a,a,i0,a,i0,a)') ' layout          : ', trim(merge('byte-swapped ', 'native endian', swap)), &
            ', ', 8 * isz, '-bit integers, ', 8 * rsz, '-bit reals'
         write (*, '(a,i0)') ' vertices        : ', nn
         write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0,a)') ' cells           : ', ncell, '  (tet ', ntet, ', pyramid ', npyr, &
            ', prism ', nprz, ', hex ', nhex, ')'
         write (*, '(a,i0,a,i0,a,i0,a)') ' boundary faces  : ', nface, '  (tri ', ntri, ', quad ', nquad, ')'
         write (*, '(a,i0,a)') ' native ID width : ', ob, ' bytes'
      end if

      p_nodes = 1_int64 + 7_int64 * isz
      p_tri = p_nodes + nn * 3_int64 * rsz
      p_quad = p_tri + ntri * 3_int64 * isz
      p_tag = p_quad + nquad * 4_int64 * isz
      p_tet = p_tag + nface * isz
      p_pyr = p_tet + ntet * 4_int64 * isz
      p_prz = p_pyr + npyr * 5_int64 * isz
      p_hex = p_prz + nprz * 6_int64 * isz

      call read_mapbc(mapbc_file, code_of)

      call write_vertices(uin, p_nodes, nn, rsz, swap, ob)

      call open_native('GRID.cel', 11)
      first_id = 1
      call write_cells(uin, 11, p_tet, ntet, 4, map_tet, first_id, nn, isz, swap, ob)
      call write_cells(uin, 11, p_pyr, npyr, 5, map_pyr, first_id, nn, isz, swap, ob)
      call write_cells(uin, 11, p_prz, nprz, 6, map_prz, first_id, nn, isz, swap, ob)
      call write_cells(uin, 11, p_hex, nhex, 8, map_hex, first_id, nn, isz, swap, ob)
      close (11)

      call open_native('GRID.bnd', 10)
      first_id = 1
      call write_faces(uin, 10, p_tri, ntri, 3, p_tag, first_id, nn, isz, swap, ob, code_of)
      call write_faces(uin, 10, p_quad, nquad, 4, p_tag, first_id, nn, isz, swap, ob, code_of)
      close (10)
      close (uin)
      if (talk) write (*, '(a)') ' GRID.cel, GRID.vrt and GRID.bnd written'
   end subroutine ugrid_to_native

   subroutine fail(message)
      implicit none
      character(len=*), intent(in) :: message
      write (error_unit, '(2a)') 'UGRID translator: ', trim(message)
      error stop 1
   end subroutine fail

   logical function native_little()
      implicit none
      integer(int8) :: b(4)
      b = transfer(1_int32, b)
      native_little = b(1) == 1_int8
   end function native_little

   elemental integer(int32) function swap32(v) result(r)
      implicit none
      integer(int32), intent(in) :: v
      r = ior(ior(ishft(iand(v, 255_int32), 24), ishft(iand(ishft(v, -8), 255_int32), 16)), &
              ior(ishft(iand(ishft(v, -16), 255_int32), 8), iand(ishft(v, -24), 255_int32)))
   end function swap32

   elemental integer(int64) function swap64(v) result(r)
      implicit none
      integer(int64), intent(in) :: v
      integer :: k
      r = 0_int64
      do k = 0, 7
         r = ior(ishft(r, 8), iand(ishft(v, -8 * k), 255_int64))
      end do
   end function swap64

   subroutine detect_layout(uin, fsize, counts, isz, rsz, swap)
!> the header is seven integers; the right combination of byte order, integer width and real
!> width is the one whose section sizes add up exactly to the size of the file.
      implicit none
      integer, intent(in) :: uin
      integer(int64), intent(in) :: fsize
      integer(int64), intent(out) :: counts(7)
      integer, intent(out) :: isz, rsz
      logical, intent(out) :: swap
      integer(int32) :: h4(7)
      integer(int64) :: h8(7), c(7), expected
      integer :: ti, tr, ts, ios
      logical :: found

      h4 = 0; h8 = 0
      counts = 0; isz = 4; rsz = 8; swap = .false.
      read (uin, pos=1, iostat=ios) h4
      if (ios /= 0) call fail('cannot read the UGRID header')
      if (fsize >= 56) read (uin, pos=1, iostat=ios) h8
      found = .false.
      do ti = 1, 2
         do ts = 1, 2
            if (ti == 1) then
               if (ts == 1) c = int(h4, int64)
               if (ts == 2) c = int(swap32(h4), int64)
            else
               if (fsize < 56) cycle
               if (ts == 1) c = h8
               if (ts == 2) c = swap64(h8)
            end if
            ! every count must be a size the file could hold, which also rules out overflow below
            if (any(c < 0) .or. any(c > fsize) .or. c(1) < 1) cycle
            do tr = 1, 2
               expected = 7_int64 * (4 * ti) + c(1) * 3_int64 * merge(8, 4, tr == 1) + int(4 * ti, int64) * &
                  (4 * c(2) + 5 * c(3) + 4 * c(4) + 5 * c(5) + 6 * c(6) + 8 * c(7))
               if (expected == fsize) then
                  if (found) call fail('ambiguous UGRID layout')
                  found = .true.
                  counts = c; isz = 4 * ti; rsz = merge(8, 4, tr == 1); swap = ts == 2
               end if
            end do
         end do
      end do
      if (.not. found) call fail('the file size does not match any binary UGRID layout '// &
         '(b8, lb8, b8l, lb8l, b4, lb4, b4l, lb4l); ASCII and Fortran-record UGRID files are not supported')
   end subroutine detect_layout

   subroutine read_mapbc(mapbc_file, code_of)
!> boundary tag -> UCNS3D boundary code, from the second column of the .mapbc file
      implicit none
      character(len=*), intent(in) :: mapbc_file
      integer, allocatable, intent(out) :: code_of(:)
      integer, allocatable :: tag(:), bc(:)
      integer :: u, ios, nbound, i, code

      open (newunit=u, file=mapbc_file, status='old', form='formatted', action='read', iostat=ios)
      if (ios /= 0) call fail('cannot open '//trim(mapbc_file))
      read (u, *, iostat=ios) nbound
      if (ios /= 0 .or. nbound < 1) call fail('cannot read the number of boundaries in '//trim(mapbc_file))
      allocate (tag(nbound), bc(nbound))
      do i = 1, nbound
         read (u, *, iostat=ios) tag(i), bc(i)
         if (ios /= 0) call fail('cannot read a boundary line of '//trim(mapbc_file))
      end do
      close (u)
      if (minval(tag) < 1 .or. maxval(tag) > 10000000) call fail('boundary tags outside 1..10000000 in '//trim(mapbc_file))
      allocate (code_of(maxval(tag)))
      code_of = -1
      do i = 1, nbound
         select case (bc(i))
         case (7036, 7011); code = 1 ! inflow
         case (7031, 7012); code = 2 ! outflow
         case (6661, 6662, 6663, 3000); code = 3 ! symmetry / slip wall
         case (4000); code = 4 ! wall
         case (6100); code = 5 ! periodic
         case (5000, 5050); code = 6 ! far field
         case default
            write (error_unit, '(a,i0,a,i0)') 'UGRID translator: boundary ', tag(i), ' has unsupported mapbc code ', bc(i)
            call fail('add this code to read_mapbc in ugrid_stream.f90, or change it in '//trim(mapbc_file))
         end select
         code_of(tag(i)) = code
      end do
   end subroutine read_mapbc

   subroutine open_native(name, unit)
      implicit none
      character(len=*), intent(in) :: name
      integer, intent(in) :: unit
      integer :: ios
      open (unit, file=name, form='unformatted', access='stream', status='replace', action='write', iostat=ios)
      if (ios /= 0) call fail('cannot create '//name)
   end subroutine open_native

   subroutine read_integers(uin, pos, isz, swap, lw)
!> one block of UGRID integers, widened to 64 bits in the byte order of this machine
      implicit none
      integer, intent(in) :: uin, isz
      integer(int64), intent(in) :: pos
      logical, intent(in) :: swap
      integer(int64), intent(out) :: lw(:, :)
      integer(int32), allocatable :: w4(:, :)
      integer :: ios
      if (isz == 8) then
         read (uin, pos=pos, iostat=ios) lw
         if (ios /= 0) call fail('unexpected end of the UGRID file')
         if (swap) lw = swap64(lw)
      else
         allocate (w4(size(lw, 1), size(lw, 2)))
         read (uin, pos=pos, iostat=ios) w4
         if (ios /= 0) call fail('unexpected end of the UGRID file')
         if (swap) w4 = swap32(w4)
         lw = int(w4, int64)
      end if
   end subroutine read_integers

   subroutine write_vertices(uin, p_nodes, nn, rsz, swap, ob)
      implicit none
      integer, intent(in) :: uin, rsz, ob
      integer(int64), intent(in) :: p_nodes, nn
      logical, intent(in) :: swap
      integer(int64), allocatable :: r8(:, :)
      integer(int32), allocatable :: r4(:, :), obuf(:, :)
      real(real64) :: xyz(3)
      integer(int64) :: done, id
      integer :: m, k, w, ios, marker

      w = merge(9, 10, ob == 4) ! record: marker, ID, three 64-bit reals, marker, counted in 32-bit words
      marker = ob + 24
      allocate (obuf(w, chunk_records))
      if (rsz == 8) then
         allocate (r8(3, chunk_records))
      else
         allocate (r4(3, chunk_records))
      end if
      call open_native('GRID.vrt', 12)
      done = 0
      do while (done < nn)
         m = int(min(int(chunk_records, int64), nn - done))
         if (rsz == 8) then
            read (uin, pos=p_nodes + done * 24_int64, iostat=ios) r8(:, 1:m)
            if (ios /= 0) call fail('unexpected end of the UGRID file (vertices)')
            if (swap) r8(:, 1:m) = swap64(r8(:, 1:m))
         else
            read (uin, pos=p_nodes + done * 12_int64, iostat=ios) r4(:, 1:m)
            if (ios /= 0) call fail('unexpected end of the UGRID file (vertices)')
            if (swap) r4(:, 1:m) = swap32(r4(:, 1:m))
         end if
         do k = 1, m
            id = done + k
            obuf(1, k) = marker; obuf(w, k) = marker
            if (ob == 4) then
               obuf(2, k) = int(id, int32)
            else
               obuf(2:3, k) = transfer(id, obuf, 2)
            end if
            if (rsz == 8) then
               obuf(w - 6:w - 1, k) = transfer(r8(:, k), obuf, 6)
            else
               xyz = real(transfer(r4(:, k), 1.0_real32, 3), real64)
               obuf(w - 6:w - 1, k) = transfer(xyz, obuf, 6)
            end if
         end do
         write (12) obuf(:, 1:m)
         done = done + m
      end do
      close (12)
   end subroutine write_vertices

   subroutine write_cells(uin, uout, p_start, ncells, npe, map, next_id, nn, isz, swap, ob)
      implicit none
      integer, intent(in) :: uin, uout, npe, map(8), isz, ob
      integer(int64), intent(in) :: p_start, ncells, nn
      integer(int64), intent(inout) :: next_id
      logical, intent(in) :: swap
      integer(int64), allocatable :: lw(:, :)
      integer(int32), allocatable :: obuf(:, :)
      integer(int64) :: done, rec(9)
      integer :: m, k, w, marker

      if (ncells == 0) return
      w = merge(11, 20, ob == 4) ! record: marker, cell ID, eight vertex IDs, marker
      marker = 9 * ob
      allocate (lw(npe, chunk_records), obuf(w, chunk_records))
      done = 0
      do while (done < ncells)
         m = int(min(int(chunk_records, int64), ncells - done))
         call read_integers(uin, p_start + done * int(npe * isz, int64), isz, swap, lw(:, 1:m))
         if (minval(lw(:, 1:m)) < 1 .or. maxval(lw(:, 1:m)) > nn) call fail('cell vertex ID outside the vertex range')
         do k = 1, m
            obuf(1, k) = marker; obuf(w, k) = marker
            rec(1) = next_id + k - 1
            rec(2:9) = lw(map, k)
            if (ob == 4) then
               obuf(2:10, k) = int(rec, int32)
            else
               obuf(2:19, k) = transfer(rec, obuf, 18)
            end if
         end do
         write (uout) obuf(:, 1:m)
         done = done + m
         next_id = next_id + m
      end do
   end subroutine write_cells

   subroutine write_faces(uin, uout, p_start, nfaces, npf, p_tag, next_id, nn, isz, swap, ob, code_of)
      implicit none
      integer, intent(in) :: uin, uout, npf, isz, ob, code_of(:)
      integer(int64), intent(in) :: p_start, nfaces, p_tag, nn
      integer(int64), intent(inout) :: next_id
      logical, intent(in) :: swap
      integer(int64), allocatable :: lw(:, :), tags(:, :)
      integer(int32), allocatable :: obuf(:, :)
      integer(int64) :: done, rec(6)
      integer :: m, k, w, marker

      if (nfaces == 0) return
      w = merge(8, 14, ob == 4) ! record: marker, face ID, four vertex IDs, boundary code, marker
      marker = 6 * ob
      allocate (lw(npf, chunk_records), tags(1, chunk_records), obuf(w, chunk_records))
      done = 0
      do while (done < nfaces)
         m = int(min(int(chunk_records, int64), nfaces - done))
         call read_integers(uin, p_start + done * int(npf * isz, int64), isz, swap, lw(:, 1:m))
         call read_integers(uin, p_tag + (next_id - 1) * int(isz, int64), isz, swap, tags(:, 1:m))
         if (minval(lw(:, 1:m)) < 1 .or. maxval(lw(:, 1:m)) > nn) call fail('boundary vertex ID outside the vertex range')
         if (minval(tags(1, 1:m)) < 1 .or. maxval(tags(1, 1:m)) > size(code_of)) &
            call fail('a boundary face has a tag that is not in the mapbc file')
         do k = 1, m
            obuf(1, k) = marker; obuf(w, k) = marker
            rec(1) = next_id + k - 1
            rec(2:1 + npf) = lw(:, k)
            if (npf == 3) rec(5) = lw(3, k) ! triangle: third vertex repeated
            rec(6) = code_of(tags(1, k))
            if (rec(6) < 0) call fail('a boundary face has a tag that is not in the mapbc file')
            if (ob == 4) then
               obuf(2:7, k) = int(rec, int32)
            else
               obuf(2:13, k) = transfer(rec, obuf, 12)
            end if
         end do
         write (uout) obuf(:, 1:m)
         done = done + m
         next_id = next_id + m
      end do
   end subroutine write_faces

end module ugrid_stream
