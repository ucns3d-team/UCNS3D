module io
   use checkpoint_mpi_io
   use vtk_ghost_output, only: vtk_ghost_initialize, vtk_ghost_write
   use vtk_surface_ghost_output, only: vtk_surface_initialize => vtk_ghost_initialize, &
      vtk_surface_write => vtk_ghost_write
   use mesh_local_cells
   use mesh_local_nodes
   use mesh_mpi_io
   use mpiinfo
   use declaration
   use flow_operations
   use iso_c_binding
   use transform
   implicit none
   private :: cordinates2, cordinates3
contains

   subroutine outwritegridb
      !> @brief
!> this subroutine writes the grid file in tecplot binary format
      use iso_c_binding
      implicit none

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, kmmg
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      if (n .eq. 0) then

         inquire (file='GRID.plt', exist=herev)

         if (herev) then

         else

            nullptr = 0
            debug = 0
            filetype = 1
            visdouble = 1
            imax = imaxn
            jmax = imaxe
            kmax = 0
            ZONETYPE = 5
            soltime = 360.0
            strandid = 0
            parentzn = 0
            isblock = 1
            icellmax = 0
            jcellmax = 0
            kcellmax = 0
            nfconns = 0
            fnmode = 0
            shrconn = 0
            nulchar = char(0)

            ierr = tecini112('simple dataset'//nulchar, &
               & 'x y z'//nulchar, &
               & 'GRID.plt'//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

            ierr = teczne112('grid1'//nulchar, &
               & zonetype, &
               & imax, &
               & jmax, &
               & kmax, &
               & icellmax, &
               & jcellmax, &
               & kcellmax, &
               & soltime, &
               & strandid, &
               & parentzn, &
               & isblock, &
               & nfconns, &
               & fnmode, &
               & 0, &
               & 0, &
               & 0, &
               & null, &
               & null, &
               & null, &
               & shrconn)

            allocate (xbin(imaxn))
            allocate (ybin(imaxn))
            allocate (zbin(imaxn))
            if (binio .eq. 0) then
               open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               do i = 1, imaxn
                  read (96, *) j, x, y, z
                  xbin(i) = x / scaler
                  ybin(i) = y / scaler
                  zbin(i) = z / scaler
               end do
               close (96)
            else
               open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               do i = 1, imaxn
                  read (96) j, x, y, z
                  xbin(i) = x / scaler
                  ybin(i) = y / scaler
                  zbin(i) = z / scaler
               end do
               close (96)
            end if

            ierr = tecdat112(imaxn, xbin, 1)

            ierr = tecdat112(imaxn, ybin, 1)

            ierr = tecdat112(imaxn, zbin, 1)

            deallocate (xbin, ybin, zbin)

            if (binio .eq. 0) then
               open (98, file='GRID.cel', form='formatted', status='old', action='read')
               allocate (icon(8, 1))
               icon = 0
               cv = 0
               do k = 1, imaxe

                  read (98, *) i, icon(1, 1), icon(2, 1), icon(3, 1), icon(4, 1), icon(5, 1), icon(6, 1), icon(7, 1), icon(8, 1)

                  ierr = tecnode112(8, icon)
                  !cv=cv+4

               end do
               close (98)
               !ierr = tecnod112(icon)
               deallocate (icon)
            else
               open (98, file='GRID.cel', form='unformatted', status='old', action='read')
               allocate (icon(8, 1))
               icon = 0
               cv = 0
               do k = 1, imaxe

                  read (98) i, icon(1:8, 1)

                  ierr = tecnode112(8, icon)
                  !cv=cv+4

               end do
               close (98)
               !ierr = tecnod112(icon)
               deallocate (icon)

            end if

            ierr = tecend112()

         end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwritegridb

   subroutine outwritegridb2d
      !> @brief
!> this subroutine writes the grid file in tecplot binary format in 2d
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      if (n .eq. 0) then
         inquire (file='GRID.plt', exist=herev)

         if (herev) then

         else

            nullptr = 0
            debug = 0
            filetype = 1
            visdouble = 1
            imax = imaxn
            jmax = imaxe
            kmax = 0
            ZONETYPE = 3
            soltime = 360.0
            strandid = 0
            parentzn = 0
            isblock = 1
            icellmax = 0
            jcellmax = 0
            kcellmax = 0
            nfconns = 0
            fnmode = 0
            shrconn = 0
            nulchar = char(0)

            ierr = tecini112('simple dataset'//nulchar, &
               & 'x y'//nulchar, &
               & 'GRID.plt'//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

            ierr = teczne112('grid1'//nulchar, &
               & zonetype, &
               & imax, &
               & jmax, &
               & kmax, &
               & icellmax, &
               & jcellmax, &
               & kcellmax, &
               & soltime, &
               & strandid, &
               & parentzn, &
               & isblock, &
               & nfconns, &
               & fnmode, &
               & 0, &
               & 0, &
               & 0, &
               & null, &
               & null, &
               & null, &
               & shrconn)

            allocate (xbin(imaxn))
            allocate (ybin(imaxn))
            if (binio .eq. 0) then
               open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               do i = 1, imaxn
                  read (96, *) j, x, y
                  xbin(i) = x / scaler
                  ybin(i) = y / scaler
               end do
               close (96)
            else
               open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               do i = 1, imaxn
                  read (96) j, x, y
                  xbin(i) = x / scaler
                  ybin(i) = y / scaler
               end do
               close (96)
            end if

            ierr = tecdat112(imaxn, xbin, 1) !!! why not xbin instead of xbin(1) ??

            ierr = tecdat112(imaxn, ybin, 1)

            deallocate (xbin, ybin)

            if (binio .eq. 0) then

               open (98, file='GRID.cel', form='formatted', status='old', action='read')
               allocate (icon(4, 1))
               icon = 0
               cv = 0
               do k = 1, imaxe

                  read (98, *) i, icon(1, 1), icon(2, 1), icon(3, 1), icon(4, 1)

                  ierr = tecnode112(4, icon)
                  !cv=cv+4

               end do
               close (98)
               !ierr = tecnod112(icon)
               deallocate (icon)

            else
               open (98, file='GRID.cel', form='unformatted', status='old', action='read')
               allocate (icon(4, 1))
               icon = 0
               cv = 0
               do k = 1, imaxe

                  read (98) i, icon(1:4, 1)

                  ierr = tecnode112(4, icon)
                  !cv=cv+4

               end do
               close (98)
               !ierr = tecnod112(icon)
               deallocate (icon)

            end if

            ierr = tecend112()

         end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwritegridb2d

   subroutine outwrite3n
      !> @brief
!> this subroutine is solely for debugging
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      kmaxe = xmpielrank(n)

! dumg=kmaxe
! call mpi_barrier(mpi_comm_world,ierror)
!
! call mpi_allreduce(dumg,duml,1,mpi_integer,mpi_max,mpi_comm_world,ierror)
! imaxp=duml

! allocate(icell(imaxe))
! icell=0

! do i=1,kmaxe
!   icell(i)=ielem_ihexgl(i)
! end do

! if (n.eq.0)then
!         allocate(icella(imaxp*isize))
!          icella=0
!
! end if
!
! call mpi_gather(icell,imaxp,mpi_integer,icella,imaxp,mpi_integer,0,mpi_comm_world,ierror)
!
! ! if (n.eq.0)then

! !
! !
! ! end if
!
! call mpi_barrier(mpi_comm_world,ierror)
! deallocate (icell)

      if (n .eq. 0) then

         allocate (xbin(imaxe))
         allocate (variables(8))

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .eq. 3) then
         nvar1 = 2
         if (n .eq. 0) ierr = tecini112('sols1'//nulchar, &
            & 'solution,sols2'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)
      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 5
!       if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = 0.0
!       else
!       soltime = it
!
!       end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

!  allocate(valuesa(imaxp*isize))
!   allocate(xbin(imaxe))
!         valuesa=0.0
!
!  end if
!
!   call mpi_barrier(mpi_comm_world,ierror)
!   allocate(valuess(imaxp))
!   valuess=0.0

!   if (itestcase.lt.3)then
!     do i=1,kmaxe
!       valuess(i)=u_c_val(i,1,1)
!     end do
!
!     call mpi_gather(valuess,imaxp,mpi_double_precision,valuesa,imaxp,mpi_double_precision,0,mpi_comm_world,ierror)
!
!     if (n.eq.0)then
!     do i=1,imaxp*isize
!         if (icella(i).gt.0)then
!         xbin(icella(i))=valuesa(i)
!         end if
!     end do
         if (mesh_distributed) then
            do i = 0, isize - 1
               xbin(xmpi_re(offset(i) + 1:offset(i) + xmpiall(i))) = i
            end do
         else
            xbin(1:imaxe) = xmpie(1:imaxe)
         end if

         ierr = tecdat112(imaxe, xbin, 1)

         ierr = tecdat112(imaxe, xbin, 1)

         ierr = tecend112()
         deallocate (xbin, variables, valuelocation)
      end if

      call mpi_barrier(mpi_comm_world, ierror)
!
!   end if
!
!
!
!
!
!
!
!
!
!
!
!
!
!
!   if (itestcase.ge.3)then
!                           do j=1,nvar1
!
!                                     if (j.eq.1)then
!
!                                     do i=1,kmaxe
!
!                                       valuess(i)=u_c_val(i,1,1)
!                                     end do
!                                     else
!                                     if (j.lt.6)then
!                                     do i=1,kmaxe
!                                       valuess(i)=u_c_val(i,1,j)/u_c_val(i,1,1)
!                                     end do
!                                     end if
!                                     end if
!                                     if (j.eq.6)then
!
!                                       do i=1,kmaxe
!                                                                                         variables(1)=u_c_val(i,1,1)
!                                                                                         variables(2)=(u_c_val(i,1,2)/variables(1))
!                                                                                         variables(3)=(u_c_val(i,1,3)/variables(1))
!                                                                                         variables(4)=(u_c_val(i,1,4)/variables(1))
!                                                                                         variables(5)=u_c_val(i,1,5)
!                                                                             variables(6)=((gamma-1.0))*((variables(5))-0.5*variables(1)*(((variables(2)**2.0)+(variables(3)**2.0)+(variables(4)**2.0))))
!                                                                             valuess(i)=variables(6)
!
!                                     end do
!
!
!                                     end if
!
!                                     if (turbulence.ne.1)then
!                                               if (passivescalar.gt.0)then
!                                                       if (j.eq.7)then
!                                                       do i=1,kmaxe
!                                                         valuess(i)=u_ct_val(i,1,1)
!                                                       end do
!                                                       end if
!                                               end if
!                                     end if
!
!
!                                           if (turbulence.eq.1)then
!                                                                 if (j.eq.7)then
!                                                                                 do i=1,kmaxe
!                                                                                                                 leftv(1:5)=u_c_val(i,1,1:5)
!                                                                                                                 rightv(1:5)=leftv(1:5)
!                                                                                   call sutherlandii(n,leftv,rightv,viscl,laml,pres,rres,gamma,visc,betaas,suther,prandtl)
!                                                                                                   variables(1)=viscl(1)/visc
!                                                                                                   valuess(i)=variables(1)
!                                                                               end do
!                                                                 end if
!                                                                 if (j.eq.8)then
!                                                                   do i=1,kmaxe
!                                       leftv(1:5)=u_c_val(i,1,1:5)
!                                       rightv(1:5)=leftv(1:5)
!                                                         call sutherlandii(n,leftv,rightv,viscl,laml,pres,rres,gamma,visc,betaas,suther,prandtl)
!                                                          eddyfl(1)=ielem_walldist(i)
!                                                           if (turbulencemodel.eq.1)then
!                                                          eddyfl(2)=u_ct_val(i,1,1)*u_c_val(i,1,1)
!                                                          eddyfl(3)=0
!
!                                                           end if
!                                                           if (turbulencemodel.eq.2)then
!                                                          eddyfl(2)=u_ct_val(i,1,1)
!                                                          eddyfl(3)=u_ct_val(i,1,2)
!
!                                                           end if
!                                                         eddyfl(4:6)=rec_grads(i,1,1:3)
!                                                         eddyfl(7:9)=rec_grads(i,2,1:3)
!                                                         eddyfl(10:12)=rec_grads(i,3,1:3)
!                                                         if (turbulencemodel.eq.2)then
!                                                         eddyfl(13:15)=rec_grads(i,4,1:3)
!                                                         eddyfl(16:18)=rec_grads(i,5,1:3)
!                                                         end if
!                                                         eddyfr=eddyfl
!
!                                                         call eddyviscoo(n,viscl,laml,turbmv,etvm,leftv,rightv,eddyfl,eddyfr)
!                                                         variables(8) =  (viscl(3))/visc
!                         valuess(i)=variables(8)
!
!                                                                   end do
!                                                                 end if
!
!                                                         if (turbulencemodel.eq.2)then
!                                                             if ((j.eq.9))then
!                                                               do i=1,kmaxe
!                                                                 valuess(i)=u_ct_val(i,1,1)
!                                                               end do
!
!                                                             end if
!                                                             if ((j.eq.10))then
!                                                               do i=1,kmaxe
!                                                                 valuess(i)=u_ct_val(i,1,2)
!                                                               end do
!
!                                                             end if
!                                                         end if
!
!                                                         if (passivescalar.gt.0)then
!                                                                       if (j.eq.nvar1-1)then
!                                                                     do i=1,kmaxe
!                                                                       valuess(i)=u_ct_val(i,1,turbulenceequations+passivescalar)
!                                                                     end do
!                                                                       end if
!                                                          end if
!
!
!                                           end if !turbulence
!
!
!                                     if (ivortex.eq.1)then
!                                               if (j.eq.nvar1)then
!                                                     do i=1,kmaxe
!                                                       valuess(i)=ielem_vortex(i)
!                                                     end do
!                                             end if
!                                     end if
!
!
!
!
!
!       call mpi_barrier(mpi_comm_world,ierror)
!
!
!     call mpi_gather(valuess,imaxp,mpi_double_precision,valuesa,imaxp,mpi_double_precision,0,mpi_comm_world,ierror)
!
!
! !       print*,"writing output var",j,nvar1,n
!
!
!     if (n.eq.0)then
!     do i=1,imaxp*isize
!         if (icella(i).gt.0)then
!         xbin(icella(i))=valuesa(i)
!         end if
!     end do
!
!     ierr = tecdat112(imaxe,xbin,1)
!     end if
!
!
! !       print*,"writing 1r",n
!
!   end do
!
!
!
!   end if
!   if (n.eq.0)then
!   ierr = tecend112()
!   deallocate(xbin,valuesa,valuelocation,icella)
!   deallocate(out1)
!   end if
!   deallocate (valuess)
!
!
!
!
!
!
!
!
!
!
!
!
!   call mpi_barrier(mpi_comm_world,ierror)
!
!
!
!
!
!
! !
! !     allocate(xbin(imaxe))
! !     allocate(fbin(1,imaxe))
! !
! !
! !     do i=1,1
! !     fbin(i,:)=10.0
! !     end do
! !
! !     do i=1,1
! !     xbin(:)=fbin(i,:)
! !
! !     ierr = tecdat112(imaxe,xbin,1)  !!! why not xbin instead of xbin(1) ??
! !    end do
!
!
!
!
!  deallocate(variables)

   end subroutine outwrite3n

   subroutine movie
      !> @brief
!> this subroutine writes only the 3d solution without the grid in tecplot binary format
      use iso_c_binding
      implicit none
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      allocate (variables(2))

      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "mov_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if
      call mpi_barrier(mpi_comm_world, ierror)

      if (itestcase .eq. 4) then
         nvar1 = 2

         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'v_mag,q'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 5

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(imaxe), xbin2(imaxe))

      else
         allocate (xbin2(1))
      end if

      allocate (valuess(kmaxe))

!   call mpi_barrier(mpi_comm_world,ierror)

      do i = 1, kmaxe

         leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

         call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)

         valuess(i) = sqrt(leftv(2)**2 + leftv(3)**2 + leftv(4)**2)

      end do

      call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, mpi_comm_world, &
         & ierror)
      if (n .eq. 0) then
         do i = 1, imaxe
            xbin(xmpi_re(i)) = xbin2(i)
         end do
         ierr = tecdat112(imaxe, xbin, 1)
      end if

      do i = 1, kmaxe

         valuess(i) = ielem_vortex(i, 1)
      end do

      call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, mpi_comm_world, &
         & ierror)
      if (n .eq. 0) then
         do i = 1, imaxe
            xbin(xmpi_re(i)) = xbin2(i)
         end do
         ierr = tecdat112(imaxe, xbin, 1)
      end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1)
      end if

      deallocate (valuess, variables, xbin2)

   end subroutine movie

   subroutine outwrite3vb
      !> @brief
!> this subroutine writes only the 3d solution without the grid in tecplot binary format
      use iso_c_binding
      implicit none
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      allocate (variables(14))

      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if
      call mpi_barrier(mpi_comm_world, ierror)
      if (itestcase .le. 2) then
         nvar1 = 4
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'solution1,solution2,sten1,sten2'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 8 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,w,energy,pressure,sten1,sten2,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else
            if (multispecies .eq. 1) then
               nvar1 = 10

               if (dg .eq. 1) then
                  nvar1 = 10
                  if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                     & 'density,u,v,w,energy,pressure,species1,species2,vfraction,troubled'//nulchar, &
                     & out1//nulchar, &
                     & '.'//nulchar, &
                     & filetype, &
                     & debug, &
                     & visdouble)

               else

                  if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                     & 'density,u,v,w,energy,pressure,species1,species2,vfraction,aux'//nulchar, &
                     & out1//nulchar, &
                     & '.'//nulchar, &
                     & filetype, &
                     & debug, &
                     & visdouble)

               end if

            else !no multispecies
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 9 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,sten1,sten2,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 5

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(imaxe), xbin2(imaxe))

      else
         allocate (xbin2(1))
      end if

      allocate (valuess(kmaxe))

!   call mpi_barrier(mpi_comm_world,ierror)

      if (itestcase .le. 2) then
         do i = 1, kmaxe

            valuess(i) = u_c_val(i, 1, 1) !0.0

         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         do i = 1, kmaxe

            valuess(i) = ielem_inumneighbours(i)

         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         do i = 1, kmaxe
            valuess(i) = ielem_troubled(i)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         do i = 1, kmaxe
            valuess(i) = ielem_admis(i)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            do i = 1, kmaxe

               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

               call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)
               valuess(i) = leftv(kkd)
               if (kkd .eq. 5) then

                  valuess(i) = u_c_val(i, 1, kkd)

               end if
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if
         end do

         do i = 1, kmaxe

            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(5)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         if (multispecies .eq. 1) then

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 6)
            end do
            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 7)
            end do
            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 8)
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            if (dg .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = ielem_troubled(i)
               end do

               call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                  & mpi_comm_world, ierror)
               if (n .eq. 0) then
                  do i = 1, imaxe
                     xbin(xmpi_re(i)) = xbin2(i)
                  end do
                  ierr = tecdat112(imaxe, xbin, 1)
               end if
            else
               do i = 1, kmaxe
                  valuess(i) = ielem_reduce(i)
               end do

               call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                  & mpi_comm_world, ierror)
               if (n .eq. 0) then
                  do i = 1, imaxe
                     xbin(xmpi_re(i)) = xbin2(i)
                  end do
                  ierr = tecdat112(imaxe, xbin, 1)
               end if

            end if

         else

            if (mood .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = ielem_mood_o(i)
               end do
            else
               do i = 1, kmaxe
                  if (adda .eq. 1) then

                     valuess(i) = ielem_lwcx2(i) !diss!ielem_stencil_dist(i)

                  else
                     valuess(i) = ielem_ggs(i) !wcx(1)!troubled!filtered

                  end if
               end do
            end if

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            do i = 1, kmaxe

               if (adda .eq. 1) then

                  valuess(i) = ielem_diss(i)
               else

                  valuess(i) = ielem_full(i) !wcx(1)!ielem_admis(i)
               end if
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

         end if

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               !%inumneighbours
               valuess(i) = ielem_vortex(i, 1)
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)
                  if (n .eq. 0) then
                     do i = 1, imaxe
                        xbin(xmpi_re(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(imaxe, xbin, 1)
                  end if

               end do
            end if

         end if

      end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1)
      end if

      deallocate (valuess, variables, xbin2)

   end subroutine outwrite3vb

   subroutine outwritetec3dbp
      !> @brief
!> this subroutine writes only the 3d solution without the grid in tecplot binary format
      use iso_c_binding
      implicit none
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2, xbin3
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      allocate (variables(15), icon(8, 1))

      kmaxe = xmpielrank(n)

      nullptr = 0
      debug = 0
      filetype = 0
      visdouble = 1

      nulchar = char(0)

      write (proc3, fmt='(i10)') it
      write (proc5, fmt='(i10)') n
      !proc4=".plt"
      outfile = "OUT_"//trim(adjustl(proc3))//"_"//trim(adjustl(proc5))//".plt" !//trim(adjustl(proc4))
      itgfd = len_trim(outfile)
      allocate (character(len=itgfd) :: out1)
      out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      if (itestcase .le. 2) then
         nvar1 = 7
         ierr = tecini112('sols'//nulchar, &
            & 'x,y,z,solution1,solution2,sten1,sten2'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 11 + passivescalar
         if (passivescalar .gt. 0) then
            ierr = tecini112('sols'//nulchar, &
               & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else
            if (multispecies .eq. 1) then
               nvar1 = 12
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,species1,species2,vfraction'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            else
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 12 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      allocate (valuelocation(nvar1))

      imax = kmaxn
      jmax = kmaxe
      kmax = 0
      ZONETYPE = 5

      soltime = t

      strandid = 1
      parentzn = 0
      isblock = 1
      icellmax = 0
      jcellmax = 0
      kcellmax = 0
      nfconns = 0
      fnmode = 0
      shrconn = 0

      valuelocation(:) = 0
      valuelocation(1:3) = 1

      ierr = teczne112('grid2'//nulchar, &
         & zonetype, &
         & imax, &
         & jmax, &
         & kmax, &
         & icellmax, &
         & jcellmax, &
         & kcellmax, &
         & soltime, &
         & strandid, &
         & parentzn, &
         & isblock, &
         & nfconns, &
         & fnmode, &
         & 0, &
         & 0, &
         & 0, &
         & null, &
         & valuelocation, &
         & null, &
         & shrconn)

      allocate (xbin(kmaxn), xbin2(kmaxn), xbin3(kmaxn))

      allocate (valuess(kmaxe))

      do i = 1, kmaxn
         xbin(i) = inoder4_cord(1, i);
         xbin2(i) = inoder4_cord(2, i);
         xbin3(i) = inoder4_cord(3, i)

      end do

      ierr = tecdat112(kmaxn, xbin, 1)

      ierr = tecdat112(kmaxn, xbin2, 1)

      ierr = tecdat112(kmaxn, xbin3, 1)

      if (itestcase .le. 2) then
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, 1, 1) !0.0
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = n
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = ielem_inumneighbours(i) !%stencil_dist
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = ielem_admis(i)
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            do i = 1, kmaxe
               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
               call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)
               valuess(i) = leftv(kkd)
               if (kkd .eq. 5) then
                  valuess(i) = u_c_val(i, 1, kkd) !/u_c_val(1,1,i)
               end if
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end do

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(5)
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         if (multispecies .eq. 1) then

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 6)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 7)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 8)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         else

            if (mood .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = ielem_mood_o(i)
               end do
            else
!                 do i=1,kmaxe
!                 valuess(i)=ielem_condition(i)!ielem_stencil_dist(i)
!                 end do
            end if

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = ielem_admis(i)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end if

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               !%inumneighbours
               valuess(i) = ielem_vortex(i, 1)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  ierr = tecdat112(kmaxe, valuess, 1)

               end do
            end if

         end if

      end if

      do i = 1, kmaxe
         icon(1:8, 1) = el_connect(i, 1:8)
         ierr = tecnode112(8, icon)
      end do

      ierr = tecend112()
      deallocate (xbin, valuelocation, out1, xbin2, xbin3, icon)

      deallocate (valuess, variables)

   end subroutine outwritetec3dbp

   subroutine outwritetec3dbpav
      !> @brief
!> this subroutine writes only the 3d solution without the grid in tecplot binary format
      use iso_c_binding
      implicit none
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2, xbin3
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      allocate (variables(15), icon(1, 8))

      kmaxe = xmpielrank(n)

      nullptr = 0
      debug = 0
      filetype = 0
      visdouble = 1

      nulchar = char(0)

      write (proc3, fmt='(i10)') it
      write (proc5, fmt='(i10)') n
      !proc4=".plt"
      outfile = "OUT_"//trim(adjustl(proc3))//"_"//trim(adjustl(proc5))//".plt" !//trim(adjustl(proc4))
      itgfd = len_trim(outfile)
      allocate (character(len=itgfd) :: out1)
      out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      if (itestcase .le. 2) then
         nvar1 = 7
         ierr = tecini112('sols'//nulchar, &
            & 'x,y,z,solution1,solution2,sten1,sten2'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 11 + passivescalar
         if (passivescalar .gt. 0) then
            ierr = tecini112('sols'//nulchar, &
               & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else
            if (multispecies .eq. 1) then
               nvar1 = 12
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,species1,species2,vfraction'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            else
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 12 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,passivescalar,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               ierr = tecini112('sols'//nulchar, &
                  & 'x,y,z,density,u,v,w,energy,pressure,sten1,sten2,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      allocate (valuelocation(nvar1))

      imax = kmaxn
      jmax = kmaxe
      kmax = 0
      ZONETYPE = 5

      soltime = t

      strandid = 1
      parentzn = 0
      isblock = 1
      icellmax = 0
      jcellmax = 0
      kcellmax = 0
      nfconns = 0
      fnmode = 0
      shrconn = 0

      valuelocation(:) = 0
      valuelocation(1:3) = 1

      ierr = teczne112('grid2'//nulchar, &
         & zonetype, &
         & imax, &
         & jmax, &
         & kmax, &
         & icellmax, &
         & jcellmax, &
         & kcellmax, &
         & soltime, &
         & strandid, &
         & parentzn, &
         & isblock, &
         & nfconns, &
         & fnmode, &
         & 0, &
         & 0, &
         & 0, &
         & null, &
         & valuelocation, &
         & null, &
         & shrconn)

      allocate (xbin(kmaxn), xbin2(kmaxn), xbin3(kmaxn))

      allocate (valuess(kmaxe))

      do i = 1, kmaxn
         xbin = inoder4_cord(1, i);
         xbin2 = inoder4_cord(2, i);
         xbin3 = inoder4_cord(3, i)
      end do

      ierr = tecdat112(kmaxn, xbin, 1)

      ierr = tecdat112(kmaxn, xbin2, 1)

      ierr = tecdat112(kmaxn, xbin3, 1)

      if (itestcase .le. 2) then
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, 1, 1) !0.0
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = n
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = ielem_inumneighbours(i) !%stencil_dist
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         do i = 1, kmaxe
            valuess(i) = ielem_admis(i)
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            do i = 1, kmaxe
               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
               call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)
               valuess(i) = leftv(kkd)
               if (kkd .eq. 5) then
                  valuess(i) = u_c_val(i, 1, kkd) !/u_c_val(1,1,i)
               end if
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end do

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(5)
         end do

         ierr = tecdat112(kmaxe, valuess, 1)

         if (multispecies .eq. 1) then

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 6)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 7)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 8)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         else

            if (mood .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = ielem_mood_o(i)
               end do
            else
!                 do i=1,kmaxe
!                 valuess(i)=ielem_condition(i)!ielem_stencil_dist(i)
!                 end do
            end if

            ierr = tecdat112(kmaxe, valuess, 1)

            do i = 1, kmaxe
               valuess(i) = ielem_admis(i)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end if

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               !%inumneighbours
               valuess(i) = ielem_vortex(i, 1)
            end do

            ierr = tecdat112(kmaxe, valuess, 1)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  ierr = tecdat112(kmaxe, valuess, 1)

               end do
            end if

         end if

      end if

      do i = 1, kmaxe
         icon(1, 1:8) = el_connect(i, 1:8)
         ierr = tecnode112(8, icon)
      end do

      ierr = tecend112()
      deallocate (xbin, valuelocation, out1, xbin2, xbin3, icon)

      deallocate (valuess, variables)

   end subroutine outwritetec3dbpav

   subroutine outwrite3v
!> @brief
!> this subroutine writes only the 3d solution without the grid in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(10))

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then
! write(1000+n,*)icella(:)
!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)
         open (97, file=outfile, form='formatted', status='new', action='write')

      end if
      call mpi_barrier(mpi_comm_world, ierror)
      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
            end if

         else

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure"'
               write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 7 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","VORTEX","K","OMEGA"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) &
                     & '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED, &
                     &[9] = CELLCENTERED,[10] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","VORTEX","MU"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED, [9] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","VORTEX"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED)'
               end if

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","VORTEX","K","OMEGA"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","VORTEX","MU"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","VORTEX"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
               end if

            end if

         end if

      end if

      if (n .eq. 0) then
         write (97, *) ', solutiontime=', t
      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         valuelocation(:) = 0

         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe))
         valuesa = zero

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = zero

      if (itestcase .le. 2) then
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, 1, 1) !0.0
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do

            write (97, *) xbin(1:imaxe)

         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, kkd)
               if ((kkd .ge. 2) .and. (kkd .le. 4)) then
                  valuess(i) = u_c_val(i, 1, kkd) / u_c_val(i, 1, 1)
               end if
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(5)
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               valuess(i) = ielem_vortex(i, 1)
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:imaxe)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

      if (n .eq. 0) then
         close (97)
         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwrite3v

   subroutine outwrite3v2d
!> @brief
!> this subroutine writes only the 2d solution without the grid in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, i_dof
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(10))

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)
         open (97, file=outfile, form='formatted', status='new', action='write')

      end if
      call mpi_barrier(mpi_comm_world, ierror)
      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 5 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if

         else

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure"'
               write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED)'
            end if

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 7 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","K","OMEGA"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED, [9] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","MU"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
               end if

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","VORTEX","K","OMEGA"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","VORTEX","MU"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","VORTEX"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
               end if

            end if

         end if

      end if

      if (n .eq. 0) then
         write (97, *) ', solutiontime=', t
      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         valuelocation(:) = 0

         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe))
         valuesa = zero

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = zero

      if (itestcase .le. 2) then
         if (dg == 1) then
!         do i_dof = 1, ielem_idegfree(iconsidered) + 1
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 1) !u_c_val(1,1,i)%valdg(1,1,1)
            end do
!         end do

         else
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 1) !0.0
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do

            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      else if (itestcase .ge. 3) then
         do kkd = 1, 4
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, kkd)
               if ((kkd .ge. 2) .and. (kkd .le. 3)) then
                  valuess(i) = u_c_val(i, 1, kkd) / u_c_val(i, 1, 1)
               end if
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(4)
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               valuess(i) = ielem_vortex(i, 1)
            end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:imaxe)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:imaxe)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

      if (n .eq. 0) then
         close (97)
         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwrite3v2d

   subroutine outwrite3vb2d
!> @brief
!> this subroutine writes only the 2d solution without the grid in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(10))

      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .le. 2) then
         nvar1 = 4
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'sol1,sol2,sten1,sten2'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 8 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,energy,pressure,sten1,sten2,slope,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else
            if (multispecies .eq. 1) then
               nvar1 = 9
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,species1,species2,vf,aux'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            else
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,slope'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 9 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,passivescalar,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,passivescalar,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,passivescalar,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,vortex,k,omega'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,vortex,mu'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,sten1,sten2,vortex'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 3

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(1:imaxe), xbin2(1:imaxe))
      else
         allocate (xbin2(1))
      end if

      allocate (valuess(1:kmaxe))

      if (itestcase .le. 2) then
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, 1, 1) !0.0
         end do

         call mpi_gatherv(valuess(1:kmaxe), kmaxe, mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do

            ierr = tecdat112(imaxe, xbin, 1)
         end if

         do i = 1, kmaxe

            valuess(i) = ielem_troubled(i)

         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         do i = 1, kmaxe
            valuess(i) = ielem_wcx(i) !ielem_admis(i)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         if (initcond .eq. 0) then
!      do i=1,kmaxe
!       valuess(i)=rec_cond(1,i)
!     end do
         else
            do i = 1, kmaxe
               valuess(i) = ielem_wcx(i) !ielem_stencil_dist(i)
            end do
         end if

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 4
            do i = 1, kmaxe

               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(kkd)
               if (kkd .eq. 4) then

                  valuess(i) = u_c_val(i, 1, kkd)

               end if
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if
         end do

         do i = 1, kmaxe

            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(4)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         if (multispecies .eq. 1) then
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 5)
            end do
         else
            do i = 1, kmaxe
               valuess(i) = ielem_full(i) !admis
            end do
         end if
         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if
         if (multispecies .eq. 1) then
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, 6)
            end do
         else
            if (mood .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = ielem_mood_o(i)
               end do
            else

               do i = 1, kmaxe
                  valuess(i) = ielem_troubled(i)
               end do
            end if
         end if

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         if (passivescalar .gt. 0) then
            do i = 1, kmaxe
               valuess(i) = u_ct_val(i, 1, turbulenceequations + passivescalar)
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

         end if

         if (itestcase .eq. 3) then
            if (multispecies .eq. 1) then
               do i = 1, kmaxe
                  valuess(i) = u_c_val(i, 1, 7)
               end do
            else
               do i = 1, kmaxe
                  valuess(i) = ielem_wcx(i) !vortex(1)
               end do
            end if

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            if (multispecies .eq. 1) then
               if (mood .eq. 1) then
                  do i = 1, kmaxe
                     valuess(i) = ielem_mood_o(i)
                  end do
                  call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)
                  if (n .eq. 0) then
                     do i = 1, imaxe
                        xbin(xmpi_re(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(imaxe, xbin, 1)
                  end if
               else
                  do i = 1, kmaxe
                     valuess(i) = ielem_reduce(i)
                  end do
                  call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)
                  if (n .eq. 0) then
                     do i = 1, imaxe
                        xbin(xmpi_re(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(imaxe, xbin, 1)
                  end if

               end if
            end if
         end if

         if (itestcase .eq. 4) then
            do i = 1, kmaxe
               valuess(i) = ielem_ggs(i) !vortex(1)
            end do

            call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxe
                  xbin(xmpi_re(i)) = xbin2(i)
               end do
               ierr = tecdat112(imaxe, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  do i = 1, kmaxe
                     valuess(i) = u_ct_val(i, 1, kkd)
                  end do

                  call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxe
                        xbin(xmpi_re(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(imaxe, xbin, 1)
                  end if
               end do
            end if

         end if

      end if

!     read_ucns

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1)
      end if

      deallocate (valuess, variables, xbin2)

   end subroutine outwrite3vb2d

   subroutine checkres
!> @brief
!> this subroutine checks the presence of restart file
      implicit none
      logical :: here
      integer :: i, j, k, l, iter, dip
      character(len=20) :: proc, restfile

      restfile = 'RESTART.dat'
      call mpi_barrier(mpi_comm_world, ierror)
      inquire (file=restfile, exist=here)
      if (here) then
         open (1083 + n, file=restfile, form='unformatted', status='old', action='read', access='stream')
         dip = 1
         if (ires_unsteady .eq. 1) then
            read (1083 + n, pos=dip) iter

            dip = dip + 4
            read (1083 + n, pos=dip) res_time
            dip = dip + 8
            if (initcond .eq. 95) then
               read (1083 + n, pos=dip) taylor
            end if
         else
            read (1083 + n, pos=dip) iter
         end if
         restart = iter
         close (1083 + n)
      else
         restart = 0
         average_restart = 0
         res_time = 0.00
      end if

      if (n .eq. 0) then
         print *, "restarting", iter, res_time, restart

      end if

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine checkres

   subroutine check_big_mesh_support(n)
!> @brief
!> meshes whose global cell or vertex IDs do not fit a default (32-bit) integer are only supported
!> by the distributed mesh path and the partitioned output; every other path keeps global-size
!> arrays or 32-bit global indices and is refused here, before any of that code can run.
!> the same restrictions apply when UCNS3D_GID_TEST_SHIFT is set, so that a small mesh
!> exercises exactly the code a very big mesh would use.
      implicit none
      integer, intent(in) :: n
      big_mesh_ids = imaxe > int(huge(0), gid) .or. imaxn > int(huge(0), gid) .or. mesh_id_shift /= 0_gid
      if (.not. big_mesh_ids) return
      if (.not. mesh_enabled) call mesh_fail( &
         'meshes beyond 2^31-1 cells or vertices need binary GRID files and the ParMETIS partitioner (code 6)')
      if (iperiodicity == 1) call mesh_fail( &
         'meshes beyond 2^31-1 cells or vertices are not supported with periodic boundaries')
      if (tecplot /= 6) call mesh_fail( &
         'meshes beyond 2^31-1 cells or vertices need the partitioned output (output format 6)')
      if (dimensiona == 2 .and. (imaxe > int(huge(0) / 256, gid) .or. averaging == 1)) &
         call mesh_fail( &
         'the 2D checkpoint files use 32-bit offsets: this 2D mesh is too big, or averaging is not supported with it')
      if (n == 0) then
         open (63, file='history.txt', form='formatted', action='write', position='append')
         write (63, '(a,i0,a,i0,a,i0)') ' 64-bit global IDs active: cells ', imaxe, ', vertices ', imaxn, &
            ', test shift ', mesh_id_shift
         close (63)
      end if
   end subroutine check_big_mesh_support

   subroutine open_arbitrary(n, imaxe, imaxn, imaxb)
!> @brief
!> this subroutine opens the grid files and establishes the number of cells, nodes, boundary conditions
      implicit none
      integer(gid), intent(inout) :: imaxe, imaxn
      integer, intent(inout) :: imaxb
      integer :: i, j, k, ios, iox, ioz, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, ioy
      real :: ix1, ix2, ix3
      character(len=12) :: proc, vrtfile, celfile, bndfile
      integer, allocatable, dimension(:) :: isent
      integer, intent(in) :: n
      call mesh_start(dimensiona, binio, emetis, imaxe, imaxn, imaxb)
      if (mesh_enabled) return
      write (proc, fmt='(i10)') n
      celfile = 'GRID.cel'
      vrtfile = 'GRID.vrt'
      bndfile = 'GRID.bnd'

      allocate (isent(3))

      if (n .eq. 0) then

         if (binio .eq. 0) then

            open (8, file=celfile, form='formatted', status='old', action='read', iostat=ios)
            open (9, file=vrtfile, form='formatted', status='old', action='read', iostat=iox)
            open (10, file=bndfile, form='formatted', status='old', action='read', iostat=ioy)
            i = 0
            j = 0
            k = 0

            do
               read (8, *, iostat=ios) i
               if (ios .ne. 0) then
                  exit
               end if

            end do
            imaxe = i
            do
               read (9, *, iostat=iox) j
               if (iox .ne. 0) then
                  exit
               end if

            end do
            imaxn = j
            do
               read (10, *, iostat=ioy) k
               if (ioy .ne. 0) then
                  exit
               end if

            end do
            imaxb = k
         else

            open (8, file=celfile, form='unformatted', status='old', action='read', iostat=ios)
            open (9, file=vrtfile, form='unformatted', status='old', action='read', iostat=iox)
            open (10, file=bndfile, form='unformatted', status='old', action='read', iostat=ioy)
            i = 0
            j = 0
            k = 0

            if (dimensiona .eq. 3) then
               do
                  read (8, iostat=ios) i, i1, i2, i3, i4, i5, i6, i7, i8
                  if (ios .ne. 0) then
                     exit
                  end if

               end do

               imaxe = i

               do
                  read (9, iostat=iox) j, ix1, ix2, ix3
                  if (iox .ne. 0) then
                     exit
                  end if

               end do
               imaxn = j
               do
                  read (10, iostat=ioy) k, i1, i2, i3, i4, i5
                  if (ioy .ne. 0) then
                     exit
                  end if

               end do
               imaxb = k
            end if

            if (dimensiona .eq. 2) then
               do
                  read (8, iostat=ios) i, i1, i2, i3, i4
                  if (ios .ne. 0) then
                     exit
                  end if

               end do

               imaxe = i

               do
                  read (9, iostat=iox) j, ix1, ix2
                  if (iox .ne. 0) then
                     exit
                  end if

               end do
               imaxn = j
               do
                  read (10, iostat=ioy) k, i1, i2, i3, i4, i5
                  if (ioy .ne. 0) then
                     exit
                  end if

               end do
               imaxb = k
            end if

         end if

         close (8)
         close (9)
         close (10)

         isent(1) = imaxe
         isent(2) = imaxn
         isent(3) = imaxb

      end if
      call mpi_bcast(isent, 3, mpi_integer, 0, mpi_comm_world, ierror)

      call mpi_barrier(mpi_comm_world, ierror)
      imaxe = isent(1)
      imaxn = isent(2)
      imaxb = isent(3)
      deallocate (isent)

   end subroutine open_arbitrary

   subroutine open_input1(n, itt)
!> @brief
!> this subroutine opens the parameter file
      implicit none
      integer, intent(inout) :: itt
      integer, intent(in) :: n
      character(len=12) :: vrtfile, celfile
!                 celfile='GRID.cel'
!                 vrtfile='GRID.vrt'
!                 if (binio.eq.0)then
!                 open(8,file=celfile,form='formatted',status='old',action='read')
!                 open(9,file=vrtfile,form='formatted',status='old',action='read')
!                 else
      open (15, file='UCNS3D.DAT', form='formatted', status='old', action='read')
   end subroutine open_input1

   subroutine close_input1(n, itt)
!> @brief
!> this subroutine closes the parameter file
      implicit none
      integer, intent(inout) :: itt
      integer, intent(in) :: n
!          close(8)
!          close(9)
      close (15)
   end subroutine close_input1

   subroutine open_input(n, itt)
!> @brief
!> this subroutine opens the grid files
      implicit none
      integer, intent(inout) :: itt
      integer, intent(in) :: n
      character(len=12) :: vrtfile, celfile
      celfile = 'GRID.cel'
      vrtfile = 'GRID.vrt'
      if (binio .eq. 0) then
         open (8, file=celfile, form='formatted', status='old', action='read')
         open (9, file=vrtfile, form='formatted', status='old', action='read')
      else
         open (8, file=celfile, form='unformatted', status='old', action='read')
         open (9, file=vrtfile, form='unformatted', status='old', action='read')
      end if
   end subroutine open_input

   subroutine close_input(n, itt)
!> @brief
!> this subroutine closes the grid files
      implicit none
      integer, intent(inout) :: itt
      integer, intent(in) :: n
      close (8)
      close (9)

   end subroutine close_input

   subroutine read_input_mpi(rank, scale)
      implicit none
      integer, intent(in) :: rank
      real, intent(in) :: scale
      integer :: i, j, k, nn, shape, faces, needed, remote, count_remote
      integer(gid) :: nodes(8), id
      integer, allocatable :: ptr(:)
      integer(gid), allocatable :: ids(:), cells(:)
      real, allocatable :: xyz(:, :)
      real :: lo(3), hi(3), glo(3), ghi(3), started, elapsed, slowest
      started = MPI_Wtime()
      call mesh_prepare(xmpie)
      if (size(mesh_cells, 2) /= xmpielrank(rank)) call mesh_fail('redistributed cell count mismatch')
      needed = 0
      do i = 1, size(mesh_cells, 2)
         call mesh_cell_nodes(mesh_cells(:, i), nodes, nn, shape, faces)
         ielem_ihexgl(i) = mesh_cells(1, i)
         ielem_ishape(i) = shape
         ielem_nonodes(i) = nn
         ielem_ifca(i) = faces
         ielem_nodes(1:nn, i) = nodes(1:nn)
      end do
      if (iperiodicity /= 1) then
         call local_nodes_init(ielem_nodes, ielem_nonodes, scale)
         ids = node_ids; needed = size(ids); xyz = node_xyz
         call local_nodes_remote(xmpie)
      else
      allocate(dinoder(imaxn), dinoder2(imaxn))
      dinoder%itor = 0; dinoder2%numberofneib = 0
      do i = 1, size(mesh_cells, 2)
         nn = ielem_nonodes(i); nodes = 0; nodes(1:nn) = ielem_nodes(1:nn, i)
         do j = 1, nn
            id = nodes(j)
            if (dinoder(id)%itor == 0) needed = needed + 1
            dinoder(id)%itor = int(id)
         end do
      end do
      allocate(ids(needed)); k = 0
      do i = 1, imaxn
         if (dinoder(i)%itor == 0) cycle
         k = k + 1; ids(k) = i
      end do
      call mesh_vertices(ids, xyz)
      xyz = xyz / scale
      end if
      lo = tolbig; hi = -tolbig
      do i = 1, needed
         id = ids(i)
         if (.not. local_nodes_enabled) then
            allocate(dinoder(id)%cord(dimensiona))
            dinoder(id)%cord = xyz(1:dimensiona, i)
         end if
         lo(1:dimensiona) = min(lo(1:dimensiona), xyz(1:dimensiona, i))
         hi(1:dimensiona) = max(hi(1:dimensiona), xyz(1:dimensiona, i))
      end do
      call MPI_Allreduce(lo, glo, 3, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierror)
      call MPI_Allreduce(hi, ghi, 3, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierror)
      xmin(rank) = glo(1); ymin(rank) = glo(2); zmin(rank) = glo(3)
      xmax(rank) = ghi(1); ymax(rank) = ghi(2); zmax(rank) = ghi(3)
      if (dimensiona == 3 .and. .not. local_nodes_enabled) then
         call mesh_incidence(ids, ptr, cells)
         do i = 1, needed
            id = ids(i); count_remote = 0
            do j = ptr(i), ptr(i + 1) - 1
               if (xmpie(cells(j)) /= rank) count_remote = count_remote + 1
            end do
            allocate(dinoder2(id)%xne(1)); dinoder2(id)%xne(1) = count_remote
            if (count_remote == 0) cycle
            allocate(dinoder2(id)%xneib(count_remote)); remote = 0
            do j = ptr(i), ptr(i + 1) - 1
               if (xmpie(cells(j)) == rank) cycle
               remote = remote + 1
               dinoder2(id)%xneib(remote) = int(cells(j))
            end do
         end do
      end if
      if (mesh_distributed) call cells_seed()
      xper = xmax(rank) - xmin(rank); yper = ymax(rank) - ymin(rank); zper = zmax(rank) - zmin(rank)
      elapsed = MPI_Wtime() - started
      call MPI_Allreduce(elapsed, slowest, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierror)
      if (rank == 0) then
         open(63, file='history.txt', form='formatted', action='write', position='append')
         write(63, *) xper, yper, zper, 'periodics'
         write(63, *) 'min', xmin(rank), ymin(rank), zmin(rank)
         write(63, *) 'max', xmax(rank), ymax(rank), zmax(rank)
         write(63, *) 'MPI mesh redistribution + vertex/adjacency loading seconds', slowest
         close(63)
      end if
   end subroutine read_input_mpi

   subroutine read_input_period_mpi(scale)
      implicit none
      real, intent(in) :: scale
      integer(gid), allocatable :: ids(:)
      real, allocatable :: xyz(:, :)
      integer :: i, k, needed
      needed = 0
      do i = 1, imaxn
         if (dinoder(i)%itor > 0 .and. dinoder2(i)%numberofneib == 0) needed = needed + 1
      end do
      allocate(ids(needed)); k = 0
      do i = 1, imaxn
         if (dinoder(i)%itor <= 0 .or. dinoder2(i)%numberofneib /= 0) cycle
         k = k + 1; ids(k) = i
      end do
      call mesh_vertices(ids, xyz)
      do i = 1, needed
         allocate(dinoder(ids(i))%cord(dimensiona))
         dinoder(ids(i))%cord = xyz(1:dimensiona, i) / scale
      end do
   end subroutine read_input_period_mpi

   subroutine read_input(n, xmpielrank, xmpinrank, xmpie, xmpin, dinode, imaxn, imaxe, imaxb, xmpinnumber, scaler, dinoder)
!> @brief
!> this subroutine reads all the data from the grid files
      implicit none
      type(anode_ne), allocatable, dimension(:), intent(inout) :: dinoder
      type(anode_number), allocatable, dimension(:, :), intent(inout) :: dinode
      integer, allocatable, dimension(:, :, :), intent(inout) :: xmpinnumber
      integer, intent(in) :: n
      integer(gid), intent(in) :: imaxn, imaxe
      integer, allocatable, dimension(:), intent(in) :: xmpie, xmpin
      integer, allocatable, dimension(:), intent(in) :: xmpielrank, xmpinrank
      integer, intent(inout) :: imaxb
      real, intent(inout) :: scaler
      integer, allocatable, dimension(:) :: nodep, nodec
      integer :: i, j, ji, k, lm, iex, kmaxn, kk, kmaxe, print_out, kk2, shap, nodal, iftrue, kxk2
      integer, dimension(8) :: idv
      integer :: it1, it2, it3, it4, it5, it6, it7, it8, itx, inx, it55, in, out
      real :: x, y, z

      if (mesh_enabled) then
         call read_input_mpi(n, scaler)
         return
      end if
      kk = 0; i = 0; j = 0; lm = 0; kk2 = 1
      xmin(n) = tolbig; ymin(n) = tolbig; zmin(n) = tolbig
      xmax(n) = -tolbig; ymax(n) = -tolbig; zmax(n) = -tolbig
      call open_input(n, itt)
      !open(82,file="grid.epart",form='formatted',status='old',action='read')
      kmaxe = xmpielrank(n)

      if (dimensiona .eq. 3) then

         allocate (dinoder(imaxn))
         allocate (dinoder2(imaxn))
         dinoder2(1:imaxn)%numberofneib = 0
         dinoder(1:imaxn)%itor = 0

         if (binio .eq. 0) then

            do j = 1, imaxe

               if (xmpie(j) .eq. n) then

                  kk = kk + 1

                  read (8, *) itx, idv(1), idv(2), idv(3), idv(4), idv(5), idv(6), idv(7), idv(8)

                  do kxk2 = 1, 8
                     dinoder(idv(kxk2))%itor = idv(kxk2)

                  end do

                  ielem_ihexgl(kk) = itx
                  if ((idv(5) .ne. idv(6)) .and. (idv(6) .ne. idv(7)) .and. (idv(7) .ne. idv(8)) .and. (idv(3) .ne. idv(4))) then
                     shap = 1; nodal = 8
                     ielem_ishape(kk) = shap
                     ielem_ifca(kk) = 6
                     ielem_nonodes(kk) = nodal
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)
                  end if
                  if ((idv(3) .eq. idv(4)) .and. (idv(5) .eq. idv(6)) .and. (idv(6) .eq. idv(7)) .and. (idv(7) .eq. idv(8))) then
                     shap = 2; nodal = 4 !tetrahedral element
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 4
                     ielem_nodes(1:3, kk) = idv(1:3)
                     ielem_nodes(4, kk) = idv(5)
                  end if
                  if ((idv(3) .ne. idv(4)) .and. (idv(5) .eq. idv(6)) .and. (idv(6) .eq. idv(7)) .and. (idv(7) .eq. idv(8))) then
                     shap = 3; nodal = 5 !pyramidal element
                     ielem_ishape(kk) = shap
                     ielem_ifca(kk) = 5
                     ielem_nonodes(kk) = nodal
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)
                  end if
                  if ((idv(3) .eq. idv(4)) .and. (idv(5) .ne. idv(6)) .and. (idv(7) .eq. idv(8))) then
                     shap = 4; nodal = 6 !prism element
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 5
                     ielem_nodes(1:3, kk) = idv(1:3)
                     ielem_nodes(4:6, kk) = idv(5:7)
                  end if

               else
                  read (8, *)

               end if
            end do
         else
            do j = 1, imaxe

               if (xmpie(j) .eq. n) then

                  kk = kk + 1

                  read (8) itx, idv(1), idv(2), idv(3), idv(4), idv(5), idv(6), idv(7), idv(8)

                  do kxk2 = 1, 8
                     dinoder(idv(kxk2))%itor = idv(kxk2)

                  end do
                  ielem_ihexgl(kk) = itx
                  if ((idv(5) .ne. idv(6)) .and. (idv(6) .ne. idv(7)) .and. (idv(7) .ne. idv(8)) .and. (idv(3) .ne. idv(4))) then
                     shap = 1; nodal = 8
                     ielem_ishape(kk) = shap
                     ielem_ifca(kk) = 6
                     ielem_nonodes(kk) = nodal
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)
                  end if
                  if ((idv(3) .eq. idv(4)) .and. (idv(5) .eq. idv(6)) .and. (idv(6) .eq. idv(7)) .and. (idv(7) .eq. idv(8))) then
                     shap = 2; nodal = 4 !tetrahedral element
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 4
                     ielem_nodes(1:3, kk) = idv(1:3)
                     ielem_nodes(4, kk) = idv(5)
                  end if
                  if ((idv(3) .ne. idv(4)) .and. (idv(5) .eq. idv(6)) .and. (idv(6) .eq. idv(7)) .and. (idv(7) .eq. idv(8))) then
                     shap = 3; nodal = 5 !pyramidal element
                     ielem_ishape(kk) = shap
                     ielem_ifca(kk) = 5
                     ielem_nonodes(kk) = nodal
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)
                  end if
                  if ((idv(3) .eq. idv(4)) .and. (idv(5) .ne. idv(6)) .and. (idv(7) .eq. idv(8))) then
                     shap = 4; nodal = 6 !prism element
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 5
                     ielem_nodes(1:3, kk) = idv(1:3)
                     ielem_nodes(4:6, kk) = idv(5:7)
                  end if

               else
                  read (8) itx, idv(1), idv(2), idv(3), idv(4), idv(5), idv(6), idv(7), idv(8)

               end if
            end do

         end if

      else

         allocate (dinoder(imaxn))
         allocate (dinoder2(imaxn))
         dinoder2(:)%numberofneib = 0
         dinoder(:)%itor = 0

         if (binio .eq. 0) then

            do j = 1, imaxe

               if (xmpie(j) .eq. n) then

                  kk = kk + 1

                  read (8, *) itx, idv(1), idv(2), idv(3), idv(4)
                  do kxk2 = 1, 4
                     dinoder(idv(kxk2))%itor = idv(kxk2)

                  end do
                  ielem_ihexgl(kk) = itx
                  if ((idv(3) .ne. idv(4))) then
                     shap = 5; nodal = 4 !quadrilateral
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 4
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)

                  else

                     shap = 6; nodal = 3 !triangular
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 3
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)

                  end if

               else
                  read (8, *)

               end if
            end do
         else

            do j = 1, imaxe

               if (xmpie(j) .eq. n) then

                  kk = kk + 1

                  read (8) itx, idv(1), idv(2), idv(3), idv(4)
                  do kxk2 = 1, 4
                     dinoder(idv(kxk2))%itor = idv(kxk2)

                  end do
                  ielem_ihexgl(kk) = itx
                  if ((idv(3) .ne. idv(4))) then
                     shap = 5; nodal = 4 !quadrilateral
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 4
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)

                  else

                     shap = 6; nodal = 3 !triangular
                     ielem_ishape(kk) = shap
                     ielem_nonodes(kk) = nodal
                     ielem_ifca(kk) = 3
                     ielem_nodes(1:nodal, kk) = idv(1:nodal)

                  end if

               else
                  read (8) itx, idv(1), idv(2), idv(3), idv(4)

               end if
            end do

         end if
      end if

      if (dimensiona .eq. 3) then

         if (binio .eq. 0) then
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then

                  read (9, *) inx, x, y, z
                  x = x / scaler; y = y / scaler; z = z / scaler
                  xmin(n) = min(xmin(n), x)
                  ymin(n) = min(ymin(n), y)
                  zmin(n) = min(zmin(n), z)
                  xmax(n) = max(xmax(n), x)
                  ymax(n) = max(ymax(n), y)
                  zmax(n) = max(zmax(n), z)

                  allocate (dinoder(j)%cord(1:3))
                  dinoder(j)%cord(1) = x
                  dinoder(j)%cord(2) = y
                  dinoder(j)%cord(3) = z

               else
                  read (9, *)
               end if

               !print_out = kmaxe/5

            end do
         else
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then

                  read (9) inx, x, y, z
                  x = x / scaler; y = y / scaler; z = z / scaler
                  xmin(n) = min(xmin(n), x)
                  ymin(n) = min(ymin(n), y)
                  zmin(n) = min(zmin(n), z)
                  xmax(n) = max(xmax(n), x)
                  ymax(n) = max(ymax(n), y)
                  zmax(n) = max(zmax(n), z)

                  allocate (dinoder(j)%cord(1:3))
                  dinoder(j)%cord(1) = x
                  dinoder(j)%cord(2) = y
                  dinoder(j)%cord(3) = z

               else
                  read (9) inx, x, y, z
               end if

               !print_out = kmaxe/5

            end do

         end if
      else

         if (binio .eq. 0) then
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then

! -------------------for debugging only -----------------------------------------!
!                 read(9,'(i14,1x,3es16.9)')inx,x,y,z
! -------------------for debugging only -----------------------------------------!
                  read (9, *) inx, x, y
                  x = x / scaler; y = y / scaler
                  xmin(n) = min(xmin(n), x)
                  ymin(n) = min(ymin(n), y)

                  xmax(n) = max(xmax(n), x)
                  ymax(n) = max(ymax(n), y)

                  allocate (dinoder(j)%cord(1:2))
                  dinoder(j)%cord(1) = x
                  dinoder(j)%cord(2) = y
               else

                  read (9, *)
               end if

               !print_out = kmaxe/5

            end do
         else
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then

! -------------------for debugging only -----------------------------------------!
!                 read(9,'(i14,1x,3es16.9)')inx,x,y,z
! -------------------for debugging only -----------------------------------------!
                  read (9) inx, x, y
                  x = x / scaler; y = y / scaler
                  xmin(n) = min(xmin(n), x)
                  ymin(n) = min(ymin(n), y)

                  xmax(n) = max(xmax(n), x)
                  ymax(n) = max(ymax(n), y)

                  allocate (dinoder(j)%cord(1:2))
                  dinoder(j)%cord(1) = x
                  dinoder(j)%cord(2) = y
               else

                  read (9) inx, x, y
               end if

               !print_out = kmaxe/5

            end do

         end if
      end if

      call mpi_barrier(mpi_comm_world, ierror)
      call close_input(n, itt)

      x = xmax(n); call mpi_allreduce(x, xmax, 1, mpi_double_precision, mpi_max, mpi_comm_world, ierror)
      x = ymax(n); call mpi_allreduce(x, ymax, 1, mpi_double_precision, mpi_max, mpi_comm_world, ierror)
      x = zmax(n); call mpi_allreduce(x, zmax, 1, mpi_double_precision, mpi_max, mpi_comm_world, ierror)
      x = xmin(n); call mpi_allreduce(x, xmin, 1, mpi_double_precision, mpi_min, mpi_comm_world, ierror)
      x = ymin(n); call mpi_allreduce(x, ymin, 1, mpi_double_precision, mpi_min, mpi_comm_world, ierror)
      x = zmin(n); call mpi_allreduce(x, zmin, 1, mpi_double_precision, mpi_min, mpi_comm_world, ierror)

      if (dimensiona .eq. 3) then

         call open_input(n, itt)
         do j = 1, imaxn

            if (dinoder(j)%itor .gt. 0) then
               allocate (dinoder2(j)%xne(1)); dinoder2(j)%xne(1) = 0
            end if

         end do

         do j = 1, imaxe

            read (8) itx, idv(1), idv(2), idv(3), idv(4), idv(5), idv(6), idv(7), idv(8)

            if ((xmpie(j) .ne. n)) then
               do kxk2 = 1, 8
                  if (dinoder(idv(kxk2))%itor .gt. 0) then
!                           xsize(xmpie(j))=1
                     dinoder2(idv(kxk2))%xne(1) = dinoder2(idv(kxk2))%xne(1) + 1
                  end if
               end do
            end if
         end do

         call close_input(n, itt)

         call open_input(n, itt)
         do j = 1, imaxn

            if (dinoder(j)%itor .gt. 0) then
               if (dinoder2(j)%xne(1) .gt. 0) then
                  allocate (dinoder2(j)%xneib(dinoder2(j)%xne(1))); dinoder2(j)%xneib = 0
                  dinoder2(j)%xne(1) = 0
               end if
            end if
         end do

         do j = 1, imaxe

            read (8) itx, idv(1), idv(2), idv(3), idv(4), idv(5), idv(6), idv(7), idv(8)

            if ((xmpie(j) .ne. n)) then
               do kxk2 = 1, 8
                  if (dinoder(idv(kxk2))%itor .gt. 0) then
!                           xsize(xmpie(j))=1
                     dinoder2(idv(kxk2))%xne(1) = dinoder2(idv(kxk2))%xne(1) + 1
                     dinoder2(idv(kxk2))%xneib(dinoder2(idv(kxk2))%xne(1)) = j
                  end if
               end do
            end if
         end do

         call close_input(n, itt)

      end if

! dummyout=timec5
! dummyin=0.0
! call mpi_allreduce(dummyout,dummyin,1,mpi_double_precision,mpi_max,mpi_comm_world,ierror)
! !call mpi_barrier(mpi_comm_world,ierror)
! timec5=dummyin

      xper = (xmax(n)) - xmin(n)
      yper = (ymax(n)) - ymin(n)
      zper = (zmax(n)) - zmin(n)
!
!
! xper = abs(xmax(n))! - xmin(n)
! yper = abs(ymax(n))! - ymin(n)
! zper = abs(zmax(n))! - zmin(n)

      if (n .eq. 0) then
         open (63, file='history.txt', form='formatted', action='write', position='append')
         write (63, *) xper, yper, zper, "periodics"
         write (63, *) "min", xmin(n), ymin(n), zmin(n)
         write (63, *) "max", xmax(n), ymax(n), zmax(n)
         close (63)
      end if

   end subroutine read_input

   subroutine read_input_period(n, xmpielrank, xmpinrank, xmpie, xmpin, dinode, imaxn, imaxe, imaxb, xmpinnumber, scaler)
      implicit none
!> @brief
!> this subroutine reads all the periodic data from the grid files
      type(anode_number), allocatable, dimension(:, :), intent(inout) :: dinode
      integer, allocatable, dimension(:, :, :), intent(inout) :: xmpinnumber
      integer, intent(in) :: n
      integer(gid), intent(in) :: imaxn, imaxe
      integer, allocatable, dimension(:), intent(in) :: xmpie, xmpin
      integer, allocatable, dimension(:), intent(in) :: xmpielrank, xmpinrank
      integer, intent(inout) :: imaxb
      real, intent(inout) :: scaler
      integer, allocatable, dimension(:) :: nodep, nodec
      integer :: i, j, ji, k, lm, iex, kmaxn, kk, kmaxe, print_out, kk2, shap, nodal, iftrue, kxk2
      integer, dimension(8) :: idv
      integer :: it1, it2, it3, it4, it5, it6, it7, it8, itx, inx, it55, in, out
      real :: x, y, z

      if (mesh_enabled) then
         call read_input_period_mpi(scaler)
         return
      end if
      call open_input(n, itt)

      if (binio .eq. 0) then
         if (dimensiona .eq. 3) then
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then
                  read (9, *) inx, x, y, z
                  x = x / scaler; y = y / scaler; z = z / scaler
                  if (dinoder2(j)%numberofneib .eq. 0) then

                     allocate (dinoder(j)%cord(1:3))
!                           if ((j.eq.709).or.(j.eq.710).or.(j.eq.693).or.(j.eq.692))then

!                           end if
                     dinoder(j)%cord(1) = x
                     dinoder(j)%cord(2) = y
                     dinoder(j)%cord(3) = z
                  end if

               else

                  read (9, *)
               end if
            end do

         else
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then
                  read (9, *) inx, x, y
                  x = x / scaler; y = y / scaler
                  if (dinoder2(j)%numberofneib .eq. 0) then

                     allocate (dinoder(j)%cord(1:2))
                     dinoder(j)%cord(1) = x
                     dinoder(j)%cord(2) = y
                  end if
               else
                  read (9, *)
               end if
            end do

         end if
      else
         if (dimensiona .eq. 3) then
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then
                  read (9) inx, x, y, z
                  x = x / scaler; y = y / scaler; z = z / scaler
                  if (dinoder2(j)%numberofneib .eq. 0) then

                     allocate (dinoder(j)%cord(1:3))
!                           if ((j.eq.709).or.(j.eq.710).or.(j.eq.693).or.(j.eq.692))then

!                           end if
                     dinoder(j)%cord(1) = x
                     dinoder(j)%cord(2) = y
                     dinoder(j)%cord(3) = z
                  end if

               else

                  read (9) inx, x, y, z
               end if
            end do

         else
            do j = 1, imaxn

               if (dinoder(j)%itor .gt. 0) then
                  read (9) inx, x, y
                  x = x / scaler; y = y / scaler
                  if (dinoder2(j)%numberofneib .eq. 0) then

                     allocate (dinoder(j)%cord(1:2))
                     dinoder(j)%cord(1) = x
                     dinoder(j)%cord(2) = y
                  end if
               else
                  read (9) inx, x, y
               end if
            end do

         end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      call close_input(n, itt)

! if (dimensiona.eq.3)then
!  deallocate(inoder2)

! end if

   end subroutine read_input_period

   subroutine stenprint(n)
      implicit none
!> @brief
!> this subroutine prints the stencils at a selected position
      integer, intent(in) :: n
      integer :: i, j, k, inv, ismp, l, i1, i2, i3, i4, i5, i6, i7, i8, ixx
      integer :: kmaxe, kk, kfk, icpuid, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, decomf, kd, itarget
      integer :: inx, m, o, p, q, jk, elementss
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile

      icpuid = n

      if (nprobes .gt. 0) then
         do inv = 1, nprobes

            if (probei(n, inv) .ne. 0) then
               write (proc3, fmt='(i10)') inv
               !proc4=".plt"
               outfile = "stencils_"//trim(adjustl(proc3))//".dat" !//trim(adjustl(proc4))

               open (97, file=outfile, form='formatted', status='new', action='write')
               if (binio .eq. 0) open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               if (binio .eq. 1) open (96, file='GRID.vrt', form='unformatted', status='old', action='read')

               write (97, *) 'TITLE="GRID"'
               write (97, *) 'filetype=grid'

               if (dimensiona .eq. 3) then
                  write (97, *) 'VARIABLES="x","y","z"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
               else
                  write (97, *) 'VARIABLES="x","y"'
                  write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

               end if

               if (binio .eq. 0) then
                  do i = 1, imaxn
                     read (96, *) j, x
                     write (97, *) x / scaler
                  end do

                  close (96)
                  open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                  do i = 1, imaxn
                     read (96, *) j, x, y
                     write (97, *) y / scaler
                  end do
                  close (96)

                  if (dimensiona .eq. 3) then
                     open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                     do i = 1, imaxn
                        read (96, *) j, x, y, z
                        write (97, *) z / scaler
                     end do
                     close (97)
                     close (96)
                  end if

               else
                  do i = 1, imaxn
                     read (96) j, x
                     write (97, *) x / scaler
                  end do

                  close (96)
                  open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                  do i = 1, imaxn
                     read (96) j, x, y
                     write (97, *) y / scaler
                  end do
                  close (96)

                  if (dimensiona .eq. 3) then
                     open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                     do i = 1, imaxn
                        read (96) j, x, y, z
                        write (97, *) z / scaler
                     end do
                     close (97)
                     close (96)
                  end if

               end if

               if (binio .eq. 0) then

                  open (96, file='GRID.cel', form='formatted', status='old', action='read')
                  open (97, file=outfile, form='formatted', status='old', action='write', position='append')
                  if (dimensiona .eq. 3) then
                     do i = 1, imaxe
                        read (96, *) ix, i5, i6, i8, i7, i1, i2, i4, i3
                        write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                     end do
                  else
                     do i = 1, imaxe
                        read (96, *) ix, i1, i2, i3, i4
                        write (97, *) i1, i2, i3, i4
                     end do
                  end if
                  close (96)
                  close (97)
               else
                  open (96, file='GRID.cel', form='unformatted', status='old', action='read')
                  open (97, file=outfile, form='formatted', status='old', action='write', position='append')
                  if (dimensiona .eq. 3) then
                     do i = 1, imaxe
                        read (96) ix, i5, i6, i8, i7, i1, i2, i4, i3
                        write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                     end do
                  else
                     do i = 1, imaxe
                        read (96) ix, i1, i2, i3, i4
                        write (97, *) i1, i2, i3, i4
                     end do
                  end if
                  close (96)
                  close (97)

               end if

               open (97, file=outfile, form='formatted', status='old', action='write', position='append')

               if (binio .eq. 0) open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               if (binio .eq. 1) open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               write (97, *) 'TITLE="GRID"'
               write (97, *) 'filetype=grid'
               if (dimensiona .eq. 3) then
                  write (97, *) 'VARIABLES="x","y","z"'
                  write (97, *) 'Zone N=', imaxn, ',E=', 1, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
               else
                  write (97, *) 'VARIABLES="x","y"'
                  write (97, *) 'Zone N=', imaxn, ',E=', 1, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

               end if

               if (binio .eq. 0) then
                  do i = 1, imaxn
                     read (96, *) j, x
                     write (97, *) x / scaler
                  end do

                  close (96)
                  open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                  do i = 1, imaxn
                     read (96, *) j, x, y
                     write (97, *) y / scaler
                  end do
                  close (96)

                  if (dimensiona .eq. 3) then
                     open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                     do i = 1, imaxn
                        read (96, *) j, x, y, z
                        write (97, *) z / scaler
                     end do
                     close (97)
                     close (96)
                  end if
               else
                  do i = 1, imaxn
                     read (96) j, x
                     write (97, *) x / scaler
                  end do

                  close (96)
                  open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                  do i = 1, imaxn
                     read (96) j, x, y
                     write (97, *) y / scaler
                  end do
                  close (96)

                  if (dimensiona .eq. 3) then
                     open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                     do i = 1, imaxn
                        read (96) j, x, y, z
                        write (97, *) z / scaler
                     end do
                     close (97)
                     close (96)
                  end if

               end if

               if (binio .eq. 0) then
                  open (96, file='GRID.cel', form='formatted', status='old', action='read')
                  open (97, file=outfile, form='formatted', status='old', action='write', position='append')
                  if (dimensiona .eq. 3) then
                     do i = 1, imaxe
                        read (96, *) ix, i5, i6, i8, i7, i1, i2, i4, i3
                        if (ielem_ihexgl(probei(n, inv)) .eq. i) then
                           write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                        end if
                     end do
                  else
                     do i = 1, imaxe
                        read (96, *) ix, i1, i2, i3, i4
                        if (ielem_ihexgl(probei(n, inv)) .eq. i) then
                           write (97, *) i1, i2, i3, i4
                        end if
                     end do
                  end if
                  close (96)
                  close (97)
               else
                  open (96, file='GRID.cel', form='unformatted', status='old', action='read')
                  open (97, file=outfile, form='formatted', status='old', action='write', position='append')
                  if (dimensiona .eq. 3) then
                     do i = 1, imaxe
                        read (96) ix, i5, i6, i8, i7, i1, i2, i4, i3
                        if (ielem_ihexgl(probei(n, inv)) .eq. i) then
                           write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                        end if
                     end do
                  else
                     do i = 1, imaxe
                        read (96) ix, i1, i2, i3, i4
                        if (ielem_ihexgl(probei(n, inv)) .eq. i) then
                           write (97, *) i1, i2, i3, i4
                        end if
                     end do
                  end if
                  close (96)
                  close (97)

               end if

               do ismp = 1, typesten
                  elementss = 0

                  if ((ismp .eq. 1) .or. (ees .ne. 5)) then
                     itarget = ielem_inumneighbours(probei(n, inv))
                  else
                     itarget = numneighbours2
                  end if

                  do l = 2, itarget
                     if (ilocalstencil(n, probei(n, inv), ismp, l) .gt. 0) then
                        elementss = elementss + 1
                     end if
                  end do

                  if (elementss + 1 .eq. itarget) then

                     open (97, file=outfile, form='formatted', status='old', action='write', position='append')
                     if (binio .eq. 0) open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                     if (binio .eq. 1) open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                     write (97, *) 'TITLE="GRID"'
                     write (97, *) 'filetype=grid'
                     if (dimensiona .eq. 3) then
                        write (97, *) 'VARIABLES="x","y","z"'
                        write (97, *) 'Zone N=', imaxn, ',E=', elementss, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'
                     else
                        write (97, *) 'VARIABLES="x","y"'
                        write (97, *) 'Zone N=', imaxn, ',E=', elementss, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

                     end if

                     if (binio .eq. 0) then
                        do i = 1, imaxn
                           read (96, *) j, x
                           write (97, *) x / scaler
                        end do

                        close (96)
                        open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                        do i = 1, imaxn
                           read (96, *) j, x, y
                           write (97, *) y / scaler
                        end do
                        close (96)

                        if (dimensiona .eq. 3) then
                           open (96, file='GRID.vrt', form='formatted', status='old', action='read')
                           do i = 1, imaxn
                              read (96, *) j, x, y, z
                              write (97, *) z / scaler
                           end do
                           close (97)
                           close (96)
                        end if
                     else
                        do i = 1, imaxn
                           read (96) j, x
                           write (97, *) x / scaler
                        end do

                        close (96)
                        open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                        do i = 1, imaxn
                           read (96) j, x, y
                           write (97, *) y / scaler
                        end do
                        close (96)

                        if (dimensiona .eq. 3) then
                           open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
                           do i = 1, imaxn
                              read (96) j, x, y, z
                              write (97, *) z / scaler
                           end do
                           close (97)
                           close (96)
                        end if

                     end if

                     do l = 2, itarget
                        if (ilocalstencil(n, probei(n, inv), ismp, l) .gt. 0) then
                           if (binio .eq. 0) then
                              open (96, file='GRID.cel', form='formatted', status='old', action='read')
                              open (97, file=outfile, form='formatted', status='old', action='write', position='append')

                              if (dimensiona .eq. 3) then
                                 do i = 1, imaxe
                                    read (96, *) ix, i5, i6, i8, i7, i1, i2, i4, i3
                                    if (i .eq. ilocalstencil(n, probei(n, inv), ismp, l)) then
                                       write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                                    end if
                                 end do
                              else
                                 do i = 1, imaxe
                                    read (96, *) ix, i1, i2, i3, i4
                                    if (i .eq. ilocalstencil(n, probei(n, inv), ismp, l)) then
                                       write (97, *) i1, i2, i3, i4
                                    end if
                                 end do
                              end if
                              close (96)
                              close (97)
                           else
                              open (96, file='GRID.cel', form='unformatted', status='old', action='read')
                              open (97, file=outfile, form='formatted', status='old', action='write', position='append')

                              if (dimensiona .eq. 3) then
                                 do i = 1, imaxe
                                    read (96) ix, i5, i6, i8, i7, i1, i2, i4, i3
                                    if (i .eq. ilocalstencil(n, probei(n, inv), ismp, l)) then
                                       write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
                                    end if
                                 end do
                              else
                                 do i = 1, imaxe
                                    read (96) ix, i1, i2, i3, i4
                                    if (i .eq. ilocalstencil(n, probei(n, inv), ismp, l)) then
                                       write (97, *) i1, i2, i3, i4
                                    end if
                                 end do
                              end if
                              close (96)
                              close (97)

                           end if
                        end if
                     end do

                  end if
               end do

            end if

         end do

      end if

      call mpi_barrier(mpi_comm_world, ierror)
   end subroutine stenprint

   subroutine walldistance(n, imaxe, xmpielrank)
!> @brief
!> this subroutine establishes the wall distance for every cell in 3d

      implicit none

      integer, allocatable, dimension(:), intent(in) :: xmpielrank !,xmpinrank
      integer, intent(in) :: n
      integer(gid), intent(in) :: imaxe
      integer :: countwall, kmaxe, countwallglobal, i, l, icpu, doyouhavewall, howmanyhavewall, counterall, j
      integer :: counterall2, wall1, wall2, wall3, wall4, wall5, wall6, ioy, wl1, wl2, wl3, wl4, k
      real, allocatable, dimension(:, :) :: wallelemarraycord, wallelemarraycordglobal
      real :: distance
      character(len=12) :: bndfile, vrtfile
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      type :: awallboundary
         integer :: globalid, wbid, wb1, wb2, wb3, wb4, numnodes !,wbdescr
         real :: wallx, wally, wallz, walltrans
      end type
      type(awallboundary), allocatable, dimension(:) :: dwallbnd
      type :: anodeswall
         integer :: id
         real :: wnx, wny, wnz
      end type
      type(anodeswall), allocatable, dimension(:) :: dwallvrt
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! how many element for this block have wall
      kmaxe = xmpielrank(n)
      countwall = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do l = 1, ielem_ifca(i)
               if (ielem_ibounds(i, l) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, l)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, l)) .eq. 99)) then
                     countwall = countwall + 1
                  end if

               end if
            end do
         end if
      end do
! how many for all cpu blocks
      call mpi_allreduce(countwall, countwallglobal, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)
      call mpi_barrier(mpi_comm_world, ierror)
!  print*,countwallglobal,'total wall elements',n
      allocate (dwallbnd(countwallglobal))

      countwall = 0
      bndfile = 'GRID.bnd'
      vrtfile = 'GRID.vrt'
      if (binio .eq. 0) open (10, file=bndfile, form='formatted', status='old', action='read', iostat=ioy)
      if (binio .eq. 1) open (10, file=bndfile, form='unformatted', status='old', action='read', iostat=ioy)
! find the nodes id of the wall globally from the bnd file
      countwall = 0
      if (binio .eq. 0) then
         do i = 1, imaxb
            read (10, *) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then ! wall face
               countwall = countwall + 1
               dwallbnd(countwall)%wbid = wall1; dwallbnd(countwall)%wb1 = wall2; dwallbnd(countwall)%wb2 = wall3
               dwallbnd(countwall)%wb3 = wall4; dwallbnd(countwall)%wb4 = wall5
            end if
         end do
      else
         do i = 1, imaxb
            read (10) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then ! wall face
               countwall = countwall + 1
               dwallbnd(countwall)%wbid = wall1; dwallbnd(countwall)%wb1 = wall2; dwallbnd(countwall)%wb2 = wall3
               dwallbnd(countwall)%wb3 = wall4; dwallbnd(countwall)%wb4 = wall5
            end if
         end do

      end if
      close (10)

!  print*,countwall,'total wall elements2',n
      allocate (dwallvrt(imaxn))
      if (binio .eq. 0) open (11, file=vrtfile, form='formatted', status='old', action='read')
      if (binio .eq. 1) open (11, file=vrtfile, form='unformatted', status='old', action='read')
! read node coordinates and store
      if (binio .eq. 0) then
         do i = 1, imaxn
            read (11, *) dwallvrt(i)%id, dwallvrt(i)%wnx, dwallvrt(i)%wny, dwallvrt(i)%wnz
            dwallvrt(i)%wnx = dwallvrt(i)%wnx / scaler
            dwallvrt(i)%wny = dwallvrt(i)%wny / scaler
            dwallvrt(i)%wnz = dwallvrt(i)%wnz / scaler
         end do
      else
         do i = 1, imaxn
            read (11) dwallvrt(i)%id, dwallvrt(i)%wnx, dwallvrt(i)%wny, dwallvrt(i)%wnz
            dwallvrt(i)%wnx = dwallvrt(i)%wnx / scaler
            dwallvrt(i)%wny = dwallvrt(i)%wny / scaler
            dwallvrt(i)%wnz = dwallvrt(i)%wnz / scaler
         end do

      end if
      close (11)
! compute and store wall face centers globally
      do i = 1, countwallglobal

         wl1 = dwallbnd(i)%wb1; wl2 = dwallbnd(i)%wb2; wl3 = dwallbnd(i)%wb3; wl4 = dwallbnd(i)%wb4;
         if (wl4 .eq. wl3) then
            dwallbnd(i)%wallx = (dwallvrt(wl1)%wnx + dwallvrt(wl2)%wnx + dwallvrt(wl3)%wnx) / 3.0
            dwallbnd(i)%wally = (dwallvrt(wl1)%wny + dwallvrt(wl2)%wny + dwallvrt(wl3)%wny) / 3.0
            dwallbnd(i)%wallz = (dwallvrt(wl1)%wnz + dwallvrt(wl2)%wnz + dwallvrt(wl3)%wnz) / 3.0

         else
            dwallbnd(i)%wallx = (dwallvrt(wl1)%wnx + dwallvrt(wl2)%wnx + dwallvrt(wl3)%wnx + dwallvrt(wl4)%wnx) / 4.0
            dwallbnd(i)%wally = (dwallvrt(wl1)%wny + dwallvrt(wl2)%wny + dwallvrt(wl3)%wny + dwallvrt(wl4)%wny) / 4.0
            dwallbnd(i)%wallz = (dwallvrt(wl1)%wnz + dwallvrt(wl2)%wnz + dwallvrt(wl3)%wnz + dwallvrt(wl4)%wnz) / 4.0
         end if
         if (transition_model .eq. 1) then
            if (transition_axis .eq. 2) then
               dwallbnd(i)%walltrans = dwallbnd(i)%wally - transition_location
            else if (transition_axis .eq. 3) then
               dwallbnd(i)%walltrans = dwallbnd(i)%wallz - transition_location
            else
               dwallbnd(i)%walltrans = dwallbnd(i)%wallx - transition_location
            end if
         else
            dwallbnd(i)%walltrans = 0.0
         end if
      end do
! find distance from element barycenter to the nearest wall for this block.
      kmaxe = xmpielrank(n)
      do i = 1, kmaxe
         distance = tolbig
         ielem_walltrans(i) = 0.0
         do k = 1, countwallglobal
            if (distance .gt. (sqrt(((dwallbnd(k)%wallx - ielem_xxc(i))**2) &
               & + ((dwallbnd(k)%wally - ielem_yyc(i))**2) &
               & + ((dwallbnd(k)%wallz - ielem_zzc(i))**2)))) then
               distance = sqrt(((dwallbnd(k)%wallx - ielem_xxc(i))**2) &
                  & + ((dwallbnd(k)%wally - ielem_yyc(i))**2) &
                  & + ((dwallbnd(k)%wallz - ielem_zzc(i))**2))
               ielem_walldist(i) = distance
               ielem_walltrans(i) = dwallbnd(k)%walltrans
               if (ielem_walldist(i) .lt. hybridist) then
                  ielem_hybrid(i) = 1
               end if

            end if
         end do
      end do

      deallocate (dwallbnd)
      deallocate (dwallvrt)

   end subroutine

   subroutine walldistancex(n, imaxe, xmpielrank)
!> establish wall distance for every cell in 3D
!> rewritten with flat arrays + spatial bins + OpenMP

      implicit none

      integer, allocatable, dimension(:), intent(in) :: xmpielrank
      integer, intent(in) :: n
      integer(gid), intent(in) :: imaxe

!-----------------------------
! basic integers
!-----------------------------
      integer :: i, j, k, l, p
      integer :: kmaxe, ioy, ibin
      integer :: countwall, countwallglobal
      integer :: wall1, wall2, wall3, wall4, wall5, wall6
      integer :: wl1, wl2, wl3, wl4

      character(len=12) :: bndfile, vrtfile

!-----------------------------
! flat arrays for wall faces
!-----------------------------
      integer, allocatable :: wbid(:), wb1(:), wb2(:), wb3(:), wb4(:)

!-----------------------------
! flat arrays for wall centers
!-----------------------------
      real, allocatable :: wallx(:), wally(:), wallz(:), walltr(:)

!-----------------------------
! flat arrays for nodes
!-----------------------------
      integer, allocatable :: vid(:)
      real, allocatable :: vx(:), vy(:), vz(:)

!-----------------------------
! bin data
!-----------------------------
      integer, allocatable :: bincount(:), binstart(:), binfill(:), binlist(:)
      integer :: nx, ny, nz, nbins
      integer :: ix, iy, iz
      integer :: target_walls_per_bin
      integer :: shellmax
      integer :: ic, jc, kc, shell
      integer :: ilo, ihi, jlo, jhi, klo, khi
      integer :: ii, jj, kk, b
      integer :: p1, p2, bestwall

!-----------------------------
! reals
!-----------------------------
      real :: xc, yc, zc
      real :: dx, dy, dz, d2, mind2
      real :: xminw, xmaxw, yminw, ymaxw, zminw, zmaxw
      real :: xrange, yrange, zrange, volbox
      real :: hbin, dxbin, dybin, dzbin
      real :: x0, x1, y0, y1, z0, z1
      real :: dbox2, lower2
      real :: leftd, rightd, backd, frontd, botd, topd
      real :: hybridist2
      real, parameter :: tinybin = 1.0e-20

!------------------------------------------------------------
! count local wall faces from local mesh info
!------------------------------------------------------------
      kmaxe = xmpielrank(n)

      countwall = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do l = 1, ielem_ifca(i)
               if (ielem_ibounds(i, l) .gt. 0) then
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 4) then
                     countwall = countwall + 1
                  end if
               end if
            end do
         end if
      end do

      call mpi_allreduce(countwall, countwallglobal, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

!------------------------------------------------------------
! allocate flat arrays
!------------------------------------------------------------
      if (countwallglobal == 0) then
         ielem_walldist = tolbig
         ielem_walltrans = 0.0
         return
      end if
      if (mesh_enabled) then
         if (size(mesh_wallxyz, 2) /= countwallglobal) call mesh_fail('wall count differs from local mesh')
         allocate(wallx(countwallglobal), wally(countwallglobal), wallz(countwallglobal), walltr(countwallglobal))
         wallx = mesh_wallxyz(1, :); wally = mesh_wallxyz(2, :); wallz = mesh_wallxyz(3, :)
         walltr = 0.0
         if (transition_model == 1) then
            if (transition_axis == 2) then
               walltr = wally - transition_location
            else if (transition_axis == 3) then
               walltr = wallz - transition_location
            else
               walltr = wallx - transition_location
            end if
         end if
      else
      allocate (wbid(countwallglobal))
      allocate (wb1(countwallglobal))
      allocate (wb2(countwallglobal))
      allocate (wb3(countwallglobal))
      allocate (wb4(countwallglobal))

      allocate (wallx(countwallglobal))
      allocate (wally(countwallglobal))
      allocate (wallz(countwallglobal))
      allocate (walltr(countwallglobal))

      allocate (vid(imaxn))
      allocate (vx(imaxn))
      allocate (vy(imaxn))
      allocate (vz(imaxn))

      bndfile = 'GRID.bnd'
      vrtfile = 'GRID.vrt'

!------------------------------------------------------------
! read boundary file
!------------------------------------------------------------
      if (binio .eq. 0) open (10, file=bndfile, form='formatted', status='old', action='read', iostat=ioy)
      if (binio .eq. 1) open (10, file=bndfile, form='unformatted', status='old', action='read', iostat=ioy)

      if (ioy /= 0) then
         print *, 'Error opening ', trim(bndfile), ' on rank ', n
         call mpi_abort(mpi_comm_world, 1, ierror)
      end if

      countwall = 0

      if (binio .eq. 0) then
         do i = 1, imaxb
            read (10, *) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then
               countwall = countwall + 1
               wbid(countwall) = wall1
               wb1(countwall) = wall2
               wb2(countwall) = wall3
               wb3(countwall) = wall4
               wb4(countwall) = wall5
            end if
         end do
      else
         do i = 1, imaxb
            read (10) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then
               countwall = countwall + 1
               wbid(countwall) = wall1
               wb1(countwall) = wall2
               wb2(countwall) = wall3
               wb3(countwall) = wall4
               wb4(countwall) = wall5
            end if
         end do
      end if

      close (10)

      if (countwall /= countwallglobal) then
         print *, 'Mismatch in wall counts on rank ', n, ': file=', countwall, ' global=', countwallglobal
         call mpi_abort(mpi_comm_world, 2, ierror)
      end if

!------------------------------------------------------------
! read vertex file
!------------------------------------------------------------
      if (binio .eq. 0) open (11, file=vrtfile, form='formatted', status='old', action='read', iostat=ioy)
      if (binio .eq. 1) open (11, file=vrtfile, form='unformatted', status='old', action='read', iostat=ioy)

      if (ioy /= 0) then
         print *, 'Error opening ', trim(vrtfile), ' on rank ', n
         call mpi_abort(mpi_comm_world, 3, ierror)
      end if

      if (binio .eq. 0) then
         do i = 1, imaxn
            read (11, *) vid(i), vx(i), vy(i), vz(i)
            vx(i) = vx(i) / scaler
            vy(i) = vy(i) / scaler
            vz(i) = vz(i) / scaler
         end do
      else
         do i = 1, imaxn
            read (11) vid(i), vx(i), vy(i), vz(i)
            vx(i) = vx(i) / scaler
            vy(i) = vy(i) / scaler
            vz(i) = vz(i) / scaler
         end do
      end if

      close (11)

!------------------------------------------------------------
! compute wall-face centers
!------------------------------------------------------------
      do i = 1, countwallglobal

         wl1 = wb1(i)
         wl2 = wb2(i)
         wl3 = wb3(i)
         wl4 = wb4(i)

         if (wl1 < 1 .or. wl1 > imaxn .or. &
            & wl2 < 1 .or. wl2 > imaxn .or. &
            & wl3 < 1 .or. wl3 > imaxn .or. &
            & wl4 < 1 .or. wl4 > imaxn) then
            print *, 'Wall node index out of range on rank ', n, ' at face ', i
            print *, 'wl1,wl2,wl3,wl4 = ', wl1, wl2, wl3, wl4
            call mpi_abort(mpi_comm_world, 4, ierror)
         end if

         if (wl4 .eq. wl3) then
            wallx(i) = (vx(wl1) + vx(wl2) + vx(wl3)) / 3.0
            wally(i) = (vy(wl1) + vy(wl2) + vy(wl3)) / 3.0
            wallz(i) = (vz(wl1) + vz(wl2) + vz(wl3)) / 3.0
         else
            wallx(i) = (vx(wl1) + vx(wl2) + vx(wl3) + vx(wl4)) / 4.0
            wally(i) = (vy(wl1) + vy(wl2) + vy(wl3) + vy(wl4)) / 4.0
            wallz(i) = (vz(wl1) + vz(wl2) + vz(wl3) + vz(wl4)) / 4.0
         end if
         if (transition_model .eq. 1) then
            if (transition_axis .eq. 2) then
               walltr(i) = wally(i) - transition_location
            else if (transition_axis .eq. 3) then
               walltr(i) = wallz(i) - transition_location
            else
               walltr(i) = wallx(i) - transition_location
            end if
         else
            walltr(i) = 0.0
         end if

      end do

!------------------------------------------------------------
      end if
! build 3D spatial bins for wall centers
!------------------------------------------------------------
      xminw = minval(wallx)
      xmaxw = maxval(wallx)
      yminw = minval(wally)
      ymaxw = maxval(wally)
      zminw = minval(wallz)
      zmaxw = maxval(wallz)

      xrange = max(xmaxw - xminw, tinybin)
      yrange = max(ymaxw - yminw, tinybin)
      zrange = max(zmaxw - zminw, tinybin)

! tune this if needed: 16, 32, 64, 128
      target_walls_per_bin = 64

      volbox = xrange * yrange * zrange
      hbin = (volbox * real(target_walls_per_bin) / real(countwallglobal))**(1.0 / 3.0)
      hbin = max(hbin, tinybin)

      dxbin = hbin
      dybin = hbin
      dzbin = hbin

      nx = int(xrange / dxbin) + 1
      ny = int(yrange / dybin) + 1
      nz = int(zrange / dzbin) + 1
      nbins = nx * ny * nz

      allocate (bincount(nbins))
      allocate (binstart(nbins + 1))
      allocate (binfill(nbins))
      allocate (binlist(countwallglobal))

      bincount = 0

!------------------------------------------------------------
! first pass: count walls in each bin
!------------------------------------------------------------
      do k = 1, countwallglobal

         ix = int((wallx(k) - xminw) / dxbin) + 1
         iy = int((wally(k) - yminw) / dybin) + 1
         iz = int((wallz(k) - zminw) / dzbin) + 1

         if (ix < 1) ix = 1
         if (ix > nx) ix = nx
         if (iy < 1) iy = 1
         if (iy > ny) iy = ny
         if (iz < 1) iz = 1
         if (iz > nz) iz = nz

         ibin = ix + (iy - 1) * nx + (iz - 1) * nx * ny
         bincount(ibin) = bincount(ibin) + 1
      end do

!------------------------------------------------------------
! prefix sum
!------------------------------------------------------------
      binstart(1) = 1
      do b = 1, nbins
         binstart(b + 1) = binstart(b) + bincount(b)
      end do

      binfill = binstart(1:nbins)

!------------------------------------------------------------
! second pass: fill packed wall-index list
!------------------------------------------------------------
      do k = 1, countwallglobal

         ix = int((wallx(k) - xminw) / dxbin) + 1
         iy = int((wally(k) - yminw) / dybin) + 1
         iz = int((wallz(k) - zminw) / dzbin) + 1

         if (ix < 1) ix = 1
         if (ix > nx) ix = nx
         if (iy < 1) iy = 1
         if (iy > ny) iy = ny
         if (iz < 1) iz = 1
         if (iz > nz) iz = nz

         ibin = ix + (iy - 1) * nx + (iz - 1) * nx * ny

         p = binfill(ibin)
         binlist(p) = k
         binfill(ibin) = p + 1
      end do

      shellmax = max(nx, max(ny, nz))
      hybridist2 = hybridist * hybridist
      kmaxe = xmpielrank(n)

! optional diagnostics
! print *, 'rank=', n, ' countwallglobal=', countwallglobal
! print *, 'rank=', n, ' nx,ny,nz=', nx, ny, nz, ' nbins=', nbins
! print *, 'rank=', n, ' avg walls/bin=', real(countwallglobal)/real(nbins)

!------------------------------------------------------------
! nearest-wall search using expanding bin shells + OpenMP
!------------------------------------------------------------
!$omp parallel do default(none) &
!$omp& shared(kmaxe, ielem_xxc, ielem_yyc, ielem_zzc, ielem_walldist, ielem_walltrans, ielem_hybrid, &
!$omp& wallx, wally, wallz, walltr, xminw, yminw, zminw, dxbin, dybin, dzbin, &
!$omp& nx, ny, nz, binstart, binlist, hybridist2, tolbig, shellmax) &
!$omp& private(i, xc, yc, zc, ic, jc, kc, mind2, shell, ilo, ihi, jlo, jhi, klo, khi, &
!$omp& ii, jj, kk, b, p1, p2, p, k, x0, x1, y0, y1, z0, z1, dbox2, dx, dy, dz, d2, &
!$omp& leftd, rightd, backd, frontd, botd, topd, lower2, bestwall) &
!$omp& schedule(static)
      do i = 1, kmaxe

         xc = ielem_xxc(i)
         yc = ielem_yyc(i)
         zc = ielem_zzc(i)

         ic = int((xc - xminw) / dxbin) + 1
         jc = int((yc - yminw) / dybin) + 1
         kc = int((zc - zminw) / dzbin) + 1

         if (ic < 1) ic = 1
         if (ic > nx) ic = nx
         if (jc < 1) jc = 1
         if (jc > ny) jc = ny
         if (kc < 1) kc = 1
         if (kc > nz) kc = nz

         mind2 = tolbig * tolbig
         bestwall = 0
         ielem_hybrid(i) = 0
         ielem_walltrans(i) = 0.0

         do shell = 0, shellmax

            ilo = max(1, ic - shell)
            ihi = min(nx, ic + shell)
            jlo = max(1, jc - shell)
            jhi = min(ny, jc + shell)
            klo = max(1, kc - shell)
            khi = min(nz, kc + shell)

            ! search only the outer surface of the shell
            do kk = klo, khi
               do jj = jlo, jhi
                  do ii = ilo, ihi

                     if (shell > 0) then
                        if (ii > ilo .and. ii < ihi .and. &
                           & jj > jlo .and. jj < jhi .and. &
                           & kk > klo .and. kk < khi) cycle
                     end if

                     b = ii + (jj - 1) * nx + (kk - 1) * nx * ny

                     ! empty bin
                     if (binstart(b) == binstart(b + 1)) cycle

                     ! point-to-bin-box lower bound
                     x0 = xminw + real(ii - 1) * dxbin
                     x1 = xminw + real(ii) * dxbin
                     y0 = yminw + real(jj - 1) * dybin
                     y1 = yminw + real(jj) * dybin
                     z0 = zminw + real(kk - 1) * dzbin
                     z1 = zminw + real(kk) * dzbin

                     if (xc < x0) then
                        dx = x0 - xc
                     else if (xc > x1) then
                        dx = xc - x1
                     else
                        dx = 0.0
                     end if

                     if (yc < y0) then
                        dy = y0 - yc
                     else if (yc > y1) then
                        dy = yc - y1
                     else
                        dy = 0.0
                     end if

                     if (zc < z0) then
                        dz = z0 - zc
                     else if (zc > z1) then
                        dz = zc - z1
                     else
                        dz = 0.0
                     end if

                     dbox2 = dx * dx + dy * dy + dz * dz
                     if (dbox2 >= mind2) cycle

                     p1 = binstart(b)
                     p2 = binstart(b + 1) - 1

                     do p = p1, p2
                        k = binlist(p)

                        dx = wallx(k) - xc
                        dy = wally(k) - yc
                        dz = wallz(k) - zc

                        d2 = dx * dx + dy * dy + dz * dz

                        if (d2 < mind2) then
                           mind2 = d2
                           bestwall = k
                        end if
                     end do

                  end do
               end do
            end do

            ! exact stopping rule:
            ! if the nearest possible point outside the searched box
            ! is already farther than current best, stop
            lower2 = tolbig * tolbig

            if (ilo > 1) then
               leftd = xc - (xminw + real(ilo - 1) * dxbin)
               lower2 = min(lower2, leftd * leftd)
            end if

            if (ihi < nx) then
               rightd = (xminw + real(ihi) * dxbin) - xc
               lower2 = min(lower2, rightd * rightd)
            end if

            if (jlo > 1) then
               backd = yc - (yminw + real(jlo - 1) * dybin)
               lower2 = min(lower2, backd * backd)
            end if

            if (jhi < ny) then
               frontd = (yminw + real(jhi) * dybin) - yc
               lower2 = min(lower2, frontd * frontd)
            end if

            if (klo > 1) then
               botd = zc - (zminw + real(klo - 1) * dzbin)
               lower2 = min(lower2, botd * botd)
            end if

            if (khi < nz) then
               topd = (zminw + real(khi) * dzbin) - zc
               lower2 = min(lower2, topd * topd)
            end if

            if (mind2 <= lower2) exit

         end do

         ielem_walldist(i) = sqrt(mind2)
         if (bestwall .gt. 0) ielem_walltrans(i) = walltr(bestwall)
         if (mind2 < hybridist2) ielem_hybrid(i) = 1

      end do
!$omp end parallel do

!------------------------------------------------------------
! cleanup
!------------------------------------------------------------
      if (allocated(wbid)) deallocate (wbid, wb1, wb2, wb3, wb4)
      deallocate (wallx, wally, wallz, walltr)
      if (allocated(vid)) deallocate (vid, vx, vy, vz)
      deallocate (bincount, binstart, binfill, binlist)

   end subroutine

   subroutine walldistance2d(n, imaxe, xmpielrank)
!> @brief
!> this subroutine establishes the wall distance for every cell in 2d

      implicit none
      integer, allocatable, dimension(:), intent(in) :: xmpielrank !,xmpinrank
      integer, intent(in) :: n
      integer(gid), intent(in) :: imaxe
      integer :: countwall, kmaxe, countwallglobal, i, l, icpu, doyouhavewall, howmanyhavewall, counterall, j
      integer :: counterall2, wall1, wall2, wall3, wall4, wall5, wall6, ioy, wl1, wl2, wl3, wl4, k
      real, allocatable, dimension(:, :) :: wallelemarraycord, wallelemarraycordglobal
      real :: distance
      character(len=12) :: bndfile, vrtfile
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      type :: awallboundary
         integer :: globalid, wbid, wb1, wb2, wb3, wb4, numnodes !,wbdescr
         real :: wallx, wally, wallz, walltrans
      end type
      type(awallboundary), allocatable, dimension(:) :: dwallbnd
      type :: anodeswall
         integer :: id
         real :: wnx, wny, wnz
      end type
      type(anodeswall), allocatable, dimension(:) :: dwallvrt
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! how many element for this block have wall
      kmaxe = xmpielrank(n)
      countwall = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do l = 1, ielem_ifca(i)
               if (ielem_ibounds(i, l) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, l)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, l)) .eq. 99)) then
                     countwall = countwall + 1
                  end if

               end if
            end do
         end if
      end do
! how many for all cpu blocks
      call mpi_allreduce(countwall, countwallglobal, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

!  print*,countwallglobal,'total wall elements',n
      allocate (dwallbnd(countwallglobal))

      if (mesh_enabled) then
         if (size(mesh_wallxyz, 2) /= countwallglobal) call mesh_fail('2D wall count differs from local mesh')
         do i = 1, countwallglobal
            dwallbnd(i)%wallx = mesh_wallxyz(1, i)
            dwallbnd(i)%wally = mesh_wallxyz(2, i)
            dwallbnd(i)%walltrans = 0.0
            if (transition_model == 1) then
               if (transition_axis == 2) then
                  dwallbnd(i)%walltrans = dwallbnd(i)%wally - transition_location
               else
                  dwallbnd(i)%walltrans = dwallbnd(i)%wallx - transition_location
               end if
            end if
         end do
      else
      countwall = 0
      bndfile = 'GRID.bnd'
      vrtfile = 'GRID.vrt'
      if (binio .eq. 0) open (10, file=bndfile, form='formatted', status='old', action='read', iostat=ioy)
      if (binio .eq. 1) open (10, file=bndfile, form='unformatted', status='old', action='read', iostat=ioy)
! find the nodes id of the wall globally from the bnd file
      countwall = 0
      if (binio .eq. 0) then
         do i = 1, imaxb
            read (10, *) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then ! wall face
               countwall = countwall + 1
               dwallbnd(countwall)%wbid = wall1; dwallbnd(countwall)%wb1 = wall2; dwallbnd(countwall)%wb2 = wall3
               dwallbnd(countwall)%wb3 = wall4; dwallbnd(countwall)%wb4 = wall5
            end if
         end do
      else
         do i = 1, imaxb
            read (10) wall1, wall2, wall3, wall4, wall5, wall6
            if (wall6 .eq. 4) then ! wall face
               countwall = countwall + 1
               dwallbnd(countwall)%wbid = wall1; dwallbnd(countwall)%wb1 = wall2; dwallbnd(countwall)%wb2 = wall3
               dwallbnd(countwall)%wb3 = wall4; dwallbnd(countwall)%wb4 = wall5
            end if
         end do

      end if
      close (10)

      allocate (dwallvrt(imaxn))
      if (binio .eq. 0) open (11, file=vrtfile, form='formatted', status='old', action='read')
      if (binio .eq. 1) open (11, file=vrtfile, form='unformatted', status='old', action='read')
! read node coordinates and store
      if (binio .eq. 0) then
         do i = 1, imaxn
            read (11, *) dwallvrt(i)%id, dwallvrt(i)%wnx, dwallvrt(i)%wny
         end do
      else
         do i = 1, imaxn
            read (11) dwallvrt(i)%id, dwallvrt(i)%wnx, dwallvrt(i)%wny
         end do

      end if
      close (11)
! compute and store wall face centers globally
      do i = 1, countwallglobal

         wl1 = dwallbnd(i)%wb1; wl2 = dwallbnd(i)%wb2; wl3 = dwallbnd(i)%wb3; wl4 = dwallbnd(i)%wb4;
         dwallbnd(i)%wallx = (dwallvrt(wl1)%wnx + dwallvrt(wl2)%wnx) / 2.0
         dwallbnd(i)%wally = (dwallvrt(wl1)%wny + dwallvrt(wl2)%wny) / 2.0
         if (transition_model .eq. 1) then
            if (transition_axis .eq. 2) then
               dwallbnd(i)%walltrans = dwallbnd(i)%wally - transition_location
            else
               dwallbnd(i)%walltrans = dwallbnd(i)%wallx - transition_location
            end if
         else
            dwallbnd(i)%walltrans = 0.0
         end if

      end do

      end if
! find distance from element barycenter to the nearest wall for this block.
      kmaxe = xmpielrank(n)
      do i = 1, kmaxe
         distance = tolbig
         ielem_walltrans(i) = 0.0
         do k = 1, countwallglobal
            if (distance .gt. (sqrt(((dwallbnd(k)%wallx - ielem_xxc(i))**2) &
               & + ((dwallbnd(k)%wally - ielem_yyc(i))**2)))) then
               distance = sqrt(((dwallbnd(k)%wallx - ielem_xxc(i))**2) &
                  & + ((dwallbnd(k)%wally - ielem_yyc(i))**2))
               ielem_walldist(i) = distance
               ielem_walltrans(i) = dwallbnd(k)%walltrans

               if (ielem_walldist(i) .lt. hybridist) then
                  ielem_hybrid(i) = 1
               end if

            end if
         end do

      end do

      deallocate (dwallbnd)
      if (allocated(dwallvrt)) deallocate (dwallvrt)

   end subroutine

   subroutine outwritegridbs
!> @brief
!> this subroutine writes the wall surface grid in tecplotm binary format for 3d meshes
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog
      character * 1 nulchar
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      inquire (file='surf.plt', exist=herev)

      if (herev) then
         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            deallocate (inog)
         end if

      else

         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do
            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2

            nullptr = 0
            debug = 0
            filetype = 1
            visdouble = 1
            imax = igf2
            jmax = totwalls
            kmax = 0
            ZONETYPE = 3
            soltime = 360.0
            strandid = 0
            parentzn = 0
            isblock = 1
            icellmax = 0
            jcellmax = 0
            kcellmax = 0
            nfconns = 0
            fnmode = 0
            shrconn = 0
            nulchar = char(0)

            ierr = tecini112('simple dataset'//nulchar, &
               & 'x y z'//nulchar, &
               & 'surf.plt'//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

            ierr = teczne112('walls'//nulchar, &
               & zonetype, &
               & imax, &
               & jmax, &
               & kmax, &
               & icellmax, &
               & jcellmax, &
               & kcellmax, &
               & soltime, &
               & strandid, &
               & parentzn, &
               & isblock, &
               & nfconns, &
               & fnmode, &
               & 0, &
               & 0, &
               & 0, &
               & null, &
               & null, &
               & null, &
               & shrconn)

            allocate (xbin(igf2))
            allocate (ybin(igf2))
            allocate (zbin(igf2))
            if (binio .eq. 0) open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            igf2 = 0
            if (binio .eq. 0) then
               do i = 1, imaxn
                  read (96, *) j, x, y, z

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler
                     zbin(igf2) = z / scaler
                  end if
               end do
            else
               do i = 1, imaxn
                  read (96) j, x, y, z

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler
                     zbin(igf2) = z / scaler
                  end if
               end do

            end if

            close (96)

            ierr = tecdat112(igf2, xbin, 1) !!! why not xbin instead of xbin(1) ??

            ierr = tecdat112(igf2, ybin, 1)

            ierr = tecdat112(igf2, zbin, 1)

            deallocate (xbin, ybin, zbin)

            if (binio .eq. 0) open (98, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (icon(4, totwalls))
            icon = 0
            cv = 0
            igf2 = 0
            if (binio .eq. 0) then
               do k = 1, imaxb

                  read (98, *) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)
                     icon(3, igf2) = inog(l)
                     icon(4, igf2) = inog(m)

                  end if
                  !cv=cv+4

               end do
            else
               do k = 1, imaxb

                  read (98) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)
                     icon(3, igf2) = inog(l)
                     icon(4, igf2) = inog(m)

                  end if
                  !cv=cv+4

               end do

            end if

            close (98)
            ierr = tecnod112(icon)
            !ierr = tecnod112(icon)
            deallocate (icon)
            deallocate (inog)

            ierr = tecend112()

         end if

         call mpi_barrier(mpi_comm_world, ierror)

      end if

   end subroutine outwritegridbs

   subroutine outwritegrids
!> @brief
!> this subroutine writes the wall surface grid in tecplotm ascii format for 3d meshes
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      inquire (file='surf.plt', exist=herev)

      if (herev) then
         if ((n .eq. 0) .and. (totwalls .gt. 0)) then

            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')

            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            deallocate (inog)
         end if

      else

         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1
                     inog(l) = 1
                     inog(m) = 1
                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            open (97, file='surf.plt', form='formatted', status='new', action='write')
            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y","z"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

            allocate (xbin(igf2))
            allocate (ybin(igf2))
            allocate (zbin(igf2))
            if (binio .eq. 0) then
               open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96, *) j, x, y, z

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler
                     zbin(igf2) = z / scaler
                  end if
               end do

               close (96)
            else
               open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96) j, x, y, z

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler
                     zbin(igf2) = z / scaler
                  end if
               end do

               close (96)

            end if

            write (97, *) xbin(1:igf2)
            write (97, *) ybin(1:igf2)
            write (97, *) zbin(1:igf2)

            deallocate (xbin, ybin, zbin)
            if (binio .eq. 0) open (98, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (icon(4, totwalls))
            icon = 0
            cv = 0
            igf2 = 0
            if (binio .eq. 0) then
               do k = 1, imaxb

                  read (98, *) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)
                     icon(3, igf2) = inog(l)
                     icon(4, igf2) = inog(m)

                  end if
                  !cv=cv+4

               end do
            else
               do k = 1, imaxb

                  read (98) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)
                     icon(3, igf2) = inog(l)
                     icon(4, igf2) = inog(m)

                  end if
                  !cv=cv+4

               end do

            end if

            close (98)

            do i = 1, igf2
               write (97, *) icon(1:4, i)
            end do

            deallocate (icon)
            deallocate (inog)

            close (97)

         end if

         call mpi_barrier(mpi_comm_world, ierror)

      end if

   end subroutine outwritegrids

   subroutine outwritegrids2d
!> @brief
!> this subroutine writes the wall surface grid in tecplot ascii format for 2d meshes
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      inquire (file='surf.plt', exist=herev)

      if (herev) then
         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do
            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            deallocate (inog)
         end if

      else

         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            open (97, file='surf.plt', form='formatted', status='new', action='write')
            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FELINE,', 'DATAPACKING = BLOCK'

            allocate (xbin(igf2))
            allocate (ybin(igf2))
            if (binio .eq. 0) then
               open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96, *) j, x, y

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler

                  end if
               end do

               close (96)
            else
               open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96, *) j, x, y

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler

                  end if
               end do

               close (96)

            end if

            write (97, *) xbin(1:igf2)
            write (97, *) ybin(1:igf2)

            deallocate (xbin, ybin)
            if (binio .eq. 0) open (98, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (icon(2, totwalls))
            icon = 0
            cv = 0
            igf2 = 0
            if (binio .eq. 0) then
               do k = 1, imaxb

                  read (98, *) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)

                  end if
               end do
            else
               do k = 1, imaxb

                  read (98) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)

                  end if
               end do

            end if

            close (98)

            do i = 1, igf2
               write (97, *) icon(1:2, i)
            end do

            deallocate (icon)
            deallocate (inog)

            close (97)

         end if

         call mpi_barrier(mpi_comm_world, ierror)

      end if

   end subroutine outwritegrids2d

   subroutine outwritegridbs2d
!> @brief
!> this subroutine writes the wall surface grid in tecplot binary format for 2d meshes
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      integer, dimension(70) :: ivalid
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)

      inquire (file='surf.plt', exist=herev)

      if (herev) then
         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2
            deallocate (inog)
         end if

      else

         if ((n .eq. 0) .and. (totwalls .gt. 0)) then
            if (binio .eq. 0) open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            if (binio .eq. 0) then
               do i = 1, imaxb
                  read (96, *) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do
            else
               do i = 1, imaxb
                  read (96) igf, k, j, l, m, o
                  if (o .eq. 4) then
                     inog(k) = 1
                     inog(j) = 1

                  end if
               end do

            end if
            close (96)
            igf2 = 0
            do i = 1, imaxn
               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
               end if

            end do

            itotalb = igf2

            nullptr = 0
            debug = 0
            filetype = 1
            visdouble = 1
            imax = igf2
            jmax = totwalls
            kmax = 0
            ZONETYPE = 1
            soltime = 360.0
            strandid = 0
            parentzn = 0
            isblock = 1
            icellmax = 0
            jcellmax = 0
            kcellmax = 0
            nfconns = 0
            fnmode = 0
            shrconn = 0
            nulchar = char(0)

            ierr = tecini112('simple dataset'//nulchar, &
               & 'x y'//nulchar, &
               & 'surf.plt'//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

            ierr = teczne112('walls'//nulchar, &
               & zonetype, &
               & imax, &
               & jmax, &
               & kmax, &
               & icellmax, &
               & jcellmax, &
               & kcellmax, &
               & soltime, &
               & strandid, &
               & parentzn, &
               & isblock, &
               & nfconns, &
               & fnmode, &
               & 0, &
               & 0, &
               & 0, &
               & null, &
               & null, &
               & null, &
               & shrconn)

            allocate (xbin(igf2))
            allocate (ybin(igf2))

            if (binio .eq. 0) then
               open (96, file='GRID.vrt', form='formatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96, *) j, x, y

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler

                  end if
               end do

               close (96)
            else
               open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
               igf2 = 0
               do i = 1, imaxn
                  read (96) j, x, y

                  if (inog(i) .eq. 1) then
                     igf2 = igf2 + 1
                     inog(i) = igf2

                     xbin(igf2) = x / scaler
                     ybin(igf2) = y / scaler

                  end if
               end do

               close (96)

            end if

            ierr = tecdat112(igf2, xbin, 1) !!! why not xbin instead of xbin(1) ??

            ierr = tecdat112(igf2, ybin, 1)

            deallocate (xbin, ybin)
            if (binio .eq. 0) open (98, file='GRID.bnd', form='formatted', status='old', action='read')
            if (binio .eq. 1) open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (icon(2, totwalls))
            icon = 0
            cv = 0
            igf2 = 0
            if (binio .eq. 0) then
               do k = 1, imaxb

                  read (98, *) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)

                  end if
                  !cv=cv+4

               end do
            else
               do k = 1, imaxb

                  read (98) igf, i, j, l, m, o
                  if (o .eq. 4) then
                     igf2 = igf2 + 1
                     icon(1, igf2) = inog(i)
                     icon(2, igf2) = inog(j)

                  end if
                  !cv=cv+4

               end do

            end if

            close (98)
            ierr = tecnod112(icon)
            !ierr = tecnod112(icon)
            deallocate (icon)
            deallocate (inog)

            ierr = tecend112()

         end if

         call mpi_barrier(mpi_comm_world, ierror)

      end if

   end subroutine outwritegridbs2d

   subroutine outwritegrid(n)
!> @brief
!> this subroutine writes the 3d grid file in tecplot ascii format
      implicit none
      integer, intent(in) :: n
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, i6, i7, i8, decomf, kd
      integer :: inx, i, k, j, m, o, p, q, jk, ixxff
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar

      if (n .eq. 0) then

         icpuid = n
         kk = 0
         write (proc3, fmt='(i10)') ixxff
         outfile = 'GRID.dat'
!         outfile='out.'//trim(adjustl(proc3))

         if (binio .eq. 0) then

            open (97, file=outfile, form='formatted', status='new', action='write')
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')

            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y","z"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'

            do i = 1, imaxn
               read (96, *) j, x
               write (97, *) x / scaler
            end do

            close (96)
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y
               write (97, *) y / scaler
            end do
            close (96)
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y, z
               write (97, *) z / scaler
            end do
            close (97)
            close (96)

         else
            open (97, file=outfile, form='formatted', status='new', action='write')
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')

            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y","z"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEBRICK,', 'DATAPACKING = BLOCK'

            do i = 1, imaxn
               read (96) j, x
               write (97, *) x / scaler
            end do

            close (96)
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y
               write (97, *) y / scaler
            end do
            close (96)
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y, z
               write (97, *) z / scaler
            end do
            close (97)
            close (96)

         end if
         if (binio .eq. 0) then
            open (96, file='GRID.cel', form='formatted', status='old', action='read')
            open (97, file=outfile, form='formatted', status='old', action='write', position='append')
            do i = 1, imaxe
               read (96, *) ix, i5, i6, i8, i7, i1, i2, i4, i3
               write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
            end do
            close (96)
            close (97)
         else
            open (96, file='GRID.cel', form='unformatted', status='old', action='read')
            open (97, file=outfile, form='formatted', status='old', action='write', position='append')
            do i = 1, imaxe
               read (96) ix, i5, i6, i8, i7, i1, i2, i4, i3
               write (97, *) i6, i2, i1, i5, i8, i4, i3, i7
            end do
            close (96)
            close (97)

         end if
      end if
   end subroutine outwritegrid

   subroutine outwritegrid2d(n)
!> @brief
!> this subroutine writes the 2d grid file in tecplot ascii format
      implicit none
      integer, intent(in) :: n
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, i6, i7, i8, decomf, kd
      integer :: inx, i, k, j, m, o, p, q, jk, ixxff
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar

      if (n .eq. 0) then

         icpuid = n
         kk = 0
         write (proc3, fmt='(i10)') ixxff
         outfile = 'GRID.dat'
!         outfile='out.'//trim(adjustl(proc3))

         if (binio .eq. 0) then
            open (97, file=outfile, form='formatted', status='new', action='write')
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')

            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

            do i = 1, imaxn
               read (96, *) j, x
               write (97, *) x / scaler
            end do

            close (96)
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y
               write (97, *) y / scaler
            end do
            close (96)

            close (97)
         else

            open (97, file=outfile, form='formatted', status='new', action='write')
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')

            write (97, *) 'TITLE="GRID"'
            write (97, *) 'filetype=grid'
            write (97, *) 'VARIABLES="x","y"'
            write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'

            do i = 1, imaxn
               read (96) j, x
               write (97, *) x / scaler
            end do

            close (96)
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y
               write (97, *) y / scaler
            end do
            close (96)

            close (97)

         end if
         if (binio .eq. 0) then
            open (96, file='GRID.cel', form='formatted', status='old', action='read')
            open (97, file=outfile, form='formatted', status='old', action='write', position='append')
            do i = 1, imaxe
               read (96, *) ix, i1, i2, i3, i4
               write (97, *) i1, i2, i3, i4
            end do
            close (96)
            close (97)
         else
            open (96, file='GRID.cel', form='unformatted', status='old', action='read')
            open (97, file=outfile, form='formatted', status='old', action='write', position='append')
            do i = 1, imaxe
               read (96) ix, i1, i2, i3, i4
               write (97, *) i1, i2, i3, i4
            end do
            close (96)
            close (97)

         end if

      end if
   end subroutine outwritegrid2d

   subroutine outwrite3vsb
!> @brief
!> this subroutine writes the 3d surface solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
! !
! dumg=totiw
! call mpi_barrier(mpi_comm_world,ierror)
!
! call mpi_allreduce(dumg,duml,1,mpi_integer,mpi_max,mpi_comm_world,ierror)
! imaxp=duml
!
! allocate(icell(imaxp))
! icell=0
!
! iloop=0
!
! ! if (totiw.gt.0)then
! !
! !    do i=1,totiw
! !         k=ibound_t(i)
! !         do i1=k,k
! !         do j=1,ielem_ifca(k)
! !         if (ielem_percorg(j,k).eq.-4)then
! !         iloop=iloop+1
! !         icell(iloop)=ielem_indexi(j,ibound_t(k))
! !         go to 1043
! !         end if
! !         end do
! !         end do
! !         1043 continue
! !   enddo
! ! end if
! if (totiw.gt.0)then
! do i=1,kmaxe
!   if (ielem_interior(i).eq.1)then
!         do j=1,ielem_ifca(i)
!           if (ielem_ibounds(i,j).gt.0)then
!               if (ibound_icode(ielem_ibounds(i,j)).eq.4)then
!                   iloop=iloop+1
!                     icell(iloop)=ibound_inum(ielem_ibounds(i,j))
!               end if
!           end if
!         end do
!    end if
! end do
! end if
!
! if (n.eq.0)then
!         allocate(icella(imaxp*isize))
!          icella=0
!
! end if
!
! call mpi_gather(icell,imaxp,mpi_integer,icella,imaxp,mpi_integer,0,mpi_comm_world,ierror)
!
! ! if (n.eq.0)then
! ! write(1000+n,*)icella(:)
! !
! !
! ! end if
!
! call mpi_barrier(mpi_comm_world,ierror)
! deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'solution'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,w,energy,pressure,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else

            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,w,energy,pressure'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,k,omega,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,mu,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,k,omega,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,mu,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 3
         !if (( rungekutta .lt. 5).or.( rungekutta .ge. 11)) then
         soltime = t
         !else
         !soltime = it

         !end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(totwalls), xbin2(totwalls))

      else
         allocate (xbin2(1))

      end if

      totiw = xmpiwall(n)
!   if (xmpiwall(n).gt.0)then
      allocate (valuess(xmpiwall(n)))
!   end if
      call mpi_barrier(mpi_comm_world, ierror)

      if (itestcase .le. 2) then
         if (totiw .gt. 0) then
            do i = 1, totiw
               valuess(i) = u_c_val(ibound_t(i), 1, 1)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            if (totiw .gt. 0) then
               do i = 1, totiw
!                                                 if (kkd.eq.5)then
!                                                 if (ielem_ishape(ibound_t(i)).eq.2)then
!                                               valuess(i)=-1000
!                                                 else
!                                                 valuess(i)=ielem_dih(ibound_t(i),kkd)
!                                                 end if
!                                                 else
!                                                 valuess(i)=ielem_dih(ibound_t(i),kkd)
!                                                 end if

                  valuess(i) = u_c_val(ibound_t(i), 1, kkd)
                  if ((kkd .ge. 2) .and. (kkd .le. 4)) then
                     valuess(i) = u_c_val(ibound_t(i), 1, kkd) / u_c_val(ibound_t(i), 1, 1)
                  end if

               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if
         end do

         if (totiw .gt. 0) then
            do i = 1, totiw

               leftv(1:nof_variables) = u_c_val(ibound_t(i), 1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)

               ! if (ielem_ishape(ibound_t(i)).eq.1)then

               !        valuess(i)=ielem_dih(ibound_t(i),6)

               !else

               !       valuess(i)=0.00
               ! end if

            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_ct_val(ibound_t(i), 1, turbulenceequations + passivescalar)

               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = ielem_vortex(ibound_t(i), 1)

               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     do i = 1, totiw
                        valuess(i) = u_ct_val(ibound_t(i), 1, kkd)

                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     do i = 1, totwalls
                        xbin(xmpi_wre(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if

               end do
            end if

            do kkd = 1, 3

               if (totiw .gt. 0) then
                  do i = 1, totiw

                     iconsidered = ibound_t(i)
                     facex = ibound_t2(i)
                     select case (kkd)
                     case (1)

                        call shear_x(iconsidered, facex, shear_temp)
                     case (2)

                        call shear_y(iconsidered, facex, shear_temp)

                     case (3)
                        call shear_z(iconsidered, facex, shear_temp)
                     end select
                     valuess(i) = shear_temp
                  end do
               end if

               call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                  & mpi_comm_world, ierror)

               if (n .eq. 0) then
                  do i = 1, totwalls
                     xbin(xmpi_wre(i)) = xbin2(i)
                  end do
                  ierr = tecdat112(totwalls, xbin, 1)
               end if

            end do

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (valuelocation, out1, xbin)
      end if
!   if (totiw.gt.0)then
      deallocate (valuess, xbin2)
!   end if

   end subroutine outwrite3vsb

   subroutine outwrite3vsb2d
!> @brief
!> this subroutine writes the 2d surface solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
!
      totiw = xmpiwall(n)
! call mpi_barrier(mpi_comm_world,ierror)
!
! call mpi_allreduce(dumg,duml,1,mpi_integer,mpi_max,mpi_comm_world,ierror)
! imaxp=duml
!
! allocate(icell(imaxp))
! icell=0
!
! iloop=0

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if
! if (totiw.gt.0)then
!
! do i=1,kmaxe
!   if (ielem_interior(i).eq.1)then
!         do j=1,ielem_ifca(i)
!           if (ielem_ibounds(i,j).gt.0)then
!               if (ibound_icode(ielem_ibounds(i,j)).eq.4)then
!                   iloop=iloop+1
!                     icell(iloop)=ibound_inum(ielem_ibounds(i,j))
!               end if
!           end if
!         end do
!    end if
! end do
! end if
!
! if (n.eq.0)then
!         allocate(icella(imaxp*isize))
!          icella=0
!
! end if
!
! call mpi_gather(icell,imaxp,mpi_integer,icella,imaxp,mpi_integer,0,mpi_comm_world,ierror)

! if (n.eq.0)then

!
!
! end if

! call mpi_barrier(mpi_comm_world,ierror)
! deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'solution'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,energy,pressure,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else

            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,energy,pressure'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,k,omega,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,mu,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,k,omega,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,mu,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 1
         !if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = t
         !else
         !soltime = it

         !end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(totwalls), xbin2(totwalls))

      else
         allocate (xbin2(1))

      end if

      totiw = xmpiwall(n)
!   if (xmpiwall(n).gt.0)then
      allocate (valuess(xmpiwall(n)))
!   end if

      if (itestcase .le. 2) then

         if (totiw .gt. 0) then
            do i = 1, totiw
               valuess(i) = u_c_val(ibound_t(i), 1, 1)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 4
            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), 1, kkd)
                  if ((kkd .ge. 2) .and. (kkd .le. 3)) then
                     valuess(i) = u_c_val(ibound_t(i), 1, kkd) / u_c_val(ibound_t(i), 1, 1)
                  end if

               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

         end do

         if (totiw .gt. 0) then
            do i = 1, totiw
               leftv(1:nof_variables) = u_c_val(ibound_t(i), 1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(4)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if

         if (passivescalar .gt. 0) then

            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_ct_val(ibound_t(i), 1, turbulenceequations + passivescalar)
               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = ielem_vortex(ibound_t(i), 1)
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  if (totiw .gt. 0) then
                     do i = 1, totiw
                        valuess(i) = u_ct_val(ibound_t(i), 1, kkd)
                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     do i = 1, totwalls
                        xbin(xmpi_wre(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if
               end do
            end if

            do kkd = 1, 2
               if (totiw .gt. 0) then
                  do i = 1, totiw
                     iconsidered = ibound_t(i)
                     facex = ibound_t2(i)
                     select case (kkd)
                     case (1)

                        call shear_x2d(iconsidered, facex, shear_temp)
                     case (2)
                        call shear_y2d(iconsidered, facex, shear_temp)

                     end select
                     valuess(i) = shear_temp
                  end do
               end if

               call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                  & mpi_comm_world, ierror)

               if (n .eq. 0) then
                  do i = 1, totwalls
                     xbin(xmpi_wre(i)) = xbin2(i)
                  end do
                  ierr = tecdat112(totwalls, xbin, 1)
               end if

            end do

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1)
      end if

!   if (totiw.gt.0)then
      deallocate (valuess, xbin2)
!   end if

   end subroutine outwrite3vsb2d

   subroutine outwrite3vs
!> @brief
!> this subroutine writes the 3d surface solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
!
      dumg = totiw
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      iloop = 0

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if
      if (totiw .gt. 0) then
         do i = 1, kmaxe
            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                        iloop = iloop + 1
                        icell(iloop) = ibound_inum(ielem_ibounds(i, j))
                     end if
                  end if
               end do
            end if
         end do
      end if

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

         open (97, file=outfile, form='formatted', status='new', action='write')
      end if

      if (n .eq. 0) then
         write (97, *) 'FILETYPE=SOLUTION'
         write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar"'
         write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
         write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
         write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
      end if

      if (itestcase .le. 2) then
         nvar1 = 1

         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
            end if
         else

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, &
                     & *) &
                     & 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","K","OMEGA","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED,[13] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, &
                     & *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","MU","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 0) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED,[11] = CELLCENTERED)'
               end if
            end if
         else
            if (turbulenceequations .eq. 2) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","K","OMEGA","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 1) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","m","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED,[11] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 0) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED)'
               end if
            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         valuelocation(:) = 0

         allocate (valuesa(imaxp * isize))
         allocate (xbin(totwalls))
         valuesa = 0.0

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = 0.0

      if (itestcase .le. 2) then
         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  valuess(icount_wall) = u_c_val(ibound_which(i), 1, 1)
               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)

         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_c_val(ibound_which(i), 1, kkd)
                     if ((kkd .ge. 2) .and. (kkd .le. 4)) then
                        valuess(icount_wall) = u_c_val(ibound_which(i), 1, kkd) / u_c_val(ibound_which(i), 1, 1)
                     end if
                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  leftv(1:nof_variables) = u_c_val(ibound_which(i), 1, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(icount_wall) = leftv(5)

               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_ct_val(ibound_which(i), 1, turbulenceequations + passivescalar)

                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = ielem_vortex(ibound_which(i), 1)

                  end if
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           valuess(icount_wall) = u_ct_val(ibound_which(i), 1, kkd)

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, 3

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           iconsidered = ibound_which(i)
                           facex = ibound_face(i)
                           select case (kkd)
                           case (1)

                              call shear_x(iconsidered, facex, shear_temp)
                           case (2)
                              call shear_y(iconsidered, facex, shear_temp)
                           case (3)
                              call shear_z(iconsidered, facex, shear_temp)
                           end select
                           valuess(icount_wall) = shear_temp

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then

         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwrite3vs

   subroutine outwrite3vs2d
!> @brief
!> this subroutine writes the 2d surface solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
!
      dumg = totiw
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      iloop = 0

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if
      if (totiw .gt. 0) then
         do i = 1, kmaxe
            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if (ibound_icode(ielem_ibounds(i, j)) .eq. 4) then
                        iloop = iloop + 1
                        icell(iloop) = ibound_inum(ielem_ibounds(i, j))
                     end if
                  end if
               end do
            end if
         end do
      end if

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

         open (97, file=outfile, form='formatted', status='new', action='write')

      end if

      if (itestcase .le. 2) then
         nvar1 = 1

         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if
         else
            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED)'
            end if
!      if (n.eq.0)ierr =  tecini112('sols'//nulchar, &
!                     'density,u,v,energy,pressure'//nulchar, &
!                     out1//nulchar, &
!                     '.'//nulchar, &
!                     filetype, &
!                     debug, &
!                     visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","K","OMEGA","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED, [11] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","m","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED)'
               end if

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","K","OMEGA","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED)'
               end if
!               if (n.eq.0)ierr =  tecini112('sols'//nulchar, &
!                     'density,u,v,energy,pressure,vortex,k,omega,ssx,ssy'//nulchar, &
!                     out1//nulchar, &
!                     '.'//nulchar, &
!                     filetype, &
!                     debug, &
!                     visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","MU","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED)'

               end if

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 1
         ! if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = t
         !else
         !soltime = it

         !end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

!  ierr= teczne112('grid2'//nulchar, &
!                     zonetype, &
!                     imax, &
!                     jmax, &
!                     kmax, &
!                     icellmax, &
!                     jcellmax, &
!                     kcellmax, &
!                     soltime, &
!                     strandid, &
!                     parentzn, &
!                     isblock, &
!                     nfconns, &
!                     fnmode, &
!                     0, &
!                     0, &
!                     0, &
!                     null, &
!                     valuelocation, &
!                     null, &
!                     shrconn)

         allocate (valuesa(imaxp * isize))
         allocate (xbin(totwalls))
         valuesa = 0.0

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = 0.0

      if (itestcase .le. 2) then
         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  valuess(icount_wall) = u_c_val(ibound_which(i), 1, 1)
               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
!     ierr = tecdat112(totwalls,xbin,1)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 4
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_c_val(ibound_which(i), 1, kkd)
                     if ((kkd .ge. 2) .and. (kkd .le. 3)) then
                        valuess(icount_wall) = u_c_val(ibound_which(i), 1, kkd) / u_c_val(ibound_which(i), 1, 1)
                     end if
                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  leftv(1:nof_variables) = u_c_val(ibound_which(i), 1, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(icount_wall) = leftv(4)

               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_ct_val(ibound_which(i), 1, turbulenceequations + passivescalar)

                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = ielem_vortex(ibound_which(i), 1)

                  end if
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           valuess(icount_wall) = u_ct_val(ibound_which(i), 1, kkd)

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, 2

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           iconsidered = ibound_which(i)
                           facex = ibound_face(i)
                           select case (kkd)
                           case (1)

                              call shear_x2d(iconsidered, facex, shear_temp)
                           case (2)
                              call shear_y2d(iconsidered, facex, shear_temp)

                           end select
                           valuess(icount_wall) = shear_temp

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then

         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwrite3vs2d

   subroutine outwrite3vbav
!> @brief
!> this subroutine writes the 3d averaged solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(13))

      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "VOL_AVER_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if
      call mpi_barrier(mpi_comm_world, ierror)

      nvar1 = 11
      if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
         & 'r_mean,u_mean,v_mean,w_mean,p_mean,u_rms,v_rms,w_rms,uv,uw,wv'//nulchar, &
         & out1//nulchar, &
         & '.'//nulchar, &
         & filetype, &
         & debug, &
         & visdouble)

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 5

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(imaxe), xbin2(imaxe))

      end if

      allocate (valuess(kmaxe))
      valuess = zero

      do kkd = 1, 5
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, ind1, kkd)
            if ((kkd .ge. 2) .and. (kkd .le. 4)) then
               valuess(i) = u_c_val(i, ind1, kkd) / u_c_val(i, ind1, 1)
            end if
            if (kkd .eq. 5) then
               leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)

            end if

         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

      end do
      do kkd = 1, 6

         do i = 1, kmaxe

            valuess(i) = u_c_rms(i, kkd)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if
      end do

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1, xbin2)
      end if

      deallocate (valuess, variables)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwrite3vbav

   subroutine outwrite3vb2dav
!> @brief
!> this subroutine writes the 2d averaged solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(10))

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "VOL_AVER_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if
      call mpi_barrier(mpi_comm_world, ierror)

      nvar1 = 7
      if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
         & 'r_mean,u_mean,v_mean,p_mean,u_rms,v_rms,uv'//nulchar, &
         & out1//nulchar, &
         & '.'//nulchar, &
         & filetype, &
         & debug, &
         & visdouble)

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 3

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe))
         valuesa = zero

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = zero

      do kkd = 1, 4
         do i = 1, kmaxe
            valuess(i) = u_c_rms(i, kkd)
            if ((kkd .ge. 2) .and. (kkd .le. 3)) then
               valuess(i) = u_c_val(i, ind1, kkd) / u_c_val(i, ind1, 1)
            end if
            if (kkd .eq. 4) then
               leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(4)

            end if

         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do
      do kkd = 1, 3
         do i = 1, kmaxe

            valuess(i) = u_c_val(i, 5, kkd)
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            ierr = tecdat112(imaxe, xbin, 1)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwrite3vb2dav

   subroutine outwrite3vav
!> @brief
!> this subroutine writes the 3d averaged solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(13))

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "VOL_AVER_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)
         open (97, file=outfile, form='formatted', status='new', action='write')
         write (97, *) 'FILETYPE=SOLUTION'
         write (97, *) 'VARIABLES="r_mean","u_mean","v_mean","w_mean","p_mean","u_rms","v_rms","w_rms","uv","uw","wv"'
         write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
         write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
         write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
         write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED)'
      end if
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe))
         valuesa = zero

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = zero

      do kkd = 1, 5
         do i = 1, kmaxe
            valuess(i) = u_c_rms(i, kkd)
            if ((kkd .ge. 2) .and. (kkd .le. 4)) then
               valuess(i) = u_c_val(i, 5, kkd) / u_c_val(i, 5, 1)
            end if
            if (kkd .eq. 5) then
               leftv(1:nof_variables) = u_c_val(i, 5, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)

            end if

         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do
      do kkd = 1, 6
         do i = 1, kmaxe

            valuess(i) = u_c_val(i, 5, kkd)
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do

      if (n .eq. 0) then
         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwrite3vav

   subroutine outwrite3v2dav
!> @brief
!> this subroutine writes the 2d averaged solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(10))

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "VOL_AVER_"//trim(adjustl(proc3))//".plt" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)
         open (97, file=outfile, form='formatted', status='new', action='write')

      end if
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         write (97, *) 'FILETYPE=SOLUTION'
         write (97, *) 'VARIABLES="r_mean","u_mean","v_mean","p_mean","u_rms","v_rms","uv"'
         write (97, *) 'Zone N=', imaxn, ',E=', imaxe, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
         write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
         write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
      end if

      nvar1 = 7

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = imaxn
         jmax = imaxe
         kmax = 0
         ZONETYPE = 3

         soltime = t

         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe))
         valuesa = zero

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = zero

      do kkd = 1, 4
         do i = 1, kmaxe
            valuess(i) = u_c_val(i, 5, kkd)
            if ((kkd .ge. 2) .and. (kkd .le. 3)) then
               valuess(i) = u_c_val(i, 5, kkd) / u_c_val(i, 5, 1)
            end if
            if (kkd .eq. 4) then
               leftv(1:nof_variables) = u_c_val(i, 5, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(4)

            end if

         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do
      do kkd = 1, 3
         do i = 1, kmaxe

            valuess(i) = u_c_val(i, 5, 1)
         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:imaxe)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end do

      if (n .eq. 0) then
         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwrite3v2dav

   subroutine outwrite3vsbav
!> @brief
!> this subroutine writes the 3d surface averaged solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
!

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_AV"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'solution'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,w,energy,pressure,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else

            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,w,energy,pressure'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,k,omega,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,mu,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,passivescalar,vortex,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,k,omega,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,mu,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,w,energy,pressure,vortex,ssx,ssy,ssz'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 3
!       if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = t
!       else
!       soltime = it

!       end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(totwalls), xbin2(totwalls))

      end if

      totiw = xmpiwall(n)
!   if (xmpiwall(n).gt.0)then
      allocate (valuess(xmpiwall(n)))
!   end if

      if (itestcase .le. 2) then

         if (totiw .gt. 0) then
            do i = 1, totiw
               valuess(i) = u_c_rms(ibound_t(i), j)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), ind1, kkd)
                  if ((kkd .ge. 2) .and. (kkd .le. 4)) then
                     valuess(i) = u_c_val(ibound_t(i), ind1, kkd) / u_c_val(ibound_t(i), ind1, 1)
                  end if

               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if
         end do

         if (totiw .gt. 0) then
            do i = 1, totiw
               leftv(1:nof_variables) = u_c_val(ibound_t(i), ind1, 1:nof_variables)

               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)

            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do
            ierr = tecdat112(totwalls, xbin, 1)
         end if

         if (passivescalar .gt. 0) then

            if (totiw .gt. 0) then
               do i = 1, totiw

                  valuess(i) = u_ct_val(ibound_t(i), ind1, turbulenceequations + passivescalar)

               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               do i = 1, totiw

                  valuess(i) = ielem_vortex(ibound_t(i), 1)

               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, totwalls
                  xbin(xmpi_wre(i)) = xbin2(i)
               end do
               ierr = tecdat112(totwalls, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     do i = 1, totiw

                        valuess(i) = u_ct_val(ibound_t(i), ind1, kkd)

                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     do i = 1, totwalls
                        xbin(xmpi_wre(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if
               end do
            end if

            if (itestcase .eq. 4) then
               do kkd = 1, 3

                  if (totiw .gt. 0) then
                     do i = 1, totiw

                        iconsidered = ibound_t(i)
                        facex = ibound_t2(i)
                        select case (kkd)
                        case (1)

                           call shear_x_av(iconsidered, facex, shear_temp)
                        case (2)
                           call shear_y_av(iconsidered, facex, shear_temp)
                        case (3)
                           call shear_z_av(iconsidered, facex, shear_temp)
                        end select
                        valuess(i) = shear_temp

                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     do i = 1, totwalls
                        xbin(xmpi_wre(i)) = xbin2(i)
                     end do
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1, xbin2)
      end if

!  if (totiw.gt.0)then
      deallocate (valuess)
!   end if

   end subroutine outwrite3vsbav

   subroutine outwrite3vsb2dav
!> @brief
!> this subroutine writes the 2d surface averaged solution file in tecplot binary format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)

!
! dumg=totiw
! call mpi_barrier(mpi_comm_world,ierror)
!
! call mpi_allreduce(dumg,duml,1,mpi_integer,mpi_max,mpi_comm_world,ierror)
! imaxp=duml
!
! allocate(icell(imaxp))
! icell=0
!
! iloop=0
!
! ! if (totiw.gt.0)then
! !
! !    do i=1,totiw
! !         k=ibound_t(i)
! !         do i1=k,k
! !         do j=1,ielem_ifca(k)
! !         if (ielem_percorg(j,k).eq.-4)then
! !         iloop=iloop+1
! !         icell(iloop)=ielem_indexi(j,ibound_t(k))
! !         go to 1043
! !         end if
! !         end do
! !         end do
! !         1043 continue
! !   enddo
! ! end if
! if (totiw.gt.0)then
! do i=1,kmaxe
!   if (ielem_interior(i).eq.1)then
!         do j=1,ielem_ifca(i)
!           if (ielem_ibounds(i,j).gt.0)then
!               if (ibound_icode(ielem_ibounds(i,j)).eq.4)then
!                   iloop=iloop+1
!                     icell(iloop)=ibound_inum(ielem_ibounds(i,j))
!               end if
!           end if
!         end do
!    end if
! end do
! end if
!
! if (n.eq.0)then
!         allocate(icella(imaxp*isize))
!          icella=0
!
! end if
!
! call mpi_gather(icell,imaxp,mpi_integer,icella,imaxp,mpi_integer,0,mpi_comm_world,ierror)
!
! ! if (n.eq.0)then
!
! !
! !
! ! end if
!
! call mpi_barrier(mpi_comm_world,ierror)
! deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_AV"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

      end if

      if (itestcase .le. 2) then
         nvar1 = 1
         if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
            & 'solution'//nulchar, &
            & out1//nulchar, &
            & '.'//nulchar, &
            & filetype, &
            & debug, &
            & visdouble)

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then
            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,energy,pressure,passivescalar'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)
         else

            if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
               & 'density,u,v,energy,pressure'//nulchar, &
               & out1//nulchar, &
               & '.'//nulchar, &
               & filetype, &
               & debug, &
               & visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,k,omega,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,mu,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,passivescalar,vortex,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,k,omega,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,mu,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)
            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) ierr = tecini112('sols'//nulchar, &
                  & 'density,u,v,energy,pressure,vortex,ssx,ssy'//nulchar, &
                  & out1//nulchar, &
                  & '.'//nulchar, &
                  & filetype, &
                  & debug, &
                  & visdouble)

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 1
!       if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = t
!       else
!       soltime = it

!       end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

         ierr = teczne112('grid2'//nulchar, &
            & zonetype, &
            & imax, &
            & jmax, &
            & kmax, &
            & icellmax, &
            & jcellmax, &
            & kcellmax, &
            & soltime, &
            & strandid, &
            & parentzn, &
            & isblock, &
            & nfconns, &
            & fnmode, &
            & 0, &
            & 0, &
            & 0, &
            & null, &
            & valuelocation, &
            & null, &
            & shrconn)

         allocate (xbin(totwalls), xbin2(totwalls))

      end if

      totiw = xmpiwall(n)
!   if (xmpiwall(n).gt.0)then
      allocate (valuess(xmpiwall(n)))
!   end if

      if (itestcase .le. 2) then

         if (totiw .gt. 0) then
            do i = 1, totiw
               valuess(i) = u_c_val(ibound_t(i), 5, 1)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            ierr = tecdat112(totwalls, xbin, 1)
         end if
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 4
            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), 5, kkd)
                  if ((kkd .ge. 2) .and. (kkd .le. 3)) then
                     valuess(i) = u_c_val(ibound_t(i), 5, kkd) / u_c_val(ibound_t(i), 5, 1)
                  end if
               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               ierr = tecdat112(totwalls, xbin, 1)
            end if
         end do

         if (totiw .gt. 0) then
            do i = 1, totiw
               leftv(1:nof_variables) = u_c_val(ibound_t(i), 5, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(4)
            end do
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then
            ierr = tecdat112(totwalls, xbin, 1)
         end if

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               do i = 1, totiw

                  valuess(i) = u_ct_val(ibound_t(i), 5, turbulenceequations + passivescalar)
               end do
            end if

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               ierr = tecdat112(totwalls, xbin, 1)
            end if

         end if

         if (itestcase .eq. 4) then
            if (totiw .gt. 0) then
               do i = 1, totiw

                  valuess(i) = ielem_vortex(ibound_t(i), 1)
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
               & mpi_comm_world, ierror)

            if (n .eq. 0) then
               ierr = tecdat112(totwalls, xbin, 1)
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations
                  if (totiw .gt. 0) then
                     do i = 1, totiw

                        valuess(i) = u_ct_val(ibound_t(i), 5, kkd)
                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if
               end do
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, 2
                  if (totiw .gt. 0) then
                     do i = 1, totiw
                        iconsidered = ibound_t(i)
                        facex = ibound_t2(i)
                        select case (kkd)
                        case (1)

                           call shear_x2d_av(iconsidered, facex, shear_temp)
                        case (2)
                           call shear_y2d_av(iconsidered, facex, shear_temp)

                        end select
                        valuess(i) = shear_temp

                     end do
                  end if

                  call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
                     & mpi_comm_world, ierror)

                  if (n .eq. 0) then
                     ierr = tecdat112(totwalls, xbin, 1)
                  end if
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then
         ierr = tecend112()
         deallocate (xbin, valuelocation, out1, xbin2)
      end if

!   if (totiw.gt.0)then
      deallocate (valuess)
!   end if

   end subroutine outwrite3vsb2dav

   subroutine outwrite3vsav
!> @brief
!> this subroutine writes the 3d surface averaged solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      integer :: iconsidered, facex
      real :: shear_temp

      kmaxe = xmpielrank(n)
!
      dumg = totiw
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      iloop = 0

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if
      if (totiw .gt. 0) then
         do i = 1, kmaxe
            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if (ibound_icode(ielem_ibounds(i, j)) .eq. 4) then
                        iloop = iloop + 1
                        icell(iloop) = ibound_inum(ielem_ibounds(i, j))
                     end if
                  end if
               end do
            end if
         end do
      end if

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_AV"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

         open (97, file=outfile, form='formatted', status='new', action='write')
      end if

      if (n .eq. 0) then
         write (97, *) 'FILETYPE=SOLUTION'
         write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar"'
         write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
         write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
         write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
      end if

      if (itestcase .le. 2) then
         nvar1 = 1

         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED)'
            end if
         else

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, &
                     & *) &
                     & 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","K","OMEGA","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED,[13] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, &
                     & *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","MU","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 0) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","passivescalar","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED,[11] = CELLCENTERED)'
               end if
            end if
         else
            if (turbulenceequations .eq. 2) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","K","OMEGA","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED, [11] = CELLCENTERED,[12] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 1) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","m","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED,[11] = CELLCENTERED)'
               end if
            end if
            if (turbulenceequations .eq. 0) then

               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","W","energy","Pressure","VORTEX","ssx","ssy","ssz"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED,[7] = CELLCENTERED,[8] = CELLCENTERED,[9] = CELLCENTERED,'
                  write (97, *) '[10] = CELLCENTERED)'
               end if
            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         valuelocation(:) = 0

         allocate (valuesa(imaxp * isize))
         allocate (xbin(totwalls))
         valuesa = 0.0

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = 0.0

      if (itestcase .le. 2) then
         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  valuess(icount_wall) = u_c_val(ibound_which(i), 5, 1)
               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)

         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 5
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_c_val(ibound_which(i), 5, kkd)
                     if ((kkd .ge. 2) .and. (kkd .le. 4)) then
                        valuess(icount_wall) = u_c_val(ibound_which(i), 5, kkd) / u_c_val(ibound_which(i), 5, 1)
                     end if
                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  leftv(1:nof_variables) = u_c_val(ibound_which(i), 5, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(icount_wall) = leftv(5)

               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_ct_val(ibound_which(i), 5, turbulenceequations + passivescalar)

                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = ielem_vortex(ibound_which(i), 1)

                  end if
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           valuess(icount_wall) = u_ct_val(ibound_which(i), 5, kkd)

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, 3

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           iconsidered = ibound_which(i)
                           facex = ibound_face(i)
                           select case (kkd)
                           case (1)

                              call shear_x_av(iconsidered, facex, shear_temp)
                           case (2)
                              call shear_y_av(iconsidered, facex, shear_temp)
                           case (3)
                              call shear_z_av(iconsidered, facex, shear_temp)
                           end select
                           valuess(icount_wall) = shear_temp

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then

         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwrite3vsav

   subroutine outwrite3vs2dav
!> @brief
!> this subroutine writes the 2d surface averaged solution file in tecplot ascii format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm, nx, ny, nz, ssx, ssy, ssz, ssp, tauyx, tauzx, tauzy
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd, im
      real, dimension(8) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=20) :: proc, outfile, proc3, surfile, proc4
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnod112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype, iloop
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      real :: shear_temp
      integer :: iconsidered, facex

      kmaxe = xmpielrank(n)
!
      dumg = totiw
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      iloop = 0

! if (totiw.gt.0)then
!
!    do i=1,totiw
!         k=ibound_t(i)
!         do i1=k,k
!         do j=1,ielem_ifca(k)
!         if (ielem_percorg(j,k).eq.-4)then
!         iloop=iloop+1
!         icell(iloop)=ielem_indexi(ibound_t(k),j)
!         go to 1043
!         end if
!         end do
!         end do
!         1043 continue
!   enddo
! end if
      if (totiw .gt. 0) then
         do i = 1, kmaxe
            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if (ibound_icode(ielem_ibounds(i, j)) .eq. 4) then
                        iloop = iloop + 1
                        icell(iloop) = ibound_inum(ielem_ibounds(i, j))
                     end if
                  end if
               end do
            end if
         end do
      end if

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

! if (n.eq.0)then

!
!
! end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then

         nullptr = 0
         debug = 0
         filetype = 2
         visdouble = 1

         nulchar = char(0)

         write (proc3, fmt='(i10)') it
         !proc4=".plt"
         outfile = "SURF_AV"//trim(adjustl(proc3))//'.plt'
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
!         out1=out1//char(0)

         open (97, file=outfile, form='formatted', status='new', action='write')

      end if

      if (itestcase .le. 2) then
         nvar1 = 1

         if (n .eq. 0) then
            write (97, *) 'FILETYPE=SOLUTION'
            write (97, *) 'VARIABLES="solution"'
            write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
            write (97, *) ',VARLOCATION = ([1] = CELLCENTERED)'
         end if

      end if
      if (itestcase .eq. 3) then
         nvar1 = 6 + passivescalar
         if (passivescalar .gt. 0) then

            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED)'
            end if
         else
            if (n .eq. 0) then
               write (97, *) 'FILETYPE=SOLUTION'
               write (97, *) 'VARIABLES="Density","U","V","energy","Pressure"'
               write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
               write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
               write (97, *) '[5] = CELLCENTERED)'
            end if
!      if (n.eq.0)ierr =  tecini112('sols'//nulchar, &
!                     'density,u,v,energy,pressure'//nulchar, &
!                     out1//nulchar, &
!                     '.'//nulchar, &
!                     filetype, &
!                     debug, &
!                     visdouble)

         end if
      end if
      if (itestcase .eq. 4) then
         nvar1 = 10 + passivescalar + turbulenceequations
         if (passivescalar .gt. 0) then
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","K","OMEGA","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED, [11] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","m","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","passivescalar","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED)'
               end if

            end if
         else
            if (turbulenceequations .eq. 2) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","K","OMEGA","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED, [10] = CELLCENTERED)'
               end if
!               if (n.eq.0)ierr =  tecini112('sols'//nulchar, &
!                     'density,u,v,energy,pressure,vortex,k,omega,ssx,ssy'//nulchar, &
!                     out1//nulchar, &
!                     '.'//nulchar, &
!                     filetype, &
!                     debug, &
!                     visdouble)
            end if
            if (turbulenceequations .eq. 1) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","MU","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED,'
                  write (97, *) '[9] = CELLCENTERED)'
               end if

            end if
            if (turbulenceequations .eq. 0) then
               if (n .eq. 0) then
                  write (97, *) 'FILETYPE=SOLUTION'
                  write (97, *) 'VARIABLES="Density","U","V","energy","Pressure","VORTEX","ssx","ssy"'
                  write (97, *) 'Zone N=', itotalb, ',E=', totwalls, ',ZONETYPE = FEQUADRILATERAL,', 'DATAPACKING = BLOCK'
                  write (97, *) ',VARLOCATION = ([1] = CELLCENTERED,[2] = CELLCENTERED,[3] = CELLCENTERED,[4] = CELLCENTERED,'
                  write (97, *) '[5] = CELLCENTERED, [6] = CELLCENTERED, [7] = CELLCENTERED, [8] = CELLCENTERED)'

               end if

            end if

         end if

      end if

      if (n .eq. 0) then
         allocate (valuelocation(nvar1))

         imax = itotalb
         jmax = totwalls
         kmax = 0
         ZONETYPE = 1
!       if (( rungekutta .lt. 5).or.( rungekutta .eq. 11)) then
         soltime = t
!       else
!       soltime = it

!       end if
         strandid = 1
         parentzn = 0
         isblock = 1
         icellmax = 0
         jcellmax = 0
         kcellmax = 0
         nfconns = 0
         fnmode = 0
         shrconn = 0

         valuelocation(:) = 0

!  ierr= teczne112('grid2'//nulchar, &
!                     zonetype, &
!                     imax, &
!                     jmax, &
!                     kmax, &
!                     icellmax, &
!                     jcellmax, &
!                     kcellmax, &
!                     soltime, &
!                     strandid, &
!                     parentzn, &
!                     isblock, &
!                     nfconns, &
!                     fnmode, &
!                     0, &
!                     0, &
!                     0, &
!                     null, &
!                     valuelocation, &
!                     null, &
!                     shrconn)

         allocate (valuesa(imaxp * isize))
         allocate (xbin(totwalls))
         valuesa = 0.0

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      allocate (valuess(imaxp))
      valuess = 0.0

      if (itestcase .le. 2) then
         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  valuess(icount_wall) = u_c_val(ibound_which(i), 5, 1)
               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
!     ierr = tecdat112(totwalls,xbin,1)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (itestcase .ge. 3) then
         do kkd = 1, 4
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_c_val(ibound_which(i), 5, kkd)
                     if ((kkd .ge. 2) .and. (kkd .le. 3)) then
                        valuess(icount_wall) = u_c_val(ibound_which(i), 5, kkd) / u_c_val(ibound_which(i), 5, 1)
                     end if
                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)
         end do

         if (totiw .gt. 0) then
            icount_wall = 0
            do i = 1, n_boundaries
               if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                  icount_wall = icount_wall + 1
                  leftv(1:nof_variables) = u_c_val(ibound_which(i), 5, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(icount_wall) = leftv(4)

               end if
            end do
         end if

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i)) = valuesa(i)
               end if
            end do
            write (97, *) xbin(1:totwalls)
         end if

         call mpi_barrier(mpi_comm_world, ierror)

         if (passivescalar .gt. 0) then
            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = u_ct_val(ibound_which(i), 5, turbulenceequations + passivescalar)

                  end if
               end do
            end if

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

         end if

         if (itestcase .eq. 4) then

            if (totiw .gt. 0) then
               icount_wall = 0
               do i = 1, n_boundaries
                  if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                     icount_wall = icount_wall + 1
                     valuess(icount_wall) = ielem_vortex(ibound_which(i), 1)

                  end if
               end do
            end if

!                   do i=1,kmaxe
!                       valuess(i)=ielem_vortex(1,i)
!                   end do

            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i)) = valuesa(i)
                  end if
               end do
               write (97, *) xbin(1:totwalls)
            end if

            call mpi_barrier(mpi_comm_world, ierror)

            if (turbulence .eq. 1) then
               do kkd = 1, turbulenceequations

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           valuess(icount_wall) = u_ct_val(ibound_which(i), 5, kkd)

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

            if (turbulence .eq. 1) then
               do kkd = 1, 2

                  if (totiw .gt. 0) then
                     icount_wall = 0
                     do i = 1, n_boundaries
                        if ((ibound_icode(i) .eq. 4) .and. (ibound_which(i) .gt. 0)) then
                           icount_wall = icount_wall + 1
                           iconsidered = ibound_which(i)
                           facex = ibound_face(i)
                           select case (kkd)
                           case (1)

                              call shear_x2d_av(iconsidered, facex, shear_temp)
                           case (2)
                              call shear_y2d_av(iconsidered, facex, shear_temp)

                           end select
                           valuess(icount_wall) = shear_temp

                        end if
                     end do
                  end if

                  call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, &
                     & ierror)

                  if (n .eq. 0) then
                     do i = 1, imaxp * isize
                        if (icella(i) .gt. 0) then
                           xbin(icella(i)) = valuesa(i)
                        end if
                     end do
                     write (97, *) xbin(1:totwalls)
                  end if

                  call mpi_barrier(mpi_comm_world, ierror)
               end do
            end if

         end if

      end if

!   end if
!    end if

      if (n .eq. 0) then

         deallocate (xbin, valuesa, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwrite3vs2dav

   subroutine grid_write
!> @brief
!> this subroutine calls the appropriate grid writing subroutine based on the settings
      implicit none

      if (tecplot .eq. 1) then !binary tecplot
         if (dimensiona .eq. 3) then
            call outwritegridb
         else
            call outwritegridb2d
         end if

      end if
      if (tecplot .eq. 0) then !ascii tecplot
         if (dimensiona .eq. 3) then
            call outwritegrid(n)

         else
            call outwritegrid2d(n)

         end if

      end if

      if (tecplot .eq. 2) then !binary paraview 3d only

         if (dimensiona .eq. 3) then

            call outwritepara3db
         else

            call outwritepara2db
         end if

      end if

      if (tecplot .eq. 3) then !binary paraview 3d only

         call outwritepara3dbp

      end if

      if (tecplot .eq. 4) then !binary tecplot partitioned 3d only

         call outwritetec3dbp
         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (tecplot .eq. 5) then !fast output written by all processors using mpi-io

         call parallel_vtk_combine(n)

      end if

      if (tecplot .eq. 6) then !fast output written by all processors

         call parallel_vtk_combine_partitioned(n)

      end if

   end subroutine grid_write

   subroutine surf_write
!> @brief
!> this subroutine calls the appropriate surface writing subroutine based on the settings
      implicit none
      if (tecplot .eq. 1) then
         if (dimensiona .eq. 3) then
            call outwritegridbs
         else
            call outwritegridbs2d
         end if
      end if
      if (tecplot .eq. 0) then
         if (dimensiona .eq. 3) then
            call outwritegrids
         else
            call outwritegrids2d
         end if

      end if

      if (tecplot .eq. 3) then !binary paraview 3d only

         call outwritepara3dsb

      end if

      if (tecplot .eq. 5) then !fast output written by all processors

         call parallel_vtk_combine_wall(n)

      end if

      if (tecplot .eq. 6) then !fast output written by all processors

         call parallel_vtk_combine_partitioned_wall(n)

      end if

   end subroutine surf_write

   subroutine volume_solution_write
!> @brief
!> this subroutine calls the appropriate volume writing subroutine based on the settings
      implicit none

      call gpu_to_host_vol

      if (n .eq. 0) then
         open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
         write (63, *) "output1", t
         close (63)
      end if
      if (tecplot .eq. 1) then
         if (dimensiona .eq. 3) then

            if (n .eq. 0) then
               open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
               write (63, *) "output2", t
               close (63)
            end if
            if (fastmovie .eq. 1) then

               call movie

            else
               call outwrite3vb

            end if

            if (n .eq. 0) then
               open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
               write (63, *) "output3", t
               close (63)
            end if
         else
            if (n .eq. 0) then
               open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
               write (63, *) "output1", t
               close (63)
            end if

            call outwrite3vb2d

            if (n .eq. 0) then
               open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
               write (63, *) "output3", t
               close (63)
            end if
         end if
      end if
      if (tecplot .eq. 0) then
         if (dimensiona .eq. 3) then

            call outwrite3v
         else

            call outwrite3v2d
         end if

      end if

      if (tecplot .eq. 2) then !binary paraview 3d only
         if (dimensiona .eq. 3) then

            if (fastmovie .eq. 1) then

               call movie_para

            else

               call outwritepara3db

            end if
         else

            call outwritepara2db
         end if

      end if

      if (tecplot .eq. 3) then !binary paraview 3d only

         call outwritepara3dbp

      end if

      if (tecplot .eq. 4) then !binary paraview 3d only

         call outwritetec3dbp
         call mpi_barrier(mpi_comm_world, ierror)
      end if

      if (tecplot .eq. 5) then !fast output written by all processors using mpi-io

         call parallel_vtk_combine(n)

      end if

      if (tecplot .eq. 6) then !fast output written by all processors

         call parallel_vtk_combine_partitioned(n)

      end if

      if (n .eq. 0) then
         open (63, file='history.txt', form='formatted', status='old', action='write', position='append')
         write (63, *) "finished writing output", t
         close (63)
      end if

   end subroutine volume_solution_write

   subroutine surface_solution_write
!> @brief
!> this subroutine calls the appropriate surface solution writing subroutine based on the settings
      implicit none

      call gpu_to_host_surf

      if (tecplot .eq. 1) then
         if (dimensiona .eq. 3) then

            call outwrite3vsb
         else

            call outwrite3vsb2d
         end if
      end if
      if (tecplot .eq. 0) then
         if (dimensiona .eq. 3) then

            call outwrite3vs
         else

            call outwrite3vs2d
         end if

      end if
      if (tecplot .eq. 2) then !binary paraview 3d only
         if (dimensiona .eq. 3) then

            call outwritepara3dsb
         else
            !call outwritepara2dsb    !not implemented yet
         end if

      end if

      if (tecplot .eq. 3) then !binary paraview 3d only
         if (dimensiona .eq. 3) then

            call outwritepara3dsb
         else
            !call outwritepara2dsb    !not implemented yet
         end if

      end if

      if (tecplot .eq. 4) then
         if (dimensiona .eq. 3) then

            call outwrite3vsb
         else

            call outwrite3vsb2d
         end if
      end if

      if (tecplot .eq. 5) then !binary paraview 3d only

         call parallel_vtk_combine_wall(n)

      end if

      if (tecplot .eq. 6) then !fast output written by all processors

         call parallel_vtk_combine_partitioned_wall(n)

      end if

   end subroutine surface_solution_write

   subroutine volume_solution_write_av
!> @brief
!> this subroutine calls the appropriate average volume writing subroutine based on the settings
      implicit none

      call gpu_to_host_vol_av

      if (tecplot .eq. 1) then

         call outwrite3vbav

      end if

      if (tecplot .eq. 0) then
         if (dimensiona .eq. 3) then

            call outwrite3vav
         else

            call outwrite3v2dav
         end if

      end if

      if (tecplot .eq. 2) then

         call outwritepara3dbav

      end if

      if (tecplot .eq. 3) then

         call outwritepara3dbpav

      end if

      if (tecplot .eq. 4) then !binary paraview 3d only

         call outwritetec3dbpav

      end if

      if (tecplot .eq. 5) then
         if (dimensiona .eq. 3) then
            call parallel_vtk_combine_av(n)
         end if
      end if

      if (tecplot .eq. 6) then
         if (dimensiona .eq. 3) then
            call parallel_vtk_combine_partitioned_av(n)
         end if
      end if

   end subroutine volume_solution_write_av

   subroutine surface_solution_write_av
!> @brief
!> this subroutine calls the appropriate surface writing subroutine based on the settings
      implicit none

      call gpu_to_host_surf_av

      if (tecplot .eq. 1) then
         if (dimensiona .eq. 3) then

            call outwrite3vsbav
         else

            call outwrite3vsb2dav
         end if
      end if

      if (tecplot .eq. 0) then
         if (dimensiona .eq. 3) then

            call outwrite3vsav
         else

            call outwrite3vs2dav
         end if

      end if
      if (tecplot .eq. 2) then

         call outwritepara3dsbav

      end if

      if (tecplot .eq. 3) then

         call outwritepara3dsbav

      end if

      if (tecplot .eq. 4) then
         if (dimensiona .eq. 3) then

            call outwrite3vsbav
         else

            call outwrite3vsb2dav
         end if
      end if

      if (tecplot .eq. 5) then
         if (dimensiona .eq. 3) then
            call parallel_vtk_combine_wall_av(n)
         end if
      end if

      if (tecplot .eq. 6) then
         if (dimensiona .eq. 3) then
            call parallel_vtk_combine_partitioned_wall_av(n)
         end if
      end if

   end subroutine surface_solution_write_av

   subroutine forces
!> @brief
!> this subroutine calls the appropriate force computation subroutine based on the dimensionality of the problem
      implicit none

      if (dimensiona .eq. 3) then

         call computeforce(n)
      else

         call computeforce2d(n)
      end if

   end subroutine forces

   subroutine residual_compute
!> @brief
!> this subroutine calls the appropriate residual computation subroutine based on the dimensionality of the problem
      implicit none

      if (dimensiona .eq. 3) then

         call calculate_residual(n)
      else

         call calculate_residual2d(n)
      end if

   end subroutine residual_compute

   subroutine checkpointing
!> @brief
!> this subroutine calls the appropriate checkpointing subroutine based on the dimensionality of the problem
      implicit none

#ifdef xpu
      if (allocated(u_c_val)) then
!$omp target update from(u_c_val)
      end if
      if (allocated(u_ct_val)) then
!$omp target update from(u_ct_val)
      end if
      if (allocated(u_c_valdg)) then
!$omp target update from(u_c_valdg)
      end if
#endif

      if (dimensiona .eq. 3) then

         call checkpoint(n)
      else

         call checkpoint2d(n)
      end if

      call axisymmetric_restart_metadata(.false.)
   end subroutine checkpointing

   subroutine checkpointing_av
!> @brief
!> this subroutine calls the appropriate averaged checkpointing subroutine based on the dimensionality of the problem
      implicit none

      call gpu_to_host_vol_av

      if (dimensiona .eq. 3) then

         call checkpointav(n)
      else

         call checkpointav2d(n)
      end if

   end subroutine checkpointing_av

   subroutine writethem(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, l, ngp, k, kmaxe
      character(len=20) :: proc, outfile, proc3, surfile, proc4

      write (proc3, fmt='(i10)') n

      outfile = "OUTX_"//trim(adjustl(proc3))//".dat"

      open (140, file=outfile, form='formatted', status='new', action='write')

      kmaxe = xmpielrank(n)
      do i = 1, nof_interior

         !                write(140,*) u_c_val(i,1,1:5)

!                 do l=1,ielem_ifca(i)
!
!                                 !write(140,*)ielem_ihexgl(i),l
         write (140, *) rec_uleft(i, 1, 1, 1)
!
!
!                 end do
      end do

      close (140)

   end subroutine

   subroutine checkpoint3d_state(n, reading, averaged)
      implicit none
      ! Preserve the legacy byte layout; pack bounded batches in global-ID order.
      integer, intent(in) :: n
      logical, intent(in) :: reading, averaged
      type(checkpoint_file) :: cp
      integer :: nt, np, width, ncoeff, stage, nh, iter, round, first, count, q, i, j, k, stat
      integer(kind=MPI_OFFSET_KIND) :: header_bytes, file_size
      real, allocatable :: buffer(:), header(:)
      character(len=:), allocatable :: filename
      logical :: steady_header

      nt = turbulenceequations
      np = passivescalar
      if (reading) then
         nt = 0
         if (prev_turbmodel == 1) nt = 1
         if (prev_turbmodel == 2) nt = 2
         np = lamps
      end if
      if (np < 0 .or. nt < 0) call checkpoint_fail('negative auxiliary variable count')
      ncoeff = 1
      if (dg == 1 .and. .not. averaged) then
         ! The old DG+auxiliary writer reserved coefficient records but only packed means.
         ! Do not silently write/read incomplete DG state using that undefined layout.
         if (nt + np > 0) call checkpoint_fail('DG restart with auxiliary fields needs a defined coefficient layout')
         ncoeff = idegfree + 1
      end if
      width = nof_variables * ncoeff + nt + np
      stage = 1
      filename = 'RESTART.dat'
      header_bytes = 0_MPI_OFFSET_KIND
      if (averaged) then
         ! averaged checkpoint: mean conserved variables, Favre stresses (u_c_rms), raw moments (u_c_avg).
         ! Header: iteration, averaging time, number of raw moments per cell.
         width = width + 6 + np + nof_avg_vol
         stage = ind1
         filename = 'RESTARTAV.dat'
         nh = 2
         allocate(header(nh), stat=stat)
         if (stat /= 0) call checkpoint_fail('allocating checkpoint header')
         header_bytes = 4_MPI_OFFSET_KIND + 8_MPI_OFFSET_KIND * nh
         header(1) = tz1
         header(2) = real(nof_avg_vol)
         if (reading .and. n == 0) then
            inquire(file=filename, size=file_size)
            if (file_size /= header_bytes + int(imaxe,MPI_OFFSET_KIND) * int(width,MPI_OFFSET_KIND) * 8_MPI_OFFSET_KIND) &
               write(*,'(A,I0,A)') 'RESTARTAV.dat does not hold the averaged statistics of this run (', &
               nof_avg_vol, ' values per cell): it is from an older version. Remove it to restart the averaging.'
         end if
      else
         if (reading) then
            steady_header = ires_unsteady == 0
         else
            steady_header = rungekutta >= 5 .and. rungekutta < 11
         end if
         nh = 1
         if (initcond == 95 .and. .not. steady_header) nh = 2
         if (steady_header) nh = nof_variables + nt
         allocate(header(nh), stat=stat)
         if (stat /= 0) call checkpoint_fail('allocating checkpoint header')
         header_bytes = 4_MPI_OFFSET_KIND + 8_MPI_OFFSET_KIND * nh
         header = 0.0
         if (.not. reading) then
            if (steady_header) then
               header = initialres(1:nh)
            else
               header(1) = t
               if (nh == 2) header(2) = taylor
            end if
         end if
      end if
      call checkpoint_begin(cp, filename, mesh_file_id(xgo(1:xmpielrank(n))), width, int(imaxe,selected_int_kind(18)), &
         header_bytes, .not. reading)
      if (.not. averaged) then
         iter = it
         call checkpoint_header(cp, iter, header)
         if (reading) then
            it = iter
            if (steady_header) then
               initialres(1:min(size(initialres),nh)) = header(1:min(size(initialres),nh))
               if (realgas == 1) initialres = zero
            else
               t = header(1)
               if (nh == 2) taylor = header(2)
            end if
         end if
      else
         iter = it
         call checkpoint_header(cp, iter, header)
         if (reading) then
            if (nint(header(2)) /= nof_avg_vol) call checkpoint_fail('RESTARTAV.dat was written with another number of averaged values')
            avg_time_restart = header(1)
         end if
      end if
      allocate(buffer(max(1,min(cp%local_count,cp%capacity)*width)), stat=stat)
      if (stat /= 0) call checkpoint_fail('allocating checkpoint staging buffer')
      do round = 1, cp%rounds
         first = min((round-1)*cp%capacity,cp%local_count) + 1
         count = min(cp%capacity, cp%local_count-first+1)
         if (reading) call checkpoint_transfer(cp, first, count, buffer)
         k = 1
         do q = first, first+count-1
            i = cp%order(q)
            if (dg == 1 .and. .not. averaged) then
               do j = 1, nof_variables
                  if (reading) then
                     u_c_valdg(i,1,j,1:ncoeff) = buffer(k:k+ncoeff-1)
                     u_c_val(i,1,j) = buffer(k)
                  else
                     buffer(k:k+ncoeff-1) = u_c_valdg(i,1,j,1:ncoeff)
                  end if
                  k = k+ncoeff
               end do
            else
               if (reading) then
                  u_c_val(i,stage,1:nof_variables) = buffer(k:k+nof_variables-1)
               else
                  buffer(k:k+nof_variables-1) = u_c_val(i,stage,1:nof_variables)
               end if
               k = k+nof_variables
            end if
            if (reading) then
               ! Previous counts describe the FILE. Map turbulence and passives separately;
               ! keep the initialized state of newly enabled fields.
               if (allocated(u_ct_val)) then
                  do j = 1, min(nt,turbulenceequations)
                     u_ct_val(i,stage,j) = buffer(k+j-1)
                  end do
                  do j = 1, min(np,passivescalar)
                     u_ct_val(i,stage,turbulenceequations+j) = buffer(k+nt+j-1)
                  end do
               end if
            else if (nt+np > 0) then
               buffer(k:k+nt+np-1) = u_ct_val(i,stage,1:nt+np)
            end if
            k = k+nt+np
            if (averaged) then
               if (reading) then
                  u_c_rms(i,1:6) = buffer(k:k+5)
                  do j = 1, min(np,passivescalar)
                     u_c_rms(i,6+j) = buffer(k+5+j)
                  end do
               else
                  buffer(k:k+5+np) = u_c_rms(i,1:6+np)
               end if
               k = k+6+np
               if (nof_avg_vol > 0) then
                  if (reading) then
                     u_c_avg(i,1:nof_avg_vol) = buffer(k:k+nof_avg_vol-1)
                  else
                     buffer(k:k+nof_avg_vol-1) = u_c_avg(i,1:nof_avg_vol)
                  end if
                  k = k+nof_avg_vol
               end if
            end if
         end do
         if (.not. reading) call checkpoint_transfer(cp, first, count, buffer)
      end do
      call checkpoint_finish(cp)
      if (averaged) call averaging_wall_checkpoint(n, reading)
   end subroutine checkpoint3d_state

   subroutine averaging_wall_setup(n)
      implicit none
!> @brief
!> List of the wall faces owned by this rank (same order as wall_l of the surface output) and storage for the
!> time-averaged wall statistics. 3D only.
      integer, intent(in) :: n
      integer :: i, j, kmaxe, iw, pass
      if ((averaging .ne. 1) .or. (dimensiona .ne. 3)) return
      if (allocated(u_w_avg)) return
      kmaxe = xmpielrank(n)
      do pass = 1, 2
         iw = 0
         do i = 1, kmaxe
            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                        iw = iw + 1
                        if (pass .eq. 2) then
                           avg_wall_cell(iw) = i
                           avg_wall_face(iw) = j
                        end if
                     end if
                  end if
               end do
            end if
         end do
         if (pass .eq. 1) then
            avg_nwall = iw
            allocate (avg_wall_cell(avg_nwall), avg_wall_face(avg_nwall), u_w_avg(avg_nwall, nof_avg_wall))
            u_w_avg = zero
         end if
      end do
   end subroutine averaging_wall_setup

   subroutine averaging_wall_checkpoint(n, reading)
      implicit none
!> @brief
!> RESTARTAV_WALL.dat: time-averaged wall statistics. Header: number of wall faces, values per face (2 integers).
!> One record per wall face: global cell number, face of that cell, nof_avg_wall values (reals). The records are in
!> no particular order and are matched by cell and face when read, so the number of ranks may change.
      integer, intent(in) :: n
      logical, intent(in) :: reading
      integer, parameter :: w = nof_avg_wall + 2, chunk = 65536
      integer :: fh, ierr, iw, k, ntot, head(2), first, nrec, done, lo, hi, mid, gap, itmp, nfound, status(mpi_status_size)
      integer(kind=mpi_offset_kind) :: off
      integer(kind=8) :: key
      integer(kind=8), allocatable :: keys(:)
      integer, allocatable :: order(:)
      real, allocatable :: buf(:)
      logical :: here

      if (.not. allocated(u_w_avg)) return
      call mpi_allreduce(avg_nwall, ntot, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
      if (ntot .eq. 0) return

      if (.not. reading) then
         first = 0
         call mpi_exscan(avg_nwall, first, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
         if (n .eq. 0) first = 0
         allocate (buf(max(1, avg_nwall * w)))
         k = 0
         do iw = 1, avg_nwall
            buf(k + 1) = real(xgo(avg_wall_cell(iw)))
            buf(k + 2) = real(avg_wall_face(iw))
            buf(k + 3:k + w) = u_w_avg(iw, 1:nof_avg_wall)
            k = k + w
         end do
         call mpi_file_open(mpi_comm_world, 'RESTARTAV_WALL.dat', mpi_mode_wronly + mpi_mode_create, mpi_info_null, fh, ierr)
         call checkpoint_checked(ierr, 'opening RESTARTAV_WALL.dat')
         off = 8_mpi_offset_kind + int(ntot, mpi_offset_kind) * int(w * 8, mpi_offset_kind)
         call mpi_file_set_size(fh, off, ierr)
         call checkpoint_checked(ierr, 'sizing RESTARTAV_WALL.dat')
         if (n .eq. 0) then
            head = [ntot, nof_avg_wall]
            call mpi_file_write_at(fh, 0_mpi_offset_kind, head, 2, mpi_integer, status, ierr)
            call checkpoint_checked(ierr, 'writing RESTARTAV_WALL.dat header')
         end if
         if (avg_nwall .gt. 0) then
            off = 8_mpi_offset_kind + int(first, mpi_offset_kind) * int(w * 8, mpi_offset_kind)
            call mpi_file_write_at(fh, off, buf, avg_nwall * w, mpi_double_precision, status, ierr)
            call checkpoint_checked(ierr, 'writing RESTARTAV_WALL.dat')
         end if
         call mpi_file_close(fh, ierr)
         deallocate (buf)
         return
      end if

      ! ---- reading: rank 0 reads the file in pieces and broadcasts them; every rank keeps its own faces ----
      head = 0
      if (n .eq. 0) then
         inquire (file='RESTARTAV_WALL.dat', exist=here)
         if (.not. here) call checkpoint_fail('RESTARTAV_WALL.dat (time-averaged wall statistics) is missing')
         call mpi_file_open(mpi_comm_self, 'RESTARTAV_WALL.dat', mpi_mode_rdonly, mpi_info_null, fh, ierr)
         call checkpoint_checked(ierr, 'opening RESTARTAV_WALL.dat')
         call mpi_file_read_at(fh, 0_mpi_offset_kind, head, 2, mpi_integer, status, ierr)
         call checkpoint_checked(ierr, 'reading RESTARTAV_WALL.dat header')
      end if
      call mpi_bcast(head, 2, mpi_integer, 0, mpi_comm_world, ierr)
      if ((head(1) .ne. ntot) .or. (head(2) .ne. nof_avg_wall)) &
         call checkpoint_fail('RESTARTAV_WALL.dat does not match the wall faces of this mesh')

      ! local faces sorted by key = 8 * global cell + face (shell sort of the permutation)
      allocate (keys(max(1, avg_nwall)), order(max(1, avg_nwall)), buf(chunk * w))
      do iw = 1, avg_nwall
         keys(iw) = 8_8 * int(xgo(avg_wall_cell(iw)), 8) + int(avg_wall_face(iw), 8)
         order(iw) = iw
      end do
      gap = avg_nwall / 2
      do while (gap .gt. 0)
         do iw = gap + 1, avg_nwall
            itmp = order(iw)
            k = iw
            do while (k .gt. gap)
               if (keys(order(k - gap)) .le. keys(itmp)) exit
               order(k) = order(k - gap)
               k = k - gap
            end do
            order(k) = itmp
         end do
         gap = gap / 2
      end do

      nfound = 0
      done = 0
      do while (done .lt. ntot)
         nrec = min(chunk, ntot - done)
         if (n .eq. 0) then
            off = 8_mpi_offset_kind + int(done, mpi_offset_kind) * int(w * 8, mpi_offset_kind)
            call mpi_file_read_at(fh, off, buf, nrec * w, mpi_double_precision, status, ierr)
            call checkpoint_checked(ierr, 'reading RESTARTAV_WALL.dat')
         end if
         call mpi_bcast(buf, nrec * w, mpi_double_precision, 0, mpi_comm_world, ierr)
         do k = 0, nrec - 1
            key = 8_8 * nint(buf(k * w + 1), 8) + nint(buf(k * w + 2), 8)
            lo = 1; hi = avg_nwall
            do while (lo .le. hi)
               mid = (lo + hi) / 2
               if (keys(order(mid)) .lt. key) then
                  lo = mid + 1
               else if (keys(order(mid)) .gt. key) then
                  hi = mid - 1
               else
                  u_w_avg(order(mid), 1:nof_avg_wall) = buf(k * w + 3:k * w + w)
                  nfound = nfound + 1
                  exit
               end if
            end do
         end do
         done = done + nrec
      end do
      if (n .eq. 0) call mpi_file_close(fh, ierr)
      if (nfound .ne. avg_nwall) call checkpoint_fail('RESTARTAV_WALL.dat does not hold all wall faces of this rank')
      deallocate (keys, order, buf)
   end subroutine averaging_wall_checkpoint

   subroutine averaging_output_names
      implicit none
!> @brief
!> Names of the 3D averaged volume and surface output fields that follow the mean primitive variables:
!> Favre stresses, raw moments 2..nof_avg_vol of averaging_cell_3d (moment 1 is p_mean), and the wall statistics.
      character(len=25) :: nm(avg_vol_l5)
      character(len=6) :: num
      integer :: nb, k
      nm(1:11) = [character(len=25) :: 'p_mean', 'T_mean', 'u_reynolds', 'v_reynolds', 'w_reynolds', &
         'rho_uu', 'rho_vv', 'rho_ww', 'rho_uv', 'rho_uw', 'rho_vw']
      nm(12:21) = [character(len=25) :: 'rho_uuu', 'rho_uuv', 'rho_uuw', 'rho_uvv', 'rho_uvw', 'rho_uww', &
         'rho_vvv', 'rho_vvw', 'rho_vww', 'rho_www']
      nm(22:35) = [character(len=25) :: 'p_u', 'p_v', 'p_w', 'p_divu', 'tau_xx', 'tau_yy', 'tau_zz', 'tau_xy', &
         'tau_xz', 'tau_yz', 'tau_u_x', 'tau_u_y', 'tau_u_z', 'tau_gradu']
      nm(36:45) = [character(len=25) :: 'q_x', 'q_y', 'q_z', 'rho_TT', 'p_p', 'rho_rho', 'rho_T', 'rho_uT', &
         'rho_vT', 'rho_wT']
      nm(46:61) = [character(len=25) :: 'rho_uuT', 'rho_vvT', 'rho_wwT', 'rho_uvT', 'rho_uwT', 'rho_vwT', 'p_T', &
         'p_dTdx', 'p_dTdy', 'p_dTdz', 'tau_gradT_x', 'tau_gradT_y', 'tau_gradT_z', 'q_gradu_x', 'q_gradu_y', &
         'q_gradu_z']
      nm(62:73) = [character(len=25) :: 'p_strain_xx', 'p_strain_yy', 'p_strain_zz', 'p_strain_xy', 'p_strain_xz', &
         'p_strain_yz', 'eps_xx', 'eps_yy', 'eps_zz', 'eps_xy', 'eps_xz', 'eps_yz']
      nm(74:91) = [character(len=25) :: 'tau_xx_u', 'tau_xx_v', 'tau_xx_w', 'tau_yy_u', 'tau_yy_v', 'tau_yy_w', &
         'tau_zz_u', 'tau_zz_v', 'tau_zz_w', 'tau_xy_u', 'tau_xy_v', 'tau_xy_w', 'tau_xz_u', 'tau_xz_v', 'tau_xz_w', &
         'tau_yz_u', 'tau_yz_v', 'tau_yz_w']
      nm(92:106) = [character(len=25) :: 'tau_xx_T', 'tau_yy_T', 'tau_zz_T', 'tau_xy_T', 'tau_xz_T', 'tau_yz_T', &
         'q_x_u', 'q_x_v', 'q_x_w', 'q_y_u', 'q_y_v', 'q_y_w', 'q_z_u', 'q_z_v', 'q_z_w']
      nm(107:121) = [character(len=25) :: 'u_p_divu', 'v_p_divu', 'w_p_divu', 'u_tau_gradu', 'v_tau_gradu', &
         'w_tau_gradu', 'rho_uTT', 'rho_vTT', 'rho_wTT', 'q_x_T', 'q_y_T', 'q_z_T', 'q_gradT', 'T_p_divu', &
         'T_tau_gradu']

      ! volume: mean primitive variables (nb of them), 6 Favre stresses, raw moments 2..nof_avg_vol
      nb = nof_variables
      if (realgas .eq. 1) then
         nb = nof_variables + 1
      else
         do k = 6, nof_variables
            write (num, '(i0)') k
            variable_names_av(k) = 'var'//trim(num)//'_mean'
         end do
      end if
      variable_names_av(nb + 1:nb + 6) = [character(len=25) :: 'u_rms', 'v_rms', 'w_rms', 'uv', 'uw', 'wv']
      do k = 2, nof_avg_vol
         variable_names_av(nb + 5 + k) = nm(k)
      end do
      write_variables_av = nb + 5 + nof_avg_vol

      ! surface: mean primitive variables of the wall cell, then the wall statistics
      nb = nof_variables
      if (realgas .eq. 1) then
         nb = dimensiona + 4
      else
         do k = 6, nof_variables
            write (num, '(i0)') k
            variable_names_av_w(k) = 'var'//trim(num)//'_mean'
         end do
      end if
      variable_names_av_w(nb + 1:nb + 9) = [character(len=25) :: 'ssx_mean', 'ssy_mean', 'ssz_mean', 'q_heat_mean', &
         'p_rms', 'ssx_rms', 'ssy_rms', 'ssz_rms', 'q_heat_rms']
      write_variables_av_w = nb + 9
   end subroutine averaging_output_names

   subroutine averaging_volume_row(n, i, row)
      implicit none
!> @brief
!> One cell of the 3D averaged volume output: mean primitive variables (velocities are Favre averages, the pressure
!> is the time average of the pressure, not the pressure of the averaged state), Favre stresses, raw moments.
      integer, intent(in) :: n, i
      real, intent(out) :: row(:)
      real :: leftv(nof_variables), mp_pinfl, gammal
      integer :: nb
      leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
      nb = nof_variables
      if (realgas .eq. 1) then
         call cons2div(n, leftv, mp_pinfl, gammal) !r,u,v,w,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
         nb = nof_variables + 1
         row(1:nof_variables) = leftv(1:nof_variables)
         row(nb) = u_c_avg(i, 1)
      else
         call cons2prim(n, leftv, mp_pinfl, gammal)
         row(1:nof_variables) = leftv(1:nof_variables)
         row(dimensiona + 2) = u_c_avg(i, 1)
      end if
      row(nb + 1:nb + 6) = u_c_rms(i, 1:6)
      row(nb + 7:nb + 5 + nof_avg_vol) = u_c_avg(i, 2:nof_avg_vol)
   end subroutine averaging_volume_row

   subroutine averaging_surface_row(n, iw, row)
      implicit none
!> @brief
!> One wall face of the 3D averaged surface output: mean primitive variables of the wall cell, time-averaged wall
!> shear stresses and heat flux, and the rms of the wall pressure, shear stresses and heat flux.
      integer, intent(in) :: n, iw
      real, intent(out) :: row(:)
      real :: leftv(nof_variables), mp_pinfl, gammal
      integer :: nb, i
      if (iw .gt. avg_nwall) call checkpoint_fail('wall face lists of the output and of the averaging differ')
      i = avg_wall_cell(iw)
      if ((i .ne. wall_l(iw, 1)) .or. (avg_wall_face(iw) .ne. wall_l(iw, 2))) &
         call checkpoint_fail('wall face lists of the output and of the averaging differ')
      leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
      if (realgas .eq. 1) then
         call cons2div(n, leftv, mp_pinfl, gammal)
         nb = dimensiona + 4
         row(1:dimensiona + 3) = leftv(1:dimensiona + 3)
         row(nb) = u_c_avg(i, 1)
      else
         call cons2prim(n, leftv, mp_pinfl, gammal)
         nb = nof_variables
         row(1:nof_variables) = leftv(1:nof_variables)
         row(dimensiona + 2) = u_c_avg(i, 1)
      end if
      row(nb + 1:nb + 3) = u_w_avg(iw, 3:5)
      row(nb + 4) = u_w_avg(iw, 9)
      row(nb + 5) = sqrt(max(u_w_avg(iw, 2) - u_w_avg(iw, 1)**2, zero))
      row(nb + 6:nb + 8) = sqrt(max(u_w_avg(iw, 6:8) - u_w_avg(iw, 3:5)**2, zero))
      row(nb + 9) = sqrt(max(u_w_avg(iw, 10) - u_w_avg(iw, 9)**2, zero))
   end subroutine averaging_surface_row

   subroutine checkpoint(n)
      implicit none
      integer, intent(in) :: n
      call checkpoint3d_state(n, .false., .false.)
   end subroutine checkpoint

   subroutine prepare_surfaces_v(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe, temp_cord, iloop, kloop, zloop, kloopf, temp_loop, kn
      integer, allocatable, dimension(:) :: list_nin2, list_nout2
      kmaxe = xmpielrank(n)
      iloop = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do j = 1, ielem_ifca(i)
               if (ielem_ibounds(i, j) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                     iloop = iloop + 1
                  end if
               end if
            end do
         end if
      end do

      iloopx = iloop

      if (iloopx .gt. 0) then
         allocate (wall_l(1:iloopx, 1:4))

      else
         allocate (wall_l(0, 0))
      end if

      iloop = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do j = 1, ielem_ifca(i)
               if (ielem_ibounds(i, j) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                     iloop = iloop + 1
                     if (dimensiona .eq. 2) then
                        kloop = 2
                     else
                        if (ielem_types_faces(i, j) .eq. 5) then
                           kloop = 4
                        else
                           kloop = 3
                        end if
                     end if

                     wall_l(iloop, 1) = i !this contains the iloop of all the elements that are needed with local numbering
                     wall_l(iloop, 2) = j !face
                     wall_l(iloop, 3) = kloop !number of nodes
                  end if
               end if
            end do
         end if
      end do

      iwmaxe = 0

      !now find all the element types and copy them in a local list

      call mpi_allreduce(iloopx, iwmaxe, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)

      allocate (wallshape_g(1:iwmaxe)); wallshape_g = 0

      if (iloopx .gt. 0) then
         allocate (wallshape(1:iloopx)); wallshape = 0

         do i = 1, iloopx
            if (wall_l(i, 3) .eq. 2) then !line
               wallshape(i) = 3
            end if

            if (wall_l(i, 3) .eq. 3) then !triangular
               wallshape(i) = 5
            end if

            if (wall_l(i, 3) .eq. 4) then !quadrilateral
               wallshape(i) = 9
            end if
         end do

      else
         allocate (wallshape(0:0)); wallshape = 0
      end if

      !we need the total with an offset
      allocate (wallcx_g(0:isize - 1), offsetwc_g(0:isize - 1))
      wallcx_g(:) = 0
      offsetwc_g(0:isize - 1) = 0

      wallcx_g(n) = iloopx

      call mpi_allgather(iloopx, 1, mpi_integer, wallcx_g, 1, mpi_integer, mpi_comm_world, ierror)

      offsetwc_g(0) = 0
      do i = 1, isize - 1
         offsetwc_g(i) = offsetwc_g(i - 1) + wallcx_g(i - 1)
      end do

      if (iloopx .gt. 0) then
         wallshape_g(offsetwc_g(n) + 1:offsetwc_g(n) + wallcx_g(n)) = wallshape(1:iloopx)
      end if

      allocate (wallshape_g2(1:iwmaxe)); wallshape_g2 = 0

      call mpi_allreduce(wallshape_g, wallshape_g2, iwmaxe, mpi_integer, mpi_max, mpi_comm_world, ierror)

      if (iloopx .gt. 0) then
         allocate (typ_nodesn_w(1:iloopx)); typ_nodesn_w(:) = 0
      else
         allocate (typ_nodesn_w(0:0)); typ_nodesn_w(:) = 0
      end if
      typ_countn_w = 0
      if (iloopx .gt. 0) then
         temp_loop = offsetwc_g(n)
         do i = 1, iloopx
            typ_countn_w = typ_countn_w + wall_l(i, 3)
            temp_loop = temp_loop + 1
            wall_l(i, 4) = temp_loop

            typ_nodesn_w(i) = wall_l(i, 3)
         end do
      end if

      allocate (nodes_offsetw(1:iwmaxe), nodes_offsetw2(1:iwmaxe))

      call mpi_allreduce(typ_countn_w, typ_countn_global_w, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)

      kn = 0
      do j = 1, iwmaxe
         nodes_offsetw(j) = kn
         if (wallshape_g2(j) .eq. 3) then
            kn = kn + 2
         end if
         if (wallshape_g2(j) .eq. 5) then
            kn = kn + 3
         end if
         if (wallshape_g2(j) .eq. 9) then
            kn = kn + 4
         end if
         nodes_offsetw2(j) = kn

      end do

      if (iloopx .gt. 0) then
         allocate (nodes_offset_localw(1:iloopx)); nodes_offset_localw = 0
         allocate (nodes_offset_local2w(1:iloopx)); nodes_offset_local2w = 0

      else
         allocate (nodes_offset_localw(0:0)); nodes_offset_localw = 0
         allocate (nodes_offset_local2w(0:0)); nodes_offset_local2w = 0
      end if

      if (iloopx .gt. 0) then
         do i = 1, iloopx
            nodes_offset_localw(i) = nodes_offsetw(wall_l(i, 4))
            nodes_offset_local2w(i) = nodes_offsetw2(wall_l(i, 4))

         end do
      end if

   end subroutine prepare_surfaces_v

   subroutine partition_preparation_wallv(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, temp_cord, kloop, varg_max, kmaxn_p
      integer, dimension(4) :: tempwnode
      integer, allocatable, dimension(:) :: wnode_new, wnode_flag_g
      integer :: kw
      integer(gid) :: node_gid
      kmaxn_p = xmpiall_v(n)
      temp_cord = 3

      if (dimensiona .eq. 2) then
         wnodes_part = 2
      else
         wnodes_part = 3
      end if
      varg_max = max(write_variables_w, write_variables_av_w)

      if (iloopx .gt. 0) then
         allocate (wdispart1(1:iloopx), wrarray_part1(1:iloopx, 1:varg_max)) !

         do i = 1, iloopx
            wdispart1(i) = (wall_l(i, 4) - 1) * 1
         end do
         wpart1_end = 1
      else
         allocate (wdispart1(1), wrarray_part1(1, 1:varg_max)) !
         wrarray_part1(1, :) = 0
         wdispart1(1) = 0 !
         wpart1_end = 0

      end if

      ! Compact wall-node numbering: only nodes used by wall faces are written,
      ! renumbered 0..nwallnodes-1 consistently on all cpus.
      allocate (wnode_new(1:imaxn), wnode_flag_g(1:imaxn))
      wnode_new = 0
      do i = 1, iloopx
         do j = 1, typ_nodesn_w(i)
            wnode_new(ielem_nodes_faces_v(wall_l(i, 2), j, wall_l(i, 1)) + 1) = 1
         end do
      end do
      call mpi_allreduce(wnode_new, wnode_flag_g, int(imaxn), mpi_integer, mpi_max, mpi_comm_world, ierror)
      kw = 0
      do i = 1, imaxn
         if (wnode_flag_g(i) .gt. 0) then
            wnode_new(i) = kw
            kw = kw + 1
         else
            wnode_new(i) = -1
         end if
      end do
      nwallnodes = kw
      deallocate (wnode_flag_g)

      if (iloopx .gt. 0) then
         allocate (wdispart2(1:iloopx), wiarray_part2(1:typ_countn_w)) !
         do i = 1, iloopx
            wdispart2(i) = nodes_offset_localw(i)
         end do

         wpart2_end = wnodes_part

      else
         allocate (wdispart2(1), wiarray_part2(1)) !
         wiarray_part2(1) = 0
         wdispart2(1) = 0 !(totwallsc-1)*wnodes_part        !maybe total number of values written
         wpart2_end = 0

      end if

      !the nodes of the boundary cells

      if (iloopx .gt. 0) then

         k = 1
         do i = 1, iloopx

            do j = 1, typ_nodesn_w(i)
               wiarray_part2(k + j - 1) = wnode_new(ielem_nodes_faces_v(wall_l(i, 2), j, wall_l(i, 1)) + 1)
            end do
            k = k + typ_nodesn_w(i)
         end do

      end if

      if (iloopx .gt. 0) then
         allocate (wdispart5(1:iloopx), wiarray_part5(1:iloopx))

         do i = 1, iloopx
            wdispart5(i) = (wall_l(i, 4) - 1) * 1
         end do

         do i = 1, iloopx
            wiarray_part5(i) = nodes_offset_local2w(i)
         end do

      else
         allocate (wdispart5(1), wiarray_part5(1))
         wdispart5(1) = 0 !totwallsc-1
         wiarray_part5(1) = 0

      end if

      if (iloopx .gt. 0) then

!        !the types of elements of the nodes of  the boundary cells
         allocate (wdispart3(1:iloopx), wiarray_part3(1:iloopx))

         do i = 1, iloopx
            wdispart3(i) = (wall_l(i, 4) - 1) * 1
            wiarray_part3(i) = wallshape(i)
         end do
         wpart3_end = 1
      else
         allocate (wdispart3(1), wiarray_part3(1))
         wdispart3(1) = 0 !totwallsc-1
         wiarray_part3(1) = 0
         wpart3_end = 0
      end if

      ! owned wall nodes of this cpu (node ownership is unique across cpus)
      kmaxn_pw = 0
      do i = 1, kmaxn_p
         if (wnode_new(my_nodesg(i)) .ge. 0) kmaxn_pw = kmaxn_pw + 1
      end do
      if (allocated(wall_my_nodesl)) deallocate (wall_my_nodesl)
      allocate (wall_my_nodesl(1:max(1, kmaxn_pw)), wdispart4(1:max(1, kmaxn_pw)), &
         & wrarray_part4(1:max(1, kmaxn_pw) * temp_cord))
      wall_my_nodesl = 0; wdispart4 = 0; wrarray_part4 = 0.0
      wpart4_end = temp_cord

      kw = 0
      do i = 1, kmaxn_p
         node_gid = my_nodesg(i)
         if (wnode_new(node_gid) .ge. 0) then
            kw = kw + 1
            wall_my_nodesl(kw) = my_nodesl(i)
            wdispart4(kw) = wnode_new(node_gid) * (temp_cord)
         end if
      end do
      deallocate (wnode_new)

      k = 1
      do i = 1, kmaxn_pw
         wrarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, wall_my_nodesl(i))
         if (dimensiona .eq. 2) then
            wrarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
         end if
         k = k + temp_cord
      end do

!
!
      if (n .eq. 0) then
         wkdum1 = 1
         wkdum2 = 1
         wkdum3(1) = 0
      else
         wkdum1 = 0
         wkdum2 = 0
         wkdum3(1) = 1
      end if
!
      !now commit datatypes

      call mpi_type_create_indexed_block(iloopx, wpart1_end, wdispart1, mpi_double_precision, wdatatypex, ierror)
      call mpi_type_commit(wdatatypex, ierror)
!
      !dummy type for writing one component only from one cpu
      call mpi_type_create_indexed_block(wkdum1, wkdum2, wkdum3, mpi_integer, wdatatypeint, ierror)
      call mpi_type_commit(wdatatypeint, ierror)
!
!
!
!                                 !point coordinates
      call mpi_type_create_indexed_block(kmaxn_pw, wpart4_end, wdispart4, mpi_double_precision, wdatatypez, ierror)
      call mpi_type_commit(wdatatypez, ierror)
!
!                                 !connectivity
!                                  call mpi_type_create_indexed_block(iloopx,typ_nodesn_w(:),wdispart2,mpi_integer,wdatatypey,ierror)
      call mpi_type_indexed(iloopx, typ_nodesn_w(:), wdispart2, mpi_integer, wdatatypey, ierror)
      call mpi_type_commit(wdatatypey, ierror)
!
!                                 !type of element
      call mpi_type_create_indexed_block(iloopx, wpart1_end, wdispart5, mpi_integer, wdatatypexx, ierror)
      call mpi_type_commit(wdatatypexx, ierror)
!
!                                 !nodes
      call mpi_type_create_indexed_block(iloopx, wpart3_end, wdispart3, mpi_integer, wdatatypeyy, ierror)
      call mpi_type_commit(wdatatypeyy, ierror)
!
!
!

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (wallshape_g, wallshape, wallcx_g, offsetwc_g, wallshape_g2, typ_nodesn_w, nodes_offsetw, nodes_offsetw2, &
         & nodes_offset_localw, nodes_offset_local2w)

   end subroutine partition_preparation_wallv

   subroutine partition_preparation(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe, kmaxn_p, temp_cord, varg_max
      kmaxe = xmpielrank(n)
      kmaxn_p = xmpiall_v(n)

      temp_cord = 3

      if (dimensiona .eq. 2) then
         nodes_part = 4
      else
         nodes_part = 8
      end if
      varg_max = max(write_variables, write_variables_av)
      allocate (dispart1(1:kmaxe), rarray_part1(1:kmaxe, 1:varg_max)) !

      do i = 1, kmaxe
         dispart1(i) = (xgo(i) - 1) * (1)
      end do
      part1_end = 1

      allocate (typ_nodesn(1:kmaxe)); typ_nodesn(:) = 0
      typ_countn = 0
      do i = 1, kmaxe
         if (ielem_ishape(i) .eq. 1) then !hexa
            typ_countn = typ_countn + 8
            typ_nodesn(i) = 8

         end if
         if (ielem_ishape(i) .eq. 2) then !tetra
            typ_countn = typ_countn + 4
            typ_nodesn(i) = 4
!                                 typ_countn=typ_countn+8
!                                 typ_nodesn(i)=8

         end if
         if (ielem_ishape(i) .eq. 3) then !pyramid
            typ_countn = typ_countn + 5
            typ_nodesn(i) = 5
!                                 typ_countn=typ_countn+8
!                                 typ_nodesn(i)=8
         end if
         if (ielem_ishape(i) .eq. 4) then !prism
            typ_countn = typ_countn + 6
            typ_nodesn(i) = 6
!                                 typ_countn=typ_countn+8
!                                 typ_nodesn(i)=8
         end if
         if (ielem_ishape(i) .eq. 5) then !quad
            typ_countn = typ_countn + 4
            typ_nodesn(i) = 4
         end if
         if (ielem_ishape(i) .eq. 6) then !triangular
            typ_countn = typ_countn + 3
            typ_nodesn(i) = 3
!                                 typ_countn=typ_countn+4
!                                 typ_nodesn(i)=4
         end if
      end do

      call mpi_allreduce(typ_countn, typ_countn_global, 1, mpi_integer, mpi_sum, mpi_comm_world, ierror)

!                 print*,typ_countn,typ_countn_global,"check here",imaxe*6

      allocate (dispart2(1:kmaxe), iarray_part2(1:typ_countn)) !
      do i = 1, kmaxe
!                         dispart2(i)=(xgo(i)-1)*(nodes_part)
!                          dispart2(i)=(xgo(i)-1)*(typ_nodesn(i))
         dispart2(i) = nodes_offset_local(i)

      end do

      part2_end = nodes_part

      k = 1
      do i = 1, kmaxe
!                 iarray_part2(k:k+nodes_part-1)=ielem_nodes_v(1:nodes_part,i)
!               k=k+nodes_part
         iarray_part2(k:k + typ_nodesn(i) - 1) = ielem_nodes_v(1:typ_nodesn(i), i)
         k = k + typ_nodesn(i)
      end do

      allocate (dispart5(1:kmaxe), iarray_part5(1:kmaxe))
      do i = 1, kmaxe
         dispart5(i) = (xgo(i) - 1) * (1)
      end do

      do i = 1, kmaxe
         iarray_part5(i) = nodes_offset_local2(i) !(xgo(i))*typ_nodesn(i)
      end do

      allocate (dispart3(1:kmaxe), iarray_part3(1:kmaxe))
      do i = 1, kmaxe
         dispart3(i) = (xgo(i) - 1) * (1)

         if (ielem_ishape(i) .eq. 1) then !hexa
            iarray_part3(i) = 12
         end if
         if (ielem_ishape(i) .eq. 2) then !tetra
            iarray_part3(i) = 10
         end if
         if (ielem_ishape(i) .eq. 3) then !pyramid
            iarray_part3(i) = 14
         end if
         if (ielem_ishape(i) .eq. 4) then !prism
            iarray_part3(i) = 13
         end if
         if (ielem_ishape(i) .eq. 5) then !quad
            iarray_part3(i) = 9
         end if
         if (ielem_ishape(i) .eq. 6) then !triangular
            iarray_part3(i) = 5
         end if

      end do

      part3_end = 1

      allocate (dispart4(1:kmaxn_p), rarray_part4(1:kmaxn_p * temp_cord))

      part4_end = temp_cord
      do i = 1, kmaxn_p
         dispart4(i) = (my_nodesg(i) - 1) * (temp_cord)
      end do

      k = 1
      do i = 1, kmaxn_p
         rarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, my_nodesl(i))
         if (dimensiona .eq. 2) then
            rarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
         end if
         k = k + temp_cord
      end do

      if (n .eq. 0) then
         kdum1 = 1
         kdum2 = 1
         kdum3(1) = 0
      else
         kdum1 = 0
         kdum2 = 0
         kdum3(1) = 1
      end if

      !now commit datatypes

      call mpi_type_create_indexed_block(kmaxe, part1_end, dispart1, mpi_double_precision, datatypex, ierror)
      call mpi_type_commit(datatypex, ierror)

      !dummy type for writing one component only from one cpu
      call mpi_type_create_indexed_block(kdum1, kdum2, kdum3, mpi_integer, datatypeint, ierror)
      call mpi_type_commit(datatypeint, ierror)

      !point coordinates
      call mpi_type_create_indexed_block(kmaxn_p, part4_end, dispart4, mpi_double_precision, datatypez, ierror)
      call mpi_type_commit(datatypez, ierror)

      !connectivity
!                                 call mpi_type_create_indexed_block(kmaxe,nodes_part,dispart2,mpi_integer,datatypey,ierror)
      call mpi_type_indexed(kmaxe, typ_nodesn(1:kmaxe), dispart2, mpi_integer, datatypey, ierror)
      call mpi_type_commit(datatypey, ierror)

      !type of element
      call mpi_type_create_indexed_block(kmaxe, part1_end, dispart5, mpi_integer, datatypexx, ierror)
      call mpi_type_commit(datatypexx, ierror)

      !nodes
      call mpi_type_create_indexed_block(kmaxe, part1_end, dispart3, mpi_integer, datatypeyy, ierror)
      call mpi_type_commit(datatypeyy, ierror)

   end subroutine partition_preparation

   subroutine partition_preparation_p(n)
      implicit none
      integer, intent(in) :: n
      integer :: kmaxe, varg_max
      kmaxe = xmpielrank(n)
      varg_max = max(write_variables, write_variables_av)
      allocate(sol_vtu(kmaxe, varg_max)); sol_vtu = 0.0
      typ_countn = sum(ielem_nonodes)
      ! Connectivity already uses final local vertex indices here. Build a
      ! separate output halo; keep the solver's cell counts and halos unchanged.
      call vtk_ghost_initialize(ielem_ihexgl, ielem_ishape, ielem_nonodes, ielem_nodes, inoder4_itor, &
         inoder4_cord, varg_max, mpi_comm_world)
   end subroutine partition_preparation_p

   subroutine partition_preparation_p_wall(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe, kmaxn_p, temp_cord, varg_max, iloop, kloop, zloop, kloopf, temp_loop, kn, kkd
      integer, allocatable :: surface_shapes(:), surface_counts(:)
      integer(gid), allocatable :: surface_ids(:), surface_nodes(:, :)
      integer :: cell, face
      kmaxe = xmpielrank(n)

      temp_cord = 3
      iloop = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do j = 1, ielem_ifca(i)
               if (ielem_ibounds(i, j) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                     iloop = iloop + 1
                  end if
               end if
            end do
         end if
      end do

      iloopx = iloop

      allocate (wallcount_cpu_l(0:isize - 1), wallcount_cpu_g(0:isize - 1)); wallcount_cpu_l = 0; wallcount_cpu_g = 0

      wallcount_cpu_l(n) = iloopx

      call mpi_allreduce(wallcount_cpu_l(0:isize - 1), wallcount_cpu_g(0:isize - 1), isize, mpi_integer, mpi_max, mpi_comm_world, &
         & ierror)

      call mpi_barrier(mpi_comm_world, ierror)

      if (iloopx .gt. 0) then
         allocate (wall_l(1:iloopx, 1:4))

      else
         allocate (wall_l(0, 0))
      end if

      iloop = 0
      do i = 1, kmaxe
         if (ielem_interior(i) .eq. 1) then
            do j = 1, ielem_ifca(i)
               if (ielem_ibounds(i, j) .gt. 0) then
                  if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4) .or. (ibound_icode(ielem_ibounds(i, j)) .eq. 99)) then
                     iloop = iloop + 1
                     if (dimensiona .eq. 2) then
                        kloop = 2
                     else
                        if (ielem_types_faces(i, j) .eq. 5) then
                           kloop = 4
                        else
                           kloop = 3
                        end if
                     end if

                     wall_l(iloop, 1) = i !this contains the iloop of all the elements that are needed with local numbering
                     wall_l(iloop, 2) = j !face
                     wall_l(iloop, 3) = kloop !number of nodes
                  end if
               end if
            end do
         end if
      end do

      varg_max = max(write_variables_w, write_variables_av_w)
      allocate(sol_vtu_w(iloopx, varg_max)); sol_vtu_w = 0.0
      allocate(surface_ids(iloopx), surface_shapes(iloopx), surface_counts(iloopx), surface_nodes(4, iloopx))
      surface_nodes = 0
      do i = 1, iloopx
         cell = wall_l(i, 1); face = wall_l(i, 2)
         surface_ids(i) = ibound_ibid(ielem_ibounds(cell, face))
         surface_counts(i) = wall_l(i, 3)
         select case(surface_counts(i))
         case(4)
            surface_shapes(i) = 5
         case(3)
            surface_shapes(i) = 6
         case(2)
            surface_shapes(i) = 7
         end select
         surface_nodes(1:surface_counts(i), i) = ielem_nodes_faces(cell, face, 1:surface_counts(i))
      end do
      typ_countn_w = sum(surface_counts)
      call vtk_surface_initialize(surface_ids, surface_shapes, surface_counts, surface_nodes, inoder4_itor, &
         inoder4_cord, varg_max, mpi_comm_world)
   end subroutine partition_preparation_p_wall

   subroutine specify_write_variables(n)
!> @brief
!> this subroutine uses mpi-io for writing the vtk files
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k

!volume instantaneous variables

      if (dimensiona .eq. 3) then

         if (multispecies .eq. 1) then
            write_variables = nof_variables + 1
                        !!specify the name of the variable names!!

            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'w'
            variable_names(5) = 'pressure'
            variable_names(6) = 'rho vf1'
            variable_names(7) = 'rho vf2'
            variable_names(8) = 'volume_fraction'
            variable_names(9) = 'q'

         else

            write_variables = nof_variables + 1 + turbulenceequations + adda

                        !!specify the name of the variable names!!

            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'w'
            variable_names(5) = 'pressure'
            variable_names(6) = 'q'

            if (adda .eq. 1) then
               variable_names(nof_variables + 1 + adda) = 'adda'
            end if

            if (itestcase .eq. 1) then
               variable_names(1) = 'solution'
               variable_names(2) = 'aux'
            end if

         end if

         if (realgas .eq. 1) then
            write_variables = nof_variables + 2 + turbulenceequations
            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'w'
            variable_names(5) = 'ttr'
            variable_names(6) = 'tvb'
            variable_names(7) = 'n2'
            variable_names(8) = 'o2'
            variable_names(9) = 'no'
            variable_names(10) = 'n'
            variable_names(11) = 'o'
            variable_names(12) = 'pressure'
            variable_names(13) = 'q'
         end if

      else

         if (multispecies .eq. 1) then
            write_variables = nof_variables + 1
                !!specify the name of the variable names!!

            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'pressure'
            variable_names(5) = 'rho vf1'
            variable_names(6) = 'rho vf2'
            variable_names(7) = 'volume_fraction'
            variable_names(8) = 'q'

         else

            write_variables = nof_variables + 1 + turbulenceequations
                !!specify the name of the variable names!!

            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'pressure'
            variable_names(5) = 'q'

            if (itestcase .eq. 1) then
               variable_names(1) = 'solution'
               variable_names(2) = 'aux'
            end if

         end if

         if (realgas .eq. 1) then
            write_variables = nof_variables + 2 + turbulenceequations
            variable_names(1) = 'density'
            variable_names(2) = 'u'
            variable_names(3) = 'v'
            variable_names(4) = 'ttr'
            variable_names(5) = 'tvb'
            variable_names(6) = 'n2'
            variable_names(7) = 'o2'
            variable_names(8) = 'no'
            variable_names(9) = 'n'
            variable_names(10) = 'o'
            variable_names(11) = 'pressure'
            variable_names(12) = 'q'
         end if

      end if

      ! The turbulence fields are conservative, as in the existing SA output.
      ! SST needs a name and a payload column for both rho*k and rho*omega.
      if (multispecies .ne. 1 .or. realgas .eq. 1) then
         if (turbulenceequations .eq. 1) then
            variable_names(write_variables) = 'turb'
         else if (turbulenceequations .eq. 2) then
            variable_names(write_variables - 1) = 'rho_k'
            variable_names(write_variables) = 'rho_omega'
         end if
      end if

      ! Keep all legacy volume columns (including q and turbulence) in place.
      ! This is the final reconstruction-check code: 0 accepted, >=1 reduced.
      write_variables = write_variables + 1
      variable_names(write_variables) = 'reduce_flag'
      ! option 4 only: reconstruction used by each cell (0 linear, 1 weno/cweno, 2 muscl, 3 first order)
      if (iweno .eq. 2) then
         write_variables = write_variables + 1
         variable_names(write_variables) = 'hybrid_scheme'
      end if

      if (averaging .eq. 1) then

         if (dimensiona .eq. 3) then

            write_variables_av = 11

!!specify the name of the variable names!!

            variable_names_av(1) = 'r_mean'
            variable_names_av(2) = 'u_mean'
            variable_names_av(3) = 'v_mean'
            variable_names_av(4) = 'w_mean'
            variable_names_av(5) = 'p_mean'
            variable_names_av(6) = 'u_rms'
            variable_names_av(7) = 'v_rms'
            variable_names_av(8) = 'w_rms'
            variable_names_av(9) = 'uv'
            variable_names_av(10) = 'uw'
            variable_names_av(11) = 'wv'

            if (realgas .eq. 1) then
               write_variables_av = 18

               variable_names_av(1) = 'r_mean'
               variable_names_av(2) = 'u_mean'
               variable_names_av(3) = 'v_mean'
               variable_names_av(4) = 'w_mean'
               variable_names_av(5) = 'ttr_mean'
               variable_names_av(6) = 'tvb_mean'
               variable_names_av(7) = 'n2_mean'
               variable_names_av(8) = 'o2_mean'
               variable_names_av(9) = 'no_mean'
               variable_names_av(10) = 'n_mean'
               variable_names_av(11) = 'o_mean'
               variable_names_av(12) = 'p_mean'
               variable_names_av(13) = 'u_rms'
               variable_names_av(14) = 'v_rms'
               variable_names_av(15) = 'w_rms'
               variable_names_av(16) = 'uv'
               variable_names_av(17) = 'uw'
               variable_names_av(18) = 'wv'

            end if

            write_variables_av_w = 8

            variable_names_av_w(1) = 'r_mean'
            variable_names_av_w(2) = 'u_mean'
            variable_names_av_w(3) = 'v_mean'
            variable_names_av_w(4) = 'w_mean'
            variable_names_av_w(5) = 'p_mean'
            variable_names_av_w(6) = 'ssx_mean'
            variable_names_av_w(7) = 'ssy_mean'
            variable_names_av_w(8) = 'ssz_mean'

            if (realgas .eq. 1) then
               write_variables_av_w = 10

               variable_names_av_w(1) = 'r_mean'
               variable_names_av_w(2) = 'u_mean'
               variable_names_av_w(3) = 'v_mean'
               variable_names_av_w(4) = 'w_mean'
               variable_names_av_w(5) = 'ttr_mean'
               variable_names_av_w(6) = 'tvb_mean'
               variable_names_av_w(7) = 'p_mean'
               variable_names_av_w(8) = 'ssx_mean'
               variable_names_av_w(9) = 'ssy_mean'
               variable_names_av_w(10) = 'ssz_mean'
            end if

            ! raw-moment statistics and wall statistics: extends both lists
            call averaging_output_names

         end if
      end if

!wall instantaneous variables

      if (dimensiona .eq. 3) then

         if (itestcase .eq. 4) then
            write_variables_w = nof_variables + 5
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'w'
            variable_names_w(5) = 'pressure'
            variable_names_w(6) = 'q'
            variable_names_w(7) = 'ssx'
            variable_names_w(8) = 'ssy'
            variable_names_w(9) = 'ssz'
            variable_names_w(10) = 'q_heat'

            if (realgas .eq. 1) then

               write_variables_w = 11
               variable_names_w(1) = 'density'
               variable_names_w(2) = 'u'
               variable_names_w(3) = 'v'
               variable_names_w(4) = 'w'
               variable_names_w(5) = 'ttr'
               variable_names_w(6) = 'tvb'
               variable_names_w(7) = 'pressure'
               variable_names_w(8) = 'ssx'
               variable_names_w(9) = 'ssy'
               variable_names_w(10) = 'ssz'
               variable_names_w(11) = 'q_heat'

            end if

         end if
         if (itestcase .eq. 3) then
            write_variables_w = nof_variables + 1
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'w'
            variable_names_w(5) = 'pressure'
            variable_names_w(6) = 'q'

            if (realgas .eq. 1) then

               write_variables_w = 7
               variable_names_w(1) = 'density'
               variable_names_w(2) = 'u'
               variable_names_w(3) = 'v'
               variable_names_w(4) = 'w'
               variable_names_w(5) = 'ttr'
               variable_names_w(6) = 'tvb'
               variable_names_w(7) = 'pressure'

            end if

         end if

         if (itestcase .eq. -1) then
            write_variables_w = nof_variables + 1
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'w'
            variable_names_w(5) = 'pressure'
            variable_names_w(6) = 'rho vf1'
            variable_names_w(7) = 'rho vf2'
            variable_names_w(8) = 'volume_fraction'
            variable_names_w(9) = 'q'
         end if

      else

         if (itestcase .eq. 4) then
            write_variables_w = nof_variables + 4
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'pressure'
            variable_names_w(5) = 'q'
            variable_names_w(6) = 'ssx'
            variable_names_w(7) = 'ssy'
            variable_names_w(8) = 'q_heat'

            if (realgas .eq. 1) then

               write_variables_w = 9
               variable_names_w(1) = 'density'
               variable_names_w(2) = 'u'
               variable_names_w(3) = 'v'
               variable_names_w(4) = 'ttr'
               variable_names_w(5) = 'tvb'
               variable_names_w(6) = 'pressure'
               variable_names_w(7) = 'ssx'
               variable_names_w(8) = 'ssy'
               variable_names_w(9) = 'q_heat'

            end if

         end if

         if (itestcase .eq. 3) then
            write_variables_w = nof_variables + 1
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'pressure'
            variable_names_w(5) = 'q'
            if (realgas .eq. 1) then

               write_variables_w = 6
               variable_names_w(1) = 'density'
               variable_names_w(2) = 'u'
               variable_names_w(3) = 'v'
               variable_names_w(4) = 'ttr'
               variable_names_w(5) = 'tvb'
               variable_names_w(6) = 'pressure'

            end if

         end if

         if (itestcase .eq. -1) then
            write_variables_w = nof_variables + 1
            variable_names_w(1) = 'density'
            variable_names_w(2) = 'u'
            variable_names_w(3) = 'v'
            variable_names_w(4) = 'pressure'
            variable_names_w(5) = 'rho vf1'
            variable_names_w(6) = 'rho vf2'
            variable_names_w(7) = 'volume_fraction'
            variable_names_w(8) = 'q'
         end if

      end if

   end subroutine specify_write_variables

   subroutine parallel_vtk_combine(n)
!> @brief
!> this subroutine uses mpi-io for writing the vtk files
      implicit none
      integer :: field_variables
      integer, intent(in) :: n
      real, allocatable, dimension(:) :: array2, array3, array4
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, fh, dip, n_end, ifg, kmaxn_p, itrimm, temp_cord
      character(len=20) :: proc, filex, proc3
      real, allocatable, dimension(:) :: array
      logical :: here1
      real :: in1, iocpt1, iocpt2, iocpt3, iocpt4, ptemp
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp, disp_init, offset_temp, bytes, temp_imaxe, temp_imaxn, temp_node, &
         & temp_dims, size_of_real, size_of_int
      integer :: nbytes, eight
      character(len=35) :: offset_stamp, tempstamp1, tempstamp2
      character(len=200) :: buffer
      character(len=1) :: lf
      character(len=:), allocatable :: vtu
      real, dimension(1:nof_variables) :: leftv, vectco
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      nbytes = 1

      size_of_int = 4
      size_of_real = 8

      offset_temp = 0
      disp_in_file = 0
      tmp = 0
      disp_init = 0
      kmaxe = xmpielrank(n)
      field_variables = write_variables - 1
      if (iweno .eq. 2) field_variables = field_variables - 1
      kmaxn_p = xmpiall_v(n)

      temp_cord = 3

!                                                 if (n.eq.0)then
      write (proc3, fmt='(i10)') it
      filex = "OUT_"//trim(adjustl(proc3))//".vtu"
      itrimm = len_trim(filex)
      allocate (character(len=itrimm) :: vtu)
      vtu = filex(1:itrimm)
!                             end if

      if (movement .eq. 1) then

         k = 1
         do i = 1, kmaxn_p
            rarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, my_nodesl(i))
            if (dimensiona .eq. 2) then
               rarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
            end if
            k = k + temp_cord
         end do

      end if

      if (dimensiona .eq. 3) then
         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal) !r,u,v,w,p,y_n2,y_o2,y_no,y_n,y_o

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) !r,u,v,w,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if

            rarray_part1(i, 1:nof_variables) = leftv(1:nof_variables)
            do j = nof_variables + 1, field_variables - turbulenceequations
               if (multispecies .eq. 1) then
                  rarray_part1(i, j) = ielem_reduce(i) !ielem_vortex(1,i)
               else
                  if (realgas .eq. 1) then
                     if (j .eq. nof_variables + 1) then
                        rarray_part1(i, j) = ptemp
                     else
                        rarray_part1(i, j) = ielem_vortex(i, 1)
                     end if
                  else
                     rarray_part1(i, j) = ielem_vortex(i, 1)
                  end if
                  if (j .eq. field_variables - turbulenceequations) then
                     if (adda .eq. 1) then
                        rarray_part1(i, j) = ielem_diss(i)
                     end if
                  end if
               end if
            end do
            do j = 1, turbulenceequations
               rarray_part1(i, field_variables - turbulenceequations + j) = u_ct_val(i, 1, j)
            end do

         end do

         temp_node = 8; temp_dims = 3

      end if

      if (dimensiona .eq. 2) then
         do i = 1, kmaxe

            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

            call cons2prim(n, leftv, mp_pinfl, gammal) !r,u,v,p,y_n2,y_o2,y_no,y_n,y_o

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) !r,u,v,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if
            rarray_part1(i, 1:nof_variables) = leftv(1:nof_variables)
            do j = nof_variables + 1, field_variables - turbulenceequations
               if (multispecies .eq. 1) then

                  rarray_part1(i, j) = ielem_reduce(i) !ielem_vortex(1,i)
               else
                  if (mood .eq. 1) then
                     rarray_part1(i, j) = ielem_mood_o(i)
                  else
                     if (dg .eq. 1) then
                        rarray_part1(i, j) = ielem_troubled(i)
                     else
                        if (realgas .eq. 1) then
                           if (j .eq. nof_variables + 1) then
                              rarray_part1(i, j) = ptemp
                           else
                              rarray_part1(i, j) = ielem_reduce(i) !vortex(1)
                           end if
                        else
                           if (initcond .gt. 100000) then
                              rarray_part1(i, j) = u_e_val(i, 1, 1)
                           else
                              rarray_part1(i, j) = ielem_reduce(i)
                           end if

                        end if
                     end if
                  end if
               end if
            end do
            do j = 1, turbulenceequations
               rarray_part1(i, field_variables - turbulenceequations + j) = u_ct_val(i, 1, j)
            end do
         end do
         temp_node = 4; temp_dims = 3
      end if

      if (iweno .eq. 2) then
         rarray_part1(1:kmaxe, write_variables - 1) = real(ielem_reduce(1:kmaxe))
         rarray_part1(1:kmaxe, write_variables) = real(ielem_hybscheme(1:kmaxe))
      else
         rarray_part1(1:kmaxe, write_variables) = real(ielem_reduce(1:kmaxe))
      end if

      temp_imaxe = imaxe
      temp_imaxn = imaxn

      if (n .eq. 0) then

         !first write the header xml file from one mpi process

         lf = char(10)
         ! write file name
         open (300, file=vtu, access='stream', status='replace')
         ! write header
         buffer = '<VTKFile type="UnstructuredGrid" version="2.2" byte_order="LittleEndian" header_type="UInt32">'//lf; write &
            & (300) trim(buffer)
         ! write unstructured grid type
         buffer = '  <UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! write solution time type
         buffer = '    <FieldData>'//lf; write (300) trim(buffer)
         offset_temp = 0
         write (offset_stamp, '(i16)') offset_temp
         buffer = '      <DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         buffer = '    </FieldData>'//lf; write (300) trim(buffer)
         ! specify field pieces
         write (tempstamp1, '(i16)') imaxn
         write (tempstamp2, '(i16)') imaxe
         buffer = '    <Piece NumberOfPoints="'//trim(adjustl(tempstamp1))//'" &
                &NumberOfCells="'//trim(adjustl(tempstamp2))//'">'//lf; write (300) trim(buffer)
         ! specify point data
         buffer = '     <PointData>'//lf; write (300) trim(buffer)
         buffer = '     </PointData>'//lf; write (300) trim(buffer)
         buffer = '     <CellData>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + size_of_real
         write (offset_stamp, '(i16)') offset_temp
         do i = 1, write_variables
            buffer = '        <DataArray type="Float64" Name="'//trim(variable_names(i))//'" '// &
               & 'format="appended" offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
            offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_real
            write (offset_stamp, '(i16)') offset_temp
         end do
         buffer = '     </CellData>'//lf; write (300) trim(buffer)
         buffer = '     <Points>'//lf; write (300) trim(buffer)
         buffer = '        <DataArray type="Float64" Name="Coordinates" NumberOfComponents="3" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_dims * temp_imaxn * size_of_real
         write (offset_stamp, '(i16)') offset_temp
         buffer = '     </Points>'//lf; write (300) trim(buffer)
         ! specify necessary cell data
         buffer = '      <Cells>'//lf; write (300) trim(buffer)
         ! connectivity
         buffer = '        <DataArray type="Int32" Name="connectivity" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + typ_countn_global * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! offsets
         buffer = '        <DataArray type="Int32" Name="offsets" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! elem types
         buffer = '        <DataArray type="Int32" Name="types" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         buffer = '      </Cells>'//lf; write (300) trim(buffer)
         buffer = '    </Piece>'//lf; write (300) trim(buffer)
         buffer = '  </UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! prepare append section
         buffer = '  <AppendedData encoding="raw">'//lf; write (300) trim(buffer)
         ! write leading data underscore
         buffer = '_'; write (300) trim(buffer)
         bytes = size_of_real
         close (300)

      end if

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_open(mpi_comm_world, vtu, mpi_mode_wronly + mpi_mode_append, mpi_info_null, fh, ierror)
      call mpi_file_get_position(fh, disp_in_file, ierror)
      disp_init = disp_in_file

      !----write time stamp----!
      if (n .eq. 0) then
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         bytes = size_of_real
         call mpi_file_write(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_int
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_write(fh, t, nbytes, mpi_double_precision, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_real
      else
         disp_in_file = disp_in_file + size_of_int + size_of_real
      end if
      !end time stamp

      do i = 1, write_variables
         call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

         if (n .eq. 0) then
            bytes = temp_imaxe * size_of_real
            nbytes = 1
         else
            bytes = 0
            nbytes = 0
         end if

         call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_int
         !write variables---within loop
         call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatypex, 'native', mpi_info_null, ierror)
         call mpi_file_write_all(fh, rarray_part1(1:kmaxe, i), kmaxe * part1_end, mpi_double_precision, mpi_status_ignore, ierror)
         !end write variables---within loop
         disp_in_file = disp_in_file + temp_imaxe * size_of_real
         !end loop
      end do

!                                 if (n.eq.0)print*,"location2",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxn * size_of_real * temp_dims
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatypez, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, rarray_part4, kmaxn_p * part4_end, mpi_double_precision, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxn * size_of_real * temp_dims)

!                                 if (n.eq.0)print*,"location3",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = size_of_int * typ_countn_global !temp_imaxe*size_of_int*temp_node
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypey, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, iarray_part2, typ_countn, mpi_integer, status, ierror)

      disp_in_file = disp_in_file + (size_of_int * typ_countn_global) !(temp_imaxe*size_of_int*temp_node)

!                                 if (n.eq.0)print*,"location4",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypexx, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, iarray_part5, kmaxe * part1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

!                                 if (n.eq.0)print*,"location5",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeyy, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, iarray_part3, kmaxe * part1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_close(fh, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         open (300, file=filex, access='stream', position='append')
         lf = char(10)
         buffer = lf//'  </AppendedData>'//lf; write (300) trim(buffer)
         buffer = '</VTKFile>'//lf; write (300) trim(buffer)
         close (300)
      end if

      deallocate (vtu)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine parallel_vtk_combine

   subroutine parallel_vtk_combine_av(n)
!> @brief
!> this subroutine uses mpi-io for writing the vtk files
      implicit none
      integer, intent(in) :: n
      real, allocatable, dimension(:) :: array2, array3, array4
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, fh, dip, n_end, ifg, kmaxn_p, itrimm, temp_cord
      character(len=40) :: proc, filex, proc3
      real, allocatable, dimension(:) :: array
      logical :: here1
      real, dimension(1:nof_variables) :: leftv, vectco
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar, ptemp
      real :: in1, iocpt1, iocpt2, iocpt3, iocpt4
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp, disp_init, offset_temp, bytes, temp_imaxe, temp_imaxn, temp_node, &
         & temp_dims, size_of_real, size_of_int
      integer :: nbytes, eight
      character(len=35) :: offset_stamp, tempstamp1, tempstamp2
      character(len=200) :: buffer
      character(len=1) :: lf
      character(len=:), allocatable :: vtu
      nbytes = 1

      size_of_int = 4
      size_of_real = 8

      offset_temp = 0
      disp_in_file = 0
      tmp = 0
      disp_init = 0
      kmaxe = xmpielrank(n)
      kmaxn_p = xmpiall_v(n)

      temp_cord = 3

!                                                 if (n.eq.0)then
      write (proc3, fmt='(i10)') it
      filex = "VOL_AVER"//trim(adjustl(proc3))//".vtu"
      itrimm = len_trim(filex)
      allocate (character(len=itrimm) :: vtu)
      vtu = filex(1:itrimm)
!                             end if

      if (movement .eq. 1) then

         k = 1
         do i = 1, kmaxn_p
            rarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, my_nodesl(i))
            if (dimensiona .eq. 2) then
               rarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
            end if
            k = k + temp_cord
         end do

      end if

      if (dimensiona .eq. 3) then
         do i = 1, kmaxe
            call averaging_volume_row(n, i, rarray_part1(i, 1:write_variables_av))
         end do

         temp_node = 8; temp_dims = 3

      end if

      temp_imaxe = imaxe
      temp_imaxn = imaxn

      if (n .eq. 0) then

         !first write the header xml file from one mpi process

         lf = char(10)
         ! write file name
         open (300, file=vtu, access='stream', status='replace')
         ! write header
         buffer = '<VTKFile type="UnstructuredGrid" version="2.2" byte_order="LittleEndian" header_type="UInt32">'//lf; write &
            & (300) trim(buffer)
         ! write unstructured grid type
         buffer = '  <UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! write solution time type
         buffer = '    <FieldData>'//lf; write (300) trim(buffer)
         offset_temp = 0
         write (offset_stamp, '(i16)') offset_temp
         buffer = '      <DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         buffer = '    </FieldData>'//lf; write (300) trim(buffer)
         ! specify field pieces
         write (tempstamp1, '(i16)') imaxn
         write (tempstamp2, '(i16)') imaxe
         buffer = '    <Piece NumberOfPoints="'//trim(adjustl(tempstamp1))//'" &
                &NumberOfCells="'//trim(adjustl(tempstamp2))//'">'//lf; write (300) trim(buffer)
         ! specify point data
         buffer = '     <PointData>'//lf; write (300) trim(buffer)
         buffer = '     </PointData>'//lf; write (300) trim(buffer)
         buffer = '     <CellData>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + size_of_real
         write (offset_stamp, '(i16)') offset_temp
         do i = 1, write_variables_av
            buffer = '        <DataArray type="Float64" Name="'//trim(variable_names_av(i))//'" '// &
               & 'format="appended" offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
            offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_real
            write (offset_stamp, '(i16)') offset_temp
         end do
         buffer = '     </CellData>'//lf; write (300) trim(buffer)
         buffer = '     <Points>'//lf; write (300) trim(buffer)
         buffer = '        <DataArray type="Float64" Name="Coordinates" NumberOfComponents="3" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_dims * temp_imaxn * size_of_real
         write (offset_stamp, '(i16)') offset_temp
         buffer = '     </Points>'//lf; write (300) trim(buffer)
         ! specify necessary cell data
         buffer = '      <Cells>'//lf; write (300) trim(buffer)
         ! connectivity
         buffer = '        <DataArray type="Int32" Name="connectivity" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + typ_countn_global * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! offsets
         buffer = '        <DataArray type="Int32" Name="offsets" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! elem types
         buffer = '        <DataArray type="Int32" Name="types" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         buffer = '      </Cells>'//lf; write (300) trim(buffer)
         buffer = '    </Piece>'//lf; write (300) trim(buffer)
         buffer = '  </UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! prepare append section
         buffer = '  <AppendedData encoding="raw">'//lf; write (300) trim(buffer)
         ! write leading data underscore
         buffer = '_'; write (300) trim(buffer)
         bytes = size_of_real
         close (300)

      end if

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_open(mpi_comm_world, vtu, mpi_mode_wronly + mpi_mode_append, mpi_info_null, fh, ierror)
      call mpi_file_get_position(fh, disp_in_file, ierror)
      disp_init = disp_in_file

      !----write time stamp----!
      if (n .eq. 0) then
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         bytes = size_of_real
         call mpi_file_write(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_int
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_write(fh, t, nbytes, mpi_double_precision, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_real
      else
         disp_in_file = disp_in_file + size_of_int + size_of_real
      end if
      !end time stamp

      do i = 1, write_variables_av
         call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

         if (n .eq. 0) then
            bytes = temp_imaxe * size_of_real
            nbytes = 1
         else
            bytes = 0
            nbytes = 0
         end if

         call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_int
         !write variables---within loop
         call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatypex, 'native', mpi_info_null, ierror)
         call mpi_file_write_all(fh, rarray_part1(1:kmaxe, i), kmaxe * part1_end, mpi_double_precision, mpi_status_ignore, ierror)
         !end write variables---within loop
         disp_in_file = disp_in_file + temp_imaxe * size_of_real
         !end loop
      end do

!                                 if (n.eq.0)print*,"location2",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxn * size_of_real * temp_dims
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatypez, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, rarray_part4, kmaxn_p * part4_end, mpi_double_precision, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxn * size_of_real * temp_dims)

!                                 if (n.eq.0)print*,"location3",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = size_of_int * typ_countn_global !temp_imaxe*size_of_int*temp_node
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypey, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, iarray_part2, typ_countn, mpi_integer, status, ierror)

      disp_in_file = disp_in_file + (size_of_int * typ_countn_global) !(temp_imaxe*size_of_int*temp_node)

!                                 if (n.eq.0)print*,"location4",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypexx, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, iarray_part5, kmaxe * part1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

!                                 if (n.eq.0)print*,"location5",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, datatypeyy, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, iarray_part3, kmaxe * part1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_close(fh, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         open (300, file=filex, access='stream', position='append')
         lf = char(10)
         buffer = lf//'  </AppendedData>'//lf; write (300) trim(buffer)
         buffer = '</VTKFile>'//lf; write (300) trim(buffer)
         close (300)
      end if

      deallocate (vtu)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine parallel_vtk_combine_av

   subroutine parallel_vtk_combine_partitioned(n)
      ! Build the owner's usual fields, then exchange those exact output values.
      implicit none
      integer :: field_variables
      integer, intent(in) :: n
      integer :: i, j, kmaxe
      real :: ptemp, mp_pinfl, gammal
      real :: leftv(nof_variables), vectco(nof_variables)
      kmaxe = xmpielrank(n)
      field_variables = write_variables - 1
      if (iweno .eq. 2) field_variables = field_variables - 1
      if (dimensiona .eq. 3) then
         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal) !r,u,v,w,p,y_n2,y_o2,y_no,y_n,y_o

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) !r,u,v,w,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if
            sol_vtu(i, 1:nof_variables) = leftv(1:nof_variables)
            do j = nof_variables + 1, field_variables - turbulenceequations
               if (multispecies .eq. 1) then
                  sol_vtu(i, j) = ielem_reduce(i) !ielem_vortex(1,i)
               else
                  if (realgas .eq. 1) then
                     if (j .eq. nof_variables + 1) then
                        sol_vtu(i, j) = ptemp
                     else
                        sol_vtu(i, j) = ielem_vortex(i, 1)
                     end if
                  else
                     sol_vtu(i, j) = ielem_vortex(i, 1)
                  end if
                  if (j .eq. field_variables - turbulenceequations) then
                     if (adda .eq. 1) then
                        sol_vtu(i, j) = ielem_diss(i)
                     end if
                  end if
               end if
            end do
            do j = 1, turbulenceequations
               sol_vtu(i, field_variables - turbulenceequations + j) = u_ct_val(i, 1, j)
            end do
         end do


      end if

      if (dimensiona .eq. 2) then
         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal) !r,u,v,p,y_n2,y_o2,y_no,y_n,y_o

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) !r,u,v,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if
            sol_vtu(i, 1:nof_variables) = leftv(1:nof_variables)
            do j = nof_variables + 1, field_variables - turbulenceequations
               if (multispecies .eq. 1) then

                  sol_vtu(i, j) = ielem_reduce(i) !ielem_vortex(1,i)
               else
                  if (mood .eq. 1) then
                     sol_vtu(i, j) = ielem_mood_o(i)
                  else
                     if (dg .eq. 1) then
                        sol_vtu(i, j) = ielem_troubled(i)
                     else
                        if (realgas .eq. 1) then
                           if (j .eq. nof_variables + 1) then
                              sol_vtu(i, j) = ptemp
                           else
                              sol_vtu(i, j) = ielem_vortex(i, 1)
                           end if
                        else
                           sol_vtu(i, j) = ielem_vortex(i, 1)
                        end if
                     end if
                  end if
               end if
            end do
            do j = 1, turbulenceequations
               sol_vtu(i, field_variables - turbulenceequations + j) = u_ct_val(i, 1, j)
            end do

         end do
      end if

      if (iweno .eq. 2) then
         sol_vtu(1:kmaxe, write_variables - 1) = real(ielem_reduce(1:kmaxe))
         sol_vtu(1:kmaxe, write_variables) = real(ielem_hybscheme(1:kmaxe))
      else
         sol_vtu(1:kmaxe, write_variables) = real(ielem_reduce(1:kmaxe))
      end if

      call vtk_ghost_write('OUT_', 'PAR_', it, t, variable_names(1:write_variables), &
         sol_vtu(1:kmaxe, 1:write_variables), inoder4_cord, movement == 1)
   end subroutine parallel_vtk_combine_partitioned

   subroutine parallel_vtk_combine_partitioned_wall(n)
      ! Surface faces use their own vertex-connected halo and owner-computed fields.
      implicit none
      integer, intent(in) :: n
      integer :: i, facex, iconsidered, kkd_i, kkd
      real :: leftv(nof_variables), vectco(nof_variables)
      real :: mp_pinfl, gammal, ptemp, shear_temp
         do i = 1, iloopx
            facex = wall_l(i, 2)
            iconsidered = wall_l(i, 1)
            leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)
            if (dimensiona .eq. 3) then
               call cons2prim(n, leftv, mp_pinfl, gammal)

            else
               call cons2prim(n, leftv, mp_pinfl, gammal)
            end if

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables) !r,u,v,w,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if

            if (realgas .eq. 1) then
               sol_vtu_w(i, 1:dimensiona + 3) = leftv(1:dimensiona + 3)
               sol_vtu_w(i, dimensiona + 4) = ptemp

            else

               !the next variable is always going to be an auxiliary
               sol_vtu_w(i, 1:nof_variables) = leftv(1:nof_variables)
               sol_vtu_w(i, nof_variables + 1:nof_variables + 1) = ielem_vortex(iconsidered, 1)
            end if

            kkd_i = nof_variables + 1

            if (realgas .eq. 1) then
               kkd_i = dimensiona + 4
            end if

            if (itestcase .eq. 4) then

               if (dimensiona .eq. 3) then
                  do kkd = 1, 4

                     select case (kkd)
                     case (1)

                        call shear_x(iconsidered, facex, shear_temp)
                     case (2)
                        call shear_y(iconsidered, facex, shear_temp)
                     case (3)
                        call shear_z(iconsidered, facex, shear_temp)

                     case (4)

                        call heat_x(iconsidered, facex, shear_temp)

                     end select

                     sol_vtu_w(i, kkd_i + kkd) = shear_temp

                  end do
               end if

               if (dimensiona .eq. 2) then
                  do kkd = 1, 3

                     select case (kkd)
                     case (1)

                        call shear_x2d(iconsidered, facex, shear_temp)
                     case (2)
                        call shear_y2d(iconsidered, facex, shear_temp)
                     case (3)

                        call heat_x2d(iconsidered, facex, shear_temp)
                     end select

                     sol_vtu_w(i, kkd_i + kkd) = shear_temp

                  end do
               end if

            end if

         end do

      call vtk_surface_write('SURF_', 'PAR_SURF_', it, t, variable_names_w(1:write_variables_w), &
         sol_vtu_w(1:iloopx, 1:write_variables_w), inoder4_cord, movement == 1)
   end subroutine parallel_vtk_combine_partitioned_wall

   subroutine parallel_vtk_combine_partitioned_wall_av(n)
      ! Surface faces use their own vertex-connected halo and owner-computed fields.
      implicit none
      integer, intent(in) :: n
      integer :: i, facex, iconsidered, kkd_i, kkd
      real :: leftv(nof_variables), vectco(nof_variables)
      real :: mp_pinfl, gammal, ptemp, shear_temp
         do i = 1, iloopx
            call averaging_surface_row(n, i, sol_vtu_w(i, 1:write_variables_av_w))
         end do

      call vtk_surface_write('SURF_AV_', 'PAR_SURF_AV_', it, t, variable_names_av_w(1:write_variables_av_w), &
         sol_vtu_w(1:iloopx, 1:write_variables_av_w), inoder4_cord, movement == 1)
   end subroutine parallel_vtk_combine_partitioned_wall_av

   subroutine parallel_vtk_combine_partitioned_av(n)
      ! Build the owner's usual fields, then exchange those exact output values.
      implicit none
      integer, intent(in) :: n
      integer :: i, j, kmaxe
      real :: ptemp, mp_pinfl, gammal
      real :: leftv(nof_variables), vectco(nof_variables)
      kmaxe = xmpielrank(n)
      if (dimensiona .eq. 3) then
         do i = 1, kmaxe
            call averaging_volume_row(n, i, sol_vtu(i, 1:write_variables_av))
         end do


      end if

      call vtk_ghost_write('VOL_AVER_', 'PAR_VOL_AVER_', it, t, variable_names_av(1:write_variables_av), &
         sol_vtu(1:kmaxe, 1:write_variables_av), inoder4_cord, movement == 1)
   end subroutine parallel_vtk_combine_partitioned_av

   subroutine parallel_vtk_combine_wall(n)
      !> @brief
      !> this subroutine uses mpi-io for writing the vtk files
      implicit none
      integer, intent(in) :: n
      real, allocatable, dimension(:) :: array2, array3, array4
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, fh, dip, n_end, ifg, kmaxn_p, itrimm, temp_cord, kkd_i, &
         & kkd, typ_countn_global
      character(len=20) :: proc, filex, proc3
      real, allocatable, dimension(:) :: array
      logical :: here1
      real :: in1, iocpt1, iocpt2, iocpt3, iocpt4, ptemp
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp, disp_init, offset_temp, bytes, temp_imaxe, temp_imaxn, temp_node, &
         & temp_dims, size_of_real, size_of_int
      integer :: nbytes, eight
      character(len=35) :: offset_stamp, tempstamp1, tempstamp2
      character(len=200) :: buffer
      character(len=1) :: lf
      character(len=:), allocatable :: vtu
      real, dimension(1:nof_variables) :: leftv, vectco
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: shear_temp
      integer :: iconsidered, facex
      nbytes = 1

      size_of_int = 4
      size_of_real = 8

      offset_temp = 0
      disp_in_file = 0
      tmp = 0
      disp_init = 0
      kmaxe = xmpielrank(n)
      kmaxn_p = kmaxn_pw !owned wall nodes only
      if (dimensiona .eq. 3) then
         temp_node = 3; temp_dims = 3
      else
         temp_node = 2; temp_dims = 3
      end if

      temp_cord = 3

      write (proc3, fmt='(i10)') it
      filex = "SURF_"//trim(adjustl(proc3))//".vtu"
      itrimm = len_trim(filex)
      allocate (character(len=itrimm) :: vtu)
      vtu = filex(1:itrimm)

      if (movement .eq. 1) then

         k = 1
         do i = 1, kmaxn_p
            wrarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, wall_my_nodesl(i))
            if (dimensiona .eq. 2) then
               wrarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
            end if
            k = k + temp_cord
         end do

      end if

      !loop the correct number of elements that are bounded
      if (iloopx .gt. 0) then
         do i = 1, iloopx
            facex = wall_l(i, 2)
            iconsidered = wall_l(i, 1)
            leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)

            if (dimensiona .eq. 3) then
               call cons2prim(n, leftv, mp_pinfl, gammal)
               temp_node = 3; temp_dims = 3

            else
               call cons2prim(n, leftv, mp_pinfl, gammal)
               temp_node = 2; temp_dims = 3
            end if

            if (realgas .eq. 1) then
               ptemp = leftv(dimensiona + 2)
               vectco(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables) !r,u,v,w,ttr,tv,y_n2,y_o2,y_no,y_n,y_o
               call cons2div(n, vectco, mp_pinfl, gammal)
               leftv(1:nof_variables) = vectco(1:nof_variables)
            end if

            if (realgas .eq. 1) then
               wrarray_part1(i, 1:dimensiona + 3) = leftv(1:dimensiona + 3)
               wrarray_part1(i, dimensiona + 4) = ptemp

            else

               !the next variable is always going to be an auxiliary
               wrarray_part1(i, 1:nof_variables) = leftv(1:nof_variables)
               wrarray_part1(i, nof_variables + 1:nof_variables + 1) = ielem_vortex(iconsidered, 1)
            end if

            kkd_i = nof_variables + 1

            if (realgas .eq. 1) then
               kkd_i = dimensiona + 4
            end if

            if (itestcase .eq. 4) then

               if (dimensiona .eq. 3) then
                  do kkd = 1, 4

                     select case (kkd)
                     case (1)

                        call shear_x(iconsidered, facex, shear_temp)
                     case (2)
                        call shear_y(iconsidered, facex, shear_temp)
                     case (3)
                        call shear_z(iconsidered, facex, shear_temp)

                     case (4)

                        call heat_x(iconsidered, facex, shear_temp)

                     end select

                     wrarray_part1(i, kkd_i + kkd) = shear_temp

                  end do
               end if

               if (dimensiona .eq. 2) then
                  do kkd = 1, 3

                     select case (kkd)
                     case (1)

                        call shear_x2d(iconsidered, facex, shear_temp)
                     case (2)
                        call shear_y2d(iconsidered, facex, shear_temp)
                     case (3)

                        call heat_x2d(iconsidered, facex, shear_temp)

                     end select

                     wrarray_part1(i, kkd_i + kkd) = shear_temp

                  end do
               end if

            end if

         end do

      end if

      temp_imaxe = iwmaxe !total number of wall elements in the domain
      temp_imaxn = nwallnodes !compact wall nodes only

      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then

         !first write the header xml file from one mpi process

         lf = char(10)
         ! write file name
         open (300, file=vtu, access='stream', status='replace')
         ! write header
         buffer = '<VTKFile type="UnstructuredGrid" version="2.2" byte_order="LittleEndian" header_type="UInt32">'//lf; write &
            & (300) trim(buffer)
         ! write unstructured grid type
         buffer = '  <UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! write solution time type
         buffer = '    <FieldData>'//lf; write (300) trim(buffer)
         offset_temp = 0
         write (offset_stamp, '(i16)') offset_temp
         buffer = '      <DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         buffer = '    </FieldData>'//lf; write (300) trim(buffer)
         ! specify field pieces
         write (tempstamp1, '(i16)') temp_imaxn
         write (tempstamp2, '(i16)') temp_imaxe
         buffer = '    <Piece NumberOfPoints="'//trim(adjustl(tempstamp1))//'" &
                    &NumberOfCells="'//trim(adjustl(tempstamp2))//'">'//lf; write (300) trim(buffer)
         ! specify point data
         buffer = '     <PointData>'//lf; write (300) trim(buffer)
         buffer = '     </PointData>'//lf; write (300) trim(buffer)
         buffer = '     <CellData>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + size_of_real
         write (offset_stamp, '(i16)') offset_temp
         do i = 1, write_variables_w
            buffer = '        <DataArray type="Float64" Name="'//trim(variable_names_w(i))//'" '// &
               & 'format="appended" offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
            offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_real
            write (offset_stamp, '(i16)') offset_temp
         end do
         buffer = '     </CellData>'//lf; write (300) trim(buffer)
         buffer = '     <Points>'//lf; write (300) trim(buffer)
         buffer = '        <DataArray type="Float64" Name="Coordinates" NumberOfComponents="3" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_dims * temp_imaxn * size_of_real
         write (offset_stamp, '(i16)') offset_temp
         buffer = '     </Points>'//lf; write (300) trim(buffer)
         ! specify necessary cell data
         buffer = '      <Cells>'//lf; write (300) trim(buffer)
         ! connectivity
         buffer = '        <DataArray type="Int32" Name="connectivity" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + typ_countn_global_w * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! offsets
         buffer = '        <DataArray type="Int32" Name="offsets" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! elem types
         buffer = '        <DataArray type="Int32" Name="types" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         buffer = '      </Cells>'//lf; write (300) trim(buffer)
         buffer = '    </Piece>'//lf; write (300) trim(buffer)
         buffer = '  </UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! prepare append section
         buffer = '  <AppendedData encoding="raw">'//lf; write (300) trim(buffer)
         ! write leading data underscore
         buffer = '_'; write (300) trim(buffer)
         bytes = size_of_real
         close (300)

      end if

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_open(mpi_comm_world, vtu, mpi_mode_wronly + mpi_mode_append, mpi_info_null, fh, ierror)
      call mpi_file_get_position(fh, disp_in_file, ierror)
      disp_init = disp_in_file

      !----write time stamp----!
      if (n .eq. 0) then
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         bytes = size_of_real
         call mpi_file_write(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_int
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_write(fh, t, nbytes, mpi_double_precision, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_real
      else
         disp_in_file = disp_in_file + size_of_int + size_of_real
      end if
      !end time stamp

!                                                 do i=1,write_variables
      do i = 1, write_variables_w

         call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

         if (n .eq. 0) then
            bytes = temp_imaxe * size_of_real
            nbytes = 1
         else
            bytes = 0
            nbytes = 0
         end if

         call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_int

         call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, wdatatypex, 'native', mpi_info_null, ierror)
         call mpi_file_write_all(fh, wrarray_part1(:, i), iloopx * wpart1_end, mpi_double_precision, mpi_status_ignore, ierror)
         !end write variables---within loop
         disp_in_file = disp_in_file + temp_imaxe * size_of_real
         !end loop
      end do

      !                                 if (n.eq.0)print*,"location2",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxn * size_of_real * temp_dims
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, wdatatypez, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, wrarray_part4, kmaxn_p * wpart4_end, mpi_double_precision, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxn * size_of_real * temp_dims)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = size_of_int * typ_countn_global_w !temp_imaxe*size_of_int*temp_node
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypey, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part2, typ_countn_w, mpi_integer, status, ierror)

      disp_in_file = disp_in_file + (size_of_int * typ_countn_global_w) !(temp_imaxe*size_of_int*temp_node)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypexx, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part5, iloopx * wpart1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeyy, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part3, iloopx * wpart1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_close(fh, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         open (300, file=filex, access='stream', position='append')
         lf = char(10)
         buffer = lf//'  </AppendedData>'//lf; write (300) trim(buffer)
         buffer = '</VTKFile>'//lf; write (300) trim(buffer)
         close (300)
      end if

      deallocate (vtu)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine parallel_vtk_combine_wall

   subroutine parallel_vtk_combine_wall_av(n)
      !> @brief
      !> this subroutine uses mpi-io for writing the vtk files
      implicit none
      integer, intent(in) :: n
      real, allocatable, dimension(:) :: array2, array3, array4
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, fh, dip, n_end, ifg, kmaxn_p, itrimm, temp_cord, kkd_i, &
         & kkd, typ_countn_global
      character(len=20) :: proc, filex, proc3
      real, allocatable, dimension(:) :: array
      logical :: here1
      real :: in1, iocpt1, iocpt2, iocpt3, iocpt4, ptemp
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp, disp_init, offset_temp, bytes, temp_imaxe, temp_imaxn, temp_node, &
         & temp_dims, size_of_real, size_of_int
      integer :: nbytes, eight
      character(len=35) :: offset_stamp, tempstamp1, tempstamp2
      character(len=200) :: buffer
      character(len=1) :: lf
      character(len=:), allocatable :: vtu
      real, dimension(1:nof_variables) :: leftv, vectco
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: shear_temp
      integer :: iconsidered, facex
      nbytes = 1

      size_of_int = 4
      size_of_real = 8

      offset_temp = 0
      disp_in_file = 0
      tmp = 0
      disp_init = 0
      kmaxe = xmpielrank(n)
      kmaxn_p = kmaxn_pw !owned wall nodes only

      temp_cord = 3
      if (dimensiona .eq. 3) then
         temp_node = 3; temp_dims = 3
      else
         temp_node = 2; temp_dims = 3
      end if

      write (proc3, fmt='(i10)') it
      filex = "SURF_AV"//trim(adjustl(proc3))//".vtu"
      itrimm = len_trim(filex)
      allocate (character(len=itrimm) :: vtu)
      vtu = filex(1:itrimm)

      if (movement .eq. 1) then

         k = 1
         do i = 1, kmaxn_p
            wrarray_part4(k:k + dims - 1) = inoder4_cord(1:dims, wall_my_nodesl(i))
            if (dimensiona .eq. 2) then
               wrarray_part4(k + temp_cord - 1:k + temp_cord - 1) = 0.00
            end if
            k = k + temp_cord
         end do

      end if

      !loop the correct number of elements that are bounded
      if (iloopx .gt. 0) then
         do i = 1, iloopx
            call averaging_surface_row(n, i, wrarray_part1(i, 1:write_variables_av_w))
         end do

      end if

      temp_imaxe = iwmaxe !total number of wall elements in the domain
      temp_imaxn = nwallnodes !compact wall nodes only

      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then

         !first write the header xml file from one mpi process

         lf = char(10)
         ! write file name
         open (300, file=vtu, access='stream', status='replace')
         ! write header
         buffer = '<VTKFile type="UnstructuredGrid" version="2.2" byte_order="LittleEndian" header_type="UInt32">'//lf; write &
            & (300) trim(buffer)
         ! write unstructured grid type
         buffer = '  <UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! write solution time type
         buffer = '    <FieldData>'//lf; write (300) trim(buffer)
         offset_temp = 0
         write (offset_stamp, '(i16)') offset_temp
         buffer = '      <DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         buffer = '    </FieldData>'//lf; write (300) trim(buffer)
         ! specify field pieces
         write (tempstamp1, '(i16)') temp_imaxn
         write (tempstamp2, '(i16)') temp_imaxe
         buffer = '    <Piece NumberOfPoints="'//trim(adjustl(tempstamp1))//'" &
                    &NumberOfCells="'//trim(adjustl(tempstamp2))//'">'//lf; write (300) trim(buffer)
         ! specify point data
         buffer = '     <PointData>'//lf; write (300) trim(buffer)
         buffer = '     </PointData>'//lf; write (300) trim(buffer)
         buffer = '     <CellData>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + size_of_real
         write (offset_stamp, '(i16)') offset_temp
         do i = 1, write_variables_av_w
            buffer = '        <DataArray type="Float64" Name="'//trim(variable_names_av_w(i))//'" '// &
               & 'format="appended" offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
            offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_real
            write (offset_stamp, '(i16)') offset_temp
         end do
         buffer = '     </CellData>'//lf; write (300) trim(buffer)
         buffer = '     <Points>'//lf; write (300) trim(buffer)
         buffer = '        <DataArray type="Float64" Name="Coordinates" NumberOfComponents="3" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_dims * temp_imaxn * size_of_real
         write (offset_stamp, '(i16)') offset_temp
         buffer = '     </Points>'//lf; write (300) trim(buffer)
         ! specify necessary cell data
         buffer = '      <Cells>'//lf; write (300) trim(buffer)
         ! connectivity
         buffer = '        <DataArray type="Int32" Name="connectivity" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + typ_countn_global_w * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! offsets
         buffer = '        <DataArray type="Int32" Name="offsets" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         offset_temp = offset_temp + size_of_int + temp_imaxe * size_of_int
         write (offset_stamp, '(i16)') offset_temp
         ! elem types
         buffer = '        <DataArray type="Int32" Name="types" format="appended" '// &
            & 'offset="'//trim(adjustl(offset_stamp))//'"/>'//lf; write (300) trim(buffer)
         ! buffer='        </DataArray>'//lf;write(300) trim(buffer)
         buffer = '      </Cells>'//lf; write (300) trim(buffer)
         buffer = '    </Piece>'//lf; write (300) trim(buffer)
         buffer = '  </UnstructuredGrid>'//lf; write (300) trim(buffer)
         ! prepare append section
         buffer = '  <AppendedData encoding="raw">'//lf; write (300) trim(buffer)
         ! write leading data underscore
         buffer = '_'; write (300) trim(buffer)
         bytes = size_of_real
         close (300)

      end if

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_open(mpi_comm_world, vtu, mpi_mode_wronly + mpi_mode_append, mpi_info_null, fh, ierror)
      call mpi_file_get_position(fh, disp_in_file, ierror)
      disp_init = disp_in_file

      !----write time stamp----!
      if (n .eq. 0) then
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         bytes = size_of_real
         call mpi_file_write(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_int
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_write(fh, t, nbytes, mpi_double_precision, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_real
      else
         disp_in_file = disp_in_file + size_of_int + size_of_real
      end if
      !end time stamp

!
      do i = 1, write_variables_av_w

         call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

         if (n .eq. 0) then
            bytes = temp_imaxe * size_of_real
            nbytes = 1
         else
            bytes = 0
            nbytes = 0
         end if

         call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_int

         call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, wdatatypex, 'native', mpi_info_null, ierror)
         call mpi_file_write_all(fh, wrarray_part1(:, i), iloopx * wpart1_end, mpi_double_precision, mpi_status_ignore, ierror)
         !end write variables---within loop
         disp_in_file = disp_in_file + temp_imaxe * size_of_real
         !end loop
      end do

      !                                 if (n.eq.0)print*,"location2",disp_in_file

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxn * size_of_real * temp_dims
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, wdatatypez, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, wrarray_part4, kmaxn_p * wpart4_end, mpi_double_precision, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxn * size_of_real * temp_dims)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = size_of_int * typ_countn_global_w !temp_imaxe*size_of_int*temp_node
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypey, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part2, typ_countn_w, mpi_integer, status, ierror)

      disp_in_file = disp_in_file + (size_of_int * typ_countn_global_w) !(temp_imaxe*size_of_int*temp_node)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypexx, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part5, iloopx * wpart1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeint, 'native', mpi_info_null, ierror)

      if (n .eq. 0) then
         bytes = temp_imaxe * size_of_int
         nbytes = 1
      else
         bytes = 0
         nbytes = 0
      end if

      call mpi_file_write_all(fh, bytes, nbytes, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + size_of_int

      call mpi_file_set_view(fh, disp_in_file, mpi_integer, wdatatypeyy, 'native', mpi_info_null, ierror)

      call mpi_file_write_all(fh, wiarray_part3, iloopx * wpart1_end, mpi_integer, mpi_status_ignore, ierror)

      disp_in_file = disp_in_file + (temp_imaxe * size_of_int)

      call mpi_file_close(fh, ierror)
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then
         open (300, file=filex, access='stream', position='append')
         lf = char(10)
         buffer = lf//'  </AppendedData>'//lf; write (300) trim(buffer)
         buffer = '</VTKFile>'//lf; write (300) trim(buffer)
         close (300)
      end if

      deallocate (vtu)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine parallel_vtk_combine_wall_av

   subroutine checkpointv2(n)
!> @brief
!> this subroutine is writing the checkpointing files
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella
      real, allocatable, dimension(:) :: valuesa, valuess
      real, allocatable, dimension(:, :) :: xbin
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, nres
      character(len=20) :: proc, restfile, proc3
      real, allocatable, dimension(:) :: igint, tgint
      kmaxe = xmpielrank(n)

      icpuid = n
      restfile = 'restart2.dat'
      if (n .eq. 0) then
         open (1086, file=restfile, form='unformatted', status='replace', action='write')
         if ((rungekutta .ge. 5) .and. (rungekutta .lt. 11)) then
            write (1086) it, zero
            nres = nof_variables + turbulenceequations
            do i = 1, nres
               write (1086) initialres(i)
            end do

         else
            write (1086) it, t

            if (initcond .eq. 95) then
               write (1086) taylor
            end if

         end if
      end if

      kmaxe = xmpielrank(n)

      dumg = kmaxe

      call mpi_barrier(mpi_comm_world, ierror) !not needed

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

!     call mpi_barrier(mpi_comm_world,ierror)
      deallocate (icell)

      if (n .eq. 0) then
         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe, nof_variables + turbulenceequations + passivescalar))
         valuesa = zero
      end if

      allocate (valuess(imaxp)); valuess = zero

      if (turbulence .eq. 1) then
         do jj = 1, nof_variables + turbulenceequations + passivescalar
            do i = 1, kmaxe
               if (jj .gt. nof_variables) then

                  valuess(i) = u_ct_val(i, 1, jj - nof_variables)
               else
                  valuess(i) = u_c_val(i, 1, jj)
               end if
            end do
            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)
            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i), jj) = valuesa(i)
                  end if
               end do
            end if

         end do
      else
         do jj = 1, nof_variables
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, jj)
            end do
            call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

            if (n .eq. 0) then
               do i = 1, imaxp * isize
                  if (icella(i) .gt. 0) then
                     xbin(icella(i), jj) = valuesa(i)
                  end if
               end do
            end if

         end do

      end if

!   call mpi_barrier(mpi_comm_world,ierror)

      if (n .eq. 0) then

         do i = 1, imaxe
            write (1086) xbin(i, 1:nof_variables + turbulenceequations + passivescalar)
         end do

         deallocate (xbin, icella, valuesa)
         close (1086)
      end if

      deallocate (valuess)

   end subroutine checkpointv2

   subroutine checkpoint2d(n)
!> @brief
!> this subroutine uses mpi-io for writing the checkpointing files for 2d
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella, dispt
      real, allocatable, dimension(:) :: valuesa, valuess, array2
      real, allocatable, dimension(:, :) :: xbin
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, fh, size_of_real, size_of_int, dip, n_end, datatype
      character(len=20) :: proc, restfile, proc3
      real, allocatable, dimension(:) :: igint, tgint, array
      real :: in1
      logical :: here1
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp, disp_init
      disp_in_file = 0
      tmp = 0
      disp_init = 0
      kmaxe = xmpielrank(n)

      size_of_int = 4
      size_of_real = 8
      icpuid = n
      call mpi_barrier(mpi_comm_world, ierror)

      if (dg .eq. 1) then
         allocate (dispt(kmaxe), array2(kmaxe * (nof_variables + turbulenceequations + passivescalar) * (idegfree + 1)))
      else
         !i allocate in memory the pattern of access of data in terms of displacement, and in terms of blocklength, and finaly an array with this processor data
         allocate (dispt(kmaxe), array2(kmaxe * (nof_variables + turbulenceequations + passivescalar)))
      end if

      if (dg .eq. 1) then
         do i = 1, kmaxe
            dispt(i) = int((mesh_file_id(xgo(i)) - 1) * ((nof_variables + turbulenceequations + passivescalar) * (idegfree + 1)))
         end do

         n_end = (nof_variables + turbulenceequations + passivescalar) * (idegfree + 1)

      else

         do i = 1, kmaxe
            dispt(i) = int((mesh_file_id(xgo(i)) - 1) * (nof_variables + turbulenceequations + passivescalar))
         end do

         n_end = nof_variables + turbulenceequations + passivescalar

      end if

      if (dg .eq. 1) then
         if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
            k = 1
            do i = 1, kmaxe
               array2(k:k + nof_variables - 1) = u_c_val(i, 1, 1:nof_variables)
               k = k + nof_variables
               array2(k:k + turbulenceequations + passivescalar - 1) = u_ct_val(i, 1, 1:turbulenceequations + passivescalar)
               k = k + turbulenceequations + passivescalar
            end do
         else
            k = 1
            do i = 1, kmaxe
               do j = 1, nof_variables
                  array2(k:k + idegfree) = u_c_valdg(i, 1, j, 1:idegfree + 1)

                  k = k + (idegfree + 1)
               end do
            end do
         end if

      else

         if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
            k = 1
            do i = 1, kmaxe
               array2(k:k + nof_variables - 1) = u_c_val(i, 1, 1:nof_variables)
               k = k + nof_variables
               array2(k:k + turbulenceequations + passivescalar - 1) = u_ct_val(i, 1, 1:turbulenceequations + passivescalar)
               k = k + turbulenceequations + passivescalar
            end do
         else
            k = 1
            do i = 1, kmaxe
               array2(k:k + nof_variables - 1) = u_c_val(i, 1, 1:nof_variables)
               k = k + nof_variables
            end do
         end if

      end if
      restfile = 'RESTART.dat'
      if (n .eq. 0) then
         !inquire (file=restfile,exist=here1)
         !if (heress) then
         inquire (file=restfile, exist=here1)

         call mpi_file_delete(restfile, mpi_info_null, ierror)

         !end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)

      !create type first of indexed block
      call mpi_type_create_indexed_block(kmaxe, n_end, dispt, mpi_double_precision, datatype, ierror)
      call mpi_type_commit(datatype, ierror)

      allocate (array(1:nof_variables + turbulenceequations + passivescalar))

      call mpi_file_open(mpi_comm_world, restfile, mpi_mode_wronly + mpi_mode_create, mpi_info_null, fh, ierror)

      if (n .eq. 0) then

         if ((rungekutta .ge. 5) .and. (rungekutta .lt. 11)) then
            call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
            call mpi_file_write(fh, it, 1, mpi_integer, mpi_status_ignore, ierror)
            disp_in_file = disp_in_file + size_of_int !1
            call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
            call mpi_file_write(fh, initialres(1:nof_variables + turbulenceequations), nof_variables + turbulenceequations, &
               & mpi_double_precision, mpi_status_ignore, ierror)
            disp_in_file = disp_in_file + size_of_real * (nof_variables + turbulenceequations) !3
         else
            call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
            call mpi_file_write(fh, it, 1, mpi_integer, mpi_status_ignore, ierror)
            disp_in_file = disp_in_file + size_of_int !4

            call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
            call mpi_file_write(fh, t, 1, mpi_double_precision, mpi_status_ignore, ierror)
            disp_in_file = disp_in_file + size_of_real !5
            if (initcond .eq. 95) then
               call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
               call mpi_file_write(fh, taylor, 1, mpi_double_precision, mpi_status_ignore, ierror)
               disp_in_file = disp_in_file + size_of_real !6
            end if
         end if
      else
         if ((rungekutta .ge. 5) .and. (rungekutta .lt. 11)) then
            disp_in_file = disp_in_file + size_of_int
            disp_in_file = disp_in_file + size_of_real * (nof_variables + turbulenceequations)
         else
            disp_in_file = disp_in_file + size_of_int
            disp_in_file = disp_in_file + size_of_real
            if (initcond .eq. 95) then
               disp_in_file = disp_in_file + size_of_real
            end if
         end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatype, 'native', mpi_info_null, ierror)
      call mpi_file_write_all(fh, array2, kmaxe * n_end, mpi_double_precision, mpi_status_ignore, ierror)
      call mpi_file_close(fh, ierror)
      call mpi_type_free(datatype, ierror)
      deallocate (array, dispt, array2)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine checkpoint2d

   subroutine checkpointav(n)
      implicit none
      integer, intent(in) :: n
      call checkpoint3d_state(n, .false., .true.)
   end subroutine checkpointav

   subroutine rest_read(n)
!> @brief
!> this subroutine uses mpi-io for reading the checkpointing files
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella, dispt
      real, allocatable, dimension(:) :: valuesa, valuess, array2
      real, allocatable, dimension(:) :: rg, arg
      character(len=20) :: proc, restfile, proc3
      integer :: prev_turbequation, initial, iii, i, k, j, jx, qqp, inc, kmaxe, jkn, ki, iterr, jx2, fh, size_of_real, &
         & size_of_int, dip, n_end, datatype
      real, allocatable, dimension(:) :: igint, tgint, array
      integer(kind=mpi_offset_kind) :: disp_in_file, tmp
      logical :: here
      ! 2D keeps its existing reader. MPI calls in 3D remain on the OpenMP master.
      if (dimensiona == 3) then
!$omp master
         call checkpoint3d_state(n, .true., .false.)
         if (averaging == 1) then
            if (average_restart == 1) then
               call checkpoint3d_state(n, .true., .true.)
            else
               u_c_rms = zero
               u_c_val(:, ind1, :) = zero
               if (allocated(u_ct_val)) u_ct_val(:, ind1, :) = zero
            end if
         end if
!$omp end master
         return
      end if
      disp_in_file = 0
      tmp = 0

      kmaxe = xmpielrank(n)

      prev_turbequation = 0
      if (prev_turbmodel .eq. 1) then
         prev_turbequation = 1
      end if
      if (prev_turbmodel .eq. 2) then
         prev_turbequation = 2
      end if

      size_of_int = 4
      size_of_real = 8

!$omp master
      if (dg .eq. 1) then
         allocate (dispt(kmaxe), array2(kmaxe * (nof_variables + prev_turbequation + passivescalar) * (idegfree + 1)))
      else
         allocate (dispt(kmaxe), array2(kmaxe * (nof_variables + prev_turbequation + passivescalar)))
      end if

      if (dg .eq. 1) then
         do i = 1, kmaxe
            dispt(i) = int((mesh_file_id(xgo(i)) - 1) * ((nof_variables + turbulenceequations + passivescalar) * (idegfree + 1)))
         end do
         n_end = (nof_variables + turbulenceequations + passivescalar) * (idegfree + 1)

      else

         do i = 1, kmaxe
            dispt(i) = int((mesh_file_id(xgo(i)) - 1) * (nof_variables + prev_turbequation + passivescalar))
         end do

         n_end = nof_variables + prev_turbequation + lamps

      end if

      call mpi_type_create_indexed_block(kmaxe, n_end, dispt, mpi_double_precision, datatype, ierror)
      call mpi_type_commit(datatype, ierror)

      restfile = 'RESTART.dat'

      call mpi_file_open(mpi_comm_world, restfile, mpi_mode_rdonly, mpi_info_null, fh, ierror)

      if (ires_unsteady .eq. 0) then
!            if ((rungekutta .ge. 5).and.(rungekutta .lt. 11)) then
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_read(fh, it, 1, mpi_integer, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_int !1
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_read(fh, initialres(1:nof_variables + prev_turbequation), nof_variables + prev_turbequation, &
            & mpi_double_precision, mpi_status_ignore, ierror)
         disp_in_file = disp_in_file + size_of_real * (nof_variables + prev_turbequation) !3
         if (realgas .eq. 1) then
            initialres(:) = zero
         end if
      else
         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_read(fh, it, 1, mpi_integer, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_int !4

         call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
         call mpi_file_read(fh, t, 1, mpi_double_precision, mpi_status_ignore, ierror)

         disp_in_file = disp_in_file + size_of_real !5
         if (initcond .eq. 95) then
            call mpi_file_seek(fh, disp_in_file, mpi_seek_set, ierror)
            call mpi_file_read(fh, taylor, 1, mpi_double_precision, mpi_status_ignore, ierror)
            disp_in_file = disp_in_file + size_of_real !6
         end if
      end if

      call mpi_barrier(mpi_comm_world, ierror)
      call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatype, 'native', mpi_info_null, ierror)
      call mpi_file_read_all(fh, array2, kmaxe * n_end, mpi_double_precision, mpi_status_ignore, ierror)
      call mpi_file_close(fh, ierror)
      call mpi_type_free(datatype, ierror)

      if (dg .eq. 1) then

         if ((prev_turbmodel .gt. 0) .or. (lamps .gt. 0)) then

            k = 1
            do i = 1, kmaxe
               u_c_val(i, 1, 1:nof_variables) = array2(k:k + nof_variables - 1)
               k = k + nof_variables
               if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
                  u_ct_val(i, 1, 1:turbulenceequations + passivescalar) = array2(k:k + prev_turbequation + lamps - 1)
               end if
               k = k + prev_turbmodel + lamps

            end do
         else
            k = 1
            do i = 1, kmaxe
               do j = 1, nof_variables

                  u_c_valdg(i, 1, j, 1:idegfree + 1) = array2(k:k + idegfree)

                  k = k + (idegfree + 1)
               end do

               if (turbulence .eq. 1) then
                  if (turbulencemodel .eq. 1) then
                     u_ct_val(i, 1, 1) = visc * turbinit
                  else
                     u_ct_Val(i, 1, 1) = 1.5 * (i_turb_inlet * ufreestream)**2
                     u_ct_val(i, 1, 2) = (1.00 / sqrt(sqrt(c_mu_inlet))) * sqrt(u_ct_val(ki, 1, 1)) &
                        & / l_turb_inlet * rg(1)
                  end if
               end if
               k = k + prev_turbmodel + lamps

            end do
         end if

      else
         if ((prev_turbmodel .gt. 0) .or. (lamps .gt. 0)) then

            k = 1
            do i = 1, kmaxe
               u_c_val(i, 1, 1:nof_variables) = array2(k:k + nof_variables - 1)
               k = k + nof_variables
               if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
                  u_ct_val(i, 1, 1:turbulenceequations + passivescalar) = array2(k:k + prev_turbequation + lamps - 1)
               end if
               k = k + prev_turbmodel + lamps

            end do
         else
            k = 1
            do i = 1, kmaxe
               u_c_val(i, 1, 1:nof_variables) = array2(k:k + nof_variables - 1)
               k = k + nof_variables
               if (turbulence .eq. 1) then
                  if (turbulencemodel .eq. 1) then
                     u_ct_val(i, 1, 1) = visc * turbinit
                  else
                     u_ct_val(i, 1, 1) = 1.5 * (i_turb_inlet * ufreestream)**2
                     u_ct_val(i, 1, 2) = (1.00 / sqrt(sqrt(c_mu_inlet))) * sqrt(u_ct_val(ki, 1, 1)) &
                        & / l_turb_inlet * rg(1)
                  end if
               end if
               k = k + prev_turbmodel + lamps

            end do
         end if

      end if

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (dispt, array2)

      if (averaging .eq. 1) then

         if (average_restart .eq. 1) then

            disp_in_file = 0
            allocate (dispt(kmaxe), array2(kmaxe * (nof_variables + prev_turbequation + passivescalar + 6 + passivescalar)))
            do i = 1, kmaxe
               dispt(i) = int((mesh_file_id(xgo(i)) - 1) * (nof_variables + prev_turbequation + passivescalar + 6 + passivescalar))
            end do

            restfile = 'RESTARTAV.dat'
            n_end = nof_variables + prev_turbequation + passivescalar + 6 + passivescalar

            call mpi_type_create_indexed_block(kmaxe, n_end, dispt, mpi_double_precision, datatype, ierror)
            call mpi_type_commit(datatype, ierror)
            call mpi_file_open(mpi_comm_world, restfile, mpi_mode_rdonly, mpi_info_null, fh, ierror)
            call mpi_file_set_view(fh, disp_in_file, mpi_double_precision, datatype, 'native', mpi_info_null, ierror)
            call mpi_file_read_all(fh, array2, kmaxe * n_end, mpi_double_precision, mpi_status_ignore, ierror)
            call mpi_file_close(fh, ierror)
            call mpi_type_free(datatype, ierror)

            if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
               k = 1
               do i = 1, kmaxe
                  u_c_val(i, ind1, 1:nof_variables) = array2(k:k + nof_variables - 1)
                  k = k + nof_variables
                  u_ct_val(i, ind1, 1:turbulenceequations + passivescalar) = array2(k:k + turbulenceequations + passivescalar - 1)
                  k = k + turbulenceequations + passivescalar
                  u_c_rms(i, 1:6 + passivescalar) = array2(k:k + 6 + passivescalar - 1)
                  k = k + 6 + passivescalar
               end do
            else
               k = 1
               do i = 1, kmaxe
                  u_c_val(i, ind1, 1:nof_variables) = array2(k:k + nof_variables - 1)

                  k = k + nof_variables
                  u_c_rms(i, 1:6 + passivescalar) = array2(k:k + 6 + passivescalar - 1)

                  k = k + 6 + passivescalar
               end do
            end if

            call mpi_barrier(mpi_comm_world, ierror)
            deallocate (dispt, array2)

         else
            do i = 1, kmaxe
               u_c_rms(i, :) = zero
               u_c_val(i, ind1, :) = zero
               if ((passivescalar .gt. 0) .or. (turbulence .eq. 1)) then
                  u_ct_val(i, ind1, :) = zero
               end if
            end do

         end if

      end if
!$omp end master

   end subroutine rest_read

   subroutine checkpointav2d(n)
!> @brief
!> this subroutine writes the average checkpointing files in 2d
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella
      real, allocatable, dimension(:) :: valuesa, valuess
      real, allocatable, dimension(:, :) :: xbin
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj
      character(len=20) :: proc, restfile, proc3
      real, allocatable, dimension(:) :: igint, tgint
      kmaxe = xmpielrank(n)

      icpuid = n
      restfile = 'RESTARTAV.dat'
      if (n .eq. 0) then
         open (1086, file=restfile, form='unformatted', status='replace', action='write')

      end if

      kmaxe = xmpielrank(n)

      dumg = kmaxe
      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (icell)

      if (n .eq. 0) then
         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe, (4 + turbulenceequations + passivescalar + 3 + passivescalar)))
         valuesa = 0.0

      end if
      allocate (valuess(imaxp))
      valuess = 0.0

      do jj = 1, 4 + turbulenceequations + passivescalar + 3 + passivescalar
         do i = 1, kmaxe

            if (jj .le. 4 + turbulenceequations + passivescalar) then
               if (jj .le. 4) then
                  valuess(i) = u_c_val(i, 5, jj)

               else

                  valuess(i) = u_ct_val(-i, 5, jj - turbulenceequations + passivescalar)

               end if
            end if
            if (jj .gt. 4 + turbulenceequations + passivescalar) then

               valuess(i) = u_c_rms(i, jj - (4 + turbulenceequations + passivescalar))

            end if

         end do

         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i), jj) = valuesa(i)
               end if
            end do
         end if

      end do
      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then

         do i = 1, imaxe
            write (1086) i
            write (1086) xbin(xmpi_re(i), 1:nof_variables + turbulenceequations + passivescalar + 3 + passivescalar)
         end do

         deallocate (xbin, icella, valuesa)

         close (1086)
      end if

      deallocate (valuess)

   end subroutine checkpointav2d

   subroutine probing
!> @brief
!> this subroutine writes the primitve variables at the probe positions
      implicit none
      integer :: inv
      character(len=120) :: prob, probfile, proc3
      logical :: heres
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      if (nof_variables .gt. 1) then

         if (nprobes .gt. 0) then

            do inv = 1, nprobes
               if (probei(n, inv) .ne. 0) then
                  write (prob, fmt='(i10)') inv
                  probfile = 'probe.'//trim(adjustl(prob))

                  inquire (file=probfile, exist=heres)
                  if (heres .eqv. .true.) then
                     open (3000 + n, file=probfile, form='formatted', status='old', action='write', position='append')

                  else
                     open (3000 + n, file=probfile, form='formatted', status='new', action='write')

                  end if
                  if (passivescalar .eq. 0) then
                     leftv(1:nof_variables) = u_c_val(probei(n, inv), 1, 1:nof_variables)
                     call cons2prim(n, leftv, mp_pinfl, gammal)
                     write (3000 + n, '(1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') t, leftv(1), leftv(2), leftv(3), &
                        & leftv(4), leftv(5)
                  else
                     leftv(1:nof_variables) = u_c_val(probei(n, inv), 1, 1:nof_variables)
                     call cons2prim(n, leftv, mp_pinfl, gammal)
                     write (3000 + n, '(1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') t, leftv(1), leftv(2), &
                        & leftv(3), leftv(4), leftv(5) &
                        & , u_ct_val(probei(n, inv), 1, 1) / u_c_val(probei(n, inv), 1, 1)

                  end if
                  close (3000 + n)

               end if
            end do
         end if
      end if

   end subroutine probing

   subroutine probing2d
!> @brief
!> this subroutine writes the primitve variables at the probe positions in 2d
      implicit none
      integer :: inv
      character(len=120) :: prob, probfile, proc3
      logical :: heres
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      if (nof_variables .gt. 1) then

         if (nprobes .gt. 0) then

            do inv = 1, nprobes
               if (probei(n, inv) .ne. 0) then
                  write (prob, fmt='(i10)') inv
                  probfile = 'probe.'//trim(adjustl(prob))

                  inquire (file=probfile, exist=heres)
                  if (heres .eqv. .true.) then
                     open (3000 + n, file=probfile, form='formatted', status='old', action='write', position='append')

                  else
                     open (3000 + n, file=probfile, form='formatted', status='new', action='write')

                  end if
                  if (passivescalar .eq. 0) then
                     write (3000 + n, '(1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') t, u_c_val(probei(n, inv), 1, 1), &
                        & u_c_val(probei(n, inv), 1, 2) / u_c_val(probei(n, inv), 1, 1), &
                        & u_c_val(probei(n, inv), 1, 3) / u_c_val(probei(n, inv), 1, 1)
                  else
                     write (3000 + n, '(1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') t, u_c_val(probei(n, inv), 1, 1), &
                        & u_c_val(probei(n, inv), 1, 2) / u_c_val(probei(n, inv), 1, 1), &
                        & u_c_val(probei(n, inv), 1, 3) / u_c_val(probei(n, inv), 1, 1) &
                        & , u_ct_val(probei(n, inv), 1, 1) / u_c_val(probei(n, inv), 1, 1)

                  end if
                  close (3000 + n)

               end if
            end do
         end if
      end if

   end subroutine probing2d

   subroutine computeforce(n)
!> @brief
!> this subroutine computes the forces on the wall
      implicit none
      integer, intent(in) :: n
      integer :: i, k, j, kmaxe, gqi_points, nnd
      integer :: mysurface
      character(len=12) :: proc, restfile, proc3
      real :: drag, lift, cd, cl, rx, px, ex, surface_temp, rtemp, fx, fy, fz, mx, my, mz
      real :: forcexfr, ssx, cdf, liftf, dragf, frictionf, tauyx, tauzx, tauzy, ssy, ssz, cf, tauxx, tauyy, tauzz
      real :: ux, uy, uz, vx, vy, vz, wx, wy, wz, angle1, angle2, nx, ny, nz
      real, dimension(3) :: ci, co
      logical :: heref
      integer :: im
      real :: tsolr, tsolu, tsole, tsolv, tsolw, tsolp, ssp
      real :: mp_pinfl, gammal
      real :: mp_pinfr, gammar
      real :: fxr, fyr, fzr, mome_xcc, mome_ycc, mome_zcc

!$omp master

      forcex = zero; forcey = zero; forcez = zero; forcexfr = zero
      cd = zero
      cl = zero
      ci(:) = zero
      co(:) = zero
      fx = zero
      fy = zero
      fz = zero
      mx = zero
      my = zero
      mz = zero
      momenty = zero
      momentz = zero
      momentx = zero
      !$omp end master
!$omp barrier

      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do private(mp_pinfl, mp_pinfr, gammal, gammar, mysurface, j, k, im, nnd, &
!$omp& gqi_points, angle1, angle2, nx, ny, nz, ssx, ssy, ssz, ssp, surface_temp, ux, uy, uz, vx, vy, vz, wx, wy, wz, px, &
!$omp& tauxx, tauyy, tauzz, tauyx, tauzx, tauzy, fxr, fyr, fzr, mome_xcc, mome_ycc, mome_zcc) reduction(+:forcex, forcey, &
!$omp& forcez, momentx, momenty, momentz) map(always, tofrom: forcex, forcey, forcez, momentx, momenty, &
!$omp& momentz) map(alloc: ibound_icode, ielem_faceanglex, ielem_faceangley, ielem_ggs, ielem_ibounds, &
!$omp& ielem_ifca) map(alloc: ielem_interior, ielem_surf, ielem_types_faces, ielem_xxc, ielem_yyc, ielem_zzc, &
!$omp& origin) map(alloc: rec_grads, rec_mrf, rec_uleft, rec_uleft_dg, rec_uleftv, weights_q, weights_t) firstprivate(dg, &
!$omp& itestcase, mrf, nof_variables, pres, qp_quad, qp_triangle, zero) firstprivate(kmaxe, &
!$omp& n) private(i) map(alloc: gamma_in, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rg_hzero, rg_molm, &
!$omp& rgs_ab) map(alloc: rgs_bb, rgs_cb)
#else
!$omp do reduction(+:forcex, forcey, forcez, momentx, momenty, momentz) &
!$omp& private(mome_xcc, ssz, angle1, angle2, fxr, fyr, fzr, gammal, gammar, gqi_points, i) &
!$omp& private(im, j, k, mome_ycc, mome_zcc, mp_pinfl, mp_pinfr, mysurface, nnd, nx, ny, nz, px) &
!$omp& private(ssp, ssx, ssy, surface_temp, tauxx, tauyx, tauyy, tauzx, tauzy, tauzz, ux, uy, uz) &
!$omp& private(vx, vy, vz, wx, wy, wz)
#endif
      do i = 1, kmaxe
         block
            real, dimension(1:3, 1:3) :: vortet1
            real, dimension(1:gpu_max_nvar) :: leftv
            real, dimension(1:gpu_max_nvar) :: rightv
            real, dimension(1:gpu_max_qp_face) :: weights_temp
            real, dimension(1:4) :: viscl, laml

            if (ielem_interior(i) .eq. 1) then
               if (mrf .eq. 1) then
                  mysurface = rec_mrf(i)
               else
                  mysurface = 1
               end if
               if (mysurface .eq. 1) then
                  do j = 1, ielem_ifca(i)
                     if (ielem_ibounds(i, j) .gt. 0) then
                        if ((ibound_icode(ielem_ibounds(i, j)) .eq. 4)) then
                           angle1 = ielem_faceanglex(i, j)
                           angle2 = ielem_faceangley(i, j)
                           nx = (cos(angle1) * sin(angle2))
                           ny = (sin(angle1) * sin(angle2))
                           nz = (cos(angle2))

                           ssx = zero; ssp = zero; ssy = zero; ssz = zero

                           select case (ielem_types_faces(i, j))
                           case (5)
                              gqi_points = qp_quad
                              weights_temp(1:gqi_points) = weights_q(1:gqi_points)
                              surface_temp = ielem_surf(i, j)

                           case (6)
                              gqi_points = qp_triangle
                              weights_temp(1:gqi_points) = weights_t(1:gqi_points)
                              surface_temp = ielem_surf(i, j)

                           end select

                           do im = 1, gqi_points

                              if (itestcase .eq. 4) then
                                 if (ielem_ggs(i) .eq. 1) then

                                    vortet1(1:3, 1:3) = rec_grads(i, 1:3, 1:3)
                                    ux = vortet1(1, 1); uy = vortet1(1, 2); uz = vortet1(1, 3)
                                    vx = vortet1(2, 1); vy = vortet1(2, 2); vz = vortet1(2, 3)
                                    wx = vortet1(3, 1); wy = vortet1(3, 2); wz = vortet1(3, 3)

                                 else

                                    vortet1(1, 1:3) = rec_uleftv(i, 1:3, 2, j, im)
                                    vortet1(2, 1:3) = rec_uleftv(i, 1:3, 3, j, im)
                                    vortet1(3, 1:3) = rec_uleftv(i, 1:3, 4, j, im)
                                    ux = vortet1(1, 1); uy = vortet1(1, 2); uz = vortet1(1, 3)
                                    vx = vortet1(2, 1); vy = vortet1(2, 2); vz = vortet1(2, 3)
                                    wx = vortet1(3, 1); wy = vortet1(3, 2); wz = vortet1(3, 3)

                                 end if
                              end if

                              if (dg .eq. 1) then
                                 leftv(1:nof_variables) = rec_uleft_dg(i, 1:nof_variables, j, im)
                                 rightv(1:nof_variables) = rec_uleft_dg(i, 1:nof_variables, j, im)

                              else
                                 leftv(1:nof_variables) = rec_uleft(i, :, j, im)
                                 rightv(1:nof_variables) = rec_uleft(i, :, j, im)
                              end if

                              call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)

                              px = leftv(5)
                              ssp = ssp + (px * weights_temp(im))
                              if (itestcase .eq. 4) then
                                 if (dg .eq. 1) then
                                    leftv(1:nof_variables) = rec_uleft_dg(i, 1:nof_variables, j, im)
                                    rightv(1:nof_variables) = rec_uleft_dg(i, 1:nof_variables, j, im)

                                 else
                                    leftv(1:nof_variables) = rec_uleft(i, :, j, im)
                                    rightv(1:nof_variables) = rec_uleft(i, :, j, im)
                                 end if
                                 call get_visc_conduct(n, leftv, rightv, viscl, laml)
                                 if (laminar_isothermal_wall()) &
                                    & call sst_wall_transport(n, u_c_val(i,1,1:nof_variables), viscl(1), laml(1))


                                 tauxx = (4.00 / 3.00) * ux - (2.00 / 3.00) * vy - (2.00 / 3.00) * wz
                                 tauyy = (4.00 / 3.00) * vy - (2.00 / 3.00) * ux - (2.00 / 3.00) * wz
                                 tauzz = (4.00 / 3.00) * wz - (2.00 / 3.00) * ux - (2.00 / 3.00) * vy
                                 tauyx = (uy + vx)
                                 tauzx = (wx + uz)
                                 tauzy = (vz + wy)
                                 ssx = ssx - ((viscl(1) * ((nx * tauxx) + (ny * tauyx) + (nz * tauzx))) * weights_temp(im))
                                 ssy = ssy - ((viscl(1) * ((nx * tauyx) + (ny * tauyy) + (nz * tauzy))) * weights_temp(im))
                                 ssz = ssz - ((viscl(1) * ((nx * tauzx) + (ny * tauzy) + (nz * tauzz))) * weights_temp(im))
                              end if
                           end do

                           ssp = ssp - pres

                           forcex = forcex + (((ssp) * (surface_temp) * nx)) + ((ssx) * surface_temp)
                           forcey = forcey + (((ssp) * (surface_temp) * ny)) + ((ssy) * surface_temp)
                           forcez = forcez + (((ssp) * (surface_temp) * nz)) + ((ssz) * surface_temp)

                           fxr = (((ssp) * (surface_temp) * nx)) + ((ssx) * surface_temp)
                           fyr = (((ssp) * (surface_temp) * ny)) + ((ssy) * surface_temp)
                           fzr = (((ssp) * (surface_temp) * nz)) + ((ssz) * surface_temp)

                           mome_xcc = ielem_xxc(i) - origin(1)
                           mome_ycc = ielem_yyc(i) - origin(2)
                           mome_zcc = ielem_zzc(i) - origin(3)

                           momentx = momentx + (fzr * mome_ycc) - (fyr * mome_zcc)
                           momenty = momenty + (fxr * mome_zcc) - (fzr * mome_xcc)
                           momentz = momentz + (fyr * mome_xcc) - (fxr * mome_ycc)

                        end if
                     end if
                  end do
               end if !mysurface
            end if

         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp master
      forcex = forcex * vectorx
      forcey = forcey * vectory
      forcez = forcez * vectorz
      if (rframe .eq. 0) then
         rtemp = ((aoa / 180.00) * pi)
         liftf = (forcez * cos(rtemp)) + (forcey * cos(rtemp)) - (forcex * sin(rtemp))
         dragf = (forcex * cos(rtemp)) + (forcey * sin(rtemp)) + (forcez * sin(rtemp))
         cl = (2.00 * liftf) / ((rres) * (ufreestream**2))
         cd = (2.00 * dragf) / ((rres) * (ufreestream**2))

         co(1) = cl
         co(2) = cd
         call mpi_allreduce(co(1:2), ci(1:2), 2, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         cl = ci(1)
         cd = ci(2)
         co(1) = momentx
         co(2) = momenty
         co(3) = momentz
         call mpi_allreduce(co(1:3), ci(1:3), 3, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         mx = ci(1)
         my = ci(2)
         mz = ci(3)

      else
         co(1) = forcex
         co(2) = forcey
         co(3) = forcez
         call mpi_allreduce(co(1:3), ci(1:3), 3, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         fx = ci(1)
         fy = ci(2)
         fz = ci(3)
         co(1) = momentx
         co(2) = momenty
         co(3) = momentz
         call mpi_allreduce(co(1:3), ci(1:3), 3, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         mx = ci(1)
         my = ci(2)
         mz = ci(3)
      end if
      if (n .eq. 0) then
         inquire (file='FORCE.dat', exist=heref)
         if (heref) then
            open (50 + n, file='FORCE.dat', form='formatted', status='old', action='write', position='append')
         else
            open (50 + n, file='FORCE.dat', form='formatted', status='new', action='write')
         end if
         inquire (file='MOMENT.dat', exist=heref)
         if (heref) then
            open (500 + n, file='MOMENT.dat', form='formatted', status='old', action='write', position='append')
         else
            open (500 + n, file='MOMENT.dat', form='formatted', status='new', action='write')
         end if
         if (rframe .eq. 0) then
            write (50 + n, '(i14,1x,e14.7,1x,e14.7,1x,e14.7)') it, t, cl, cd
            write (500 + n, '(i14,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') it, t, mx, my, mz
         else
            write (50 + n, '(i14,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') it, t, fx, fy, fz
            write (500 + n, '(i14,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') it, t, mx, my, mz
         end if
         close (50 + n)
         close (500 + n)
      end if

!$omp end master
!$omp barrier

   end subroutine computeforce

   subroutine computeforce_axisymmetric(n)
      ! Full body of revolution; transverse ring forces cancel by symmetry.
      implicit none
      integer,intent(in) :: n
      integer :: i,f,j,bc,ierr,unit
      real :: axial_sum,heat_sum,area_sum,totals(3),global_totals(3),cd,area,weight
      real :: mu,ktr,kve,gm,pinf
      real :: txx,txr,trr,ttt,nx,ny,qheat
      axial_sum=0.0; heat_sum=0.0; area_sum=0.0
#ifdef xpu
!$omp target teams distribute parallel do private(f,j,bc,mu,ktr,kve,gm,pinf,txx,txr,trr,ttt,nx,ny,qheat,area,weight) &
!$omp& firstprivate(n) reduction(+:axial_sum,heat_sum,area_sum) &
!$omp& map(tofrom: axial_sum,heat_sum,area_sum) &
!$omp& map(alloc: axis_face_radius,ielem_ibounds,ibound_icode,ielem_ifca,ielem_surf,ielem_faceanglex,ielem_faceangley, &
!$omp& rec_uleft,rec_uleftv,weights_l,xmpielrank,rg_molm,rg_hzero,rg_thetag,rgs_ab,rgs_bb,rgs_cb) &
!$omp& map(alloc: u_c_val)
#else
!$omp do reduction(+:forcex,axis_heat_load,axis_wall_area) &
!$omp& private(i,f,j,bc,mu,ktr,kve,gm,pinf,txx,txr,trr,ttt,nx,ny,qheat,area,weight)
#endif
      do i=1,xmpielrank(n)
         block
            real, dimension(1:gpu_max_nvar) :: q, prim
            real, dimension(1:gpu_max_nvar, 1:2) :: g

         do f=1,ielem_ifca(i)
            bc=0
            if(ielem_ibounds(i,f)>0) bc=ibound_icode(ielem_ibounds(i,f))
            if(bc/=4) cycle
            nx=ielem_faceanglex(i,f); ny=ielem_faceangley(i,f)
            do j=1,qp_line_n
               area=2.0*acos(-1.0)*axis_face_radius(i,f,j)*ielem_surf(i,f)*weights_l(j)
               q=0.0; q(1:nof_variables)=rec_uleft(i,1:nof_variables,f,j)
               prim=q; call cons2prim(n,prim(1:nof_variables),pinf,gm)
               txx=0.0;txr=0.0;qheat=0.0
               if(itestcase==4) then
                  g=0.0
                  do bc=1,nof_variables-1
                     g(bc,:)=rec_uleftv(i,1:2,bc,f,j)
                  end do
                  call molecular_transport(n,q(1:nof_variables),mu,ktr)
                  if(realgas==0.and.((turbulence==1.and.turbulencemodel==2).or.laminar_isothermal_wall())) &
                     call sst_wall_transport(n,u_c_val(i,1,1:nof_variables),mu,ktr)
                  ! A resolved stationary no-slip wall has zero v and eddy viscosity.
                  call axis_stress(mu,g(1,1),g(1,2),g(2,1),g(2,2),0.0,txx,txr,trr,ttt)
                  if(thermal==1) then
                     if(realgas==1) then
                        call realgas_wall_heat_transport(n,q(1:nof_variables),ktr,kve)
                        qheat=-ktr*(g(3,1)*nx+g(3,2)*ny)-kve*(g(4,1)*nx+g(4,2)*ny)
                     else
                        qheat=-ktr*(g(3,1)*nx+g(3,2)*ny)
                     end if
                  end if
               end if
#ifdef xpu
               axial_sum=axial_sum+area*((prim(4)-pres)*nx-txx*nx-txr*ny)
               heat_sum=heat_sum+area*qheat; area_sum=area_sum+area
#else
               forcex=forcex+area*((prim(4)-pres)*nx-txx*nx-txr*ny)
               axis_heat_load=axis_heat_load+area*qheat; axis_wall_area=axis_wall_area+area
#endif
            end do
         end do
         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
      forcex=axial_sum;axis_heat_load=heat_sum;axis_wall_area=area_sum
#else
!$omp end do
#endif
!$omp master
      totals=[forcex,axis_heat_load,axis_wall_area]
      call mpi_allreduce(totals,global_totals,3,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
      forcex=global_totals(1); forcey=0.0; forcez=0.0
      axis_heat_load=global_totals(2);axis_wall_area=global_totals(3)
      ! Retain FORCE.dat's existing convention: drag divided by dynamic pressure
      ! (an area); no reference area is inferred from the meridional mesh.
      cd=forcex/(0.5*rres*ufreestream**2)
      if(n==0) then
         open(newunit=unit,file='FORCE.dat',status='unknown',action='write',position='append')
         write(unit,'(I14,1X,ES16.8,1X,ES16.8,1X,ES16.8)') it,t,0.0,cd
         close(unit)
      end if
!$omp end master
!$omp barrier
   end subroutine computeforce_axisymmetric

   subroutine computeforce2d(n)
!> @brief
!> this subroutine computes the forces on the wall in 2d
      implicit none
      integer, intent(in) :: n
      integer :: i, k, j, kmaxe, gqi_points, nnd
      character(len=12) :: proc, restfile, proc3
      real :: drag, lift, cd, cl, rx, px, ex, surface_temp, rtemp
      real :: forcexfr, ssx, cdf, liftf, dragf, frictionf, tauyx, tauzx, tauzy, ssy, ssz, cf, tauxx, tauyy, tauzz
      real :: ux, uy, uz, vx, vy, vz, wx, wy, wz, nx, ny, angle1, angle2
      real, dimension(2) :: ci, co
      logical :: heref
      integer :: im
      real :: tsolr, tsolu, tsole, tsolv, tsolw, tsolp, ssp
      real :: mp_pinfl, gammal
      real :: mp_pinfr, gammar

      if(axisymmetric_enabled==1) then
!$omp master
         forcex=0.0;axis_heat_load=0.0;axis_wall_area=0.0
!$omp end master
!$omp barrier
         call computeforce_axisymmetric(n)
         return
      end if

!$omp master
      forcex = zero; forcey = zero; forcez = zero; forcexfr = zero
      cd = zero
      cl = zero
      ci(:) = zero
      co(:) = zero

      !$omp end master
!$omp barrier

      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do private(mp_pinfl, mp_pinfr, gammal, gammar, j, k, im, nnd, gqi_points, angle1, &
!$omp& angle2, nx, ny, ssx, ssy, ssz, ssp, surface_temp, ux, uy, uz, vx, vy, vz, wx, wy, wz, px, tauxx, tauyy, tauzz, &
!$omp& tauyx, tauzx, tauzy) reduction(+:forcex, forcey) map(always, tofrom: forcex, forcey) map(alloc: ibound_icode, &
!$omp& ielem_faceanglex, ielem_faceangley, ielem_ggs, ielem_ibounds, ielem_ifca) map(alloc: ielem_interior, ielem_surf, &
!$omp& rec_grads, rec_uleft, rec_uleftv, weights_l) firstprivate(itestcase, nof_variables, pres, qp_line, qp_line_n, &
!$omp& zero) firstprivate(kmaxe, n) private(i) map(alloc: gamma_in, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, &
!$omp& mp_tmid_in, rg_hzero, rg_molm, rgs_ab) map(alloc: rgs_bb, rgs_cb)
#else
!$omp do reduction(+:forcex, forcey) &
!$omp& private(surface_temp, angle1, angle2, gammal, gammar, gqi_points, i, im, j, k) &
!$omp& private(mp_pinfl, mp_pinfr, nnd, nx, ny, px, ssp, ssx, ssy, ssz, tauxx, tauyx) &
!$omp& private(tauyy, tauzx, tauzy, tauzz, ux, uy, uz, vx, vy, vz, wx, wy, wz)
#endif
      do i = 1, kmaxe
         block
            real, dimension(1:gpu_max_dim, 1:gpu_max_dim) :: vortet1
            real, dimension(1:gpu_max_nvar) :: leftv
            real, dimension(1:gpu_max_nvar) :: rightv
            real, dimension(1:gpu_max_qp_face) :: weights_temp
            real, dimension(1:4) :: viscl, laml

            if (ielem_interior(i) .eq. 1) then
               do j = 1, ielem_ifca(i)
                  if (ielem_ibounds(i, j) .gt. 0) then
                     if (ibound_icode(ielem_ibounds(i, j)) .eq. 4) then
                        nx = ielem_faceanglex(i, j)
                        ny = ielem_faceangley(i, j)

                        ssx = zero; ssp = zero; ssy = zero;
                        gqi_points = qp_line_n
                        weights_temp(1:qp_line) = weights_l(1:qp_line)
                        surface_temp = ielem_surf(i, j)

                        do im = 1, gqi_points

                           if (itestcase .eq. 4) then
                              if (ielem_ggs(i) .eq. 1) then

                                 vortet1(1:2, 1:2) = rec_grads(i, 1:2, 1:2)
                                 ux = vortet1(1, 1); uy = vortet1(1, 2)
                                 vx = vortet1(2, 1); vy = vortet1(2, 2)

                              else

                                 vortet1(1, 1:2) = rec_uleftv(i, 1:2, 2, j, im)
                                 vortet1(2, 1:2) = rec_uleftv(i, 1:2, 3, j, im)

                                 ux = vortet1(1, 1); uy = vortet1(1, 2)
                                 vx = vortet1(2, 1); vy = vortet1(2, 2)

                              end if
                           end if

                           leftv(1:nof_variables) = rec_uleft(i, :, j, im)
                           rightv(1:nof_variables) = rec_uleft(i, :, j, im)
                           call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)

                           px = leftv(4)

                           if (itestcase .eq. 4) then
                              leftv(1:nof_variables) = rec_uleft(i, :, j, im)
                              rightv(1:nof_variables) = rec_uleft(i, :, j, im)
                              call get_visc_conduct(n, leftv, rightv, viscl, laml)
                              if (laminar_isothermal_wall()) &
                                 & call sst_wall_transport(n, u_c_val(i,1,1:nof_variables), viscl(1), laml(1))


                              tauxx = 2.00 * ux
                              tauyy = 2.00 * vy
                              tauyx = (uy + vx)

                              ssx = ssx - ((viscl(1) * ((nx * tauxx) + (ny * tauyx))) * weights_temp(im))
                              ssy = ssy - ((viscl(1) * ((nx * tauyx) + (ny * tauyy))) * weights_temp(im))
                           end if
                           ssp = ssp + (px * weights_temp(im))
                        end do

                        ssp = ssp - pres

                        forcex = forcex + (((ssp) * (surface_temp) * nx)) + ((ssx) * surface_temp)
                        forcey = forcey + (((ssp) * (surface_temp) * ny)) + ((ssy) * surface_temp)

                     end if
                  end if
               end do
            end if

         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp master
      forcex = forcex * vectorx
      forcey = forcey * vectory

      rtemp = ((aoa / 180.00) * pi)
      liftf = (forcey * cos(rtemp)) - (forcex * sin(rtemp))
      dragf = (forcex * cos(rtemp)) + (forcey * sin(rtemp))
      cl = (2.00 * liftf) / ((rres) * (ufreestream**2))
      cd = (2.00 * dragf) / ((rres) * (ufreestream**2))

      co(1) = cl
      co(2) = cd
      call mpi_allreduce(co(1:2), ci(1:2), 2, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
      cl = ci(1)
      cd = ci(2)

      if (n .eq. 0) then
         inquire (file='FORCE.dat', exist=heref)
         if (heref) then
            open (50 + n, file='FORCE.dat', form='formatted', status='old', action='write', position='append')
         else
            open (50 + n, file='FORCE.dat', form='formatted', status='new', action='write')
         end if
         write (50 + n, '(i14,1x,e14.7,1x,e14.7,1x,e14.7)') it, t, cl, cd

         close (50 + n)
      end if
      call mpi_barrier(mpi_comm_world, ierror)

!$omp end master
!$omp barrier

   end subroutine computeforce2d

   subroutine calculate_residual(n)
!> @brief
!> this subroutine computes and writes the residual for 3d
      implicit none
      integer, intent(in) :: n
      integer :: i, k, kmaxe, nres
      real :: suml3, dum_resi
      real, dimension(1:gpu_max_nvar_total) :: allres_abs

      kmaxe = xmpielrank(n)

!$omp barrier
!$omp master
      allres(:) = zero
      allres_abs(:) = zero
      res_Sum = zero

!$omp end master
!$omp barrier

      if ((itestcase .le. 4) .and. (turbulence .ne. 1)) then
         do k = 1, nof_variables

!$omp barrier
!$omp master
            res_sum = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(k) private(i) reduction(+:res_sum) &
!$omp& map(always, tofrom: res_sum) &
!$omp& map(alloc: ielem_totvolume, rhs_val, rhs_valdg) &
!$omp& firstprivate(dg) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:res_sum) &
!$omp& private(i)
#endif
            do i = 1, kmaxe
               if (dg .eq. 1) then
                  res_sum = res_sum + ((rhs_valdg(i, 1, k) * ielem_totvolume(i))**2)
               else
                  res_sum = res_sum + ((rhs_val(i, k) * ielem_totvolume(i))**2)

               end if
            end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
!$omp master
            allres(k) = res_sum
!$omp end master
!$omp barrier
         end do

!$omp master
         nres = nof_variables
         do i = 1, nres
            suml3 = allres(i)
            dum_resi = zero
            call mpi_allreduce(suml3, dum_resi, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
            allres(i) = sqrt(dum_resi / totalvolume)
            allres_abs(i) = allres(i)

         end do

         do i = 1, nres
            if (initialres(i) .le. max(allres(i), 1.0e-300)) then
               initialres(i) = max(allres(i), 1.0e-300)
            end if
            allres(i) = allres(i) / initialres(i)

         end do
!$omp end master

      end if

      if (turbulence .eq. 1) then
         nres = nof_variables + turbulenceequations
         do k = 1, nres

!$omp barrier
!$omp master
            res_sum = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(k) private(i) reduction(+:res_sum) &
!$omp& map(always, tofrom: res_sum) &
!$omp& map(alloc: ielem_totvolume, rhs_val, rhst_val) &
!$omp& firstprivate(nof_variables) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:res_sum) &
!$omp& private(i)
#endif
            do i = 1, kmaxe
               if (k .le. nof_variables) then
                  res_sum = res_sum + ((rhs_val(i, k) * ielem_totvolume(i))**2)
               else
                  res_sum = res_sum + ((rhst_val(i, k - nof_variables) * ielem_totvolume(i))**2)
               end if
            end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
!$omp master
            allres(k) = res_sum
!$omp end master
!$omp barrier
         end do

!$omp master
         nres = nof_variables + turbulenceequations
         do i = 1, nres
            suml3 = allres(i)
            dum_resi = zero
            call mpi_allreduce(suml3, dum_resi, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
            allres(i) = sqrt(dum_resi / totalvolume)
            allres_abs(i) = allres(i)

         end do

         do i = 1, nres
            if (initialres(i) .le. max(allres(i), 1.0e-300)) then
               initialres(i) = max(allres(i), 1.0e-300)
            end if
            allres(i) = allres(i) / initialres(i)

         end do

!$omp end master

      end if

!$omp master
      if (n .eq. 0) then
         if (turbulence .eq. 1) then
            nres = nof_variables + turbulenceequations
         else
            nres = nof_variables
         end if
         open (67, file='residual.dat', form='formatted', action='write', position='append')
         write (67, '(i14,100(1x,e14.7))') it, (allres(i), i=1, nres)
         close (67)
         open (68, file='residual_abs.dat', form='formatted', action='write', position='append')
         write (68, '(i14,100(1x,e14.7))') it, (allres_abs(i), i=1, nres)
         close (68)

      end if

      if (maxval(allres(1:nres)) .lt. reslimit) then
         kill = 1
      end if

!$omp end master

   end subroutine

   subroutine calculate_residual2d(n)
!> @brief
!> this subroutine computes and writes the residual for 2d
      implicit none
      integer, intent(in) :: n
      integer :: i, k, kmaxe, nres
      real :: suml3, dum_resi
      real, dimension(1:gpu_max_nvar_total) :: allres_abs

      kmaxe = xmpielrank(n)

!$omp master
      allres(:) = zero
      allres_abs(:) = zero
!$omp end master
!$omp barrier

      if ((itestcase .le. 4) .and. (turbulence .ne. 1)) then
         do k = 1, nof_variables

!$omp barrier
!$omp master
            res_sum = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(k) private(i) reduction(+:res_sum) &
!$omp& map(always, tofrom: res_sum) &
!$omp& map(alloc: ielem_totvolume, rhs_val) &
!$omp& firstprivate(dg) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:res_sum) &
!$omp& private(i)
#endif
            do i = 1, kmaxe

               if (dg .eq. 1) then
                  res_sum = res_sum + ((rhs_val(i, k) * ielem_totvolume(i))**2)
               else
                  res_sum = res_sum + ((rhs_val(i, k) * ielem_totvolume(i))**2)

               end if
            end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
!$omp master
            allres(k) = res_sum
!$omp end master
!$omp barrier
         end do

!$omp master

         nres = nof_variables
         do i = 1, nres
            suml3 = allres(i)
            dum_resi = zero
            call mpi_allreduce(suml3, dum_resi, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
            allres(i) = sqrt(dum_resi / totalvolume)
            allres_abs(i) = allres(i)

         end do

         do i = 1, nres
            if (initialres(i) .le. max(allres(i), 1.0e-300)) then
               initialres(i) = max(allres(i), 1.0e-300)
            end if
            allres(i) = allres(i) / initialres(i)

         end do

!$omp end master

      end if

      if (turbulence .eq. 1) then
         nres = nof_variables + turbulenceequations
         do k = 1, nres
!$omp barrier
!$omp master
            res_sum = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(k) private(i) reduction(+:res_sum) &
!$omp& map(always, tofrom: res_sum) &
!$omp& map(alloc: ielem_totvolume, rhs_val, rhst_val) &
!$omp& firstprivate(nof_variables) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:res_sum) &
!$omp& private(i)
#endif
            do i = 1, kmaxe
               if (k .le. nof_variables) then
                  res_sum = res_sum + ((rhs_val(i, k) * ielem_totvolume(i))**2)
               else
                  res_sum = res_sum + ((rhst_val(i, k - nof_variables) * ielem_totvolume(i))**2)
               end if
            end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
!$omp master
            allres(k) = res_sum
!$omp end master
!$omp barrier
         end do

!$omp master
         nres = nof_variables + turbulenceequations
         do i = 1, nres
            suml3 = allres(i)
            dum_resi = zero
            call mpi_allreduce(suml3, dum_resi, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
            allres(i) = sqrt(dum_resi / totalvolume)
            allres_abs(i) = allres(i)

         end do

         do i = 1, nres
            if (initialres(i) .le. max(allres(i), 1.0e-300)) then
               initialres(i) = max(allres(i), 1.0e-300)
            end if
            allres(i) = allres(i) / initialres(i)

         end do
!$omp end master

      end if

!$omp master
      if (n .eq. 0) then
         if (turbulence .eq. 1) then
            nres = nof_variables + turbulenceequations
         else
            nres = nof_variables
         end if
         open (67, file='residual.dat', form='formatted', action='write', position='append')
         write (67, '(i14,100(1x,e14.7))') it, (allres(i), i=1, nres)
         close (67)
         open (68, file='residual_abs.dat', form='formatted', action='write', position='append')
         write (68, '(i14,100(1x,e14.7))') it, (allres_abs(i), i=1, nres)
         close (68)

      end if

      if (maxval(allres(1:nres)) .lt. reslimit) then
         kill = 1
      end if

!$omp end master

   end subroutine

   subroutine calculate_error(n)
!> @brief
!> this subroutine computes and writes the l2,linfinity or l1 norm
      implicit none
      integer, intent(in) :: n
      integer :: i, k, kmaxe, ind_er
      real :: exact, dummyout, dummyin
      real :: aproximate
      real, dimension(15) :: condm
      kmaxe = xmpielrank(n)
      l0norm = zero; stennorm = zero; l1norm = zero
      ind_er = 1
      if (multispecies .eq. 1) then
         ind_er = nof_variables
      end if
      !$omp master
      call mpi_barrier(mpi_comm_world, ierror)
      !$omp end master
      !$omp barrier

      !$omp do reduction (+:l1norm)
      do i = 1, kmaxe
         if (itestcase .le. 3) then

            exact = u_e_val(i, 1, ind_er)

            aproximate = u_c_val(i, 1, ind_er)

!                                         if ((abs(aproximate-exact)).gt.l0norm(n,1))then
!                                         l0norm(n,1)=abs(aproximate-exact)
!                                         end if
            l1norm = l1norm + ((aproximate - exact)**2) * ielem_totvolume(i)
         end if
      end do
      !$omp end do

      if (initcond .eq. 0) then
         !$omp do reduction (+:l0norm)
         do i = 1, kmaxe
            if (itestcase .le. 3) then
!                                 condm(2)=rec_cond(2,i)
!                                 l0norm=rec_cond(1,i)
!                                         if (maxval(condm).gt.l0norm)then
!                                         l0norm=l0norm+abs(rec_cond(1,i))
!                                         end if
!                                         l1norm(n,1)=l1norm(n,1)+((abs(aproximate-exact)))
            end if
         end do
         !$omp end do
      else
         !$omp do reduction (max:l0norm)
         do i = 1, kmaxe
            if (itestcase .le. 3) then
               exact = u_e_val(i, 1, ind_er)

               aproximate = u_c_val(i, 1, ind_er)

               if ((abs(aproximate - exact)) .gt. l0norm) then
                  l0norm = abs(aproximate - exact)
               end if
!                                         l1norm(n,1)=l1norm(n,1)+((abs(aproximate-exact)))
            end if
         end do
         !$omp end do

      end if
      if (initcond .eq. 3) then
         l0norm = zero; l1norm = tolbig

         !$omp do reduction (max:l0norm)
         do i = 1, kmaxe

            if (u_c_val(i, 1, ind_er) .gt. l0norm) then
               l0norm = u_c_val(i, 1, ind_er)
            end if
!                                         l1norm(n,1)=l1norm(n,1)+((abs(aproximate-exact)))

         end do
         !$omp end do
         !$omp do reduction (min:l1norm)
         do i = 1, kmaxe

            if (u_c_val(i, 1, ind_er) .lt. l1norm) then
               l1norm = u_c_val(i, 1, ind_er)
            end if
!                                         l1norm(n,1)=l1norm(n,1)+((abs(aproximate-exact)))

         end do
         !$omp end do

      end if

      if (initcond .eq. 0) then
         !$omp do reduction (+:stennorm)
         do i = 1, kmaxe

!                                 stennorm=stennorm+abs(rec_cond(2,i))
         end do
         !$omp end do

      else
         !$omp do reduction (+:stennorm)
         do i = 1, kmaxe
            stennorm = stennorm + u_c_val(i, 1, ind_er)
         end do
         !$omp end do
      end if

      !$omp master
      call mpi_barrier(mpi_comm_world, ierror)
      !$omp end master
      !$omp barrier

      !$omp master
      if (initcond .eq. 3) then
         dummyout = l0norm
         call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_max, mpi_comm_world, ierror)
         l0norm = dummyin
         dummyout = l1norm
         call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_min, mpi_comm_world, ierror)
         l1norm = dummyin
      else

         dummyout = l1norm
         call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         l1norm = dummyin
         dummyout = l0norm
         if (initcond .eq. 0) then
            call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
            dummyin = dummyin / imaxe
         else

            call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_max, mpi_comm_world, ierror)
         end if
         l0norm = dummyin
         dummyout = stennorm
         call mpi_allreduce(dummyout, dummyin, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
         stennorm = dummyin

      end if

      cpux3(1) = mpi_wtime()
      if (n .eq. 0) then
         open (30, file='errors.dat', form='formatted', action='write', position='append')
         if (initcond .eq. 1) then
            write (30, '(i9,1x,e14.7,1x,i4,1x,e14.7,1x,e14.7)') imaxe, t, spatiladiscret, l0norm, stennorm / imaxe

         else
            if (initcond .ne. 3) then

               write (30, '(i9,1x,i4,1x,i4,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') imaxe, iorder, spatiladiscret, l0norm, &
                  & sqrt(l1norm / totalvolume), stennorm / imaxe, (cpux3(1) - cpux2(1)) * isize
            else
               write (30, '(i9,1x,i4,1x,i4,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') imaxe, iorder, spatiladiscret, l0norm, l1norm, &
                  & stennorm / imaxe, (cpux3(1) - cpux2(1)) * isize

            end if
         end if
!                         write(30,'(i9,1x,i4,1x,i4,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)')imaxe,iorder,spatiladiscret,l0norm,sqrt(l1norm/totalvolume),stennorm/imaxe,(cpux3(1)-cpux2(1))*isize
         close (30)
      end if
      !$omp end master
      !$omp barrier

      !$omp master
      call mpi_barrier(mpi_comm_world, ierror)
      !$omp end master
      !$omp barrier

   end subroutine calculate_error

   subroutine outwritepara3d
!> @brief
!> this subroutine writes the solution and the grid file in ascii vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!

      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))

      kmaxe = xmpielrank(n)
      nvar1 = 2

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      if (n .eq. 0) then

         open (400 + n, file=outfile, form='formatted', status='new', action='write')
         write (400 + n, '(a)') "# vtk datafile version 3.0"
         write (400 + n, '(a)') "vtk output"
         write (400 + n, '(a)') "ascii"
         write (400 + n, '(a)') "dataset unstructured_grid"
         write (400 + n, '(a)') "field fielddata 1"
         write (400 + n, '(a)') "time 1 1 double"
         write (400 + n, *) t
         write (400 + n, '(a6,2x,i10,2x,a6)') "points", imaxn, "double"

         allocate (valuelocation(nvar1))

         valuelocation(:) = 0
         valuelocation(1:2) = 1

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n, '(2x,g14.6,2x,g14.6,2x,g14.6)') x, y, z
            end do
            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n, '(2x,g14.6,2x,g14.6,2x,g14.6)') x, y, z
            end do
            close (96)
         end if

         write (400 + n, *)
         write (400 + n, '(a5,2x,i10,2x,i10)') "cells", imaxe, (imaxe * 8) + imaxe

         if (binio .eq. 0) then
            open (97, file='GRID.cel', form='formatted', status='old', action='read')
            do i = 1, imaxe
               read (97, *) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n, '(9i12)') 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)

         else
            open (97, file='GRID.cel', form='unformatted', status='old', action='read')
            do i = 1, imaxe
               read (97) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n, '(9i12)') 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)
         end if

         write (400 + n, *)
         write (400 + n, '(a10,2x,i10)') "cell_types", imaxe
         do i = 1, imaxe
            write (400 + n, *) 12
         end do
         write (400 + n, *)
         write (400 + n, '(a9,2x,i10)') "cell_data", imaxe

         allocate (xbin(imaxe), xbin2(imaxe))

      end if
      allocate (valuess(kmaxe))

      call mpi_barrier(mpi_comm_world, ierror)

      do j = 1, nof_variables

         if ((j .ge. 2) .and. (j .le. 4)) then

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, j) / u_c_val(i, 1, 1) !0.0
            end do
         end if
         if (j .eq. 1) then
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, j)
            end do
         end if
         if (j .eq. 5) then
            do i = 1, kmaxe
               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)
            end do

         end if

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n, '(a)') "scalars  r double 1"
            end if
            if (j .eq. 2) then
               write (400 + n, *)
               write (400 + n, '(a)') "scalars  u double 1"
            end if
            if (j .eq. 3) then
               write (400 + n, *)
               write (400 + n, '(a)') "scalars  v double 1"
            end if
            if (j .eq. 4) then
               write (400 + n, *)
               write (400 + n, '(a)') "scalars  w double 1"
            end if
            if (j .eq. 5) then
               write (400 + n, *)
               write (400 + n, '(a)') "scalars  p  double 1"
            end if
            write (400 + n, '(a)') "lookup_table default"

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do

            write (400 + n, *) xbin(1:imaxe)
         end if

      end do

      if (n .eq. 0) then
         close (400 + n)

         deallocate (xbin, valuesa, xbin2, valuelocation, icella)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwritepara3d

   subroutine outwritepara3db
!> @brief
!> this subroutine writes the solution and the grid file in binary vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))
      nvar1 = 2
      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "OUT_"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      lf = char(10)

      if (n .eq. 0) then

         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         write (400 + n) "# vtk datafile version 3.0"//lf
         write (400 + n) "vtk output"//lf
         write (400 + n) "binary"//lf
         write (400 + n) "dataset unstructured_grid"//lf
         write (400 + n) "field fielddata 1"//lf
         write (400 + n) "time 1 1 double"//lf
         write (400 + n) t
         write (str1(1:15), '(i15)') imaxn
         write (400 + n) "points "//str1//" double"//lf

         allocate (valuelocation(nvar1))

         valuelocation(:) = 0
         valuelocation(1:2) = 1

!         open(96,file='GRID.vrt',form='formatted',status='old',action='read')
!         do i=1,imaxn
!         read(96,*)j,x,y,z
!         xbin(i)=x/scaler
!         ybin(i)=y/scaler
!          zbin(i)=z/scaler
!         end do
!
!     close(96)

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         end if

         write (str1(1:15), '(i15)') imaxe
         write (str2(1:15), '(i15)') (imaxe * 8) + imaxe
         write (400 + n) "cells", str1//str2//lf
         if (binio .eq. 0) then
            open (97, file='GRID.cel', form='formatted', status='old', action='read')
            do i = 1, imaxe
               read (97, *) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)
         else
            open (97, file='GRID.cel', form='unformatted', status='old', action='read')
            do i = 1, imaxe
               read (97) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)

         end if

         write (str1(1:15), '(i15)') imaxe
         write (400 + n) "cell_types"//str1//lf
         do i = 1, imaxe
            write (400 + n) 12
         end do

         write (400 + n) "cell_data"//str1//lf
!
!
!
!

         allocate (xbin(imaxe), xbin2(imaxe))

!
      end if
!
!

      allocate (valuess(kmaxe))

      call mpi_barrier(mpi_comm_world, ierror)
!

      do j = 1, nof_variables

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(j)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n) "scalars  r double 1"//lf
            end if
            if (j .eq. 2) then
               write (400 + n)
               write (400 + n) "scalars  u double 1"//lf
            end if
            if (j .eq. 3) then
               write (400 + n)
               write (400 + n) "scalars  v double 1"//lf
            end if
            if (j .eq. 4) then
               write (400 + n)
               write (400 + n) "scalars  w double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  p  double 1"//lf
            end if
            if (j .eq. 6) then
               write (400 + n)
               write (400 + n) "scalars  species1  double 1"//lf
            end if
            if (j .eq. 7) then
               write (400 + n)
               write (400 + n) "scalars  species2  double 1"//lf
            end if
            if (j .eq. 8) then
               write (400 + n)
               write (400 + n) "scalars  volumef1  double 1"//lf
            end if
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do

            write (400 + n) xbin(1:imaxe)
         end if

      end do

      if (itestcase .eq. 4) then

         do i = 1, kmaxe

            valuess(i) = ielem_vortex(i, 1)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            write (400 + n)
            write (400 + n) "scalars  q double 1"//lf
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            write (400 + n) xbin(1:imaxe)
         end if
      end if

      if (turbulence .eq. 1) then

         do i = 1, kmaxe

            valuess(i) = u_ct_val(i, 1, 1)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            write (400 + n)
            write (400 + n) "scalars  nut double 1"//lf
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            write (400 + n) xbin(1:imaxe)
         end if
      end if

      if (n .eq. 0) then
         close (400 + n)

         deallocate (xbin, valuelocation, xbin2)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwritepara3db

   subroutine movie_para
!> @brief
!> this subroutine writes the solution and the grid file in binary vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))
      nvar1 = 2
      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "mov_"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      lf = char(10)

      if (n .eq. 0) then

         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         write (400 + n) "# vtk datafile version 3.0"//lf
         write (400 + n) "vtk output"//lf
         write (400 + n) "binary"//lf
         write (400 + n) "dataset unstructured_grid"//lf
         write (400 + n) "field fielddata 1"//lf
         write (400 + n) "time 1 1 double"//lf
         write (400 + n) t
         write (str1(1:15), '(i15)') imaxn
         write (400 + n) "points "//str1//" double"//lf

         allocate (valuelocation(nvar1))

         valuelocation(:) = 0
         valuelocation(1:2) = 1

!         open(96,file='GRID.vrt',form='formatted',status='old',action='read')
!         do i=1,imaxn
!         read(96,*)j,x,y,z
!         xbin(i)=x/scaler
!         ybin(i)=y/scaler
!          zbin(i)=z/scaler
!         end do
!
!     close(96)

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         end if

         write (str1(1:15), '(i15)') imaxe
         write (str2(1:15), '(i15)') (imaxe * 8) + imaxe
         write (400 + n) "cells", str1//str2//lf
         if (binio .eq. 0) then
            open (97, file='GRID.cel', form='formatted', status='old', action='read')
            do i = 1, imaxe
               read (97, *) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)
         else
            open (97, file='GRID.cel', form='unformatted', status='old', action='read')
            do i = 1, imaxe
               read (97) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)

         end if

         write (str1(1:15), '(i15)') imaxe
         write (400 + n) "cell_types"//str1//lf
         do i = 1, imaxe
            write (400 + n) 12
         end do

         write (400 + n) "cell_data"//str1//lf
!
!
!
!

         allocate (xbin(imaxe), xbin2(imaxe))

!
      end if
!
!

      allocate (valuess(kmaxe))

      call mpi_barrier(mpi_comm_world, ierror)
!

      do j = 1, 1

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)

            valuess(i) = sqrt(leftv(2)**2 + leftv(3)**2 + leftv(4)**2)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n) "scalars  vel double 1"//lf
            end if
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do

            write (400 + n) xbin(1:imaxe)
         end if

      end do

      if (itestcase .eq. 4) then

         do i = 1, kmaxe

            valuess(i) = ielem_vortex(i, 1)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            write (400 + n)
            write (400 + n) "scalars  q double 1"//lf
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            write (400 + n) xbin(1:imaxe)
         end if
      end if

      if (turbulence .eq. 1) then

         do i = 1, kmaxe

            valuess(i) = u_ct_val(i, 1, 1)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            write (400 + n)
            write (400 + n) "scalars  nut double 1"//lf
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            write (400 + n) xbin(1:imaxe)
         end if
      end if

      if (n .eq. 0) then
         close (400 + n)

         deallocate (xbin, valuelocation, xbin2)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine movie_para

   !added by holger foysi
                          !!-----------------------------------------------------------------------------------
   subroutine outwritepara2db
                          !!-----------------------------------------------------------------------------------
                            !!-----------------------------------------------------------------------------------
      !> @brief
      !> this subroutine writes the 2d solution including the grid in binary vtk format
                            !!-----------------------------------------------------------------------------------
      use iso_c_binding
      implicit none
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2, str1a, str2a
      integer :: debug, iii, npts, nelm
      real :: soltime
      integer :: visdouble, filetype, count
      integer :: zonetype, strandid, parentzn, isblock, strl
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      character(len=:), allocatable :: str_imaxn, str_imaxe, str_imaxe2, str_time
      character(1) :: c
      allocate (variables(12))
      nvar1 = 2
      kmaxe = xmpielrank(n)

      !the previous use of field didn't work, so time is added to the title

      !create filename
      if (n .eq. 0) then
         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         outfile = "OUT_"//trim(adjustl(proc3))//".vtk"
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      ! char(10)  = linefeed ! alternativeley use ",new_line(c)"
      lf = char(10)

      if (n .eq. 0) then
         !file
         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         !header
         write (400 + n) "# vtk datafile version 3.0", new_line(c)
         !create dynamic string with size equal to the number of digits of time
         write (str1, '(f12.6)') t
         str_time = trim(adjustl(str1))
         write (400 + n) "ucns3d vtk output 2d. time: "//str_time, new_line(c)
         write (400 + n) "binary", new_line(c)
         write (400 + n) "dataset unstructured_grid", new_line(c)

         !create dynamic string with size equal to the number of digits of the integer
         write (str1, '(i0)') imaxn
         str_imaxn = trim(adjustl(str1))

         !number of node points
         write (400 + n) "points "//str_imaxn//" double", new_line(c)

         if (binio .eq. 0) then !ascii
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y
               x = x / scaler; y = y / scaler
               write (400 + n) x, y, 0.0 !for 2d vtk needs x,y,z, too, just with z=0
            end do
            close (96)
         else !binary
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y
               x = x / scaler; y = y / scaler
               write (400 + n) x, y, 0.0 !for 2d vtk needs x,y,z, too, just with z=0
            end do
            close (96)
         end if

         !create dynamic strings with size equal to the number of digits of the integer
         !# of cells
         write (str1, '(i0)') imaxe
         str_imaxe = trim(adjustl(str1))

         !cell list size:the total number of integer values required to represent the list
         !changes needed if grids with different cell types are used, here every cell has the same type
         write (str2, '(i0)') imaxe * 5 !
         str_imaxe2 = trim(adjustl(str2))

         write (400 + n) "cells "//str_imaxe//" "//str_imaxe2, new_line(c)
         !the grid is such, that triangles are defined using quads with two points being equal (j3=j4)
         if (binio .eq. 0) then
            open (97, file='GRID.cel', form='formatted', status='old', action='read')
            do i = 1, imaxe
               read (97, *) j, j1, j2, j3, j4
               write (400 + n) 4, j1 - 1, j2 - 1, j3 - 1, j4 - 1
            end do
            close (97)
         else
            open (97, file='GRID.cel', form='unformatted', status='old', action='read')
            do i = 1, imaxe
               read (97) j, j1, j2, j3, j4
               write (400 + n) 4, j1 - 1, j2 - 1, j3 - 1, j4 - 1
            end do
            close (97)
         end if

         !specify type of cells for each cell
         !changes needed if grids with different cell types are used, here every cell has the same type
         !hexahedron in 3d (12), quad in 2d (9), triangles (5) etc., see
         !https://lorensen.github.io/vtkexamples/site/vtkfileformats/
         write (400 + n) "cell_types "//str_imaxe, new_line(c)
         do i = 1, imaxe
            write (400 + n) 9
         end do

         ! the data is cell centered. use celldatatopointdata in paraview for warp by scalar
         write (400 + n) "cell_data "//str_imaxe, new_line(c)

         allocate (xbin(imaxe), xbin2(imaxe))
         !
      end if

      allocate (valuess(kmaxe))
      call mpi_barrier(mpi_comm_world, ierror)

      do j = 1, nof_variables

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(j)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, &
            & mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            if (j .eq. 1) then
               write (400 + n) "scalars r double 1", new_line(c)
            end if
            if (j .eq. 2) then
               write (400 + n) "scalars u double 1", new_line(c)
            end if
            if (j .eq. 3) then
               write (400 + n) "scalars v double 1", new_line(c)
            end if
            if (j .eq. 4) then
               write (400 + n) "scalars p double 1", new_line(c)
            end if
            if (j .eq. 5) then
               write (400 + n) "scalars species1 double 1", new_line(c)
            end if
            if (j .eq. 6) then
               write (400 + n) "scalars species2 double 1", new_line(c)
            end if
            if (j .eq. 7) then
               write (400 + n) "scalars volumef double 1", new_line(c)
            end if
            write (400 + n) "lookup_table default", new_line(c)
            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            do i = 1, imaxe
               write (400 + n) xbin(i) !test, not clear of whether cell or node based
            end do
         end if
      end do

      if (turbulence .eq. 1) then

         do i = 1, kmaxe

            valuess(i) = u_ct_val(i, 1, 1)
         end do

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            write (400 + n)
            write (400 + n) "scalars  nut double 1"//lf
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do
            write (400 + n) xbin(1:imaxe)
         end if
      end if

      if (n .eq. 0) then
         ! close file
         close (400 + n)

         deallocate (xbin, xbin2)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)
      deallocate (variables)

   end subroutine outwritepara2db

   subroutine outwritepara3dbp
!> @brief
!> this subroutine writes the solution and the grid file in binary vtk format
      use iso_c_binding
      implicit none
      integer :: kmaxe
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, outfile2, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      kmaxe = xmpielrank(n)

      allocate (xbin(kmaxe))
      write (proc3, fmt='(i10)') it
      write (proc5, fmt='(i10)') n
      !proc4=".plt
      outfile = "OUT_"//trim(adjustl(proc3))//"_"//trim(adjustl(proc5))//".vtk" !//trim(adjustl(proc4))
      itgfd = len_trim(outfile)
      allocate (character(len=itgfd) :: out1)
      out1 = outfile(1:itgfd)

      lf = char(10)

      open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
      write (400 + n) "# vtk datafile version 3.0"//lf
      write (400 + n) "vtk output"//lf
      write (400 + n) "binary"//lf
      write (400 + n) "dataset unstructured_grid"//lf
      write (400 + n) "field fielddata 1"//lf
      write (400 + n) "time 1 1 double"//lf
      write (400 + n) t
      write (str1(1:15), '(i15)') kmaxn
      write (400 + n) "points "//str1//" double"//lf

      do i = 1, kmaxn
         write (400 + n) inoder4_cord(1, i), inoder4_cord(2, i), inoder4_cord(3, i)
      end do

      write (str1(1:15), '(i15)') kmaxe
      write (str2(1:15), '(i15)') (kmaxe * 8) + kmaxe
      write (400 + n) "cells", str1//str2//lf
      do i = 1, kmaxe
         write (400 + n) 8, el_connect(i, 1) - 1, el_connect(i, 2) - 1, el_connect(i, 3) - 1, el_connect(i, 4) - 1, el_connect(i, &
            & 5) - 1, el_connect(i, 6) - 1, el_connect(i, 7) - 1, el_connect(i, 8) - 1
      end do

      write (str1(1:15), '(i15)') kmaxe
      write (400 + n) "cell_types"//str1//lf
      do i = 1, kmaxe
         write (400 + n) 12

      end do

      write (400 + n) "cell_data"//str1//lf
!

      do j = 1, nof_variables

         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            xbin(i) = leftv(j)
         end do

         if (j .eq. 1) then
            write (400 + n) "scalars  r double 1"//lf
         end if
         if (j .eq. 2) then
            write (400 + n)
            write (400 + n) "scalars  u double 1"//lf
         end if
         if (j .eq. 3) then
            write (400 + n)
            write (400 + n) "scalars  v double 1"//lf
         end if
         if (j .eq. 4) then
            write (400 + n)
            write (400 + n) "scalars  w double 1"//lf
         end if
         if (j .eq. 5) then
            write (400 + n)
            write (400 + n) "scalars  p  double 1"//lf
         end if
         if (j .eq. 6) then
            write (400 + n)
            write (400 + n) "scalars  species1  double 1"//lf
         end if
         if (j .eq. 7) then
            write (400 + n)
            write (400 + n) "scalars  species2 double 1"//lf
         end if
         if (j .eq. 8) then
            write (400 + n)
            write (400 + n) "scalars  volumef  double 1"//lf
         end if
         write (400 + n) "lookup_table default"//lf

         write (400 + n) xbin(1:kmaxe)

      end do

      if (itestcase .eq. 4) then

         do i = 1, kmaxe

            xbin(i) = ielem_vortex(i, 1)
         end do

         write (400 + n)
         write (400 + n) "scalars  q double 1"//lf
         write (400 + n) "lookup_table default"//lf

         write (400 + n) xbin(1:imaxe)
      end if

      if (turbulence .eq. 1) then

         do i = 1, kmaxe

            xbin(i) = u_ct_val(i, 1, 1)
         end do

         write (400 + n)
         write (400 + n) "scalars  nut double 1"//lf
         write (400 + n) "lookup_table default"//lf

         write (400 + n) xbin(1:imaxe)
      end if

      close (400 + n)
      deallocate (xbin, out1)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwritepara3dbp

   subroutine outwritepara3dbpav
!> @brief
!> this subroutine writes the solution and the grid file in binary vtk format
      use iso_c_binding
      implicit none
      integer :: kmaxe
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      kmaxe = xmpielrank(n)

      allocate (xbin(kmaxe))
      write (proc3, fmt='(i10)') it
      write (proc5, fmt='(i10)') n
      !proc4=".plt
      outfile = "out_av"//trim(adjustl(proc3))//"_"//trim(adjustl(proc5))//".vtk" !//trim(adjustl(proc4))
      itgfd = len_trim(outfile)
      allocate (character(len=itgfd) :: out1)
      out1 = outfile(1:itgfd)

      lf = char(10)

      open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
      write (400 + n) "# vtk datafile version 3.0"//lf
      write (400 + n) "vtk output"//lf
      write (400 + n) "binary"//lf
      write (400 + n) "dataset unstructured_grid"//lf
      write (400 + n) "field fielddata 1"//lf
      write (400 + n) "time 1 1 double"//lf
      write (400 + n) t
      write (str1(1:15), '(i15)') kmaxn
      write (400 + n) "points "//str1//" double"//lf

      do i = 1, kmaxn
         write (400 + n) inoder4_cord(1, i), inoder4_cord(2, i), inoder4_cord(3, i)
      end do

      write (str1(1:15), '(i15)') kmaxe
      write (str2(1:15), '(i15)') (kmaxe * 8) + kmaxe
      write (400 + n) "cells", str1//str2//lf
      do i = 1, kmaxe
         write (400 + n) 8, el_connect(i, 1) - 1, el_connect(i, 2) - 1, el_connect(i, 3) - 1, el_connect(i, 4) - 1, el_connect(i, &
            & 5) - 1, el_connect(i, 6) - 1, el_connect(i, 7) - 1, el_connect(i, 8) - 1
      end do

      write (str1(1:15), '(i15)') kmaxe
      write (400 + n) "cell_types"//str1//lf
      do i = 1, kmaxe
         write (400 + n) 12
      end do

      write (400 + n) "cell_data"//str1//lf
!

      do j = 1, 11

         if (j .eq. 1) then
            write (400 + n) "scalars  r_mean double 1"//lf
         end if
         if (j .eq. 2) then
            write (400 + n)
            write (400 + n) "scalars  u_mean double 1"//lf
         end if
         if (j .eq. 3) then
            write (400 + n)
            write (400 + n) "scalars  v_mean double 1"//lf
         end if
         if (j .eq. 4) then
            write (400 + n)
            write (400 + n) "scalars  w_mean double 1"//lf
         end if
         if (j .eq. 5) then
            write (400 + n)
            write (400 + n) "scalars  p_mean  double 1"//lf
         end if
         if (j .eq. 6) then
            write (400 + n)
            write (400 + n) "scalars  u_rms  double 1"//lf
         end if
         if (j .eq. 7) then
            write (400 + n)
            write (400 + n) "scalars  v_rms double 1"//lf
         end if
         if (j .eq. 8) then
            write (400 + n)
            write (400 + n) "scalars  w_rms  double 1"//lf
         end if
         if (j .eq. 9) then
            write (400 + n)
            write (400 + n) "scalars  uv  double 1"//lf
         end if
         if (j .eq. 10) then
            write (400 + n)
            write (400 + n) "scalars  uw  double 1"//lf
         end if
         if (j .eq. 11) then
            write (400 + n)
            write (400 + n) "scalars  wv  double 1"//lf
         end if
         write (400 + n) "lookup_table default"//lf

         if (j .eq. 1) then
            do i = 1, kmaxe
               xbin(i) = u_c_val(i, ind1, j)
            end do
         end if
         if ((j .gt. 1) .and. (j .lt. 5)) then
            do i = 1, kmaxe
               xbin(i) = u_c_val(i, ind1, j) / u_c_val(i, ind1, 1)
            end do
         end if
         if (j .eq. 5) then
            do i = 1, kmaxe
               leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               xbin(i) = leftv(5)
            end do
         end if
         if (j .ge. 6) then
            do i = 1, kmaxe
               xbin(i) = u_c_val(i, 1, j)
            end do
         end if

         write (400 + n) xbin(1:kmaxe)

      end do

      close (400 + n)
      deallocate (xbin, out1)

      call mpi_barrier(mpi_comm_world, ierror)

   end subroutine outwritepara3dbpav

   subroutine outwritepara3dsb
!> @brief
!> this subroutine writes the solution and the surface file in binary vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, &
         & j8, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))
      nvar1 = 2

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      lf = char(10)

      if ((n .eq. 0) .and. (totwalls .gt. 0)) then
         if (binio .eq. 0) then
            open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            do i = 1, imaxb
               read (96, *) igf, k, j, l, m, o
               if (o .eq. 4) then
                  inog(k) = 1
                  inog(j) = 1
                  inog(l) = 1
                  inog(m) = 1
               end if
            end do
            close (96)
         else
            open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            do i = 1, imaxb
               read (96) igf, k, j, l, m, o
               if (o .eq. 4) then
                  inog(k) = 1
                  inog(j) = 1
                  inog(l) = 1
                  inog(m) = 1
               end if
            end do
            close (96)

         end if

         igf2 = 0
         do i = 1, imaxn
            if (inog(i) .eq. 1) then
               igf2 = igf2 + 1
            end if

         end do

         itotalb = igf2
! open(400+n,file=outfile,form='unformatted',status='new',action='write')
         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         write (400 + n) "# vtk datafile version 3.0"//lf
         write (400 + n) "vtk output"//lf
         write (400 + n) "binary"//lf
         write (400 + n) "dataset unstructured_grid"//lf
         write (400 + n) "field fielddata 1"//lf
         write (400 + n) "time 1 1 double"//lf
         write (400 + n) t
         write (str1(1:15), '(i15)') igf2
         write (400 + n) "points "//str1//" double"//lf

         allocate (valuelocation(nvar1))

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            igf2 = 0
            do i = 1, imaxn
               read (96, *) j, x, y, z

               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
                  inog(i) = igf2
                  write (400 + n) x / scaler, y / scaler, z / scaler
               end if
            end do

            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            igf2 = 0
            do i = 1, imaxn
               read (96) j, x, y, z

               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
                  inog(i) = igf2
                  write (400 + n) x / scaler, y / scaler, z / scaler
               end if
            end do

            close (96)

         end if

         if (binio .eq. 0) then
            open (98, file='GRID.bnd', form='formatted', status='old', action='read')
         end if
         if (binio .eq. 1) then
            open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
         end if
         allocate (icon(4, totwalls))
         icon = 0
         cv = 0
         igf2 = 0
         if (binio .eq. 0) then
            do k = 1, imaxb

               read (98, *) igf, i, j, l, m, o
               if (o .eq. 4) then
                  igf2 = igf2 + 1
                  icon(1, igf2) = inog(i)
                  icon(2, igf2) = inog(j)
                  icon(3, igf2) = inog(l)
                  icon(4, igf2) = inog(m)

               end if
               !cv=cv+4

            end do
         else
            do k = 1, imaxb

               read (98) igf, i, j, l, m, o
               if (o .eq. 4) then
                  igf2 = igf2 + 1
                  icon(1, igf2) = inog(i)
                  icon(2, igf2) = inog(j)
                  icon(3, igf2) = inog(l)
                  icon(4, igf2) = inog(m)

               end if
               !cv=cv+4

            end do

         end if

         close (98)

         write (str1(1:15), '(i15)') igf2
         write (str2(1:15), '(i15)') (igf2 * 4) + igf2
         write (400 + n) "cells", str1//str2//lf
         do i = 1, igf2
            write (400 + n) 4, icon(1, i) - 1, icon(2, i) - 1, icon(3, i) - 1, icon(4, i) - 1
         end do

         deallocate (icon)
         deallocate (inog)

! write(str1(1:15),'(i15)') imaxe
! write(str2(1:15),'(i15)') (imaxe*8)+imaxe
! write(400+n)"cells",str1//str2//lf
!
! open(97,file='GRID.cel',form='formatted',status='old',action='read')
! do i=1,imaxe
! read(97,*)j,j1,j2,j3,j4,j5,j6,j7,j8
! write(400+n)8,j1-1,j2-1,j3-1,j4-1,j5-1,j6-1,j7-1,j8-1
! end do
! close(97)

         write (400 + n) "cell_types"//str1//lf
         do i = 1, igf2
            write (400 + n) 9
         end do
!
         write (400 + n) "cell_data"//str1//lf
!
!
!
!
         allocate (xbin(totwalls), xbin2(totwalls))

      end if

      totiw = xmpiwall(n)
      if (xmpiwall(n) .gt. 0) then
         allocate (valuess(xmpiwall(n)))
      end if
!

      do j = 1, nof_variables

         if ((j .ge. 2) .and. (j .le. 4)) then

            if (totiw .gt. 0) then

               do i = 1, totiw
                  valuess(i) = u_c_rms(ibound_t(i), j - 5) / u_c_val(ibound_t(i), 1, 1)
               end do

            end if
         end if
         if (j .eq. 1) then
            if (totiw .gt. 0) then

               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), 1, j)
               end do

            end if
         end if
         if (j .eq. 5) then
            if (totiw .gt. 0) then
               do i = 1, totiw
                  leftv(1:nof_variables) = u_c_val(ibound_t(i), 1, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(i) = leftv(5)

               end do
            end if

         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
!     call mpi_gather(valuess,imaxp,mpi_double_precision,valuesa,imaxp,mpi_double_precision,0,mpi_comm_world,ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n) "scalars  r double 1"//lf
            end if
            if (j .eq. 2) then
               write (400 + n)
               write (400 + n) "scalars  u double 1"//lf
            end if
            if (j .eq. 3) then
               write (400 + n)
               write (400 + n) "scalars  v double 1"//lf
            end if
            if (j .eq. 4) then
               write (400 + n)
               write (400 + n) "scalars  w double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  p  double 1"//lf
            end if
            write (400 + n) "lookup_table default"//lf

            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do

            write (400 + n) xbin(1:totwalls)
         end if

      end do

      if (n .eq. 0) then

         deallocate (xbin, xbin2, valuelocation)
         deallocate (out1)
         close (400 + n)
      end if
      if (totiw .gt. 0) then
         deallocate (valuess)
      end if

      deallocate (variables)

   end subroutine outwritepara3dsb

   subroutine outwritepara3dbav
!> @brief
!> this subroutine writes the averaged solution and the grid file in binary vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, j8
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))
      nvar1 = 2
      kmaxe = xmpielrank(n)

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "out_av"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      lf = char(10)

      if (n .eq. 0) then

         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         write (400 + n) "# vtk datafile version 3.0"//lf
         write (400 + n) "vtk output"//lf
         write (400 + n) "binary"//lf
         write (400 + n) "dataset unstructured_grid"//lf
         write (400 + n) "field fielddata 1"//lf
         write (400 + n) "time 1 1 double"//lf
         write (400 + n) t
         write (str1(1:15), '(i15)') imaxn
         write (400 + n) "points "//str1//" double"//lf

         allocate (valuelocation(nvar1))

         valuelocation(:) = 0
         valuelocation(1:2) = 1

!         open(96,file='GRID.vrt',form='formatted',status='old',action='read')
!         do i=1,imaxn
!         read(96,*)j,x,y,z
!         xbin(i)=x/scaler
!         ybin(i)=y/scaler
!          zbin(i)=z/scaler
!         end do
!
!     close(96)

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            do i = 1, imaxn
               read (96, *) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            do i = 1, imaxn
               read (96) j, x, y, z
               x = x / scaler; y = y / scaler; z = z / scaler
               write (400 + n) x, y, z
            end do
            close (96)
         end if

         write (str1(1:15), '(i15)') imaxe
         write (str2(1:15), '(i15)') (imaxe * 8) + imaxe
         write (400 + n) "cells", str1//str2//lf
         if (binio .eq. 0) then
            open (97, file='GRID.cel', form='formatted', status='old', action='read')
            do i = 1, imaxe
               read (97, *) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)
         else
            open (97, file='GRID.cel', form='unformatted', status='old', action='read')
            do i = 1, imaxe
               read (97) j, j1, j2, j3, j4, j5, j6, j7, j8
               write (400 + n) 8, j1 - 1, j2 - 1, j3 - 1, j4 - 1, j5 - 1, j6 - 1, j7 - 1, j8 - 1
            end do
            close (97)

         end if

         write (str1(1:15), '(i15)') imaxe
         write (400 + n) "cell_types"//str1//lf
         do i = 1, imaxe
            write (400 + n) 12
         end do

         write (400 + n) "cell_data"//str1//lf
!
!
!
!

         allocate (xbin(imaxe), xbin2(imaxe))

!
      end if
!
!

      allocate (valuess(kmaxe))

      call mpi_barrier(mpi_comm_world, ierror)
!

      do j = 1, nof_variables + 6

         if ((j .ge. 2) .and. (j .le. 4)) then

            do i = 1, kmaxe
               valuess(i) = u_c_val(i, ind1, j) / u_c_val(i, ind1, 1) !0.0
            end do
         end if
         if (j .eq. 1) then
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, ind1, j)
            end do
         end if
         if (j .eq. 5) then
            do i = 1, kmaxe
               leftv(1:nof_variables) = u_c_val(i, ind1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               valuess(i) = leftv(5)
            end do

         end if
         if (j .gt. 5) then
            do i = 1, kmaxe
               valuess(i) = u_c_val(i, 1, j)
            end do
         end if

         call mpi_gatherv(valuess, xmpiall(n), mpi_double_precision, xbin2, xmpiall, offset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n) "scalars  r_mean double 1"//lf
            end if
            if (j .eq. 2) then
               write (400 + n)
               write (400 + n) "scalars  u_mean double 1"//lf
            end if
            if (j .eq. 3) then
               write (400 + n)
               write (400 + n) "scalars  v_mean double 1"//lf
            end if
            if (j .eq. 4) then
               write (400 + n)
               write (400 + n) "scalars  w_mean double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  p_mean  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  u_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  v_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  w_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  uv  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  uw  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  wv  double 1"//lf
            end if
            write (400 + n) "lookup_table default"//lf

            do i = 1, imaxe
               xbin(xmpi_re(i)) = xbin2(i)
            end do

            write (400 + n) xbin(1:imaxe)
         end if

      end do

      if (n .eq. 0) then
         close (400 + n)

         deallocate (xbin, xbin2, valuelocation)
         deallocate (out1)
      end if
      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror)

      deallocate (variables)

   end subroutine outwritepara3dbav

   subroutine outwritepara3dsbav
!> @brief
!> this subroutine writes the averaged solution and the surface file in ascii vtk format
      use iso_c_binding
      implicit none

! external tecini112
! external teczne112
! external tecdat112
! external tecnode112
! external  tecend112

!
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      real, dimension(1:nof_variables) :: rightv
      real :: mp_pinfr, gammar
      real :: angle1, angle2, nx, ny, nz
      real, dimension(1:4) :: viscl, laml
      integer :: kmaxe, kk, kfk, icpuid, l, ihgt, ihgj, kkd
      real :: x, y, z, denominator, tuy, tvx, twx, tuz, tvz, twy, snorm, onorm
      real, allocatable, dimension(:) :: ifint, tfint, ndr, nds
      integer :: ineedt, jj, ix, ix1, i1, i2, i3, i4, i5, decomf, kd
      real, allocatable, dimension(:) :: variables
      real, dimension(3, 3) :: avort, tvort, svort, ovort
      integer :: inx, i, k, j, m, o, p, q, jk, imax, jmax, kmax, igf, igf2, dumg, duml, imaxp, nvar1, j1, j2, j3, j4, j5, j6, j7, &
         & j8, icount_wall
      logical :: herev
      real, dimension(5) :: total
      character(len=30) :: proc, outfile, proc3, surfile, proc4, proc5
      integer :: ierr, cv, tecini112, teczne112, tecdat112, tecnode112, tecend112, itgfd
      real, allocatable, dimension(:) :: xbin, ybin, zbin, xbin2
      real, allocatable, dimension(:, :) :: fbin
      integer, allocatable, dimension(:, :) :: icon
      integer, allocatable, dimension(:) :: valuelocation, inog, icell, icella
      real, allocatable, dimension(:) :: valuess, valuesa
      character(len=:), allocatable :: out1
      character * 1 nulchar
      character(len=1) :: flui, lf
      character(len=15) :: str1, str2

      integer :: debug, iii, npts, nelm

      real :: soltime
      integer :: visdouble, filetype
      integer :: zonetype, strandid, parentzn, isblock
      integer :: icellmax, jcellmax, kcellmax, nfconns, fnmode, shrconn
      pointer(nullptr, null)
      integer :: null(*)
      allocate (variables(12))
      nvar1 = 2

      if (n .eq. 0) then

         write (proc3, fmt='(i10)') it
         write (proc5, fmt='(i10)')
         !proc4=".plt"
         outfile = "SURF_"//trim(adjustl(proc3))//".vtk" !//trim(adjustl(proc4))
         itgfd = len_trim(outfile)
         allocate (character(len=itgfd) :: out1)
         out1 = outfile(1:itgfd)
      end if

      lf = char(10)

      if ((n .eq. 0) .and. (totwalls .gt. 0)) then
         if (binio .eq. 0) then
            open (96, file='GRID.bnd', form='formatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            do i = 1, imaxb
               read (96, *) igf, k, j, l, m, o
               if (o .eq. 4) then
                  inog(k) = 1
                  inog(j) = 1
                  inog(l) = 1
                  inog(m) = 1
               end if
            end do
            close (96)
         else
            open (96, file='GRID.bnd', form='unformatted', status='old', action='read')
            allocate (inog(imaxn))
            inog(:) = 0
            do i = 1, imaxb
               read (96) igf, k, j, l, m, o
               if (o .eq. 4) then
                  inog(k) = 1
                  inog(j) = 1
                  inog(l) = 1
                  inog(m) = 1
               end if
            end do
            close (96)

         end if

         igf2 = 0
         do i = 1, imaxn
            if (inog(i) .eq. 1) then
               igf2 = igf2 + 1
            end if

         end do

         itotalb = igf2
! open(400+n,file=outfile,form='unformatted',status='new',action='write')
         open (400 + n, file=outfile, status='replace', access='stream', convert='big_endian')
         write (400 + n) "# vtk datafile version 3.0"//lf
         write (400 + n) "vtk output"//lf
         write (400 + n) "binary"//lf
         write (400 + n) "dataset unstructured_grid"//lf
         write (400 + n) "field fielddata 1"//lf
         write (400 + n) "time 1 1 double"//lf
         write (400 + n) t
         write (str1(1:15), '(i15)') igf2
         write (400 + n) "points "//str1//" double"//lf

         allocate (valuelocation(nvar1))

         if (binio .eq. 0) then
            open (96, file='GRID.vrt', form='formatted', status='old', action='read')
            igf2 = 0
            do i = 1, imaxn
               read (96, *) j, x, y, z

               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
                  inog(i) = igf2
                  write (400 + n) x / scaler, y / scaler, z / scaler
               end if
            end do

            close (96)
         else
            open (96, file='GRID.vrt', form='unformatted', status='old', action='read')
            igf2 = 0
            do i = 1, imaxn
               read (96) j, x, y, z

               if (inog(i) .eq. 1) then
                  igf2 = igf2 + 1
                  inog(i) = igf2
                  write (400 + n) x / scaler, y / scaler, z / scaler
               end if
            end do

            close (96)

         end if

         if (binio .eq. 0) then
            open (98, file='GRID.bnd', form='formatted', status='old', action='read')
         end if
         if (binio .eq. 1) then
            open (98, file='GRID.bnd', form='unformatted', status='old', action='read')
         end if
         allocate (icon(4, totwalls))
         icon = 0
         cv = 0
         igf2 = 0
         if (binio .eq. 0) then
            do k = 1, imaxb

               read (98, *) igf, i, j, l, m, o
               if (o .eq. 4) then
                  igf2 = igf2 + 1
                  icon(1, igf2) = inog(i)
                  icon(2, igf2) = inog(j)
                  icon(3, igf2) = inog(l)
                  icon(4, igf2) = inog(m)

               end if
               !cv=cv+4

            end do
         else
            do k = 1, imaxb

               read (98) igf, i, j, l, m, o
               if (o .eq. 4) then
                  igf2 = igf2 + 1
                  icon(1, igf2) = inog(i)
                  icon(2, igf2) = inog(j)
                  icon(3, igf2) = inog(l)
                  icon(4, igf2) = inog(m)

               end if
               !cv=cv+4

            end do

         end if

         close (98)

         write (str1(1:15), '(i15)') igf2
         write (str2(1:15), '(i15)') (igf2 * 4) + igf2
         write (400 + n) "cells", str1//str2//lf
         do i = 1, igf2
            write (400 + n) 4, icon(1, i) - 1, icon(2, i) - 1, icon(3, i) - 1, icon(4, i) - 1
         end do

         deallocate (icon)
         deallocate (inog)

! write(str1(1:15),'(i15)') imaxe
! write(str2(1:15),'(i15)') (imaxe*8)+imaxe
! write(400+n)"cells",str1//str2//lf
!
! open(97,file='GRID.cel',form='formatted',status='old',action='read')
! do i=1,imaxe
! read(97,*)j,j1,j2,j3,j4,j5,j6,j7,j8
! write(400+n)8,j1-1,j2-1,j3-1,j4-1,j5-1,j6-1,j7-1,j8-1
! end do
! close(97)

         write (400 + n) "cell_types"//str1//lf
         do i = 1, igf2
            write (400 + n) 9
         end do
!
         write (400 + n) "cell_data"//str1//lf
!
!
!
!
         allocate (xbin(totwalls), xbin2(totwalls))

      end if

      totiw = xmpiwall(n)
      if (xmpiwall(n) .gt. 0) then
         allocate (valuess(xmpiwall(n)))
      end if
!

      do j = 1, nof_variables + 6

         if ((j .ge. 2) .and. (j .le. 4)) then

            if (totiw .gt. 0) then

               do i = 1, totiw
                  valuess(i) = u_c_rms(ibound_t(i), j - 5) / u_c_val(ibound_t(i), ind1, 1)
               end do

            end if
         end if
         if (j .eq. 1) then
            if (totiw .gt. 0) then

               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), ind1, j)
               end do

            end if
         end if
         if (j .eq. 5) then
            if (totiw .gt. 0) then
               do i = 1, totiw
                  leftv(1:nof_variables) = u_c_val(ibound_t(i), ind1, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  valuess(i) = leftv(5)

               end do
            end if

         end if
         if (j .gt. 5) then
            if (totiw .gt. 0) then
               do i = 1, totiw
                  valuess(i) = u_c_val(ibound_t(i), 1, j)
               end do
            end if
         end if

         call mpi_gatherv(valuess, xmpiwall(n), mpi_double_precision, xbin2, xmpiwall, woffset, mpi_double_precision, 0, &
            & mpi_comm_world, ierror)
!     call mpi_gather(valuess,imaxp,mpi_double_precision,valuesa,imaxp,mpi_double_precision,0,mpi_comm_world,ierror)

         if (n .eq. 0) then

            if (j .eq. 1) then
               write (400 + n) "scalars  r_mean double 1"//lf
            end if
            if (j .eq. 2) then
               write (400 + n)
               write (400 + n) "scalars  u_mean double 1"//lf
            end if
            if (j .eq. 3) then
               write (400 + n)
               write (400 + n) "scalars  v_mean double 1"//lf
            end if
            if (j .eq. 4) then
               write (400 + n)
               write (400 + n) "scalars  w_mean double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  p_mean  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  u_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  v_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  w_rms  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  uv  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  uw  double 1"//lf
            end if
            if (j .eq. 5) then
               write (400 + n)
               write (400 + n) "scalars  wv  double 1"//lf
            end if
            write (400 + n) "lookup_table default"//lf

            do i = 1, totwalls
               xbin(xmpi_wre(i)) = xbin2(i)
            end do

            write (400 + n) xbin(1:totwalls)
         end if

      end do

      if (n .eq. 0) then

         deallocate (xbin, valuelocation, xbin2)
         deallocate (out1)
         close (400 + n)
      end if
      if (totiw .gt. 0) then
         deallocate (valuess)
      end if

      deallocate (variables)

   end subroutine outwritepara3dsbav

   subroutine fix_nodes_local
      implicit none
      integer :: ndlc_count1, ndlc_count2, indexgt
      integer :: kmaxe, nd_lc_nodes, i, j, k, l, m, countfnodes, indfc
      integer(gid), allocatable, dimension(:) :: ndlc_array1 ! global vertex IDs of the local vertices
      integer, allocatable, dimension(:) :: list_nin, list_nout

      kmaxe = xmpielrank(n)
      if (local_nodes_enabled) then
         ndlc_count1 = size(node_ids)
         ndlc_array1 = node_ids
         countfnodes = count(node_owners == n)
         allocate(list_nout(0))
      else
      allocate (ndlc_array1(kmaxe * 8)); ndlc_array1(:) = 0

      ndlc_count1 = 0

      allocate (list_nin(1:imaxn), list_nout(1:imaxn))
      list_nin(:) = -10
      list_nout(:) = -10

!find only the uniques first
      countfnodes = 0
      do i = 1, imaxn
         if (dinoder(i)%itor .gt. 0) then
            countfnodes = countfnodes + 1
            list_nin(i) = n
         end if
      end do

      call mpi_allreduce(list_nin, list_nout, int(imaxn), mpi_integer, mpi_max, mpi_comm_world, ierror)

!find only the uniques first
      countfnodes = 0
      do i = 1, imaxn
         if (list_nout(i) .eq. n) then
            countfnodes = countfnodes + 1
         end if
      end do

      deallocate (list_nin)

!find only the uniques first

      do i = 1, imaxn
         if (dinoder(i)%itor .gt. 0) then

            ndlc_count1 = ndlc_count1 + 1
            ndlc_array1(ndlc_count1) = i
         end if

      end do

      end if

      kmaxn = ndlc_count1

      allocate (inoder4_cord(1:dims, 1:kmaxn))
      allocate (inoder4_bct(1:3, 1:kmaxn)); inoder4_bct(:, :) = 0
      allocate (inoder4_itor(1:kmaxn))

      allocate (my_nodesl(1:countfnodes), my_nodesg(countfnodes))
      countfnodes = 0
      do i = 1, kmaxn

         inoder4_itor(i) = ndlc_array1(i)
         inoder4_cord(1:dims, i) = node_coords(inoder4_itor(i))
         if (.not. local_nodes_enabled) dinoder(inoder4_itor(i))%itor = i
         if (node_output_owner(inoder4_itor(i), list_nout) .eq. n) then
            countfnodes = countfnodes + 1
!     inoder4_itorm(i)=countfnodes
            my_nodesl(countfnodes) = i
            my_nodesg(countfnodes) = inoder4_itor(i)
         end if
      end do

      allocate (xmpiall_v(0:isize - 1), offset_v(0:isize - 1))

      xmpiall_v = 0

      xmpiall_v(n) = countfnodes

      call mpi_barrier(mpi_comm_world, ierror)

      call mpi_allgather(countfnodes, 1, mpi_integer, xmpiall_v, 1, mpi_integer, mpi_comm_world, ierror)

      offset_v(0) = 0
      do i = 1, isize - 1
         offset_v(i) = offset_v(i - 1) + xmpiall_v(i - 1)
      end do

!now we fixed the correct numbering for writing vtk output

      do i = 1, kmaxe
         if (tecplot .eq. 5) then
            if (dimensiona .eq. 2) then
               if (ielem_ishape(i) .eq. 5) then !quad
                  indfc = 4
               else
                  indfc = 3
               end if

            else
               if (ielem_ishape(i) .eq. 1) then !hexa
                  indfc = 8
               end if
               if (ielem_ishape(i) .eq. 2) then !tetra
                  indfc = 4
               end if
               if (ielem_ishape(i) .eq. 3) then !pyramid
                  indfc = 5
               end if
               if (ielem_ishape(i) .eq. 4) then !prism
                  indfc = 6
               end if

            end if

         end if

         do j = 1, ielem_nonodes(i)
            ielem_nodes(j, i) = node_final_index(ielem_nodes(j, i))
         end do

         if (tecplot .eq. 5) then
            if (dimensiona .eq. 2) then
               if (ielem_ishape(i) .eq. 5) then !quad
                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  ielem_nodes_v(4, i) = inoder4_itor(ielem_nodes(4, i)) - 1
               else !triangle
                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  !ielem_nodes_v(4,i)=inoder4_itor(ielem_nodes(3,i))-1

               end if
            end if
            if (dimensiona .eq. 3) then
               if (ielem_ishape(i) .eq. 1) then !hexa
                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  ielem_nodes_v(4, i) = inoder4_itor(ielem_nodes(4, i)) - 1
                  ielem_nodes_v(5, i) = inoder4_itor(ielem_nodes(5, i)) - 1
                  ielem_nodes_v(6, i) = inoder4_itor(ielem_nodes(6, i)) - 1
                  ielem_nodes_v(7, i) = inoder4_itor(ielem_nodes(7, i)) - 1
                  ielem_nodes_v(8, i) = inoder4_itor(ielem_nodes(8, i)) - 1
               end if
               if (ielem_ishape(i) .eq. 2) then !tetra
                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  ielem_nodes_v(4, i) = inoder4_itor(ielem_nodes(4, i)) - 1
               end if
               if (ielem_ishape(i) .eq. 3) then !pyramid
                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  ielem_nodes_v(4, i) = inoder4_itor(ielem_nodes(4, i)) - 1
                  ielem_nodes_v(5, i) = inoder4_itor(ielem_nodes(5, i)) - 1
               end if
               if (ielem_ishape(i) .eq. 4) then !prism

                  ielem_nodes_v(1, i) = inoder4_itor(ielem_nodes(1, i)) - 1
                  ielem_nodes_v(2, i) = inoder4_itor(ielem_nodes(2, i)) - 1
                  ielem_nodes_v(3, i) = inoder4_itor(ielem_nodes(3, i)) - 1
                  ielem_nodes_v(4, i) = inoder4_itor(ielem_nodes(4, i)) - 1
                  ielem_nodes_v(5, i) = inoder4_itor(ielem_nodes(5, i)) - 1
                  ielem_nodes_v(6, i) = inoder4_itor(ielem_nodes(6, i)) - 1

               end if

            end if

            do l = 1, ielem_ifca(i)
               if (dimensiona .eq. 2) then
                  do j = 1, 2
                     indexgt = node_final_index(ielem_nodes_faces(i, l, j))
                     ielem_nodes_faces_v(l, j, i) = inoder4_itor(indexgt) - 1
                  end do

               else
                  if (ielem_types_faces(i, l) .eq. 5) then
                     do j = 1, 4
                        indexgt = node_final_index(ielem_nodes_faces(i, l, j))
                        ielem_nodes_faces_v(l, j, i) = inoder4_itor(indexgt) - 1
                     end do
                  end if
                  if (ielem_types_faces(i, l) .eq. 6) then
                     do j = 1, 3
                        indexgt = node_final_index(ielem_nodes_faces(i, l, j))
                        ielem_nodes_faces_v(l, j, i) = inoder4_itor(indexgt) - 1

                     end do
                  end if
               end if
            end do

         end if

      end do

      do i = 1, kmaxe

         do l = 1, ielem_ifca(i)
            if (dimensiona .eq. 2) then
               do j = 1, 2
                  ielem_nodes_faces(i, l, j) = node_final_index(ielem_nodes_faces(i, l, j))

               end do

            else
               if (ielem_types_faces(i, l) .eq. 5) then
                  do j = 1, 4
                     ielem_nodes_faces(i, l, j) = node_final_index(ielem_nodes_faces(i, l, j))
                  end do
               end if
               if (ielem_types_faces(i, l) .eq. 6) then
                  do j = 1, 3
                     ielem_nodes_faces(i, l, j) = node_final_index(ielem_nodes_faces(i, l, j))
                  end do
               end if

            end if
         end do
      end do

      deallocate (dinoder, ndlc_array1, list_nout)
      call local_nodes_release()

      if (tecplot .eq. 3) then

         if (dimensiona .eq. 3) then

            allocate (el_connect(1:kmaxe, 1:8))
            do i = 1, kmaxe
               if (ielem_ishape(i) .eq. 1) then !hexa
                  el_connect(i, 1:8) = ielem_nodes(1:8, i)
               end if
               if (ielem_ishape(i) .eq. 2) then !tetra
                  el_connect(i, 1:2) = ielem_nodes(1:2, i)
                  el_connect(i, 3) = ielem_nodes(3, i)
                  el_connect(i, 4) = ielem_nodes(3, i)
                  el_connect(i, 5) = ielem_nodes(4, i)
                  el_connect(i, 6) = ielem_nodes(4, i)
                  el_connect(i, 7) = ielem_nodes(4, i)
                  el_connect(i, 8) = ielem_nodes(4, i)
               end if
               if (ielem_ishape(i) .eq. 3) then !pyramid
                  el_connect(i, 1:5) = ielem_nodes(1:5, i)
                  el_connect(i, 6) = ielem_nodes(5, i)
                  el_connect(i, 7) = ielem_nodes(5, i)
                  el_connect(i, 8) = ielem_nodes(5, i)
               end if
               if (ielem_ishape(i) .eq. 4) then !prism
                  el_connect(i, 1:3) = ielem_nodes(1:3, i)
                  el_connect(i, 4) = ielem_nodes(3, i)
                  el_connect(i, 5:7) = ielem_nodes(4:6, i)
                  el_connect(i, 8) = ielem_nodes(6, i)
               end if

            end do

         end if

      end if
!array el_connect(index1,indices 1:8)
!first index is the element index
!second index varies from 1:8 for all the vertices of this element (connectivity list)
!for paraview the numbering might require switching (from 1 to number of nodes----> 0  to number of nodes-1)

!inoder4_cord(1:3,1:number of nodes (kmaxn)) holds the coordinates for each point
!kmaxn is global across all modules
!kmaxe must be set as equal to xmpielrank(n)
!this is shown in outwritepara3dbp (p stands for partitioned mesh writing)

   end subroutine fix_nodes_local

   subroutine checkpointv4(n)
!> @brief
!> this subroutine is writing the checkpointing files
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella
      real, allocatable, dimension(:) :: valuesa, valuess
      real, allocatable, dimension(:, :) :: xbin
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj, igfs
      real, dimension(1:nof_variables) :: leftv
      real :: mp_pinfl, gammal
      character(len=20) :: proc, restfile, proc3
      real, allocatable, dimension(:) :: igint, tgint
      ! rank 0 assembles a global-size array here: not available with 64-bit global IDs
      if (big_mesh_ids) return
      kmaxe = xmpielrank(n)
      igfs = t

#ifdef xpu
!$omp target update from(u_c_val)
#endif

      write (proc3, fmt='(i10)') igfs
      restfile = "REST_"//trim(adjustl(proc3))//".dat" !//trim(adjustl(proc4))

      icpuid = n

      if (n .eq. 0) then
         open (1086, file=restfile, form='unformatted', status='replace', action='write')
      end if

      kmaxe = xmpielrank(n)

      dumg = kmaxe

      call mpi_barrier(mpi_comm_world, ierror) !not needed

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

      deallocate (icell)

      if (n .eq. 0) then
         allocate (valuesa(imaxp * isize))
         allocate (xbin(imaxe, nof_variables + turbulenceequations + passivescalar))
         valuesa = zero
      end if

      allocate (valuess(imaxp)); valuess = zero

      do jj = 1, nof_variables
         do i = 1, kmaxe
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            valuess(i) = leftv(jj)
         end do
         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i), jj) = valuesa(i)
               end if
            end do
         end if

      end do

!   call mpi_barrier(mpi_comm_world,ierror)

      if (n .eq. 0) then

         do i = 1, imaxe
            write (1086) xbin(i, 1:nof_variables)
         end do

         deallocate (xbin, icella, valuesa)
         close (1086)
      end if

      deallocate (valuess)

   end subroutine checkpointv4

   subroutine checkpointv3(n)
!> @brief
!> this subroutine is writing the checkpointing files
      implicit none
      integer, intent(in) :: n
      integer, allocatable, dimension(:) :: icell, icella
      real, allocatable, dimension(:) :: valuesa, valuess
      real, allocatable, dimension(:, :) :: xbin
      integer :: i, k, kmaxe, j, jk, icpuid, nvar, imaxp, dumg, duml, jj
      character(len=20) :: proc, restfile, proc3
      real, allocatable, dimension(:) :: igint, tgint
      ! rank 0 assembles a global-size array here: not available with 64-bit global IDs
      if (big_mesh_ids) return
      kmaxe = xmpielrank(n)

      restfile = "CORD.dat"

      icpuid = n

      if (n .eq. 0) then
         open (1086, file=restfile, form='unformatted', status='replace', action='write')
      end if

      kmaxe = xmpielrank(n)

      dumg = kmaxe

      call mpi_barrier(mpi_comm_world, ierror) !not needed

      call mpi_allreduce(dumg, duml, 1, mpi_integer, mpi_max, mpi_comm_world, ierror)
      imaxp = duml

      allocate (icell(imaxp))
      icell = 0

      do i = 1, kmaxe
         icell(i) = ielem_ihexgl(i)
      end do

      if (n .eq. 0) then
         allocate (icella(imaxp * isize))
         icella = 0

      else
         allocate (icella(1))

      end if

      call mpi_gather(icell, imaxp, mpi_integer, icella, imaxp, mpi_integer, 0, mpi_comm_world, ierror)

      deallocate (icell)

      if (n .eq. 0) then
         allocate (valuesa(imaxp * isize))

         allocate (xbin(imaxe, 3))
         valuesa = zero
      else
         allocate (valuesa(1), xbin(1, 3))

      end if

      allocate (valuess(imaxp)); valuess = zero

      do jj = 1, 3
         do i = 1, kmaxe
            if (jj .eq. 1) then
               valuess(i) = ielem_xxc(i)
            end if
            if (jj .eq. 2) then
               valuess(i) = ielem_yyc(i)
            end if
            if (jj .eq. 3) then
               valuess(i) = ielem_zzc(i)
            end if
         end do
         call mpi_gather(valuess, imaxp, mpi_double_precision, valuesa, imaxp, mpi_double_precision, 0, mpi_comm_world, ierror)

         if (n .eq. 0) then
            do i = 1, imaxp * isize
               if (icella(i) .gt. 0) then
                  xbin(icella(i), jj) = valuesa(i)
               end if
            end do
         end if

      end do

      call mpi_barrier(mpi_comm_world, ierror)

      if (n .eq. 0) then

         do i = 1, imaxe
            write (1086) xbin(i, 1:3)
         end do

         close (1086)
      end if

      deallocate (xbin, icella, valuesa)

      deallocate (valuess)

      call mpi_barrier(mpi_comm_world, ierror) !not needed

   end subroutine checkpointv3

   subroutine troubled_history
      implicit none
      integer :: i, j, k, traj1, traj2, traj3, traj4, kmaxe, writeid, writeconf
      real :: win1, win2, win3, win4, post, post1, post2, post3, post4

      kmaxe = xmpielrank(n)

!$omp barrier
!$omp master
      post1 = 0
      traj1 = 0
      pos_l(:) = zero
      pos_g(:) = zero
      ipos_l(:) = 0
      ipos_g(:) = 0
      ipos_l1 = 0;
      ipos_l2 = 0
      pos_l1 = zero
!$omp end master
!$omp barrier

      if (mood .gt. 0) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i) reduction(+:ipos_l1, ipos_l2) &
!$omp& map(always, tofrom: ipos_l1, ipos_l2) &
!$omp& map(alloc: ielem_mood_o) &
!$omp& firstprivate(iorder) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:ipos_l1, ipos_l2) &
!$omp& private(i)
#endif
         do i = 1, kmaxe
            if (ielem_mood_o(i) .lt. (iorder + 1)) then
               ipos_l1 = ipos_l1 + 1
            end if
            if (ielem_mood_o(i) .eq. 1) then
               ipos_l2 = ipos_l2 + 1
            end if
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp barrier
!$omp master
         ipos_l(1) = ipos_l1
         ipos_l(2) = ipos_l2
         call mpi_allreduce(ipos_l(1:2), ipos_g(1:2), 2, mpi_integer, mpi_sum, mpi_comm_world, ierror)

         pos_g(1) = ipos_g(1)
         pos_g(2) = ipos_g(2)
         pos_g(1) = (pos_g(1) / imaxe) * 100
         pos_g(2) = (pos_g(2) / imaxe) * 100

         if (n .eq. 0) then
            open (70, file='troubled.dat', form='formatted', action='write', position='append')
            write (70, '(e14.7,1x,e14.7,1x,e14.7)') t, pos_g(1), pos_g(2)
            close (70)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
!$omp end master
!$omp barrier

      else

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i) reduction(+:pos_l1) &
!$omp& map(always, tofrom: pos_l1) &
!$omp& map(alloc: ielem_condition) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:pos_l1) &
!$omp& private(i)
#endif
         do i = 1, kmaxe
            pos_l1 = pos_l1 + ielem_condition(i)
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp barrier
!$omp master

         pos_l(1) = pos_l1
         call mpi_allreduce(pos_l(1), pos_g(1), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)

         if (n .eq. 0) then
            open (70, file='troubled.dat', form='formatted', action='write', position='append')
            write (70, '(e14.7,1x,e14.7,1x,e14.7)') t, (pos_g(1) / imaxe) * 100.0
            close (70)
         end if

         call mpi_barrier(mpi_comm_world, ierror)
!$omp end master
!$omp barrier

      end if

   end subroutine troubled_history

   subroutine reduced_history
      implicit none
      integer :: i, j, k, traj1, traj2, traj3, traj4, kmaxe, writeid, writeconf, tempint
      real :: win1, win2, win3, win4, post, post1, post2, post3, post4

      kmaxe = xmpielrank(n)

!$omp barrier
!$omp master
      post1 = 0
      traj1 = 0
      pos_l(1) = zero
      pos_g(1) = zero
      pos_l1 = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, tempint) reduction(+:pos_l1) &
!$omp& map(always, tofrom: pos_l1) &
!$omp& map(alloc: ielem_reduce) &
!$omp& firstprivate(kmaxe)
#else
!$omp do private(tempint) reduction(+:pos_l1) &
!$omp& private(i)
#endif
      do i = 1, kmaxe
         tempint = 0
         if (ielem_reduce(i) .ge. 1) then
            tempint = 1
         end if
         pos_l1 = pos_l1 + tempint
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp barrier
!$omp master

      pos_l(1) = pos_l1
      call mpi_allreduce(pos_l(1), pos_g(1), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)

      if (n .eq. 0) then
         open (70, file='reduced.dat', form='formatted', action='write', position='append')
         write (70, '(e14.7,1x,e14.7)') t, (pos_g(1) / imaxe) * 100.0
         close (70)
      end if

      call mpi_barrier(mpi_comm_world, ierror)

!$omp end master
!$omp barrier

   end subroutine reduced_history

   subroutine filtered_history
      implicit none
      integer :: i, j, k, traj1, traj2, traj3, traj4, kmaxe, writeid, writeconf, countfd
      real :: win1, win2, win3, win4, post, post1, post2, post3, post4

      kmaxe = xmpielrank(n)

!$omp barrier
!$omp master
      post1 = 0
      traj1 = 0
      pos_l(:) = zero
      pos_g(:) = zero
      pos_l1 = zero
      pos_l2 = zero
      pos_l3 = zero
      pos_l4 = zero
!$omp end master
!$omp barrier

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i) reduction(+:pos_l1, pos_l2, pos_l3, pos_l4) &
!$omp& map(always, tofrom: pos_l1, pos_l2, pos_l3, pos_l4) &
!$omp& map(alloc: ielem_er, ielem_er1, ielem_er2, ielem_filtered) &
!$omp& firstprivate(kmaxe)
#else
!$omp do reduction(+:pos_l1, pos_l2, pos_l3, pos_l4) &
!$omp& private(i)
#endif
      do i = 1, kmaxe
         pos_l1 = pos_l1 + ielem_filtered(i)
         pos_l3 = pos_l3 + ielem_er(i)
         pos_l2 = pos_l2 + ielem_er1(i)
         pos_l4 = pos_l4 + ielem_er2(i)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

!$omp barrier
!$omp master

      pos_l(1) = pos_l1
      pos_l(2) = pos_l2
      pos_l(3) = pos_l3
      pos_l(4) = pos_l4

      call mpi_allreduce(pos_l(1), pos_g(1), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
      post1 = (pos_g(1) / imaxe) * 100.0

      call mpi_allreduce(pos_l(2), pos_g(2), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
      post2 = (pos_g(2) / imaxe)

      call mpi_allreduce(pos_l(3), pos_g(3), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
      post3 = (pos_g(3) / imaxe)

      call mpi_allreduce(pos_l(4), pos_g(4), 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierror)
      post4 = (pos_g(4) / imaxe)

      if (n .eq. 0) then
         open (70, file='filtered.dat', form='formatted', action='write', position='append')
         write (70, '(e14.7,1x,e14.7,1x,e14.7,1x,e14.7,1x,e14.7)') t, post1, post2, post3, post4
         close (70)
      end if

      call mpi_barrier(mpi_comm_world, ierror)

!$omp end master
!$omp barrier

   end subroutine filtered_history

   ! writesols is disabled; retained below for reference.
!   subroutine writesols(n)
!      implicit none
!      integer, intent(in) :: n
!      integer :: i, j, k, facex, ngp
!      real :: pix
!      real :: leftv(1)
!      real :: coord_gqp(1:2), rd
!
!      pix = 4.00 * atan(1.00)
!
!      do i = 1, xmpielrank(n)
!         write (500 + n, *) "element id", ielem_ihexgl(i)
!         do facex = 1, ielem_ifca(i)
!            write (500 + n, *) "face", facex
!            do ngp = 1, qp_line
!               write (500 + n, *) "gqp", ngp
!               !get gqp coords
!               coord_gqp(1:2) = rec_qpoints_p(i, facex, ngp, 1:2)
!
!               !compute function
!
!               leftv(1) = 0.00
!               if (sqrt(((coord_gqp(1) - 0.250)**2) + ((coord_gqp(2) - 0.50)**2)) .le. 0.15) then
!                  rd = (1.00 / 0.150) * sqrt(((coord_gqp(1) - 0.250)**2) + ((coord_gqp(2) - 0.50)**2))
!
!                  leftv(1) = 0.250 * (1.00 + cos(pix * min(rd, 1.00)))
!               end if
!
!               if (sqrt(((coord_gqp(1) - 0.50)**2) + ((coord_gqp(2) - 0.250)**2)) .le. 0.15) then
!
!                  rd = (1.00 / 0.150) * sqrt(((coord_gqp(1) - 0.50)**2) + ((coord_gqp(2) - 0.250)**2))
!                  leftv(1) = 1.00 - rd
!               end if
!
!               if (sqrt(((coord_gqp(1) - 0.50)**2) + ((coord_gqp(2) - 0.750)**2)) .le. 0.15) then
!
!                  rd = (1.00 / 0.150) * sqrt(((coord_gqp(1) - 0.50)**2) + ((coord_gqp(2) - 0.750)**2))
!                  if ((abs(coord_gqp(1) - 0.5) .ge. 0.0250) .or. (coord_gqp(2) .gt. 0.85)) then
!
!                     leftv(1) = 1.00
!                  else
!
!                     leftv(1) = 0.00
!
!                  end if
!               end if
!
!               write (500 + n, *) leftv(1), rec_uleft(i, 1, facex, ngp)
!               u_e_val(i, 1, 1) = leftv(1)
!               u_c_val(i, 1, 1) = rec_uleft(i, 1, facex, ngp)
!
!            end do
!         end do
!      end do
!
!   end subroutine writesols

   subroutine gpu_to_host_vol
      implicit none
#ifdef xpu
      if (allocated(u_ct_val)) then
!$omp target update from(u_ct_val)
      end if
      if (allocated(u_c_val)) then
!$omp target update from(u_c_val)
      end if
      if (allocated(ielem_mood_o)) then
!$omp target update from(ielem_mood_o)
      end if
      if (allocated(ielem_reduce)) then
!$omp target update from(ielem_reduce)
      end if
      if (allocated(ielem_hybscheme)) then
!$omp target update from(ielem_hybscheme)
      end if
      if (allocated(ielem_troubled)) then
!$omp target update from(ielem_troubled)
      end if
      if (allocated(ielem_vortex)) then
!$omp target update from(ielem_vortex)
      end if
      if (allocated(ielem_wcx)) then
!$omp target update from(ielem_wcx)
      end if

#endif

   end subroutine gpu_to_host_vol

   subroutine gpu_to_host_vol_av
      implicit none
#ifdef xpu
      if (allocated(u_ct_val)) then
!$omp target update from(u_ct_val)
      end if
      if (allocated(u_c_val)) then
!$omp target update from(u_c_val)
      end if
      if (allocated(u_c_rms)) then
!$omp target update from(u_c_rms)
      end if
      if (allocated(u_c_avg)) then
!$omp target update from(u_c_avg)
      end if
      if (allocated(u_w_avg)) then
!$omp target update from(u_w_avg)
      end if

#endif
      ! 3D: Favre stresses from the raw moments, for every averaged output and checkpoint
      call averaging_derive_3d
   end subroutine gpu_to_host_vol_av

   subroutine gpu_to_host_surf
      implicit none

#ifdef xpu
      if (allocated(rec_grads)) then
!$omp target update from(rec_grads)
      end if
      if (itestcase .eq. 4) then
         if (allocated(rec_uleft)) then
!$omp target update from(rec_uleft)
         end if
         if (allocated(rec_uleft_dg)) then
!$omp target update from(rec_uleft_dg)
         end if
         if (allocated(rec_uleftturb)) then
!$omp target update from(rec_uleftturb)
         end if
         ! Face gradients (incl. temperature) used by heat_x/heat_x2d for q_heat.
         if (allocated(rec_uleftv)) then
!$omp target update from(rec_uleftv)
         end if
      end if

#endif

   end subroutine gpu_to_host_surf

   subroutine gpu_to_host_surf_av
      implicit none

#ifdef xpu
      if (allocated(rec_gradsav)) then
!$omp target update from(rec_gradsav)
      end if
      if (allocated(u_w_avg)) then
!$omp target update from(u_w_avg)
      end if
      if (allocated(u_c_avg)) then
!$omp target update from(u_c_avg)
      end if
      if (allocated(u_c_val)) then
!$omp target update from(u_c_val)
      end if

#endif

   end subroutine gpu_to_host_surf_av

end module io
