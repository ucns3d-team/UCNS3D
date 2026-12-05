module recon
   use mesh_local_nodes
   use declaration
   use derivatives
   use library
   use transform
   use local
   use lapck
   use gradients
   use basis
   implicit none
   real, parameter :: realgas_trace_fraction = 1.0e-8
   ! Smallest mass fraction used as the scale of the species reconstruction-jump test in checksol/checksolx.
   ! A species below this level is a trace: a relative jump of it says nothing about the flow, and testing it
   ! against a near-zero scale switches cells to first order on rounding-level differences.
   real, parameter :: realgas_species_jump_fraction = 1.0e-3

contains

   subroutine clear_rec_uleft_for_weno(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, l, ngp, iqp, iex, kmaxe, nextra

      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& firstprivate(kmaxe, dimensiona, qp_quad, qp_triangle, qp_line, nof_variables, zero) &
!$omp& map(alloc: rec_uleft, ielem_ifca, ielem_types_faces) &
!$omp& private(i, l, ngp, iqp, iex)
#else
!$omp do private(i, l, ngp, iqp, iex)
#endif
      do i = 1, kmaxe
         if ((iweno .eq. 2) .and. (ielem_troubled(i) .ne. 1)) cycle
         do l = 1, ielem_ifca(i)
            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if
            do ngp = 1, iqp
               do iex = 1, nof_variables
                  rec_uleft(i, iex, l, ngp) = zero
               end do
            end do
         end do
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      nextra = turbulenceequations + passivescalar
      if ((nextra .gt. 0) .and. allocated(rec_uleftturb)) then
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& firstprivate(kmaxe, nextra) &
!$omp& firstprivate(dimensiona, qp_quad, qp_triangle, qp_line, zero) &
!$omp& map(alloc: rec_uleftturb, ielem_ifca, ielem_types_faces) &
!$omp& private(i, l, ngp, iqp, iex)
#else
!$omp do private(i, l, ngp, iqp, iex)
#endif
         do i = 1, kmaxe
            if ((iweno .eq. 2) .and. (ielem_troubled(i) .ne. 1)) cycle
            do l = 1, ielem_ifca(i)
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  do iex = 1, nextra
                     rec_uleftturb(i, iex, l, ngp) = zero
                  end do
               end do
            end do
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
      end if

   end subroutine clear_rec_uleft_for_weno

   subroutine average_stresses(n)
      implicit none
!> @brief
!> subroutine for calling the computation of the average shear stresses
      integer, intent(in) :: n
      integer :: ii, i, iconsidered
      integer :: number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(iconsidered, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(n, nof_interior) &
!$omp& map(alloc: el_int, ielem_idegfree, ielem_inumneighbours) &
!$omp& private(ii) &
!$omp& map(alloc: gamma_in, ielem_faceanglex, ielem_faceangley, ielem_ifca, ielem_ineigh, ielem_surf, ielem_totvolume) &
!$omp& map(alloc: mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradsav, rg_hzero, rg_molm) &
!$omp& map(alloc: rg_thetag, u_c_val)
#else
!$omp do private(iconsidered, i, number_of_dog, number_of_nei) &
!$omp& private(ii)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         iconsidered = i
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         call compute_gradients_inner_mean_ggs_viscous_av(n, iconsidered, number_of_dog, number_of_nei)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(iconsidered, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(n, nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_idegfree, ielem_inumneighbours) &
!$omp& private(ii) &
!$omp& map(alloc: catalytic_con, gamma_in, halo_offset, ibound_icode, ielem_faceanglex, ielem_faceangley) &
!$omp& map(alloc: ielem_ibounds, ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_nodes_faces, ielem_surf) &
!$omp& map(alloc: ielem_totvolume, ielem_types_faces, ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf) &
!$omp& map(alloc: mp_r_in, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradsav, rec_ihexl, rec_ihexn, rec_local, rec_mrf) &
!$omp& map(alloc: rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val)
#else
!$omp do private(iconsidered, i, number_of_dog, number_of_nei) &
!$omp& private(ii)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         iconsidered = i
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         call compute_gradients_mix_mean_ggs_viscous_av(n, iconsidered, number_of_dog, number_of_nei)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine average_stresses

   subroutine store_element_vertices(i, nnd, vext)
!> @brief
!> Add the nodes of one face (already in the transformed reconstruction coordinates of cell i) to the list of
!> distinct vertices of that cell, rec_vpoints. Nodes shared between faces are stored once.
      implicit none
      integer, intent(in) :: i, nnd
      real, dimension(1:8, 1:dimensiona), intent(in) :: vext
      integer :: k, m, nv
      real :: tol2, d2
      logical :: found
      ! tolerance from the size of this face in the transformed space
      tol2 = zero
      do k = 2, nnd
         tol2 = max(tol2, sum((vext(k, 1:dimensiona) - vext(1, 1:dimensiona))**2))
      end do
      tol2 = 1.0e-16 * tol2
      nv = rec_nvpoints(i)
      do k = 1, nnd
         found = .false.
         do m = 1, nv
            d2 = sum((rec_vpoints(i, m, 1:dimensiona) - vext(k, 1:dimensiona))**2)
            if (d2 .le. tol2) found = .true.
         end do
         if ((.not. found) .and. (nv .lt. size(rec_vpoints, 2))) then
            nv = nv + 1
            rec_vpoints(i, nv, 1:dimensiona) = vext(k, 1:dimensiona)
         end if
      end do
      rec_nvpoints(i) = nv
   end subroutine store_element_vertices

   subroutine memory_fast(n)
      !> @brief
      !> subroutine for storing the gaussian quadrature points at the cell interfaces
      implicit none
      integer :: mm_i
      integer :: mm_j
      real :: mm_old(1:3)
      integer, intent(in) :: n
      integer :: i, k, kmaxe, idummy, l, nnd, iqp, ngp, iex
      integer :: iconsidered, facex, pointx
      real, dimension(1:dimensiona, 1:numberofpoints2) :: qpoints2d
      real, dimension(1:numberofpoints2) :: wequa2d
      real, dimension(1:8, 1:dimensiona) :: vext, nodes_list
      real, dimension(1:dimensiona) :: pox, poy, poz
      real, dimension(3) :: rotvec

      kmaxe = xmpielrank(n)

      allocate (rec_qpoints(1:kmaxe, max_faces, numberofpoints2, 1:dimensiona)); rec_qpoints = zero
      if (limiter_points .eq. 1) then
         ! distinct vertices of each element in the same transformed coordinates as rec_qpoints
         allocate (rec_vpoints(1:kmaxe, 1:8, 1:dimensiona)); rec_vpoints = zero
         allocate (rec_nvpoints(1:kmaxe)); rec_nvpoints = 0
      end if

!   if (initcond.gt.100000)allocate(rec_qpoints_p(1:kmaxe,max_faces,numberofpoints2,1:dimensiona)); rec_qpoints = zero

      allocate (rec_mrf(1:kmaxe)); rec_mrf = 0
      if (srfg == 1) then
         allocate (rec_rpoints(max_faces, numberofpoints2, 1:dimensiona, 1:kmaxe)); rec_rpoints = zero
         allocate (rec_rotvel(1:kmaxe, max_faces, numberofpoints2, 1:dimensiona)); rec_rotvel = zero
      end if
      if (mrf == 1) then
         ! keep both; your original code allocated them under mrf too
         if (.not. allocated(rec_rpoints)) then
            allocate (rec_rpoints(max_faces, numberofpoints2, 1:dimensiona, 1:kmaxe)); rec_rpoints = zero
         end if
         if (.not. allocated(rec_rotvel)) then
            allocate (rec_rotvel(1:kmaxe, max_faces, numberofpoints2, 1:dimensiona)); rec_rotvel = zero
         end if
         allocate (rec_mrf_origin(1:kmaxe, 1:3)); rec_mrf_origin = zero
         allocate (rec_mrf_velocity(1:kmaxe, 1:3)); rec_mrf_velocity = zero
      end if

      if (dimensiona == 3) then

         do i = 1, kmaxe
            iconsidered = i

            do l = 1, ielem_ifca(i)
               idummy = 0

               if ((iperiodicity == 1) .and. (ielem_interior(i) == 1)) then
                  if (ielem_ibounds(i, l) > 0) then
                     if ((ibound_icode(ielem_ibounds(i, l)) == 5) .or. (ibound_icode(ielem_ibounds(i, l)) == 50)) then
                        idummy = 1
                     end if
                  end if

                  if (ielem_types_faces(i, l) == 5) then
                     iqp = qp_quad
                     nnd = 4
                     if (idummy == 0) then
                        do k = 1, nnd
                           vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                        end do
                     else
                        facex = l
                        call coordinates_face_period1(n, iconsidered, facex, vext, nodes_list)
                     end if
                     call quadraturequad3d(n, igqrules, vext, qpoints2d, wequa2d)
                  else
                     iqp = qp_triangle
                     nnd = 3
                     if (idummy == 0) then
                        do k = 1, nnd
                           vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                        end do
                     else
                        facex = l
                        call coordinates_face_period1(n, iconsidered, facex, vext, nodes_list)
                     end if
                     call quadraturetriang(n, igqrules, vext, qpoints2d, wequa2d)
                  end if

               else
                  if (ielem_types_faces(i, l) == 5) then
                     iqp = qp_quad
                     nnd = 4
                     do k = 1, nnd
                        vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                     end do
                     call quadraturequad3d(n, igqrules, vext, qpoints2d, wequa2d)
                  else
                     iqp = qp_triangle
                     nnd = 3
                     do k = 1, nnd
                        vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                     end do
                     call quadraturetriang(n, igqrules, vext, qpoints2d, wequa2d)
                  end if
               end if

               do ngp = 1, iqp
                  if (srfg == 1) then
                     rec_rpoints(l, ngp, 1:3, i) = qpoints2d(1:3, ngp)
                     pox(1:3) = rec_rpoints(l, ngp, 1:3, i) - srf_origin(1:3)
                     poy(1:3) = srf_velocity(1:3)
                     call vect_function(pox, poy, rotvec)
                     rec_rotvel(i, l, ngp, 1) = rotvec(1)
                     rec_rotvel(i, l, ngp, 2) = rotvec(2)
                     rec_rotvel(i, l, ngp, 3) = rotvec(3)
                  end if

                  if (mrf == 1) then
                     rec_rpoints(l, ngp, 1:3, i) = qpoints2d(1:3, ngp)
                     pox(1) = ielem_xxc(i); pox(2) = ielem_yyc(i); pox(3) = ielem_zzc(i)
                     poy(1:3) = rec_rpoints(l, ngp, 1:3, i)
                     facex = l
                     pointx = ngp
                     call mrfswitch(n, iconsidered, facex, pointx, pox, poy)
                  end if
               end do
            end do

            ! --- store qpoints in reference space ---
            do l = 1, ielem_ifca(i)
               idummy = 0

               if ((iperiodicity == 1) .and. (ielem_interior(i) == 1)) then
                  if (ielem_ibounds(i, l) > 0) then
                     if ((ibound_icode(ielem_ibounds(i, l)) == 5) .or. (ibound_icode(ielem_ibounds(i, l)) == 50)) then
                        idummy = 1
                     end if
                  end if

                  if (ielem_types_faces(i, l) == 5) then
                     iqp = qp_quad
                     nnd = 4
                     if (idummy == 0) then
                        do k = 1, nnd
                           vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                           do mm_j = 1, 3
                              mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                           end do
                           do mm_i = 1, 3
                              vext(k, mm_i) = zero
                              do mm_j = 1, 3
                                 vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                              end do
                           end do
                        end do
                     else
                        facex = l
                        call coordinates_face_period1(n, iconsidered, facex, vext, nodes_list)
                        do k = 1, nnd
                           do mm_j = 1, 3
                              mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                           end do
                           do mm_i = 1, 3
                              vext(k, mm_i) = zero
                              do mm_j = 1, 3
                                 vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                              end do
                           end do
                        end do
                     end if
                     call quadraturequad3d(n, igqrules, vext, qpoints2d, wequa2d)
                  else
                     iqp = qp_triangle
                     nnd = 3
                     if (idummy == 0) then
                        do k = 1, nnd
                           vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                           do mm_j = 1, 3
                              mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                           end do
                           do mm_i = 1, 3
                              vext(k, mm_i) = zero
                              do mm_j = 1, 3
                                 vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                              end do
                           end do
                        end do
                     else
                        facex = l
                        call coordinates_face_period1(n, iconsidered, facex, vext, nodes_list)
                        do k = 1, nnd
                           do mm_j = 1, 3
                              mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                           end do
                           do mm_i = 1, 3
                              vext(k, mm_i) = zero
                              do mm_j = 1, 3
                                 vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                              end do
                           end do
                        end do
                     end if
                     call quadraturetriang(n, igqrules, vext, qpoints2d, wequa2d)
                  end if

               else
                  if (ielem_types_faces(i, l) == 5) then
                     iqp = qp_quad
                     nnd = 4
                     do k = 1, nnd
                        vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                        do mm_j = 1, 3
                           mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                        end do
                        do mm_i = 1, 3
                           vext(k, mm_i) = zero
                           do mm_j = 1, 3
                              vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                           end do
                        end do
                     end do
                     call quadraturequad3d(n, igqrules, vext, qpoints2d, wequa2d)
                  else
                     iqp = qp_triangle
                     nnd = 3
                     do k = 1, nnd
                        vext(k, 1:3) = node_coords(ielem_nodes_faces(i, l, k))
                        do mm_j = 1, 3
                           mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                        end do
                        do mm_i = 1, 3
                           vext(k, mm_i) = zero
                           do mm_j = 1, 3
                              vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                           end do
                        end do
                     end do
                     call quadraturetriang(n, igqrules, vext, qpoints2d, wequa2d)
                  end if
               end if

               ! vext holds the nodes of this face in the transformed coordinates (periodic shift included)
               if (limiter_points .eq. 1) call store_element_vertices(i, nnd, vext)
               do ngp = 1, iqp
                  rec_qpoints(i, l, ngp, 1:3) = qpoints2d(1:3, ngp)
               end do
            end do
         end do

      else
         ! ------------------- 2d -------------------
         do i = 1, kmaxe
            iconsidered = i

            do l = 1, ielem_ifca(i)

               idummy = 0

               if ((iperiodicity == 1) .and. (ielem_interior(i) == 1)) then
                  if (ielem_ibounds(i, l) > 0) then
                     if ((ibound_icode(ielem_ibounds(i, l)) == 5) .or. (ibound_icode(ielem_ibounds(i, l)) == 50)) then
                        idummy = 1
                     end if
                  end if

                  iqp = qp_line
                  nnd = 2
                  if (idummy == 0) then
                     do k = 1, nnd
                        vext(k, 1:2) = node_coords(ielem_nodes_faces(i, l, k))
                        do mm_j = 1, 2
                           mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                        end do
                        do mm_i = 1, 2
                           vext(k, mm_i) = zero
                           do mm_j = 1, 2
                              vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                           end do
                        end do
                     end do
                  else
                     facex = l
                     call coordinates_face_period2d1(n, iconsidered, facex, vext, nodes_list)
                     do k = 1, nnd
                        do mm_j = 1, 2
                           mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                        end do
                        do mm_i = 1, 2
                           vext(k, mm_i) = zero
                           do mm_j = 1, 2
                              vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                           end do
                        end do
                     end do
                  end if
                  call quadratureline(n, igqrules, vext, qpoints2d, wequa2d)

               else
                  iqp = qp_line
                  nnd = 2

!               if (initcond.gt.100000)then
!
!
!               do k = 1, nnd
!                 vext(k,1:2) = dinoder(ielem_nodes_faces(l,k,i))%CORD(1:dims)
! !                 vext(k,1:2) = explicit_matrix_product(rec_invccjac(:,:,i), vext(k,1:2) - rec_vext_ref(1:2,i))
!               end do
!               call quadratureline(n, igqrules, vext, qpoints2d, wequa2d)
!
!
!               do ngp = 1, iqp
!               rec_qpoints_p(i,l,ngp,1:2) = qpoints2d(1:2,ngp)
!             end do

                  do k = 1, nnd
                     vext(k, 1:2) = node_coords(ielem_nodes_faces(i, l, k))
                     do mm_j = 1, 2
                        mm_old(mm_j) = vext(k, mm_j) - rec_vext_ref(i, mm_j)
                     end do
                     do mm_i = 1, 2
                        vext(k, mm_i) = zero
                        do mm_j = 1, 2
                           vext(k, mm_i) = vext(k, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                        end do
                     end do
                  end do
                  call quadratureline(n, igqrules, vext, qpoints2d, wequa2d)

               end if

               if (limiter_points .eq. 1) call store_element_vertices(i, nnd, vext)
               do ngp = 1, iqp
                  rec_qpoints(i, l, ngp, 1:2) = qpoints2d(1:2, ngp)
               end do
            end do
         end do
      end if

   end subroutine memory_fast

   subroutine extrapolate_bound_linear(n, du, facex, pointx, iconsidered)
      implicit none
!> @brief
!> Pointwise extrapolation for the linear reconstruction using a single increment vector.
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, facex, pointx, iconsidered
      real, intent(in) :: du(1:nof_variables + turbulenceequations + passivescalar) ! size = NVTOT
      real :: mp_pinfl, gammal
      real, dimension(1:gpu_max_nvar) :: leftv

      if (wenwrt .eq. 3) then
         leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)
         call cons2prim(n, leftv, mp_pinfl, gammal)
         leftv(1:nof_variables) = leftv(1:nof_variables) + du(1:nof_variables)
         call prim2cons(n, leftv)
         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = leftv(1:nof_variables)
      else
         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = (u_c_val(iconsidered, 1, 1:nof_variables) + du(1:nof_variables))
      end if

      if ((turbulenceequations + passivescalar) .ge. 1) then
         rec_uleftturb(iconsidered, 1:turbulenceequations + passivescalar, facex, pointx) = &
            & (u_ct_val(iconsidered, 1, 1:turbulenceequations + passivescalar) + &
            & du(nof_variables + 1:nof_variables + turbulenceequations + passivescalar))
      end if

   end subroutine extrapolate_bound_linear

   subroutine extrapolate_bound_muscl(n, du, facex, pointx, iconsidered, slope)
      implicit none
!> @brief
!> Pointwise MUSCL extrapolation using a single increment vector (no usol/psi storage).
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, facex, pointx, iconsidered
      real, intent(in) :: du(1:nof_variables + turbulenceequations + passivescalar) ! size = nvtot (cons + turb + passive)
      real, intent(in) :: slope(1:nof_variables + turbulenceequations + passivescalar) ! same size as du
      real, dimension(1:gpu_max_nvar) :: leftv
      real :: mp_pinfl, gammal

      if (wenwrt .eq. 3) then
         leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)
         call cons2prim(n, leftv, mp_pinfl, gammal)
         leftv(1:nof_variables) = leftv(1:nof_variables) + du(1:nof_variables) * slope(1:nof_variables)
         if (realgas == 1) call close_realgas_trace_species(leftv)
         call prim2cons(n, leftv)
         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = leftv(1:nof_variables)
      else
         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = &
            & (u_c_val(iconsidered, 1, 1:nof_variables) + du(1:nof_variables) * slope(1:nof_variables))
      end if

      if ((turbulenceequations + passivescalar) .ge. 1) then
         rec_uleftturb(iconsidered, 1:turbulenceequations + passivescalar, facex, pointx) = &
            & (u_ct_val(iconsidered, 1, 1:turbulenceequations + passivescalar) + &
            & du(nof_variables + 1:nof_variables + turbulenceequations + passivescalar) * &
            & slope(nof_variables + 1:nof_variables + turbulenceequations + passivescalar))
      end if

   end subroutine extrapolate_bound_muscl

   subroutine close_realgas_trace_species(q)
      ! Primitive reconstruction treats species separately. Balance only a trace-sized
      ! closure residual in the largest species, before rebuilding total energy.
      implicit none
#ifdef xpu
!$omp declare target
#endif
      real, intent(inout) :: q(nof_variables)
      integer :: k, largest, first_species
      real :: sumy, correction
      first_species = dimensiona + 4
      sumy = 0.0e0; largest = first_species
      do k = first_species, nof_variables
         if (q(k) /= q(k) .or. q(k) < 0.0e0 .or. q(k) > 1.0e0) return
         if (q(k) > q(largest)) largest = k
         sumy = sumy + q(k)
      end do
      correction = 1.0e0 - sumy
      if (abs(correction) > realgas_trace_fraction) return
      if (q(largest) + correction < 0.0e0 .or. q(largest) + correction > 1.0e0) return
      q(largest) = q(largest) + correction
   end subroutine close_realgas_trace_species

   subroutine cp_reconstruction_cweno(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif

      integer :: kbasis
      integer, intent(in) :: iconsidered
      real :: divbyzero
      integer :: power

      integer :: i, l, ngp, iqp, ll, ll2, k, j, iex
      integer :: iadmis, n_faces, ideg_local, icompwrt
      integer :: ideg_max
      real :: lwcx1, ax, ay, az
      real :: tau_weno, sumomega
      real :: mp_pinfl, gammal
      real :: lamc(1:gpu_max_typesten), lambdaal(1:gpu_max_typesten), omegaatilde(1:gpu_max_typesten), omegaal(1:gpu_max_typesten)
      real :: smooth(1:gpu_max_typesten)
      real :: resvec(1:gpu_max_nvar)
      real :: leftv(1:gpu_max_nvar)
      real :: inv_lamc1

      real :: phi(1:gpu_max_dof)

      ! gra0 scratch
      real :: gra0(1:gpu_max_dof)

      ! WENO weights needed later
      real :: weno(1:gpu_max_nvar, 1:gpu_max_typesten)

      ! -------------------------
      ! Setup
      ! -------------------------
      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg_local = idegfree
      lwcx1 = ielem_linc(i)
      divbyzero = 1.0e-6
      power = 4

      ! Linear weights (lamc) depend only on element, not variable
      lamc(1) = (1.00 - (1.00 / lwcx1))
      if (iadmis > 1) then
         lamc(2:iadmis) = (1.00 - lamc(1)) / real(iadmis - 1)
      end if
      inv_lamc1 = 1.00 / lamc(1)

      ! -------------------------
      ! Compute WENO weights per variable
      ! -------------------------
      do iex = 1, nof_variables

         smooth(1:iadmis) = 0.00
         omegaatilde(1:iadmis) = 0.00
         omegaal(1:iadmis) = 0.00

         ! ---- build gra0(:)  ----
         ! For this cell and variable, subtract weighted compact gradients from the central gradient.
         gra0(1:ideg_local) = rec_gradients(i, 1, 1:ideg_local, iex)
         do ll = 2, iadmis
            do k = 1, idegfree2
               gra0(k) = gra0(k) - lamc(ll) * rec_gradientsc(i, ll, k, iex)
            end do
         end do
         gra0(1:ideg_local) = inv_lamc1 * gra0(1:ideg_local)

         ! ---- smoothness indicator for ll=1  ----
         smooth(1) = 0.00
         do j = 1, ideg_local
            do k = 1, ideg_local
               smooth(1) = smooth(1) + gra0(j) * rec_indicator(i, j, k) * gra0(k)
            end do
         end do

         ! ---- smoothness indicators for ll>=2  ----
         do ll = 2, iadmis
            smooth(ll) = 0.00
            do j = 1, idegfree2
               do k = 1, idegfree2
                  smooth(ll) = smooth(ll) + rec_gradientsc(i, ll, j, iex) * rec_indicatorc(i, j, k) * rec_gradientsc(i, ll, k, iex)
               end do
            end do
         end do

         ! ---- lambda ----
         lambdaal(1:iadmis) = lamc(1:iadmis)

         ! ---- omega tilde ----
         if (wenoz .eq. 1) then
            tau_weno = 0.00
            do ll = 1, iadmis
               tau_weno = tau_weno + abs(smooth(1) - smooth(ll))
            end do
            if (iadmis > 1) tau_weno = tau_weno / real(iadmis - 1)

            do ll = 1, iadmis
               omegaatilde(ll) = lambdaal(ll) * (1.00 + (tau_weno / (divbyzero + smooth(ll)))**4)
            end do
         else
            do ll = 1, iadmis
               omegaatilde(ll) = lambdaal(ll) / ((divbyzero + smooth(ll))**4)
            end do
         end if

         ! ---- normalize ----
         sumomega = 0.00
         do ll = 1, iadmis
            sumomega = sumomega + omegaatilde(ll)
         end do

         do ll = 1, iadmis
            omegaal(ll) = omegaatilde(ll) / sumomega
            weno(iex, ll) = omegaal(ll)
         end do

         if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)

      end do

      ! -------------------------
      ! Reconstruction
      ! -------------------------
      do l = 1, n_faces
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, nof_variables
               rec_uleft(iconsidered, iex, l, ngp) = 0.00
            end do
         end do
      end do
      if (dg .eq. 1) dg2fv(i, 1:ideg_local, :) = 0.00

      do ll = 1, iadmis

         do l = 1, n_faces

            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               resvec(:) = 0.00

               if (ll .ne. 1) then
                  ! ---- low-order basis (degree idegfree2) -> phi(1:idegfree2) ----

                  if (dimensiona .eq. 3) then
                     do kbasis = 1, idegfree2
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, iorder2, i, idegfree2, 1, kbasis)
                     end do
                  else
                     do kbasis = 1, idegfree2
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, iorder2, i, idegfree2, 1, kbasis)
                     end do
                  end if

                  do k = 1, idegfree2
                     do iex = 1, nof_variables
                        resvec(iex) = resvec(iex) + phi(k) * rec_gradientsc(i, ll, k, iex)
                     end do
                  end do

               else
                  ! ---- full-order basis (degree ideg_local) -> phi(1:ideg_local) ----

                  if (dimensiona .eq. 3) then
                     do kbasis = 1, ideg_local
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg_local, 0, kbasis)
                     end do
                  else
                     do kbasis = 1, ideg_local
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg_local, 0, kbasis)
                     end do
                  end if

                  ! Combine central and compact polynomial contributions using inv_lamc1.
                  do iex = 1, nof_variables
                     ! Central-stencil contribution.
                     do k = 1, ideg_local
                        resvec(iex) = resvec(iex) + phi(k) * rec_gradients(i, 1, k, iex)
                     end do

                     ! Subtract the weighted compact-stencil contributions.
                     do ll2 = 2, iadmis
                        do k = 1, idegfree2
                           resvec(iex) = resvec(iex) - lamc(ll2) * phi(k) * rec_gradientsc(i, ll2, k, iex)
                        end do
                     end do

                     resvec(iex) = inv_lamc1 * resvec(iex)
                  end do

               end if

               if (wenwrt .eq. 3) then
                  leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)
                  call cons2prim(n, leftv, mp_pinfl, gammal)
                  rec_uleft(iconsidered, 1:nof_variables, l, ngp) = &
                     & rec_uleft(iconsidered, 1:nof_variables, l, ngp) + &
                     & ((leftv(1:nof_variables) + resvec(1:nof_variables)) * weno(1:nof_variables, ll))
               else
                  rec_uleft(iconsidered, 1:nof_variables, l, ngp) = &
                     & rec_uleft(iconsidered, 1:nof_variables, l, ngp) + &
                     & (u_c_val(iconsidered, 1, 1:nof_variables) + resvec(1:nof_variables)) * weno(1:nof_variables, ll)
               end if

            end do
         end do

         ! -------------------------
         ! DG accumulation (on-the-fly; ll==1 uses gra0 scratch per variable)
         ! -------------------------
         if (dg .eq. 1) then
            if (ll .eq. 1) then
               do iex = 1, nof_variables
                  gra0(1:ideg_local) = rec_gradients(i, 1, 1:ideg_local, iex)
                  do ll2 = 2, iadmis
                     do k = 1, idegfree2
                        gra0(k) = gra0(k) - lamc(ll2) * rec_gradientsc(i, ll2, k, iex)
                     end do
                  end do
                  gra0(1:ideg_local) = inv_lamc1 * gra0(1:ideg_local)

                  dg2fv(i, 1:ideg_local, iex) = dg2fv(i, 1:ideg_local, iex) + gra0(1:ideg_local) * weno(iex, 1)
               end do
            else
               do iex = 1, nof_variables
                  dg2fv(i, 1:idegfree2, iex) = dg2fv(i, 1:idegfree2, iex) + rec_gradientsc(i, ll, 1:idegfree2, iex) * weno(iex, ll)
               end do
            end if
         end if

      end do

      ! -------------------------
      ! Convert to conservative if requested
      ! -------------------------
      if (wenwrt .eq. 3) then
         do l = 1, n_faces
            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp
               leftv(1:nof_variables) = rec_uleft(i, 1:nof_variables, l, ngp)
               if (realgas == 1) call close_realgas_trace_species(leftv)
               call prim2cons(n, leftv)
               rec_uleft(i, 1:nof_variables, l, ngp) = leftv(1:nof_variables)
            end do
         end do
      end if


   end subroutine cp_reconstruction_cweno

   subroutine cp_reconstruction_cweno_acc25(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, kmaxe, l, ngp, iqp, ll, ll2, k, j, iex
      integer :: iadmis, n_faces, ideg_local, degree, zpow, ypow, xpow, kk, ktail, ip
      integer :: dbg_i, dbg_l, dbg_ngp, dbg_iqp, dbg_unit
      integer :: dbg_k, dbg_j, dbg_iex, dbg_ll
      integer :: dbg_degree, dbg_zpow, dbg_ypow, dbg_xpow, dbg_ip, dbg_kk, dbg_ktail
      real :: lwcx1, divbyzero, inv_lamc1, tau_weno, sumomega
      real :: denom, denom2, denom4, ratio, ratio2, ratio4
      real :: ax, ay, az, volinv
      real :: raw_basis, phik, xterm, yterm, zterm

      kmaxe = xmpielrank(n)
#ifdef xpu

      !$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
      !$omp& firstprivate(n, kmaxe, nof_variables, dimensiona, dg, idegfree, idegfree2) &
      !$omp& firstprivate(iorder2, qp_quad, qp_triangle, qp_line, lwci1, wenoz, zero) &
      !$omp& map(alloc: xmpielrank, ielem_admis, ielem_ifca, ielem_idegfree, ielem_linc) &
      !$omp& map(alloc: rec_gradients, rec_gradientsc, rec_indicator, rec_indicatorc, ielem_wcx) &
      !$omp& map(alloc: ielem_types_faces, rec_uleft, dg2fv, rec_qpoints, u_c_val) &
      !$omp& map(alloc: ielem_iorder, rec_volume, integ_basis_value, integ_basis_valuec) &
      !$omp& private(i, l, ngp, iqp, ll, ll2, k, j, iex, iadmis, n_faces, ideg_local) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, lwcx1, divbyzero, inv_lamc1) &
      !$omp& private(tau_weno, sumomega, denom, denom2, denom4, ratio, ratio2, ratio4) &
      !$omp& private(ax, ay, az, volinv, raw_basis, phik, xterm, yterm, zterm)
#else
      !$omp do private(i, l, ngp, iqp, ll, ll2, k, j, iex, iadmis, n_faces, ideg_local) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, lwcx1, divbyzero, inv_lamc1) &
      !$omp& private(tau_weno, sumomega, denom, denom2, denom4, ratio, ratio2, ratio4) &
      !$omp& private(ax, ay, az, volinv, raw_basis, phik, xterm, yterm, zterm)
#endif
      do i = 1, kmaxe
         if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) then
         block
            real :: lamc(1:gpu_max_typesten)
            real :: lambdaal(1:gpu_max_typesten)
            real :: omegaatilde(1:gpu_max_typesten)
            real :: omegaal(1:gpu_max_typesten)
            real :: smooth(1:gpu_max_typesten)
            real :: weno(1:gpu_max_nvar, 1:gpu_max_typesten)
            real :: gra0(1:gpu_max_dof)
            real :: resvec(1:gpu_max_nvar)

            iadmis = ielem_admis(i)
            n_faces = ielem_ifca(i)
            ideg_local = ielem_idegfree(i)
            lwcx1 = lwci1
            ielem_linc(i) = lwcx1
            divbyzero = 1.0e-6
            volinv = 1.00 / rec_volume(1, 1, i)

            lamc(1) = 1.00 - (1.00 / lwcx1)
            do ll = 2, gpu_max_typesten
               lamc(ll) = zero
            end do
            if (iadmis .gt. 1) then
               do ll = 2, iadmis
                  lamc(ll) = (1.00 - lamc(1)) / real(iadmis - 1)
               end do
            end if
            inv_lamc1 = 1.00 / lamc(1)

            do ll = 1, gpu_max_typesten
               lambdaal(ll) = zero
               do iex = 1, nof_variables
                  weno(iex, ll) = zero
               end do
            end do
            do ll = 1, iadmis
               lambdaal(ll) = lamc(ll)
            end do

            do iex = 1, nof_variables
               do ll = 1, gpu_max_typesten
                  smooth(ll) = zero
                  omegaatilde(ll) = zero
                  omegaal(ll) = zero
               end do

               do k = 1, ideg_local
                  gra0(k) = rec_gradients(i, 1, k, iex)
               end do
               do ll = 2, iadmis
                  do k = 1, idegfree2
                     gra0(k) = gra0(k) - lamc(ll) * rec_gradientsc(i, ll, k, iex)
                  end do
               end do
               do k = 1, ideg_local
                  gra0(k) = gra0(k) * inv_lamc1
               end do

               smooth(1) = zero
               do j = 1, ideg_local
                  do k = 1, ideg_local
                     smooth(1) = smooth(1) + gra0(j) * rec_indicator(i, j, k) * gra0(k)
                  end do
               end do

               do ll = 2, iadmis
                  smooth(ll) = zero
                  do j = 1, idegfree2
                     do k = 1, idegfree2
                        smooth(ll) = smooth(ll) + rec_gradientsc(i, ll, j, iex) * rec_indicatorc(i, j, k) * rec_gradientsc(i, &
                           & ll, k, &
                           & iex)
                     end do
                  end do
               end do

               if (wenoz .eq. 1) then
                  tau_weno = zero
                  do ll = 1, iadmis
                     tau_weno = tau_weno + abs(smooth(1) - smooth(ll))
                  end do
                  if (iadmis .gt. 1) tau_weno = tau_weno / real(iadmis - 1)
                  do ll = 1, iadmis
                     denom = divbyzero + smooth(ll)
                     ratio = tau_weno / denom
                     ratio2 = ratio * ratio
                     ratio4 = ratio2 * ratio2
                     omegaatilde(ll) = lambdaal(ll) * (1.00 + ratio4)
                  end do
               else
                  do ll = 1, iadmis
                     denom = divbyzero + smooth(ll)
                     denom2 = denom * denom
                     denom4 = denom2 * denom2
                     omegaatilde(ll) = lambdaal(ll) / denom4
                  end do
               end if

               sumomega = zero
               do ll = 1, iadmis
                  sumomega = sumomega + omegaatilde(ll)
               end do
               do ll = 1, iadmis
                  omegaal(ll) = omegaatilde(ll) / sumomega
                  weno(iex, ll) = omegaal(ll)
               end do
               if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)
            end do

            do l = 1, n_faces
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  do iex = 1, nof_variables
                     rec_uleft(i, iex, l, ngp) = zero
                  end do
               end do
            end do

            if (dg .eq. 1) then
               do k = 1, ideg_local
                  do iex = 1, nof_variables
                     dg2fv(i, k, iex) = zero
                  end do
               end do
            end if

            do ll = 1, iadmis
               do l = 1, n_faces
                  if (dimensiona .eq. 3) then
                     if (ielem_types_faces(i, l) .eq. 5) then
                        iqp = qp_quad
                     else
                        iqp = qp_triangle
                     end if
                  else
                     iqp = qp_line
                  end if

                  do ngp = 1, iqp
                     ax = rec_qpoints(i, l, ngp, 1)
                     ay = rec_qpoints(i, l, ngp, 2)
                     az = zero
                     if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

                     do iex = 1, nof_variables
                        resvec(iex) = zero
                     end do

                     if (ll .ne. 1) then
                        kk = 0
                        if (dimensiona .eq. 3) then
                           do degree = 1, iorder2
                              do zpow = 0, degree
                                 zterm = 1.00
                                 do ip = 1, zpow
                                    zterm = zterm * az
                                 end do
                                 do ypow = 0, degree - zpow
                                    xpow = degree - zpow - ypow
                                    kk = kk + 1
                                    if (kk .le. idegfree2) then
                                       xterm = 1.00
                                       do ip = 1, xpow
                                          xterm = xterm * ax
                                       end do
                                       yterm = 1.00
                                       do ip = 1, ypow
                                          yterm = yterm * ay
                                       end do
                                       raw_basis = xterm * yterm * zterm
                                       phik = raw_basis - integ_basis_valuec(i, kk) * volinv
                                       do iex = 1, nof_variables
                                          resvec(iex) = resvec(iex) + phik * rec_gradientsc(i, ll, kk, iex)
                                       end do
                                    end if
                                 end do
                              end do
                           end do
                        else
                           do degree = 1, iorder2
                              do ypow = 0, degree
                                 xpow = degree - ypow
                                 kk = kk + 1
                                 if (kk .le. idegfree2) then
                                    xterm = 1.00
                                    do ip = 1, xpow
                                       xterm = xterm * ax
                                    end do
                                    yterm = 1.00
                                    do ip = 1, ypow
                                       yterm = yterm * ay
                                    end do
                                    raw_basis = xterm * yterm
                                    phik = raw_basis - integ_basis_valuec(i, kk) * volinv
                                    do iex = 1, nof_variables
                                       resvec(iex) = resvec(iex) + phik * rec_gradientsc(i, ll, kk, iex)
                                    end do
                                 end if
                              end do
                           end do
                        end if
                        do ktail = kk + 1, idegfree2
                           phik = -integ_basis_valuec(i, ktail) * volinv
                           do iex = 1, nof_variables
                              resvec(iex) = resvec(iex) + phik * rec_gradientsc(i, ll, ktail, iex)
                           end do
                        end do
                     else
                        kk = 0
                        if (dimensiona .eq. 3) then
                           do degree = 1, ielem_iorder(i)
                              do zpow = 0, degree
                                 zterm = 1.00
                                 do ip = 1, zpow
                                    zterm = zterm * az
                                 end do
                                 do ypow = 0, degree - zpow
                                    xpow = degree - zpow - ypow
                                    kk = kk + 1
                                    if (kk .le. ideg_local) then
                                       xterm = 1.00
                                       do ip = 1, xpow
                                          xterm = xterm * ax
                                       end do
                                       yterm = 1.00
                                       do ip = 1, ypow
                                          yterm = yterm * ay
                                       end do
                                       raw_basis = xterm * yterm * zterm
                                       phik = raw_basis - integ_basis_value(i, kk) * volinv
                                       do iex = 1, nof_variables
                                          resvec(iex) = resvec(iex) + phik * rec_gradients(i, 1, kk, iex)
                                       end do
                                       if (kk .le. idegfree2) then
                                          do ll2 = 2, iadmis
                                             do iex = 1, nof_variables
                                                resvec(iex) = resvec(iex) - lamc(ll2) * phik * rec_gradientsc(i, ll2, kk, iex)
                                             end do
                                          end do
                                       end if
                                    end if
                                 end do
                              end do
                           end do
                        else
                           do degree = 1, ielem_iorder(i)
                              do ypow = 0, degree
                                 xpow = degree - ypow
                                 kk = kk + 1
                                 if (kk .le. ideg_local) then
                                    xterm = 1.00
                                    do ip = 1, xpow
                                       xterm = xterm * ax
                                    end do
                                    yterm = 1.00
                                    do ip = 1, ypow
                                       yterm = yterm * ay
                                    end do
                                    raw_basis = xterm * yterm
                                    phik = raw_basis - integ_basis_value(i, kk) * volinv
                                    do iex = 1, nof_variables
                                       resvec(iex) = resvec(iex) + phik * rec_gradients(i, 1, kk, iex)
                                    end do
                                    if (kk .le. idegfree2) then
                                       do ll2 = 2, iadmis
                                          do iex = 1, nof_variables
                                             resvec(iex) = resvec(iex) - lamc(ll2) * phik * rec_gradientsc(i, ll2, kk, iex)
                                          end do
                                       end do
                                    end if
                                 end if
                              end do
                           end do
                        end if
                        do ktail = kk + 1, ideg_local
                           phik = -integ_basis_value(i, ktail) * volinv
                           do iex = 1, nof_variables
                              resvec(iex) = resvec(iex) + phik * rec_gradients(i, 1, ktail, iex)
                           end do
                           if (ktail .le. idegfree2) then
                              do ll2 = 2, iadmis
                                 do iex = 1, nof_variables
                                    resvec(iex) = resvec(iex) - lamc(ll2) * phik * rec_gradientsc(i, ll2, ktail, iex)
                                 end do
                              end do
                           end if
                        end do

                        do iex = 1, nof_variables
                           resvec(iex) = resvec(iex) * inv_lamc1
                        end do
                     end if

                     do iex = 1, nof_variables
                        rec_uleft(i, iex, l, ngp) = rec_uleft(i, iex, l, ngp) + (u_c_val(i, 1, iex) + resvec(iex)) * weno(iex, ll)
                     end do
                  end do
               end do

               if (dg .eq. 1) then
                  if (ll .eq. 1) then
                     do iex = 1, nof_variables
                        do k = 1, ideg_local
                           gra0(k) = rec_gradients(i, 1, k, iex)
                        end do
                        do ll2 = 2, iadmis
                           do k = 1, idegfree2
                              gra0(k) = gra0(k) - lamc(ll2) * rec_gradientsc(i, ll2, k, iex)
                           end do
                        end do
                        do k = 1, ideg_local
                           dg2fv(i, k, iex) = dg2fv(i, k, iex) + (gra0(k) * inv_lamc1 * weno(iex, 1))
                        end do
                     end do
                  else
                     do iex = 1, nof_variables
                        do k = 1, idegfree2
                           dg2fv(i, k, iex) = dg2fv(i, k, iex) + rec_gradientsc(i, ll, k, iex) * weno(iex, ll)
                        end do
                     end do
                  end if
               end if
            end do
         end block
         end if
      end do
#ifdef xpu
      !$omp end target teams distribute parallel do
#else
      !$omp end do
#endif
   end subroutine cp_reconstruction_cweno_acc25

   subroutine cp_reconstruction_weno_acc2(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, kmaxe, l, ngp, iqp, ll, k, j, iex
      integer :: iadmis, n_faces, ideg_local, degree, zpow, ypow, xpow, kk, ktail, ip
      real :: lwcx1, divbyzero, sumomega, denom
      real :: ax, ay, az, volinv
      real :: raw_basis, phik, xterm, yterm, zterm

      kmaxe = xmpielrank(n)
#ifdef xpu

      !$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
      !$omp& firstprivate(n, kmaxe, nof_variables, dimensiona, dg, qp_quad, qp_triangle, qp_line) &
      !$omp& firstprivate(lwci1, zero) &
      !$omp& map(alloc: xmpielrank) &
      !$omp& map(alloc: u_c_val, rec_uleft, dg2fv, ielem_wcx) &
      !$omp& map(alloc: ielem_admis, ielem_ifca, ielem_linc, ielem_types_faces) &
      !$omp& map(alloc: ielem_iorder, ielem_idegfree) &
      !$omp& map(alloc: rec_qpoints, rec_gradients, rec_indicator) &
      !$omp& map(alloc: rec_volume, integ_basis_value) &
      !$omp& private(i, l, ngp, iqp, ll, k, j, iex, iadmis, n_faces, ideg_local) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, lwcx1, divbyzero, sumomega, denom) &
      !$omp& private(ax, ay, az, volinv, raw_basis, phik, xterm, yterm, zterm)
#else
      !$omp do private(i, l, ngp, iqp, ll, k, j, iex, iadmis, n_faces, ideg_local) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, lwcx1, divbyzero, sumomega, denom) &
      !$omp& private(ax, ay, az, volinv, raw_basis, phik, xterm, yterm, zterm)
#endif
      do i = 1, kmaxe
         if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) then
         block
            real :: lambdaal(1:gpu_max_typesten)
            real :: omegaatilde(1:gpu_max_typesten)
            real :: omegaal(1:gpu_max_typesten)
            real :: smooth(1:gpu_max_typesten)
            real :: weno(1:gpu_max_nvar, 1:gpu_max_typesten)
            real :: resvec(1:gpu_max_nvar)

            iadmis = ielem_admis(i)
            n_faces = ielem_ifca(i)
            ideg_local = ielem_idegfree(i)
            lwcx1 = ielem_linc(i)
            if (lwcx1 .eq. zero) lwcx1 = lwci1
            ielem_linc(i) = lwcx1
            divbyzero = 1.0e-6
            volinv = 1.00 / rec_volume(1, 1, i)

            do iex = 1, nof_variables
               do ll = 1, gpu_max_typesten
                  smooth(ll) = zero
                  omegaatilde(ll) = zero
                  omegaal(ll) = zero
                  lambdaal(ll) = zero
                  weno(iex, ll) = zero
               end do

               do ll = 1, iadmis
                  smooth(ll) = zero
                  do j = 1, ideg_local
                     do k = 1, ideg_local
                        smooth(ll) = smooth(ll) + rec_gradients(i, ll, j, iex) * rec_indicator(i, j, k) * rec_gradients(i, &
                           & ll, k, iex)
                     end do
                  end do
               end do

               do ll = 1, iadmis
                  lambdaal(ll) = 1.00
               end do
               lambdaal(1) = lwcx1

               do ll = 1, iadmis
                  denom = divbyzero + smooth(ll)
                  denom = denom * denom * denom * denom
                  omegaatilde(ll) = lambdaal(ll) / denom
               end do

               sumomega = zero
               do ll = 1, iadmis
                  sumomega = sumomega + omegaatilde(ll)
               end do

               do ll = 1, iadmis
                  omegaal(ll) = omegaatilde(ll) / sumomega
                  weno(iex, ll) = omegaal(ll)
               end do
               if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)
            end do

            do l = 1, n_faces
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  do iex = 1, nof_variables
                     rec_uleft(i, iex, l, ngp) = zero
                  end do
               end do
            end do

            if (dg .eq. 1) then
               do k = 1, ideg_local
                  do iex = 1, nof_variables
                     dg2fv(i, k, iex) = zero
                  end do
               end do
            end if

            do ll = 1, iadmis
               do l = 1, n_faces
                  if (dimensiona .eq. 3) then
                     if (ielem_types_faces(i, l) .eq. 5) then
                        iqp = qp_quad
                     else
                        iqp = qp_triangle
                     end if
                  else
                     iqp = qp_line
                  end if

                  do ngp = 1, iqp
                     ax = rec_qpoints(i, l, ngp, 1)
                     ay = rec_qpoints(i, l, ngp, 2)
                     az = zero
                     if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

                     do iex = 1, nof_variables
                        resvec(iex) = zero
                     end do

                     kk = 0
                     if (dimensiona .eq. 3) then
                        do degree = 1, ielem_iorder(i)
                           do zpow = 0, degree
                              zterm = 1.00
                              do ip = 1, zpow
                                 zterm = zterm * az
                              end do
                              do ypow = 0, degree - zpow
                                 xpow = degree - zpow - ypow
                                 kk = kk + 1
                                 if (kk .le. ideg_local) then
                                    xterm = 1.00
                                    do ip = 1, xpow
                                       xterm = xterm * ax
                                    end do
                                    yterm = 1.00
                                    do ip = 1, ypow
                                       yterm = yterm * ay
                                    end do
                                    raw_basis = xterm * yterm * zterm
                                    phik = raw_basis - integ_basis_value(i, kk) * volinv
                                    do iex = 1, nof_variables
                                       resvec(iex) = resvec(iex) + phik * rec_gradients(i, ll, kk, iex)
                                    end do
                                 end if
                              end do
                           end do
                        end do
                     else
                        do degree = 1, ielem_iorder(i)
                           do ypow = 0, degree
                              xpow = degree - ypow
                              kk = kk + 1
                              if (kk .le. ideg_local) then
                                 xterm = 1.00
                                 do ip = 1, xpow
                                    xterm = xterm * ax
                                 end do
                                 yterm = 1.00
                                 do ip = 1, ypow
                                    yterm = yterm * ay
                                 end do
                                 raw_basis = xterm * yterm
                                 phik = raw_basis - integ_basis_value(i, kk) * volinv
                                 do iex = 1, nof_variables
                                    resvec(iex) = resvec(iex) + phik * rec_gradients(i, ll, kk, iex)
                                 end do
                              end if
                           end do
                        end do
                     end if

                     do ktail = kk + 1, ideg_local
                        phik = -integ_basis_value(i, ktail) * volinv
                        do iex = 1, nof_variables
                           resvec(iex) = resvec(iex) + phik * rec_gradients(i, ll, ktail, iex)
                        end do
                     end do

                     do iex = 1, nof_variables
                        rec_uleft(i, iex, l, ngp) = rec_uleft(i, iex, l, ngp) + (u_c_val(i, 1, iex) + resvec(iex)) * weno(iex, ll)
                     end do
                  end do
               end do

               if (dg .eq. 1) then
                  do iex = 1, nof_variables
                     do k = 1, ideg_local
                        dg2fv(i, k, iex) = dg2fv(i, k, iex) + rec_gradients(i, ll, k, iex) * weno(iex, ll)
                     end do
                  end do
               end if
            end do
         end block
         end if
      end do
#ifdef xpu
      !$omp end target teams distribute parallel do
#else
      !$omp end do
#endif
   end subroutine cp_reconstruction_weno_acc2

   subroutine cp_reconstruction_cweno_turb(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif

      integer :: kbasis
      integer, intent(in) :: iconsidered
      real :: divbyzero
      integer :: power

      integer :: i, l, ngp, iqp, ll, ll2, k, j, iex
      integer :: iadmis, n_faces, ideg_local, icompwrt
      integer :: ideg_max
      real :: lwcx1, ax, ay, az
      real :: tau_weno, sumomega
      real :: lamc(1:gpu_max_typesten), lambdaal(1:gpu_max_typesten), omegaatilde(1:gpu_max_typesten), omegaal(1:gpu_max_typesten)
      real :: smooth(1:gpu_max_typesten)
      real :: resvec(1:gpu_max_extra_transport)
      real :: leftv(1:gpu_max_extra_transport)
      real :: inv_lamc1

      real :: phi(1:gpu_max_dof)

      ! gra0 scratch
      real :: gra0(1:gpu_max_dof)

      ! WENO weights needed later
      real :: weno(1:gpu_max_extra_transport, 1:gpu_max_typesten)

      ! -------------------------
      ! Setup
      ! -------------------------
      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg_local = idegfree
      lwcx1 = ielem_linc(i)

      divbyzero = 1.0e-6
      power = 4

      ! Linear weights (lamc) depend only on element, not variable
      lamc(1) = (1.00 - (1.00 / lwcx1))
      if (iadmis > 1) then
         lamc(2:iadmis) = (1.00 - lamc(1)) / real(iadmis - 1)
      end if
      inv_lamc1 = 1.00 / lamc(1)

      ! -------------------------
      ! Compute WENO weights per variable
      ! -------------------------
      do iex = 1, turbulenceequations + passivescalar

         smooth(1:iadmis) = 0.00
         omegaatilde(1:iadmis) = 0.00
         omegaal(1:iadmis) = 0.00

         ! ---- build gra0(:)  ----
         ! For this cell and variable, subtract weighted compact gradients from the central gradient.
         gra0(1:ideg_local) = rec_gradients2(i, 1, 1:ideg_local, iex)
         do ll = 2, iadmis
            do k = 1, idegfree2
               gra0(k) = gra0(k) - lamc(ll) * rec_gradientsc2(i, ll, k, iex)
            end do
         end do
         gra0(1:ideg_local) = inv_lamc1 * gra0(1:ideg_local)

         ! ---- smoothness indicator for ll=1  ----
         smooth(1) = 0.00
         do j = 1, ideg_local
            do k = 1, ideg_local
               smooth(1) = smooth(1) + gra0(j) * rec_indicator(i, j, k) * gra0(k)
            end do
         end do

         ! ---- smoothness indicators for ll>=2  ----
         do ll = 2, iadmis
            smooth(ll) = 0.00
            do j = 1, idegfree2
               do k = 1, idegfree2
                  smooth(ll) = smooth(ll) + rec_gradientsc2(i, ll, j, iex) * rec_indicatorc(i, j, k) * rec_gradientsc2(i, ll, k, &
                     & iex)
               end do
            end do
         end do

         ! ---- lambda ----
         lambdaal(1:iadmis) = lamc(1:iadmis)

         ! ---- omega tilde ----
         if (wenoz .eq. 1) then
            tau_weno = 0.00
            do ll = 1, iadmis
               tau_weno = tau_weno + abs(smooth(1) - smooth(ll))
            end do
            if (iadmis > 1) tau_weno = tau_weno / real(iadmis - 1)

            do ll = 1, iadmis
               omegaatilde(ll) = lambdaal(ll) * (1.00 + (tau_weno / (divbyzero + smooth(ll)))**4)
            end do
         else
            do ll = 1, iadmis
               omegaatilde(ll) = lambdaal(ll) / ((divbyzero + smooth(ll))**4)
            end do
         end if

         ! ---- normalize ----
         sumomega = 0.00
         do ll = 1, iadmis
            sumomega = sumomega + omegaatilde(ll)
         end do

         do ll = 1, iadmis
            omegaal(ll) = omegaatilde(ll) / sumomega
            weno(iex, ll) = omegaal(ll)
         end do

         if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)

      end do

      ! -------------------------
      ! Reconstruction
      ! -------------------------
      do l = 1, n_faces
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, turbulenceequations + passivescalar
               rec_uleftturb(i, iex, l, ngp) = 0.00
            end do
         end do
      end do
!   if (dg .eq. 1) dg2fv(i,1:ideg_local,:) = 0.00

      do ll = 1, iadmis

         do l = 1, n_faces

            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               resvec(:) = 0.00

               if (ll .ne. 1) then
                  ! ---- low-order basis (degree idegfree2) -> phi(1:idegfree2) ----

                  if (dimensiona .eq. 3) then
                     do kbasis = 1, idegfree2
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, iorder2, i, idegfree2, 1, kbasis)
                     end do
                  else
                     do kbasis = 1, idegfree2
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, iorder2, i, idegfree2, 1, kbasis)
                     end do
                  end if

                  do k = 1, idegfree2
                     do iex = 1, turbulenceequations + passivescalar
                        resvec(iex) = resvec(iex) + phi(k) * rec_gradientsc2(i, ll, k, iex)
                     end do
                  end do

               else
                  ! ---- full-order basis (degree ideg_local) -> phi(1:ideg_local) ----

                  if (dimensiona .eq. 3) then
                     do kbasis = 1, ideg_local
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg_local, 0, kbasis)
                     end do
                  else
                     do kbasis = 1, ideg_local
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg_local, 0, kbasis)
                     end do
                  end if

                  ! Combine central and compact polynomial contributions using inv_lamc1.
                  do iex = 1, turbulenceequations + passivescalar
                     ! Central-stencil contribution.
                     do k = 1, ideg_local
                        resvec(iex) = resvec(iex) + phi(k) * rec_gradients2(i, 1, k, iex)
                     end do

                     ! Subtract the weighted compact-stencil contributions.
                     do ll2 = 2, iadmis
                        do k = 1, idegfree2
                           resvec(iex) = resvec(iex) - lamc(ll2) * phi(k) * rec_gradientsc2(i, ll2, k, iex)
                        end do
                     end do

                     resvec(iex) = inv_lamc1 * resvec(iex)
                  end do

               end if

               call extrapolate_boundt(resvec, l, ngp, i, weno(:, ll))

            end do
         end do

      end do

   end subroutine cp_reconstruction_cweno_turb

   subroutine cp_reconstruction_weno_turb(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif

      integer :: kbasis
      integer, intent(in) :: iconsidered
      real :: divbyzero
      integer :: power

      integer :: i, l, ngp, iqp, ll, k, j, iex
      integer :: iadmis, n_faces, ideg_local, icompwrt
      real :: lwcx1, ax, ay, az
      real :: sumomega
      real :: lambdaal(1:gpu_max_typesten), omegaatilde(1:gpu_max_typesten), omegaal(1:gpu_max_typesten)
      real :: smooth(1:gpu_max_typesten)
      real :: resvec(1:gpu_max_extra_transport)
      real :: leftv(1:gpu_max_extra_transport)
      real :: weno(1:gpu_max_extra_transport, 1:gpu_max_typesten)

      real :: phi(1:gpu_max_dof)

      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg_local = idegfree
      lwcx1 = ielem_linc(i)

      divbyzero = 1.0e-6
      power = 4

      ! -------------------------
      ! WENO weights per variable (quadratic form on-the-fly)
      ! -------------------------
      do iex = 1, turbulenceequations + passivescalar

         smooth(1:iadmis) = 0.00
         omegaatilde(1:iadmis) = 0.00
         omegaal(1:iadmis) = 0.00

         do ll = 1, iadmis
            smooth(ll) = 0.00
            do j = 1, ideg_local
               do k = 1, ideg_local
                  smooth(ll) = smooth(ll) + rec_gradients2(i, ll, j, iex) * rec_indicator(i, j, k) * rec_gradients2(i, ll, k, iex)
               end do
            end do
         end do

         lambdaal(1:iadmis) = 1.00
         lambdaal(1) = lwcx1

         do ll = 1, iadmis
            omegaatilde(ll) = lambdaal(ll) / ((divbyzero + smooth(ll))**4)
         end do

         sumomega = 0.00
         do ll = 1, iadmis
            sumomega = sumomega + omegaatilde(ll)
         end do

         do ll = 1, iadmis
            omegaal(ll) = omegaatilde(ll) / sumomega
            weno(iex, ll) = omegaal(ll)
         end do

         if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)

      end do

      ! -------------------------
      ! Reconstruction (reuse phi)
      ! -------------------------
      do l = 1, n_faces
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, turbulenceequations + passivescalar
               rec_uleftturb(i, iex, l, ngp) = 0.00
            end do
         end do
      end do

      do ll = 1, iadmis

         do l = 1, n_faces

            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               icompwrt = 0
               if (dimensiona .eq. 3) then
                  do kbasis = 1, ideg_local
                     phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg_local, icompwrt, kbasis)
                  end do
               else
                  do kbasis = 1, ideg_local
                     phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg_local, icompwrt, kbasis)
                  end do
               end if

               resvec(:) = 0.00
               do k = 1, ideg_local
                  do iex = 1, turbulenceequations + passivescalar
                     resvec(iex) = resvec(iex) + phi(k) * rec_gradients2(i, ll, k, iex)
                  end do
               end do

               call extrapolate_boundt(resvec, l, ngp, i, weno(:, ll))

            end do
         end do

      end do

   end subroutine cp_reconstruction_weno_turb

   subroutine cp_reconstruction_weno(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif

      integer :: kbasis
      integer, intent(in) :: iconsidered
      real :: divbyzero
      integer :: power

      integer :: i, l, ngp, iqp, ll, k, j, iex
      integer :: iadmis, n_faces, ideg_local, icompwrt
      real :: lwcx1, ax, ay, az
      real :: sumomega
      real :: lambdaal(1:gpu_max_typesten), omegaatilde(1:gpu_max_typesten), omegaal(1:gpu_max_typesten)
      real :: smooth(1:gpu_max_typesten)
      real :: resvec(1:gpu_max_nvar)
      real :: leftv(1:gpu_max_nvar)
      real :: weno(1:gpu_max_nvar, 1:gpu_max_typesten)

      real :: phi(1:gpu_max_dof)

      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg_local = ielem_idegfree(i)
      lwcx1 = ielem_linc(i)

      divbyzero = 1.0e-6
      power = 4

      ! -------------------------
      ! WENO weights per variable (quadratic form on-the-fly)
      ! -------------------------
      do iex = 1, nof_variables

         smooth(1:iadmis) = 0.00
         omegaatilde(1:iadmis) = 0.00
         omegaal(1:iadmis) = 0.00

         do ll = 1, iadmis
            smooth(ll) = 0.00
            do j = 1, ideg_local
               do k = 1, ideg_local
                  smooth(ll) = smooth(ll) + rec_gradients(i, ll, j, iex) * rec_indicator(i, j, k) * rec_gradients(i, ll, k, iex)
               end do
            end do
         end do

         lambdaal(1:iadmis) = 1.00
         lambdaal(1) = lwcx1

         do ll = 1, iadmis
            omegaatilde(ll) = lambdaal(ll) / ((divbyzero + smooth(ll))**4)
         end do

         sumomega = 0.00
         do ll = 1, iadmis
            sumomega = sumomega + omegaatilde(ll)
         end do

         do ll = 1, iadmis
            omegaal(ll) = omegaatilde(ll) / sumomega
            weno(iex, ll) = omegaal(ll)
         end do

         if (iex .eq. 1) ielem_wcx(i) = weno(1, 1)

      end do

      ! -------------------------
      ! Reconstruction (reuse phi)
      ! -------------------------
      do l = 1, n_faces
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, nof_variables
               rec_uleft(i, iex, l, ngp) = 0.00
            end do
         end do
      end do
      if (dg .eq. 1) dg2fv(i, 1:ideg_local, :) = 0.00

      do ll = 1, iadmis

         do l = 1, n_faces

            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               icompwrt = 0
               if (dimensiona .eq. 3) then
                  do kbasis = 1, ideg_local
                     phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg_local, icompwrt, kbasis)
                  end do
               else
                  do kbasis = 1, ideg_local
                     phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg_local, icompwrt, kbasis)
                  end do
               end if

               resvec(:) = 0.00
               do k = 1, ideg_local
                  do iex = 1, nof_variables
                     resvec(iex) = resvec(iex) + phi(k) * rec_gradients(i, ll, k, iex)
                  end do
               end do

               call extrapolate_bound(resvec, l, ngp, i, weno(:, ll))

            end do
         end do

         if (dg .eq. 1) then
            do iex = 1, nof_variables
               dg2fv(i, 1:ideg_local, iex) = dg2fv(i, 1:ideg_local, iex) + rec_gradients(i, ll, 1:ideg_local, iex) * weno(iex, ll)
            end do
         end if

      end do

      ! -------------------------
      ! Convert to conservative
      ! -------------------------
      if (wenwrt .eq. 3) then
         do l = 1, n_faces
            if (dimensiona .eq. 3) then
               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if
            else
               iqp = qp_line
            end if

            do ngp = 1, iqp
               leftv(1:nof_variables) = rec_uleft(i, 1:nof_variables, l, ngp)
               if (realgas == 1) call close_realgas_trace_species(leftv)
               call prim2cons(n, leftv)
               rec_uleft(i, 1:nof_variables, l, ngp) = leftv(1:nof_variables)
            end do
         end do
      end if

   end subroutine cp_reconstruction_weno

   subroutine wenoweights_cons(n)
      implicit none
!> @brief
!> subroutine for weno type reconstruction in 3d
      integer, intent(in) :: n
      integer :: i, ii
      integer :: kmaxe
      kmaxe = xmpielrank(n)

      if (ees .eq. 5) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& firstprivate(adda, lwci1, kmaxe, n) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: adda_filter_strong, adda_filter_weak, dg2fv, gamma_in, ielem_admis, ielem_er, ielem_er1) &
!$omp& map(alloc: ielem_er1dt, ielem_er1er2, ielem_er2, ielem_er2dt, ielem_full, ielem_idegfree, ielem_ifca) &
!$omp& map(alloc: ielem_iorder, ielem_itotalpoints, ielem_lwcx2, ielem_totvolume, ielem_types_faces, ielem_wcx) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_janaf, mp_m, mp_pinf, mp_thigh_in) &
!$omp& map(alloc: mp_tlow_in, mp_tmid_in, qp_array_qp_weight, qp_array_x, qp_array_y, qp_array_z, rec_gradients) &
!$omp& map(alloc: rec_gradientsc, rec_indicator, rec_indicatorc, rec_qpoints, rec_uleft, rec_volume, rg_hzero) &
!$omp& map(alloc: rg_molm, u_c_val)
#else
!$omp do &
!$omp& private(i)
#endif
         do i = 1, kmaxe
            ielem_linc(i) = lwci1
            if (adda .eq. 1) call adda_filter(n, i)

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call cp_reconstruction_cweno(i)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      else

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& firstprivate(adda, lwci1, kmaxe, n) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: adda_filter_strong, adda_filter_weak, dg2fv, gamma_in, ielem_admis, ielem_er, ielem_er1) &
!$omp& map(alloc: ielem_er1dt, ielem_er1er2, ielem_er2, ielem_er2dt, ielem_full, ielem_idegfree, ielem_ifca) &
!$omp& map(alloc: ielem_iorder, ielem_itotalpoints, ielem_lwcx2, ielem_totvolume, ielem_types_faces, ielem_wcx) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_janaf, mp_m, mp_pinf, mp_thigh_in) &
!$omp& map(alloc: mp_tlow_in, mp_tmid_in, qp_array_qp_weight, qp_array_x, qp_array_y, qp_array_z, rec_gradients) &
!$omp& map(alloc: rec_indicator, rec_qpoints, rec_uleft, rec_volume, rg_hzero, rg_molm, u_c_val)
#else
!$omp do &
!$omp& private(i)
#endif
         do i = 1, kmaxe
            ielem_linc(i) = lwci1
            if (adda .eq. 1) call adda_filter(n, i)

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call cp_reconstruction_weno(i)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine wenoweights_cons

   subroutine wenoweights_turb(n)
      implicit none
!> @brief
!> subroutine for weno type reconstruction in 3d
      integer, intent(in) :: n
      integer :: i
      integer :: iconsidered, kmaxe
      kmaxe = xmpielrank(n)

      if (ees .eq. 5) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& private(iconsidered) &
!$omp& firstprivate(lwci1, kmaxe) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: ielem_admis, ielem_ifca, ielem_iorder, ielem_totvolume, ielem_types_faces, ielem_wcx) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, rec_gradients2, rec_gradientsc2) &
!$omp& map(alloc: rec_indicator, rec_indicatorc, rec_qpoints, rec_uleftturb, rec_volume, u_ct_val)
#else
!$omp do &
!$omp& private(i, iconsidered)
#endif
         do i = 1, kmaxe
            iconsidered = i
            ielem_linc(i) = lwci1

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call cp_reconstruction_cweno_turb(iconsidered)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      else

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& private(iconsidered) &
!$omp& firstprivate(lwci1, kmaxe) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: ielem_admis, ielem_ifca, ielem_iorder, ielem_totvolume, ielem_types_faces, ielem_wcx) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, rec_gradients2, rec_indicator) &
!$omp& map(alloc: rec_qpoints, rec_uleftturb, rec_volume, u_ct_val)
#else
!$omp do &
!$omp& private(i, iconsidered)
#endif
         do i = 1, kmaxe
            iconsidered = i
            ielem_linc(i) = lwci1

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call cp_reconstruction_weno_turb(iconsidered)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine wenoweights_turb

   subroutine extrapolate_bound(resvec, facex, pointx, iconsidered, weno)
      implicit none
!> @brief
!> subroutine for extrapolating the reconstructed solution at the cell interfaces
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: facex, pointx, iconsidered
      real, intent(in) :: weno(1:nof_variables)
      real, intent(in) :: resvec(1:nof_variables)
      real, dimension(1:gpu_max_nvar) :: leftv
      real :: mp_pinfl, gammal

      if (wenwrt .eq. 3) then ! accumulate primitive WENO state; caller converts after all stencil weights
         leftv(1:nof_variables) = u_c_val(iconsidered, 1, 1:nof_variables)
         call cons2prim(n, leftv, mp_pinfl, gammal)

         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = &
            & rec_uleft(iconsidered, 1:nof_variables, facex, pointx) + ((leftv(1:nof_variables) + resvec(1:nof_variables)) * &
            & weno(1:nof_variables))

      else
         rec_uleft(iconsidered, 1:nof_variables, facex, pointx) = &
            & rec_uleft(iconsidered, 1:nof_variables, facex, pointx) + &
            & (u_c_val(iconsidered, 1, 1:nof_variables) + resvec(1:nof_variables)) * weno(1:nof_variables)
      end if

   end subroutine extrapolate_bound

   subroutine extrapolate_boundt(resvec, facex, pointx, iconsidered, weno)
      implicit none
!> @brief
!> subroutine for extrapolating the reconstructed solution at the cell interfaces
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: facex, pointx, iconsidered
      real, intent(in) :: weno(turbulenceequations + passivescalar)
      real, intent(in) :: resvec(turbulenceequations + passivescalar)
      real :: mp_pinfl, gammal

      rec_uleftturb(iconsidered, 1:turbulenceequations + passivescalar, facex, pointx) = rec_uleftturb(iconsidered, &
         & 1:turbulenceequations + passivescalar, facex, pointx) &
         & + (u_ct_val(iconsidered, 1, 1:turbulenceequations + passivescalar) + resvec(1:turbulenceequations + passivescalar)) * &
         & weno(1:turbulenceequations + passivescalar)

   end subroutine extrapolate_boundt

   subroutine wenoweights_char(n)
      implicit none
!> @brief
!> subroutine for weno type reconstruction in 3d
      integer, intent(in) :: n
      integer :: ii, i, iconsidered, kmaxe
      kmaxe = xmpielrank(n)

      if (ees .eq. 5) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& private(iconsidered) &
!$omp& firstprivate(lwci1, kmaxe) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_admis, ielem_bleedn, ielem_faceanglex, ielem_faceangley, ielem_ibounds) &
!$omp& map(alloc: ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior, ielem_iorder) &
!$omp& map(alloc: ielem_nodes_faces, ielem_surf, ielem_totvolume, ielem_types_faces, ielem_walldist, inoder4_cord) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_a_in, mp_janaf, mp_m, mp_pinf) &
!$omp& map(alloc: mp_r_in, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradients, rec_gradientsc, rec_ihexl, rec_ihexn) &
!$omp& map(alloc: rec_indicator, rec_indicatorc, rec_local, rec_mrf, rec_qpoints, rec_rotvel, rec_uleft, rec_volume) &
!$omp& map(alloc: rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do &
!$omp& private(i, iconsidered)
#endif
         do i = 1, kmaxe
            iconsidered = i

            ielem_linc(i) = lwci1

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call characteristic_reconstruction_cweno(iconsidered)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      else

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& map(alloc: ielem_troubled) &
!$omp& private(iconsidered) &
!$omp& firstprivate(lwci1, kmaxe) &
!$omp& map(alloc: ielem_linc) &
!$omp& private(i) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_admis, ielem_bleedn, ielem_faceanglex, ielem_faceangley, ielem_ibounds) &
!$omp& map(alloc: ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior, ielem_iorder) &
!$omp& map(alloc: ielem_nodes_faces, ielem_surf, ielem_totvolume, ielem_types_faces, ielem_walldist, inoder4_cord) &
!$omp& map(alloc: integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_a_in, mp_janaf, mp_m, mp_pinf) &
!$omp& map(alloc: mp_r_in, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradients, rec_ihexl, rec_ihexn, rec_indicator) &
!$omp& map(alloc: rec_local, rec_mrf, rec_qpoints, rec_rotvel, rec_uleft, rec_volume, rg_hzero, rg_molm, rg_thetag) &
!$omp& map(alloc: rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do &
!$omp& private(i, iconsidered)
#endif
         do i = 1, kmaxe
            iconsidered = i

            ielem_linc(i) = lwci1

            if ((iweno .ne. 2) .or. (ielem_troubled(i) .eq. 1)) call characteristic_reconstruction_weno(iconsidered)

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine wenoweights_char

   subroutine characteristic_reconstruction_cweno(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: kbasis
      integer, intent(in) :: iconsidered
      integer :: power
      real :: divbyzero

      integer :: i, l, ngp, iqp, icompwrt, k, j, c
      integer :: iadmis, n_faces, ideg
      real :: angle1, angle2, nx, ny, nz, lwcx1, ax, ay, az
      real :: veigl(gpu_max_nvar), veigr(gpu_max_nvar), rveigl(gpu_max_nvar), rveigr(gpu_max_nvar)
      real :: eigvl(gpu_max_nvar, gpu_max_nvar), eigvr(gpu_max_nvar, gpu_max_nvar)

      real :: lamc(gpu_max_typesten), inv_lamc1
      real :: limiteddw_c(0:gpu_max_dof)
      real :: phi(1:gpu_max_dof)
      real :: s

      divbyzero = 1.0e-6
      power = 4

      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg = idegfree
      lwcx1 = ielem_linc(i)

! linear weights for EES=5 (depend only on element)
      lamc(:) = 0.00
      lamc(1) = (1.00 - (1.00 / lwcx1))
      if (iadmis > 1) lamc(2:iadmis) = (1.00 - lamc(1)) / real(iadmis - 1)
      inv_lamc1 = 1.00 / lamc(1)

      do l = 1, n_faces

         angle1 = ielem_faceanglex(i, l)
         angle2 = ielem_faceangley(i, l)

         if (dimensiona .eq. 3) then
            nx = cos(angle1) * sin(angle2)
            ny = sin(angle1) * sin(angle2)
            nz = cos(angle2)
         else
            nx = angle1
            ny = angle2
            nz = 0.00
         end if

         veigl(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

         if (dimensiona .eq. 3) then
            call rotatef(n, rveigl, veigl, angle1, angle2)
         else
            call rotatef2d(n, rveigl, veigl, angle1, angle2)
         end if

         call weno_neighbour(i, l, veigl, veigr, nx, ny, nz, angle1, angle2)

         if (dimensiona .eq. 3) then
            call rotatef(n, rveigr, veigr, angle1, angle2)
            call compute_eigenvectors(n, rveigl, rveigr, eigvl, eigvr, gamma)
         else
            call rotatef2d(n, rveigr, veigr, angle1, angle2)
            call compute_eigenvectors2d(n, rveigl, rveigr, eigvl, eigvr, gamma)
         end if

         ! The eigenvectors above are those of the face-normal flux Jacobian, i.e. they act on states
         ! rotated to the face frame (T*U). The polynomial coefficients projected below are in the global
         ! frame, so the matrices are expressed in the global frame here: L <- L*T and R <- T^-1*R
         ! (T is orthogonal, so each row of L and each column of R is rotated back).
         call eigenvectors_to_global_frame(angle1, angle2, eigvl, eigvr)

         ! quadrature points on this face
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if

         ! initialize output on this face for accumulating over characteristic components)
         do ngp = 1, iqp
            do j = 1, nof_variables
               rec_uleft(i, j, l, ngp) = 0.00
            end do
         end do

         ! loop characteristic component-by-component
         do c = 1, nof_variables

            call char_build_limiteddw_cweno(i, iadmis, ideg, lamc, inv_lamc1, eigvl, c, divbyzero, power, limiteddw_c)

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               icompwrt = 0
               if (ideg > 0) then
                  if (dimensiona .eq. 3) then
                     do kbasis = 1, ideg
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, kbasis)
                     end do
                  else
                     do kbasis = 1, ideg
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, kbasis)
                     end do
                  end if
               end if

               s = limiteddw_c(0)
               do k = 1, ideg
                  s = s + phi(k) * limiteddw_c(k)
               end do

               do j = 1, nof_variables
                  rec_uleft(i, j, l, ngp) = rec_uleft(i, j, l, ngp) + eigvr(j, c) * s
               end do

            end do ! ngp

         end do ! c

      end do ! faces

   end subroutine characteristic_reconstruction_cweno

   subroutine characteristic_reconstruction_weno(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: kbasis
      integer, intent(in) :: iconsidered
      integer :: power
      real :: divbyzero

      integer :: i, l, ngp, iqp, icompwrt, k, j, c
      integer :: iadmis, n_faces, ideg
      real :: angle1, angle2, nx, ny, nz, lwcx1, ax, ay, az
      real :: veigl(gpu_max_nvar), veigr(gpu_max_nvar), rveigl(gpu_max_nvar), rveigr(gpu_max_nvar)
      real :: eigvl(gpu_max_nvar, gpu_max_nvar), eigvr(gpu_max_nvar, gpu_max_nvar)

      real :: limiteddw_c(0:gpu_max_dof)
      real :: phi(1:gpu_max_dof)
      real :: s

      i = iconsidered
      iadmis = ielem_admis(i)
      n_faces = ielem_ifca(i)
      ideg = idegfree
      lwcx1 = ielem_linc(i)

      divbyzero = 1.0e-6
      power = 4

      do l = 1, n_faces

         angle1 = ielem_faceanglex(i, l)
         angle2 = ielem_faceangley(i, l)

         if (dimensiona .eq. 3) then
            nx = cos(angle1) * sin(angle2)
            ny = sin(angle1) * sin(angle2)
            nz = cos(angle2)
         else
            nx = angle1
            ny = angle2
            nz = 0.00
         end if

         veigl(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

         if (dimensiona .eq. 3) then
            call rotatef(n, rveigl, veigl, angle1, angle2)
         else
            call rotatef2d(n, rveigl, veigl, angle1, angle2)
         end if

         call weno_neighbour(i, l, veigl, veigr, nx, ny, nz, angle1, angle2)

         if (dimensiona .eq. 3) then
            call rotatef(n, rveigr, veigr, angle1, angle2)
            call compute_eigenvectors(n, rveigl, rveigr, eigvl, eigvr, gamma)
         else
            call rotatef2d(n, rveigr, veigr, angle1, angle2)
            call compute_eigenvectors2d(n, rveigl, rveigr, eigvl, eigvr, gamma)
         end if

         ! The eigenvectors above are those of the face-normal flux Jacobian, i.e. they act on states
         ! rotated to the face frame (T*U). The polynomial coefficients projected below are in the global
         ! frame, so the matrices are expressed in the global frame here: L <- L*T and R <- T^-1*R
         ! (T is orthogonal, so each row of L and each column of R is rotated back).
         call eigenvectors_to_global_frame(angle1, angle2, eigvl, eigvr)

         ! quadrature points on this face
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if

         ! initialize output on this face  to accumulate  characteristic components
         do ngp = 1, iqp
            do j = 1, nof_variables
               rec_uleft(i, j, l, ngp) = 0.00
            end do
         end do

         do c = 1, nof_variables

            call char_build_limiteddw_weno(i, iadmis, ideg, lwcx1, eigvl, c, divbyzero, power, limiteddw_c)

            do ngp = 1, iqp

               ax = rec_qpoints(i, l, ngp, 1)
               ay = rec_qpoints(i, l, ngp, 2)
               if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

               icompwrt = 0
               if (ideg > 0) then
                  if (dimensiona .eq. 3) then
                     do kbasis = 1, ideg
                        phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, kbasis)
                     end do
                  else
                     do kbasis = 1, ideg
                        phi(kbasis) = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, kbasis)
                     end do
                  end if
               end if

               s = limiteddw_c(0)
               do k = 1, ideg
                  s = s + phi(k) * limiteddw_c(k)
               end do

               do j = 1, nof_variables
                  rec_uleft(i, j, l, ngp) = rec_uleft(i, j, l, ngp) + eigvr(j, c) * s
               end do

            end do ! ngp

         end do ! c

      end do ! faces

   end subroutine characteristic_reconstruction_weno

   subroutine eigenvectors_to_global_frame(angle1, angle2, eigvl, eigvr)
      implicit none
!> @brief
!> expresses the left/right eigenvector matrices of the face-normal Jacobian in the global frame:
!> eigvl <- eigvl*T, eigvr <- T^-1*eigvr, with T the rotation applied by rotatef/rotatef2d
#ifdef xpu
!$omp declare target
#endif
      real, intent(in) :: angle1, angle2
      real, intent(inout) :: eigvl(gpu_max_nvar, gpu_max_nvar), eigvr(gpu_max_nvar, gpu_max_nvar)
      real :: vin(1:gpu_max_nvar), vout(1:gpu_max_nvar)
      integer :: k

      do k = 1, nof_variables
         vin(1:nof_variables) = eigvl(k, 1:nof_variables)
         if (dimensiona .eq. 3) then
            call rotateb(n, vout, vin, angle1, angle2)
         else
            call rotateb2d(n, vout, vin, angle1, angle2)
         end if
         eigvl(k, 1:nof_variables) = vout(1:nof_variables)

         vin(1:nof_variables) = eigvr(1:nof_variables, k)
         if (dimensiona .eq. 3) then
            call rotateb(n, vout, vin, angle1, angle2)
         else
            call rotateb2d(n, vout, vin, angle1, angle2)
         end if
         eigvr(1:nof_variables, k) = vout(1:nof_variables)
      end do
   end subroutine eigenvectors_to_global_frame

   subroutine char_build_limiteddw_cweno(i, iadmis, ideg, lamc, inv_lamc1, eigvl, c, divbyzero, power, limiteddw_c)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: i, iadmis, ideg, c, power
      real, intent(in) :: lamc(typesten), inv_lamc1, divbyzero
      ! same shape as the actual argument (declared gpu_max_nvar x gpu_max_nvar in the callers); with
      ! (nof_variables, nof_variables) here the entries were read from the wrong storage positions
      real, intent(in) :: eigvl(gpu_max_nvar, gpu_max_nvar)
      real, intent(out) :: limiteddw_c(0:idegfree)

      integer :: ll, ll2, k, j, itarget, kdot
      real :: smooth_c(gpu_max_typesten), omega_c(gpu_max_typesten), omegat(gpu_max_typesten)
      real :: tau_weno, sumomegat
      real :: a(gpu_max_dof), tmp(gpu_max_dof)
      real :: corr, gkj

      limiteddw_c(0:ideg) = 0.00
      smooth_c(1:iadmis) = 0.00

!----------------------------
! PASS 1: smoothness indicators for this characteristic component
!----------------------------
      do ll = 1, iadmis

         if (ll .eq. 1) then
            itarget = ideg

            do k = 1, itarget
               a(k) = 0.00
               do j = 1, nof_variables
                  corr = 0.00
                  if (k .le. idegfree2) then
                     do ll2 = 2, iadmis
                        corr = corr + lamc(ll2) * rec_gradientsc(i, ll2, k, j)
                     end do
                  end if

                  gkj = inv_lamc1 * (rec_gradients(i, 1, k, j) - corr)
                  a(k) = a(k) + eigvl(c, j) * gkj
               end do
            end do

            tmp(1:itarget) = 0.00
            do k = 1, itarget
               do j = 1, itarget
                  tmp(k) = tmp(k) + rec_indicator(i, k, j) * a(j)
               end do
            end do

            smooth_c(ll) = 0.00
            do kdot = 1, itarget
               smooth_c(ll) = smooth_c(ll) + a(kdot) * tmp(kdot)
            end do

         else
            itarget = idegfree2

            do k = 1, itarget
               a(k) = 0.00
               do j = 1, nof_variables
                  a(k) = a(k) + eigvl(c, j) * rec_gradientsc(i, ll, k, j)
               end do
            end do

            tmp(1:itarget) = 0.00
            do k = 1, itarget
               do j = 1, itarget
                  tmp(k) = tmp(k) + rec_indicatorc(i, k, j) * a(j)
               end do
            end do

            smooth_c(ll) = 0.00
            do kdot = 1, itarget
               smooth_c(ll) = smooth_c(ll) + a(kdot) * tmp(kdot)
            end do
         end if

      end do

!----------------------------
! nonlinear weights omega_c
!----------------------------
      sumomegat = 0.00

      if (wenoz .eq. 1) then
         tau_weno = 0.00
         do ll = 1, iadmis
            tau_weno = tau_weno + abs(smooth_c(1) - smooth_c(ll))
         end do
         if (iadmis > 1) tau_weno = tau_weno / real(iadmis - 1)

         do ll = 1, iadmis
            omegat(ll) = lamc(ll) * (1.00 + (tau_weno / (divbyzero + smooth_c(ll)))**4)
            sumomegat = sumomegat + omegat(ll)
         end do
      else
         do ll = 1, iadmis
            omegat(ll) = lamc(ll) / ((divbyzero + smooth_c(ll))**4)
            sumomegat = sumomegat + omegat(ll)
         end do
      end if

      do ll = 1, iadmis
         omega_c(ll) = omegat(ll) / sumomegat
      end do

!----------------------------
! PASS 2: build limiteddw_c(k)
!----------------------------
      do ll = 1, iadmis

         ! degree 0 in characteristic space (cell average)
         a(1) = 0.00
         do j = 1, nof_variables
            a(1) = a(1) + eigvl(c, j) * u_c_val(i, 1, j)
         end do
         limiteddw_c(0) = limiteddw_c(0) + omega_c(ll) * a(1)

         if (ll .eq. 1) then
            itarget = ideg
            do k = 1, itarget
               a(k) = 0.00
               do j = 1, nof_variables
                  corr = 0.00
                  if (k .le. idegfree2) then
                     do ll2 = 2, iadmis
                        corr = corr + lamc(ll2) * rec_gradientsc(i, ll2, k, j)
                     end do
                  end if
                  gkj = inv_lamc1 * (rec_gradients(i, 1, k, j) - corr)
                  a(k) = a(k) + eigvl(c, j) * gkj
               end do
               limiteddw_c(k) = limiteddw_c(k) + omega_c(ll) * a(k)
            end do
         else
            itarget = idegfree2
            do k = 1, itarget
               a(k) = 0.00
               do j = 1, nof_variables
                  a(k) = a(k) + eigvl(c, j) * rec_gradientsc(i, ll, k, j)
               end do
               limiteddw_c(k) = limiteddw_c(k) + omega_c(ll) * a(k)
            end do
         end if

      end do

   end subroutine char_build_limiteddw_cweno

   subroutine char_build_limiteddw_weno(i, iadmis, ideg, lwcx1, eigvl, c, divbyzero, power, limiteddw_c)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: i, iadmis, ideg, c, power
      real, intent(in) :: lwcx1, divbyzero
      ! same shape as the actual argument (declared gpu_max_nvar x gpu_max_nvar in the callers); with
      ! (nof_variables, nof_variables) here the entries were read from the wrong storage positions
      real, intent(in) :: eigvl(gpu_max_nvar, gpu_max_nvar)
      real, intent(out) :: limiteddw_c(0:idegfree)

      integer :: ll, k, j, kdot
      real :: smooth_c(gpu_max_typesten), omega_c(gpu_max_typesten), omegat(gpu_max_typesten)
      real :: sumomegat, lambda_ll
      real :: a(gpu_max_dof), tmp(gpu_max_dof)

      limiteddw_c(0:ideg) = 0.00
      smooth_c(1:iadmis) = 0.00

!----------------------------
! PASS 1: smoothness indicators
!----------------------------
      do ll = 1, iadmis

         do k = 1, ideg
            a(k) = 0.00
            do j = 1, nof_variables
               a(k) = a(k) + eigvl(c, j) * rec_gradients(i, ll, k, j)
            end do
         end do

         tmp(1:ideg) = 0.00
         do k = 1, ideg
            do j = 1, ideg
               tmp(k) = tmp(k) + rec_indicator(i, k, j) * a(j)
            end do
         end do

         smooth_c(ll) = 0.00
         do kdot = 1, ideg
            smooth_c(ll) = smooth_c(ll) + a(kdot) * tmp(kdot)
         end do

      end do

!----------------------------
! nonlinear weights omega_c
!----------------------------
      sumomegat = 0.00
      do ll = 1, iadmis
         lambda_ll = 1.00
         if (ll .eq. 1) lambda_ll = lwcx1
         omegat(ll) = lambda_ll / ((divbyzero + smooth_c(ll))**4)
         sumomegat = sumomegat + omegat(ll)
      end do

      do ll = 1, iadmis
         omega_c(ll) = omegat(ll) / sumomegat
      end do

!----------------------------
! PASS 2: build limiteddw_c(k)
!----------------------------
      do ll = 1, iadmis

         a(1) = 0.00
         do j = 1, nof_variables
            a(1) = a(1) + eigvl(c, j) * u_c_val(i, 1, j)
         end do
         limiteddw_c(0) = limiteddw_c(0) + omega_c(ll) * a(1)

         do k = 1, ideg
            a(k) = 0.00
            do j = 1, nof_variables
               a(k) = a(k) + eigvl(c, j) * rec_gradients(i, ll, k, j)
            end do
            limiteddw_c(k) = limiteddw_c(k) + omega_c(ll) * a(k)
         end do

      end do

   end subroutine char_build_limiteddw_weno

   subroutine weno_neighbour(iconsidered, facex, veigl, veigr, nx, ny, nz, angle1, angle2)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      real, dimension(1:nof_variables), intent(inout) :: veigr
      real, dimension(1:nof_variables), intent(inout) :: veigl
      real, intent(in) :: nx, ny, nz, angle1, angle2
      integer, intent(in) :: iconsidered, facex
      integer :: idummy
      real :: mp_pinfl, gammal
      integer :: i, j, k, l, var2, b_code, n_node, nf, lf, rowf
      real, dimension(1:gpu_max_nvar) :: leftv, srf_speed, srf_speedrot, rightv
      real, dimension(1:gpu_max_dim) :: pox, poy, poz
      real, dimension(3) :: cords
      real, dimension(1:8, 1:gpu_max_dim) :: vext, nodes_list
      real, dimension(1:gpu_max_extra_transport) :: cturbl, cturbr
      real, dimension(1:gpu_max_nvar_total) :: cright_rot, cleft_rot
      integer :: ibfc

      if (dimensiona .eq. 3) then

         l = facex
         i = iconsidered

         if (ielem_interior(i) .eq. 0) then
            veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables);
         else

            if (rec_mrf(i) .eq. 1) then
               srf_speed(2:4) = rec_rotvel(i, l, 1, 1:3)
               call rotatef(n, srf_speedrot, srf_speed, angle1, angle2)
            end if
            if (ielem_ineighb(i, l) .eq. n) then !my cpu only
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  !periodic in my cpu
                  if ((ibound_icode(ielem_ibounds(i, l)) .eq. 5) .or. (ibound_icode(ielem_ibounds(i, l)) .eq. 50)) then
                     veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
                     idummy = 1
                     if ((per_rot .eq. 1) .and. (ibound_icode(ielem_ibounds(i, l)) .eq. 50)) then
                        veigr(2:4) = rotate_per_1(veigr(2:4), ibound_icode(ielem_ibounds(i, l)), angle_per)
                     end if
                  else
                     !not periodic ones in my cpu

                     call coordinates_face_innerx(n, iconsidered, facex, vext, nodes_list)

                     if (ielem_types_faces(iconsidered, facex) .eq. 5) then
                        n_node = 4
                     else
                        n_node = 3
                     end if

                     cords(1:3) = zero
                     call cordinates3(n, nodes_list, n_node, cords(1:3))

                     poy(1) = cords(2)
                     pox(1) = cords(1)
                     poz(1) = cords(3)

                     leftv(1:nof_variables) = veigl(1:nof_variables)
                     b_code = ibound_icode(ielem_ibounds(i, l))
                     call boundarys(n, b_code, iconsidered, facex, leftv, rightv, pox, poy, poz, angle1, angle2, nx, ny, nz, &
                        & cturbl, cturbr, cright_rot, cleft_rot, srf_speed, srf_speedrot, ibfc)

                     veigr(1:nof_variables) = rightv(1:nof_variables)
                  end if
               else
                  !fluid neighbour
                  veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
               end if
            else
               !other my cpu
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  !periodic in other cpu
                  if ((ibound_icode(ielem_ibounds(i, l)) .eq. 5) .or. (ibound_icode(ielem_ibounds(i, l)) .eq. 50)) then
                     !  veigr(1:nof_variables)=(iexsolhir(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
                     !(rec_ihexl(i,1,ielem_indexi(i,l)),1:nof_variables))

                     nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                     lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                     rowf = halo_offset(nf) + lf - 1
                     veigr(1:nof_variables) = solhir(rowf, 1:nof_variables)

                     idummy = 1
                     if ((per_rot .eq. 1) .and. (ibound_icode(ielem_ibounds(i, l)) .eq. 50)) then
                        veigr(2:4) = rotate_per_1(veigr(2:4), ibound_icode(ielem_ibounds(i, l)), angle_per)
                     end if
                  end if
               else

!                                       veigr(1:nof_variables)=(iexsolhir(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
!                                         (rec_ihexl(i,1,ielem_indexi(i,l)),1:nof_variables))

                  nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                  lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                  rowf = halo_offset(nf) + lf - 1
                  veigr(1:nof_variables) = solhir(rowf, 1:nof_variables)

               end if

            end if

         end if

      else

         l = facex
         i = iconsidered

         if (ielem_interior(i) .eq. 0) then
            veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables);
         else

            if (ielem_ineighb(i, l) .eq. n) then !my cpu only
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in my cpu
                     veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
                     idummy = 1
                  else
                     !not periodic ones in my cpu

                     call coordinates_face_inner2dx(n, iconsidered, facex, vext, nodes_list)
                     n_node = 2
                     cords(1:2) = zero
                     call cordinates2(n, nodes_list, n_node, cords(1:2))

                     pox(1) = cords(1)
                     poy(1) = cords(2)

                     leftv(1:nof_variables) = veigl(1:nof_variables)
                     b_code = ibound_icode(ielem_ibounds(i, l))
                     call boundarys2d(n, b_code, iconsidered, facex, leftv, rightv, pox, poy, poz, angle1, angle2, nx, ny, nz, &
                        & cturbl, cturbr, cright_rot, cleft_rot, srf_speed, srf_speedrot, ibfc)

                     veigr(1:nof_variables) = rightv(1:nof_variables)
                  end if
               else
                  !fluid neighbour
                  veigr(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
               end if
            else
               !other my cpu
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in other cpu
!                                           veigr(1:nof_variables)=(iexsolhir(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
!                                         (rec_ihexl(i,1,ielem_indexi(i,l)),1:nof_variables))
                     nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                     lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                     rowf = halo_offset(nf) + lf - 1
                     veigr(1:nof_variables) = solhir(rowf, 1:nof_variables)

                     idummy = 1
                  end if
               else

!                                       veigr(1:nof_variables)=(iexsolhir(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
!                                         (rec_ihexl(i,1,ielem_indexi(i,l)),1:nof_variables))

                  nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                  lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                  rowf = halo_offset(nf) + lf - 1
                  veigr(1:nof_variables) = solhir(rowf, 1:nof_variables)

               end if

            end if

         end if

      end if

   end subroutine weno_neighbour

   subroutine find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)
      implicit none
!> @brief
!> Compute local bounds and variation measures for MUSCL limiting WITHOUT storing neighbor states.
!> Fills:
!>   utmin, utmax  : component-wise min/max over stencil
!>   aver_vars     : component-wise average over stencil
!>   sumvars       : sum of abs differences to reference state (first stencil entry)
!>   maxvars       : max absolute value over stencil
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      real, dimension(1:nof_variables + turbulenceequations + passivescalar), intent(inout) :: maxvars, aver_vars, sumvars, utmin, &
         & utmax

      integer :: i, l, iq, k, j, nf, lf, rowf
      integer :: nvtot
      real :: mp_pinfl, gammal
      real, dimension(1:gpu_max_nvar) :: leftv
      real, dimension(1:gpu_max_nvar_total) :: uvec, uref

      i = iconsidered
      nvtot = nof_variables + turbulenceequations + passivescalar

! init outputs
      aver_vars = 0.00
      sumvars = 0.00
      maxvars = 0.00
      utmin = huge(1.0)
      utmax = -huge(1.0)

      k = 0

! -----------------------
! Build stencil on-the-fly
! -----------------------

      uref(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
      if (wenwrt .eq. 3) then
         leftv(1:nof_variables) = uref(1:nof_variables)
         call cons2prim(n, leftv, mp_pinfl, gammal)
         uref(1:nof_variables) = leftv(1:nof_variables)
      end if
      if ((turbulence .eq. 1) .or. (passivescalar .gt. 0)) then
         uref(nof_variables + 1:nvtot) = u_ct_val(i, 1, 1:turbulenceequations + passivescalar)
      end if

      if (extended_bounds .eq. 0) then
         ! strict bounds: center + (some) face neighbors

         uvec = zero
         uvec(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)

         if ((turbulenceequations + passivescalar) .ge. 1) then
            uvec(nof_variables + 1:nvtot) = u_ct_val(i, 1, 1:turbulenceequations + passivescalar)
         end if
         call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)

         if (ielem_interior(i) .eq. 0) then
            do l = 1, ielem_ifca(i)
               uvec(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
               if ((turbulenceequations + passivescalar) .ge. 1) then
                  uvec(nof_variables + 1:nvtot) = u_ct_val(ielem_ineigh(i, l), 1, 1:turbulenceequations + passivescalar)
               end if
               call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
            end do

         else
            do l = 1, ielem_ifca(i)

               if (ielem_ineighb(i, l) .eq. n) then
                  ! neighbor on my cpu
                  if (ielem_ibounds(i, l) .gt. 0) then
                     ! boundary: only periodic contributes
                     if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then
                        uvec(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
                        if ((turbulenceequations + passivescalar) .ge. 1) then
                           uvec(nof_variables + 1:nvtot) = u_ct_val(ielem_ineigh(i, l), 1, 1:turbulenceequations + passivescalar)
                        end if
                        call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
                     end if
                  else
                     ! fluid neighbor
                     uvec(1:nof_variables) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
                     if ((turbulenceequations + passivescalar) .ge. 1) then
                        uvec(nof_variables + 1:nvtot) = u_ct_val(ielem_ineigh(i, l), 1, 1:turbulenceequations + passivescalar)
                     end if
                     call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
                  end if

               else
                  ! neighbor on other cpu: only periodic or mpi neighbor (halo)
                  if (ielem_ibounds(i, l) .gt. 0) then
                     if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then
                        nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, l))
                        lf = rec_ihexl(i, 1, ielem_indexi(i, l))
                        rowf = halo_offset(nf) + lf - 1
                        uvec(1:nof_variables) = solhir(rowf, 1:nof_variables)
                        if ((turbulenceequations + passivescalar) .ge. 1) then
                           uvec(nof_variables + 1:nvtot) = solhir(rowf, nof_variables + 1:nvtot)
                        end if
                        call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
                     end if
                  else
                     nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, l))
                     lf = rec_ihexl(i, 1, ielem_indexi(i, l))
                     rowf = halo_offset(nf) + lf - 1
                     uvec(1:nof_variables) = solhir(rowf, 1:nof_variables)
                     if ((turbulenceequations + passivescalar) .ge. 1) then
                        uvec(nof_variables + 1:nvtot) = solhir(rowf, nof_variables + 1:nvtot)
                     end if
                     call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
                  end if
               end if

            end do
         end if

      else
         ! extended bounds: use rec_ihexl / rec_ihexb neighbor lists
         do iq = 1, ielem_inumneighbours(i)

            if (rec_local(i) .eq. 0) then
               uvec(1:nof_variables) = u_c_val(rec_ihexl(i, 1, iq), 1, 1:nof_variables)
               if ((turbulenceequations + passivescalar) .ge. 1) then
                  uvec(nof_variables + 1:nvtot) = u_ct_val(rec_ihexl(i, 1, iq), 1, 1:turbulenceequations + passivescalar)
               end if
               call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)

            else
               if (rec_ihexb(rec_local(i), 1, iq) .eq. n) then
                  uvec(1:nof_variables) = u_c_val(rec_ihexl(i, 1, iq), 1, 1:nof_variables)
                  if ((turbulenceequations + passivescalar) .ge. 1) then
                     uvec(nof_variables + 1:nvtot) = u_ct_val(rec_ihexl(i, 1, iq), 1, 1:turbulenceequations + passivescalar)
                  end if
                  call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
               else
                  nf = rec_ihexn(rec_local(i), 1, iq)
                  lf = rec_ihexl(i, 1, iq)
                  rowf = halo_offset(nf) + lf - 1
                  uvec(1:nof_variables) = solhir(rowf, 1:nof_variables)
                  if ((turbulenceequations + passivescalar) .ge. 1) then
                     uvec(nof_variables + 1:nvtot) = solhir(rowf, nof_variables + 1:nvtot)
                  end if
                  call process_state(n, uvec, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
               end if
            end if

         end do
      end if

      if (k > 0) aver_vars = aver_vars / real(k)
   end subroutine find_bounds

   subroutine hybrid_sensor_bounds(n, iconsidered, relaxed, utmin, utmax, utdmin, utdmax)
      implicit none
!> @brief
!> hybrid scheme (option 4) sensor bounds, as in V11.2.3: the cell and its face neighbours (the same
!> states as find_bounds with extended_bounds = 0), in primitive variables, together with the largest
!> and smallest jumps from the cell value. relaxed (3d, hybrid_type = 1) ignores jumps below 1e-6 of
!> the largest jump when forming the smallest jump.
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      logical, intent(in) :: relaxed
      real, dimension(1:gpu_max_nvar), intent(out) :: utmin, utmax, utdmin, utdmax
      integer :: i, l, k, ik, iex, nf, lf, rowf, nbr
      real :: mp_pinfl, gammal, dvar, dtol
      real, dimension(1:gpu_max_nvar) :: leftv
      real, dimension(1:gpu_max_nvar, 1:gpu_max_faces + 1) :: ust

      i = iconsidered
      k = 1
      ust(1:nof_variables, 1) = u_c_val(i, 1, 1:nof_variables)
      do l = 1, ielem_ifca(i)
         nbr = 0
         if (ielem_interior(i) .eq. 0) then
            nbr = 1
         else if (ielem_ineighb(i, l) .eq. n) then
            if (ielem_ibounds(i, l) .gt. 0) then
               if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) nbr = 1
            else
               nbr = 1
            end if
         else
            nbr = 2
            if (ielem_ibounds(i, l) .gt. 0) then
               if (ibound_icode(ielem_ibounds(i, l)) .ne. 5) nbr = 0
            end if
         end if
         if (nbr .eq. 1) then
            k = k + 1
            ust(1:nof_variables, k) = u_c_val(ielem_ineigh(i, l), 1, 1:nof_variables)
         else if (nbr .eq. 2) then
            nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, l))
            lf = rec_ihexl(i, 1, ielem_indexi(i, l))
            rowf = halo_offset(nf) + lf - 1
            k = k + 1
            ust(1:nof_variables, k) = solhir(rowf, 1:nof_variables)
         end if
      end do

      if (nof_variables .gt. 1) then
         do ik = 1, k
            leftv(1:nof_variables) = ust(1:nof_variables, ik)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            ust(1:nof_variables, ik) = leftv(1:nof_variables)
         end do
      end if

      do iex = 1, nof_variables
         utmin(iex) = ust(iex, 1)
         utmax(iex) = ust(iex, 1)
         utdmax(iex) = tolsmall
         utdmin(iex) = tolbig
         do ik = 2, k
            utmin(iex) = min(utmin(iex), ust(iex, ik))
            utmax(iex) = max(utmax(iex), ust(iex, ik))
            utdmax(iex) = max(utdmax(iex), abs(ust(iex, ik) - ust(iex, 1)))
         end do
         dtol = tolsmall
         if (relaxed) dtol = max(tolsmall, 1.0e-6 * utdmax(iex))
         do ik = 2, k
            dvar = abs(ust(iex, ik) - ust(iex, 1))
            if ((.not. relaxed) .or. (dvar .gt. dtol)) utdmin(iex) = min(utdmin(iex), dvar)
         end do
         if (utdmin(iex) .eq. tolbig) utdmin(iex) = zero
      end do
   end subroutine hybrid_sensor_bounds

   subroutine hybrid_sensor(n)
      implicit none
!> @brief
!> hybrid scheme (option 4, iweno = 2) cell classification on the unlimited linear face values,
!> ported from the V11.2.3 NAD-type detector. Density and the last flow variable vote at every face
!> quadrature point. Sets ielem_troubled = 0 (keep linear), 1 (weno/cweno, full stencils only) or
!> 3 (muscl). hybrid_set_flags returns every cell to ielem_troubled = 1 before checksolx.
      integer, intent(in) :: n
      integer :: i, l, ngp, iqp, iex, kmaxe, count_muscl, count_weno
      real :: delta_ss, delta_ls, ho_sol, h_filter, var_filter, mp_pinfl, gammal
      logical :: relaxed

      kmaxe = xmpielrank(n)
      relaxed = (dimensiona .eq. 3) .and. (hybrid_type .eq. 1)
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, l, ngp, iqp, iex, count_muscl, count_weno, delta_ss, delta_ls, ho_sol, h_filter, var_filter) &
!$omp& private(mp_pinfl, gammal) &
!$omp& firstprivate(n, kmaxe, relaxed, dimensiona, nof_variables, qp_line, qp_quad, qp_triangle, charlength) &
!$omp& firstprivate(hybrid_par1, hybrid_par2, hybrid_par3, hybrid_par4) &
!$omp& map(alloc: ielem_troubled, ielem_full, ielem_ifca, ielem_types_faces, ielem_totvolume, rec_uleft, u_c_val) &
!$omp& map(alloc: ielem_hybscheme) &
!$omp& map(alloc: halo_offset, ibound_icode, ielem_ibounds, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior) &
!$omp& map(alloc: rec_ihexl, rec_ihexn, rec_local, solhir) &
!$omp& map(alloc: gamma_in, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rg_hzero, rg_molm)
#else
!$omp do &
!$omp& private(i, l, ngp, iqp, iex, count_muscl, count_weno, delta_ss, delta_ls, ho_sol, h_filter, var_filter) &
!$omp& private(mp_pinfl, gammal)
#endif
      do i = 1, kmaxe
         block
            real, dimension(1:gpu_max_nvar) :: leftv, utmin, utmax, utdmin, utdmax

            call hybrid_sensor_bounds(n, i, relaxed, utmin, utmax, utdmin, utdmax)
            h_filter = sqrt(ielem_totvolume(i))
            if (relaxed) h_filter = 10.0 * sqrt(ielem_totvolume(i) / charlength**3)
            count_muscl = 0; count_weno = 0

            do l = 1, ielem_ifca(i)
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  leftv(1:nof_variables) = rec_uleft(i, 1:nof_variables, l, ngp)
                  if (nof_variables .gt. 1) call cons2prim(n, leftv, mp_pinfl, gammal)
                  do iex = 1, nof_variables
                     if ((iex .eq. 1) .or. (iex .eq. nof_variables)) then
                        if ((utmax(iex) - utmin(iex)) .lt. 1.0e-6) then
                           delta_ss = zero; delta_ls = zero
                        else
                           delta_ss = max(hybrid_par1, hybrid_par2 * abs(utmax(iex) - utmin(iex)))
                           delta_ls = max(hybrid_par3, hybrid_par4 * abs(utmax(iex) - utmin(iex)))
                        end if
                        var_filter = h_filter
                        if (relaxed) var_filter = h_filter * max(1.0, abs(utmin(iex)), abs(utmax(iex)))
                        if (abs(utdmax(iex) - utdmin(iex)) .gt. var_filter) then
                           ho_sol = leftv(iex)
                           if ((ho_sol .lt. (utmin(iex) - delta_ls)) .or. (ho_sol .gt. (utmax(iex) + delta_ls))) then
                              count_muscl = count_muscl + 1
                           end if
                           if (((ho_sol .ge. (utmin(iex) - delta_ls)) .and. (ho_sol .lt. (utmin(iex) + delta_ss))) .or. &
                              & ((ho_sol .gt. (utmax(iex) - delta_ss)) .and. (ho_sol .le. (utmax(iex) + delta_ls)))) then
                              count_weno = count_weno + 1
                           end if
                        end if
                     end if
                  end do
               end do
            end do

            ielem_troubled(i) = 0
            if ((count_weno + count_muscl) .ge. 1) then
               ! majority vote: both vote fractions share the same total, so compare the counts directly
               ! (V11.2.3 compared count/2*count_total in integer arithmetic); ties go to muscl
               if (count_muscl .ge. count_weno) then
                  ielem_troubled(i) = 3
               else if (ielem_full(i) .eq. 1) then
                  ielem_troubled(i) = 1
               else
                  ielem_troubled(i) = 3
               end if
            end if
            ! output code: 0 linear, 1 weno/cweno, 2 muscl (first order is set after checksolx)
            ielem_hybscheme(i) = ielem_troubled(i)
            if (ielem_troubled(i) .eq. 3) ielem_hybscheme(i) = 2
         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine hybrid_sensor

   subroutine hybrid_set_flags(n, iold, ireduce)
      implicit none
!> @brief
!> hybrid scheme (option 4): cells marked iold by hybrid_sensor return to ielem_troubled = 1, so that the
!> unchanged muscl and checksolx treat them as for the weno scheme; ireduce = 1 also requests muscl.
      integer, intent(in) :: n, iold, ireduce
      integer :: i, kmaxe

      kmaxe = xmpielrank(n)
#ifdef xpu
!$omp target teams distribute parallel do private(i) firstprivate(kmaxe, iold, ireduce) &
!$omp& map(alloc: ielem_troubled, ielem_reduce)
#else
!$omp do private(i)
#endif
      do i = 1, kmaxe
         if (ielem_troubled(i) .eq. iold) then
            ielem_troubled(i) = 1
            if (ireduce .eq. 1) ielem_reduce(i) = 1
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine hybrid_set_flags

   subroutine hybrid_record_scheme(n, stage)
      implicit none
!> @brief
!> hybrid scheme (option 4) output field ielem_hybscheme, updated from the unchanged checks:
!> stage 1 (after checksol): weno/cweno cells sent to muscl become 2;
!> stage 2 (after checksolx): cells reduced to first order become 3.
      integer, intent(in) :: n, stage
      integer :: i, kmaxe

      kmaxe = xmpielrank(n)
#ifdef xpu
!$omp target teams distribute parallel do private(i) firstprivate(kmaxe, stage) &
!$omp& map(alloc: ielem_hybscheme, ielem_troubled, ielem_reduce)
#else
!$omp do private(i)
#endif
      do i = 1, kmaxe
         if (stage .eq. 1) then
            if ((ielem_hybscheme(i) .eq. 1) .and. (ielem_troubled(i) .eq. 1) .and. (ielem_reduce(i) .ge. 1)) then
               ielem_hybscheme(i) = 2
            end if
         else
            if (ielem_reduce(i) .ge. 1) ielem_hybscheme(i) = 3
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine hybrid_record_scheme

   subroutine compute_muscl_reconstruction(n, iconsidered, utmin, utmax)
      implicit none
!> @brief
!> subroutine for computing limited MUSCL reconstructed solution (on-the-fly per GP; minimal storage)
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      integer :: nvtot
      real, intent(in) :: utmin(1:nof_variables + turbulenceequations + passivescalar), &
         & utmax(1:nof_variables + turbulenceequations + passivescalar)
      integer :: i, l, ngp, iex, iqp, k, ideg, nvp
      real :: ax, ay, az, mp_pinfl, gammal, phik, slope_vector
      real, dimension(1:gpu_max_nvar) :: leftv
      real :: slope(1:gpu_max_nvar_total)
      real :: usol1(1:gpu_max_nvar_total)
      real :: psi1(1:gpu_max_nvar_total)
      real :: du(1:gpu_max_nvar_total)
      nvtot = nof_variables + turbulenceequations + passivescalar
      i = iconsidered
      ideg = idegfree

      do l = 1, ielem_ifca(i)
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, nof_variables
               rec_uleft(i, iex, l, ngp) = zero
            end do
            if ((turbulenceequations + passivescalar) .ge. 1) then
               do iex = 1, turbulenceequations + passivescalar
                  rec_uleftturb(i, iex, l, ngp) = zero
               end do
            end if
         end do
      end do

      slope(1:nvtot) = tolbig

      nvp = 0
      if (limiter_points .eq. 1) nvp = rec_nvpoints(i)

      ! limiter_points = 1: accumulate the smallest slope over the element vertices. The vertices are
      ! stored in the same transformed coordinates as the quadrature points, so the basis is used as is.
      do l = 1, nvp
         ax = rec_vpoints(i, l, 1)
         ay = rec_vpoints(i, l, 2)
         if (dimensiona .eq. 3) az = rec_vpoints(i, l, 3)

         du(1:nvtot) = zero
         do k = 1, ideg
            if (dimensiona .eq. 3) then
               phik = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, k)
            else
               phik = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, k)
            end if
            du(1:nof_variables) = du(1:nof_variables) + phik * rec_gradients(i, 1, k, 1:nof_variables)
            if (nvtot .gt. nof_variables) then
               du(nof_variables + 1:nvtot) = du(nof_variables + 1:nvtot) + &
                  & phik * rec_gradients2(i, 1, k, 1:nvtot - nof_variables)
            end if
         end do

         if (wenwrt .eq. 3) then
            leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
            call cons2prim(n, leftv, mp_pinfl, gammal)
            usol1(1:nof_variables) = leftv(1:nof_variables) + du(1:nof_variables)
         else
            usol1(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) + du(1:nof_variables)
         end if
         if (nvtot .gt. nof_variables) then
            usol1(nof_variables + 1:nvtot) = u_ct_val(i, 1, 1:nvtot - nof_variables) + &
               & du(nof_variables + 1:nvtot)
         end if
         call slope_limiters(n, i, utmin, utmax, usol1, psi1)
         slope(1:nvtot) = min(slope(1:nvtot), psi1(1:nvtot))
      end do

      ! Otherwise (legacy) accumulate the smallest slope at each face quadrature point.
      if (nvp .eq. 0) then
      do l = 1, ielem_ifca(i)

         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if

         do ngp = 1, iqp
            ax = rec_qpoints(i, l, ngp, 1)
            ay = rec_qpoints(i, l, ngp, 2)
            if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

            du(1:nvtot) = zero
            do k = 1, ideg
               if (dimensiona .eq. 3) then
                  phik = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, k)
               else
                  phik = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, k)
               end if
               du(1:nof_variables) = du(1:nof_variables) + phik * rec_gradients(i, 1, k, 1:nof_variables)
               if (nvtot .gt. nof_variables) then
                  du(nof_variables + 1:nvtot) = du(nof_variables + 1:nvtot) + &
                     & phik * rec_gradients2(i, 1, k, 1:nvtot - nof_variables)
               end if
            end do

            if (wenwrt .eq. 3) then
               leftv(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
               call cons2prim(n, leftv, mp_pinfl, gammal)
               usol1(1:nof_variables) = leftv(1:nof_variables) + du(1:nof_variables)
            else
               usol1(1:nof_variables) = u_c_val(i, 1, 1:nof_variables) + du(1:nof_variables)
            end if

            if (nvtot .gt. nof_variables) then
               usol1(nof_variables + 1:nvtot) = u_ct_val(i, 1, 1:nvtot - nof_variables) + &
                  & du(nof_variables + 1:nvtot)
            end if
            ! compute psi(:) at this GP (new 1D limiter interface) and accumulate minimum
            call slope_limiters(n, i, utmin, utmax, usol1, psi1)
            slope(1:nvtot) = min(slope(1:nvtot), psi1(1:nvtot))

         end do
      end do
      end if

      if (limiter .eq. 11) then
         slope_vector = 1.00
         do iex = 1, nof_variables
            slope_vector = min(slope_vector, slope(iex))
         end do
         do iex = 1, nof_variables
            slope(iex) = slope_vector
         end do
      end if

      ielem_wcx(i) = slope(1)
      if (dg .eq. 1) then
         do iex = 1, nof_variables
            dg2fv(i, 1:ideg, iex) = rec_gradients(i, 1, 1:ideg, iex) * slope(iex)
         end do
      end if

      ! --- apply slopes: convert usol to increments and extrapolate at faces ---
      do l = 1, ielem_ifca(i)

         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if

         do ngp = 1, iqp
            ! recompute du at this GP (unlimited increment relative to cell average)
            ax = rec_qpoints(i, l, ngp, 1)
            ay = rec_qpoints(i, l, ngp, 2)
            if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

            du(1:nvtot) = zero
            do k = 1, ideg
               if (dimensiona .eq. 3) then
                  phik = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, k)
               else
                  phik = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, k)
               end if
               du(1:nof_variables) = du(1:nof_variables) + phik * rec_gradients(i, 1, k, 1:nof_variables)
               if (nvtot .gt. nof_variables) then
                  du(nof_variables + 1:nvtot) = du(nof_variables + 1:nvtot) + &
                     & phik * rec_gradients2(i, 1, k, 1:nvtot - nof_variables)
               end if
            end do

            call extrapolate_bound_muscl(n, du, l, ngp, i, slope)
         end do
      end do

   end subroutine compute_muscl_reconstruction

   subroutine muscl(n)
      implicit none
!> @brief
!> subroutine for muscl type reconstruction
      integer, intent(in) :: n
      integer :: i, ii, iconsidered

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, iconsidered) &
!$omp& firstprivate(n, adda, mood, nof_interior) &
!$omp& map(alloc: el_int, ielem_full, ielem_mood, ielem_reduce, ielem_troubled) &
!$omp& private(ii) &
!$omp& map(alloc: adda_filter_strong, adda_filter_weak, dg2fv, gamma_in, halo_offset, ibound_icode, ielem_er) &
!$omp& map(alloc: ielem_er1, ielem_er1dt, ielem_er1er2, ielem_er2, ielem_er2dt, ielem_ibounds, ielem_idegfree) &
!$omp& map(alloc: ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior, ielem_inumneighbours) &
!$omp& map(alloc: ielem_iorder, ielem_itotalpoints, ielem_linc, ielem_lwcx2, ielem_minedge, ielem_totvolume) &
!$omp& map(alloc: ielem_types_faces, ielem_wcx, integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_janaf) &
!$omp& map(alloc: mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, qp_array_qp_weight, qp_array_x, qp_array_y) &
!$omp& map(alloc: qp_array_z, rec_gradients, rec_gradients2, rec_ihexb, rec_ihexl, rec_ihexn, rec_local, rec_qpoints) &
!$omp& map(alloc: rec_vpoints, rec_nvpoints) &
!$omp& map(alloc: rec_uleft, rec_uleftturb, rec_volume, rg_hzero, rg_molm, solhir, u_c_val, u_ct_val)
#else
!$omp do &
!$omp& private(i, iconsidered, ii)
#endif
      do ii = 1, nof_interior
         block
            real, dimension(1:gpu_max_nvar_total) :: maxvars, aver_vars, sumvars, utmin, utmax

            i = el_int(ii)
            iconsidered = i
            if (((ielem_troubled(i) .eq. 1) .and. (ielem_reduce(i) .eq. 1)) .or. ((ielem_full(i) .eq. 0) .and. (ielem_troubled(i) &
               & .eq. 1))) then

               if (mood .eq. 1) then
                  if (ielem_mood(i) .gt. 0) then
                     if (adda .eq. 1) call adda_filter(n, iconsidered)

                     call find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)
                     call compute_muscl_reconstruction(n, iconsidered, utmin, utmax)
                  end if

               else

                  if (adda .eq. 1) call adda_filter(n, iconsidered)

                  call find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)
                  call compute_muscl_reconstruction(n, iconsidered, utmin, utmax)

               end if

            end if
         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, iconsidered) &
!$omp& firstprivate(n, adda, mood, nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_full, ielem_mood, ielem_reduce, ielem_troubled) &
!$omp& private(ii) &
!$omp& map(alloc: adda_filter_strong, adda_filter_weak, dg2fv, gamma_in, halo_offset, ibound_icode, ielem_er) &
!$omp& map(alloc: ielem_er1, ielem_er1dt, ielem_er1er2, ielem_er2, ielem_er2dt, ielem_ibounds, ielem_idegfree) &
!$omp& map(alloc: ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior, ielem_inumneighbours) &
!$omp& map(alloc: ielem_iorder, ielem_itotalpoints, ielem_linc, ielem_lwcx2, ielem_minedge, ielem_totvolume) &
!$omp& map(alloc: ielem_types_faces, ielem_wcx, integ_basis_dg_value, integ_basis_value, integ_basis_valuec, mp_janaf) &
!$omp& map(alloc: mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, qp_array_qp_weight, qp_array_x, qp_array_y) &
!$omp& map(alloc: qp_array_z, rec_gradients, rec_gradients2, rec_ihexb, rec_ihexl, rec_ihexn, rec_local, rec_qpoints) &
!$omp& map(alloc: rec_vpoints, rec_nvpoints) &
!$omp& map(alloc: rec_uleft, rec_uleftturb, rec_volume, rg_hzero, rg_molm, solhir, u_c_val, u_ct_val)
#else
!$omp do &
!$omp& private(i, iconsidered, ii)
#endif
      do ii = 1, nof_bounded
         block
            real, dimension(1:gpu_max_nvar_total) :: maxvars, aver_vars, sumvars, utmin, utmax

            i = el_bnd(ii)
            iconsidered = i

            if (((ielem_troubled(i) .eq. 1) .and. (ielem_reduce(i) .eq. 1)) .or. ((ielem_full(i) .eq. 0) .and. (ielem_troubled(i) &
               & .eq. 1))) then

               if (mood .eq. 1) then
                  if (ielem_mood(i) .gt. 0) then
                     if (adda .eq. 1) call adda_filter(n, iconsidered)

                     call find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)
                     call compute_muscl_reconstruction(n, iconsidered, utmin, utmax)
                  end if

               else

                  if (adda .eq. 1) call adda_filter(n, iconsidered)

                  call find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)
                  call compute_muscl_reconstruction(n, iconsidered, utmin, utmax)

               end if

            end if
         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine muscl


   subroutine solutiontriav2(n)
      implicit none
      ! In a guarded 3D branch, dimensiona is the z-component index.
      ! Shared work arrays retain their two-component capacity in 2D builds.
      integer :: mm_i
      integer :: mm_j
      real :: mm_sum
!> @brief
!> subroutine for extrapolating the unlimited reconstructed values for diffusive fluxes in 3d
      integer, intent(in) :: n

      integer :: i, l, iex, nvar, ngp
      integer :: k, ideg, nfaces, ggs, iqp
      integer :: ihgt, ihgj
      real :: ax, ay, az
      real :: dx, dy, dz, gk
      real :: mp_pinfl, gammal

      integer :: kmaxe

      kmaxe = xmpielrank(n)

#ifdef xpu
      !$omp target teams distribute parallel do &
      !$omp& private(i, l, iex, nvar, ngp, k, ideg, nfaces, ggs, iqp, ihgt, ihgj, ax, ay, az, dx, dy, dz, gk, mp_pinfl, gammal) &
      !$omp& private(mm_i, mm_j, mm_sum) &
      !$omp& firstprivate(dimensiona, icoupleturb, nof_variables, passivescalar, poly, qp_line, qp_quad, qp_triangle) &
      !$omp& firstprivate(turbulence, turbulenceequations, zero, n) &
      !$omp& map(alloc: ielem_ggs, ielem_idegfree, ielem_ifca, ielem_types_faces, ielem_xxc, ielem_yyc, ielem_zzc) &
      !$omp& map(alloc: rec_gradf, rec_gradientsturb, rec_grads, rec_invccjac, rec_qpoints, rec_uleftturb) &
      !$omp& map(alloc: rec_uleftturbv, rec_uleftv, rec_vext_ref, u_ct_val, xmpielrank) &
      !$omp& map(alloc: ielem_totvolume)
#else
      !$omp do &
      !$omp& private(gk, ax, ay, az, dx, dy, dz, gammal, ggs, i, ideg, iex, ihgj, ihgt, iqp) &
      !$omp& private(k, l, mm_i, mm_j, mm_sum, mp_pinfl, nfaces, ngp, nvar)
#endif
      do i = 1, xmpielrank(n)
         block
            real :: mm_old(1:gpu_max_dim)
            real, dimension(1:gpu_max_dim) :: ugradloc
            real, dimension(1:gpu_max_dim, 1:gpu_max_dim) :: ainvjt
            real, dimension(1:gpu_max_dim, 1:gpu_max_dim) :: vextc
            real, dimension(1:gpu_max_nvar) :: leftv


            nfaces = ielem_ifca(i)
            do l = 1, nfaces
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  do iex = 1, nof_variables - 1
                     do ihgt = 1, dimensiona
                        rec_uleftv(i, ihgt, iex, l, ngp) = zero
                     end do
                  end do
                  if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
                     do nvar = 1, turbulenceequations + passivescalar
                        do ihgt = 1, dimensiona
                           rec_uleftturbv(i, ihgt, nvar, l, ngp) = zero
                        end do
                     end do
                  end if

               end do
            end do

            ! inv Jacobian transpose (your original transpose fill)
            do ihgt = 1, dimensiona
               do ihgj = 1, dimensiona
                  ainvjt(ihgt, ihgj) = rec_invccjac(i, ihgj, ihgt)
               end do
            end do

            ideg = ielem_idegfree(i)
            nfaces = ielem_ifca(i)
            ggs = ielem_ggs(i)

            do l = 1, nfaces

               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if

               select case (ggs)

               case (0)
                  ! ------------------------------------------
                  ! GGS=0 : compute gradients using basis derivs
                  ! ------------------------------------------
                  do ngp = 1, iqp
                     ax = rec_qpoints(i, l, ngp, 1)
                     ay = rec_qpoints(i, l, ngp, 2)
                     if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

                     ! turbulence/passive first
                     if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then

                        if (icoupleturb .eq. 0) then
                           do nvar = 1, turbulenceequations + passivescalar
                              rec_uleftturb(i, nvar, l, ngp) = u_ct_val(i, 1, nvar)
                           end do
                        end if

                        do nvar = 1, turbulenceequations + passivescalar

                           ugradloc = zero

                           if (dimensiona .eq. 3) then
                              select case (poly)
                              case (1)
                                 do k = 1, ideg
                                    dx = dfx(ax, ay, az, k, i); dy = dfy(ax, ay, az, k, i); dz = dfz(ax, ay, az, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                    ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                                 end do
                              case (2)
                                 do k = 1, ideg
                                    dx = dlx(ax, ay, az, k, i); dy = dly(ax, ay, az, k, i); dz = dlz(ax, ay, az, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                    ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                                 end do
                              case (4)
                                 do k = 1, ideg
                                    dx = tl3dx(ax, ay, az, k, i); dy = tl3dy(ax, ay, az, k, i); dz = tl3dz(ax, ay, az, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                    ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                                 end do
                              end select
                           else
#ifndef xpu
                              if (poly .eq. 2) then
                                 do k = 1, ideg
                                    dx = dl2dx(ax, ay, k, i); dy = dl2dy(ax, ay, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                 end do
                              else if (poly .eq. 4) then
#else
                              if (poly .eq. 4) then
#endif
                                 do k = 1, ideg
                                    dx = tl2dx(ax, ay, k, i); dy = tl2dy(ax, ay, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                 end do
                              else
                                 do k = 1, ideg
                                    dx = df2dx(ax, ay, k, i); dy = df2dy(ax, ay, k, i)
                                    gk = rec_gradientsturb(i, 1, k, nvar)
                                    ugradloc(1) = ugradloc(1) + gk * dx
                                    ugradloc(2) = ugradloc(2) + gk * dy
                                 end do
                              end if
                           end if

                           do mm_i = 1, dimensiona
                              mm_sum = zero
                              do mm_j = 1, dimensiona
                                 mm_sum = mm_sum + ainvjt(mm_i, mm_j) * ugradloc(mm_j)
                              end do
                              rec_uleftturbv(i, mm_i, nvar, l, ngp) = mm_sum
                           end do
                        end do
                     end if


                     ! viscous gradients (mean flow)
                     do iex = 1, nof_variables - 1

                        ugradloc = zero

                        if (dimensiona .eq. 3) then
                           select case (poly)
                           case (1)
                              do k = 1, ideg
                                 dx = dfx(ax, ay, az, k, i); dy = dfy(ax, ay, az, k, i); dz = dfz(ax, ay, az, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                                 ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                              end do
                           case (2)
                              do k = 1, ideg
                                 dx = dlx(ax, ay, az, k, i); dy = dly(ax, ay, az, k, i); dz = dlz(ax, ay, az, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                                 ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                              end do
                           case (4)
                              do k = 1, ideg
                                 dx = tl3dx(ax, ay, az, k, i); dy = tl3dy(ax, ay, az, k, i); dz = tl3dz(ax, ay, az, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                                 ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                              end do
                           end select
                        else
#ifndef xpu
                           if (poly .eq. 2) then
                              do k = 1, ideg
                                 dx = dl2dx(ax, ay, k, i); dy = dl2dy(ax, ay, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                              end do
                           else if (poly .eq. 4) then
#else
                           if (poly .eq. 4) then
#endif
                              do k = 1, ideg
                                 dx = tl2dx(ax, ay, k, i); dy = tl2dy(ax, ay, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                              end do
                           else
                              do k = 1, ideg
                                 dx = df2dx(ax, ay, k, i); dy = df2dy(ax, ay, k, i)
                                 gk = rec_gradf(i, iex, k)
                                 ugradloc(1) = ugradloc(1) + gk * dx
                                 ugradloc(2) = ugradloc(2) + gk * dy
                              end do
                           end if
                        end if

                        do mm_i = 1, dimensiona
                           mm_sum = zero
                           do mm_j = 1, dimensiona
                              mm_sum = mm_sum + ainvjt(mm_i, mm_j) * ugradloc(mm_j)
                           end do
                           rec_uleftv(i, mm_i, iex, l, ngp) = mm_sum
                        end do

                     end do

                  end do ! ngp

               case (1)
                  ! ------------------------------------------
                  ! GGS=1 : gradients already stored in rec_grads
                  ! ------------------------------------------
                  do ngp = 1, iqp

                     if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
                        if (icoupleturb .eq. 0) then
                           do nvar = 1, turbulenceequations + passivescalar
                              rec_uleftturb(i, nvar, l, ngp) = u_ct_val(i, 1, nvar)
                           end do
                        end if
                        do nvar = 1, turbulenceequations + passivescalar
                           rec_uleftturbv(i, 1:dimensiona, nvar, l, ngp) = rec_grads(i, nof_variables - 1 + nvar, 1:dimensiona)
                        end do
                     end if


                     do iex = 1, nof_variables - 1
                        rec_uleftv(i, 1:dimensiona, iex, l, ngp) = rec_grads(i, iex, 1:dimensiona)
                     end do

                  end do

               end select

            end do ! faces

            ! ----  final "element center gradient" part, compute derivs on-the-fly ----
            if (ggs .eq. 0) then

               vextc(1, 1) = ielem_xxc(i)
               vextc(1, 2) = ielem_yyc(i)
               if (dimensiona .eq. 3) vextc(1, dimensiona) = ielem_zzc(i)

               do mm_j = 1, dimensiona
                  mm_old(mm_j) = vextc(1, mm_j) - rec_vext_ref(i, mm_j)
               end do
               do mm_i = 1, dimensiona
                  vextc(1, mm_i) = zero
                  do mm_j = 1, dimensiona
                     vextc(1, mm_i) = vextc(1, mm_i) + rec_invccjac(i, mm_i, mm_j) * mm_old(mm_j)
                  end do
               end do

               ax = vextc(1, 1)
               ay = vextc(1, 2)
               if (dimensiona .eq. 3) az = vextc(1, dimensiona)

               do iex = 1, nof_variables - 1

                  ugradloc = zero

                  if (dimensiona .eq. 3) then
                     select case (poly)
                     case (1)
                        do k = 1, ideg
                           dx = dfx(ax, ay, az, k, i); dy = dfy(ax, ay, az, k, i); dz = dfz(ax, ay, az, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                           ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                        end do
                     case (2)
                        do k = 1, ideg
                           dx = dlx(ax, ay, az, k, i); dy = dly(ax, ay, az, k, i); dz = dlz(ax, ay, az, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                           ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                        end do
                     case (4)
                        do k = 1, ideg
                           dx = tl3dx(ax, ay, az, k, i); dy = tl3dy(ax, ay, az, k, i); dz = tl3dz(ax, ay, az, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                           ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                        end do
                     end select
                  else
#ifndef xpu
                     if (poly .eq. 2) then
                        do k = 1, ideg
                           dx = dl2dx(ax, ay, k, i); dy = dl2dy(ax, ay, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                        end do
                     else if (poly .eq. 4) then
#else
                     if (poly .eq. 4) then
#endif
                        do k = 1, ideg
                           dx = tl2dx(ax, ay, k, i); dy = tl2dy(ax, ay, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                        end do
                     else
                        do k = 1, ideg
                           dx = df2dx(ax, ay, k, i); dy = df2dy(ax, ay, k, i)
                           gk = rec_gradf(i, iex, k)
                           ugradloc(1) = ugradloc(1) + gk * dx
                           ugradloc(2) = ugradloc(2) + gk * dy
                        end do
                     end if
                  end if

                  do mm_i = 1, dimensiona
                     mm_sum = zero
                     do mm_j = 1, dimensiona
                        mm_sum = mm_sum + ainvjt(mm_i, mm_j) * ugradloc(mm_j)
                     end do
                     rec_grads(i, iex, mm_i) = mm_sum
                  end do
               end do

               if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
                  do iex = 1, turbulenceequations + passivescalar

                     ugradloc = zero

                     if (dimensiona .eq. 3) then
                        select case (poly)
                        case (1)
                           do k = 1, ideg
                              dx = dfx(ax, ay, az, k, i); dy = dfy(ax, ay, az, k, i); dz = dfz(ax, ay, az, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                              ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                           end do
                        case (2)
                           do k = 1, ideg
                              dx = dlx(ax, ay, az, k, i); dy = dly(ax, ay, az, k, i); dz = dlz(ax, ay, az, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                              ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                           end do
                        case (4)
                           do k = 1, ideg
                              dx = tl3dx(ax, ay, az, k, i); dy = tl3dy(ax, ay, az, k, i); dz = tl3dz(ax, ay, az, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                              ugradloc(dimensiona) = ugradloc(dimensiona) + gk * dz
                           end do
                        end select
                     else
#ifndef xpu
                        if (poly .eq. 2) then
                           do k = 1, ideg
                              dx = dl2dx(ax, ay, k, i); dy = dl2dy(ax, ay, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                           end do
                        else if (poly .eq. 4) then
#else
                        if (poly .eq. 4) then
#endif
                           do k = 1, ideg
                              dx = tl2dx(ax, ay, k, i); dy = tl2dy(ax, ay, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                           end do
                        else
                           do k = 1, ideg
                              dx = df2dx(ax, ay, k, i); dy = df2dy(ax, ay, k, i)
                              gk = rec_gradientsturb(i, 1, k, iex)
                              ugradloc(1) = ugradloc(1) + gk * dx
                              ugradloc(2) = ugradloc(2) + gk * dy
                           end do
                        end if
                     end if

                     do mm_i = 1, dimensiona
                        mm_sum = zero
                        do mm_j = 1, dimensiona
                           mm_sum = mm_sum + ainvjt(mm_i, mm_j) * ugradloc(mm_j)
                        end do
                        rec_grads(i, nof_variables - 1 + iex, mm_i) = mm_sum
                     end do
                  end do

               end if


            end if

         end block
      end do
#ifdef xpu
      !$omp end target teams distribute parallel do
#else
      !$omp end do
#endif

   end subroutine solutiontriav2

   subroutine compute_linear_reconstruction_acc2(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, kmaxe, l, ngp, iqp, ideg, iex
      integer :: degree, zpow, ypow, xpow, kk, ktail, ip
      real :: ax, ay, az, phik
      real :: raw_basis, volinv, xterm, yterm, zterm

      kmaxe = xmpielrank(n)
#ifdef xpu

      !$omp target teams distribute parallel do &
      !$omp& firstprivate(nof_variables, dimensiona, turbulenceequations, passivescalar, dg, ees, wenwrt, poly) &
      !$omp& firstprivate(idegfree, qp_quad, qp_triangle, qp_line, zero, gamma, oo2, r_gas) &
      !$omp& map(alloc: xmpielrank) &
      !$omp& map(alloc: u_c_val, rec_uleft) &
      !$omp& map(alloc: ielem_ifca, ielem_types_faces, ielem_iorder, rec_qpoints, rec_gradients) &
      !$omp& map(alloc: rec_volume, ielem_totvolume, integ_basis_value) &
      !$omp& firstprivate(n, kmaxe) &
      !$omp& private(i, l, ngp, iqp, ideg, iex, ax, ay, az, phik) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, raw_basis, volinv, xterm, yterm, zterm)
#else
      !$omp do private(i, l, ngp, iqp, ideg, iex, ax, ay, az, phik) &
      !$omp& private(degree, zpow, ypow, xpow, kk, ktail, ip, raw_basis, volinv, xterm, yterm, zterm)
#endif
      do i = 1, kmaxe
         block
            real :: du(1:gpu_max_nvar_total)

            ideg = idegfree

            do l = 1, ielem_ifca(i)
               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if
               do ngp = 1, iqp
                  do iex = 1, nof_variables
                     rec_uleft(i, iex, l, ngp) = zero
                  end do
               end do
            end do

            do l = 1, ielem_ifca(i)

               if (dimensiona .eq. 3) then
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle
                  end if
               else
                  iqp = qp_line
               end if

               do ngp = 1, iqp
                  ax = rec_qpoints(i, l, ngp, 1)
                  ay = rec_qpoints(i, l, ngp, 2)
                  az = zero
                  if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)
                  volinv = 1.00 / rec_volume(1, 1, i)

                  do iex = 1, nof_variables
                     du(iex) = zero
                  end do

                  kk = 0
                  if (dimensiona .eq. 3) then
                     do degree = 1, ielem_iorder(i)
                        do zpow = 0, degree
                           zterm = 1.00
                           do ip = 1, zpow
                              zterm = zterm * az
                           end do
                           do ypow = 0, degree - zpow
                              xpow = degree - zpow - ypow
                              kk = kk + 1
                              if (kk .le. ideg) then
                                 xterm = 1.00
                                 do ip = 1, xpow
                                    xterm = xterm * ax
                                 end do
                                 yterm = 1.00
                                 do ip = 1, ypow
                                    yterm = yterm * ay
                                 end do
                                 raw_basis = xterm * yterm * zterm
                                 phik = raw_basis - integ_basis_value(i, kk) * volinv
                                 do iex = 1, nof_variables
                                    du(iex) = du(iex) + phik * rec_gradients(i, 1, kk, iex)
                                 end do

                              end if
                           end do
                        end do
                     end do
                  else
                     do degree = 1, ielem_iorder(i)
                        do ypow = 0, degree
                           xpow = degree - ypow
                           kk = kk + 1
                           if (kk .le. ideg) then
                              xterm = 1.00
                              do ip = 1, xpow
                                 xterm = xterm * ax
                              end do
                              yterm = 1.00
                              do ip = 1, ypow
                                 yterm = yterm * ay
                              end do
                              raw_basis = xterm * yterm
                              phik = raw_basis - integ_basis_value(i, kk) * volinv
                              do iex = 1, nof_variables
                                 du(iex) = du(iex) + phik * rec_gradients(i, 1, kk, iex)
                              end do

                           end if
                        end do
                     end do
                  end if

                  do ktail = kk + 1, ideg
                     phik = -integ_basis_value(i, ktail) * volinv
                     do iex = 1, nof_variables
                        du(iex) = du(iex) + phik * rec_gradients(i, 1, ktail, iex)
                     end do
                  end do

                  do iex = 1, nof_variables
                     rec_uleft(i, iex, l, ngp) = u_c_val(i, 1, iex) + du(iex)
                  end do

               end do
            end do
         end block
      end do
#ifdef xpu
      !$omp end target teams distribute parallel do
#else
      !$omp end do
#endif
   end subroutine compute_linear_reconstruction_acc2

   subroutine least_squares(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i

#ifdef xpu
!$omp target teams distribute parallel do private(i) &
!$omp& firstprivate(n, nof_interior) &
!$omp& map(alloc: el_int) &
!$omp& private(ii) &
!$omp& map(alloc: gamma_in, halo_offset, ielem_admis, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley) &
!$omp& map(alloc: ielem_ggs, ielem_idegfree, ielem_ifca, ielem_ineigh, ielem_inumneighbours, ielem_surf) &
!$omp& map(alloc: ielem_totvolume, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradf) &
!$omp& map(alloc: rec_gradients, rec_gradients2, rec_gradientsc, rec_gradientsc2, rec_gradientsturb, rec_grads) &
!$omp& map(alloc: rec_ihexb, rec_ihexbc, rec_ihexl, rec_ihexlc, rec_ihexn, rec_ihexnc, rec_invmat_stencilt) &
!$omp& map(alloc: rec_invmat_stenciltc, rec_local, rec_periodicflag, rg_hzero, rg_molm, rg_thetag, solhir, u_c_val) &
!$omp& map(alloc: u_ct_val)
#else
!$omp do private(i) &
!$omp& private(ii)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         call allgrads_inner(n, i)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

#ifdef xpu
!$omp target teams distribute parallel do private(i) &
!$omp& firstprivate(n, nof_bounded) &
!$omp& map(alloc: el_bnd) &
!$omp& private(ii) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_admis, ielem_bleedn, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley) &
!$omp& map(alloc: ielem_ggs, ielem_ibounds, ielem_idegfree, ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb) &
!$omp& map(alloc: ielem_inumneighbours, ielem_nodes_faces, ielem_surf, ielem_totvolume, ielem_types_faces) &
!$omp& map(alloc: ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf, mp_r_in, mp_thigh_in, mp_tlow_in) &
!$omp& map(alloc: mp_tmid_in, rec_g0, rec_gradf, rec_gradients, rec_gradients2, rec_gradientsc, rec_gradientsc2) &
!$omp& map(alloc: rec_gradientsturb, rec_grads, rec_ihexb, rec_ihexbc, rec_ihexl, rec_ihexlc, rec_ihexn, rec_ihexnc) &
!$omp& map(alloc: rec_invmat_stencilt, rec_invmat_stenciltc, rec_k0, rec_local, rec_mrf, rec_periodicflag, rec_rotvel) &
!$omp& map(alloc: rec_stencils, rec_tempsq, rec_tempsqmat, rec_velinvlsqmat, rec_vellsq, rec_volume_w, rec_wall) &
!$omp& map(alloc: rec_wallcoeff, rec_wallcoefg, rec_weightl, rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb) &
!$omp& map(alloc: rgs_cb, solhir, u_c_val, u_ct_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do private(i) &
!$omp& private(ii)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         call allgrads_mix(n, i)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine least_squares

! subroutine least_squares(n)
!   implicit none
!   integer, intent(in) :: n
!
!
!   !firstly all the mean
! #ifdef xpu
! !$omp barrier
! !$omp master
! call compute_gradients_mean_lsq_acc(n)
! !$omp end master
! !$omp barrier
! #else
! call compute_gradients_mean_lsq_acc(n)
! #endif
!
!
!
! if (initcond.eq.95) then
!
! call compute_gradients_inner_mean_lsq_viscous(n)  !mean viscous
!
!
!
!
! else
!
! call compute_gradients_inner_mean_lsq_viscous(n)  !mean viscous
! call compute_gradients_wall_mean_lsq_viscous      !wall viscous (only if i have some in my cpu)
!
! end if
!
!
!
!   if (nof_interior.gt.0) then
!     if (dg.eq.1) then
!       call lsq_int_mean_lsq_stage(n)
!     else
!       if ((itestcase.ge.1).and.(itestcase.le.4)) then
!         call lsq_int_mean_lsq_stage(n)
!       end if
!
!       if ((initcond.eq.95).and.((itestcase.ge.1).and.(itestcase.le.3))) then
!         call lsq_int_mean_ggs_init_stage(n)
!       end if
!
!       if (itestcase.eq.4) then
!         call lsq_int_mean_lsq_visc_stage(n)
!         call lsq_int_mean_ggs_case4_stage(n)
!
!         if (turbulence.eq.1) then
!           call lsq_int_turb_ggs_g0_stage(n)
!           call lsq_int_turb_lsq_g0_stage(n)
!           call lsq_int_turb_lsq_visc_stage(n)
!           call lsq_int_turb_lsq_g1_stage(n)
!           call lsq_int_turb_ggs_g1_stage(n)
!         end if
!       end if
!     end if
!   end if
!
!   if (nof_bounded.gt.0) then
!     if (dg.eq.1) then
!       call lsq_bnd_mean_lsq_stage(n)
!     else if (fastest.ne.1) then
!       if ((itestcase.ge.1).and.(itestcase.le.4)) then
!         call lsq_bnd_mean_lsq_stage(n)
!       end if
!
!       if ((initcond.eq.95).and.((itestcase.ge.1).and.(itestcase.le.3))) then
!         call lsq_bnd_mean_ggs_init_stage(n)
!       end if
!
!       if (itestcase.eq.4) then
!         call lsq_bnd_mean_lsq_visc_stage(n)
!         call lsq_bnd_wall_mean_lsq_stage(n)
!         call lsq_bnd_mean_ggs_case4_stage(n)
!
!         if (turbulence.eq.1) then
!           call lsq_bnd_turb_ggs_g0_stage(n)
!           call lsq_bnd_turb_lsq_g0_stage(n)
!           call lsq_bnd_turb_lsq_visc_stage(n)
!           call lsq_bnd_wall_turb_lsq_stage(n)
!           call lsq_bnd_turb_lsq_g1_stage(n)
!           call lsq_bnd_turb_ggs_g1_stage(n)
!         end if
!       end if
!     end if
!   end if
!
! end subroutine

! subroutine least_squares(n)
!   implicit none
!   integer, intent(in) :: n
!
!
!   !firstly all the mean
! #ifdef xpu
! !$omp barrier
! !$omp master
! call compute_gradients_mean_lsq_acc(n)
! !$omp end master
! !$omp barrier
! #else
! call compute_gradients_mean_lsq_acc(n)
! #endif
!
!
!
! if (initcond.eq.95) then
!
! call compute_gradients_inner_mean_lsq_viscous(n)
! call compute_gradients_inner_mean_lsq_viscous(n)
!
! else
!
! call compute_gradients_inner_mean_lsq_viscous(n)
!
!
! end if
!
!
!
!   if (nof_interior.gt.0) then
!     if (dg.eq.1) then
!       call lsq_int_mean_lsq_stage(n)
!     else
!       if ((itestcase.ge.1).and.(itestcase.le.4)) then
!         call lsq_int_mean_lsq_stage(n)
!       end if
!
!       if ((initcond.eq.95).and.((itestcase.ge.1).and.(itestcase.le.3))) then
!         call lsq_int_mean_ggs_init_stage(n)
!       end if
!
!       if (itestcase.eq.4) then
!         call lsq_int_mean_lsq_visc_stage(n)
!         call lsq_int_mean_ggs_case4_stage(n)
!
!         if (turbulence.eq.1) then
!           call lsq_int_turb_ggs_g0_stage(n)
!           call lsq_int_turb_lsq_g0_stage(n)
!           call lsq_int_turb_lsq_visc_stage(n)
!           call lsq_int_turb_lsq_g1_stage(n)
!           call lsq_int_turb_ggs_g1_stage(n)
!         end if
!       end if
!     end if
!   end if
!
!   if (nof_bounded.gt.0) then
!     if (dg.eq.1) then
!       call lsq_bnd_mean_lsq_stage(n)
!     else if (fastest.ne.1) then
!       if ((itestcase.ge.1).and.(itestcase.le.4)) then
!         call lsq_bnd_mean_lsq_stage(n)
!       end if
!
!       if ((initcond.eq.95).and.((itestcase.ge.1).and.(itestcase.le.3))) then
!         call lsq_bnd_mean_ggs_init_stage(n)
!       end if
!
!       if (itestcase.eq.4) then
!         call lsq_bnd_mean_lsq_visc_stage(n)
!         call lsq_bnd_wall_mean_lsq_stage(n)
!         call lsq_bnd_mean_ggs_case4_stage(n)
!
!         if (turbulence.eq.1) then
!           call lsq_bnd_turb_ggs_g0_stage(n)
!           call lsq_bnd_turb_lsq_g0_stage(n)
!           call lsq_bnd_turb_lsq_visc_stage(n)
!           call lsq_bnd_wall_turb_lsq_stage(n)
!           call lsq_bnd_turb_lsq_g1_stage(n)
!           call lsq_bnd_turb_ggs_g1_stage(n)
!         end if
!       end if
!     end if
!   end if
!
! end subroutine

   subroutine lsq_int_mean_lsq_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: gamma_in, halo_offset, ielem_admis, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_gradients, rec_gradientsc, rec_ihexb, rec_ihexbc, rec_ihexl, rec_ihexlc, rec_ihexn, rec_ihexnc) &
!$omp& map(alloc: rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, rec_periodicflag, rg_hzero, rg_molm, solhir) &
!$omp& map(alloc: u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
!     if ((dg.eq.1).or.(ielem_ggs(i).eq.0).or.(ielem_ggs(i).eq.1)) then
         call compute_gradients_mean_lsq(n, i, number_of_dog, number_of_nei)
!     end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_mean_lsq_stage

   subroutine lsq_int_mean_ggs_init_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: gamma_in, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley, ielem_ifca, ielem_ineigh) &
!$omp& map(alloc: ielem_surf, ielem_totvolume, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_grads, rg_hzero, rg_molm, rg_thetag, u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
!     if ((ielem_ggs(i).eq.0).or.(ielem_ggs(i).eq.1)) then
         call compute_gradients_inner_mean_ggs_viscous(n, i, number_of_dog, number_of_nei)
!     end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_mean_ggs_init_stage

   subroutine lsq_int_mean_lsq_visc_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: gamma_in, halo_offset, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradf) &
!$omp& map(alloc: rec_ihexb, rec_ihexl, rec_ihexn, rec_invmat_stencilt, rec_local, rg_hzero, rg_molm, rg_thetag) &
!$omp& map(alloc: solhir, u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_inner_mean_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_mean_lsq_visc_stage

   subroutine lsq_int_mean_ggs_case4_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: gamma_in, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley, ielem_ifca, ielem_ineigh) &
!$omp& map(alloc: ielem_surf, ielem_totvolume, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_grads, rg_hzero, rg_molm, rg_thetag, u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_inner_mean_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_mean_ggs_case4_stage

   subroutine lsq_int_turb_ggs_g0_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: ielem_faceanglex, ielem_faceangley, ielem_ifca, ielem_ineigh, ielem_surf, ielem_totvolume) &
!$omp& map(alloc: rec_gradientsturb, rec_grads, u_c_val, u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_inner_turb_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_turb_ggs_g0_stage

   subroutine lsq_int_turb_lsq_g0_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: halo_offset, ielem_admis, rec_gradients2, rec_gradientsc2, rec_ihexb, rec_ihexbc, rec_ihexl) &
!$omp& map(alloc: rec_ihexlc, rec_ihexn, rec_ihexnc, rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, solhir) &
!$omp& map(alloc: u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_turb_lsq(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_turb_lsq_g0_stage

   subroutine lsq_int_turb_lsq_visc_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: halo_offset, rec_gradientsturb, rec_ihexb, rec_ihexl, rec_ihexn, rec_invmat_stencilt, rec_local) &
!$omp& map(alloc: solhir, u_c_val, u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_turb_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_turb_lsq_visc_stage

   subroutine lsq_int_turb_lsq_g1_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: halo_offset, ielem_admis, rec_gradients2, rec_gradientsc2, rec_ihexb, rec_ihexbc, rec_ihexl) &
!$omp& map(alloc: rec_ihexlc, rec_ihexn, rec_ihexnc, rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, solhir) &
!$omp& map(alloc: u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_turb_lsq(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_turb_lsq_g1_stage

   subroutine lsq_int_turb_ggs_g1_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_interior) &
!$omp& map(alloc: el_int, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: ielem_faceanglex, ielem_faceangley, ielem_ifca, ielem_ineigh, ielem_surf, ielem_totvolume) &
!$omp& map(alloc: rec_gradientsturb, rec_grads, u_c_val, u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_interior
         i = el_int(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_inner_turb_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_int_turb_ggs_g1_stage

   subroutine lsq_bnd_mean_lsq_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: gamma_in, halo_offset, ielem_admis, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_gradients, rec_gradientsc, rec_ihexb, rec_ihexbc, rec_ihexl, rec_ihexlc, rec_ihexn, rec_ihexnc) &
!$omp& map(alloc: rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, rec_periodicflag, rg_hzero, rg_molm, solhir) &
!$omp& map(alloc: u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
!     if ((dg.eq.1).or.(ielem_ggs(i).eq.0).or.(ielem_ggs(i).eq.1)) then
         call compute_gradients_mean_lsq(n, i, number_of_dog, number_of_nei)
!     end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_mean_lsq_stage

   subroutine lsq_bnd_mean_ggs_init_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_bleedn, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley) &
!$omp& map(alloc: ielem_ibounds, ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_nodes_faces, ielem_surf) &
!$omp& map(alloc: ielem_totvolume, ielem_types_faces, ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf) &
!$omp& map(alloc: mp_r_in, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_grads, rec_ihexl, rec_ihexn, rec_local, rec_mrf) &
!$omp& map(alloc: rec_rotvel, rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
!     if ((ielem_ggs(i).eq.0).or.(ielem_ggs(i).eq.1)) then
         call compute_gradients_mix_mean_ggs_viscous(n, i, number_of_dog, number_of_nei)
!     end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_mean_ggs_init_stage

   subroutine lsq_bnd_mean_lsq_visc_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours, rec_wall) &
!$omp& map(alloc: gamma_in, halo_offset, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradf) &
!$omp& map(alloc: rec_ihexb, rec_ihexl, rec_ihexn, rec_invmat_stencilt, rec_local, rg_hzero, rg_molm, rg_thetag) &
!$omp& map(alloc: solhir, u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if ((ielem_ggs(i) .eq. 0) .and. (rec_wall(i) .eq. 0)) then
            call compute_gradients_inner_mean_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_mean_lsq_visc_stage

   subroutine lsq_bnd_wall_mean_lsq_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours, rec_wall) &
!$omp& map(alloc: catalytic_con, gamma_in, halo_offset, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_g0, rec_gradf, rec_ihexb, rec_ihexl, rec_ihexn, rec_k0, rec_local, rec_stencils, rec_tempsq) &
!$omp& map(alloc: rec_tempsqmat, rec_velinvlsqmat, rec_vellsq, rec_volume_w, rec_wallcoeff, rec_wallcoefg) &
!$omp& map(alloc: rec_weightl, rg_hzero, rg_molm, rg_thetag, solhir, u_c_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if ((ielem_ggs(i) .eq. 0) .and. (rec_wall(i) .ne. 0)) then
            call compute_gradients_wall_mean_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_wall_mean_lsq_stage

   subroutine lsq_bnd_mean_ggs_case4_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_bleedn, ielem_dih, ielem_dih2, ielem_faceanglex, ielem_faceangley) &
!$omp& map(alloc: ielem_ibounds, ielem_ifca, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_nodes_faces, ielem_surf) &
!$omp& map(alloc: ielem_totvolume, ielem_types_faces, ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf) &
!$omp& map(alloc: mp_r_in, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_grads, rec_ihexl, rec_ihexn, rec_local, rec_mrf) &
!$omp& map(alloc: rec_rotvel, rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_mix_mean_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_mean_ggs_case4_stage

   subroutine lsq_bnd_turb_ggs_g0_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_bleedn, ielem_faceanglex, ielem_faceangley, ielem_ibounds, ielem_ifca) &
!$omp& map(alloc: ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_nodes_faces, ielem_surf, ielem_totvolume) &
!$omp& map(alloc: ielem_types_faces, ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf, mp_r_in) &
!$omp& map(alloc: mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradientsturb, rec_grads, rec_ihexl, rec_ihexn, rec_local) &
!$omp& map(alloc: rec_mrf, rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val, u_ct_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_mix_turb_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_turb_ggs_g0_stage

   subroutine lsq_bnd_turb_lsq_g0_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: halo_offset, ielem_admis, rec_gradients2, rec_gradientsc2, rec_ihexb, rec_ihexbc, rec_ihexl) &
!$omp& map(alloc: rec_ihexlc, rec_ihexn, rec_ihexnc, rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, solhir) &
!$omp& map(alloc: u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 0) then
            call compute_gradients_turb_lsq(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_turb_lsq_g0_stage

   subroutine lsq_bnd_turb_lsq_visc_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours, rec_wall) &
!$omp& map(alloc: halo_offset, rec_gradientsturb, rec_ihexb, rec_ihexl, rec_ihexn, rec_invmat_stencilt, rec_local) &
!$omp& map(alloc: solhir, u_c_val, u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if ((ielem_ggs(i) .eq. 0) .and. (rec_wall(i) .eq. 0)) then
            call compute_gradients_turb_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_turb_lsq_visc_stage

   subroutine lsq_bnd_wall_turb_lsq_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours, rec_wall) &
!$omp& map(alloc: halo_offset, ielem_walldist, rec_gradientsturb, rec_ihexb, rec_ihexl, rec_ihexn, rec_k0, rec_local) &
!$omp& map(alloc: rec_stencils, rec_velinvlsqmat, rec_vellsq, rec_volume_w, rec_wallcoeff, rec_weightl, solhir) &
!$omp& map(alloc: u_c_val, u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if ((ielem_ggs(i) .eq. 0) .and. (rec_wall(i) .ne. 0)) then
            call compute_gradients_wall_turb_lsq_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_wall_turb_lsq_stage

   subroutine lsq_bnd_turb_lsq_g1_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: halo_offset, ielem_admis, rec_gradients2, rec_gradientsc2, rec_ihexb, rec_ihexbc, rec_ihexl) &
!$omp& map(alloc: rec_ihexlc, rec_ihexn, rec_ihexnc, rec_invmat_stencilt, rec_invmat_stenciltc, rec_local, solhir) &
!$omp& map(alloc: u_ct_val)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_turb_lsq(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_turb_lsq_g1_stage

   subroutine lsq_bnd_turb_ggs_g1_stage(n)
      implicit none
      integer, intent(in) :: n
      integer :: ii, i, number_of_dog, number_of_nei
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n) private(ii, i, number_of_dog, number_of_nei) &
!$omp& firstprivate(nof_bounded) &
!$omp& map(alloc: el_bnd, ielem_ggs, ielem_idegfree, ielem_inumneighbours) &
!$omp& map(alloc: bleed_end, bleed_plenum, bleed_porosity, bleed_start, catalytic_con, gamma_in, halo_offset) &
!$omp& map(alloc: ibound_icode, ielem_bleedn, ielem_faceanglex, ielem_faceangley, ielem_ibounds, ielem_ifca) &
!$omp& map(alloc: ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_nodes_faces, ielem_surf, ielem_totvolume) &
!$omp& map(alloc: ielem_types_faces, ielem_walldist, inoder4_cord, mp_a_in, mp_janaf, mp_m, mp_pinf, mp_r_in) &
!$omp& map(alloc: mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_gradientsturb, rec_grads, rec_ihexl, rec_ihexn, rec_local) &
!$omp& map(alloc: rec_mrf, rg_hzero, rg_molm, rg_thetag, rg_vf, rgs_ab, rgs_bb, rgs_cb, solhir, u_c_val, u_ct_val) &
!$omp& map(alloc: axis_face)
#else
!$omp do private(ii, i, number_of_dog, number_of_nei)
#endif
      do ii = 1, nof_bounded
         i = el_bnd(ii)
         number_of_dog = ielem_idegfree(i)
         number_of_nei = ielem_inumneighbours(i)
         if (ielem_ggs(i) .eq. 1) then
            call compute_gradients_mix_turb_ggs_viscous(n, i, number_of_dog, number_of_nei)
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine lsq_bnd_turb_ggs_g1_stage

! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! !---------------------------------------------------------------------------------------------!
! !---------------------------------------------------------------------------------------------!
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! !!!!!!!!!!!!!!!!!!subroutine called to employ the least sqares linear interpolation!!!!!!!!!!!!
! !!!!!!!!!!!!!!!!!!!!!!!for determining the slopes of each cell in each direction!!!!!!!!!!!!!!!
! !!!!!!!!!!!!!!!!in a weighted average way with the inverse distance !!!!!!!!!!!!!!!!!!!!!!!!!!!
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine piecewise_constant(n)
      implicit none
!> @brief
!> subroutine for first-order scheme
      integer, intent(in) :: n
      integer :: i, iex
      integer :: kmaxe
      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(iex) &
!$omp& firstprivate(kmaxe, nof_variables, passivescalar, turbulence, turbulenceequations) &
!$omp& map(alloc: rec_uleft, rec_uleftturb, u_c_val, u_ct_val) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, iex)
#endif
      do i = 1, kmaxe
         do iex = 1, nof_variables
            rec_uleft(i, iex, :, :) = u_c_val(i, 1, iex)
         end do

         if ((turbulence .gt. 0) .or. (passivescalar .gt. 0)) then
            do iex = 1, turbulenceequations + passivescalar
               rec_uleftturb(i, iex, :, :) = u_ct_val(i, 1, iex)
            end do
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine piecewise_constant

   subroutine linear_scheme(n)
      implicit none
!> @brief
!> subroutine for linear type reconstruction
      integer, intent(in) :: n
      integer :: i
      integer :: kmaxe
      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(n, kmaxe) private(i) &
!$omp& map(alloc: gamma_in, ielem_ifca, ielem_iorder, ielem_totvolume, ielem_types_faces, integ_basis_dg_value) &
!$omp& map(alloc: integ_basis_value, integ_basis_valuec, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in) &
!$omp& map(alloc: rec_gradients, rec_gradients2, rec_qpoints, rec_uleft, rec_uleftturb, rec_volume, rg_hzero, rg_molm) &
!$omp& map(alloc: u_c_val, u_ct_val)
#else
!$omp do &
!$omp& private(i)
#endif
      do i = 1, kmaxe
         call compute_linear_reconstruction(n, i)
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine linear_scheme

   subroutine compute_linear_reconstruction(n, iconsidered)
      implicit none
!> @brief
!> subroutine for computing unlimited reconstructed solution (on-the-fly basis; stack only)
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      integer :: i, l, ngp, iqp, k, ideg, iex
      real :: ax, ay, az, phik
      real :: du(1:gpu_max_nvar_total)

      i = iconsidered
      ideg = idegfree

      do l = 1, ielem_ifca(i)
         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if
         do ngp = 1, iqp
            do iex = 1, nof_variables
               rec_uleft(i, iex, l, ngp) = zero
            end do
            if ((turbulenceequations + passivescalar) .ge. 1) then
               do iex = 1, turbulenceequations + passivescalar
                  rec_uleftturb(i, iex, l, ngp) = zero
               end do
            end if
         end do
      end do

      do l = 1, ielem_ifca(i)

         if (dimensiona .eq. 3) then
            if (ielem_types_faces(i, l) .eq. 5) then
               iqp = qp_quad
            else
               iqp = qp_triangle
            end if
         else
            iqp = qp_line
         end if

         do ngp = 1, iqp
            ax = rec_qpoints(i, l, ngp, 1)
            ay = rec_qpoints(i, l, ngp, 2)
            if (dimensiona .eq. 3) az = rec_qpoints(i, l, ngp, 3)

            do iex = 1, nof_variables
               du(iex) = zero
            end do
            if ((turbulenceequations + passivescalar) .ge. 1) then
               do iex = 1, turbulenceequations + passivescalar
                  du(nof_variables + iex) = zero
               end do
            end if

            do k = 1, ideg
               if (dimensiona .eq. 3) then
                  phik = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, 0, k)
               else
                  phik = basis_rec2d_value(n, ax, ay, ielem_iorder(i), i, ideg, 0, k)
               end if
               do iex = 1, nof_variables
                  du(iex) = du(iex) + phik * rec_gradients(i, 1, k, iex)
               end do
               if ((turbulenceequations + passivescalar) .ge. 1) then
                  do iex = 1, turbulenceequations + passivescalar
                     du(nof_variables + iex) = du(nof_variables + iex) + phik * rec_gradients2(i, 1, k, iex)
                  end do
               end if
            end do

            call extrapolate_bound_linear(n, du, l, ngp, i)
         end do
      end do

   end subroutine compute_linear_reconstruction

   ! Select the conserved-variable kernels. Primitive reconstruction uses the
   ! shared least_squares/linear_scheme/wenoweights_cons target loops instead.
   logical function reconstruction_acc_supported()
      implicit none
      logical :: supported_iweno

      select case (iweno)
      case (-1)
         supported_iweno = (wenwrt .ne. 3)
      case (0)
         supported_iweno = (wenwrt .ne. 3)
      case (1)
         supported_iweno = (wenwrt .ne. 2) .and. (wenwrt .ne. 3)
      case (2)
         supported_iweno = (wenwrt .eq. 1)
      case default
         supported_iweno = .false.
      end select

      reconstruction_acc_supported = (dg .eq. 0) .and. (poly .eq. 1) .and. (firstorder .eq. 0) .and. &
         & (iorder .le. gpu_max_iorder) .and. supported_iweno
   end function reconstruction_acc_supported

   subroutine arbitrary_order(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, kmaxe
      logical :: extras
#ifdef xpu
!$omp target update to(dt, iscoun, it, t)
#endif
      kmaxe = xmpielrank(n)
      extras = turbulenceequations + passivescalar > 0
      if (reconstruction_acc_supported()) then
         call compute_gradients_mean_lsq_acc(n)
         if (extras) call compute_gradients_turb_lsq_acc(n)
         call clear_rec_uleft_for_weno(n)
         select case(iweno)
         case(1)
            if (ees == 5) then
               call cp_reconstruction_cweno_acc25(n)
            else
               call cp_reconstruction_weno_acc2(n)
            end if
            if (extras .and. icoupleturb == 1) call wenoweights_turb(n)
            call checksol(n)
            call muscl(n)
         case(2)
            ! hybrid (option 4): linear in all cells, sensor, weno/cweno only in the flagged cells, then the
            ! unchanged checksol -> muscl -> checksolx chain; sensor muscl cells enter muscl through reduce = 1
            if (extras .and. icoupleturb == 1) then
               call linear_scheme(n)
            else
               call compute_linear_reconstruction_acc2(n)
            end if
            call hybrid_sensor(n)
            call clear_rec_uleft_for_weno(n)
            if (ees == 5) then
               call cp_reconstruction_cweno_acc25(n)
            else
               call cp_reconstruction_weno_acc2(n)
            end if
            if (extras .and. icoupleturb == 1) call wenoweights_turb(n)
            call checksol(n)
            call hybrid_record_scheme(n, 1)
            call hybrid_set_flags(n, 3, 1)
            call muscl(n)
            call hybrid_set_flags(n, 0, 0)
         case(-1)
            call muscl(n)
         case(0)
            if (extras .and. icoupleturb == 1) then
               call linear_scheme(n)
            else
               call compute_linear_reconstruction_acc2(n)
            end if
         end select
         call checksolx(n)
         if (iweno == 2) call hybrid_record_scheme(n, 2)
         if (extras .and. icoupleturb == 0) call reconstruct_extra_constants(n)
         if (itestcase == 4) then
            if (greengo == 0) then
               call compute_gradients_inner_mean_lsq_viscous_acc(n)
               if (allocated(rec_volume_w)) call compute_gradients_wall_mean_lsq_viscous_acc(n)
            end if
            ! Each kernel selects ielem_ggs: greengo=0 can contain GG fallback cells.
            ! Green-Gauss stage 1: face values from gg_face_weight (arithmetic mean when gg_correction = 0)
            call compute_gradients_inner_mean_ggs_viscous_acc(n, 1)
            call compute_gradients_mix_mean_ggs_viscous_acc(n, 1)
            if (extras) then
               call compute_gradients_inner_turb_ggs_viscous_acc(n, 1)
               call compute_gradients_mix_turb_ggs_viscous_acc(n, 1)
            end if
            ! non-orthogonal correction passes (gg_correction >= 2), before the least-squares cells
            ! overwrite their turbulence coefficients
            call compute_gradients_ggs_correction_acc(n, .true., .true., extras)
            if (extras) then
               if (greengo == 0) then
                  call compute_gradients_turb_lsq_viscous_acc(n)
                  if (allocated(rec_volume_w)) call compute_gradients_wall_turb_lsq_viscous_acc(n)
               end if
            end if
            call solutiontriav2(n)
         end if
         return
      end if
      call least_squares(n)
      ! The per-cell Green-Gauss routines called above (allgrads_*) already use the gg_face_weight face
      ! values; the non-orthogonal correction passes use the shared stage-2 kernels on the same cells
      ! (bounded cells only when fastest /= 1 and turbulence only when it is active, as in allgrads_*).
      if ((itestcase .eq. 4) .and. (dg .eq. 0)) &
         & call compute_gradients_ggs_correction_acc(n, .true., fastest .ne. 1, turbulence .eq. 1)

      select case (iweno)

      case (1)

         call clear_rec_uleft_for_weno(n)
         if (wenwrt .eq. 2) then
            call wenoweights_char(n)
         else
            call wenoweights_cons(n)
         end if
         if (((turbulence .eq. 1) .or. (passivescalar .gt. 0)) .and. (icoupleturb .eq. 1)) then
            call wenoweights_turb(n)
         end if

         call checksol(n)
         call muscl(n)
         call checksolx(n)

      case (2)
         ! hybrid (option 4), same sequence as the accelerated branch above
         call linear_scheme(n)
         call hybrid_sensor(n)
         call clear_rec_uleft_for_weno(n)
         if (wenwrt .eq. 2) then
            call wenoweights_char(n)
         else
            call wenoweights_cons(n)
         end if
         if (((turbulence .eq. 1) .or. (passivescalar .gt. 0)) .and. (icoupleturb .eq. 1)) then
            call wenoweights_turb(n)
         end if

         call checksol(n)
         call hybrid_record_scheme(n, 1)
         call hybrid_set_flags(n, 3, 1)
         call muscl(n)
         call hybrid_set_flags(n, 0, 0)
         call checksolx(n)
         call hybrid_record_scheme(n, 2)

      case (-1)

         call muscl(n)
         call checksolx(n)

      case (0)
         if (firstorder .eq. 1) then
            call piecewise_constant(n)
         else
            call linear_scheme(n)
            call checksolx(n)
         end if

      end select

      if (extras .and. icoupleturb == 0) call reconstruct_extra_constants(n)

      if (itestcase .eq. 4) then
         call solutiontriav2(n)
      end if

   end subroutine arbitrary_order

   subroutine reconstruct_extra_constants(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, l, q, v, kmaxe, nextra
      kmaxe = xmpielrank(n); nextra = turbulenceequations + passivescalar
#ifdef xpu
!$omp target teams distribute parallel do firstprivate(kmaxe, nextra) private(l, q, v) &
!$omp& map(alloc: ielem_ifca, rec_uleftturb, u_ct_val) &
!$omp& private(i)
#else
!$omp do private(l, q, v) &
!$omp& private(i)
#endif
      do i = 1, kmaxe
         do l = 1, ielem_ifca(i)
            do q = 1, size(rec_uleftturb, 4)
               do v = 1, nextra
                  rec_uleftturb(i, v, l, q) = u_ct_val(i, 1, v)
               end do
            end do
         end do
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine reconstruct_extra_constants



   subroutine viscous_dg_ggs(n)
      implicit none
!> @brief
!> subroutine controlling the reconstruction in 3d
      integer, intent(in) :: n
      integer :: i, iex, l, ngp, iqp, iconsidered
      integer :: kmaxe
      kmaxe = xmpielrank(n)

      if (dimensiona .eq. 3) then
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(iconsidered, iex, l, iqp, ngp) &
!$omp& firstprivate(nof_variables, qp_quad, qp_triangle, kmaxe) &
!$omp& map(alloc: ielem_ifca, ielem_types_faces, rec_grads, rec_uleftv) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, iconsidered, iex, iqp, l, ngp)
#endif
         do i = 1, kmaxe
            iconsidered = i

            do l = 1, ielem_ifca(i)

               if (ielem_types_faces(i, l) .eq. 5) then
                  iqp = qp_quad
               else
                  iqp = qp_triangle
               end if

               do ngp = 1, iqp
                  rec_uleftv(i, 1:3, 1:nof_variables - 1, l, ngp) = rec_grads(i, 1:nof_variables - 1, 1:3)
               end do
            end do

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      else
#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(iconsidered, iex, l, iqp, ngp) &
!$omp& firstprivate(nof_variables, qp_line_n, kmaxe) &
!$omp& map(alloc: ielem_ifca, rec_grads, rec_uleftv) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, iconsidered, iex, iqp, l, ngp)
#endif
         do i = 1, kmaxe
            iconsidered = i

            do l = 1, ielem_ifca(i)

               iqp = qp_line_n

               do ngp = 1, iqp

                  rec_uleftv(i, 1:2, 1:nof_variables - 1, l, ngp) = rec_grads(i, 1:nof_variables - 1, 1:2)

               end do
            end do

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if


   end subroutine viscous_dg_ggs



   logical function repair_realgas_trace_face(face_state, cell_state) result(repaired)
      ! Correct only bounded undershoots of species that are traces in the cell.
      ! This is a face-state reconstruction correction, never a cell/source edit.
      ! Preserve rho, momentum, pressure and Ev; rebuild energy for the corrected
      ! composition. Significant negativity and invalid thermal states still fail.
      implicit none
#ifdef xpu
!$omp declare target
#endif
      real, intent(inout) :: face_state(nof_variables)
      real, intent(in) :: cell_state(nof_variables)
      real :: candidate(gpu_max_nvar), rho, kinetic, chemical, thermal, cv, rmix
      real :: pressure, deficit, yface, ycell, closure
      integer :: k, slot, largest, first_species
      repaired = .false.
      if (realgas /= 1) return
      first_species = dimensiona + 4
      if (.not. any(face_state(first_species:nof_variables) < 0.0e0)) return
      if (any(face_state /= face_state) .or. any(abs(face_state) > 1.0e100)) return
      if (.not. conservative_state_valid(cell_state)) return
      rho = face_state(1)
      if (rho <= tolsmall .or. face_state(dimensiona + 3) < 0.0e0) return
      deficit = 0.0e0
      do slot = first_species, nof_variables
         if (face_state(slot) < 0.0e0) then
            yface = face_state(slot) / rho
            ycell = cell_state(slot) / cell_state(1)
            if (ycell > realgas_trace_fraction .or. -yface > realgas_trace_fraction) return
            deficit = deficit - yface
         end if
      end do
      if (deficit > realgas_trace_fraction) return
      closure = sum(face_state(first_species:nof_variables)) / rho
      if (abs(closure - 1.0e0) > realgas_trace_fraction) return

      kinetic = 0.5e0 * sum(face_state(2:dimensiona + 1)**2) / rho
      chemical = 0.0e0; cv = 0.0e0; rmix = 0.0e0
      do k = 1, nof_species
         slot = dimensiona + 3 + k
         chemical = chemical + face_state(slot) * max(rg_hzero(k), 0.0e0) / rg_molm(k)
         rmix = rmix + face_state(slot) * rgs_ru / rg_molm(k)
         cv = cv + face_state(slot) * rgs_ru / rg_molm(k) * merge(2.5e0, 1.5e0, k <= 3)
      end do
      thermal = face_state(dimensiona + 2) - kinetic - face_state(dimensiona + 3) - chemical
      if (thermal <= tolsmall .or. cv <= 0.0e0 .or. rmix <= 0.0e0) return
      pressure = thermal * rmix / cv

      candidate(1:nof_variables) = face_state(1:nof_variables)
      largest = first_species
      do slot = first_species, nof_variables
         candidate(slot) = max(candidate(slot), 0.0e0)
         if (candidate(slot) > candidate(largest)) largest = slot
      end do
      ! Balance the correction in the dominant species, retaining sum(rho_s)=rho.
      closure = 0.0e0
      do slot = first_species, nof_variables
         if (slot /= largest) closure = closure + candidate(slot)
      end do
      candidate(largest) = rho - closure
      if (candidate(largest) < 0.0e0) return
      chemical = 0.0e0; cv = 0.0e0; rmix = 0.0e0
      do k = 1, nof_species
         slot = dimensiona + 3 + k
         chemical = chemical + candidate(slot) * max(rg_hzero(k), 0.0e0) / rg_molm(k)
         rmix = rmix + candidate(slot) * rgs_ru / rg_molm(k)
         cv = cv + candidate(slot) * rgs_ru / rg_molm(k) * merge(2.5e0, 1.5e0, k <= 3)
      end do
      if (cv <= 0.0e0 .or. rmix <= 0.0e0) return
      candidate(dimensiona + 2) = kinetic + candidate(dimensiona + 3) + chemical + pressure * cv / rmix
      if (.not. conservative_state_valid(candidate(1:nof_variables))) return
      face_state(1:nof_variables) = candidate(1:nof_variables)
      repaired = .true.
   end function repair_realgas_trace_face

   logical function realgas_reconstruction_jump_rejected(ivar, face_state, cell_state) result(rejected)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: ivar
      real, intent(in) :: face_state(nof_variables), cell_state(nof_variables)
      real, parameter :: relative_jump_limit = 0.75e0
      real, parameter :: species_scale_min = realgas_species_jump_fraction
      real, parameter :: vibrational_scale_fraction = 1.0e-3
      real :: scale

      ! Inputs are primitive: rho, velocities, p, specific Ev, species fractions.
      ! These are acceptance scales, never floors applied to the solution.
      rejected = face_state(ivar) < 0.0e0
      if (rejected) return
      scale = abs(cell_state(ivar))
      if (ivar >= dimensiona + 4) then
         scale = max(scale, species_scale_min)
      elseif (ivar == dimensiona + 3) then
         ! p/rho supplies a unit-consistent scale when vibrational energy is tiny.
         if (cell_state(1) <= 0.0e0) then
            rejected = .true.
            return
         end if
         scale = max(scale, vibrational_scale_fraction * abs(cell_state(dimensiona + 2)) / cell_state(1))
      end if
      if (scale > 0.0e0) then
         rejected = abs(face_state(ivar) - cell_state(ivar)) >= relative_jump_limit * scale
      end if
   end function realgas_reconstruction_jump_rejected

   subroutine checksol_cell_state(n, q, rho, p, t, ok)
!> @brief
!> density, pressure and temperature of one conserved cell state for checksol_neighbour_rejected.
!> ideal gas: p from the total energy, t = p/rho (the gas constant cancels in the ratios).
!> real gas: p and the translational temperature from the real-gas thermodynamics.
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n
      real, intent(in) :: q(1:gpu_max_nvar)
      real, intent(out) :: rho, p, t
      logical, intent(out) :: ok
      real :: w(gpu_max_nvar), pinf, gm, ke
      integer :: iex

      ok = .false.; p = zero; t = zero
      rho = q(1)
      if (rho .le. 0.0) return
      if (realgas .eq. 1) then
         if (.not. conservative_state_valid(q(1:nof_variables))) return
         w(1:nof_variables) = q(1:nof_variables)
         call cons2prim(n, w(1:nof_variables), pinf, gm)
         p = w(dimensiona + 2)
         w(1:nof_variables) = q(1:nof_variables)
         call cons2div(n, w(1:nof_variables), pinf, gm)
         t = w(dimensiona + 2)
      else
         ke = 0.0
         do iex = 2, dimensiona + 1
            ke = ke + q(iex)**2
         end do
         p = (gamma - 1.0) * (q(dimensiona + 2) - 0.5 * ke / rho)
         if (p .gt. 0.0) t = p / rho
      end if
      if ((p .le. 0.0) .or. (t .le. 0.0)) return
      ok = .true.
   end subroutine checksol_cell_state

   logical function checksol_neighbour_rejected(n, iconsidered) result(rejected)
      implicit none
!> @brief
!> check used by checksol/checksolx when checksol_extra >= 2 (ideal gas and real gas): true when the cell mean
!> density, pressure or temperature (p/rho; translational temperature for real gas) differs from that of any
!> face neighbour by a factor larger than
!> checksol_ratio. neighbours are reached as in find_bounds (same cpu, periodic, mpi halo); physical
!> boundary faces have no neighbour and are skipped.
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      integer :: i, l, iex, nf, lf, rowf, src
      real :: rho0, p0, t0, rho1, p1, t1
      logical :: state_ok
      real, dimension(1:gpu_max_nvar) :: uvec

      i = iconsidered
      rejected = .false.

      uvec(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
      call checksol_cell_state(n, uvec, rho0, p0, t0, state_ok)
      if (.not. state_ok) then
         rejected = .true.
         return
      end if

      do l = 1, ielem_ifca(i)
         ! src: 0 no neighbour (physical boundary), 1 neighbour on this cpu, 2 neighbour in the halo
         src = 0
         if (ielem_interior(i) .eq. 0) then
            src = 1
         else if (ielem_ineighb(i, l) .eq. n) then
            if (ielem_ibounds(i, l) .gt. 0) then
               if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) src = 1
            else
               src = 1
            end if
         else
            if (ielem_ibounds(i, l) .gt. 0) then
               if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) src = 2
            else
               src = 2
            end if
         end if
         if (src .eq. 0) cycle

         if (src .eq. 1) then
            do iex = 1, nof_variables
               uvec(iex) = u_c_val(ielem_ineigh(i, l), 1, iex)
            end do
         else
            nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, l))
            lf = rec_ihexl(i, 1, ielem_indexi(i, l))
            rowf = halo_offset(nf) + lf - 1
            do iex = 1, nof_variables
               uvec(iex) = solhir(rowf, iex)
            end do
         end if

         call checksol_cell_state(n, uvec, rho1, p1, t1, state_ok)
         if (.not. state_ok) then
            rejected = .true.
            return
         end if

         if ((max(rho0, rho1) .gt. checksol_ratio * min(rho0, rho1)) .or. &
            & (max(p0, p1) .gt. checksol_ratio * min(p0, p1)) .or. &
            & (max(t0, t1) .gt. checksol_ratio * min(t0, t1))) then
            rejected = .true.
            return
         end if
      end do

   end function checksol_neighbour_rejected

   subroutine checksol(n)
      implicit none
!> @brief
!> subroutine for checking the reconstructed solution
      integer, intent(in) :: n
      integer :: i, l, ngp, iqp, iex
      integer :: reduce1, kmaxe
      real :: jump_cond, jump, rhol, rscale, templ
      real :: mp_pinfl, gammal, sumx
      real :: mp_pinfr, gammar, temp_scale
      kmaxe = xmpielrank(n)

      if (itestcase .ge. 3) then

#ifdef xpu
!$omp target teams distribute parallel do private(l, ngp, iqp, iex, reduce1, jump, rhol, rscale, templ, mp_pinfl, &
!$omp& mp_pinfr, gammal, gammar, sumx, temp_scale, jump_cond) firstprivate(kmaxe, n, dimensiona, nof_variables, qp_line, &
!$omp& qp_quad, qp_triangle, realgas) &
!$omp& map(alloc: halo_offset, ibound_icode, ielem_ibounds, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior) &
!$omp& map(alloc: rec_ihexl, rec_ihexn, rec_local, solhir) &
!$omp& map(alloc: ielem_full, ielem_hybrid, ielem_ifca, ielem_reduce, ielem_troubled, &
!$omp& ielem_types_faces) map(alloc: rec_uleft, u_c_val) private(i) map(alloc: gamma_in, mp_janaf, mp_m, mp_pinf, &
!$omp& mp_thigh_in, mp_tlow_in, mp_tmid_in, rg_hzero, rg_molm)
#else
!$omp do &
!$omp& private(gammal, gammar, i, iex, iqp, jump, jump_cond, l, mp_pinfl, mp_pinfr) &
!$omp& private(ngp, reduce1, rhol, rscale, sumx, temp_scale, templ)
#endif
         do i = 1, kmaxe !all elements
            block
               real, dimension(1:gpu_max_nvar) :: leftv, rightv


               ielem_reduce(i) = 0; reduce1 = 0
               jump_cond = 0.9

               if (ielem_troubled(i) .eq. 1) then

                  if (ielem_full(i) .eq. 0) then
                     ielem_reduce(i) = 1
                  end if

                  if (ielem_full(i) .eq. 1) then

                     do l = 1, ielem_ifca(i) !faces2
                        if (dimensiona .eq. 3) then

                           if (ielem_types_faces(i, l) .eq. 5) then
                              iqp = qp_quad
                           else
                              iqp = qp_triangle
                           end if
                        else

                           iqp = qp_line
                        end if

                        do ngp = 1, iqp

                           do iex = 1, nof_variables
                              leftv(iex) = rec_uleft(i, iex, l, ngp)
                              rightv(iex) = u_c_val(i, 1, iex)
                           end do

                           if (realgas .eq. 1) then
                              if (repair_realgas_trace_face(leftv(1:nof_variables), rightv(1:nof_variables))) then
                                 rec_uleft(i, 1:nof_variables, l, ngp) = leftv(1:nof_variables)
                              end if
                              if ((leftv(1) .le. 0.00) .or. (leftv(dimensiona + 2) .le. 0.00) .or. (leftv(dimensiona + 3) &
                                 & .lt. 0.00)) &
                                 & then
                                 reduce1 = 1
                                 ielem_reduce(i) = 1
                              end if
                              do iex = dimensiona + 4, nof_variables
                                 if (leftv(iex) .lt. 0.00) then
                                    reduce1 = 1
                                    ielem_reduce(i) = 1
                                    exit
                                 end if
                              end do
                           end if
                           if (.not. conservative_state_valid(leftv)) then
                              reduce1 = 1
                              ielem_reduce(i) = 1
                              cycle
                           end if
                           call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)

                           if (realgas .eq. 0) then
                              do iex = 1, nof_variables
                                 if ((iex .ge. 2) .and. (iex .le. dimensiona + 1)) cycle
                                 ! species variables can be exactly zero, so a relative jump is meaningless: their bounds are
                                 ! checked in conservative_state_valid with the tolerance mp_bound_tol
                                 if ((multispecies .eq. 1) .and. (iex .gt. dimensiona + 2)) cycle

                                 if (((abs(leftv(iex) - rightv(iex))) .ge. (jump_cond * rightv(iex)))) then
                                    reduce1 = 1
                                    ielem_reduce(i) = 1
                                 end if

                              end do
                              ! temperature jump (p/rho; the gas constant cancels), checksol_extra >= 1
                              if ((checksol_extra .ge. 1) .and. (multispecies .eq. 0)) then
                                 templ = leftv(dimensiona + 2) / leftv(1)
                                 temp_scale = rightv(dimensiona + 2) / rightv(1)
                                 if (abs(templ - temp_scale) .ge. (jump_cond * temp_scale)) then
                                    reduce1 = 1
                                    ielem_reduce(i) = 1
                                 end if
                              end if
                           end if
                           if (realgas .eq. 1) then
                              do iex = 1, nof_variables
                                 if ((iex .ge. 2) .and. (iex .le. dimensiona + 1)) cycle
                                 if (realgas_reconstruction_jump_rejected(iex, leftv, rightv)) then
                                    reduce1 = 1
                                    ielem_reduce(i) = 1
                                    exit
                                 end if
                              end do
                           end if

                        end do
                     end do

                     ! density, pressure and temperature ratios against the face neighbours, checksol_extra >= 2
                     if ((checksol_extra .ge. 2) .and. (multispecies .eq. 0)) then
                        if (checksol_neighbour_rejected(n, i)) then
                           reduce1 = 1
                           ielem_reduce(i) = 1
                        end if
                     end if

                     if (ielem_hybrid(i) .eq. 1) then
                        reduce1 = 1
                        ielem_reduce(i) = 1
                     end if

                  end if

               end if

            end block
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine checksol

   subroutine checksolx(n)
      ! The loop below is a device kernel: no ieee_arithmetic (NaN/Inf tested arithmetically).
      implicit none
!> @brief
!> subroutine for checking the reconstructed solution
      integer, intent(in) :: n
      integer :: i, l, ngp, iqp, iex, k
      integer :: reduce1, kmaxe
      real :: jump_cond, jump, rhol, rscale, templ
      real :: mp_pinfl, gammal, sumx
      real :: mp_pinfr, gammar, temp_scale

      kmaxe = xmpielrank(n)

      if (itestcase .ge. 3) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(l, ngp, iqp, iex, k, reduce1, jump, rhol, rscale, mp_pinfl, mp_pinfr, gammal, gammar, sumx, temp_scale, jump_cond) &
!$omp& private(templ) &
!$omp& firstprivate(kmaxe, n, dg, dimensiona, icoupleturb, nof_variables, qp_line, qp_quad, qp_triangle, realgas) &
!$omp& firstprivate(turbulence, turbulencemodel, turbulenceequations, zero) &
!$omp& map(alloc: dg2fv, ielem_hybrid, ielem_idegfree, ielem_ifca, ielem_reduce, ielem_troubled) &
!$omp& map(alloc: halo_offset, ibound_icode, ielem_ibounds, ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior) &
!$omp& map(alloc: rec_ihexl, rec_ihexn, rec_local, solhir) &
!$omp& map(alloc: ielem_types_faces, rec_uleft, rec_uleftturb, u_c_val, u_ct_val) &
!$omp& private(i) &
!$omp& map(alloc: gamma_in, mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rg_hzero, rg_molm)
#else
!$omp do &
!$omp& private(gammal, gammar, i, iex, iqp, jump, jump_cond, k, l, mp_pinfl, mp_pinfr) &
!$omp& private(ngp, reduce1, rhol, rscale, sumx, temp_scale, templ)
#endif
         do i = 1, kmaxe
            block
               real, dimension(1:gpu_max_nvar) :: leftv
               real, dimension(1:gpu_max_nvar) :: rightv

               jump_cond = 0.8

               ! MUSCL has already consumed checksol's WENO fallback flag.
               ! Report only this pass's final-check rejection, not stale history.
               ielem_reduce(i) = 0
               reduce1 = 0

               if (ielem_troubled(i) .eq. 1) then

                  do l = 1, ielem_ifca(i) !faces2
                     if (dimensiona .eq. 3) then

                        if (ielem_types_faces(i, l) .eq. 5) then
                           iqp = qp_quad
                        else
                           iqp = qp_triangle
                        end if
                     else

                        iqp = qp_line
                     end if
                     do ngp = 1, iqp

                        do iex = 1, nof_variables
                           leftv(iex) = rec_uleft(i, iex, l, ngp)
                           rightv(iex) = u_c_val(i, 1, iex)
                        end do

                        if (realgas .eq. 1) then
                           if (repair_realgas_trace_face(leftv(1:nof_variables), rightv(1:nof_variables))) then
                              rec_uleft(i, 1:nof_variables, l, ngp) = leftv(1:nof_variables)
                           end if
                           if ((leftv(1) .le. 0.00) .or. (leftv(dimensiona + 2) .le. 0.00) .or. (leftv(dimensiona + 3) .lt. &
                              & 0.00)) then
                              reduce1 = 1
                              ielem_reduce(i) = 1
                           end if
                           do iex = dimensiona + 4, nof_variables
                              if (leftv(iex) .lt. 0.00) then
                                 reduce1 = 1
                                 ielem_reduce(i) = 1
                                 exit
                              end if
                           end do
                        end if

                        if (.not. conservative_state_valid(leftv)) then
                              reduce1 = 1
                              ielem_reduce(i) = 2
                              cycle
                           end if
                           call cons2prim2(n, leftv, rightv, mp_pinfl, mp_pinfr, gammal, gammar)

                        if (realgas .eq. 0) then
                           do iex = 1, nof_variables
                              if ((iex .ge. 2) .and. (iex .le. dimensiona + 1)) cycle
                              ! species variables can be exactly zero, so a relative jump is meaningless: their bounds are
                              ! checked in conservative_state_valid with the tolerance mp_bound_tol
                              if ((multispecies .eq. 1) .and. (iex .gt. dimensiona + 2)) cycle

                              if (((abs(leftv(iex) - rightv(iex))) .ge. (jump_cond * rightv(iex)))) then
                                 reduce1 = 1
                                 ielem_reduce(i) = 2
                              end if

                           end do
                           ! temperature jump (p/rho; the gas constant cancels), checksol_extra >= 1
                           if ((checksol_extra .ge. 1) .and. (multispecies .eq. 0)) then
                              templ = leftv(dimensiona + 2) / leftv(1)
                              temp_scale = rightv(dimensiona + 2) / rightv(1)
                              if (abs(templ - temp_scale) .ge. (jump_cond * temp_scale)) then
                                 reduce1 = 1
                                 ielem_reduce(i) = 3
                              end if
                           end if
                        end if
                        if (realgas .eq. 1) then
                           do iex = 1, nof_variables
                              if ((iex .ge. 2) .and. (iex .le. dimensiona + 1)) cycle
                              if (realgas_reconstruction_jump_rejected(iex, leftv, rightv)) then
                                 reduce1 = 1
                                 ielem_reduce(i) = iex
                                 exit
                              end if
                           end do
                        end if

                     end do
                  end do

                  ! density, pressure and temperature ratios against the face neighbours, checksol_extra >= 2
                  if ((checksol_extra .ge. 2) .and. (multispecies .eq. 0)) then
                     if (checksol_neighbour_rejected(n, i)) then
                        reduce1 = 1
                        ! real gas stores the rejected variable index in ielem_reduce; nof_variables + 1 marks this test
                        ielem_reduce(i) = merge(nof_variables + 1, 4, realgas .eq. 1)
                     end if
                  end if

                  if (ielem_hybrid(i) .eq. 1) then
                     reduce1 = 1
                     ielem_reduce(i) = 1
                  end if

                  if (reduce1 .ge. 1) then
                     do l = 1, ielem_ifca(i)
                        if (dimensiona .eq. 3) then
                           if (ielem_types_faces(i, l) .eq. 5) then
                              iqp = qp_quad
                           else
                              iqp = qp_triangle
                           end if
                        else
                           iqp = qp_line
                        end if
                        do ngp = 1, iqp
                           do iex = 1, nof_variables
                              rec_uleft(i, iex, l, ngp) = u_c_val(i, 1, iex)
                           end do
                        end do
                     end do

                     if (dg .eq. 1) then
                        do iex = 1, nof_variables
                           do k = 1, ielem_idegfree(i)
                              dg2fv(i, k, iex) = zero
                           end do
                        end do

                     end if

                  end if

               end if ! mean-flow troubled-cell check

               if (turbulence == 1 .and. icoupleturb == 1) then
                  ! SST positivity must also be checked when the mean flow is smooth.
                  ! Retain the existing 60% jump criterion in troubled cells.
                  if (ielem_troubled(i) == 1 .or. turbulencemodel == 2) then
                        reduce1 = 0
                        do l = 1, ielem_ifca(i) !faces2

                           if (dimensiona .eq. 3) then

                              if (ielem_types_faces(i, l) .eq. 5) then
                                 iqp = qp_quad
                              else
                                 iqp = qp_triangle
                              end if
                           else

                              iqp = qp_line
                           end if

                           do ngp = 1, iqp
                              do iex = 1, turbulenceequations
                                 leftv(1) = rec_uleftturb(i, iex, l, ngp)
                                 rightv(1) = u_ct_val(i, 1, iex)
                                 if (turbulencemodel == 2) then
                                    if ((leftv(1) /= leftv(1)) .or. (abs(leftv(1)) > huge(leftv(1)))) then
                                       reduce1 = 1
                                       cycle
                                    end if
                                    ! k may be zero; omega must be strictly positive.
                                    if (leftv(1) < zero .or. (iex == 2 .and. leftv(1) == zero)) reduce1 = 1
                                 end if
                                 if (ielem_troubled(i) == 1) then
                                    if (abs(leftv(1)-rightv(1)) >= 0.6*rightv(1) .or. leftv(1) <= zero) reduce1 = 1
                                 end if
                              end do
                           end do
                        end do

                        if (ielem_hybrid(i) .eq. 1) then
                           reduce1 = 1
                           ielem_reduce(i) = 1
                        end if

                        if (reduce1 .eq. 1) then
                           do l = 1, ielem_ifca(i)
                              if (dimensiona .eq. 3) then
                                 if (ielem_types_faces(i, l) .eq. 5) then
                                    iqp = qp_quad
                                 else
                                    iqp = qp_triangle
                                 end if
                              else
                                 iqp = qp_line
                              end if
                              do ngp = 1, iqp
                                 ! Fall back as a pair for SST, without changing passive scalars.
                                 do iex = 1, turbulenceequations
                                    rec_uleftturb(i, iex, l, ngp) = u_ct_val(i, 1, iex)
                                 end do
                              end do
                           end do
                        end if
                  end if
               end if

            end block
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine checksolx

   subroutine slope_limiters(n, iconsidered, utmin, utmax, usol, psi)
      implicit none
!> @brief
!> Pointwise MUSCL slope limiter evaluated at a single quadrature point.
!> Inputs:
!>   usol(:)     : unlimited reconstructed values at the current quadrature point
!>   utmin/utmax : min/max bounds for element iconsidered (per variable)
!> Output:
!>   psi(:)      : limiter factors in [0,1] (or as defined by selected limiter), per variable
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      real, intent(in) :: utmin(1:nof_variables + turbulenceequations + passivescalar), &
         & utmax(1:nof_variables + turbulenceequations + passivescalar)
      real, intent(in) :: usol(1:nof_variables + turbulenceequations + passivescalar)
      real, intent(out) :: psi(1:nof_variables + turbulenceequations + passivescalar)
      integer :: i, iex, nvtot
      real :: u0, d2, sfd, epsi2, dmin, dplus, kappa_ven, psi2, sig_1, delu, y_fun, s_y, pol_mog, positive_slope
      real :: mp_pinfl, gammal
      real, dimension(1:gpu_max_nvar) :: u0_state

      i = iconsidered
      nvtot = nof_variables + turbulenceequations + passivescalar

      kappa_ven = 0.5
      ! Increase smooth-region regularisation for plain Venkatakrishnan only.
      ! Other limiter/blending options retain their existing coefficient.
     ! if (limiter .eq. 7) kappa_ven = 1.0

      if (wenwrt .eq. 3) then
         u0_state(1:nof_variables) = u_c_val(i, 1, 1:nof_variables)
         call cons2prim(n, u0_state, mp_pinfl, gammal)
      end if

      do iex = 1, nvtot

         ! cell-centered value for this variable (no utemp storage)
         if (iex <= nof_variables) then
            if (wenwrt .eq. 3) then
               u0 = u0_state(iex)
            else
               u0 = u_c_val(i, 1, iex)
            end if
         else
            u0 = u_ct_val(i, 1, iex - nof_variables)
         end if

         psi2 = zero
         d2 = usol(iex) - u0

         if (abs(d2) <= zero) then
            psi(iex) = 1.00

         else if (d2 > zero) then
            sfd = (utmax(iex) - u0) / d2

            select case (limiter)

            case (1, 11)
               psi(iex) = min(1.00, sfd) ! Barth-Jespersen

            case (10)
               psi(iex) = min(0.30, sfd) ! very restrictive BJ

            case (2)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               ! BJ Michalak blending
               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = (2.00 * y_fun**3) - (3.00 * y_fun**2) + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (9)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               ! same blending as case(2)
               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = (2.00 * y_fun**3) - (3.00 * y_fun**2) + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (3)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               ! extended-stencil blending
               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (4) ! VKM + blending
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmax(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (5)
               psi(iex) = (sfd**2 + sfd) / (sfd**2 + 1.00) ! Van Albada

            case (6)
               psi(iex) = 2.00 * sfd / (sfd + 1.00) ! Van Leer

            case (7) ! Venkatakrishnan
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmax(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

            case (8) ! Venkatakrishnan + blending
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmax(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            end select

         else
            sfd = (utmin(iex) - u0) / d2

            select case (limiter)

            case (1, 11)
               psi(iex) = min(1.00, sfd)

            case (10)
               psi(iex) = min(0.30, sfd)

            case (2)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (9)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (3)
               pol_mog = -((4.00 / 27.00) * sfd**3) + sfd
               if (sfd < 1.50) then
                  psi(iex) = pol_mog
               else
                  psi(iex) = 1.00
               end if

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (4)
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmin(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            case (5)
               psi(iex) = (sfd**2 + sfd) / (sfd**2 + 1.00)

            case (6)
               psi(iex) = 2.00 * sfd / (sfd + 1.00)

            case (7)
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmin(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

            case (8)
               dmin = usol(iex) - u0
               dmin = sign(1.0, dmin) * (abs(dmin) + tolsmall)
               dplus = utmin(iex) - u0
               epsi2 = (kappa_ven * ielem_minedge(i))**3
               psi(iex) = (1.00 / dmin) * ((((dplus**2) + epsi2) * dmin + (2.00 * (dmin**2) * dplus)) / ((dplus**2) + (2.00 * &
                  & dmin**2) + (dmin * dplus) + epsi2))

               delu = utmax(iex) - utmin(iex)
               if (delu**2 <= ((kappa_ven * ielem_minedge(i))**3)) then
                  sig_1 = 1.00
               else if (((kappa_ven * ielem_minedge(i))**3) < delu**2 .and. delu**2 < 2.00 * ((kappa_ven * ielem_minedge(i))**3)) &
                  & then
                  y_fun = (delu**2 - (kappa_ven * ielem_minedge(i))**3) / ((kappa_ven * ielem_minedge(i))**3)
                  s_y = 2.00 * y_fun**3 - 3.00 * y_fun**2 + 1.00
                  sig_1 = s_y
               else
                  sig_1 = 0.00
               end if

               psi2 = sig_1 + (1.00 - sig_1) * psi(iex)
               psi(iex) = psi2

            end select

         end if

         ! The smooth limiter is not positivity preserving for trace species:
         ! its additive epsilon can dominate a mass fraction arbitrarily near 0.
         ! Bound each primitive species slope at every face quadrature point.
         ! compute_muscl_reconstruction takes the minimum over all these points.
         ! Density, velocity, pressure and vibrational energy keep their slopes.
         if (realgas == 1 .and. wenwrt == 3 .and. iex >= dimensiona + 4 .and. iex <= nof_variables) then
            if (u0 >= 0.0e0 .and. d2 < 0.0e0) then
               if (-d2 >= u0 / max(1.0e0, psi(iex))) then
                  positive_slope = (u0 / (-d2)) * (1.0e0 - 32.0e0 * epsilon(1.0e0))
                  psi(iex) = min(psi(iex), positive_slope)
               end if
            end if
         end if

      end do

   end subroutine slope_limiters

   subroutine process_state(n, uin, uref, k, utmin, utmax, sumvars, aver_vars, maxvars)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n
      integer :: nvtot
      real, intent(in) :: uin(nof_variables + turbulenceequations + passivescalar), uref(nof_variables + turbulenceequations + &
         & passivescalar)
      integer, intent(inout) :: k
      real, intent(inout) :: utmin(nof_variables + turbulenceequations + passivescalar), utmax(nof_variables + turbulenceequations &
         & + passivescalar)
      real, intent(inout) :: sumvars(nof_variables + turbulenceequations + passivescalar), aver_vars(nof_variables + &
         & turbulenceequations + passivescalar), maxvars(nof_variables + turbulenceequations + passivescalar)
      ! locals
      integer :: j
      real :: mp_pinfl, gammal
      real :: uwork(gpu_max_nvar_total)
      real :: leftv(1:gpu_max_nvar)
      nvtot = nof_variables + turbulenceequations + passivescalar
      uwork(1:nvtot) = uin(1:nvtot)

      ! Convert conservative->primitive for flow variables if requested
      if (wenwrt == 3) then
         leftv(1:nof_variables) = uwork(1:nof_variables)
         call cons2prim(n, leftv, mp_pinfl, gammal)
         uwork(1:nof_variables) = leftv(1:nof_variables)
      end if

      k = k + 1

      do j = 1, nvtot
         sumvars(j) = sumvars(j) + abs(uwork(j) - uref(j))
      end do

      do j = 1, nvtot
         utmin(j) = min(utmin(j), uwork(j))
         utmax(j) = max(utmax(j), uwork(j))
         aver_vars(j) = aver_vars(j) + uwork(j)
         maxvars(j) = max(maxvars(j), abs(uwork(j)))
      end do

   end subroutine process_state

   subroutine trouble_indicator1(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, l, j, k, kmaxe, iqp, ngp, iex
      integer :: trouble
      integer :: iconsidered, facex, pointx

      if (code_profile .ne. 102) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, l, j, k, iqp, ngp, iex, trouble, iconsidered, facex, pointx) &
!$omp& firstprivate(dimensiona, nof_variables, qp_line_n, qp_quad, qp_triangle, n) &
!$omp& map(alloc: ielem_ifca, ielem_types_faces, rec_uleft_dg, xmpielrank) &
!$omp& map(alloc: gamma_in, halo_offset, ibound_icode, ielem_condition, ielem_filtered, ielem_hybrid, ielem_ibounds) &
!$omp& map(alloc: ielem_indexi, ielem_ineigh, ielem_ineighb, ielem_interior, ielem_inumneighbours, ielem_troubled) &
!$omp& map(alloc: mp_janaf, mp_m, mp_pinf, mp_thigh_in, mp_tlow_in, mp_tmid_in, rec_ihexb, rec_ihexl, rec_ihexn) &
!$omp& map(alloc: rec_local, rg_hzero, rg_molm, solhir, u_c_val, u_ct_val)
#else
!$omp do &
!$omp& private(facex, i, iconsidered, iex, iqp, j, k, l, ngp) &
!$omp& private(pointx, trouble)
#endif
         do i = 1, xmpielrank(n)
            block
               real, dimension(1:gpu_max_nvar) :: leftv, rightv
               real, dimension(1:gpu_max_nvar) :: maxvars, aver_vars, sumvars, utmin, utmax
               real :: usol(1:gpu_max_nvar)

               iconsidered = i

               call find_bounds(n, iconsidered, maxvars, aver_vars, sumvars, utmin, utmax)

               do l = 1, ielem_ifca(i)

                  if (dimensiona .eq. 2) then

                     iqp = qp_line_n
                  else
                     if (ielem_types_faces(i, l) .eq. 5) then
                        iqp = qp_quad
                     else
                        iqp = qp_triangle
                     end if
                  end if

                  do ngp = 1, iqp !
                     facex = l
                     pointx = ngp
                     usol(1:nof_variables) = rec_uleft_dg(iconsidered, 1:nof_variables, facex, pointx)
                     leftv(1:nof_variables) = usol(1:nof_variables)
                     call pad_dg(n, iconsidered, leftv)
                     call nad_dg(n, iconsidered, facex, pointx, leftv, rightv, usol, maxvars, aver_vars, sumvars, utmin, utmax)
                  end do

               end do

            end block
         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine

   subroutine trouble_indicator2(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, l, j, k, kmaxe, iqp, ngp, iex, ndof
      integer :: trouble, ifree, i_deg
      integer :: iconsidered, facex, pointx

      kmaxe = xmpielrank(n)

      if (code_profile .ne. 102) then

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, l, j, k, iqp, ngp, iex, ndof, trouble, ifree, i_deg, iconsidered, facex, pointx) &
!$omp& firstprivate(dimensiona, idegfree, nof_variables, qp_line_n, qp_quad, qp_triangle, n) &
!$omp& map(alloc: dg2fv, ielem_ifca, ielem_troubled, ielem_types_faces, rec_uleft, rec_uleft_dg, u_c_valdg) &
!$omp& map(alloc: xmpielrank)
#else
!$omp do &
!$omp& private(facex, i, i_deg, iconsidered, iex, ifree, iqp, j, k, l, ndof, ngp, pointx, trouble)
#endif
         do i = 1, xmpielrank(n)
            iconsidered = i

            if (ielem_troubled(i) .eq. 1) then

               do l = 1, ielem_ifca(i)

                  if (dimensiona .eq. 2) then

                     iqp = qp_line_n
                  else
                     if (ielem_types_faces(i, l) .eq. 5) then
                        iqp = qp_quad
                     else
                        iqp = qp_triangle
                     end if
                  end if

                  do ngp = 1, iqp !
                     facex = l
                     pointx = ngp
                     rec_uleft_dg(iconsidered, :, facex, pointx) = rec_uleft(iconsidered, :, facex, pointx)
                  end do

               end do

               do iex = 1, nof_variables

!
                  u_c_valdg(iconsidered, 1, iex, 2:idegfree + 1) = dg2fv(iconsidered, 1:idegfree, iex)

               end do

            end if

         end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

      end if

   end subroutine

   subroutine pad_dg(n, iconsidered, leftv)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: i, l, j, k, kmaxe, iqp, ngp, iex
      integer :: trouble
      integer, intent(in) :: n, iconsidered
      real, dimension(1:nof_variables), intent(inout) :: leftv
      real :: mp_pinfl, gammal

      i = iconsidered
      if (itestcase .ge. 3) then
         if (dimensiona .eq. 3) then

            call cons2prim(n, leftv, mp_pinfl, gammal)

            if (multispecies .eq. 1) then

               if ((leftv(1) .le. zero) .or. (leftv(1) .ne. leftv(1))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
               if ((leftv(5) .le. zero) .or. (leftv(5) .ne. leftv(5))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
               !                                                                                                                 if ((leftv(5).le.-mp_pinf(1)).or.(leftv(5).le.-mp_pinf(2)))then
               !                                                                                                                         ielem_troubled(i)=1;ielem_condition(i)=1
               !                                                         end if

               !        if((leftv(nof_variables).lt.-0.05).or.leftv(nof_variables).ne.leftv(8)) then
               !                ielem_troubled(i) =1; ielem_condition(i)=1
               !        end if
            else

               !
               if ((leftv(1) .le. zero) .or. (leftv(1) .ne. leftv(1))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1

               end if
               if ((leftv(5) .le. zero) .or. (leftv(5) .ne. leftv(5))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
            end if
         else
            call cons2prim(n, leftv, mp_pinfl, gammal)
            if (multispecies .eq. 1) then

               if ((leftv(1) .le. zero) .or. (leftv(1) .ne. leftv(1))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
               if ((leftv(4) .le. zero)) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
               if ((leftv(4) .ne. leftv(4))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if

! if ((leftv(4).le.zero).or.(leftv(4).ne.leftv(4)))then
!                                                                                                                 ielem_troubled(i)=1;ielem_condition(i)=1
!                                                                                                         end if

               if ((leftv(nof_variables) .lt. zero) .or. leftv(nof_variables) .gt. 1.00) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if

            else

               if ((leftv(1) .le. zero) .or. (leftv(1) .ne. leftv(1))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if
               if ((leftv(4) .le. zero) .or. (leftv(4) .ne. leftv(4))) then
                  ielem_troubled(i) = 1; ielem_condition(i) = 1
               end if

            end if

         end if
      end if

      if (ielem_hybrid(i) .eq. 1) then
         ielem_troubled(i) = 1
      end if

   end subroutine

   subroutine nad_dg(n, iconsidered, facex, pointx, leftv, rightv, usol, maxvars, aver_vars, sumvars, utmin, utmax)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: i, l, j, k, kmaxe, iqp, ngp, iex
      integer :: trouble, img
      integer, intent(in) :: n, iconsidered, facex, pointx
      real :: par1, par2, d2, minb, maxb
      real, dimension(1:gpu_max_nvar) :: nad_dg_el
      real, dimension(1:nof_variables), intent(inout) :: leftv, rightv
      real, dimension(1:nof_variables), intent(in) :: maxvars, aver_vars, sumvars, utmin, utmax
      real, dimension(1:nof_variables), intent(in) :: usol
      real :: mp_pinfl, gammal

! par1=1e-4
! par2=4e-1

      if (dimensiona .eq. 3) then

         img = 5
      else

         img = 4
      end if

      select case (indicator_type)

      case (1) !mood indicator

         do iex = 1, nof_variables
            nad_dg_el(iex) = max(indicator_par1, (indicator_par2) * (utmax(iex) - utmin(iex)))
         end do
         leftv(1:nof_variables) = usol(1:nof_variables)

         if (dimensiona .eq. 2) then
            call cons2prim(n, leftv, mp_pinfl, gammal)
         else
            call cons2prim(n, leftv, mp_pinfl, gammal)
         end if

         do iex = 1, nof_variables
            if ((leftv(iex) .lt. (utmin(iex) - nad_dg_el(iex))) .or. (leftv(iex) .gt. (utmax(iex) + nad_dg_el(iex)))) then
               ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
            end if
         end do

      case (11) !mood indicator

         do iex = 1, nof_variables
            nad_dg_el(iex) = max(indicator_par1, (indicator_par2) * (utmax(iex) - utmin(iex)))
         end do

         do iex = 1, nof_variables
            if ((usol(iex) .lt. (utmin(iex) - nad_dg_el(iex))) .or. (usol(iex) .gt. (utmax(iex) + nad_dg_el(iex)))) then
               ielem_condition(iconsidered) = 1
               ielem_troubled(iconsidered) = 1;
            end if
         end do

      case (2) !shu indicator

         do iex = 1, nof_variables

            if ((sumvars(iex) / maxvars(iex)) .gt. indicator_par1) then
               ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
            end if

         end do

      case (22) !shock detector, indicator (only density and energy)

         do iex = 1, nof_variables

            if ((iex .eq. 1) .or. (iex .eq. img)) then
               if ((sumvars(iex) / maxvars(iex)) .gt. indicator_par1) then
                  ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
               end if
            end if

         end do

      case (3) !dmp

         do iex = 1, nof_variables

            if ((usol(iex) .gt. (utmax(iex))) .or. (usol(iex) .lt. (utmin(iex)))) then
               ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
            end if

         end do

      case (4) !minmod
         do iex = 1, nof_variables

            if ((iex .eq. 1) .or. (iex .eq. img)) then
               if (abs(usol(iex) - u_c_val(iconsidered, 1, iex)) .gt. (indicator_par1 * u_c_val(iconsidered, 1, iex))) then
                  ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
               end if
            end if
         end do

      case (5) !all troubled

         ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1

      case (6) !mood indicator only density & energy

         do iex = 1, nof_variables
            if ((iex .eq. 1) .or. (iex .eq. img)) then
               nad_dg_el(iex) = max(indicator_par1, (indicator_par2) * (utmax(iex) - utmin(iex)))
            end if
         end do
         leftv(1:nof_variables) = usol(1:nof_variables)

!                         if (dimensiona.eq.2)then
!                         call cons2prim(n,leftv,mp_pinfl,gammal)
!                         else
!                         call cons2prim(n,leftv,mp_pinfl,gammal)
!                         end if

         do iex = 1, nof_variables
            if ((iex .eq. 1) .or. (iex .eq. img)) then

               if ((leftv(iex) .lt. (utmin(iex) - nad_dg_el(iex))) .or. (leftv(iex) .gt. (utmax(iex) + nad_dg_el(iex)))) then
                  ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
               end if
            end if
         end do

      case (9) !mood indicator only density & energy

         if (ielem_filtered(iconsidered) .eq. 1) then
            ielem_troubled(iconsidered) = 1; ielem_condition(iconsidered) = 1
         end if

      end select

   end subroutine nad_dg

   subroutine apply_filter(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe

!     kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(j, k) &
!$omp& firstprivate(n, idegfree, nof_variables) &
!$omp& map(alloc: ielem_filtered, modal_filter_weak, rhs_valdg, xmpielrank) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, j, k)
#endif
      do i = 1, xmpielrank(n)
         if (ielem_filtered(i) == 1) then
            do j = 1, nof_variables
               do k = 1, idegfree
                  rhs_valdg(i, k + 1, j) = rhs_valdg(i, k + 1, j) * modal_filter_weak(k)
               end do
            end do
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine apply_filter

   subroutine apply_filter_dg(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, kmaxe
      real :: ex1, ex2, energy_ratio
      real :: u2, u3, u4, ws2, ws3, ws4, ww2, ww3, ww4

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(ex1, ex2, energy_ratio, u2, u3, u4, ws2, ws3, ws4, ww2, ww3, ww4) &
!$omp& firstprivate(n, dt) &
!$omp& map(alloc: ielem_er, ielem_er1, ielem_er1dt, ielem_er2, ielem_er2dt, ielem_filtered, u_c_val, u_cs_val) &
!$omp& map(alloc: u_cw_val, xmpielrank) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(energy_ratio, ex1, ex2, i, u2, u3, u4, ws2, ws3, ws4, ww2, ww3, ww4)
#endif
      do i = 1, xmpielrank(n)
         ielem_filtered(i) = 0

         u2 = u_c_val(i, 1, 2); u3 = u_c_val(i, 1, 3); u4 = u_c_val(i, 1, 4)
         ws2 = u_cs_val(i, 1, 2); ws3 = u_cs_val(i, 1, 3); ws4 = u_cs_val(i, 1, 4)
         ww2 = u_cw_val(i, 1, 2); ww3 = u_cw_val(i, 1, 3); ww4 = u_cw_val(i, 1, 4)

         ex2 = (u2 - ww2) * (u2 - ww2) + (u3 - ww3) * (u3 - ww3) + (u4 - ww4) * (u4 - ww4)
         ex1 = (u2 - ws2) * (u2 - ws2) + (u3 - ws3) * (u3 - ws3) + (u4 - ws4) * (u4 - ws4)

         energy_ratio = (ex2 + 1.0e-31) / (ex1 + 1.0e-31)

         ielem_er1dt(i) = (ielem_er1(i) - ex1) / dt
         ielem_er2dt(i) = (ielem_er2(i) - ex2) / dt

         ielem_er(i) = energy_ratio
         ielem_er1(i) = ex1
         ielem_er2(i) = ex2

         if (ielem_er(i) > 1.150) then
            ielem_filtered(i) = 1
         end if
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine apply_filter_dg

   subroutine apply_filter1(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(j, k) &
!$omp& firstprivate(n, idegfree, nof_variables) &
!$omp& map(alloc: modal_filter, u_c_valdg, xmpielrank) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, j, k)
#endif
      do i = 1, xmpielrank(n)
         do j = 1, nof_variables
            do k = 1, idegfree
               u_c_valdg(i, 1, j, k + 1) = u_c_valdg(i, 1, j, k + 1) * modal_filter(k)
            end do
         end do
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine apply_filter1

   subroutine apply_filter2(n)
      implicit none
      integer, intent(in) :: n
      integer :: i, j, k, kmaxe

      ! Equivalent to your original apply_filter2 but with NO temp array.
!     kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(j, k) &
!$omp& firstprivate(n, idegfree, nof_variables) &
!$omp& map(alloc: modal_filter, rhs_valdg, xmpielrank) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i, j, k)
#endif
      do i = 1, xmpielrank(n)
         do j = 1, nof_variables
            do k = 1, idegfree
               rhs_valdg(i, k + 1, j) = rhs_valdg(i, k + 1, j) * modal_filter(k)
            end do
         end do
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif
   end subroutine apply_filter2

   subroutine filter_init(n)
      implicit none
      integer, intent(in) :: n
      integer :: fil_i, j
      integer :: last, curr
      real :: xorder, rfil_alpha, rfil_nc, rfil_s, rfil_i
      real :: filx, coeff

      ! Defensive init
      modal_filter(1:idegfree) = 1.00
      modal_filter_weak(1:idegfree) = 1.00
      modal_filter_strong(1:idegfree) = 1.00

      last = 0
      xorder = real(iorder, kind=8)

      ! Weak/strong step filters:
      ! Weak
      last = 0
      do fil_i = 1, iorder
         curr = (((fil_i + 1) * (fil_i + 2) * (fil_i + 3)) / 6) - 1
         if (fil_i < iorder) then
            coeff = 1.00
         else
            coeff = 0.00
         end if
         do j = last + 1, curr
            if (j >= 1 .and. j <= idegfree) modal_filter_weak(j) = coeff
         end do
         last = curr
      end do

      ! Strong
      last = 0
      do fil_i = 1, iorder
         curr = (((fil_i + 1) * (fil_i + 2) * (fil_i + 3)) / 6) - 1
         if (fil_i < iorder - 1) then
            coeff = 1.00
         else
            coeff = 0.00
         end if
         do j = last + 1, curr
            if (j >= 1 .and. j <= idegfree) modal_filter_strong(j) = coeff
         end do
         last = curr
      end do

   end subroutine filter_init

   subroutine adda_filter(n, iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: kbasis
      integer, intent(in) :: n, iconsidered
      integer :: i, j, k, ngp, ideg, icompwrt
      real :: ax, ay, az, wgt
      real :: ex1, ex2
      real :: s_unf, s_str, s_weak
      real :: val_unf, val_str, val_weak
      real :: mp_pinfl, mp_pinfr, gammal, gammar
      real :: energy_ratio
      real :: phi(1:gpu_max_dof)

      i = iconsidered
      ideg = ielem_idegfree(i)

      if (dg .eq. 1) return

      ex1 = 0.00
      ex2 = 0.00

      icompwrt = 0

      if (adda_type .eq. 1) then
         ! single evaluation at element center
         ax = 0.00; ay = 0.00; az = 0.00

         do kbasis = 1, ideg
            phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, icompwrt, kbasis)
         end do

         do k = 2, 4
            s_unf = 0.00
            s_str = 0.00
            s_weak = 0.00

            do j = 1, ideg
               s_unf = s_unf + phi(j) * rec_gradients(i, 1, j, k)
               s_str = s_str + phi(j) * rec_gradients(i, 1, j, k) * adda_filter_strong(j)
               s_weak = s_weak + phi(j) * rec_gradients(i, 1, j, k) * adda_filter_weak(j)
            end do

            val_unf = u_c_val(i, 1, k) + s_unf
            val_str = u_c_val(i, 1, k) + s_str
            val_weak = u_c_val(i, 1, k) + s_weak

            ex1 = ex1 + (val_unf - val_str) * (val_unf - val_str)
            ex2 = ex2 + (val_unf - val_weak) * (val_unf - val_weak)
         end do

      else if (adda_type .eq. 2) then
         ! quadrature average
         do ngp = 1, ielem_itotalpoints(i)
            ax = qp_array_x(i, ngp)
            ay = qp_array_y(i, ngp)
            az = qp_array_z(i, ngp)
            wgt = qp_array_qp_weight(i, ngp)

            do kbasis = 1, ideg
               phi(kbasis) = basis_rec_value(n, ax, ay, az, ielem_iorder(i), i, ideg, icompwrt, kbasis)
            end do

            do k = 2, 4
               s_unf = 0.00
               s_str = 0.00
               s_weak = 0.00

               do j = 1, ideg
                  s_unf = s_unf + phi(j) * rec_gradients(i, 1, j, k)
                  s_str = s_str + phi(j) * rec_gradients(i, 1, j, k) * adda_filter_strong(j)
                  s_weak = s_weak + phi(j) * rec_gradients(i, 1, j, k) * adda_filter_weak(j)
               end do

               val_unf = u_c_val(i, 1, k) + s_unf
               val_str = u_c_val(i, 1, k) + s_str
               val_weak = u_c_val(i, 1, k) + s_weak

               ex1 = ex1 + (val_unf - val_str) * (val_unf - val_str) * wgt
               ex2 = ex2 + (val_unf - val_weak) * (val_unf - val_weak) * wgt
            end do
         end do

      else
         ex1 = 0.00
         ex2 = 0.00
      end if

      energy_ratio = (ex2 + 1.0e-31) / (ex1 + 1.0e-31)

      ielem_er1dt(i) = (ielem_er1(i) - ex1) / dt
      ielem_er2dt(i) = (ielem_er2(i) - ex2) / dt

      ielem_er(i) = energy_ratio
      ielem_er1(i) = ex1
      ielem_er2(i) = ex2

      ielem_er1er2(i) = abs(ielem_er1dt(i)) / ielem_er2dt(i)

      call apply_adda_filter(n, i)

   end subroutine adda_filter

   subroutine apply_adda_filter(n, iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer, intent(in) :: n, iconsidered
      integer :: i
      real :: lwcx1

      i = iconsidered
      lwcx1 = lwci1

      if (rungekutta .eq. 11) then
         if (iscoun .eq. 1) then
            lwcx1 = lwci1
            if (ielem_er(i) .gt. 1.2) lwcx1 = 10.00
            if (ielem_er(i) .le. 0.95) lwcx1 = 1000.00
            ielem_lwcx2(i) = lwcx1
         else
            lwcx1 = ielem_lwcx2(i)
         end if
      else
         if (ielem_er(i) .gt. 1.2) lwcx1 = 10.00
         if (ielem_er(i) .le. 0.95) lwcx1 = 1000.00
         ielem_lwcx2(i) = lwcx1
      end if

      if (ielem_full(i) .eq. 0) then
         ielem_lwcx2(i) = -10.00
      end if

      ielem_linc(i) = lwcx1

   end subroutine apply_adda_filter

   subroutine fix_dissipation(n)
      implicit none
      real :: check1
      real :: check
      integer :: i, j, k, l
      integer, intent(in) :: n
      integer :: kmaxe
      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& firstprivate(kmaxe) &
!$omp& map(alloc: ielem_diss, ielem_full, ielem_lwcx2, ielem_wcx) &
!$omp& private(i)
#else
!$omp do &
!$omp& private(i)
#endif
      do i = 1, kmaxe

         if (ielem_full(i) .eq. 1) then
            !1)reduce dissipation
            if (ielem_lwcx2(i) .gt. 10) then
               if (ielem_wcx(i) .ge. 0.999) then
                  ielem_diss(i) = max(ielem_diss(i) - 0.1, 0.50) !reduce dissipation even more
               else
                  ielem_diss(i) = 1.00 !increase dissipation if shock
               end if
            else
               !2) increase dissipation
               if (ielem_wcx(i) .ge. 0.999) then
                  ielem_diss(i) = min(ielem_diss(i) + 0.1, 1.00) !increase dissipation even more
               else
                  ielem_diss(i) = 1.00 !increase dissipation if shock
               end if
            end if
         end if

      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine fix_dissipation

   subroutine fix_dissipation2(n)
      implicit none
      real :: check1
      real :: check
      integer :: i, j, k, l, iconsidered
      integer, intent(in) :: n
      integer :: kmaxe
      kmaxe = xmpielrank(n)

#ifdef xpu
!$omp target teams distribute parallel do &
!$omp& private(i, iconsidered) &
!$omp& firstprivate(kmaxe) &
!$omp& map(alloc: halo_offset, ibound_icode, ielem_diss, ielem_facediss, ielem_ibounds, ielem_ifca, ielem_indexi) &
!$omp& map(alloc: ielem_ineigh, ielem_ineighb, ielem_interior, rec_ihexl, rec_ihexn, rec_local, solhird)
#else
!$omp do &
!$omp& private(i, iconsidered)
#endif
      do i = 1, kmaxe
         iconsidered = i

         call find_bounds_diss(iconsidered)

      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine fix_dissipation2

   subroutine find_bounds_diss(iconsidered)
      implicit none
#ifdef xpu
!$omp declare target
#endif
      integer :: i, l, j, k, kmaxe, iqp, ngp, iex, ik, iq, nf, lf, rowf
      integer, intent(in) :: iconsidered
      real, dimension(1:6, 1) :: utemp

      i = iconsidered

      utemp(:, :) = 1.00

      ielem_facediss(i, :) = 1.00

      if (ielem_interior(i) .eq. 0) then
         do l = 1, ielem_ifca(i)

            utemp(l, 1) = ielem_diss(ielem_ineigh(i, l))
         end do
      end if

      if (ielem_interior(i) .eq. 1) then
         do l = 1, ielem_ifca(i)
            if (ielem_ineighb(i, l) .eq. n) then !my cpu only
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in my cpu

                     utemp(l, 1) = ielem_diss(ielem_ineigh(i, l))
                  else
                     !not periodic ones in my cpu
                  end if
               else

                  utemp(l, 1) = ielem_diss(ielem_ineigh(i, l))
               end if
            else !in other cpus they can only be periodic or mpi neighbours

               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in other cpu

!                             utemp(l,1)=iexsolhird(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
!                             (rec_ihexl(i,1,ielem_indexi(i,l)),1)

                     nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                     lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                     rowf = halo_offset(nf) + lf - 1
                     utemp(l, 1) = solhird(rowf)

                  end if
               else

!                         utemp(l,1)=iexsolhird(rec_ihexn(i,1,ielem_indexi(i,l)))%sol&
!                         (rec_ihexl(i,1,ielem_indexi(i,l)),1)

                  nf = rec_ihexn(rec_local(i), 1, ielem_indexi(i, L))
                  lf = rec_ihexl(i, 1, ielem_indexi(i, L))
                  rowf = halo_offset(nf) + lf - 1
                  utemp(l, 1) = solhird(rowf)

               end if

            end if

         end do
      end if

      if (ielem_interior(i) .eq. 0) then
         do l = 1, ielem_ifca(i)
            ielem_facediss(i, l) = max(utemp(l, 1), ielem_diss(i))

         end do
      end if

      if (ielem_interior(i) .eq. 1) then
         do l = 1, ielem_ifca(i)
            if (ielem_ineighb(i, l) .eq. n) then !my cpu only
               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in my cpu
                     ielem_facediss(i, l) = max(utemp(l, 1), ielem_diss(i))
!                                 utemp(l,1)=ielem_diss(ielem_ineigh(i,l))
                  else
                     !not periodic ones in my cpu
                  end if
               else
                  ielem_facediss(i, l) = max(utemp(l, 1), ielem_diss(i))

               end if
            else !in other cpus they can only be periodic or mpi neighbours

               if (ielem_ibounds(i, l) .gt. 0) then !check for boundaries
                  if (ibound_icode(ielem_ibounds(i, l)) .eq. 5) then !periodic in other cpu

                     ielem_facediss(i, l) = max(utemp(l, 1), ielem_diss(i))
                  end if
               else

                  ielem_facediss(i, l) = max(utemp(l, 1), ielem_diss(i))
               end if

            end if

         end do
      end if

   end subroutine find_bounds_diss

   subroutine vfbp_limiter
      implicit none
      real :: vf_qpsol, vf_avsol, lthresh, hthresh, scaling, scaling1, scaling2, pd1_qpsol, pd1_avsol, pd2_qpsol, pd2_avsol
      integer :: i, ii, icd, k, number_of_nei, idummy, l, nnd, ngp, iqp, i_elem, i_face, img1, img2
      integer :: facex, pointx, iconsidered, number_of_dog

#ifdef xpu
!$omp target teams distribute parallel do private(i, vf_qpsol, vf_avsol, lthresh, hthresh, scaling, scaling1, scaling2, &
!$omp& pd1_qpsol, pd1_avsol, pd2_qpsol, pd2_avsol, ii, icd, k, number_of_nei, idummy, l, nnd, ngp, iqp, i_elem, i_face, &
!$omp& img1, img2, facex, pointx, iconsidered, number_of_dog) firstprivate(dimensiona, n, nof_variables, qp_line_n, &
!$omp& qp_quad, qp_triangle) map(alloc: ielem_idegfree, ielem_ifca, ielem_types_faces, rec_uleft_dg, u_c_valdg, xmpielrank)
#else
!$omp do &
!$omp& private(ii, facex, hthresh, i, i_elem, i_face, icd, iconsidered, idummy) &
!$omp& private(img1, img2, iqp, k, l, lthresh, ngp, nnd, number_of_dog, number_of_nei, pd1_avsol, pd1_qpsol) &
!$omp& private(pd2_avsol, pd2_qpsol, pointx, scaling, scaling1, scaling2, vf_avsol) &
!$omp& private(vf_qpsol)
#endif
      do i = 1, xmpielrank(n)
         block
            real, dimension(1:gpu_max_qp_face) :: scaling_f, scaling_f1, scaling_f2

            lthresh = 1.0e-16
            hthresh = 1.00 - lthresh

            do l = 1, ielem_ifca(i)

               if (dimensiona .eq. 2) then

                  iqp = qp_line_n
                  img1 = 5
                  img2 = 6
               else
                  img1 = 6
                  img2 = 7
                  if (ielem_types_faces(i, l) .eq. 5) then
                     iqp = qp_quad
                  else
                     iqp = qp_triangle

                  end if
               end if

               !compute scaling factors at each face and each qp

               do ngp = 1, iqp ! qp_line_n

                  facex = l
                  pointx = ngp
                  iconsidered = i
                  number_of_dog = ielem_idegfree(i)

                  vf_qpsol = rec_uleft_dg(iconsidered, nof_variables, facex, pointx)
                  vf_avsol = u_c_valdg(i, 1, nof_variables, 1)

                  pd1_qpsol = rec_uleft_dg(iconsidered, img1, facex, pointx)
                  pd1_avsol = u_c_valdg(i, 1, img1, 1)

                  pd2_qpsol = rec_uleft_dg(iconsidered, img2, facex, pointx)
                  pd2_avsol = u_c_valdg(i, 1, img2, 1)

                  !volume fraction
                  if (vf_qpsol .lt. lthresh) then

                     scaling_f(ngp) = (vf_avsol - lthresh) / (vf_avsol - vf_qpsol)

                  else if ((vf_qpsol .gt. lthresh) .and. (vf_qpsol .lt. hthresh)) then

                     scaling_f(ngp) = 1.00

                  else if (vf_qpsol .gt. hthresh) then

                     scaling_f(ngp) = (hthresh - vf_avsol) / (vf_qpsol - vf_avsol)

                  end if

                  !partial densities
                  if (pd1_qpsol .lt. lthresh) then

                     scaling_f1(ngp) = (pd1_avsol - lthresh) / (pd1_avsol - pd1_qpsol)
                  else

                     scaling_f1(ngp) = 1.00

                  end if

                  if (pd2_qpsol .lt. lthresh) then

                     scaling_f2(ngp) = (pd2_avsol - lthresh) / (pd2_avsol - pd2_qpsol)

                  else

                     scaling_f2(ngp) = 1.00

                  end if

               end do

               scaling = minval(scaling_f(:))
               scaling1 = minval(scaling_f1(:))
               scaling2 = minval(scaling_f2(:))

               do ngp = 1, iqp ! qp_line_n

                  facex = l
                  pointx = ngp
                  iconsidered = i
                  number_of_dog = ielem_idegfree(i)

                  vf_qpsol = rec_uleft_dg(iconsidered, nof_variables, facex, pointx)
                  vf_avsol = u_c_valdg(i, 1, nof_variables, 1)

                  pd1_qpsol = rec_uleft_dg(iconsidered, img1, facex, pointx)
                  pd1_avsol = u_c_valdg(i, 1, img1, 1)

                  pd2_qpsol = rec_uleft_dg(iconsidered, img2, facex, pointx)
                  pd2_avsol = u_c_valdg(i, 1, img2, 1)

                  !volume fraction scaling at qps
                  if ((scaling .gt. 0.00) .and. (scaling .lt. 1.00)) then
                     rec_uleft_dg(iconsidered, nof_variables, facex, pointx) = vf_avsol + scaling * (vf_qpsol - vf_avsol)

                  end if

                  !partial densities scaling at qps

                  if ((scaling1 .gt. 0.00) .and. (scaling1 .lt. 1.00)) then
                     rec_uleft_dg(iconsidered, img1, facex, pointx) = pd1_avsol + scaling1 * (pd1_qpsol - pd1_avsol)

                  end if

                  if ((scaling2 .gt. 0.00) .and. (scaling2 .lt. 1.00)) then
                     rec_uleft_dg(iconsidered, img2, facex, pointx) = pd2_avsol + scaling2 * (pd2_qpsol - pd2_avsol)

                  end if

               end do

            end do

         end block
      end do
#ifdef xpu
!$omp end target teams distribute parallel do
#else
!$omp end do
#endif

   end subroutine vfbp_limiter

   subroutine adda_filter_init(n)
      implicit none
      integer, intent(in) :: n
      integer :: fil_i, j
      integer :: last, curr
      real :: f2, f3

      ! Strong/weak filters depend only on iorder and idegfree

      adda_filter_strong(1:idegfree) = 0.00
      adda_filter_weak(1:idegfree) = 0.00

      last = 0
      do fil_i = 1, iorder
         curr = (((fil_i + 1) * (fil_i + 2) * (fil_i + 3)) / 6) - 1

         ! ---- strong filter coefficient for this "order band"
         if (iorder == 2) then
            f2 = 0.00
         else
            if (fil_i < 2) then
               f2 = 1.00
            else
               f2 = 0.00
            end if
         end if

         ! ---- weak filter coefficient for this "order band"
         if (fil_i <= 2) then
            f3 = 1.00
         else
            f3 = 0.00
         end if

         do j = last + 1, curr
            if (j >= 1 .and. j <= idegfree) then
               adda_filter_strong(j) = f2
               adda_filter_weak(j) = f3
            end if
         end do

         last = curr
      end do

   end subroutine adda_filter_init

! ! ---------------------------------------------------------------------------------------------!

! ! !---------------------------------------------------------------------------------------------!
! ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
end module recon
