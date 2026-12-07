MODULE INITIALISATION
   use mesh_local_nodes
   USE DECLARATION
   USE LIBRARY
   USE TRANSFORM
!USE FLUXES
   USE PROFILE
   IMPLICIT NONE

CONTAINS
! ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! ! !!!!!!!!!!!!!!!!!!SUBROUTINE CALLED TO INITIALISE THE FLOW FIELD SOLUTION!!!!!!!!!!!!!!!!!!!!!!
! ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE INITIALISE(N)
      !> @brief
!> This subroutine calls the initialisation of the computational domain
      IMPLICIT NONE
      integer, INTENT(IN) :: N
      REAL, allocatable, DIMENSION(:) :: RG, ARG
      CHARACTER(LEN=20) :: PROC, RESTFILE, PROC3
      integer :: prev_turbequation, INITIAL, III, i, k, jx, QQP, INC, kmaxe, jkn, ki, iterr, KX, icompwrt, ICONSIDERED
      integer(gid) :: JX2
      INTEGER :: ELTYPE, ELEM_DEC, COUNT_1
      REAL :: VOLTEMP
      real, dimension(1:nof_Variables + turbulenceequations + passivescalar) :: veccos
      REAL, DIMENSION(1:DIMENSIONA) :: POX, POY, POZ
      REAL, dimension(1:dimensiona) :: CORDS
      REAL, DIMENSION(1:8, 1:DIMENSIONA) :: VEXT, NODES_LIST
      REAL, DIMENSION(1:6, 1:4, 1:DIMENSIONA) :: ELEM_LISTD
      REAL, DIMENSION(1:dimensiona, 1:NUMBEROFPOINTS) :: QPOINTS
      REAL, DIMENSION(1:NUMBEROFPOINTS) :: WEQUA3D

      IF (LAMPS .EQ. 1) THEN
         III = 1
      ELSE
         III = 0
      END IF

      prev_turbequation = 0
      if (prev_turbmodel .eq. 1) then
         prev_turbequation = 1
      end if
      if (prev_turbmodel .eq. 2) then
         prev_turbequation = 2
      end if
      IF (LAMPS .EQ. 1) THEN
         allocate (rg(nof_Variables + prev_turbequation + 1))
      ELSE
         allocate (rg(nof_Variables + prev_turbequation))
      END IF

      VECCOS(1:NOF_VARIABLES) = 0.0
      KMAXE = XMPIELRANK(N)

      IF (RESTART .EQ. 0) THEN

         IF (ISCHEME .LT. 2) THEN
            IF (ITESTCASE .EQ. 0) THEN
!$OMP DO
               DO INITIAL = 1, KMAXE
                  U_C_VAL(INITIAL, 1, 1) = 1.0
                  U_E_VAL(INITIAL, 1, 1) = U_C_VAL(INITIAL, 1, 1)
               END DO
!$OMP END DO
            END IF
            IF (ITESTCASE .EQ. 1) THEN
!$OMP DO
               DO INITIAL = 1, KMAXE
                  pox(1) = IELEM_XXC(INITIAL)
                  poy(1) = IELEM_yyC(INITIAL)
                  if (dimensiona .eq. 3) then
                     poz(1) = IELEM_zzC(INITIAL)
                     U_C_VAL(INITIAL, 1, 1) = LINEAR_INIT3D(N, pox, poy, poz)
                  ELSE
                     U_C_VAL(INITIAL, 1, 1) = LINEAR_INIT2D(N, pox, poy, poz)
                  end if

                  U_E_VAL(INITIAL, 1, 1) = U_C_VAL(INITIAL, 1, 1)
               END DO
!$OMP END DO
            END IF
            IF (ITESTCASE .EQ. 2) THEN
!$OMP DO
               DO INITIAL = 1, KMAXE
                  pox(1) = IELEM_XXC(INITIAL)
                  poy(1) = IELEM_yyC(INITIAL)
                  if (dimensiona .eq. 3) then
                     poz(1) = IELEM_zzC(INITIAL)
                     U_C_VAL(INITIAL, 1, 1) = LINEAR_INIT3D(N, pox, poy, poz)
                  ELSE
                     U_C_VAL(INITIAL, 1, 1) = LINEAR_INIT2D(N, pox, poy, poz)
                  end if

                  U_E_VAL(INITIAL, 1, 1) = U_C_VAL(INITIAL, 1, 1)
               END DO
!$OMP END DO
            END IF
            IF (ITESTCASE .GE. 3) THEN
!$OMP DO
               DO INITIAL = 1, KMAXE
                  VECCOS(:) = ZERO
                  pox(1) = IELEM_XXC(INITIAL)
                  poy(1) = IELEM_yyC(INITIAL)
                  if (dimensiona .eq. 3) then
                     poz(1) = IELEM_zzC(INITIAL)
                     CALL INITIALISE_EULER3D(N, veccos, pox, poy, poz)
                  ELSE
                     CALL INITIALISE_EULER2D(N, veccos, pox, poy, poz)
                  end if

                  if ((turbulence .eq. 1) .or. (passivescalar .gt. 0)) then
                     U_C_VAL(INITIAL, 1, 1:nof_Variables) = VECCOS(1:nof_Variables)
                     U_CT_VAL(INITIAL, 1, 1:0 + turbulenceequations + passivescalar) = VECCOS(nof_Variables + 1:nof_Variables + &
                        & turbulenceequations + passivescalar)
                  else
                     U_C_VAL(INITIAL, 1, :) = VECCOS(:)
                     if (itestcase .ge. 3) U_E_VAL(INITIAL, 1, :) = U_C_VAL(INITIAL, 1, :)
                  end if
               END DO
!$OMP END DO
            END IF
         ELSE

!$OMP DO
            DO I = 1, KMAXE

               iconsidered = i

               VEXT = ZERO
               NODES_LIST = ZERO
               ELTYPE = IELEM_ISHAPE(I)
               ELEM_DEC = IELEM_VDEC(I)
               ELEM_LISTD = ZERO
               VOLTEMP = ZERO

               jx = IELEM_NONODES(I)
!
               do K = 1, jx
                  JX2 = IELEM_NODES(k, I)
                  NODES_LIST(k, :) = node_coords(JX2)
                  VEXT(K, :) = NODES_LIST(k, :)
               END DO

               IF (DIMENSIONA .EQ. 3) THEN
                  CALL DECOMPOSE3(n, eltype, NODES_LIST, ELEM_LISTD)
               ELSE
                  CALL DECOMPOSE2(n, eltype, NODES_LIST, ELEM_LISTD)
               END IF

               SELECT CASE (IELEM_ishape(i))

               CASE (1)
                  COUNT_1 = 0
                  if (IELEM_MODE(I) .eq. 0) then
                     CALL QUADRATUREHEXA(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                     VOLTEMP = HEXAVOLUME(N, VEXT, QPOINTS, WEQUA3D) / IELEM_totvolume(I)
                     QQP = QP_HEXA

                     DO INC = 1, QQP
                        POX(1) = QPOINTS(1, INC)
                        POY(1) = QPOINTS(2, INC)
                        POZ(1) = QPOINTS(3, INC)

                        CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)

!
                     END DO

                  else
                     COUNT_1 = 0
                     do K = 1, ELEM_DEC
                        VEXT(1:4, 1:3) = ELEM_LISTD(k, 1:4, 1:3)

                        CALL QUADRATUREtetra(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                        if (dg .eq. 1) then
                           VOLTEMP = TETRAVOLUME(N, VEXT)
                        else
                           VOLTEMP = TETRAVOLUME(N, VEXT) / IELEM_totvolume(I)
                        end if

                        QQP = QP_TETRA
                        DO INC = 1, QQP
                           COUNT_1 = COUNT_1 + 1
                           POX(1) = QPOINTS(1, INC)
                           POY(1) = QPOINTS(2, INC)
                           POZ(1) = QPOINTS(3, INC)

                           CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                        END DO
                     END DO
                  end if

                  !

               CASE (2)

                  VEXT(1:4, 1:3) = ELEM_LISTD(1, 1:4, 1:3)

                  CALL QUADRATUREtetra(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)

                  if (dg .eq. 1) then
                     VOLTEMP = TETRAVOLUME(N, VEXT)
                     COUNT_1 = 0
                  else
                     VOLTEMP = TETRAVOLUME(N, VEXT) / IELEM_totvolume(I)
                  end if
!
                  QQP = QP_TETRA
                  DO INC = 1, QQP
                     COUNT_1 = COUNT_1 + 1
                     POX(1) = QPOINTS(1, INC)
                     POY(1) = QPOINTS(2, INC)
                     POZ(1) = QPOINTS(3, INC)

                     CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                  END DO
               CASE (3)

                  COUNT_1 = 0
                  do K = 1, ELEM_DEC
                     VEXT(1:4, 1:3) = ELEM_LISTD(k, 1:4, 1:3)

                     CALL QUADRATUREtetra(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                     if (dg .eq. 1) then
                        VOLTEMP = TETRAVOLUME(N, VEXT)
                     else
                        VOLTEMP = TETRAVOLUME(N, VEXT) / IELEM_totvolume(I)
                     end if
                     QQP = QP_TETRA
                     DO INC = 1, QQP
                        COUNT_1 = COUNT_1 + 1
                        POX(1) = QPOINTS(1, INC)
                        POY(1) = QPOINTS(2, INC)
                        POZ(1) = QPOINTS(3, INC)

                        CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                     END DO
                  END DO

               CASE (4)

                  if (IELEM_MODE(I) .eq. 0) then
                     CALL QUADRATUREPRISM(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                     VOLTEMP = PRISMVOLUME(N, VEXT, QPOINTS, WEQUA3D) / IELEM_totvolume(I)
                     QQP = QP_PRISM
                     DO INC = 1, QQP
                        POX(1) = QPOINTS(1, INC)
                        POY(1) = QPOINTS(2, INC)
                        POZ(1) = QPOINTS(3, INC)
                        COUNT_1 = INC
                        CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                     END DO
                  else
                     COUNT_1 = 0
                     do K = 1, ELEM_DEC
                        VEXT(1:4, 1:3) = ELEM_LISTD(k, 1:4, 1:3)

                        CALL QUADRATUREtetra(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                        if (dg .eq. 1) then
                           VOLTEMP = TETRAVOLUME(N, VEXT)
                        else
                           VOLTEMP = TETRAVOLUME(N, VEXT) / IELEM_totvolume(I)
                        end if
                        QQP = QP_TETRA
                        DO INC = 1, QQP
                           COUNT_1 = COUNT_1 + 1
                           POX(1) = QPOINTS(1, INC)
                           POY(1) = QPOINTS(2, INC)
                           POZ(1) = QPOINTS(3, INC)

                           CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                        END DO
                     END DO
                  end if

               CASE (5)

                  IF (IELEM_MODE(I) .EQ. 0) THEN
                     CALL QUADRATUREQUAD(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)

                     VOLTEMP = 1.00
                     QQP = QP_quad

                     DO INC = 1, QQP
                        COUNT_1 = QQP
                        POX(1) = QPOINTS(1, INC) !POX,POY required for LINEAR_INIT2D
                        POY(1) = QPOINTS(2, INC)

                        CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)

                     END DO
                  ELSE
                     COUNT_1 = 0

                     VOLTEMP = 0.00
                     WEQUA3D = 0.00
                     QPOINTS = 0.00
                     DO K = 1, ELEM_DEC
                        VEXT(1:3, 1:2) = ELEM_LISTD(k, 1:3, 1:2)

                        CALL QUADRATUREtriangle(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                        if (dg .eq. 1) then
                           VOLTEMP = TRIANGLEVOLUME(N, VEXT)
                        else
                           VOLTEMP = TRIANGLEVOLUME(N, VEXT) / IELEM_totvolume(I)
                        end if

                        QQP = QP_Triangle
                        DO INC = 1, QQP
                           COUNT_1 = COUNT_1 + 1
                           POX(1) = QPOINTS(1, INC) !POX,POY required for LINEAR_INIT2D
                           POY(1) = QPOINTS(2, INC)
                           CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                        END DO
                     end do
                  END IF

               CASE (6)

                  COUNT_1 = 0

                  CALL QUADRATUREtriangle(N, IGQRULES, VEXT, QPOINTS, WEQUA3D)
                  if (dg .eq. 1) then
                     VOLTEMP = TRIANGLEVOLUME(N, VEXT)
                  else
                     VOLTEMP = TRIANGLEVOLUME(N, VEXT) / IELEM_totvolume(I)
                  end if
                  QQP = QP_Triangle
                  DO INC = 1, QQP
                     COUNT_1 = COUNT_1 + 1
                     POX(1) = QPOINTS(1, INC) !POX,POY required for LINEAR_INIT2D
                     POY(1) = QPOINTS(2, INC)
                     CALL ASSIGN_INITIAL(I, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
                  END DO

               END SELECT

            END DO
!$OMP END DO
         END IF

         RES_TIME = ZERO
      END IF
      INITIALRES = 0.00

!$OMP BARRIER

      deallocate (rg)

   END SUBROUTINE INITIALISE

   SUBROUTINE ASSIGN_INITIAL(ICONSIDERED, INC, VOLTEMP, WEQUA3D, POX, POY, POZ, COUNT_1)
      IMPLICIT NONE
      integer :: mm_i
      integer :: mm_j
      real :: mm_sum
      INTEGER, INTENT(IN) :: ICONSIDERED, inc, COUNT_1
      real, dimension(1:dimensiona), INTENT(IN) :: pox, poy, poz
      REAL, INTENT(IN) :: VOLTEMP
      real, dimension(1:nof_Variables + turbulenceequations + passivescalar) :: veccos
      REAL, DIMENSION(1:idegfree + 1) :: basis_vector
      REAL, DIMENSION(1, 1:idegfree + 1) :: tempsol
      REAL, DIMENSION(1:NUMBEROFPOINTS), INTENT(IN) :: WEQUA3D
      INTEGER :: i, kx, icompwrt

      I = ICONSIDERED

      IF (ITESTCASE .LE. 2) THEN

         IF (DG .EQ. 1) THEN
            basis_vector(1) = 1.00
            icompwrt = -2

            IF (DIMENSIONA .EQ. 2) THEN
               BASIS_VECTOR(2:idegfree + 1) = BASIS_REC2D(N, QP_ARRAY_X(I, COUNT_1), QP_ARRAY_Y(I, COUNT_1), IORDER, I, &
                  & IDEGFREE, icompwrt)

            ELSE
               BASIS_VECTOR(2:idegfree + 1) = BASIS_REC(N, QP_ARRAY_X(I, COUNT_1), QP_ARRAY_Y(I, COUNT_1), QP_ARRAY_Z(I, &
                  & COUNT_1), IORDER, I, IDEGFREE, icompwrt)
            END IF

            IF (DIMENSIONA .EQ. 2) THEN

               tempsol(1, :) = LINEAR_INIT2D(N, POX, POY, POZ) * WEQUA3D(INC) * (voltemp) * basis_vector(1:idegfree + 1)
            Else
               tempsol(1, :) = LINEAR_INIT3D(N, POX, POY, POZ) * WEQUA3D(INC) * (voltemp) * basis_vector(1:idegfree + 1)

            END IF

            do mm_i = 1, num_dg_dofs
               mm_sum = zero
               do mm_j = 1, num_dg_dofs
                  mm_sum = mm_sum + M_1_VAL(i, mm_i, mm_j) * tempsol(1, mm_j)
               end do
               U_C_VALDG(I, 1, 1, mm_i) = U_C_VALDG(I, 1, 1, mm_i) + mm_sum
            end do
         ELSE

            IF (DIMENSIONA .EQ. 2) THEN

               U_C_VAL(I, 1, 1) = U_C_VAL(I, 1, 1) + LINEAR_INIT2D(N, POX, POY, POZ) * WEQUA3D(INC) * (VOLTEMP)
            Else
               U_C_VAL(I, 1, 1) = U_C_VAL(I, 1, 1) + LINEAR_INIT3D(N, POX, POY, POZ) * WEQUA3D(INC) * (VOLTEMP)

            END IF

         END IF
         U_E_VAL(I, 1, 1) = U_C_VAL(I, 1, 1)
         IF (DG .EQ. 1) U_E_VAL(I, 1, 1) = U_C_VALDG(I, 1, 1, 1)
      ELSE

         IF (DIMENSIONA .EQ. 2) THEN
            CALL INITIALISE_EULER2D(N, veccos, pox, poy, poz)
         Else
            CALL INITIALISE_EULER3D(N, veccos, pox, poy, poz)
         END IF

         if ((turbulence .eq. 1) .or. (passivescalar .gt. 0)) then
            U_C_VAL(I, 1, 1:nof_Variables) = U_C_VAL(I, 1, 1:nof_Variables) + VECCOS(1:nof_Variables) * WEQUA3D(INC) * (VOLTEMP)
            U_CT_VAL(I, 1, 1:0 + turbulenceequations + passivescalar) = U_CT_VAL(I, 1, 1:0 + turbulenceequations + passivescalar) &
               & + &
               & VECCOS(NOF_VARIABLES + 1:NOF_VARIABLES + turbulenceequations + passivescalar) * WEQUA3D(INC) * (VOLTEMP)
         else
            IF (DG .EQ. 1) THEN
               basis_vector(1) = 1.00
               icompwrt = -2

               IF (DIMENSIONA .EQ. 2) THEN
                  BASIS_VECTOR(2:idegfree + 1) = BASIS_REC2D(N, QP_ARRAY_X(I, COUNT_1), QP_ARRAY_Y(I, COUNT_1), IORDER, I, &
                     & IDEGFREE, icompwrt)

               Else
                  BASIS_VECTOR(2:idegfree + 1) = BASIS_REC(N, QP_ARRAY_X(I, COUNT_1), QP_ARRAY_Y(I, COUNT_1), QP_ARRAY_Z(I, &
                     & COUNT_1), IORDER, I, IDEGFREE, icompwrt)

               END IF

               DO KX = 1, nof_Variables
                  tempsol(1, :) = VECCOS(KX) * WEQUA3D(INC) * (voltemp) * basis_vector(1:idegfree + 1)

                  do mm_i = 1, num_dg_dofs
                     mm_sum = zero
                     do mm_j = 1, num_dg_dofs
                        mm_sum = mm_sum + M_1_VAL(i, mm_i, mm_j) * tempsol(1, mm_j)
                     end do
                     U_C_VALDG(I, 1, KX, mm_i) = U_C_VALDG(I, 1, KX, mm_i) + mm_sum
                  end do
               END DO
            ELSE

               U_C_VAL(I, 1, 1:nof_Variables) = U_C_VAL(I, 1, 1:nof_Variables) + (VECCOS(1:nof_Variables) * WEQUA3D(INC) * &
                  & (VOLTEMP))

               if (itestcase .ge. 3) U_E_VAL(I, 1, :) = U_C_VAL(I, 1, :)

            END IF
         end if
      END IF

   END SUBROUTINE ASSIGN_INITIAL

! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
END MODULE INITIALISATION
