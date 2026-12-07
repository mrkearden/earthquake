SUBROUTINE SaveMass(Model, Solver, dt, TransientSimulation)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation

  TYPE(Matrix_t), POINTER :: A
  INTEGER :: s, i, j, col, count
  REAL(KIND=dp) :: val
  LOGICAL :: found

  found = .FALSE.
  DO s = 1, Model % NumberOfSolvers
    A => Model % Solvers(s) % Matrix
    IF (ASSOCIATED(A)) THEN
      IF (ASSOCIATED(A % MassValues)) THEN
        found = .TRUE.
        EXIT
      END IF
    END IF
  END DO

  IF (.NOT. found) THEN
    CALL Fatal('SaveMass', 'No solver in Model has MassValues allocated!')
  END IF

  OPEN(UNIT=50, FILE='mass_matrix.dat', STATUS='REPLACE')
  count = 0
  DO i = 1, A % NumberOfRows
    DO j = A % Rows(i), A % Rows(i+1) - 1
      col = A % Cols(j)
      val = A % MassValues(j)
      IF (val /= 0.0_dp) THEN
        WRITE(50, '(I10, I10, ES25.16)') i, col, val
        count = count + 1
      END IF
    END DO
  END DO
  CLOSE(50)

  WRITE(Message, '(A, I0, A)') 'Wrote ', count, ' non-zero mass entries to mass_matrix.dat'
  CALL Info('SaveMass', Message)
END SUBROUTINE SaveMass