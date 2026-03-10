program main
   use slicot, only: sb02mt, sb02md
   implicit none(type, external)
   ! ----- State space model -----
   integer, parameter :: n = 2 ! Number of states.
   integer, parameter :: m = 1 ! Number of inputs.
   double precision :: A(n, n) ! Dynamics matrix.
   double precision :: B(n, m) ! Input-to-state matrix.
   double precision :: Q(n, n), R(m, m) ! LQR Quadratic cost.

   !----- Working arrays -----
   double precision :: G(n, n) ! Array to store G = B * inv(R) * B.T

   !----------------------------------
   !-----     PROBLEM'S DATA     -----
   !----------------------------------

   A(1, :) = [4.0D+00, 3.0D+00]
   A(2, :) = [-4.5D+00, -3.5D+00]

   B(:, 1) = [1.0D+00, -1.0D+00]

   Q(1, :) = [9.0D+00, 6.0D+00]
   Q(2, :) = [6.0D+00, 4.0D+00]

   R = 1.0D+00

   !--------------------------------------------------------
   !-----     PREPROCESSING : G = B * inv(R) * B.T     -----
   !--------------------------------------------------------
   preprocessing: block
      ! ----- Setup for sb02mt ------
      character(len=1), parameter :: jobg = "g" ! Precompute the G matrix.
      character(len=1), parameter :: jobl = "z" ! L matrix is zero.
      character(len=1), parameter :: fact = "n" ! R is not factorized.
      character(len=1), parameter :: uplo = "u" ! All matrices should be upper triangular.
      integer :: info                           ! Return flag.
      ! ----- Additional arrays/variables -----
      integer, parameter :: ldl = 1 ! jobl = "z"
      double precision :: L(ldl, m) ! Not referenced since jobl = "z".
      integer :: oufact             ! Returned information about the R-factorization used.
      integer :: ipiv(m)            ! Not referenced since fact = "n".
      ! ----- Workspace arrays -----
      integer :: ldwork                         ! Optimal size of the real workspace.
      integer :: iwork(m)                       ! Integer workspace.
      double precision, allocatable :: dwork(:) ! Real workspace.
      double precision :: dummy_dwork(1)        ! Dummy workspace for query.

      associate (lda => size(A, 1), & ! Leading dimension of A.
                 ldb => size(B, 1), & ! Leading dimension of B.
                 ldq => size(Q, 1), & ! Leading dimension of Q.
                 ldr => size(R, 1), & ! Leading dimension of R.
                 ldg => size(G, 1) &  ! Leading dimension of G.
                 )

         !> Workspace query.
         ldwork = -1
         call sb02mt(jobg, jobl, fact, uplo, &               ! Setup.
                     n, m, a, lda, b, ldb, q, ldq, r, ldr, & ! State space model + LQR cost.
                     l, ldl, ipiv, oufact, g, ldg, &         ! Returned matrices.
                     iwork, dummy_dwork, ldwork, info)       ! Workspace and info flag.

         !> Allocate real workspace.
         ldwork = int(ceiling(dummy_dwork(1)))
         allocate (dwork(ldwork), source=0.0D+00)

         !> Compute the G matrix.
         call sb02mt(jobg, jobl, fact, uplo, &               ! Setup.
                     n, m, a, lda, b, ldb, q, ldq, r, ldr, & ! State space model + LQR cost.
                     l, ldl, ipiv, oufact, g, ldg, &         ! Returned matrices.
                     iwork, dwork, ldwork, info)             ! Workspace and info flag.

         !> Check returned info flag.
         if (info /= 0) error stop "Error in sb02mt."
      end associate
   end block preprocessing

   !--------------------------------------------------------------------
   !-----     SOLVE CONTINUOUS-TIME ALGEBRAIC RICCATI EQUATION     -----
   !--------------------------------------------------------------------
   riccati: block
      !----- Setup for sb02md -----
      character(len=1), parameter :: dico = "c" ! Continuous-time algebraic Riccati equation.
      character(len=1), parameter :: hinv = "d" ! Irrelevant for CARE.
      character(len=1), parameter :: uplo = "u" ! Only upper triangular part of the sym. matrices
      character(len=1), parameter :: scal = "n" ! No scaling should be used.
      character(len=1), parameter :: sort = "u" ! Unstable eigenvalues come first.
      ! NOTE : Choosing sort = "u" results in a garbage solution.
      !        Choosing sort = "s" results in the correct solution.
      integer :: info                           ! Returned info flag.
      ! ----- Additional arrays/variables -----
      double precision :: rcond            ! Estimate of the reciprocal of the condition number.
      double precision :: wr(2*n), wi(2*n) ! Eigenvalues of the 2n x 2n matrix S.
      double precision :: s(2*n, 2*n)      ! Real Schur form of the symplectic matrix.
      double precision :: u(2*n, 2*n)      ! Real Schur vectors of the symplectic matrix.
      ! ----- Workspace arrays -----
      integer, parameter :: ldwork = max(2, 6*n) ! Minimal workspace size according to doc.
      integer :: iwork(2*n)                      ! Integer workspace array.
      double precision :: dwork(ldwork)          ! Real workspace array.
      logical :: bwork(2*n)                      ! Logical workspace array.

      associate (lda => size(A, 1), & ! Leading dimension of A.
                 ldg => size(G, 1), & ! Leading dimension of G.
                 ldq => size(Q, 1), & ! Leading dimension of Q.
                 lds => size(S, 1), & ! Leading dimension of S.
                 ldu => size(U, 1) &  ! Leading dimension of U.
                 )

         !> Solve the continuous-time algebraic Riccati equation.
         call sb02md(dico, hinv, uplo, scal, sort, &    ! Setup.
                     n, a, lda, g, ldg, q, ldq, &       ! State space model + LQR cost.
                     rcond, wr, wi, s, lds, u, ldu, &   ! Worksing arrays.
                     iwork, dwork, ldwork, bwork, info) ! Workspace and info flag.

         !> Check returned info flag.
         if (info /= 0) error stop "Error in sb02md."
      end associate
   end block riccati

   !---------------------------------------------------------------
   !-----     CHECK AGAINST REFERENCE SOLUTION FROM SCIPY     -----
   !---------------------------------------------------------------
   scipy: block
      integer :: i, j
      double precision :: X(n, n)

      !> Reference solution (https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.solve_continuous_are.html)
      X(1, :) = [21.72792206D+00, 14.48528137D+00]
      X(2, :) = [14.48528137D+00, 9.65685425D+00]

      print *, "Reference solution (scipy)"
      do i = 1, n
         print *, (X(i, j), j=1, n)
      end do

      print *
      print *, "SLICOT solution"
      do i = 1, n
         print *, (Q(i, j), j=1, n)
      end do
   end block scipy
end program main
