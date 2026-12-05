! PFAPACK uses Fortran CHARACTER arguments. Keep their compiler-specific
! calling convention on the Fortran side of this C interface.
subroutine mvmc_dskpfa(uplo, method, n, a, lda, pfaff, ipiv, work, lwork, info) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char), intent(in) :: uplo, method
  integer(c_int), intent(in) :: n, lda, lwork
  integer(c_int) :: ipiv(*), info
  real(c_double) :: a(lda,*), pfaff, work(*)
  call dskpfa(uplo, method, n, a, lda, pfaff, ipiv, work, lwork, info)
end subroutine

subroutine mvmc_zskpfa(uplo, method, n, a, lda, pfaff, ipiv, work, lwork, rwork, info) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char), intent(in) :: uplo, method
  integer(c_int), intent(in) :: n, lda, lwork
  integer(c_int) :: ipiv(*), info
  complex(c_double_complex) :: a(lda,*), pfaff, work(*)
  real(c_double) :: rwork(*)
  call zskpfa(uplo, method, n, a, lda, pfaff, ipiv, work, lwork, rwork, info)
end subroutine

subroutine mvmc_dsktrf(uplo, mode, n, a, lda, ipiv, work, lwork, info) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char), intent(in) :: uplo, mode
  integer(c_int), intent(in) :: n, lda, lwork
  integer(c_int) :: ipiv(*), info
  real(c_double) :: a(lda,*), work(*)
  call dsktrf(uplo, mode, n, a, lda, ipiv, work, lwork, info)
end subroutine

subroutine mvmc_zsktrf(uplo, mode, n, a, lda, ipiv, work, lwork, info) bind(C)
  use, intrinsic :: iso_c_binding
  implicit none
  character(kind=c_char), intent(in) :: uplo, mode
  integer(c_int), intent(in) :: n, lda, lwork
  integer(c_int) :: ipiv(*), info
  complex(c_double_complex) :: a(lda,*), work(*)
  call zsktrf(uplo, mode, n, a, lda, ipiv, work, lwork, info)
end subroutine
