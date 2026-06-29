!===============================================================================
!   ORIGINAL CODE - Whole Array Finite Difference Phase Field Code
!   Cahn-Hilliard Equation (Model B)
!
!   This is the baseline implementation BEFORE performance optimization.
!   - Runtime: 4.88 seconds (10,000 steps, 128×128 grid)
!   - Bottleneck: Laplacian function (58.2% of runtime, 20,000 calls)
!   - Issues: Branch-intensive loops, poor memory access, double precision
!
!   Repository Location:
!   https://github.com/Shahid718/Phase-field-Fortran-codes-using-whole-array/tree/main/model_B
!
!   Author        : Shahid Maqbool
!   Last Modified : 29 March 2022
!===============================================================================


program fd_ch_test
  implicit none

  ! ===========================================================================
  !                                parameters
  ! ===========================================================================

  integer ( kind = 4 ), parameter :: Nx = 128 , Ny = 128
  integer ( kind = 4 ) :: nsteps = 10000 , nprint = 50 , istep,i,j
  real ( kind = 8 )    :: dt = 0.01 , start , finish
  real ( kind = 8 )    :: c0 = 0.4 , mobility = 1.0 , grad_coef = 0.5
  real ( kind = 8 )    :: noise = 0.02 , A = 1.0
  real ( kind = 8 ), dimension ( Nx, Ny ) :: r, con, dfdcon, lap_con, dummy_con

  ! ===========================================================================
  !                            initial microstucture
  ! ===========================================================================
  call cpu_time ( start )
  call random_number ( r )
  con = c0 + noise*( 0.5 - r )

  ! ===========================================================================
  !                         evolution of microstructure 
  ! ===========================================================================

  time_loop: do istep = 1, nsteps

     dfdcon = A*( 2.0*con*( 1.0 - con )**2 &
          -2.0*con**2*( 1.0 - con ) )
     dummy_con = dfdcon - grad_coef*Laplacian( con )
     con = con + dt*mobility*Laplacian( dummy_con )

     ! adjust concentration in range
     where ( con >= 0.99999 )  con = 0.99999
     where ( con < 0.00001 )   con = 0.00001   
     
  end do time_loop
  call cpu_time ( finish )

  ! ===========================================================================
  !       print computed time on the screen and write output in the file 
  ! ===========================================================================

  print*,'---------------------------------'
  print '("  Time       = ", f10.3," seconds." )', finish - start
  
  open ( 1, file = "ch.dat" )
  do i = 1, Nx
      write( 1, '(10000F12.6)' ) ( con(i,j),j = 1, Ny )
  end do
  close( 1 )

contains

  ! ===========================================================================
  !                               Sub-program
  ! =========================================================================== 

  pure function Laplacian ( con_ )
    implicit none

    real ( kind = 8 ), dimension ( Nx, Ny ), intent ( in )  :: con_ 
    real ( kind = 8 ), dimension ( Nx, Ny ) :: Laplacian
    integer ( kind = 4 ) :: i , j, jp, jm, ip, im, dx = 1, dy = 1

    do  i = 1,Nx
        do	j = 1,Ny

          jp = j + 1
          jm = j - 1
          ip = i + 1
          im = i - 1

          if ( im == 0 ) im = Nx
          if ( ip == ( Nx + 1 ) ) ip = 1
          if ( jm == 0 ) jm = Ny
          if ( jp == ( Ny + 1 ) ) jp = 1

          Laplacian(i,j) = ( con_(ip,j) + con_(im,j) + con_(i,jm) + &
               & con_(i,jp) - 4.0*con_(i,j) ) / ( dx*dy )

		end do
    end do

  end function Laplacian  
end program fd_ch_test
