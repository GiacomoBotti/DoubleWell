!**********************************************************************!
! Module containing all the things needed with to work with the        !
! Hermite polynomials                                                  !
!**********************************************************************!

      module basisset_module

      use constants
      use parameters_module

      implicit none

      !Database of the coefficients
      real*8, dimension(nh,max_x), public :: Mherm

      private
      public :: GenHermMat,herm_pol,fun_Hmat,fun_HmatShift,factorial
      public :: gau_proj,opt_width

      contains

!.....Factorial of a number.............................................

      function factorial(n) result(fact)
      ! Computes the factorial of a number

      ! n: input number
      ! fact: factorial of n
       implicit none
       integer, intent(in) :: n
       real*8 :: fact
       integer :: i

       fact = 1
       do i = 2, n
          fact = fact * i
       end do

      end function 

!.....Matrix of Hermite polynomials coefficients........................ 
  
      subroutine GenHermMat()
      ! Generates the matrix of Hermite polynomials coefficients

      ! Mherm: matrix of hermite polynomials coefficients
       integer :: i,j

       Mherm(:,:) = 0.d0

       ! The coefficients are listed for INCREASING ORDER of x power

       Mherm(1,1) = 1.d0
       if(nh.ne.1) then
       write(*,*) "Matrix of the Hermite coefficients generated"
          Mherm(2,2) = 2.d0 
       else
       write(*,*) "Only one hermite polynomial in use"
       end if

       do i = 3,nh
         Mherm(i,1) =-Mherm(i-1,2)
         do j = 2,max_x-1
           Mherm(i,j) = 2*Mherm(i-1,j-1) -j*Mherm(i-1,j+1)
         end do
       end do


      end subroutine

!.....Hermite Polynomial................................................
     
      function herm_pol(npol,x,q,alpha) result(Hofx)
      ! Evaluates the Hermite polynomial value

      ! npol: order of the polynomial, from 1 to nh
      ! x: variable of the polynomial
      ! q: variable of the polynomial
      ! alpha: x coord gaussian width (REAL)
      ! Hofx: value of the polynomial in x-q
       integer, intent(in) :: npol
       real*8, intent(in) :: x,q,alpha
       
       integer :: i
       real*8 :: Hofx,fact,Hnorm
 

       Hofx = 0.d0
       do i = 1,max_x
         Hofx = Hofx + Mherm(npol,i)*(dsqrt(alpha)*(x-q))**(i-1)
         !Hofx = Hofx + Mherm(npol,i)*(dsqrt(2.d0*alpha)*(x-q))**(i-1)
         !Hofx = Hofx + Mherm(npol,i)*((x-q))**(i-1)
       end do

       fact = factorial(npol-1)

       Hnorm = 1/dsqrt(fact*2**(npol-1))
       !Hnorm = 1

       !write(*,*) "npol: ", npol, "factorial: ", fact

       Hofx = Hofx*Hnorm

      end function

!.....Matrix of Hermite Polynomial Products.............................
     
      function fun_Hmat(x,q,alpha) result(Hmat)
      ! Computes the Hermite polynomials product matrix

      ! x: variable of the polynomial
      ! q: variable of the polynomial
      ! alpha: x coord gaussian width (REAL)
      ! Hmat: matrix of the polynomial products in x-q
       real*8, intent(in) :: x,q,alpha
       
       integer :: i,j
       real*8 :: H1,H2
       real*8, dimension(nh,nh) :: Hmat

       Hmat(:,:) = 0.d0

       do i =1,nh
         do j =1,nh
           H1 = herm_pol(i,x,q,alpha)
           H2 = herm_pol(j,x,q,alpha)
           Hmat(i,j) = H1*H2
         end do
       end do
 
      end function 

!.....Matrix of Hermite Polynomial Products (Shifted)...................
     
      function fun_HmatShift(x,qi,qj,alphai,alphaj) result(HmatS)
      ! Computes the Hermite polynomials product matrix when
      ! one polynomial is shifted

      ! x: variable of the polynomial
      ! qi: variable of the polynomial
      ! qj: variable of the polynomial
      ! alphai: x coord gaussian width (REAL)
      ! alphaj: x coord gaussian width (REAL)
      ! Hmat: matrix of the polynomial products in x-q1 and x-q2
       real*8, intent(in) :: x,qi,qj,alphai,alphaj
       
       integer :: i,j
       real*8 :: H1,H2
       real*8, dimension(nh,nh) :: HmatS

       HmatS(:,:) = 0.d0

       do i =1,nh
         do j =1,nh
           H1 = herm_pol(i,x,qi,alphai)
           H2 = herm_pol(j,x,qj,alphaj)
           HmatS(i,j) = H1*H2
         end do
       end do
 
      end function 

!.....GAUSSIAN PROJECTION..............................................
      subroutine gau_proj(q1,p1,b1,q2,p2,b2,v)
      ! Computes the projection of a Gaussian onto a Gauss-Hermite basis

      ! q1: center of the initial Gaussian
      ! p1: momentum of the initial Gaussian
      ! b1: width of the initial Gaussian
      ! q2: center of the stationary basis
      ! p2: momentum of the stationary basis
      ! b2: width of the stationary basis
      ! v: vector of projection coefficients

      real*8, intent(in) :: q1,p1,b1,q2,p2,b2
      complex*16, dimension(nh), intent(out) :: v

      real*8 :: dq,dp,bsum,beta
      complex*16 :: alpha,z
      integer :: n

      ! --- Compute relative Gaussian parameters
      dq = q1-q2
      dp = p1-p2
      bsum = b1+b2
      z = b1*dq+iu*dp

      ! --- Compute recurrence coefficients
      alpha = sqrt(2.d0*b2)*z/bsum
      beta = (b2-b1)/bsum

      ! --- Initialize projection coefficients
      v(1) = sqrt(2.d0*sqrt(b1*b2)/bsum)* &
             exp(-b1*dq**2/2.d0-iu*p1*dq+z**2/(2.d0*bsum))

      if(nh.eq.1) return

      v(2) = alpha*v(1)

      ! --- Compute higher-order projection coefficients
      do n=1,nh-2
         v(n+2) = alpha*v(n+1)/sqrt(dble(n+1)) &
                + beta*sqrt(dble(n)/dble(n+1))*v(n)
      end do

      end subroutine gau_proj

!.....OPTIMIZATION OF BASIS WIDTH.....................................
      subroutine opt_width(q1,p1,b1,q2,p2,b2,proj)
      ! Optimizes the stationary Gauss-Hermite basis width

      ! q1: center of the initial Gaussian
      ! p1: momentum of the initial Gaussian
      ! b1: width of the initial Gaussian
      ! q2: center of the stationary basis
      ! p2: momentum of the stationary basis
      ! b2: optimized stationary basis width
      ! proj: squared projection overlap

      real*8, intent(in) :: q1,p1,b1,q2,p2
      real*8, intent(out) :: b2,proj

      integer, parameter :: nscan=200
      real*8, parameter :: tol=1.d-8
      real*8, parameter :: zmin=-8.d0,zmax=8.d0

      real*8, dimension(0:nscan) :: zgrid,fgrid
      complex*16, dimension(nh) :: v

      real*8 :: dz,ratio,zl,zr,za,zb,fa,fb
      real*8 :: zopt,ztrial,ftrial
      integer :: i

      ! --- Initialize logarithmic search
      dz = (zmax-zmin)/dble(nscan)
      ratio = (sqrt(5.d0)-1.d0)/2.d0

      ! --- Scan projection overlap
      do i=0,nscan
         zgrid(i) = zmin+dble(i)*dz
         b2 = b1*exp(zgrid(i))
         call gau_proj(q1,p1,b1,q2,p2,b2,v)
         fgrid(i) = dreal(dot_product(v,v))
      end do

      ! --- Identify best grid point
      i = maxloc(fgrid,dim=1)-1
      zopt = zgrid(i)
      proj = fgrid(i)

      ! --- Refine each candidate maximum
      do i=1,nscan-1

         if(fgrid(i).lt.fgrid(i-1)) cycle
         if(fgrid(i).lt.fgrid(i+1)) cycle
         if(fgrid(i).le.0.d0) cycle

         zl = zgrid(i-1)
         zr = zgrid(i+1)

         ! --- Initialize golden-section search
         za = zr-ratio*(zr-zl)
         zb = zl+ratio*(zr-zl)

         b2 = b1*exp(za)
         call gau_proj(q1,p1,b1,q2,p2,b2,v)
         fa = dreal(dot_product(v,v))

         b2 = b1*exp(zb)
         call gau_proj(q1,p1,b1,q2,p2,b2,v)
         fb = dreal(dot_product(v,v))

         ! --- Refine the search interval
         do while(zr-zl.gt.tol)

            if(fa.lt.fb) then
               zl = za
               za = zb
               fa = fb

               zb = zl+ratio*(zr-zl)
               b2 = b1*exp(zb)
               call gau_proj(q1,p1,b1,q2,p2,b2,v)
               fb = dreal(dot_product(v,v))

            else
               zr = zb
               zb = za
               fb = fa

               za = zr-ratio*(zr-zl)
               b2 = b1*exp(za)
               call gau_proj(q1,p1,b1,q2,p2,b2,v)
               fa = dreal(dot_product(v,v))
            end if

         end do

         ! --- Evaluate refined maximum
         ztrial = (zl+zr)/2.d0
         b2 = b1*exp(ztrial)
         call gau_proj(q1,p1,b1,q2,p2,b2,v)
         ftrial = dreal(dot_product(v,v))

         ! --- Retain best solution
         if(ftrial.gt.proj) then
            zopt = ztrial
            proj = ftrial
         end if

      end do

      ! --- Recover optimized width
      b2 = b1*exp(zopt)

      end subroutine opt_width

      end module
