!**********************************************************************!
! Module containing all the parameters needed for DOUBLEWELL           !
!**********************************************************************!

      module parameters_module

      implicit none
      save

      ! Bath potential matrix dimensions
      integer,parameter,public :: nv = 1 
      !Number of Hermite polynomials
      integer,parameter,public :: nh = 13
      !Maximum order of x for the Hermite pol. in database
      integer, parameter, public :: max_x = nh+1  
      !Maximum order of y momenta
      integer, parameter, public :: maxorder = 8
      ! Gamma: linear coupling constant
      real*8, public  :: gamma_const = 0.5d0
      ! Delta: quadratic coupling constant
      real*8, public :: delta_const = 0.05d0
      ! Bath: bath coupling constant
      ! Must be nv-dimensional otherwise nv =1 breaks 
      real*8, dimension(nv), public  :: bath_const  
      ! Eta: quartic constant
      real*8, public  :: eta_const = 1.3544d0 
      ! Rho: active coordinate cubic constant
      real*8, public  :: rho_const = 1.d0
      ! Sigma: active coordinate quadratic constant
      real*8, public  :: sigma_const = -1.d0
      ! Kappa: bath coordinates quadratic constant 
      real*8, dimension(nv), public  :: kappa_const

      integer, public :: coalmode
      real*8, public :: coalc,ffact
      real*8, dimension(nh), public :: coalvec
      real*8, dimension(nv+1), public :: scalvec
      real*8, dimension(nv+1,nv+1), public :: scalmat
      real*8, public :: lwb=-12.d0
      real*8, public :: hgb=12.d0
      integer*8, public :: gstep=500

      ! Gauss-Hermite quadrature
      integer, parameter, public :: ngh = 100
      real*8, dimension(ngh), public :: gh_nodes,gh_weights

      contains 

!.....POTENTIAL SETUP...................................................

      subroutine potential_setup()
      ! Reads the potential part of the namelist
      

      namelist /pot_param/ eta_const,sigma_const,gamma_const,&
                           kappa_const,bath_const,rho_const,&
                           delta_const

       bath_const(:) = 0.1d0
       bath_const(nv) = 0.d0
 
       kappa_const(:) = 1.d0

       read(2222,nml=pot_param)
      
      end subroutine

!.....GRID SETUP........................................................

      subroutine grid_setup()
      ! Reads the integration grid part of the namelist

      namelist /grid/ lwb,hgb,gstep

       read(2222,nml=grid)

      end subroutine

!.....DYNAMICS SETUP....................................................

      subroutine dynamics_setup(coalson,scaling,frozen,stationary)
      ! Sets up the dynamics

      ! coalson: flag for using gaussian average
      ! scaling: flag for scaled parameters dynamics
      ! frozen: flag for frozen gaussian dynamics
      ! stationary: flag for stationary gaussian dynamics
       integer, intent(in) :: coalson,scaling,frozen,stationary

       integer :: i
       real*8, dimension(nv+1) :: scalv
       real*8, dimension(nv+1,nv+1) :: scalm

       namelist /scaling_factors/ scalv,scalm

       scalvec(:) = 1.d0
       scalmat(:,:) = 1.d0

       ! Default
       scalv = scalvec
       scalm = scalmat
       scalv(1) = 0.d0
       scalm(1,1) = 0.d0
       
       read(2222,nml=scaling_factors)

       coalvec(:) = 1.d0
       coalc = 0.d0
       coalmode = 1


       ffact = 0.d0

       if (coalson.ne.0) then
         coalvec(:) = 0.d0
         coalc = 1.d0
         coalmode = coalson
         write(*,*) "WATCH OUT, YOU OPTED FOR GAUSSIAN AVERAGE"
         write(*,*) "coalc:", coalc
         write(*,*) "coalvec", coalvec
         write(*,*) "coalmode", coalmode
       end if

       if (scaling.eq.1) then
         scalvec = scalv
         scalmat = scalm
         write(*,*) "WATCH OUT, YOU OPTED FOR SCALED DYNAMICS"
         write(*,*) "(It works differently for SCP and VTV prop)"
         write(*,*) "scalvec:", scalvec
         write(*,*) "scalmat:"
         do i = 1,nv+1
           write(*,*) scalmat(i,:)
         end do
       end if

       if (frozen.eq.1) then
         scalmat(:,:) = 0.d0
         write(*,*) "WATCH OUT, YOU OPTED FOR FROZEN G. DYNAMICS"
         write(*,*) "scalmat:"
         do i = 1,nv+1
           write(*,*) scalmat(i,:)
         end do
         ffact = 1.d0
       end if

       if (stationary.eq.1) then
         scalvec(:) = 0.d0
         scalmat(:,:) = 0.d0
         write(*,*) "WATCH OUT, YOU OPTED FOR STATIONARY B. DYNAMICS"
         write(*,*) "(It only works for SCP propagator)"
         write(*,*) "            (right now)           "
         write(*,*) "scalmat:"
         do i = 1,nv+1
           write(*,*) scalmat(i,:)
         end do
       end if

      end subroutine

!......Gauss-Hermite quadrature.......................................

       subroutine gauss_hermite(n, nodes, weights)
       ! Computes Gauss-Hermite nodes and weights
       ! for integrals with weight exp(-x**2)

       ! n: number of quadrature nodes
       ! nodes: Gauss-Hermite nodes
       ! weights: Gauss-Hermite weights

       implicit none

       integer, intent(in) :: n
       real*8, dimension(n), intent(out) :: nodes,weights

       integer :: i,info
       real*8 :: pi
       real*8, dimension(n) :: d,e
       real*8, dimension(n,n) :: z
       real*8, dimension(max(1,2*n-2)) :: work

       pi = acos(-1.d0)

       ! Jacobi matrix
       d(:) = 0.d0
       e(:) = 0.d0

       do i = 1,n-1
          e(i) = sqrt(dfloat(i)/2.d0)
       end do

       ! Diagonalize the Jacobi matrix
       call dstev('V',n,d,e,z,n,work,info)

       if (info.ne.0) then
          write(*,*) 'Error in Gauss-Hermite quadrature:',info
          stop
       end if

       ! Eigenvalues are the nodes
       nodes(:) = d(:)

       ! Weights from the first eigenvector components
       weights(:) = sqrt(pi)*z(1,:)**2

       end subroutine

      end module 
