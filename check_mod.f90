!*********************************************************************!
! Module containing checking subroutines                              !
!*********************************************************************!

      module check_module

      use constants
      use parameters_module
      use matrix_module 
      use potential_module
      use basisset_module
      use integrals_module
      use effectivepot_module
      use normalization_module
      use kinetic_module
      use BOT_module
      use observable_module
      use inversion_module

      implicit none

      contains

!.....Check Diagonalization.............................................

      subroutine check_diagonalization(nd)
      ! Checks diagonalization

       integer :: i,j,nd
       real*8 :: harvest
       real*8, dimension(nd,nd) :: LambdaMat,Tmat,RndMat,RecMat,Amat

       do i = 1,nd
          call RANDOM_NUMBER(harvest)
          RndMat(i,i) = harvest
          do j = i+1,nd
             call RANDOM_NUMBER(harvest)
             RndMat(i,j) = harvest
             RndMat(j,i) = RndMat(i,j)
          end do
       end do

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_DIAGONALIZATION"
       write(*,*) "Starting matrix"
     
       do i = 1,nd
          write(*,*) RndMat(i,:)
       end do

       Amat = RndMat 
 
       call diagonalization(nd,Amat,LambdaMat,Tmat)

       write(*,*) "Diagonal matrix"
     
       do i = 1,nd
          write(*,*) LambdaMat(i,:)
       end do
 
       RecMat = matmul(LambdaMat,transpose(Tmat))
       RecMat = matmul(Tmat,RecMat)

       write(*,*) "Recovered matrix"

       do i = 1,nd
          write(*,*) RecMat(i,:)
       end do

       write(*,*) "Error matrix"

       do i = 1,nd
          write(*,*) RecMat(i,:)-RndMat(i,:)
       end do

      end subroutine

!.....Check Momenta.....................................................

      subroutine check_momenta(nd)
      ! Checks momenta

      ! nd: dimensions of the matrix
       integer :: i,nd
       real*8, dimension(nd,nd) :: DiagMat
       real*8, dimension(maxorder,nd) :: OutMat

       DiagMat(:,:) = 0.d0

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_MOMENTA"
       write(*,*) "Diagonal Matrix"
       do i = 1,nd
          DiagMat(i,i) = 5.d0*i
          write(*,*) DiagMat(i,:)
       end do

       OutMat = momenta(nd,DiagMat)

       write(*,*) "Matrix of the Momenta"

       do i = 1,maxorder
          write(*,*) Outmat(i,:)
       end do

      end subroutine

!.....Check extractA....................................................

      subroutine check_Amat(nd)
      ! Checks matrix extraction

      ! nd : dimension of the matrix
       integer :: i,j,nd
       real*8 :: harvest
       real*8, dimension(nd+1,nd+1) :: RndMat

       real*8 :: a
       real*8, dimension(nd) :: avec 
       real*8, dimension(nd,nd) :: Amat

       do i = 1,nd+1
          call RANDOM_NUMBER(harvest)
          RndMat(i,i) = harvest
          do j = i+1,nd+1
             call RANDOM_NUMBER(harvest)
             RndMat(i,j) = harvest
             RndMat(j,i) = RndMat(i,j)
          end do
       end do

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_AMAT"
       write(*,*) "Starting matrix"
     
       do i = 1,nd+1
          write(*,*) RndMat(i,:)
       end do

       call extractA(nd,RndMat,Amat,avec,a)

       write(*,*) "A matrix"

       do i = 1,nd
          write(*,*) Amat(i,:)
       end do

       write(*,*) "a vector"
       
       write(*,*) avec(:)

       write(*,*) "a: ", a

      end subroutine

!.....Check Vmat........................................................

      subroutine check_vmat()
      ! Checks matrix potential
      
       integer :: i

       write(*,*) "# HELLO I'M CHECK_VMAT"
       write(*,*) "Potential matrix"
       do i = 1,nv
         write(*,*) Vmat(i,:)
       end do

      end subroutine  

!.....Check HermMat.....................................................

      subroutine check_hermmat()
      ! Checks Hermite matrix
      
       integer :: i,j,k,l
       real*8 :: H
       real*8,dimension(nh,nh) :: Hmat

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_HERMMAT"
       write(*,*) "Hermite Coefficients matrix"
       do i = 1,nh
         write(*,*) Mherm(i,:)
       end do
       
       write(*,*) "------------------------------"
       write(*,*) "The values of some polynomials"
       write(*,*) "------------------------------"
       do i = 1,3
         do j = 1,3
           do l = 1,nh
             H = herm_pol(l,dfloat(i),dfloat(j),3.d0)
             write(*,*) "npol: ",l,"x: ",i,"q: ",j,"H: ",H
           end do 
         end do
       end do

       write(*,*) "------------------------------"
       write(*,*) "The values of Hmat"
       write(*,*) "------------------------------"

       do i = 1,3
         do j =1,3
           write(*,*) "x: ",i,"q: ",j
           Hmat = fun_Hmat(dfloat(i),dfloat(j),3.d0)
           do k = 1,nh
             write(*,*) Hmat(k,:)
           end do
         end do
       end do

       write(*,*) "------------------------------"
       write(*,*) "The values of Hmat Shifted"
       write(*,*) "------------------------------"

       do i = 1,3
         do j =1,3
           write(*,*) "x: ",1.d0,"qi: ",i,"qj: ",j
           Hmat = fun_HmatShift(1.d0,dfloat(i),dfloat(j),3.d0,4.d0)
           do k = 1,nh
             write(*,*) Hmat(k,:)
           end do
         end do
       end do

      end subroutine  

!.....Check Y0..........................................................

      subroutine check_Y0(nd)
      ! Checks Y0 integral

      ! nd: dimensions of the matrix
       integer :: i,nd
       real*8 :: Y0
       real*8, dimension(nd,nd) :: DiagMat

       DiagMat(:,:) = 0.d0

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_Y0"
       write(*,*) "------------------------------"
       write(*,*) "Diagonal Matrix"
       do i = 1,nd
          DiagMat(i,i) = 5.d0*i
          write(*,*) DiagMat(i,:)
       end do

       Y0 = int_Y0(nd,DiagMat)

       write(*,*) "------------------------------"
       write(*,*) "Y0: ", Y0

      end subroutine

!.....Check XnMat.......................................................

      subroutine check_XnMat(nd)
      ! Checks :math:`\langle x^n \rangle`
      !nd: dimensions of the bath matrix
       integer, intent(in) :: nd

       integer :: i,j
       real*8 :: a,q,aLa
       real*8, dimension(nd) :: avec,vec1
       real*8, dimension(nd,nd) :: Amat,LambdaMat,invLambda,Tmat
       real*8, dimension(nd+1,nd+1) :: Bmat
       real*8, dimension(nh,nh) :: XnMat,Xinv

       !Bmat(:,:) = 0.1d0
       !Bmat(1,:) = 0.5d0
       !Bmat(:,1) = 0.5d0
       !Bmat(1,1) = 1.d0
       Bmat(:,:) = 0.d0
       Bmat(1,1) = 3.d0/5.d0 
       Bmat(1,2) = 1.d0
       Bmat(2,1) = 1.d0
       Bmat(2,2) = 7.d0

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_XNMAT"
       write(*,*) "B matrix"
     
       do i = 1,nd+1
          write(*,*) Bmat(i,:)
       end do

       call extractA(nd,Bmat,Amat,avec,a)

       write(*,*) "------------------------------"
       write(*,*) "A matrix"

       do i = 1,nd
          write(*,*) Amat(i,:)
       end do

       write(*,*) "------------------------------"
       write(*,*) "a vector"
       
       write(*,*) avec(:)

       write(*,*) "------------------------------"
       write(*,*) "a: ", a

       call diagonalization(nd,Amat,LambdaMat,Tmat)
        
       invLambda(:,:) = 0.d0

       do i = 1,nd
         invLambda(i,i) = 1.d0/LambdaMat(i,i)
       end do

       vec1=matmul(invLambda,avec)

       aLa=dot_product(avec,vec1)

       write(*,*) "------------------------------"
       write(*,*) "aLa: ", aLa

       do i = 1,1!4
         q = 0.d0!dfloat(i)/2.d0
         write(*,*) "------------------------------"
         write(*,*) "q: ", q
         XnMat = int_XnMat(nd,0,a,avec,Amat,q)
         !do j = 1,nh
         !  write(*,*) XnMat(j,:)
         !end do
       end do

       XnMat(:,:) = XnMat(:,:)/XnMat(1,1)

       Xinv = invgen_real(nh,XnMat)

       write(*,*) "------------------------------"
       write(*,*) "S(1,1)"
       write(*,*) XnMat(1,1)
       write(*,*) "S(11,11)   ", "S(11,18)   ", "S(18,18)"
       !write(*,*) XnMat(11,11), XnMat(11,18), XnMat(18,18)
       write(*,*) "S(12,12)   ", "S(12,18)   ", "S(18,18)"
       !write(*,*) XnMat(12,12), XnMat(12,18), XnMat(18,18)
       write(*,*) "First column of XnMat^{-1}"
       write(*,*) Xinv(:,1)
       write(*,*) "Last column of XnMat^{-1}"
       write(*,*) Xinv(:,nh)

       XnMat(:,:) = matmul(Xinv,XnMat)

       write(*,*) "------------------------------"
       write(*,*) "S^{-1}S(1,1)"
       write(*,*) XnMat(1,1)
       write(*,*) "S^{-1}S(11,11) ", "S^{-1}S(11,18) ", "S^{-1}S(18,18)"
       !write(*,*) XnMat(11,11), XnMat(11,18), XnMat(18,18)
       write(*,*) "S^{-1}S(12,12) ", "S^{-1}S(12,18) ", "S^{-1}S(18,18)"
       !write(*,*) XnMat(12,12), XnMat(12,18), XnMat(18,18)
       write(*,*) "First column of S^{-1}S"
       write(*,*) XnMat(:,1)
       write(*,*) "Last column of S^{-1}S"
       write(*,*) XnMat(:,nh)

      end subroutine

!.....Check V0..........................................................

      subroutine check_V0(nd,cvec)
      ! Checks :math:`V_0`

      ! nd: dimensions of the bath 
      ! cvec: vector of the coefficients
       integer, intent(in) :: nd
       complex*16, dimension(nh),intent(in) :: cvec

       integer :: i,j
       real*8 :: Nsq
       real*8, dimension(nd+1) :: qtot, V1
       real*8, dimension(nd+1,nd+1) :: Bmat,V2
       real*8 :: harvest
       real*8, dimension(nh,nh) :: V0
       real*8 :: a,Y0
       real*8, dimension(nd) :: avec
       real*8, dimension(nd,nd) :: Amat,Tmat,LambdaMat
       real*8, dimension(nh,nh) :: X4,X3,X2,X1,X0

       do i = 1,nd+1
          Bmat(i,i) = i
          do j = i+1,nd+1
             Bmat(i,j) = j/20.d0 !Gershgoring circle theorem
             Bmat(j,i) = Bmat(i,j)
          end do
       end do

       qtot(1) = 1.d0
       qtot(2) = 2.d0
       qtot(3:nd+1) = 10000.d0 !This way I know if something is wrong


       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_V0"
       write(*,*) "B matrix"
     
       do i = 1,nd+1
       
          write(*,*) Bmat(i,:)
       end do
       call extractA(nd,Bmat,Amat,avec,a)
       call diagonalization(nd,Amat,LambdaMat,Tmat)

       ! Integrals
       Y0=int_Y0(nd,LambdaMat)
       X4=int_XnMat(nd,4,a,avec,Amat,qtot(1))
       X3=int_XnMat(nd,3,a,avec,Amat,qtot(1))
       X2=int_XnMat(nd,2,a,avec,Amat,qtot(1))
       X1=int_XnMat(nd,1,a,avec,Amat,qtot(1))
       X0=int_XnMat(nd,0,a,avec,Amat,qtot(1))

       write(*,*) "------------------------------"
       Nsq = fun_Nsq(nd+1,Bmat)
       write(*,*) "N squared: ", Nsq

       write(*,*) "------------------------------"
       V0 = fun_V0(nd,qtot,cvec,Bmat,Y0,X4,X3,X2,X1,X0)
       write(*,*) "V0(1,1) ", V0(1,1)
       
       write(*,*) "------------------------------"
       V1 = fun_V1(nd,qtot,cvec,Bmat,Y0,X3,X2,X1,X0)
       write(*,*) "V1: "
       write(*,*) V1

       write(*,*) "------------------------------"
       V2 = fun_V2(nd,qtot,cvec,Bmat,Y0,X2,X1,X0)
       write(*,*) "V2: "
       do i = 1,nd+1
         write(*,*) V2(i,:)
       end do

      end subroutine

!.....Check Normalization...............................................

      subroutine check_norm(nd,cvec)
      ! Checks normalization

      ! nd: bath dimensions
      ! cvec: vector of the coefficients
       integer :: nd
       complex*16, dimension(nh),intent(in) :: cvec

       integer :: i,j
       real*8 :: Nout
       real*8, dimension(nd+1,nd+1) :: Bmat
       real*8, dimension(nh,nh) :: S00M

       do i = 1,nd+1
          Bmat(i,i) = i
          do j = i+1,nd+1
             Bmat(i,j) = j/20.d0 !Gershgoring circle theorem
             Bmat(j,i) = Bmat(i,j)
          end do
       end do

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_NORM"
       write(*,*) "B matrix"
     
       do i = 1,nd+1
          write(*,*) Bmat(i,:)
       end do

       write(*,*) "------------------------------"
  
       do i = 1,10
         call normalization(nd,dfloat(i),cvec,Bmat,S00M,Nout)

         write(*,*) "Norm at q = ", dfloat(i)
         write(*,*) Nout
       end do

      end subroutine

!.....Check shifted overlap.............................................

      subroutine check_shiftedoverlap(nd)
      ! Check shifted overlap

      ! nd: dimension of y
       integer, intent(in) :: nd

       integer :: i,j
       real*8 :: Nsq,NiNj,x,a
       real*8,dimension(nd+1) :: qi,qj,ppi,pj 
       real*8,dimension(nd) :: avec 
       real*8,dimension(nd,nd) :: Amat 
       complex*16,dimension(nd+1,nd+1) :: Bimat,Bjmat
       complex*16,dimension(nh,nh) :: TauMat,invTauMat,XnMat

       complex*16 :: Sb

       do i = 1,nd+1
          Bimat(i,i) = i+iu*i
          do j = i+1,nd+1
             Bimat(i,j) = (j+iu*j)/20.d0 !Gershgoring circle theorem
             Bimat(j,i) = Bimat(i,j)
          end do
       end do

       do i = 1,nd+1
          Bjmat(i,i) = (i+2)*(1+iu)
          do j = i+1,nd+1
             Bjmat(i,j) = (j+iu*j)/5.d0 !Gershgoring circle theorem
             Bjmat(j,i) = Bjmat(i,j)
          end do
       end do

      ! Bimat(1,1) = 3.d0/5.d0 
      ! Bimat(1,2) = 1.d0
      ! Bimat(2,1) = 1.d0
      ! Bimat(2,2) = 7.d0

      ! Bjmat(1,1) = 3.d0/5.d0 
      ! Bjmat(1,2) = 1.d0
      ! Bjmat(2,1) = 1.d0
      ! Bjmat(2,2) = 700.d0/107.d0 -7.d0
      Bjmat(:,:) = Bimat(:,:) +1.d0/100.d0 +iu/100.d0

       write(*,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
       write(*,*) "# HELLO I'M CHECK_SHIFTEDOVERLAP"
       write(*,*) "B0 matrix"
     
       do i = 1,nd+1
          write(*,*) Bimat(i,:)
       end do

       write(*,*) "Bt matrix"
     
       do i = 1,nd+1
          write(*,*) Bjmat(i,:)
       end do

       write(*,*) "------------------------------"

       Nsq = fun_Nsq(nd+1,real(Bimat))
       NiNj = fun_NiNj(nd+1,real(Bimat),real(Bimat))
       write(*,*) "Nsq: ",Nsq,"NiNj: ",NiNj
       NiNj = fun_NiNj(nd+1,real(Bimat),real(Bjmat))
       write(*,*) "Nsq: ",Nsq,"NiNj: ",NiNj

       qj(:) = 1.5d0
       pj(:) = 2.d0
       qi(:) = 1.7d0
       ppi(:) = 1.5d0

       qj(1) = 1.d0
       qi(1) = 0.7d0 
 
       qj(:) = qi(:) + 1.d0/100.d0
       pj(:) = ppi(:) + 1.d0/100.d0

       write(*,*) "------------------------------"
       write(*,*) "q0:"
       write(*,*) qi
       write(*,*) "p0:"
       write(*,*) ppi
       write(*,*) "qt:"
       write(*,*) qj
       write(*,*) "pt:"
       write(*,*) pj

       !qj(:) = 0.d0
       !qi(:) = 0.d0
       !pj(:) = 0.d0
       !ppi(:) = 0.d0

       write(*,*) "------------------------------"
       x = 1.d0
       write(*,*) "x: ", x
       Sb = fun_Sb(nd,x,qi,qi,ppi,ppi,Bimat,Bimat)
       write(*,*) "Sb 00: ", Sb
       Sb = fun_Sb(nd,x,qi,qj,ppi,pj,Bimat,Bjmat)
       write(*,*) "Sb 0t: ", Sb
       x = 0.d0
       write(*,*) "x: ", x
       Sb = fun_Sb(nd,x,qi,qi,ppi,ppi,Bimat,Bimat)
       write(*,*) "Sb 00: ", Sb
       Sb = fun_Sb(nd,x,qi,qj,ppi,pj,Bimat,Bjmat)
       write(*,*) "Sb 0t: ", Sb

       write(*,*) "------------------------------"

       TauMat = int_TauMat(nd,qi,qi,ppi,ppi,Bimat,Bimat)
       TauMat = TauMat(:,:)/TauMat(1,1)
       !call extractA(nd,real(Bimat),Amat,avec,a)
       !XnMat = int_XnMat(nd,0,a,avec,Amat,qi(1))
       !XnMat = XnMat(:,:)/XnMat(1,1)
 
       write(*,*) "S00M: "
       !do i = 1, nh
       !  write(*,*) real(TauMat(i,:)) 
       !end do

       invTauMat = invgen(nh,TauMat)
       !invTauMat(:,:) = invTauMat(:,:)/invTauMat(1,1)

       TauMat = int_TauMat(nd,qi,qj,ppi,pj,Bimat,Bjmat)
       TauMat = TauMat(:,:)/TauMat(1,1)

       !write(*,*) "S0tM: "
       !do i = 1, nh
       !  write(*,*) TauMat(i,:) 
       !end do

       TauMat = matmul(invTauMat,TauMat)

       write(*,*) "First column of S^{-1}S0t"
       write(*,*) TauMat(:,1)
       write(*,*) "Last column of S^{-1}S0t"
       write(*,*) TauMat(:,nh)
        
    

      end subroutine

!.....Check SG maple....................................................
!.....maple file: TGWP-K-and-S-numeric_GB.mw............................
      subroutine check_KSnum(nd)
      ! Checks kinetic energy

      ! nd: dimension of y
       integer, intent(in) :: nd

       integer :: i,j
       real*8 :: q,p,H,fact1,fact2,norm,normdev,pre,Nout
       real*8, dimension(nd) :: qvec,pvec
       real*8, dimension(nd+1) :: qtot,ptot,dq,dp,qi,ppi
       complex*16, dimension(nd+1) :: cvec
       complex*16, dimension(nd+1,nd+1) :: Bmat,Bimat
       real*8 :: a,Y0
       real*8, dimension(nd) :: avec
       real*8, dimension(nd,nd) :: Amat,Tmat,LambdaMat
       real*8, dimension(nh,nh) :: X4,X3,X2,X1,X0,S00M

       complex*16, dimension(nh,nh) :: Hmat,Kmat,Tau
 
       do i = 1,nd+1
          qtot(i) = i*dsqrt(2.d0)/3.d0
          ptot(i) = i*dsqrt(3.d0)/7.d0
          Bmat(i,i) = (i+i)*(1+i/100.d0) + iu*(i+i)*(1+i/40.d0)/10.d0
          do j= i+1,nd+1
            Bmat(i,j) = (i+j)/40.d0 + iu*(i+j)/30.d0
            Bmat(j,i) = Bmat(i,j)
          end do   
       end do

       q = qtot(1)
       p = ptot(1)
       qvec = qtot(2:nd+1)
       pvec = ptot(2:nd+1)

       write(*,*) "qtot: ", qtot
       write(*,*) "ptot: ", ptot
       write(*,*) "Bmat: "
       do i = 1,nd+1
         write(*,*) Bmat(i,:)
       end do
       call extractA(nd,real(Bmat),Amat,avec,a)
       call diagonalization(nd,Amat,LambdaMat,Tmat)

       ! Integrals
       Y0=int_Y0(nd,LambdaMat)
       X4=int_XnMat(nd,4,a,avec,Amat,qtot(1))
       X3=int_XnMat(nd,3,a,avec,Amat,qtot(1))
       X2=int_XnMat(nd,2,a,avec,Amat,qtot(1))
       X1=int_XnMat(nd,1,a,avec,Amat,qtot(1))
       X0=int_XnMat(nd,0,a,avec,Amat,qtot(1))


       write(*,*) "Hermite pol. in x=1"
       do i = 1,nh
         H = herm_pol(i,1.d0,q,real(Bmat(1,1)))
         write(*,*) H
       end do

       write(*,*) "------------------------------"
       write(*,*) "The values of Hmat in x=1"
       write(*,*) "------------------------------"

       Hmat = fun_Hmat(1.d0,q,real(Bmat(1,1)))
       do i = 1,nh
         write(*,*) Hmat(i,:)
       end do

       write(*,*) "------------------------------"
       write(*,*) "The values of H derv in x=1"
       write(*,*) "------------------------------"

       write(*,*) "SECOND DERIVATIVE of H4"

       fact1 = factorial(4) ! H4
       fact2 = factorial(2) ! H2
       norm = 1/dsqrt(fact1*2**4) ! H4
       normdev = 1/dsqrt(fact2*2**2) ! H2
       pre = real(Bmat(1,1))*norm/normdev
       H = herm_pol(5-2,1.d0,q,real(Bmat(1,1)))
       write(*,*) "No function (H and pre)"
       write(*,*) 4.d0*(5-1)*(5-2)*H*pre, pre
       write(*,*) "Function (H and pre)"
       pre = der_pre(5,2,real(Bmat(1,1)))
       write(*,*) 4.d0*(5-1)*(5-2)*H*pre, pre

       write(*,*) "FIRST DERIVATIVE of H2"

       fact1 = factorial(2) ! H2
       fact2 = factorial(1) ! H1
       norm = 1/dsqrt(fact1*2**2) ! H2
       normdev = 1/dsqrt(fact2*2**1) ! H1
       pre = dsqrt(real(Bmat(1,1)))*norm/normdev
       H = herm_pol(3-1,1.d0,q,real(Bmat(1,1)))
       write(*,*) "No function (H and pre)"
       write(*,*) 2.d0*(3-1)*H*pre,pre
       write(*,*) "Function (H and pre):"
       pre = der_pre(3,1,real(Bmat(1,1)))
       write(*,*) 2.d0*(3-1)*H*pre,pre
      
       Kmat = kin_energy(nd,q,p,qvec,pvec,Bmat,Y0,X2,X1,X0)

       write(*,*) "qtot: ", qtot
       write(*,*) "ptot: ", ptot
       write(*,*) "Bmat: "
       do i = 1,nd+1
         write(*,*) Bmat(i,:)
       end do
       write(*,*) "Kmat: "
       do i = 1,nd+1
         write(*,*) Kmat(i,:)
       end do

       dq = [0.01,0.02,0.03]
       dp = [0.04,0.05,0.06]

       qi = qtot + dq
       ppi = ptot + dp

       write(*,*) dq
       write(*,*) dp
       write(*,*) sin(0.1)
       write(*,*) qi 
       write(*,*) ppi

       Bimat(:,:) = Bmat(:,:)*sin(0.1)

       write(*,*) "Bimat: "
       do i = 1,nd+1
         write(*,*) Bimat(i,:)
       end do

       Tau=int_TauMat(nd,qi,qtot,ppi,ptot,Bimat,Bmat) 

       write(*,*) "Tau: "
       do i = 1,nd+1
         write(*,*) Tau(i,:)
       end do
       
       cvec(:) = complex(1.d0,0.d0)
       
       call normalization(nd,q,cvec,real(Bmat),S00M,Nout)

      end subroutine  

!.....Coherent dynamics calculator......................................

      subroutine coherent_calc(nd,trj,q0,p0,masses,c0,Bcmplx)
      ! Computes the dynamics of a coherent state

      ! nd: bath dimension
      ! trj : trajectory parameters (first step, last step, nstep)
      ! q0 : initial gaussian center (x&y)
      ! p0 : initial gaussian momentum (x&y)
      ! masses : vector of the masses
      ! c0 : initial coefficients 
      ! Bcmplx : initial gaussian width matrix, real & imaginary
      integer, intent(in) :: nd
      integer*8, dimension(3), intent(in) :: trj
      real*8, dimension(nd+1), intent(in) :: q0,p0,masses
      complex*16,dimension(nh), intent(in) :: c0 
      complex*16,dimension(nd+1,nd+1), intent(in) :: Bcmplx 
      
      integer*8 :: i,j,first,last,nstep,k
      real*8 :: h,time,N,E,q,p,E0,Nsq
      real*8,dimension(nh) :: csq 
      real*8,dimension(nd) :: qvec,pvec 
      real*8,dimension(nd+1) :: qtot,ptot,w,phase,phase_c,phase_0 
      real*8,dimension(4) :: hvec = [0.5d0,0.5d0,1.d0,0.d0]
      complex*16,dimension(nd+1,nd+1) :: Bcoh,Bt,num,den
      
      complex*16,dimension(nh) :: cvec,cj,ctemp

      real*8,dimension(nd+1,4) :: kq,kp
      complex*16,dimension(nd+1,nd+1,4) :: kb

      real*8 :: energy,gbot,x,y,rx,ry
      real*8, dimension(nd) :: avec
      real*8, dimension(nd,nd) :: Amat,LambdaMat,Tmat
      real*8, dimension(nd+1,nd+1) :: Bmat
      real*8, dimension(nh,nh) :: S00M,invS,X0Mat

      complex*16 :: img,psi,totcorr
      complex*16, dimension(nd+1) :: A,B,C,correlation

      open(unit=777,file='coherent.dat',status='unknown')
      open(unit=778,file='final_coh_wfn.dat',status='unknown')
      open(unit=888,file='energy_BOT.dat',status='old')

      read(888,*)
      read(888,*)
      read(888,*)
      read(888,*)
      read(888,*)
      read(888,*)

      ! trajectory parameters
      first = trj(1)
      last = trj(2)
      nstep = trj(3)

      ! Separate x & y
      q = q0(1)
      qvec = q0(2:nd+1)
      p = p0(1)
      pvec = p0(2:nd+1)

      h = dfloat(last-first)/dfloat(nstep)

      Bcoh(:,:) =0.d0
      do i = 1,nd+1
         Bcoh(i,i) = dsqrt(masses(i))
      end do

      w(:) = dsqrt(1.d0/masses(:))

      write(777,*) '#Time ','q(1) ','B(1,1) ','|C(t)|^2 ','phase'
      write(778,*) '#x ','y ', 'Re(Psi) ','Im(Psi) '

      read(888,*) energy

      write(*,*) "I AM COHERENT"
 
     ! write(*,*) energy, 0.5d0*(w(1) + w(2))

      qtot(:) = q0(:)
      ptot(:) = p0(:)
      do i=1,nd+1
      phase_0(i)=0.5d0*(ptot(i)*qtot(i)-p0(i)*q0(i))+&
               &0.5d0*iu*log((iu*Bcmplx(i,i)*dsin(w(i)*time)+&
               &Bcoh(i,i)*dcos(w(i)*time))/Bcoh(i,i))
      end do

      !write(*,*) phase_0

      num(:,:) = 0.d0
      den(:,:) = 0.d0
      do j = 1,nstep
         time = j*h
         read(888,*) energy
         do i = 1,nd+1
           qtot(i)=q0(i)*dcos(w(i)*time)&
                   &+p0(i)*dsin(w(i)*time)/(masses(i)*w(i))
           ptot(i)=p0(i)*dcos(w(i)*time)&
                   &-masses(i)*w(i)*q0(i)*dsin(w(i)*time)
           num(i,i)=Bcmplx(i,i)*dcos(w(i)*time)+&
                    &iu*Bcoh(i,i)*dsin(w(i)*time)
           den(i,i)=iu*Bcmplx(i,i)*dsin(w(i)*time)+&
                    &Bcoh(i,i)*dcos(w(i)*time)
           phase(i)=0.5d0*(ptot(i)*qtot(i)-p0(i)*q0(i))+&
                    &0.5d0*iu*log((iu*Bcmplx(i,i)*dsin(w(i)*time)+&
                    &Bcoh(i,i)*dcos(w(i)*time))/Bcoh(i,i))
           phase_c(i)=0.5d0*(ptot(i)*qtot(i)-p0(i)*q0(i))-&
                    &0.5d0*w(i)*time
           Bt(i,i) = Bcoh(i,i)*num(i,i)/den(i,i)
           A(i) = (conjg(Bt(i,i)) + Bcmplx(i,i))/2.d0
           B(i)=Bcmplx(i,i)*q0(i)-iu*ptot(i)+iu*p0(i)+&
                &conjg(Bt(i,i))*qtot(i)
           C(i)=-iu*phase(i)+iu*phase_0(i)-iu*p0(i)*q0(i)&
           !C(i)=-iu*p0(i)*q0(i)&
                &+iu*ptot(i)*qtot(i)-(Bcmplx(i,i)*q0(i)*q0(i))/2.d0&
                &-(conjg(Bt(i,i))*qtot(i)*qtot(i))/2.d0
         correlation(i)=zsqrt(pi/A(i))*zexp(B(i)*B(i)/(4.d0*A(i))+C(i))&
                        &*(real(Bt(i,i))*real(Bcmplx(i,i))/pi**2)**0.25d0
         ! Check if A(i) is const with q0=p0=0
         !correlation(i)=zsqrt(pi/A(i))!*zexp(B(i)*B(i)/(4.d0*A(i))+C(i))&
                        !&*(real(Bt(i,i))*real(Bcmplx(i,i))/pi**2)**0.25d0
         ! Check if B(i) is const with q0=p0=0
         !correlation(i)=zexp(B(i)*B(i)/(4.d0*A(i)))!+C(i))&
         ! Check if C(i) is const with q0=p0=0
         !correlation(i)=zexp(C(i))
         end do
         gbot = -energy*time!&
      !       &+0.5d0*dot_product(ptot,qtot)-0.5d0*dot_product(p0,q0)
         totcorr =correlation(1)*correlation(2)
      !write(777,*) time,qtot,ptot,real(Bt(1,1)),real(Bt(2,2)),&
      !             phase(1) + phase(2),&!gbot,phase_c(1)+phase_c(2),&
                   !-0.5d0*(w(1)+w(2))*time,real(totcorr),aimag(totcorr)
      !             real(totcorr*conjg(totcorr))
      write(777,*) time,qtot(1),real(Bt(1,1)),&
                   real(totcorr*conjg(totcorr)),&
                   phase(1) + phase(2)!gbot,phase_c(1)+phase_c(2),&
                   !-0.5d0*(w(1)+w(2))*time,real(totcorr),aimag(totcorr)

      end do

      
      x = -5.d0
      y = -5.d0
      do i = 1,100
         x = x+0.1d0
         y = y+0.1d0
         rx = x - qtot(1)
         ry = y - qtot(2)
         img = iu*(ptot(1)*rx+ptot(2)*ry+phase(1)+phase(2))
         psi = zexp(-0.5d0*Bt(1,1)*rx*rx-0.5d0*Bt(2,2)*ry*ry+img)
         write(778,*) x,y,real(psi),aimag(psi)
      end do

      close(777)
      close(888)
      close(778)

      end subroutine

!.....Check projection scheme...........................................

      subroutine check_projection(nv,qeq,peq,ceq,Bcmplx)
      ! Checks projection
       integer, intent(in) :: nv 
       real*8,dimension(nv+1) :: qeq !inital centers vector
       real*8,dimension(nv+1) :: peq !initial momenta vector
       complex*16,dimension(nh) :: ceq !initial coefficient vector
       complex*16,dimension(nv+1,nv+1),intent(in) :: Bcmplx !initial width matrix

       integer :: i,j,uuunit
       real*8 :: increment
       real*8,dimension(nv+1) :: q0 !equilibrium centers vector
       real*8,dimension(nv+1) :: p0 !equilibrium momenta vector
       complex*16,dimension(nh) :: c0 !equilibrium coefficient vector
       complex*16,dimension(nh) :: cref !reference coefficient vector

       cref(:) = ceq(:)
  
       increment = 0.05d0

       call plot_wfn(nv,qeq,peq,ceq,Bcmplx,1.d0)
 
       open(unit=2000,file="mae_BOT.dat",status='unknown')
       open(unit=2001,file="mae_BOT_fb.dat",status='unknown')
       open(unit=2002,file="mae_BOT_fbs.dat",status='unknown')
 
       do j = 1,10
         q0(:) = qeq(:) + j*increment
         p0(:) = peq(:) + j*increment
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT Coefficients forward:"
         c0 = c_update(nv,qeq,peq,q0,p0,ceq,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) c0(i) 
         end do
         write(uuunit,*) "#BOT forward", j*increment
         call plot_wfn(nv,q0,p0,c0,Bcmplx,1.d0)
         uuunit=uuunit+1
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT fb Coefficients forward:"
         c0 = c_update_fb(nv,qeq,peq,q0,p0,ceq,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) c0(i) 
         end do
         write(uuunit,*) "#BOT fb forward", j*increment
         call plot_wfn(nv,q0,p0,c0,Bcmplx,1.d0)
         uuunit=uuunit+1
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT fbs Coefficients forward:"
         c0 = c_update_fbs(nv,qeq,peq,q0,p0,ceq,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) c0(i) 
         end do
         write(uuunit,*) "#BOT fbs forward", j*increment
         call plot_wfn(nv,q0,p0,c0,Bcmplx,1.d0)
         uuunit=uuunit+1
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT Coefficients backward:"
         ceq = c_update(nv,q0,p0,qeq,peq,c0,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) ceq(i) 
         end do
         !write(*,*) "Increment MAE"
         write(uuunit,*) "#BOT backward", j*increment
         write(2000,*) j*increment, abs(sum(cref-ceq))/dfloat(nh)
         call plot_wfn(nv,qeq,peq,ceq,Bcmplx,1.d0)
         uuunit=uuunit+1
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT fb Coefficients backward:"
         ceq = c_update_fb(nv,q0,p0,qeq,peq,c0,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) ceq(i) 
         end do
         !write(*,*) "Increment MAE"
         write(uuunit,*) "#BOT fb backward", j*increment
         write(2001,*) j*increment, abs(sum(cref-ceq))/dfloat(nh)
         call plot_wfn(nv,qeq,peq,ceq,Bcmplx,1.d0)
         uuunit=uuunit+1
         write(*,*) "+------------------------------------------------+"
         write(*,*) "BOT fbs Coefficients backward:"
         ceq = c_update_fbs(nv,q0,p0,qeq,peq,c0,Bcmplx,Bcmplx) 
         do i = 1,nh
           write(*,*) ceq(i) 
         end do
         !write(*,*) "Increment MAE"
         write(uuunit,*) "#BOT fbs backward", j*increment
         write(2002,*) j*increment, abs(sum(cref-ceq))/dfloat(nh)
         call plot_wfn(nv,qeq,peq,ceq,Bcmplx,1.d0)
         uuunit=uuunit+1
       end do
       close(2000)
       close(2001)
       close(2002)
      end subroutine

!......Check Gauss-Hermite quadrature.................................

       subroutine check_gauss_hermite()
       ! Checks Gauss-Hermite nodes, weights and moments

       integer, parameter :: n = 3
       integer :: i
       real*8 :: pi,tol
       real*8 :: m0,m2,m4
       real*8 :: err_nodes,err_weights
       real*8, dimension(n) :: nodes,weights
       real*8, dimension(n) :: exact_nodes,exact_weights

       pi = acos(-1.d0)
       tol = 1.d-12

       ! Analytical nodes and weights
       exact_nodes = (/ -sqrt(1.5d0),0.d0,sqrt(1.5d0) /)
       exact_weights = sqrt(pi)*(/ 1.d0/6.d0, &
                                  2.d0/3.d0, &
                                  1.d0/6.d0 /)

       ! Compute Gauss-Hermite quadrature
       call gauss_hermite(n,nodes,weights)

       ! Compare nodes and weights
       write(*,*) "Gauss-Hermite quadrature: N = ",n
       write(*,*)
       write(*,*) "Nodes:"
       do i = 1,n
          write(*,'(I4,3ES22.12)') i,nodes(i), &
                                  exact_nodes(i), &
                                  nodes(i)-exact_nodes(i)
       end do

       write(*,*)
       write(*,*) "Weights:"
       do i = 1,n
          write(*,'(I4,3ES22.12)') i,weights(i), &
                                  exact_weights(i), &
                                  weights(i)-exact_weights(i)
       end do

       ! Maximum errors
       err_nodes = maxval(abs(nodes-exact_nodes))
       err_weights = maxval(abs(weights-exact_weights))

       ! Gaussian moments
       m0 = sum(weights)
       m2 = sum(weights*nodes**2)
       m4 = sum(weights*nodes**4)

       write(*,*)
       write(*,*) "Gaussian moments:"
       write(*,'(A,2ES22.12)') " M0: ",m0,sqrt(pi)
       write(*,'(A,2ES22.12)') " M2: ",m2,sqrt(pi)/2.d0
       write(*,'(A,2ES22.12)') " M4: ",m4,3.d0*sqrt(pi)/4.d0

       write(*,*)
       write(*,*) "Maximum node error:   ",err_nodes
       write(*,*) "Maximum weight error: ",err_weights

       ! Final check
       if (err_nodes.gt.tol.or.err_weights.gt.tol.or. &
           abs(m0-sqrt(pi)).gt.tol.or. &
           abs(m2-sqrt(pi)/2.d0).gt.tol.or. &
           abs(m4-3.d0*sqrt(pi)/4.d0).gt.tol) then

          write(*,*) "Gauss-Hermite quadrature: FAILED"
          stop 1

       else

          write(*,*) "Gauss-Hermite quadrature: PASSED"

       end if

       end subroutine

!......Check Gauss-Hermite integrals.................................

       subroutine check_XnMat_GH()
       ! Compares Cavalieri-Simpson and Gauss-Hermite integrals
       ! for three different Gaussian configurations

       implicit none

       integer, parameter :: nd = 2
       integer, parameter :: ntest = 3
       integer, parameter :: nrepeat = 100

       integer :: i,j,k,pow
       real*8 :: a,q,beta
       real*8 :: t0,t1,time_CS,time_GH
       real*8 :: err_abs,err_rel,denom
       real*8 :: speedup
       real*8, dimension(nd) :: avec
       real*8, dimension(nd,nd) :: Amat
       real*8, dimension(nh,nh) :: Xmat_CS,Xmat_GH

       ! Initialize quadrature
       call gauss_hermite(ngh,gh_nodes,gh_weights)

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "     GAUSS-HERMITE INTEGRAL COMPARISON"
       write(*,*) "=============================================="
       write(*,*) "Number of Hermite polynomials:",nh
       write(*,*) "Gauss-Hermite nodes:",ngh
       write(*,*) "Cavalieri-Simpson steps:",gstep
       write(*,*) "Timing repetitions:",nrepeat

       do k = 1,ntest

          ! TEST PARAMETERS
          Amat(:,:) = 0.d0
          Amat(1,1) = 1.d0
          Amat(2,2) = 1.d0

          select case(k)

          case(1)
             q = 0.d0
             a = 1.d0
             avec = (/ 0.d0,0.d0 /)
             pow = 0

          case(2)
             q = 1.5d0
             a = 1.5d0
             avec = (/ 0.2d0,0.1d0 /)
             pow = 2

          case(3)
             q = -2.d0
             a = 0.8d0
             avec = (/ 0.1d0,0.2d0 /)
             pow = 4

          end select

          beta = a-dot_product(avec,avec)

          write(*,*)
          write(*,*) "----------------------------------------------"
          write(*,*) "TEST ",k
          write(*,*) "----------------------------------------------"
          write(*,*) "q    =",q
          write(*,*) "a    =",a
          write(*,*) "beta =",beta
          write(*,*) "pow  =",pow

          ! Cavalieri-Simpson timing
          call cpu_time(t0)

          do i = 1,nrepeat
             Xmat_CS = int_XnMat_CS(nd,pow,a,avec,Amat,q)
          end do

          call cpu_time(t1)
          time_CS = (t1-t0)/dfloat(nrepeat)

          ! Gauss-Hermite timing
          call cpu_time(t0)

          do i = 1,nrepeat
             Xmat_GH = int_XnMat(nd,pow,a,avec,Amat,q)
          end do

          call cpu_time(t1)
          time_GH = (t1-t0)/dfloat(nrepeat)

          ! Error analysis
          err_abs = maxval(abs(Xmat_CS-Xmat_GH))

          denom = maxval(abs(Xmat_GH))

          if (denom.gt.1.d-14) then
             err_rel = err_abs/denom
          else
             err_rel = 0.d0
          end if

          ! Print matrix comparison
          write(*,*)
          write(*,*) "Matrix elements:"
          write(*,*) "  i   j          CS", &
                     "              GH", &
                     "          Difference"

          do i = 1,nh
             do j = 1,nh

                write(*,'(2I4,3ES18.8)') i,j, &
                     Xmat_CS(i,j), &
                     Xmat_GH(i,j), &
                     Xmat_CS(i,j)-Xmat_GH(i,j)

             end do
          end do

          ! Print errors
          write(*,*)
          write(*,*) "Maximum absolute error:",err_abs
          write(*,*) "Relative matrix error:",err_rel

          ! Print timing
          write(*,*)
          write(*,*) "Average CPU time per integral:"
          write(*,'(A,ES14.6,A)') " CS: ",time_CS," s"
          write(*,'(A,ES14.6,A)') " GH: ",time_GH," s"

          if (time_GH.gt.0.d0) then
             speedup = time_CS/time_GH
             write(*,'(A,F12.3,A)') &
                  " Speedup: ",speedup," x"
          end if

       end do

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "        END OF INTEGRAL COMPARISON"
       write(*,*) "=============================================="

       end subroutine

!......Check Sb quadratic coefficients................................

       subroutine check_Sb_coefficients()
       ! Compares direct Sb with its quadratic representation
       ! for three different Gaussian configurations

       implicit none

       integer, parameter :: nd = 2
       integer, parameter :: ntest = 3
       integer, parameter :: nx = 5

       integer :: i,j,k
       real*8 :: x,err_abs,err_rel,max_abs,max_rel,tol
       real*8, dimension(nx) :: xgrid
       real*8, dimension(nd+1) :: qi,qj,ppi,pj
       complex*16 :: Ccoef,Dcoef,Ecoef
       complex*16 :: Sb_direct,Sb_poly
       complex*16, dimension(nd+1,nd+1) :: Bimat,Bjmat

       tol = 1.d-12
       xgrid = (/ -2.d0,-1.d0,0.d0,1.d0,2.d0 /)

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "       SB QUADRATIC COEFFICIENT CHECK"
       write(*,*) "=============================================="

       do k = 1,ntest

          ! Initialize parameters
          qi(:) = 0.d0
          qj(:) = 0.d0
          ppi(:) = 0.d0
          pj(:) = 0.d0

          Bimat(:,:) = (0.d0,0.d0)
          Bjmat(:,:) = (0.d0,0.d0)

          do i = 1,nd+1
             Bimat(i,i) = (1.d0,0.d0)
             Bjmat(i,i) = (1.d0,0.d0)
          end do

          select case(k)

          case(1)
             ! Identical real Gaussians
             qi = (/ 0.d0,0.d0,0.d0 /)
             qj = qi

          case(2)
             ! Displaced Gaussians with different momenta
             qi = (/ -1.d0,0.2d0,-0.1d0 /)
             qj = (/  1.d0,-0.3d0,0.4d0 /)

             ppi = (/ 0.5d0,0.2d0,-0.1d0 /)
             pj  = (/ -0.3d0,0.1d0,0.4d0 /)

          case(3)
             ! Complex widths and active-bath correlations
             qi = (/ -0.8d0,0.3d0,-0.2d0 /)
             qj = (/  0.7d0,-0.4d0,0.5d0 /)

             ppi = (/ 0.6d0,-0.2d0,0.3d0 /)
             pj  = (/ -0.4d0,0.5d0,-0.1d0 /)

             Bimat(1,1) = (1.2d0,0.3d0)
             Bimat(2,2) = (1.1d0,0.2d0)
             Bimat(3,3) = (0.9d0,-0.1d0)

             Bjmat(1,1) = (0.8d0,-0.2d0)
             Bjmat(2,2) = (1.3d0,0.1d0)
             Bjmat(3,3) = (1.2d0,0.2d0)

             Bimat(1,2) = (0.1d0,0.05d0)
             Bimat(2,1) = Bimat(1,2)

             Bimat(1,3) = (-0.08d0,0.03d0)
             Bimat(3,1) = Bimat(1,3)

             Bjmat(1,2) = (0.12d0,-0.04d0)
             Bjmat(2,1) = Bjmat(1,2)

             Bjmat(1,3) = (0.06d0,0.02d0)
             Bjmat(3,1) = Bjmat(1,3)

             Bimat(2,3) = (0.04d0,0.02d0)
             Bimat(3,2) = Bimat(2,3)

             Bjmat(2,3) = (-0.03d0,0.01d0)
             Bjmat(3,2) = Bjmat(2,3)

          end select

          ! Compute quadratic coefficients
          call fun_Sb_coeff(nd,qi,qj,ppi,pj, &
                                   Bimat,Bjmat, &
                                   Ccoef,Dcoef,Ecoef)

          max_abs = 0.d0
          max_rel = 0.d0

          write(*,*)
          write(*,*) "----------------------------------------------"
          write(*,*) "TEST ",k
          write(*,*) "----------------------------------------------"

          write(*,*) "C = ",Ccoef
          write(*,*) "D = ",Dcoef
          write(*,*) "E = ",Ecoef

          do j = 1,nx

             x = xgrid(j)

             ! Original function
             Sb_direct = fun_Sb(nd,x,qi,qj,ppi,pj, &
                                Bimat,Bjmat)

             ! Quadratic representation
             Sb_poly = exp(-Ccoef*x**2+Dcoef*x+Ecoef)

             err_abs = abs(Sb_direct-Sb_poly)
             err_rel = err_abs/max(abs(Sb_direct),1.d-14)

             max_abs = max(max_abs,err_abs)
             max_rel = max(max_rel,err_rel)

             write(*,*)
             write(*,'(A,F8.3)') " x = ",x

             write(*,'(A,2ES22.12)') &
                  " Direct: ",dble(Sb_direct),aimag(Sb_direct)

             write(*,'(A,2ES22.12)') &
                  " Poly:   ",dble(Sb_poly),aimag(Sb_poly)

             write(*,'(A,2ES22.12)') &
                  " Diff:   ",dble(Sb_direct-Sb_poly), &
                              aimag(Sb_direct-Sb_poly)

          end do

          write(*,*)
          write(*,*) "Maximum absolute error:",max_abs
          write(*,*) "Maximum relative error:",max_rel

          if (max_rel.le.tol) then
             write(*,*) "TEST PASSED"
          else
             write(*,*) "TEST FAILED"
          end if

       end do

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "          END OF SB COEFFICIENT CHECK"
       write(*,*) "=============================================="

       end subroutine

!......Check Gauss-Hermite TauMat....................................

       subroutine check_TauMat_GH()
       ! Compares Cavalieri-Simpson and Gauss-Hermite TauMat
       ! for three different Gaussian configurations

       implicit none

       integer, parameter :: nd = 2
       integer, parameter :: ntest = 3
       integer, parameter :: nrepeat = 100

       integer :: i,j,k
       real*8 :: t0,t1,time_CS,time_GH
       real*8 :: err_abs,err_rel,denom,speedup
       real*8, dimension(nd+1) :: qi,qj,ppi,pj
       complex*16, dimension(nd+1,nd+1) :: Bimat,Bjmat
       complex*16, dimension(nh,nh) :: Tau_CS,Tau_GH

       ! Initialize quadrature
       call gauss_hermite(ngh,gh_nodes,gh_weights)

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "       GAUSS-HERMITE TAUMAT COMPARISON"
       write(*,*) "=============================================="
       write(*,*) "Number of Hermite polynomials:",nh
       write(*,*) "Gauss-Hermite nodes:",ngh
       write(*,*) "Cavalieri-Simpson steps:",gstep
       write(*,*) "Timing repetitions:",nrepeat

       do k = 1,ntest

          ! Initialize parameters
          qi(:) = 0.d0
          qj(:) = 0.d0
          ppi(:) = 0.d0
          pj(:) = 0.d0

          Bimat(:,:) = (0.d0,0.d0)
          Bjmat(:,:) = (0.d0,0.d0)

          do i = 1,nd+1
             Bimat(i,i) = (1.d0,0.d0)
             Bjmat(i,i) = (1.d0,0.d0)
          end do

          select case(k)

          case(1)
             ! Identical real Gaussians
             qi = (/ 0.d0,0.d0,0.d0 /)
             qj = qi

          case(2)
             ! Displaced Gaussians with different momenta
             qi = (/ -1.d0,0.2d0,-0.1d0 /)
             qj = (/  1.d0,-0.3d0,0.4d0 /)

             ppi = (/ 0.5d0,0.2d0,-0.1d0 /)
             pj  = (/ -0.3d0,0.1d0,0.4d0 /)

          case(3)
             ! Complex widths and active-bath correlations
             qi = (/ -0.8d0,0.3d0,-0.2d0 /)
             qj = (/  0.7d0,-0.4d0,0.5d0 /)

             ppi = (/ 0.6d0,-0.2d0,0.3d0 /)
             pj  = (/ -0.4d0,0.5d0,-0.1d0 /)

             Bimat(1,1) = (1.2d0,0.3d0)
             Bimat(2,2) = (1.1d0,0.2d0)
             Bimat(3,3) = (0.9d0,-0.1d0)

             Bjmat(1,1) = (0.8d0,-0.2d0)
             Bjmat(2,2) = (1.3d0,0.1d0)
             Bjmat(3,3) = (1.2d0,0.2d0)

             Bimat(1,2) = (0.1d0,0.05d0)
             Bimat(2,1) = Bimat(1,2)

             Bimat(1,3) = (-0.08d0,0.03d0)
             Bimat(3,1) = Bimat(1,3)

             Bjmat(1,2) = (0.12d0,-0.04d0)
             Bjmat(2,1) = Bjmat(1,2)

             Bjmat(1,3) = (0.06d0,0.02d0)
             Bjmat(3,1) = Bjmat(1,3)

             Bimat(2,3) = (0.04d0,0.02d0)
             Bimat(3,2) = Bimat(2,3)

             Bjmat(2,3) = (-0.03d0,0.01d0)
             Bjmat(3,2) = Bjmat(2,3)

          end select

          ! Warm-up calls
          Tau_CS = int_TauMat_CS(nd,qi,qj,ppi,pj,Bimat,Bjmat)
          Tau_GH = int_TauMat(nd,qi,qj,ppi,pj,Bimat,Bjmat)

          ! Cavalieri-Simpson timing
          call cpu_time(t0)

          do i = 1,nrepeat
             Tau_CS = int_TauMat_CS(nd,qi,qj,ppi,pj,Bimat,Bjmat)
          end do

          call cpu_time(t1)
          time_CS = (t1-t0)/dble(nrepeat)

          ! Gauss-Hermite timing
          call cpu_time(t0)

          do i = 1,nrepeat
             Tau_GH = int_TauMat(nd,qi,qj,ppi,pj,Bimat,Bjmat)
          end do

          call cpu_time(t1)
          time_GH = (t1-t0)/dble(nrepeat)

          ! Error analysis
          err_abs = maxval(abs(Tau_CS-Tau_GH))
          denom = maxval(abs(Tau_CS))

          if (denom.gt.1.d-14) then
             err_rel = err_abs/denom
          else
             err_rel = 0.d0
          end if

          ! Print comparison
          write(*,*)
          write(*,*) "----------------------------------------------"
          write(*,*) "TEST ",k
          write(*,*) "----------------------------------------------"

          write(*,*) "Matrix elements:"
          write(*,*) " i   j       CS (Re,Im)        GH (Re,Im)"

          do i = 1,nh
             do j = 1,nh

                write(*,'(2I4,4ES18.8)') i,j, &
                     dble(Tau_CS(i,j)),aimag(Tau_CS(i,j)), &
                     dble(Tau_GH(i,j)),aimag(Tau_GH(i,j))

             end do
          end do

          write(*,*)
          write(*,*) "Maximum absolute error:",err_abs
          write(*,*) "Relative matrix error:",err_rel

          write(*,*)
          write(*,*) "Average CPU time per integral:"
          write(*,'(A,ES14.6,A)') " CS: ",time_CS," s"
          write(*,'(A,ES14.6,A)') " GH: ",time_GH," s"

          if (time_GH.gt.0.d0) then
             speedup = time_CS/time_GH
             write(*,'(A,F12.3,A)') " Speedup: ",speedup," x"
          end if

       end do

       write(*,*)
       write(*,*) "=============================================="
       write(*,*) "          END OF TAUMAT COMPARISON"
       write(*,*) "=============================================="

       end subroutine

!......Check optimized PMat.........................................

       subroutine check_PMat()
       ! Compares original and optimized Cavalieri-Simpson PMat
       ! for three Gaussian configurations

        implicit none

        integer, parameter :: nd = 2
        integer, parameter :: ntest = 3
        integer, parameter :: nrepeat = 100

        integer :: i,j,k
        real*8 :: q,t0,t1,time_og,time_new
        real*8 :: err_abs,err_rel,denom,speedup
        complex*16, dimension(nd+1,nd+1) :: Bmat
        real*8, dimension(nh,nh) :: P_og,P_new

        write(*,*)
        write(*,*) "=============================================="
        write(*,*) "       REACTION PROBABILITY COMPARISON"
        write(*,*) "=============================================="
        write(*,*) "Number of Hermite polynomials:",nh
        write(*,*) "Cavalieri-Simpson steps:",gstep
        write(*,*) "Timing repetitions:",nrepeat

        do k = 1,ntest

           ! Initialize parameters
           q = 0.d0
           Bmat(:,:) = (0.d0,0.d0)

           do i = 1,nd+1
              Bmat(i,i) = (1.d0,0.d0)
           end do

           select case(k)

           case(1)
              ! Gaussian centered at reaction boundary
              q = 0.d0

           case(2)
              ! Displaced Gaussian
              q = 1.5d0

              Bmat(1,1) = (1.5d0,0.2d0)
              Bmat(2,2) = (1.2d0,0.1d0)
              Bmat(3,3) = (0.9d0,-0.1d0)

              Bmat(1,2) = (0.2d0,0.05d0)
              Bmat(2,1) = Bmat(1,2)

              Bmat(1,3) = (-0.1d0,0.03d0)
              Bmat(3,1) = Bmat(1,3)

           case(3)
              ! Negative center and correlated Gaussian
              q = -2.d0

              Bmat(1,1) = (0.8d0,0.3d0)
              Bmat(2,2) = (1.1d0,0.2d0)
              Bmat(3,3) = (0.9d0,-0.1d0)

              Bmat(1,2) = (0.25d0,0.05d0)
              Bmat(2,1) = Bmat(1,2)

              Bmat(1,3) = (-0.15d0,0.03d0)
              Bmat(3,1) = Bmat(1,3)

              Bmat(2,3) = (0.1d0,0.02d0)
              Bmat(3,2) = Bmat(2,3)

           end select

           ! Warm-up calls
           P_og = int_PMat_og(nd,q,Bmat)
           P_new = int_PMat(nd,q,Bmat)

           ! Original CS timing
           call cpu_time(t0)

           do i = 1,nrepeat
              P_og = int_PMat_og(nd,q,Bmat)
           end do

           call cpu_time(t1)
           time_og = (t1-t0)/dble(nrepeat)

           ! Optimized CS timing
           call cpu_time(t0)

           do i = 1,nrepeat
              P_new = int_PMat(nd,q,Bmat)
           end do

           call cpu_time(t1)
           time_new = (t1-t0)/dble(nrepeat)

           ! Error analysis
           err_abs = maxval(abs(P_og-P_new))
           denom = maxval(abs(P_og))

           if (denom.gt.1.d-14) then
              err_rel = err_abs/denom
           else
              err_rel = 0.d0
           end if

           write(*,*)
           write(*,*) "----------------------------------------------"
           write(*,*) "TEST ",k
           write(*,*) "----------------------------------------------"
           write(*,*) "q = ",q

           write(*,*)
           write(*,*) "Matrix elements:"
           write(*,*) " i   j          Original          Optimized"
           write(*,*) "                  Difference"

           do i = 1,nh
              do j = 1,nh
                 write(*,'(2I4,3ES20.10)') i,j, &
                      P_og(i,j),P_new(i,j),P_og(i,j)-P_new(i,j)
              end do
           end do

           write(*,*)
           write(*,*) "Maximum absolute error:",err_abs
           write(*,*) "Relative matrix error:",err_rel

           write(*,*)
           write(*,*) "Average CPU time per integral:"
           write(*,'(A,ES14.6,A)') " Original:  ",time_og," s"
           write(*,'(A,ES14.6,A)') " Optimized: ",time_new," s"

           if (time_new.gt.0.d0) then
              speedup = time_og/time_new
              write(*,'(A,F12.3,A)') " Speedup: ",speedup," x"
           end if

        end do

        write(*,*)
        write(*,*) "=============================================="
        write(*,*) "          END OF PMAT COMPARISON"
        write(*,*) "=============================================="

       end subroutine

!.....Check effective potential........................................

      subroutine check_effective_potential()
      ! Checks V0, V1 and V2 with a reproducible two-mode test

       integer, parameter :: nd = 2
       integer :: i,j
       real*8 :: a,Y0,Nsq,Norm,oldrho
       real*8, dimension(nd+1) :: qtot,V1,V1zero
       real*8, dimension(nd+1,nd+1) :: Bmat,V2,V2zero
       real*8, dimension(nd) :: avec
       real*8, dimension(nd,nd) :: Amat,LambdaMat,Tmat
       real*8, dimension(nh,nh) :: X0,X1,X2,X3,X4,V0,V0zero,S00
       complex*16, dimension(nh) :: cvec
       complex*16 :: contract

       write(*,*) "To be used with"
       write(*,*) "check_effective_potential.mpl"

       if (nh.ne.5 .or. nv.ne.2) then
          write(*,*) 'Set nh=5 and nv=2 for this check'
          stop
       end if

       !call gauss_hermite(ngh,gh_nodes,gh_weights)
       !call GenHermMat()
       !call matrix_pot()
       cvec(:) = (1.d0,0.d0)
       qtot = [1.d0,2.d0,3.d0]
       Bmat = reshape([1.d0,0.1d0,0.15d0, &
                       0.1d0,2.d0,0.15d0, &
                       0.15d0,0.15d0,3.d0], [3,3])

       call extractA(nd,Bmat,Amat,avec,a)
       call diagonalization(nd,Amat,LambdaMat,Tmat)
       Y0 = int_Y0(nd,LambdaMat)
       Nsq = fun_Nsq(nd+1,Bmat)
       X0 = int_XnMat(nd,0,a,avec,Amat,qtot(1))
       X1 = int_XnMat(nd,1,a,avec,Amat,qtot(1))
       X2 = int_XnMat(nd,2,a,avec,Amat,qtot(1))
       X3 = int_XnMat(nd,3,a,avec,Amat,qtot(1))
       X4 = int_XnMat(nd,4,a,avec,Amat,qtot(1))

       call normalization(nd,qtot(1),cvec,Bmat,S00,Norm)
       V0 = fun_V0(nd,qtot,cvec,Bmat,Y0,X4,X3,X2,X1,X0)
       V1 = fun_V1(nd,qtot,cvec,Bmat,Y0,X3,X2,X1,X0)
       V2 = fun_V2(nd,qtot,cvec,Bmat,Y0,X2,X1,X0)

       oldrho = rho_const
       rho_const = 0.d0
       V0zero = fun_V0(nd,qtot,cvec,Bmat,Y0,X4,X3,X2,X1,X0)
       V1zero = fun_V1(nd,qtot,cvec,Bmat,Y0,X3,X2,X1,X0)
       V2zero = fun_V2(nd,qtot,cvec,Bmat,Y0,X2,X1,X0)
       rho_const = oldrho

       write(*,*) 'CHECK EFFECTIVE POTENTIAL: nh=5, nd=2'
       write(*,*) 'qtot:',qtot
       write(*,*) 'Bmat:'
       do i=1,nd+1
          write(*,'(3ES24.15)') Bmat(i,:)
       end do
       write(*,*) 'eta,rho,sigma,gamma:', &
          eta_const,rho_const,sigma_const,gamma_const
       write(*,*) 'Vmat:'
       do i=1,nd
          write(*,'(2ES24.15)') Vmat(i,:)
       end do
       write(*,*) 'Nsq,Y0,Norm:',Nsq,Y0,Norm
       write(*,*) 'S00:'
       do i=1,nh
          write(*,'(5ES24.15)') S00(i,:)
       end do
       write(*,*) 'V0:'
       do i=1,nh
          write(*,'(5ES24.15)') V0(i,:)
       end do
       write(*,*) 'V1:',V1
       write(*,*) 'V2:'
       do i=1,nd+1
          write(*,'(3ES24.15)') V2(i,:)
       end do
       contract=dot_product(cvec,matmul(V0,cvec))
       write(*,*) 'c^H V0 c:',contract
       write(*,*) 'max V0 asymmetry:', &
          maxval(abs(V0-transpose(V0)))
       write(*,*) 'max V2 asymmetry:', &
          maxval(abs(V2-transpose(V2)))
       write(*,*) 'max cubic V0 residual:', &
          maxval(abs(V0-V0zero-oldrho*Nsq*Y0*X3))
       write(*,*) 'cubic V1 residual:', &
          V1(1)-V1zero(1)-3.d0*oldrho*Nsq*Y0* &
          dreal(dot_product(cvec,matmul(X2,cvec)))
       write(*,*) 'cubic V2 residual:', &
          V2(1,1)-V2zero(1,1)-6.d0*oldrho*Nsq*Y0* &
          dreal(dot_product(cvec,matmul(X1,cvec)))
       write(*,*) 'other cubic V1 residual:', &
          maxval(abs(V1(2:)-V1zero(2:)))
       write(*,*) 'other cubic V2 residual:', &
          maxval(abs(V2(2:,:)-V2zero(2:,:)))

      end subroutine

!.....CHECK GAUSSIAN PROJECTION........................................
      subroutine check_gaussian_projection()
      ! Checks Gaussian projection coefficients against Maple

      complex*16, dimension(nh) :: v
      real*8 :: q1,p1,b1,q2,p2,b2,proj
      integer :: i

      ! --- Test I: equal widths and zero momenta
      q1 = -5.d0
      p1 = 0.d0
      b1 = 1.d0

      q2 = 0.d0
      p2 = 0.d0
      b2 = 1.d0

      call gau_proj(q1,p1,b1,q2,p2,b2,v)

      proj = dreal(dot_product(v,v))

      write(*,*) 'TEST I: EQUAL WIDTHS'
      do i=1,nh
         write(*,'(i3,2es25.16)') i,dreal(v(i)),aimag(v(i))
      end do
      write(*,'(a,es25.16)') 'Projection overlap: ',proj

      ! --- Test II: unequal widths and nonzero momenta
      q1 = -2.d0
      p1 = 0.3d0
      b1 = 1.2d0

      q2 = 0.5d0
      p2 = -0.2d0
      b2 = 0.7d0

      call gau_proj(q1,p1,b1,q2,p2,b2,v)

      proj = dreal(dot_product(v,v))

      write(*,*) 'TEST II: GENERAL GAUSSIANS'
      do i=1,nh
         write(*,'(i3,2es25.16)') i,dreal(v(i)),aimag(v(i))
      end do
      write(*,'(a,es25.16)') 'Projection overlap: ',proj

      end subroutine check_gaussian_projection

!.....CHECK WIDTH OPTIMIZATION........................................
      subroutine check_opt_width()
      ! Checks stationary Gauss-Hermite basis width optimization

      real*8 :: q1,p1,b1,q2,p2,b2,proj

      ! --- Test I: displaced Gaussian
      q1 = -5.d0
      p1 = 0.d0
      b1 = 1.d0

      q2 = 0.d0
      p2 = 0.d0

      call opt_width(q1,p1,b1,q2,p2,b2,proj)

      write(*,*) 'TEST I: DISPLACED GAUSSIAN'
      write(*,*) 'Number of basis functions: ',nh
      write(*,'(a,es25.16)') 'Optimized width:    ',b2
      write(*,'(a,es25.16)') 'Projection overlap: ',proj

      ! --- Test II: general Gaussian parameters
      q1 = -2.d0
      p1 = 0.3d0
      b1 = 1.2d0

      q2 = 0.5d0
      p2 = -0.2d0

      call opt_width(q1,p1,b1,q2,p2,b2,proj)

      write(*,*) 'TEST II: GENERAL GAUSSIANS'
      write(*,'(a,es25.16)') 'Optimized width:    ',b2
      write(*,'(a,es25.16)') 'Projection overlap: ',proj

      ! --- Test III: scaled Takada coordinates
      q1 = -1.d0
      p1 = 0.d0
      b1 = 25.d0

      q2 = 0.d0
      p2 = 0.d0

      call opt_width(q1,p1,b1,q2,p2,b2,proj)

      write(*,*) 'TEST III: SCALED COORDINATES'
      write(*,'(a,es25.16)') 'Optimized width:    ',b2
      write(*,'(a,es25.16)') 'Projection overlap: ',proj

      end subroutine check_opt_width

!.....CHECK SMC POTENTIAL..............................................
      subroutine check_smc_V0()
      ! Checks the potential-energy matrix for symmetric mode coupling

      real*8, dimension(nv+1) :: qtot
      real*8, dimension(nv+1,nv+1) :: Bmat
      real*8, dimension(nv,nv) :: Amat,LambdaMat,Tmat
      real*8, dimension(nv) :: avec
      complex*16, dimension(nh) :: cvec

      real*8, dimension(nh,nh) :: X0,X1,X2,X3,X4,V0mat
      real*8, dimension(nh,nh) :: Vrefmat
      real*8, dimension(nh,nh) :: S00M
      real*8, dimension(nv+1) :: V1vec,V1nosmc,V1smc
      real*8, dimension(nv+1,nv+1) :: V2mat,V2nosmc,V2smc
      real*8 :: Nsq,Norm
      real*8 :: a,q,Y0,V0,Vref,Err
      integer :: i

      ! --- SMC potential parameters
      eta_const = 6.25d0
      sigma_const = -0.5d0
      rho_const = 0.d0
      gamma_const = 0.d0
      delta_const = 0.05d0
      kappa_const(:) = 0.25d0
      bath_const(:) = 0.d0

      call matrix_pot()

      ! --- Reference Gaussian parameters
      qtot(1) = -5.d0
      qtot(2) = -5.d0

      Bmat(:,:) = 0.d0
      Bmat(1,1) = sqrt(2.d0)
      Bmat(2,2) = 0.5d0
      Bmat(1,2) = -0.2d0
      Bmat(2,1) = -0.2d0

      cvec(:) = (0.d0,0.d0)
      cvec(1) = (0.8d0,0.d0)
      cvec(2) = (0.6d0,0.d0)

      q = qtot(1)

      ! --- Compute Gaussian integrals
      call extractA(nv,Bmat,Amat,avec,a)
      call diagonalization(nv,Amat,LambdaMat,Tmat)

      Y0 = int_Y0(nv,LambdaMat)

      X0 = int_XnMat(nv,0,a,avec,Amat,q)
      X1 = int_XnMat(nv,1,a,avec,Amat,q)
      X2 = int_XnMat(nv,2,a,avec,Amat,q)
      X3 = int_XnMat(nv,3,a,avec,Amat,q)
      X4 = int_XnMat(nv,4,a,avec,Amat,q)

      ! --- Compute wavefunction norm
      Nsq = fun_Nsq(nv+1,Bmat)
      S00M = Nsq*Y0*X0

      Norm = dreal(dot_product(cvec,matmul(S00M,cvec)))

      ! --- Compute normalized potential energy
      V0mat = fun_V0(nv,qtot,cvec,Bmat,Y0,X4,X3,X2,X1,X0)
      V0 = dreal(dot_product(cvec,matmul(V0mat,cvec)))/Norm

      ! --- Maple reference
      Vref = -2.5724835642504376d0
      Err = abs(V0-Vref)

      write(*,'(a,es25.16)') 'Wavefunction norm: ',Norm

      write(*,*) 'CHECK SMC POTENTIAL'
      write(*,'(a,es25.16)') 'Potential energy: ',V0
      write(*,'(a,es25.16)') 'Maple reference:  ',Vref
      write(*,'(a,es25.16)') 'Absolute error:   ',Err

      ! --- Check matrix symmetry
      write(*,'(a,es25.16)') 'Symmetry error:   ', &
                            maxval(abs(V0mat-transpose(V0mat)))

      ! --- Print potential-energy matrix
      write(*,*) 'Potential-energy matrix:'
      do i=1,nh
         write(*,'(*(es24.15))') V0mat(i,:)
      end do

      ! --- Isolate SMC contribution
      delta_const = 0.d0

      Vrefmat = fun_V0(nv,qtot,cvec,Bmat,Y0,X4,X3,X2,X1,X0)

      write(*,*) 'SMC contribution:'
      do i=1,nh
         write(*,'(*(es24.15))') V0mat(i,:)-Vrefmat(i,:)
      end do

      delta_const = 0.05d0

      ! --- Compute normalized effective gradient
      V1vec = fun_V1(nv,qtot,cvec,Bmat,Y0,X3,X2,X1,X0)/Norm

      write(*,*)
      write(*,*) 'CHECK SMC EFFECTIVE GRADIENT'

      do i=1,nv+1
         write(*,'(a,i3,es25.16)') 'V1: ',i,V1vec(i)
      end do

      ! --- Compute effective gradient without SMC
      delta_const = 0.d0

      V1nosmc = fun_V1(nv,qtot,cvec,Bmat,Y0,X3,X2,X1,X0)/Norm

      ! --- Isolate SMC contribution
      V1smc = V1vec-V1nosmc

      write(*,*) 'SMC contribution to effective gradient:'

      do i=1,nv+1
         write(*,'(a,i3,es25.16)') 'V1smc: ',i,V1smc(i)
      end do

      delta_const = 0.05d0

      ! --- Compute normalized effective Hessian
      V2mat = fun_V2(nv,qtot,cvec,Bmat,Y0,X2,X1,X0)/Norm

      write(*,*)
      write(*,*) 'CHECK SMC EFFECTIVE HESSIAN'

      do i=1,nv+1
         write(*,'(*(es25.16))') V2mat(i,:)
      end do

      write(*,'(a,es25.16)') 'Symmetry error: ', &
                            maxval(abs(V2mat-transpose(V2mat)))

      ! --- Compute effective Hessian without SMC
      delta_const = 0.d0

      V2nosmc = fun_V2(nv,qtot,cvec,Bmat,Y0,X2,X1,X0)/Norm

      ! --- Isolate SMC contribution
      V2smc = V2mat-V2nosmc

      write(*,*) 'SMC contribution to effective Hessian:'

      do i=1,nv+1
         write(*,'(*(es25.16))') V2smc(i,:)
      end do

      delta_const = 0.05d0

      end subroutine check_smc_V0

!.....CHECK HAMILTONIAN SPECTRUM.......................................
      subroutine check_spectrum()
      ! Compares the ASMC and SMC Hamiltonian spectra

      real*8 :: a,q,Nsq,Y0,E0,Mx,Mx2
      real*8 :: h,Emax
      real*8, dimension(nv) :: avec,My
      real*8, dimension(nv+1) :: qtot,ptot
      real*8, dimension(nv,nv) :: Amat,LambdaMat,Tmat
      real*8, dimension(nv+1,nv+1) :: Bmat
      real*8, dimension(nh) :: eigenv
      real*8, dimension(3*nh-1) :: rwork

      complex*16, dimension(nh) :: cvec
      complex*16, dimension(nv+1,nv+1) :: Bcmplx
      complex*16, dimension(nh,nh) :: S00M,H00M
      complex*16, dimension(nh,nh) :: Z,S
      complex*16, dimension(2*nh-1) :: lapwork

      integer :: i,ipot
      integer*8 :: info,lwork

      external ZHEGV

      ! --- Timestep
      h = 0.025d0

      write(*,*) 'CHECK HAMILTONIAN SPECTRUM'
      write(*,*) 'Number of basis functions: ',nh

      do ipot=1,2

         ! --- Common initial parameters
         qtot(:) = 0.d0
         ptot(:) = 0.d0
         Bmat(:,:) = 0.d0
         cvec(:) = (0.d0,0.d0)

         qtot(1) = -5.d0
         cvec(1) = (1.d0,0.d0)

         rho_const = 0.d0
         bath_const(:) = 0.d0

         write(*,*)

         if(ipot.eq.1) then

            ! --- ASMC potential
            write(*,*) 'ASMC POTENTIAL'

            eta_const = 12.5d0
            sigma_const = -0.49d0
            gamma_const = -0.02d0
            delta_const = 0.d0
            kappa_const(:) = 0.04d0

            qtot(2) = -2.5d0
            Bmat(1,1) = sqrt(1.01d0)
            Bmat(2,2) = 0.2d0

         else

            ! --- SMC potential
            write(*,*) 'SMC POTENTIAL'

            eta_const = 6.25d0
            sigma_const = -0.5d0
            gamma_const = 0.d0
            delta_const = 0.05d0
            kappa_const(:) = 0.25d0

            qtot(2) = -5.d0
            Bmat(1,1) = sqrt(2.d0)
            Bmat(2,2) = 0.5d0

         end if

         call matrix_pot()

         Bcmplx = Bmat

         ! --- Compute overlap matrix
         q = qtot(1)
         Nsq = fun_Nsq(nv+1,Bmat)

         call extractA(nv,Bmat,Amat,avec,a)
         call diagonalization(nv,Amat,LambdaMat,Tmat)

         Y0 = int_Y0(nv,LambdaMat)

         S00M = Nsq*Y0*int_XnMat(nv,0,a,avec,Amat,q)

         ! --- Compute Hamiltonian matrix
         call energy(nv,qtot,ptot,cvec,Bcmplx,H00M,E0,Mx,Mx2,My)

         ! --- Check matrix Hermiticity
         write(*,'(a,es24.15)') 'Overlap Hermiticity error: ', &
              maxval(abs(S00M-conjg(transpose(S00M))))

         write(*,'(a,es24.15)') 'Hamiltonian Hermiticity error: ', &
              maxval(abs(H00M-conjg(transpose(H00M))))

         ! --- Copy matrices for LAPACK
         Z = H00M
         S = S00M

         lwork = 2*nh-1

         ! --- Generalized eigenvalue problem
         call ZHEGV(1,'N','U',nh,Z,nh,S,nh,eigenv, &
                    lapwork,lwork,rwork,info)

         if(info.ne.0) then
            write(*,*) 'ZHEGV failed: ',info
            stop
         end if

         ! --- Print eigenvalues
         write(*,*) 'Hamiltonian eigenvalues:'

         do i=1,nh
            write(*,'(i4,es24.15)') i,eigenv(i)
         end do

         ! --- Compute leapfrog stability limit
         Emax = maxval(abs(eigenv))

         write(*,*)
         write(*,'(a,es24.15)') 'Initial energy:     ',E0
         write(*,'(a,es24.15)') 'Minimum eigenvalue: ',minval(eigenv)
         write(*,'(a,es24.15)') 'Maximum eigenvalue: ',maxval(eigenv)
         write(*,'(a,es24.15)') 'Spectral radius:    ',Emax
         write(*,'(a,es24.15)') 'Timestep:           ',h
         write(*,'(a,es24.15)') 'Stability factor:   ',h*Emax
         write(*,'(a,es24.15)') 'Critical timestep:  ',1.d0/Emax

         if(h*Emax.lt.1.d0) then
            write(*,*) 'Stationary leapfrog: STABLE'
         else
            write(*,*) 'Stationary leapfrog: UNSTABLE'
         end if

      end do

      end subroutine check_spectrum

      end module
