      subroutine print_banners(first,last,nstep,h,N)
      ! Prints banners
       implicit none
 
       integer, intent(in) :: first,last,nstep
       real*8, intent(in) :: h,N

      write(*,*) "+---------------------------------------------------+"
       write(*,*) "Writing trajectory output on trajectory_BOT.dat"
       write(*,*) "Writing coefficients output on coefficients_BOT.dat"
       write(*,*) "Writing bath positions on qbath_BOT.dat"
       write(*,*) "Writing bath momenta on pbath_BOT.dat"
       write(*,*) "Writing energy components on energy_BOT.dat"
       write(*,*) "Writing total phase on phase_BOT.dat"
       write(*,*) "Writing correlation function on correlation_BOT.dat"
       write(*,*) "Writing reaction prob on reaction_BOT.dat"
       write(*,*) "Writing cross correlation fun on crosscorr_BOT.dat"
       write(*,*) "Writing first momenta on momenta_BOT.dat"
      write(*,*) "+---------------------------------------------------+"

       write(321,*) "#Evolution parameters:"
       write(321,*) "#Range: ",first,last
       write(321,*) "#Steps: ",nstep
       write(321,*) "#Timestep: ",h
       write(321,*) "#Normalization constant: ",N
       write(321,*) "#Time ","N ","E ","q ","p ","Re B(1,1) ",&
                    &"Im B(1,1) ","Re B(2,2) ","Im B(2,2) ",&
                    & "|B(1,2)|^2 ","S00M(nh,nh) ","H00M(nh,nh) "

       write(322,*) "#Evolution parameters:"
       write(322,*) "#Range: ",first,last
       write(322,*) "#Steps: ",nstep
       write(322,*) "#Timestep: ",h
       write(322,*) "#Normalization constant: ",N
       write(322,*) "#Time ", "|c|^2"

       write(323,*) "#Evolution parameters:"
       write(323,*) "#Range: ",first,last
       write(323,*) "#Steps: ",nstep
       write(323,*) "#Timestep: ",h
       write(323,*) "#Normalization constant: ",N
       write(323,*) "#Time ", "qbath"
  
       write(324,*) "#Evolution parameters:"
       write(324,*) "#Range: ",first,last
       write(324,*) "#Steps: ",nstep
       write(324,*) "#Timestep: ",h
       write(324,*) "#Normalization constant: ",N
       write(324,*) "#H ", "T ", "V "
  
       write(325,*) "#Evolution parameters:"
       write(325,*) "#Range: ",first,last
       write(325,*) "#Steps: ",nstep
       write(325,*) "#Timestep: ",h
       write(325,*) "#Normalization constant: ",N
       write(325,*) "#Time ", "pbath"
  
       write(326,*) "#Evolution parameters:"
       write(326,*) "#Range: ",first,last
       write(326,*) "#Steps: ",nstep
       write(326,*) "#Timestep: ",h
       write(326,*) "#Normalization constant: ",N
       write(326,*) "#Time ", "phase"
  
       write(327,*) "#Evolution parameters:"
       write(327,*) "#Range: ",first,last
       write(327,*) "#Steps: ",nstep
       write(327,*) "#Timestep: ",h
       write(327,*) "#Normalization constant: ",N
       write(327,*) "#Time ", "correlation: re(C) & im(C) & |C|^2 & |C|"
  
       write(328,*) "#Evolution parameters:"
       write(328,*) "#Range: ",first,last
       write(328,*) "#Steps: ",nstep
       write(328,*) "#Timestep: ",h
       write(328,*) "#Normalization constant: ",N
       write(328,*) "#Time ", "reaction probability"
  
       write(329,*) "#Evolution parameters:"
       write(329,*) "#Range: ",first,last
       write(329,*) "#Steps: ",nstep
       write(329,*) "#Timestep: ",h
       write(329,*) "#Normalization constant: ",N
       write(329,*) "#Time ", "reaction probability"

       write(330,*) "#Evolution parameters:"
       write(330,*) "#Range: ",first,last
       write(330,*) "#Steps: ",nstep
       write(330,*) "#Timestep: ",h
       write(330,*) "#Normalization constant: ",N
       write(330,*) "#Time ", "<x> ", "<x>**2 - <x**2> ", "<y> ..."

       write(*,*) "First step:"
       write(*,*) "N ","E ","q ","p ","B(1,1) ",&
                    &"B(2,2) ", "B(1,3)"


      end subroutine print_banners

!.....PRINT PROJECTED INPUT...........................................
      subroutine print_projected(nd,nh,q0,p0,c0,Bcmplx)
      ! Writes a new input file with the projected equilibrium state

      ! nd: total number of coordinates
      ! nh: number of Hermite basis functions
      ! q0: projected Gaussian center
      ! p0: projected Gaussian momentum
      ! c0: projected expansion coefficients
      ! Bcmplx: projected Gaussian width matrix

      implicit none

      integer, intent(in) :: nd,nh
      real*8, dimension(nd), intent(in) :: q0,p0
      complex*16, dimension(nh), intent(in) :: c0
      complex*16, dimension(nd,nd), intent(in) :: Bcmplx

      integer :: fin,fout,ios,i,j
      character(len=4096) :: line

      open(newunit=fin,file='input',status='old',action='read')
      open(newunit=fout,file='input_projected', &
           status='replace',action='write')

      ! --- Copy input preceding equilibrium namelist
      do
         read(fin,'(a)',iostat=ios) line
         if(ios.ne.0) stop 'Equilibrium namelist not found'
         if(index(adjustl(line),'&equilibrium').eq.1) exit
         write(fout,'(a)') trim(line)
      end do

      ! --- Write projected equilibrium namelist
      write(fout,'(a)') '&equilibrium'

      do i=1,nh
         write(fout,'(a,i0,a,es25.17e3,a,es25.17e3,a)') &
              '    ceq(',i,') = (',dreal(c0(i)),',',aimag(c0(i)),')'
      end do

      write(fout,*)

      do i=1,nd
         do j=1,nd
            write(fout,'(a,i0,a,i0,a,es25.17e3,a,es25.17e3,a)') &
                 '    Beq(',i,',',j,') = (', &
                 dreal(Bcmplx(i,j)),',',aimag(Bcmplx(i,j)),')'
         end do
      end do

      write(fout,*)

      do i=1,nd
         write(fout,'(a,i0,a,es25.17e3)') &
              '    qeq(',i,') = ',q0(i)
      end do

      do i=1,nd
         write(fout,'(a,i0,a,es25.17e3)') &
              '    peq(',i,') = ',p0(i)
      end do

      write(fout,'(a)') '/'

      ! --- Skip original equilibrium namelist
      do
         read(fin,'(a)',iostat=ios) line
         if(ios.ne.0) stop 'Incomplete equilibrium namelist'
         if(trim(adjustl(line)).eq.'/') exit
      end do

      ! --- Locate original initial namelist
      do
         read(fin,'(a)',iostat=ios) line
         if(ios.ne.0) stop 'Initial namelist not found'
         if(index(adjustl(line),'&initial').eq.1) exit
         write(fout,'(a)') trim(line)
      end do

      ! --- Skip original initial namelist
      do
         read(fin,'(a)',iostat=ios) line
         if(ios.ne.0) stop 'Incomplete initial namelist'
         if(trim(adjustl(line)).eq.'/') exit
      end do

      ! --- Write empty initial namelist
      write(fout,'(a)') '&initial'
      write(fout,'(a)') '/'

      ! --- Copy remaining input
      do
         read(fin,'(a)',iostat=ios) line
         if(ios.ne.0) exit
         write(fout,'(a)') trim(line)
      end do

      close(fin)
      close(fout)

      write(*,*) 'Projected state written to input_projected'

      end subroutine print_projected
