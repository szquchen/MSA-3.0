module nma_proc
  use, intrinsic :: iso_fortran_env, only: real64
  use pes_shell
  implicit none

  ! Define globe variables
  real(real64),dimension(:),allocatable::nma_x     ! nma geom in bohr
  real(real64),dimension(:),allocatable::nma_mass  ! sqrt root of atom mass
  character(len=2),dimension(:),allocatable :: nma_symb
  
  real(real64),parameter::c_mass= 12.0000000  !21874.66
  real(real64),parameter::h_mass=  1.0078250  !1837.15
  real(real64),parameter::d_mass=  2.0141018  !D
  real(real64),parameter::o_mass= 15.9949146  !29156.95
  real(real64),parameter::n_mass= 14.003074
  real(real64),parameter::emass=1822.88848
  real(real64),parameter::aucm=219474.6313710

contains
  !==========================================
  ! calculate the mass weighted hessian at p        
  !==========================================
  subroutine mw_hessian(p,H)
    real(real64),dimension(:),intent(in)::p
    real(real64),dimension(:,:),intent(inout)::H
    !:::::::::::::::::::
    real(real64)::rmass
    integer::dim,i,j

    dim=size(p)
    call hessian(p,H)

    do i=1,dim
       do j=1,dim
          rmass=sqrt(nma_mass(ceiling(i/3.0)))*sqrt(nma_mass(ceiling(j/3.0)))
          H(i,j)=H(i,j)/rmass
       end do
    end do

    return 
  end subroutine mw_hessian

  !==================================================
  ! diagonalize the hessian matrix and return        
  ! the eigen value and eigenvectors.         
  ! The original Hessian matrix  will be destroied
  !==================================================
  subroutine diag_hessian(H,w)
    real(real64),dimension(:,:),intent(inout)::H
    real(real64),dimension(:),intent(out)::w
    ! ::::::::::::::::::::
    real(real64),dimension(:),allocatable::work
    integer::dim,lwork,info,i,j
    
    dim=size(H,1)
    lwork=dim*dim*10;
    allocate(work(1:lwork))
    
    call dsyev('v','u',dim,H,dim,w,work,lwork,info) 
    
    do i=1,dim
       w(i)=sign(sqrt(abs(w(i)))*aucm,w(i))
    end do
    
    return
  end subroutine diag_hessian

  !==================================================
  ! print vectors that can be visualized by xmakemole
  !==================================================
  subroutine prtxvec(x,q,symbs,mode,f)
    real(real64),dimension(:),intent(in)::x
    real(real64),dimension(:),intent(in)::q
    character(len=2),dimension(:),intent(in)::symbs
    integer,intent(in)::mode
    integer,intent(in)::f
    
    integer::i,natm,dim

    natm=size(symbs,1)

    write(f,'(I2)') natm
    write(f,'(A,I8)') "Mode",mode 

    do i=1,natm
       write(f,'(A,3F13.8,3F10.5)') symbs(i),x(3*i-2:3*i),&
            q(3*i-2:3*i)/nma_mass(i)*emass*2.0
    end do

    return
  end subroutine prtxvec
  
end module nma_proc
