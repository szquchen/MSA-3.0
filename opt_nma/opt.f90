!=============================================================================!
! this code is used to do geometry optimization using Newton's Method.        !
! USAGE: xopt geom.xyz 0|1                                                    !
! Zhen Xie@Bowman Group                                                       !
! zxie3@emory.edu                                                             !
!                                                                             !
! Dec. 16 2004                                                                !
! Emerson Center , Emory University                                           !
!=============================================================================!

module opt
  use, intrinsic :: iso_fortran_env, only: real64
  use pes_shell
  implicit none
  real(real64)::opt_det=0.001_real64
  real(real64),dimension(:),allocatable::opt_x
  character(len=2),dimension(:),allocatable::opt_symb
   
  contains
  
  !================================================================!
  ! print the molecule to a file using a coordinates vector        !
  ! the output file includes the geometry and enrgy in xyz         !
  ! format                                                         !
  !================================================================!
  subroutine prtxmol(x,symbs,enrg,file)
    real(real64),dimension(:),intent(in)::x
    character(len=2),dimension(:),intent(in)::symbs
    real(real64),intent(in)::enrg
    integer::file
    ! ::::::::::::::::::::
    integer::i,natm
    
    natm=size(x,1)/3
    
    write(file,'(I2)') natm
    write(file,*) enrg
    
    do i=1,natm
       write(file,'(A,3F15.9)') symbs(i),x(3*i-2:3*i)*auang
    end do

    return
  end subroutine prtxmol

  !===============================================!
  ! optimize the geometry using the newton        !
  ! method p=p-LD^{-1}L'g                         !
  !===============================================!
  subroutine optg(p,stat,file)
    real(real64),dimension(:),intent(inout)::p
    integer,intent(in)::stat,file
    ! ::::::::::::::::::::
    real(real64),dimension(1:size(p))::grad,w,disp,tp,tdisp
    real(real64),dimension(1:size(p),1:size(p))::H,invw
    real(real64)::maxd,enrg,maxg,imaxg,lambda
    integer::n,i

    n=0
    grad = g(p)       !calculate the gradient vector
    maxg=maxval(abs(grad))
    imaxg=maxg

    enrg=f(p)
    call prtxmol(p,opt_symb,enrg,file)

    write(*,'(A,I3,A,F10.7,A,F15.6)') &
         "STEP:",n," MAX_GRAD:",maxg," ENERGY:", enrg
    
    do while(maxg>1.0e-7 .and. n<=30)
       call hessian(p,H)        !calculate the hessian Matrix
       call diag_hessian(H,w)   !diagnolize the hessian Matrix
       call inverse_w(w,stat,invw) !get the inverse matrix of eigenvalues
       call displacement(grad,H,invw,disp) !calculae the displacement 
       
       lambda=1.0_real64        !step length in p=p-\lambda*LD^{-1}L'g
       do while(lambda>1.0e-5_real64)
          tdisp=lambda*disp
          tp=p                  
          call updatep(tp,tdisp) !update the point
          grad = g(tp) !calculate the gradient vector
          maxg=maxval(abs(grad)) !maximum gradient
          if(maxg>imaxg) then
             lambda=lambda*0.5_real64
             cycle
          else
             disp=tdisp
             p=tp
             imaxg=maxg
             exit
          end if
       end do
       
       if(lambda<=1.0e-4_real64) then
          write(*,*) "Optimization Terminated."
          return
       end if
       maxd=maxval(abs(disp)) !maximum displacement
       enrg=f(p)
       n=n+1
       call prtxmol(p,opt_symb,enrg,file)

       write(*,'(A,I3,A,F10.7,A,F10.7,A,F12.6)') &
            "STEP:",n," MAX_GRAD:",imaxg," MAX_DISP:", maxd," ENERGY:", enrg
       
    end do
    
    write(*,*) "Optimization Completed."
    
    return
  end subroutine optg
  !=====================================================!
  ! calculate the inverse of the eigen values w         !
  ! if the w(i) is too small, set it to 0.              !
  ! in the real case, there should be 6 zeros in        !
  ! the w(i)s. The return should be a diagnonal         !
  ! matrix                                              !
  !=====================================================!
  subroutine inverse_w(w,stat,invw)
    real(real64),dimension(:),intent(in)::w
    real(real64),dimension(:,:),intent(out)::invw
    integer,intent(in)::stat
    ! ::::::::::::::::::::
    integer::i,dim
   
    dim=size(w,1)

    invw=0
    
    do i=1,stat
       invw(i,i)=1/w(i)
    end do

    do i=stat+7,dim
       invw(i,i)=1/w(i)
    end do
    
    return
  end subroutine inverse_w
  !=====================================================!
  ! update the current point p to the next point        !
  ! p=p+disp                                            !
  !=====================================================!
  subroutine updatep(p,disp)
    real(real64),dimension(:),intent(inout)::p
    real(real64),dimension(:),intent(in)::disp
    ! ::::::::::::::::::::
    p=p+disp
    return
  end subroutine updatep
  !==========================================================!
  ! calculate the displacement of point p: disp using        !
  ! the diagnolized hessian                                  !
  ! disp=-L*invw*L'g                                         !  
  !==========================================================!
  subroutine displacement(grad,norms,invw,disp)
    real(real64),dimension(:),intent(in)::grad
    real(real64),dimension(:,:),intent(in)::norms,invw
    real(real64),dimension(:),intent(out)::disp
    ! ::::::::::::::::::::
    
    disp=matmul(transpose(norms),grad)
    disp=matmul(invw,disp)
    disp=matmul(norms,disp)

    disp=-disp

    return
  end subroutine displacement
  !==================================================!
  ! diagonalize the hessian matrix and return        !
  ! the eigen value in freq and eigenvectors         !
  ! in norms. The original Hesion matrix             !
  ! will be destroied                                !
  !==================================================!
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
    
    return
  end subroutine diag_hessian

  !==================================================!
  ! move the point p in i,j direction m and n        !
  ! steps(step length is equal to opt_det            !
  !==================================================!
  subroutine pt(p,i,j,m,n)
    real(real64),dimension(:),intent(inout)::p        !the original point
    integer::i,j,m,n
    ! ::::::::::::::::::::
    p(i)=p(i)+m*opt_det
    p(j)=p(j)+n*opt_det
    return
  end subroutine pt  
end module opt
