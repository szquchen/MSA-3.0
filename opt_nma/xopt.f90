!=================================!
! here comes the main code        !
! to do the optimization          !
!=================================!
program main
  use, intrinsic :: iso_fortran_env, only: real64
  use opt
  implicit none

  real(real64)::enrg
  integer::flag,i,n
  character(len=32)::mole_name,flag_s,base_name

  call getarg(1,mole_name)
  call getarg(2,flag_s)

  read(flag_s,*) flag

  open(12,status='old',file=trim(mole_name))
  call opt_init(12)
  close(12)

  i=index(mole_name,'.',.true.)
  base_name=mole_name(1:i-1)

  open(11,status='unknown',file=trim(base_name)//'.log')
  call optg(opt_x,flag,11)
  close(11)

  enrg=f(opt_x)

  open(13,status='unknown',file=trim(base_name)//'.opt')
  call prtxmol(opt_x,opt_symb,enrg,13)
  close(13)

end program main

  !=========================================!
  ! read in the geometry information        !
  ! of the molecule                         !
  !=========================================!
  subroutine opt_init(file)
    use opt

    integer,intent(in)::file
    ! ::::::::::::::::::::
    integer::natm,i,dim
!    real, dimension(:), allocatable::opt_x
!    character, dimension(:), allocatable::opt_symb
    read(file,*) natm
    read(file,*)

    dim=3*natm

    call pes_init()

    allocate(opt_x(1:dim))
    allocate(opt_symb(1:natm))

    do i=1,natm
       read(file,*) opt_symb(i),opt_x(3*i-2:3*i)
    end do
    opt_x = opt_x / auang

    return
  end subroutine opt_init

