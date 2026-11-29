module mod_usr
  use mod_mhd
  use iso_fortran_env, only: real32
  implicit none

  integer, save :: ic_n = 0
  real(real32), allocatable, save :: initial(:,:,:)

contains
  subroutine usr_init()
    call set_coordinate_system("Cartesian_2.5D")
    call mhd_activate()
    usr_init_one_grid => load_grid
  end subroutine usr_init

  subroutine read_initial()
    character(len=4096) :: prefix
    character(len=32) :: ntext
    integer :: unit, status

    call get_environment_variable("ABEL_IC_N", ntext, status=status)
    if (status /= 0) call mpistop("ABEL_IC_N is required")
    read(ntext, *, iostat=status) ic_n
    if (status /= 0 .or. ic_n < 1) call mpistop("invalid ABEL_IC_N")
    call get_environment_variable("ABEL_IC_PREFIX", prefix, status=status)
    if (status /= 0) call mpistop("ABEL_IC_PREFIX is required")
    allocate(initial(ic_n,ic_n,9))
    open(newunit=unit, file=trim(prefix)//".state", access="stream", &
         form="unformatted", status="old", action="read", iostat=status)
    if (status /= 0) call mpistop("cannot open suite initial state")
    read(unit, iostat=status) initial
    close(unit)
    if (status /= 0) call mpistop("incomplete suite initial state")
  end subroutine read_initial

  subroutine load_grid(ixI^L, ixO^L, w, x)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: i, j, a, b

    if (ic_n == 0) call read_initial()
    if (.not. mhd_glm .or. stagger_grid) call mpistop("suite import requires GLM MHD")
    w(ixO^S,:) = 0.0d0
    do j = ixOmin2, ixOmax2
      do i = ixOmin1, ixOmax1
        a = modulo(floor(x(i,j,1)*ic_n),ic_n)+1
        b = modulo(floor(x(i,j,2)*ic_n),ic_n)+1
        w(i,j,rho_) = initial(a,b,1)
        w(i,j,mom) = initial(a,b,2:4)
        w(i,j,e_) = initial(a,b,5)
        w(i,j,mag) = initial(a,b,6:8)
      end do
    end do
  end subroutine load_grid
end module mod_usr
