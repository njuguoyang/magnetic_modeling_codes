module mod_usr
  use mod_mhd
  implicit none
  ! variables for boundary condition
  integer, save :: nx^D
  double precision, save :: dxa^D
  double precision, allocatable, save :: Bddb(:,:,:)

  ! some global parameters
  double precision, save :: k_B,miu0,mass_H
  double precision, save :: grav_sun,radius_sun
  double precision, save :: h_trans,h_trans2,T_photo,T_corona
  double precision, save :: rho_photo,rho_tr_top,rho_tr_top2
  double precision, save :: k0,T0,const
  double precision, save :: dtbv,t0b,t0v
  double precision, save :: x00,y00,phi00,lat00,B00

  contains

  !==============================================================================
  ! Purpose: to include global parameters, set user methods, set coordinate
  !          system and activate physics module.
  !==============================================================================
  subroutine usr_init()

    unit_length        = 1.d9 ! cm
    unit_temperature   = 1.d6 ! K
    unit_numberdensity = 1.d9 ! cm^-3

    usr_set_parameters  => initglobaldata_usr
    usr_init_one_grid   => initonegrid_usr
    usr_special_bc      => specialbound_usr
    usr_special_resistivity => specialres_usr
    usr_gravity         => gravity
    usr_source          => specialsource_usr
    usr_refine_grid     => special_refine_grid
    usr_aux_output      => specialvar_output
    usr_add_aux_names   => specialvarnames_output
    usr_small_values_replace => small_values_replace_usr
    usr_special_convert => unstructuredvtkB_usr

    call set_coordinate_system("Cartesian_3D")
    call mhd_activate()
  end subroutine usr_init

  !==============================================================================
  ! Purpose: to initialize user public parameters and reset global parameters.
  !          Input data are also read here.
  !==============================================================================
  subroutine initglobaldata_usr()
    integer, save :: nx1,nx2,file_handle
    double precision :: xc1,xc2,dxm1,dxm2
    integer, dimension(MPI_STATUS_SIZE) :: statuss
    character(len=80) :: magnetogramname
    logical :: aexist

    grav_sun=-2.74d4*unit_length/unit_velocity**2     ! solar gravity
    radius_sun= 6.955d10/unit_length                  ! solar radius
    h_trans   = 0.35d0      ! lower height of the transition region
    h_trans2  = 1.0d0       ! upper height of the transition region
    T_photo   = 0.008d0     ! temperature in the photosphere and chromosppere
    T_corona  = 1.0d0       ! temperature in the corona
    rho_photo = 1.0d8       ! density in the photosphere
    
     x00 = half*(xprobmax1+xprobmin1)+0.0  ! to coalign with HMI line-of-sight magnetic field
     y00 = half*(xprobmax2+xprobmin2)+0.0
     phi00 = -1.0994685d0           ! in the unit of radian. It is E12.775471
     lat00 = 0.22303179             ! lat is S21.709385 for this case
     B00   = 0.12210636             ! B0 angle of the soalr disk center    

    k0 = (T_corona-T_photo)/(h_trans2-h_trans)
    T0= T_photo-k0*h_trans
    rho_tr_top=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*&
                     (1.d0/radius_sun-1.d0/(h_trans+radius_sun)))
    const = rho_tr_top/exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
            (-grav_sun)*k0*radius_sun**2*(radius_sun+h_trans)*log(abs(radius_sun+h_trans))+&
            (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+h_trans)*&
            log(abs(T0+k0*h_trans)))/((-k0*radius_sun+T0)**2*(radius_sun+h_trans)))
    rho_tr_top2 = const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
            (-grav_sun)*k0*radius_sun**2*(radius_sun+h_trans2)*log(abs(radius_sun+h_trans2))+&
            (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+h_trans2)*&
            log(abs(T0+k0*h_trans2)))/((-k0*radius_sun+T0)**2*(radius_sun+h_trans2)))

  ! read vector magnetic field
    magnetogramname='data_ibc/nlfff_boundary.dat'
    inquire(file=magnetogramname,exist=aexist)
    if(.not. aexist) then
      if(mype==0) write(*,'(2a)') "can not find file:",magnetogramname
      call mpistop("no input magnetogram----initglobaldata_usr")
    end if
    call MPI_FILE_OPEN(icomm,magnetogramname,MPI_MODE_RDONLY,MPI_INFO_NULL,&
                       file_handle,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,nx1,1,MPI_INTEGER,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,nx2,1,MPI_INTEGER,statuss,ierrmpi)

    allocate(Bddb(nx1,nx2,3))

    call MPI_FILE_READ_ALL(file_handle,xc1,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,xc2,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,dxm1,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,dxm2,1,MPI_DOUBLE_PRECISION,statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,Bddb(:,:,1),nx1*nx2,MPI_DOUBLE_PRECISION,&
                           statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,Bddb(:,:,2),nx1*nx2,MPI_DOUBLE_PRECISION,&
                           statuss,ierrmpi)
    call MPI_FILE_READ_ALL(file_handle,Bddb(:,:,3),nx1*nx2,MPI_DOUBLE_PRECISION,&
                           statuss,ierrmpi)
    call MPI_FILE_CLOSE(file_handle,ierrmpi)
    dxm1=dxm1/unit_length
    dxm2=dxm2/unit_length
    Bddb=Bddb/unit_magneticfield

    if(mype==0) then
      print*,'Boundary data have been read from an observed Bx,By, and Bz'
      print*,'magnetogram of',nx1,'by',nx2,'pixels.'
    endif
  end subroutine initglobaldata_usr

  !==============================================================================
  ! Purpose: to initialize data in one grid
  !==============================================================================
  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    use mod_global_parameters

    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision                :: bmag2, alfven
    double precision                :: current(ixI^S,7-2*ndir:3),bvec(ixI^S,1:ndir)
    double precision                :: jmag
    integer :: ix^D,idirmin
    logical, save :: first=.true.

    if(first)then
      if(mype==0) then
      write(*,*)'Simulating 3D active region'
    endif
      first=.false.
    endif
    bvec(ixI^S,1:ndir)=w(ixI^S,mag(1:ndir))
    call curlvector(bvec,ixI^L,ixO^L,current,idirmin,1,ndir)
    w(ixO^S,mom(1):mom(3))=zero

    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      if ((x(ix^D,3)-xprobmin3) <= h_trans) then
        w(ix^D,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
      else
        if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
          w(ix^D,rho_)=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
               (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
        else
          w(ix^D,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        endif
      endif
!      bmag2 = w(ix^D,mag(1))**2 + w(ix^D,mag(2))**2 + w(ix^D,mag(3))**2
!      alfven = dsqrt(bmag2/w(ix^D,rho_))
!      if (alfven > 5.d0) then
!        w(ix^D,rho_)=w(ix^D,rho_)/(100.d0**2)
!      endif
      jmag = dsqrt(current(ix^D,1)**2 + current(ix^D,2)**2 + current(ix^D,3)**2)
      
      if (jmag > 100.d0) then
        w(ix^D,rho_)=w(ix^D,rho_)*1.5d0
      endif
    {end do\}
  end subroutine initonegrid_usr

  !==============================================================================
  ! Purpose: to provide special boundary conditions set by users.
  !==============================================================================
  subroutine specialbound_usr(qt,ixI^L,ixO^L,iB,w,x)
    use mod_global_parameters
    use mod_physics
    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in) :: qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    integer :: ix^D,ixbc^D,af,ixb,ixv
    double precision :: xlen^D,dxb^D

    select case(iB)
    !!!!!!!!!!!!!!!!!
    !!  x minimum  !!
    !!!!!!!!!!!!!!!!!
    case(1)
      {do ix^DB=ixOmin^DB,ixOmax^DB\}
        if ((x(ix^D,3)-xprobmin3) <= h_trans) then
          w(ix^D,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        else
          if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
            w(ix^D,rho_)=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                  (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
                 (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                  log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
          else
            w(ix^D,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
          endif
        endif
      {end do\}
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      ! 2nd order accuacy constant value extrapolation
      do ix1=ixOmax1,ixOmin1,-1
        w(ix1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                   (-w(ix1+2,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)) &
              +4.0d0*w(ix1+1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)))
      enddo
    !!!!!!!!!!!!!!!!!
    !!  x maximum  !!
    !!!!!!!!!!!!!!!!!
    case(2)
      {do ix^DB=ixOmin^DB,ixOmax^DB\}
        if ((x(ix^D,3)-xprobmin3) <= h_trans) then
          w(ix^D,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        else
          if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
            w(ix^D,rho_)=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                  (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
                 (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                  log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
          else
            w(ix^D,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
          endif
        endif
      {end do\}
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      ! 2nd order accuacy constant value extrapolation
      do ix1=ixOmin1,ixOmax1
        w(ix1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                   (-w(ix1-2,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)) &
              +4.0d0*w(ix1-1,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1):mag(3)))
      enddo
    !!!!!!!!!!!!!!!!!
    !!  y minimum  !!
    !!!!!!!!!!!!!!!!!
    case(3)
      {do ix^DB=ixOmin^DB,ixOmax^DB\}
        if ((x(ix^D,3)-xprobmin3) <= h_trans) then
          w(ix^D,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        else
          if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
            w(ix^D,rho_)=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                  (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
                 (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                  log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
          else
            w(ix^D,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
          endif
        endif
      {end do\}
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      ! 2nd order accuacy constant value extrapolation
      do ix2=ixOmax2,ixOmin2,-1
        w(ixOmin1:ixOmax1,ix2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                   (-w(ixOmin1:ixOmax1,ix2+2,ixOmin3:ixOmax3,mag(1):mag(3)) &
              +4.0d0*w(ixOmin1:ixOmax1,ix2+1,ixOmin3:ixOmax3,mag(1):mag(3)))
      enddo
    !!!!!!!!!!!!!!!!!
    !!  y maximum  !!
    !!!!!!!!!!!!!!!!!
    case(4)
      {do ix^DB=ixOmin^DB,ixOmax^DB\}
        if ((x(ix^D,3)-xprobmin3) <= h_trans) then
          w(ix^D,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        else
          if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
            w(ix^D,rho_)=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                  (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
                 (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                  log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
          else
            w(ix^D,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
          endif
        endif
      {end do\}
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      ! 2nd order accuacy constant value extrapolation
      do ix2=ixOmin2,ixOmax2
        w(ixOmin1:ixOmax1,ix2,ixOmin3:ixOmax3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                    (-w(ixOmin1:ixOmax1,ix2-2,ixOmin3:ixOmax3,mag(1):mag(3))&
               +4.0d0*w(ixOmin1:ixOmax1,ix2-1,ixOmin3:ixOmax3,mag(1):mag(3)))
      enddo
    !!!!!!!!!!!!!!!!!
    !!  z minimum  !!
    !!!!!!!!!!!!!!!!!
    case(5)
      w(ixO^S,rho_)=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ixO^S,3)-xprobmin3)+radius_sun)))
      ! The momentum and magnetic field on the most inner ghost layer are provided by the driven boundary data
      ! The outer ghost layers are assigned with the following one-sided difference scheme
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      dxb^D=dx(^D,refine_max_level);
      af=nint(dxlevel(1)/dxb1)

        ! The first layer (with the highest resolution) are assigned with the fixed boundary data
        ! The outer ghost layers are assigned with the following one-sided difference scheme
        do ix3=ixOmax3,ixOmax3    ! only the most inner ghost layer is provided with the driven data
        do ix2=ixOmin2,ixOmax2
        do ix1=ixOmin1,ixOmax1
          xlen^D=x({ix^D,},^D)-xprobmin^D+2.0d0*dxb^D;\
          if(af>=2) then
            af=af/2
            ixbc^D=nint(xlen^D/dxb^D);\
            ixbc3=1
          ! The following needs to be modified when the boundary does not have the highest resolution
            call mpistop("Special boundary is not defined for this region")
          else
            ixbc^D=ceiling(xlen^D/dxb^D);\
            w(ix^D,mag(1):mag(3))=Bddb(ixbc1,ixbc2,1:ndir)
          endif
        end do
        end do
        end do
        ! 2nd order accuacy constant value extrapolation
        do ix3=ixOmax3-1,ixOmin3,-1
          w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,mag(1):mag(3))=(1.0d0/3.0d0)* &
                     (-w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+2,mag(1):mag(3)) &
                +4.0d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3+1,mag(1):mag(3)))
        enddo
    !!!!!!!!!!!!!!!!!
    !!  z maximum  !!
    !!!!!!!!!!!!!!!!!
    case(6)
      w(ixO^S,rho_)=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ixO^S,3)-xprobmin3)+radius_sun)))
      w(ixO^S,mom(1))=zero
      w(ixO^S,mom(2))=zero
      w(ixO^S,mom(3))=zero
      ! 2nd order accuacy constant value extrapolation
      do ix3=ixOmin3,ixOmax3
        w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3,mag(1):mag(3))=(1.0d0/3.0d0)* &
              (     -w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3-2,mag(1):mag(3)) &
               +4.d0*w(ixOmin1:ixOmax1,ixOmin2:ixOmax2,ix3-1,mag(1):mag(3)))
      enddo
    case default
      call mpistop("Special boundary is not defined for this region")
    end select
  end subroutine specialbound_usr

  !==============================================================================
  !> Set the "eta" array for resistive MHD based on w or the
  !> "current" variable which has components between idirmin and 3.
  !==============================================================================
  subroutine specialres_usr(w,ixI^L,ixO^L,idirmin,x,current,eta)
    use mod_global_parameters
    integer, intent(in)          :: ixI^L, ixO^L, idirmin
    double precision, intent(in) :: w(ixI^S,nw), x(ixI^S,1:ndim)
    double precision             :: current(ixI^S,7-2*ndir:3), eta(ixI^S)
    double precision             :: eta_0, eta_2, j_c, j_mag(ixI^S), eta_max
    integer                      :: ix^D

    eta_0 = 5.0d-5
    eta_2 = 5.0d-5
    eta_max = 100.0*eta_2
    j_c = 1000.0
    j_mag = dsqrt(sum((current(ixI^S,:))**2,dim=ndim+1))
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      if (j_mag(ix^D) < j_c) then
        eta(ix^D) = eta_0
      else
        eta(ix^D) = eta_2*((j_mag(ix^D)-j_c)/j_c)**2 + eta_0
      endif
    {end do\}

    where(eta(ixO^S)>eta_max)
      eta(ixO^S)=eta_max
    endwhere
  end subroutine specialres_usr

  !==============================================================================
  ! Purpose: get gravity field
  !==============================================================================
  subroutine getggrav(ggrid,ixI^L,ixO^L,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(out)   :: ggrid(ixI^S)

    ggrid(ixO^S)=grav_sun*(radius_sun/(radius_sun+x(ixO^S,3)))**2
  end subroutine

  !==============================================================================
  ! Purpose: get gravity field
  !==============================================================================
  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(in)    :: wCT(ixI^S,1:nw)
    double precision, intent(out)   :: gravity_field(ixI^S,ndim)
    double precision                :: ggrid(ixI^S)

    gravity_field=0.d0
    call getggrav(ggrid,ixI^L,ixO^L,x)
    gravity_field(ixO^S,3)=ggrid(ixO^S)
  end subroutine gravity

  !==============================================================================
  ! Purpose: add density diffusion as a special source
  !==============================================================================
  subroutine specialsource_usr(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L, iw^LIM
    double precision, intent(in)    :: qdt, qtC, qt
    double precision, intent(in)    :: wCT(ixI^S,1:nw), x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    !double precision :: density_deviation(ixI^S), density_diffusion(ixI^S), gradd(ixI^S), &
    !                    graddensity(ixI^S,ndim),density0(ixI^S), mu_density
    !integer :: ix^D, idim, ixA^L
    double precision :: density0, mu_density
    integer :: ix^D

    mu_density=0.1d0

    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      if ((x(ix^D,3)-xprobmin3) <= h_trans) then
        density0=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        if(w(ix^D,rho_) < mu_density*density0) then 
          w(ix^D,rho_) = mu_density*density0
        endif
      else
        if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
          density0=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
               (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
          if(w(ix^D,rho_) < mu_density*density0) then 
            w(ix^D,rho_) = mu_density*density0
          endif
        else
          density0=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
          if(w(ix^D,rho_) < mu_density*density0) then 
            w(ix^D,rho_) = mu_density*density0
          endif
        endif
      endif
    {end do\}

  end subroutine specialsource_usr


  !==============================================================================
  ! Purpose: Enforce additional refinement or coarsening. One can use the
  !          coordinate info in x and/or time qt=t_n and w(t_n) values w.
  !==============================================================================
  subroutine special_refine_grid(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    use mod_global_parameters

    integer, intent(in) :: igrid, level, ixI^L, ixO^L
    double precision, intent(in) :: qt, w(ixI^S,1:nw), x(ixI^S,1:ndim)
    integer, intent(inout) :: refine, coarsen

    ! fix the bottom layer to the highest level
    if (any(x(ixO^S,3)<=xprobmin3+0.3d0)) then
      refine=1
      coarsen=-1
    endif
  end subroutine special_refine_grid

  !==============================================================================
  ! Purpose:
  !   this subroutine can be used in convert, to add auxiliary variables to the
  !   converted output file, for further analysis using tecplot, paraview, ....
  !   these auxiliary values need to be stored in the nw+1:nw+nwauxio slots
  !
  !   the array normconv can be filled in the (nw+1:nw+nwauxio) range with
  !   corresponding normalization values (default value 1)
  !==============================================================================
  subroutine specialvar_output(ixI^L,ixO^L,w,x,normconv)
    use mod_global_parameters
    integer, intent(in)                :: ixI^L,ixO^L
    double precision, intent(in)       :: x(ixI^S,1:ndim)
    double precision                   :: w(ixI^S,nw+nwauxio)
    double precision                   :: normconv(0:nw+nwauxio)
    double precision                   :: tmp(ixI^S),dip(ixI^S),divb(ixI^S),B2(ixI^S)
    double precision, dimension(ixI^S,1:ndir) :: Btotal,qvec,curlvec
    integer                            :: ix^D,idirmin,idims,idir,jdir,kdir

    ! Btotal & B^2
    Btotal(ixI^S,1:ndir)=w(ixI^S,mag(1:ndir))
    B2(ixO^S)=sum((Btotal(ixO^S,:))**2,dim=ndim+1)
    ! output Alfven wave speed B/sqrt(rho)
    w(ixO^S,nw+1)=dsqrt(B2(ixO^S)/w(ixO^S,rho_))
    ! output divB1
    call get_normalized_divb(w,ixI^L,ixO^L,divb)
    w(ixO^S,nw+2)=divb(ixO^S)
    ! output the plasma beta p*2/B**2
    w(ixO^S,nw+3)=w(ixO^S,rho_)*T_corona*two/B2(ixO^S)
    ! store current
    call curlvector(Btotal,ixI^L,ixO^L,curlvec,idirmin,1,ndir)
    do idir=1,ndir
      w(ixO^S,nw+3+idir)=curlvec(ixO^S,idir)
    end do
    ! calculate Lorentz force
    qvec(ixO^S,1:ndir)=zero
    do idir=1,ndir; do jdir=1,ndir; do kdir=idirmin,3
      if(lvc(idir,jdir,kdir)/=0)then
        tmp(ixO^S)=curlvec(ixO^S,jdir)*w(ixO^S,mag(kdir))
        if(lvc(idir,jdir,kdir)==1)then
          qvec(ixO^S,idir)=qvec(ixO^S,idir)+tmp(ixO^S)
        else
          qvec(ixO^S,idir)=qvec(ixO^S,idir)-tmp(ixO^S)
        endif
      endif
    enddo; enddo; enddo
    do idir=1,ndir
      w(ixO^S,nw+3+ndir+idir)=qvec(ixO^S,idir)
    end do
    ! find magnetic dips
    !dip=0.d0
    !do idir=1,ndir
    !  call gradient(w(ixI^S,mag(3)),ixI^L,ixO^L,idir,tmp)
    !  dip(ixO^S)=dip(ixO^S)+w(ixO^S,b0_+idir)*tmp(ixO^S)
    !end do
    !where(dabs(w(ixO^S,mag(3)))<0.08d0 .and. dip(ixO^S)>=0.d0)
    !  w(ixO^S,nw+8)=1.d0
    !elsewhere
    !  w(ixO^S,nw+8)=0.d0
    !end where
  end subroutine specialvar_output

  !==============================================================================
  ! Purpose: names for special variable output
  !==============================================================================
  subroutine specialvarnames_output(varnames)
    use mod_global_parameters
    character(len=*) :: varnames

    varnames='Alfv divB beta j1 j2 j3 L1 L2 L3'
  end subroutine specialvarnames_output

  !==============================================================================
  ! Purpose: to fix the small density by a user set function
  !==============================================================================
  subroutine small_values_replace_usr(ixI^L, ixO^L, w, x)
    use mod_global_parameters

    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(inout) :: w(ixI^S, 1:nw)
    double precision, intent(in)    :: x(ixI^S, 1:ndim)
    double precision :: density0, coeff_small_density, small_density0
    integer                         :: ix^D

    coeff_small_density = 0.1
    {do ix^DB= ixO^LIM^DB\}
      if ((x(ix^D,3)-xprobmin3) <= h_trans) then
        density0=rho_photo*dexp(grav_sun*radius_sun**2/T_photo*(1.d0/radius_sun-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
      else
        if ((x(ix^D,3)-xprobmin3) <= h_trans2) then
          density0=const*exp(-(-grav_sun*radius_sun**2*(k0*radius_sun-T0)-&
                (-grav_sun)*k0*radius_sun**2*(radius_sun+(x(ix^D,3)-xprobmin3))*log(abs(radius_sun+(x(ix^D,3)-xprobmin3)))+&
               (-grav_sun*k0*radius_sun**2+(-k0*radius_sun+T0)**2)*(radius_sun+(x(ix^D,3)-xprobmin3))*&
                log(abs(T0+k0*(x(ix^D,3)-xprobmin3))))/((-k0*radius_sun+T0)**2*(radius_sun+(x(ix^D,3)-xprobmin3))))
        else
          density0=rho_tr_top2*dexp(grav_sun*radius_sun**2/T_corona*(1.d0/(radius_sun+h_trans2)-1.d0/((x(ix^D,3)-xprobmin3)+radius_sun)))
        endif
      endif
      small_density0=max(coeff_small_density*density0,small_density)
      if (w(ix^D, rho_) < small_density0) w(ix^D, rho_) = small_density0
    {enddo^D&\}

  end subroutine small_values_replace_usr

  
  !==============================================================================
  ! Purpose: user output for vtu format to paraview
  !==============================================================================
subroutine unstructuredvtkB_usr(qunit)

! user output for vtu format to paraview, binary version output, cell_corner
! not parallel, uses calc_grid_user to compute nwauxio variables
! allows renormalizing using convert factors
use mod_forest, only: Morton_start, Morton_stop, sfc_to_igrid
use mod_global_parameters
use mod_calculate_xw

integer, intent(in) ::    qunit

double precision ::  x_VTK(1:3)

double precision, dimension(ixMlo^D-1:ixMhi^D,ndim) :: xC_TMP
double precision, dimension(ixMlo^D:ixMhi^D,ndim)   :: xCC_TMP
double precision, dimension(ixMlo^D-1:ixMhi^D,ndim) :: xC
double precision, dimension(ixMlo^D:ixMhi^D,ndim)   :: xCC

double precision, dimension(ixMlo^D-1:ixMhi^D,nw+nwauxio):: wC_TMP
double precision, dimension(ixMlo^D:ixMhi^D,nw+nwauxio)  :: wCC_TMP
double precision :: normconv(0:nw+nwauxio)

integer, allocatable :: intstatus(:,:)
integer :: itag,ipe,igrid,level,icel,ixC^L,ixCC^L,Morton_no,Morton_length
integer :: nx^D,nxC^D,nc,np,VTK_type,ix^D,filenr
integer*8 :: offset

integer::  k,iw
integer::  length,lengthcc,length_coords,length_conn,length_offsets
character::  buf
character(len=80)::  filename
character(len=name_len) :: wnamei(1:nw+nwauxio),xandwnamei(1:ndim+nw+nwauxio)
character(len=1024) :: outfilehead

logical ::   fileopen,cell_corner=.true.
logical, allocatable :: Morton_aim(:),Morton_aim_p(:)
!-----------------------------------------------------------------------------

normconv=one
Morton_length=Morton_stop(npe-1)-Morton_start(0)+1
allocate(Morton_aim(Morton_start(0):Morton_stop(npe-1)))
allocate(Morton_aim_p(Morton_start(0):Morton_stop(npe-1)))
Morton_aim=.false.
Morton_aim_p=.false.
do Morton_no=Morton_start(mype),Morton_stop(mype)
  igrid=sfc_to_igrid(Morton_no)
  level=node(plevel_,igrid)
  ! we can clip parts of the grid away, select variables, levels etc.
  if(writelevel(level)) then
   ! only output a grid when fully within clipped region selected
   ! by writespshift array
   if(({rnode(rpxmin^D_,igrid)>=xprobmin^D+(xprobmax^D-xprobmin^D)&
         *writespshift(^D,1)|.and.}).and.({rnode(rpxmax^D_,igrid)&
        <=xprobmax^D-(xprobmax^D-xprobmin^D)*writespshift(^D,2)|.and.})) then
     Morton_aim_p(Morton_no)=.true.
   end if
  end if
end do
call MPI_ALLREDUCE(Morton_aim_p,Morton_aim,Morton_length,MPI_LOGICAL,MPI_LOR,icomm,ierrmpi)
select case(convert_type)
 case('vtuB','vtuBmpi')
   cell_corner=.true.
 case('vtuBCC','vtuBCCmpi','user')
   cell_corner=.false.
end select
if (mype /= 0) then
 do Morton_no=Morton_start(mype),Morton_stop(mype)
   if(.not. Morton_aim(Morton_no)) cycle
   igrid=sfc_to_igrid(Morton_no)
   call calc_x_usr(igrid,xC,xCC)
   call calc_grid_usr(qunit,igrid,xC,xCC,xC_TMP,xCC_TMP,wC_TMP,wCC_TMP,normconv,&
                     ixC^L,ixCC^L,.true.)
   itag=Morton_no
   call MPI_SEND(xC_TMP,1,type_block_xc_io, 0,itag,icomm,ierrmpi)
   if(cell_corner) then
     call MPI_SEND(wC_TMP,1,type_block_wc_io, 0,itag,icomm,ierrmpi)
   else
     call MPI_SEND(wCC_TMP,1,type_block_wcc_io, 0,itag,icomm,ierrmpi)
   endif
 end do

else
 ! mype==0
 offset=0
 
 inquire(qunit,opened=fileopen)
 if(.not.fileopen)then
   ! generate filename 
    filenr=snapshotini
    if (autoconvert) filenr=snapshotnext
   write(filename,'(a,i4.4,a)') TRIM(base_filename),filenr,".vtu"
   ! Open the file for the header part
   open(qunit,file=filename,status='replace')
 endif
 
 call getheadernames(wnamei,xandwnamei,outfilehead)
 
 ! generate xml header
 write(qunit,'(a)')'<?xml version="1.0"?>'
 write(qunit,'(a)',advance='no') '<VTKFile type="UnstructuredGrid"'
 write(qunit,'(a)')' version="0.1" byte_order="LittleEndian">'
 write(qunit,'(a)')'<UnstructuredGrid>'
 write(qunit,'(a)')'<FieldData>'
 write(qunit,'(2a)')'<DataArray type="Float32" Name="TIME" ',&
                    'NumberOfTuples="1" format="ascii">'
 write(qunit,*) real(global_time*time_convert_factor)
 write(qunit,'(a)')'</DataArray>'
 write(qunit,'(a)')'</FieldData>'
 
 ! number of cells, number of corner points, per grid.
 nx^D=ixMhi^D-ixMlo^D+1;
 nxC^D=nx^D+1;
 nc={nx^D*}
 np={nxC^D*}
 
 length=np*size_real
 lengthcc=nc*size_real
 
 length_coords=3*length
 length_conn=2**^ND*size_int*nc
 length_offsets=nc*size_int

 ! Note: using the w_write, writelevel, writespshift
 do Morton_no=Morton_start(0),Morton_stop(0)
    if(.not. Morton_aim(Morton_no)) cycle
    if(cell_corner) then
      ! we write out every grid as one VTK PIECE
      write(qunit,'(a,i7,a,i7,a)') &
         '<Piece NumberOfPoints="',np,'" NumberOfCells="',nc,'">'
      write(qunit,'(a)')'<PointData>'
      do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif

         write(qunit,'(a,a,a,i16,a)')&
             '<DataArray type="Float32" Name="',TRIM(wnamei(iw)), &
             '" format="appended" offset="',offset,'">'
         write(qunit,'(a)')'</DataArray>'
         offset=offset+length+size_int
      enddo
      write(qunit,'(a)')'</PointData>'

      write(qunit,'(a)')'<Points>'
      write(qunit,'(a,i16,a)') &
   '<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="',offset,'"/>'
      ! write cell corner coordinates in a backward dimensional loop, always 3D output
      offset=offset+length_coords+size_int
      write(qunit,'(a)')'</Points>'
    else
      ! we write out every grid as one VTK PIECE
      write(qunit,'(a,i7,a,i7,a)') &
         '<Piece NumberOfPoints="',np,'" NumberOfCells="',nc,'">'
      write(qunit,'(a)')'<CellData>'
      do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif

         write(qunit,'(a,a,a,i16,a)')&
             '<DataArray type="Float32" Name="',TRIM(wnamei(iw)), &
             '" format="appended" offset="',offset,'">'
         write(qunit,'(a)')'</DataArray>'
         offset=offset+lengthcc+size_int
      enddo
      write(qunit,'(a)')'</CellData>'

      write(qunit,'(a)')'<Points>'
      write(qunit,'(a,i16,a)') &
   '<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="',offset,'"/>'
      ! write cell corner coordinates in a backward dimensional loop, always 3D output
      offset=offset+length_coords+size_int
      write(qunit,'(a)')'</Points>'
    end if
   
    write(qunit,'(a)')'<Cells>'

    ! connectivity part
    write(qunit,'(a,i16,a)')&
      '<DataArray type="Int32" Name="connectivity" format="appended" offset="',offset,'"/>'
    offset=offset+length_conn+size_int    

    ! offsets data array
    write(qunit,'(a,i16,a)') &
      '<DataArray type="Int32" Name="offsets" format="appended" offset="',offset,'"/>'
    offset=offset+length_offsets+size_int    

    ! VTK cell type data array
    write(qunit,'(a,i16,a)') &
      '<DataArray type="Int32" Name="types" format="appended" offset="',offset,'"/>' 
    offset=offset+size_int+nc*size_int

    write(qunit,'(a)')'</Cells>'

    write(qunit,'(a)')'</Piece>'
 end do
 ! write metadata communicated from other processors
 if(npe>1)then
  do ipe=1, npe-1
    do Morton_no=Morton_start(ipe),Morton_stop(ipe)
      if(.not. Morton_aim(Morton_no)) cycle
      if(cell_corner) then
        ! we write out every grid as one VTK PIECE
        write(qunit,'(a,i7,a,i7,a)') &
           '<Piece NumberOfPoints="',np,'" NumberOfCells="',nc,'">'
        write(qunit,'(a)')'<PointData>'
        do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif

           write(qunit,'(a,a,a,i16,a)')&
               '<DataArray type="Float32" Name="',TRIM(wnamei(iw)), &
               '" format="appended" offset="',offset,'">'
           write(qunit,'(a)')'</DataArray>'
           offset=offset+length+size_int
        enddo
        write(qunit,'(a)')'</PointData>'

        write(qunit,'(a)')'<Points>'
        write(qunit,'(a,i16,a)') &
     '<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="',offset,'"/>'
        ! write cell corner coordinates in a backward dimensional loop, always 3D output
        offset=offset+length_coords+size_int
        write(qunit,'(a)')'</Points>'
      else
        ! we write out every grid as one VTK PIECE
        write(qunit,'(a,i7,a,i7,a)') &
           '<Piece NumberOfPoints="',np,'" NumberOfCells="',nc,'">'
        write(qunit,'(a)')'<CellData>'
        do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif

           write(qunit,'(a,a,a,i16,a)')&
               '<DataArray type="Float32" Name="',TRIM(wnamei(iw)), &
               '" format="appended" offset="',offset,'">'
           write(qunit,'(a)')'</DataArray>'
           offset=offset+lengthcc+size_int
        enddo
        write(qunit,'(a)')'</CellData>'

        write(qunit,'(a)')'<Points>'
        write(qunit,'(a,i16,a)') &
     '<DataArray type="Float32" NumberOfComponents="3" format="appended" offset="',offset,'"/>'
        ! write cell corner coordinates in a backward dimensional loop, always 3D output
        offset=offset+length_coords+size_int
        write(qunit,'(a)')'</Points>'
      end if
     
      write(qunit,'(a)')'<Cells>'

      ! connectivity part
      write(qunit,'(a,i16,a)')&
        '<DataArray type="Int32" Name="connectivity" format="appended" offset="',offset,'"/>'
      offset=offset+length_conn+size_int    

      ! offsets data array
      write(qunit,'(a,i16,a)') &
        '<DataArray type="Int32" Name="offsets" format="appended" offset="',offset,'"/>'
      offset=offset+length_offsets+size_int    

      ! VTK cell type data array
      write(qunit,'(a,i16,a)') &
        '<DataArray type="Int32" Name="types" format="appended" offset="',offset,'"/>' 
      offset=offset+size_int+nc*size_int

      write(qunit,'(a)')'</Cells>'

      write(qunit,'(a)')'</Piece>'
    end do
  end do
 end if

 write(qunit,'(a)')'</UnstructuredGrid>'
 write(qunit,'(a)')'<AppendedData encoding="raw">'
 close(qunit)
 open(qunit,file=filename,access='stream',form='unformatted',position='append')
 buf='_'
 write(qunit) TRIM(buf)

 do Morton_no=Morton_start(0),Morton_stop(0)
   if(.not. Morton_aim(Morton_no)) cycle
   igrid=sfc_to_igrid(Morton_no)
   call calc_x_usr(igrid,xC,xCC)
   call calc_grid_usr(qunit,igrid,xC,xCC,xC_TMP,xCC_TMP,wC_TMP,wCC_TMP,normconv,&
                  ixC^L,ixCC^L,.true.)
   do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif
     if(cell_corner) then
       write(qunit) length
       write(qunit) {(|}real(wC_TMP(ix^D,iw)*normconv(iw)),{ix^D=ixCmin^D,ixCmax^D)}
     else
       write(qunit) lengthcc
       write(qunit) {(|}real(wCC_TMP(ix^D,iw)*normconv(iw)),{ix^D=ixCCmin^D,ixCCmax^D)}
     end if
   enddo

   write(qunit) length_coords
   {do ix^DB=ixCmin^DB,ixCmax^DB \}
     x_VTK(1:3)=zero;
     x_VTK(1:ndim)=xC_TMP(ix^D,1:ndim)*normconv(0);
     do k=1,3
      write(qunit) real(x_VTK(k))
     end do
   {end do \}

   write(qunit) length_conn
   {do ix^DB=1,nx^DB\}
   {^IFONED write(qunit)ix1-1,ix1 \}
   {^IFTWOD
   write(qunit)(ix2-1)*nxC1+ix1-1, &
   (ix2-1)*nxC1+ix1,ix2*nxC1+ix1-1,ix2*nxC1+ix1
    \}
   {^IFTHREED
   write(qunit)&
   (ix3-1)*nxC2*nxC1+(ix2-1)*nxC1+ix1-1, &
   (ix3-1)*nxC2*nxC1+(ix2-1)*nxC1+ix1,&
   (ix3-1)*nxC2*nxC1+    ix2*nxC1+ix1-1,&
   (ix3-1)*nxC2*nxC1+    ix2*nxC1+ix1,&
    ix3*nxC2*nxC1+(ix2-1)*nxC1+ix1-1,&
    ix3*nxC2*nxC1+(ix2-1)*nxC1+ix1,&
    ix3*nxC2*nxC1+    ix2*nxC1+ix1-1,&
    ix3*nxC2*nxC1+    ix2*nxC1+ix1
    \}
   {end do\}

   write(qunit) length_offsets
   do icel=1,nc
     write(qunit) icel*(2**^ND)
   end do


  {^IFONED VTK_type=3 \}
  {^IFTWOD VTK_type=8 \}
  {^IFTHREED VTK_type=11 \}
   write(qunit) size_int*nc
   do icel=1,nc
     write(qunit) VTK_type
   end do
 end do
 allocate(intstatus(MPI_STATUS_SIZE,1))
 if(npe>1)then
  ixCCmin^D=ixMlo^D; ixCCmax^D=ixMhi^D;
  ixCmin^D=ixMlo^D-1; ixCmax^D=ixMhi^D;
  do ipe=1, npe-1
    do Morton_no=Morton_start(ipe),Morton_stop(ipe)
      if(.not. Morton_aim(Morton_no)) cycle
      itag=Morton_no
      call MPI_RECV(xC_TMP,1,type_block_xc_io, ipe,itag,icomm,intstatus(:,1),ierrmpi)
      if(cell_corner) then
        call MPI_RECV(wC_TMP,1,type_block_wc_io, ipe,itag,icomm,intstatus(:,1),ierrmpi)
      else
        call MPI_RECV(wCC_TMP,1,type_block_wcc_io, ipe,itag,icomm,intstatus(:,1),ierrmpi)
      end if
      do iw=1,nw+nwauxio
         if(iw<=nw) then 
            if(.not.w_write(iw)) cycle
         endif
        if(cell_corner) then
          write(qunit) length
          write(qunit) {(|}real(wC_TMP(ix^D,iw)*normconv(iw)),{ix^D=ixCmin^D,ixCmax^D)}
        else
          write(qunit) lengthcc
          write(qunit) {(|}real(wCC_TMP(ix^D,iw)*normconv(iw)),{ix^D=ixCCmin^D,ixCCmax^D)}
        end if
      enddo

      write(qunit) length_coords
      {do ix^DB=ixCmin^DB,ixCmax^DB \}
        x_VTK(1:3)=zero;
        x_VTK(1:ndim)=xC_TMP(ix^D,1:ndim)*normconv(0);
        do k=1,3
         write(qunit) real(x_VTK(k))
        end do
      {end do \}

      write(qunit) length_conn
      {do ix^DB=1,nx^DB\}
      {^IFONED write(qunit)ix1-1,ix1 \}
      {^IFTWOD
      write(qunit)(ix2-1)*nxC1+ix1-1, &
      (ix2-1)*nxC1+ix1,ix2*nxC1+ix1-1,ix2*nxC1+ix1
       \}
      {^IFTHREED
      write(qunit)&
      (ix3-1)*nxC2*nxC1+(ix2-1)*nxC1+ix1-1, &
      (ix3-1)*nxC2*nxC1+(ix2-1)*nxC1+ix1,&
      (ix3-1)*nxC2*nxC1+    ix2*nxC1+ix1-1,&
      (ix3-1)*nxC2*nxC1+    ix2*nxC1+ix1,&
       ix3*nxC2*nxC1+(ix2-1)*nxC1+ix1-1,&
       ix3*nxC2*nxC1+(ix2-1)*nxC1+ix1,&
       ix3*nxC2*nxC1+    ix2*nxC1+ix1-1,&
       ix3*nxC2*nxC1+    ix2*nxC1+ix1
       \}
      {end do\}

      write(qunit) length_offsets
      do icel=1,nc
        write(qunit) icel*(2**^ND)
      end do
      {^IFONED VTK_type=3 \}
      {^IFTWOD VTK_type=8 \}
      {^IFTHREED VTK_type=11 \}
      write(qunit) size_int*nc
      do icel=1,nc
        write(qunit) VTK_type
      end do
    end do
  end do
 end if
 close(qunit)
 open(qunit,file=filename,status='unknown',form='formatted',position='append')
 write(qunit,'(a)')'</AppendedData>'
 write(qunit,'(a)')'</VTKFile>'
 close(qunit)
 deallocate(intstatus)
end if

deallocate(Morton_aim,Morton_aim_p)
if (npe>1) then
  call MPI_BARRIER(icomm,ierrmpi)
endif

end subroutine unstructuredvtkB_usr

  !==============================================================================
  ! Purpose: 
  !==============================================================================
subroutine calc_grid_usr(qunit,igrid,xC,xCC,xC_TMP,xCC_TMP,wC_TMP,wCC_TMP,normconv,&
                     ixC^L,ixCC^L,first)

! this subroutine computes both corner as well as cell-centered values
! it handles how we do the center to corner averaging, as well as 
! whether we switch to cartesian or want primitive or conservative output,
! handling the addition of B0 in B0+B1 cases, ...
!
! the normconv is passed on to usr_aux_output for extending with
! possible normalization values for the nw+1:nw+nwauxio entries
use mod_usr_methods, only: usr_aux_output
use mod_global_parameters
use mod_limiter
use mod_physics, only: phys_energy, physics_type, phys_to_primitive
use mod_calculate_xw

integer, intent(in) :: qunit, igrid
double precision, intent(in), dimension(ixMlo^D-1:ixMhi^D,ndim) :: xC
double precision, intent(in), dimension(ixMlo^D:ixMhi^D,ndim)   :: xCC
integer :: ixC^L,ixCC^L
logical, intent(in) :: first

double precision, dimension(ixMlo^D-1:ixMhi^D,ndim) :: xC_TMP
double precision, dimension(ixMlo^D:ixMhi^D,ndim)   :: xCC_TMP
double precision, dimension(ixMlo^D-1:ixMhi^D,nw+nwauxio)   :: wC_TMP
double precision, dimension(ixMlo^D:ixMhi^D,nw+nwauxio)     :: wCC_TMP
double precision,dimension(0:nw+nwauxio),intent(out)       :: normconv 

double precision :: ldw(ixG^T), dwC(ixG^T)
double precision, dimension(ixMlo^D-1:ixMhi^D,nw+nwauxio)   :: wC
double precision, dimension(ixMlo^D:ixMhi^D,nw+nwauxio)     :: wCC
double precision, dimension(ixG^T,1:nw+nwauxio)   :: w
double precision :: dx^D
integer :: nxCC^D,idims,jxC^L,iwe
integer :: nx^D, nxC^D, ix^D, ix, iw, level, idir
logical, save :: subfirst=.true.
double precision   :: bxx,byy,bzz,bx1,by1,bz1,bx2,by2,bz2

!-----------------------------------------------------------------------------
ixCmin^D=ixMlo^D-1; ixCmax^D=ixMhi^D; ! Corner indices
ixCCmin^D=ixMlo^D; ixCCmax^D=ixMhi^D; ! Center indices

nx^D=ixMhi^D-ixMlo^D+1;
level=node(plevel_,igrid)
dx^D=dx(^D,level);

normconv(0) = length_convert_factor
normconv(1:nw) = w_convert_factor

w(ixG^T,1:nw)=ps(igrid)%w(ixG^T,1:nw)

if (nwextra>0) then
 ! here we actually fill the ghost layers for the nwextra variables using 
 ! continuous extrapolation (as these values do not exist normally in ghost cells)
 do idims=1,ndim
  select case(idims)
   {case(^D)
     jxCmin^DD=ixGhi^D+1-nghostcells^D%jxCmin^DD=ixGlo^DD;
     jxCmax^DD=ixGhi^DD;
     do ix^D=jxCmin^D,jxCmax^D
         w(ix^D^D%jxC^S,nw-nwextra+1:nw) = w(jxCmin^D-1^D%jxC^S,nw-nwextra+1:nw)
     end do 
     jxCmin^DD=ixGlo^DD;
     jxCmax^DD=ixGlo^D-1+nghostcells^D%jxCmax^DD=ixGhi^DD;
     do ix^D=jxCmin^D,jxCmax^D
         w(ix^D^D%jxC^S,nw-nwextra+1:nw) = w(jxCmax^D+1^D%jxC^S,nw-nwextra+1:nw)
     end do \}
  end select
 end do
end if

! next lines needed when usr_aux_output uses gradients
! and later on when dwlimiter2 is used 
^D&dxlevel(^D)=rnode(rpdx^D_,igrid);
if(nwauxio>0)then
  ! auxiliary io variables can be computed and added by user
  ! next few lines ensure correct usage of routines like divvector etc
  ! default (no) normalization for auxiliary variables
  normconv(nw+1:nw+nwauxio)=one

  if (.not. associated(usr_aux_output)) then
     call mpistop("usr_aux_output not defined")
  else
     call usr_aux_output(ixG^LL,ixM^LL^LADD1,w,ps(igrid)%x,normconv)
  end if
endif

! In case primitives to be saved: use primitive subroutine
!  extra layer around mesh only needed when storing corner values and averaging
if(saveprim.and.first) call phys_to_primitive(ixG^LL,ixM^LL^LADD1,w(ixG^T,1:nw),ps(igrid)%x)

if(B0field) then
! B0+B1 split handled here
  if(.not.saveprim.and.phys_energy) then
    w(ixG^T,iw_e)=w(ixG^T,iw_e)+0.5d0*sum(ps(igrid)%B0(ixG^T,:,0)**2,dim=ndim+1) &
          + sum(w(ixG^T,iw_mag(:))*ps(igrid)%B0(ixG^T,:,0),dim=ndim+1)
  end if
  w(ixG^T,iw_mag(:))=w(ixG^T,iw_mag(:))+ps(igrid)%B0(ixG^T,:,0)
end if

! rotate the magentic field vectors from the local Cartesian coordinates to a physical coordinate system
  do ix3=ixCCmin3,ixCCmax3
    do ix2=ixCCmin2,ixCCmax2
      do ix1=ixCCmin1,ixCCmax1
          bxx = w(ix1,ix2,ix3,mag(3))
          byy = w(ix1,ix2,ix3,mag(1))
          bzz = w(ix1,ix2,ix3,mag(2))
          bx1 = bxx*cos(lat00)-bzz*sin(lat00)
          by1 = byy
          bz1 = bxx*sin(lat00)+bzz*cos(lat00)

          bx2 = bx1*cos(phi00) - by1*sin(phi00)
          by2 = bx1*sin(phi00) + by1*cos(phi00)
          bz2 = bz1

          bx1 = bx2*cos(B00)+bz2*sin(B00)
          by1 = by2
          bz1 =-bx2*sin(B00)+bz2*cos(B00)
          
          w(ix1,ix2,ix3,mag(1))=bx1
          w(ix1,ix2,ix3,mag(2))=by1
          w(ix1,ix2,ix3,mag(3))=bz1
      end do
    end do
  end do

! compute the cell-center values for w first
! cell center values obtained from mere copy
wCC(ixCC^S,:)=w(ixCC^S,:)

! compute the corner values for w now by averaging

if(slab) then
   ! for slab symmetry: no geometrical info required
   do iw=1,nw+nwauxio
     {do ix^DB=ixCmin^DB,ixCmax^DB\}
        wC(ix^D,iw)=sum(w(ix^D:ix^D+1,iw))/dble(2**ndim)
     {end do\}
   end do
else
   do iw=1,nw+nwauxio
     {do ix^DB=ixCmin^DB,ixCmax^DB\}
       wC(ix^D,iw)=sum(w(ix^D:ix^D+1,iw)*ps(igrid)%dvolume(ix^D:ix^D+1)) &
                /sum(ps(igrid)%dvolume(ix^D:ix^D+1))
     {end do\}
   end do
endif

if(nocartesian) then
  ! keep the coordinate and vector components
  xC_TMP(ixC^S,1:ndim)          = xC(ixC^S,1:ndim)
  wC_TMP(ixC^S,1:nw+nwauxio)    = wC(ixC^S,1:nw+nwauxio)
  xCC_TMP(ixCC^S,1:ndim)        = xCC(ixCC^S,1:ndim)
  wCC_TMP(ixCC^S,1:nw+nwauxio)  = wCC(ixCC^S,1:nw+nwauxio)
else
  ! do all conversions to cartesian coordinates and vector components
  ! start for the corner values
  call to_cartesian(xC_TMP,wC_TMP,ixC^L,xC,wC)
  ! then cell center values
  call to_cartesian(xCC_TMP,wCC_TMP,ixCC^L,xCC,wCC)
endif

! Warning: differentiate between idl/idlCC/tecplot/tecplotCC/vtu(B)/vtu(B)CC
if(nwaux>0 .and. mype==0 .and. first.and.subfirst) then
  ! when corner values are computed and auxiliaries present: warn!
  if(convert_type=='idl'.or.convert_type=='tecplot' &
   .or.convert_type=='vtu'.or.convert_type=='vtuB') &
      write(*,*) 'Warning: also averaged auxiliaries within calc_grid'
  subfirst=.false.
endif

end subroutine calc_grid_usr

  !==============================================================================
  ! Purpose: 
  !==============================================================================
  subroutine calc_x_usr(igrid,xC,xCC)
  use mod_global_parameters

  integer, intent(in)               :: igrid
  double precision, intent(out)     :: xC(ixMlo^D-1:ixMhi^D,ndim)
  double precision, intent(out)     :: xCC(ixMlo^D:ixMhi^D,ndim)
  ! .. local ..
  integer                           :: ixC^L, ixCC^L, idims, level, ix^D
  double precision   :: phi11,theta11,r11,rr,x11,y11,z11,x22,y22,z22

  level=node(plevel_,igrid)

  ! coordinates of cell centers
  xCC(ixM^T,:)=ps(igrid)%x(ixM^T,:)

  ! We want to convert the local Cartesian coordinates to a physical Cartesian
  ! coordiantes, whose x-axis is towards the observer, y-axis to the right, and
  ! z-axis to the upward. At the middle point, the bottom of the local Cartesian 
  ! box is tagent to the point (SRadius, theta0, phi0) in the physical one.
  ! Local x, y, z are towards the westward, northward, and radial directions.

  ixCCmin^D=ixMlo^D; ixCCmax^D=ixMhi^D; ! coordinates of cell centers
  do ix3=ixCCmin3,ixCCmax3
    do ix2=ixCCmin2,ixCCmax2
      do ix1=ixCCmin1,ixCCmax1
       x11 = xCC(ix1,ix2,ix3,1)
       y11 = xCC(ix1,ix2,ix3,2)
       z11 = xCC(ix1,ix2,ix3,3)
       phi11 = atan((x11-x00)/(radius_sun+z11))
       r11 = sqrt((radius_sun+z11)**2 + (x11-x00)**2)
       theta11 = atan((y11-y00)/r11)
       rr = sqrt(r11**2 + (y11-y00)**2)
       x22 = rr*cos(theta11)*cos(phi11)
       y22 = rr*cos(theta11)*sin(phi11)
       z22 = rr*sin(theta11)

       x11 = cos(lat00)*x22 - sin(lat00)*z22
       y11 = y22
       z11 = sin(lat00)*x22 + cos(lat00)*z22       

       x22 = cos(phi00)*x11 - sin(phi00)*y11
       y22 = sin(phi00)*x11 + cos(phi00)*y11
       z22 = z11

       x11 = cos(B00)*x22 + sin(B00)*z22
       y11 = y22
       z11 =-sin(B00)*x22 + cos(B00)*z22 
       xCC(ix1,ix2,ix3,1) = x11
       xCC(ix1,ix2,ix3,2) = y11
       xCC(ix1,ix2,ix3,3) = z11
      end do
    end do
  end do

  ! coordinates of cell corners
  ixCmin^D=ixMlo^D-1; ixCmax^D=ixMhi^D;
  if(slab)then
     !do idims=1,ndim
     !  xC(ixC^S,idims)=ps(igrid)%x(ixC^S,idims)+0.5d0*dx(idims,level)
     !end do
    do ix3=ixCmin3,ixCmax3
     do ix2=ixCmin2,ixCmax2
      do ix1=ixCmin1,ixCmax1
       x11 = ps(igrid)%x(ix^D,1)+0.5d0*dx(1,level)
       y11 = ps(igrid)%x(ix^D,2)+0.5d0*dx(2,level)
       z11 = ps(igrid)%x(ix^D,3)+0.5d0*dx(3,level)
       phi11 = atan((x11-x00)/(radius_sun+z11))
       r11 = sqrt((radius_sun+z11)**2 + (x11-x00)**2)
       theta11 = atan((y11-y00)/r11)
       rr = sqrt(r11**2 + (y11-y00)**2)
       x22 = rr*cos(theta11)*cos(phi11)
       y22 = rr*cos(theta11)*sin(phi11)
       z22 = rr*sin(theta11)

       x11 = cos(lat00)*x22 - sin(lat00)*z22
       y11 = y22
       z11 = sin(lat00)*x22 + cos(lat00)*z22       

       x22 = cos(phi00)*x11 - sin(phi00)*y11
       y22 = sin(phi00)*x11 + cos(phi00)*y11
       z22 = z11

       x11 = cos(B00)*x22 + sin(B00)*z22
       y11 = y22
       z11 =-sin(B00)*x22 + cos(B00)*z22 
       xC(ix1,ix2,ix3,1) = x11
       xC(ix1,ix2,ix3,2) = y11
       xC(ix1,ix2,ix3,3) = z11
      end do
     end do
    end do
  else
     ! for any non-cartesian or stretched coordinate (allow multiple stretched directions)
    do ix3=ixCmin3,ixCmax3
     do ix2=ixCmin2,ixCmax2
      do ix1=ixCmin1,ixCmax1
       x11 = ps(igrid)%x(ix^D,1)+0.5d0*ps(igrid)%dx(ix^D,1)
       y11 = ps(igrid)%x(ix^D,2)+0.5d0*ps(igrid)%dx(ix^D,2)
       z11 = ps(igrid)%x(ix^D,3)+0.5d0*ps(igrid)%dx(ix^D,3)
       phi11 = atan((x11-x00)/(radius_sun+z11))
       r11 = sqrt((radius_sun+z11)**2 + (x11-x00)**2)
       theta11 = atan((y11-y00)/r11)
       rr = sqrt(r11**2 + (y11-y00)**2)
       x22 = rr*cos(theta11)*cos(phi11)
       y22 = rr*cos(theta11)*sin(phi11)
       z22 = rr*sin(theta11)

       x11 = cos(lat00)*x22 - sin(lat00)*z22
       y11 = y22
       z11 = sin(lat00)*x22 + cos(lat00)*z22       

       x22 = cos(phi00)*x11 - sin(phi00)*y11
       y22 = sin(phi00)*x11 + cos(phi00)*y11
       z22 = z11

       x11 = cos(B00)*x22 + sin(B00)*z22
       y11 = y22
       z11 =-sin(B00)*x22 + cos(B00)*z22 
       xC(ix1,ix2,ix3,1) = x11
       xC(ix1,ix2,ix3,2) = y11
       xC(ix1,ix2,ix3,3) = z11
      end do
     end do
    end do
  endif

  end subroutine calc_x_usr  


end module mod_usr
