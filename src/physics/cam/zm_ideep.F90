!===============================================================================
! zm_ideep.F90  (CAM6-integrated, self-sufficient version)
!
! Trimmed extraction from the Zhang-McFarlane (ZM) deep convection scheme
! (zm_conv.F90) that computes ONLY "ideep": the list of grid columns in
! which the ZM trigger condition for deep convection
! (CAPE > CAPELMT), gathered into a compact index array, together with the
! count of triggered columns (lengath) and each column's CAPE.
!
! This version merges in everything that zm_conv_intr.F90 and
! convect_deep.F90 normally do to get zm_convr ready to run, so that
! compute_ideep is callable by yog_intr.F90
!
! Physics kept (unmodified logic, just re-hosted here):
!   - pressure/height setup
!   - PBL-top level diagnosis
!   - dilute (entraining-plume) parcel ascent and CAPE calculation
!     following Raymond and Blyth (1992): buoyan_dilute / parcel_dilute /
!     entropy / ientropy -- the parcel model used by default in modern CAM
!     (i.e. whenever cam_physpkg_is('cam3') is false in the original file)
!   - the ideep/lengath gather/trigger step
!
!===============================================================================
module zm_ideep

  use shr_kind_mod,    only: r8 => shr_kind_r8
  use spmd_utils,      only: masterproc
  use ppgrid,          only: pcols, pver, pverp
  use physconst,       only: cpair, epsilo, gravit, latice, latvap, tmelt, rair, &
                              cpwv, cpliq, rh2o
  use cam_abortutils,  only: endrun
  use cam_logfile,     only: iulog

  implicit none
  save
  private

  public :: r8, pcols, pver, pverp, capelmt
  public :: zm_ideep_readnl
  public :: zm_ideep_init
  public :: compute_ideep

  real(r8) :: capelmt    = 70._r8    ! CAPE threshold (J/kg) for deep convection trigger;
                                      ! overwritten by zm_ideep_readnl if that's called
  real(r8) :: tiedke_add = 0.5_r8    ! parcel buoyancy offset (K); overwritten by
                                      ! zm_ideep_readnl if that's called
  real(r8) :: dmpdz      = -1.e-3_r8 ! entrainment rate (/m); overwritten by
                                      ! zm_ideep_readnl if that's called

  real(r8) :: rl, cpres, rgrav, rgas, grav, tfreez, eps1
  integer  :: limcnv     ! top interface level limit for convection
  integer  :: num_cin = 1 ! # negative-buoyancy regions allowed before CAPE integration
                          ! stops; overwritten by zm_ideep_readnl if that's called

  ! cached physics-buffer field indices (set once by zm_ideep_init)
  integer :: pblh_idx  = -1
  integer :: tpert_idx = -1

contains

  !-----------------------------------------------------------------------
  subroutine zm_ideep_readnl(nlfile)
!-----------------------------------------------------------------------
! Reads zmconv_num_cin from the SAME "zmconv_nl" namelist group that the
! real ZM scheme's zm_conv_intr
!-----------------------------------------------------------------------
    use spmd_utils,      only: mpicom, masterprocid, mpi_integer, mpi_real8
    use namelist_utils,  only: find_group_name
    use units,           only: getunit, freeunit

    character(len=*), intent(in) :: nlfile  ! filepath for file containing namelist input

    integer :: unitn, ierr
    character(len=*), parameter :: subname = 'zm_ideep_readnl'

    ! zm_ideep only uses zmconv_num_cin, but a Fortran namelist read fails
    ! if the group in atm_in contains a variable that isn't in the local
    ! namelist's variable list -- so this local declaration must mirror
    ! zm_conv_intr.F90's full zmconv_nl variable list (this CAM checkout's
    ! version of it) even though only zmconv_num_cin's value is kept.
    real(r8) :: zmconv_c0_lnd, zmconv_c0_ocn, zmconv_ke, zmconv_ke_lnd, &
                zmconv_momcu, zmconv_momcd
    integer  :: zmconv_num_cin
    real(r8) :: zmconv_dmpdz, zmconv_tiedtke_add, zmconv_capelmt, &
                zmconv_parcel_hscale, zmconv_tau
    logical  :: zmconv_parcel_pbl

    namelist /zmconv_nl/ zmconv_c0_lnd, zmconv_c0_ocn, zmconv_num_cin, &
                         zmconv_ke, zmconv_ke_lnd,  &
                         zmconv_momcu, zmconv_momcd, &
                         zmconv_dmpdz, zmconv_tiedtke_add, zmconv_capelmt, &
                         zmconv_parcel_pbl, zmconv_parcel_hscale, zmconv_tau

    zmconv_num_cin     = num_cin      ! preserve current defaults if group/vars are absent
    zmconv_dmpdz       = dmpdz
    zmconv_tiedtke_add = tiedke_add
    zmconv_capelmt     = capelmt

    if (masterproc) then
       unitn = getunit()
       open( unitn, file=trim(nlfile), status='old' )
       call find_group_name(unitn, 'zmconv_nl', status=ierr)
       if (ierr == 0) then
          read(unitn, zmconv_nl, iostat=ierr)
          if (ierr /= 0) then
             call endrun(subname // ':: ERROR reading namelist')
          end if
       end if
       close(unitn)
       call freeunit(unitn)
    end if

    call mpi_bcast(zmconv_num_cin, 1, mpi_integer, masterprocid, mpicom, ierr)
    if (ierr /= 0) call endrun("zm_ideep_readnl: FATAL: mpi_bcast: zmconv_num_cin")
    call mpi_bcast(zmconv_dmpdz, 1, mpi_real8, masterprocid, mpicom, ierr)
    if (ierr /= 0) call endrun("zm_ideep_readnl: FATAL: mpi_bcast: zmconv_dmpdz")
    call mpi_bcast(zmconv_tiedtke_add, 1, mpi_real8, masterprocid, mpicom, ierr)
    if (ierr /= 0) call endrun("zm_ideep_readnl: FATAL: mpi_bcast: zmconv_tiedtke_add")
    call mpi_bcast(zmconv_capelmt, 1, mpi_real8, masterprocid, mpicom, ierr)
    if (ierr /= 0) call endrun("zm_ideep_readnl: FATAL: mpi_bcast: zmconv_capelmt")

    num_cin    = zmconv_num_cin
    dmpdz      = zmconv_dmpdz
    tiedke_add = zmconv_tiedtke_add
    capelmt    = zmconv_capelmt

  end subroutine zm_ideep_readnl

  !-----------------------------------------------------------------------
  subroutine zm_ideep_init()
!-----------------------------------------------------------------------
! Self-contained replacement for the parts of zm_conv_intr::zm_conv_init
! (+ zm_conv::zm_convi) that compute_ideep needs
!-----------------------------------------------------------------------
    use pmgrid,          only: plev, plevp
    use ref_pres,        only: pref_edge
    use physics_buffer,  only: pbuf_get_index

    integer :: k

    tfreez = tmelt
    eps1   = epsilo
    rl     = latvap
    cpres  = cpair
    rgrav  = 1._r8/gravit
    rgas   = rair
    grav   = gravit

    ! Limit deep convection to regions below 40 mb -- identical logic to
    ! zm_conv_init in zm_conv_intr.F90.
    limcnv = 0
    if (pref_edge(1) >= 4.e3_r8) then
       limcnv = 1
    else
       do k = 1,plev
          if (pref_edge(k) < 4.e3_r8 .and. pref_edge(k+1) >= 4.e3_r8) then
             limcnv = k
             exit
          end if
       end do
       if (limcnv == 0) limcnv = plevp
    end if

    pblh_idx  = pbuf_get_index('pblh')
    tpert_idx = pbuf_get_index('tpert')

    if (masterproc) then
       write(iulog,*) 'ZM_IDEEP_INIT: deep convection trigger capped at intfc ', limcnv, &
            ' which is ', pref_edge(limcnv), ' pascals'
       write(iulog,*) 'ZM_IDEEP_INIT: num_cin ', num_cin
    end if

  end subroutine zm_ideep_init

  !-----------------------------------------------------------------------
  subroutine compute_ideep(lchnk, ncol, t, qh, pap, paph, zm, geos, zi, &
                            pbuf, ideep, lengath, cape, lel)
!-----------------------------------------------------------------------
! Purpose:
!   Determine which columns trigger ZM deep convection (ideep) and how
!   many (lengath), by running the dilute entraining-plume parcel ascent
!   and testing CAPE(i) > capelmt. Reproduces the trigger logic in
!   zm_convr (zm_conv.F90) up to, and including, the ideep gather step;
!   everything downstream of that step has been removed.
!
! input arguments
!-----------------------------------------------------------------------
    use physics_buffer, only: physics_buffer_desc, pbuf_get_field

    integer,  intent(in) :: lchnk                  ! chunk identifier
    integer,  intent(in) :: ncol                    ! number of columns (<= pcols)
    real(r8), intent(in) :: t(pcols,pver)           ! temperature (K), mid-layer
    real(r8), intent(in) :: qh(pcols,pver)          ! specific humidity (kg/kg), mid-layer
    real(r8), intent(in) :: pap(pcols,pver)         ! pressure (Pa), mid-layer
    real(r8), intent(in) :: paph(pcols,pverp)       ! pressure (Pa), interfaces
    real(r8), intent(in) :: zm(pcols,pver)          ! height above surface (m), mid-layer
    real(r8), intent(in) :: geos(pcols)             ! surface geopotential (m2/s2)
    real(r8), intent(in) :: zi(pcols,pverp)         ! height above surface (m), interfaces
    type(physics_buffer_desc), pointer :: pbuf(:)   ! physics buffer for this chunk

! output arguments
    integer,  intent(out) :: ideep(pcols)           ! column indices of triggered (gathered) points
    integer,  intent(out) :: lengath                 ! number of triggered columns
    real(r8), intent(out) :: cape(pcols)             ! CAPE (J/kg) for every column (0 where untriggered)
    integer,  intent(out) :: lel(pcols)              ! level of neutral buoyancy

! local work arrays (mirrors the relevant subset of zm_convr's work fields)
    real(r8), pointer :: pblh(:)                    ! PBL height (m), from pbuf
    real(r8), pointer :: tpert(:)                   ! PBL temperature perturbation (K), from pbuf
    real(r8) :: zs(pcols)
    real(r8) :: p(pcols,pver), z(pcols,pver), q(pcols,pver)
    real(r8) :: zf(pcols,pverp), pf(pcols,pverp)
    real(r8) :: tp(pcols,pver), qstp(pcols,pver)
    real(r8) :: tl(pcols), pblt(pcols)
    integer  :: lcl(pcols), lon(pcols), maxi(pcols)
    integer  :: i, k, msg

    if (pblh_idx < 0 .or. tpert_idx < 0) then
       call endrun('compute_ideep: zm_ideep_init must be called once before compute_ideep '// &
                    '(pblh_idx/tpert_idx are not set)')
    end if
    call pbuf_get_field(pbuf, pblh_idx,  pblh)
    call pbuf_get_field(pbuf, tpert_idx, tpert)

    msg = limcnv - 1   ! number of missing moisture levels at the top of the model

    ! calculate local pressure (mb) and height (m) for interface/mid-layer locations
    do i = 1,ncol
       zs(i) = geos(i)*rgrav
       pf(i,pver+1) = paph(i,pver+1)*0.01_r8
       zf(i,pver+1) = zi(i,pver+1) + zs(i)
    end do
    do k = 1,pver
       do i = 1,ncol
          p(i,k)  = pap(i,k)*0.01_r8
          pf(i,k) = paph(i,k)*0.01_r8
          z(i,k)  = zm(i,k) + zs(i)
          zf(i,k) = zi(i,k) + zs(i)
       end do
    end do

    ! PBL-top level index
    do i = 1,ncol
       pblt(i) = real(pver, r8)
    end do
    do k = pver-1,msg+1,-1
       do i = 1,ncol
          if (abs(z(i,k)-zs(i)-pblh(i)) < (zf(i,k)-zf(i,k+1))*0.5_r8) pblt(i) = real(k, r8)
       end do
    end do

    do k = 1,pver
       do i = 1,ncol
          q(i,k) = qh(i,k)
       end do
    end do

    ! dilute entraining-plume parcel ascent -> cape, lcl, lel, maxi
    call buoyan_dilute(lchnk, ncol, q, t, p, z, pf, tp, qstp, tl, cape, &
                        pblt, lcl, lel, lon, maxi, rgas, grav, cpres, msg, tpert)

    ! trigger test: cape > capelmt => deep convection diagnosed in column i
    lengath = 0
    ideep   = 0
    do i = 1,ncol
       if (cape(i) > capelmt) then
          lengath = lengath + 1
          ideep(lengath) = i
       end if
    end do

  end subroutine compute_ideep

  !-----------------------------------------------------------------------
  subroutine buoyan_dilute(lchnk, ncol, q, t, p, z, pf, tp, qstp, tl, cape, &
                            pblt, lcl, lel, lon, mx, rd, grav_in, cp_in, msg, tpert)
!-----------------------------------------------------------------------
! Purpose:
!   Calculates CAPE, the lifting condensation level, and the convective
!   top where buoyancy first becomes non-positive, using a simple
!   constant-entrainment-rate plume model (dilute ascent).
!
!-----------------------------------------------------------------------
    integer,  intent(in) :: lchnk, ncol
    real(r8), intent(in) :: q(pcols,pver), t(pcols,pver), p(pcols,pver), z(pcols,pver)
    real(r8), intent(in) :: pf(pcols,pverp)
    real(r8), intent(in) :: pblt(pcols)
    real(r8), intent(in) :: tpert(pcols)
    real(r8), intent(in) :: rd, grav_in, cp_in
    integer,  intent(in) :: msg

    real(r8), intent(out) :: tp(pcols,pver), qstp(pcols,pver)
    real(r8), intent(out) :: tl(pcols), cape(pcols)
    integer,  intent(out) :: lcl(pcols), lel(pcols), lon(pcols), mx(pcols)

    real(r8) :: capeten(pcols,5), tv(pcols,pver), tpv(pcols,pver), buoy(pcols,pver)
    real(r8) :: pl(pcols), hmax(pcols), hmn(pcols)
    logical  :: plge600(pcols)
    integer  :: knt(pcols), lelten(pcols,5)
    integer  :: i, k, n

    do n = 1,5
       do i = 1,ncol
          lelten(i,n)  = pver
          capeten(i,n) = 0._r8
       end do
    end do

    do i = 1,ncol
       lon(i)  = pver
       knt(i)  = 0
       lel(i)  = pver
       mx(i)   = lon(i)
       cape(i) = 0._r8
       hmax(i) = 0._r8
    end do

    tp(:ncol,:)   = t(:ncol,:)
    qstp(:ncol,:) = q(:ncol,:)
    tv(:ncol,:)   = t(:ncol,:) * (1._r8+1.608_r8*q(:ncol,:)) / (1._r8+q(:ncol,:))
    tpv(:ncol,:)  = tv(:ncol,:)
    buoy(:ncol,:) = 0._r8

    ! set "launching" level (mx) to be at maximum moist static energy;
    ! search for this level stops at the planetary boundary layer top.
    do k = pver,msg+1,-1
       do i = 1,ncol
          hmn(i) = cp_in*t(i,k) + grav_in*z(i,k) + rl*q(i,k)
          if (k >= nint(pblt(i)) .and. k <= lon(i) .and. hmn(i) > hmax(i)) then
             hmax(i) = hmn(i)
             mx(i) = k
          end if
       end do
    end do

    ! LCL initialized at the launch level; parcel_dilute refines it to the
    ! first level where the entraining parcel becomes saturated.
    do i = 1,ncol
       lcl(i) = mx(i)
       tl(i)  = t(i,mx(i))
       pl(i)  = p(i,mx(i))
    end do

    call parcel_dilute(lchnk, ncol, msg, mx, p, t, q, tpert, tp, tpv, qstp, pl, tl, lcl)

    ! if lcl is above the nominal level of non-divergence (600 mb), no
    ! deep convection is permitted (cape retains its initialized value of 0)
    do i = 1,ncol
       plge600(i) = pl(i) >= 600._r8
    end do

    ! main buoyancy calculation
    do k = pver,msg+1,-1
       do i = 1,ncol
          if (k <= mx(i) .and. plge600(i)) then
             tv(i,k)   = t(i,k) * (1._r8+1.608_r8*q(i,k)) / (1._r8+q(i,k))
             buoy(i,k) = tpv(i,k) - tv(i,k) + tiedke_add
          else
             qstp(i,k) = q(i,k)
             tp(i,k)   = t(i,k)
             tpv(i,k)  = tv(i,k)
          end if
       end do
    end do

    do k = msg+2,pver
       do i = 1,ncol
          if (k < lcl(i) .and. plge600(i)) then
             if (buoy(i,k+1) > 0._r8 .and. buoy(i,k) <= 0._r8) then
                knt(i) = min(num_cin, knt(i)+1)
                lelten(i,knt(i)) = k
             end if
          end if
       end do
    end do

    ! calculate convective available potential energy (cape)
    do n = 1,num_cin
       do k = msg+1,pver
          do i = 1,ncol
             if (plge600(i) .and. k <= mx(i) .and. k > lelten(i,n)) then
                capeten(i,n) = capeten(i,n) + rd*buoy(i,k)*log(pf(i,k+1)/pf(i,k))
             end if
          end do
       end do
    end do

    ! find maximum cape from all tentative capes for one sounding
    do n = 1,num_cin
       do i = 1,ncol
          if (capeten(i,n) > cape(i)) then
             cape(i) = capeten(i,n)
             lel(i)  = lelten(i,n)
          end if
       end do
    end do

    ! lower bound on cape for diagnostic purposes
    do i = 1,ncol
       cape(i) = max(cape(i), 0._r8)
    end do

  end subroutine buoyan_dilute

  !-----------------------------------------------------------------------
  subroutine parcel_dilute(lchnk, ncol, msg, klaunch, p, t, q, tpert, tp, tpv, qstp, pl, tl, lcl)
!-----------------------------------------------------------------------
! Purpose:
!   Determine parcel temperature (tp) and saturated mixing ratio (qstp)
!   for a constant-entrainment-rate plume launched from klaunch(i), with
!   condensate loss (rainout) and freezing latent-heat release included.
!
! Reproduced unchanged from "parcel_dilute" in zm_conv.F90, with the
! optional convective-organization (zm_org) entrainment modifier removed.
!-----------------------------------------------------------------------
    integer, intent(in) :: lchnk, ncol, msg
    integer, intent(in) :: klaunch(pcols)

    real(r8), intent(in) :: p(pcols,pver), t(pcols,pver), q(pcols,pver)
    real(r8), intent(in) :: tpert(pcols)

    real(r8), intent(inout) :: tp(pcols,pver), qstp(pcols,pver)
    real(r8), intent(inout) :: tl(pcols), pl(pcols)
    integer,  intent(inout) :: lcl(pcols)

    real(r8), intent(out) :: tpv(pcols,pver)

    real(r8) :: tmix(pcols,pver), qtmix(pcols,pver), qsmix(pcols,pver), smix(pcols,pver)
    real(r8) :: xsh2o(pcols,pver), ds_xsh2o(pcols,pver), ds_freeze(pcols,pver)

    real(r8) :: mp(pcols), qtp(pcols), sp(pcols)
    real(r8) :: sp0(pcols), qtp0(pcols), mp0(pcols)

    real(r8) :: lwmax, dmpdp, dpdz, dzdp
    real(r8) :: senv, qtenv, penv, tenv, new_s, new_q, dp, tfguess, tscool
    real(r8) :: qxsk, qxskp1, dsdp, dqtdp, dqxsdp, slcl, qtlcl, qslcl

    integer :: rcall, nit_lheat, i, k, ii

    nit_lheat = 2          ! iterations for ds,dq changes from condensation/freezing
    lwmax  = 1.e-3_r8       ! max condensate held in cloud before rainout
    tscool = 0.0_r8         ! temperature at which water loading freezes in the cloud

    qtmix = 0._r8;  smix = 0._r8
    qtp0  = 0._r8;  sp0  = 0._r8;  mp0 = 0._r8
    qtp   = 0._r8;  sp   = 0._r8;  mp  = 0._r8
    new_q = 0._r8;  new_s = 0._r8

    ! **** entrainment loop: build up the mixed parcel's s and qt profile ****
    do k = pver,msg+1,-1
       do i = 1,ncol

          ! initialize parcel values at launch level
          if (k == klaunch(i)) then
             qtp0(i) = q(i,k)
             sp0(i)  = entropy(t(i,k), p(i,k), qtp0(i))
             mp0(i)  = 1._r8
             smix(i,k)  = sp0(i)
             qtmix(i,k) = qtp0(i)
             tfguess = t(i,k)
             rcall = 1
             call ientropy(rcall, i, lchnk, smix(i,k), p(i,k), qtmix(i,k), tmix(i,k), qsmix(i,k), tfguess)
          end if

          ! entraining levels
          if (k < klaunch(i)) then

             dp    = (p(i,k)-p(i,k+1))
             qtenv = 0.5_r8*(q(i,k)+q(i,k+1))
             tenv  = 0.5_r8*(t(i,k)+t(i,k+1))
             penv  = 0.5_r8*(p(i,k)+p(i,k+1))
             senv  = entropy(tenv, penv, qtenv)

             dpdz  = -(penv*grav)/(rgas*tenv)   ! mb/m since p in mb
             dzdp  = 1._r8/dpdz                  ! m/mb
             dmpdp = dmpdz*dzdp                  ! /mb fractional entrainment

             sp(i)  = sp(i)  - dmpdp*dp*senv
             qtp(i) = qtp(i) - dmpdp*dp*qtenv
             mp(i)  = mp(i)  - dmpdp*dp

             smix(i,k)  = (sp0(i)  + sp(i))  / (mp0(i) + mp(i))
             qtmix(i,k) = (qtp0(i) + qtp(i)) / (mp0(i) + mp(i))

             tfguess = tmix(i,k+1)
             rcall = 2
             call ientropy(rcall, i, lchnk, smix(i,k), p(i,k), qtmix(i,k), tmix(i,k), qsmix(i,k), tfguess)

             ! first level (ascending) where qsmix <= qtmix => this is the LCL
             if (qsmix(i,k) <= qtmix(i,k) .and. qsmix(i,k+1) > qtmix(i,k+1)) then
                lcl(i) = k
                qxsk   = qtmix(i,k)   - qsmix(i,k)
                qxskp1 = qtmix(i,k+1) - qsmix(i,k+1)
                dqxsdp = (qxsk - qxskp1)/dp
                pl(i)  = p(i,k+1) - qxskp1/dqxsdp     ! pressure of actual lcl
                dsdp   = (smix(i,k)  - smix(i,k+1))/dp
                dqtdp  = (qtmix(i,k) - qtmix(i,k+1))/dp
                slcl   = smix(i,k+1)  + dsdp *(pl(i)-p(i,k+1))
                qtlcl  = qtmix(i,k+1) + dqtdp*(pl(i)-p(i,k+1))

                tfguess = tmix(i,k)
                rcall = 3
                call ientropy(rcall, i, lchnk, slcl, pl(i), qtlcl, tl(i), qslcl, tfguess)
             end if

          end if

       end do
    end do

    ! **** precipitation / freezing loop: iterate for accuracy ****
    xsh2o     = 0._r8
    ds_xsh2o  = 0._r8
    ds_freeze = 0._r8

    do k = pver,msg+1,-1
       do i = 1,ncol

          if (k == klaunch(i)) then
             ! parcel values at launch level: assume no liquid water
             tp(i,k)   = tmix(i,k)
             qstp(i,k) = q(i,k)
             tpv(i,k)  = (tp(i,k)+tpert(i)) * (1._r8+1.608_r8*qstp(i,k)) / (1._r8+qstp(i,k))
          end if

          if (k < klaunch(i)) then

             do ii = 0,nit_lheat-1

                ! rain (xsh2o) is excess condensate, bar lwmax (accumulated loss from qtmix)
                xsh2o(i,k) = max(0._r8, qtmix(i,k) - qsmix(i,k) - lwmax)

                ! contribution to ds from precip loss of condensate (accumulated, -ve)
                ds_xsh2o(i,k) = ds_xsh2o(i,k+1) &
                     - cpliq*log(tmix(i,k)/tfreez)*max(0._r8,(xsh2o(i,k)-xsh2o(i,k+1)))

                ! entropy of freezing: latice times amount of water involved, over T
                if (tmix(i,k) <= tfreez+tscool .and. ds_freeze(i,k+1) == 0._r8) then
                   ! one-off freezing of condensate
                   ds_freeze(i,k) = (latice/tmix(i,k)) * max(0._r8, qtmix(i,k)-qsmix(i,k)-xsh2o(i,k))
                end if
                if (tmix(i,k) <= tfreez+tscool .and. ds_freeze(i,k+1) /= 0._r8) then
                   ! continual freezing of additional condensate
                   ds_freeze(i,k) = ds_freeze(i,k+1) + (latice/tmix(i,k)) * max(0._r8,(qsmix(i,k+1)-qsmix(i,k)))
                end if

                ! adjust entropy and total water for sum of ds (mind the signs)
                new_s = smix(i,k) + ds_xsh2o(i,k) + ds_freeze(i,k)
                new_q = qtmix(i,k) - xsh2o(i,k)

                ! invert entropy to get updated Tmix and qsmix of the mixture
                tfguess = tmix(i,k)
                rcall = 4
                call ientropy(rcall, i, lchnk, new_s, p(i,k), new_q, tmix(i,k), qsmix(i,k), tfguess)

             end do   ! iteration loop for freezing processes

             ! tp - parcel temp is temp of mixture
             tp(i,k) = tmix(i,k)

             ! tpv = t-rho in the presence of condensate (i.e. when new_q > qsmix)
             if (new_q > qsmix(i,k)) then    ! super-saturated: condensate reduces buoyancy
                qstp(i,k) = qsmix(i,k)
             else                            ! just saturated/sub-saturated: no condensate virtual effect
                qstp(i,k) = new_q
             end if

             tpv(i,k) = (tp(i,k)+tpert(i)) * (1._r8+1.608_r8*qstp(i,k)) / (1._r8+new_q)

          end if

       end do
    end do

  end subroutine parcel_dilute

  !-----------------------------------------------------------------------
  real(r8) function entropy(TK, p, qtot)
!-----------------------------------------------------------------------
! Moist entropy of an air parcel, following Raymond and Blyth (1992).
! TK (K), p (mb), qtot (kg/kg).
!-----------------------------------------------------------------------
    real(r8), intent(in) :: TK, p, qtot
    real(r8) :: qv, qst, e, est, L
    real(r8), parameter :: pref = 1000._r8

    L = rl - (cpliq-cpwv)*(TK-tfreez)

    call qsat_hPa(TK, p, est, qst)

    qv = min(qtot, qst)                  ! partition qtot into vapor part only
    e  = qv*p / (eps1+qv)

    entropy = (cpres+qtot*cpliq)*log(TK/tfreez) - rgas*log((p-e)/pref) + &
              L*qv/TK - qv*rh2o*log(qv/qst)

  end function entropy

  !-----------------------------------------------------------------------
  subroutine ientropy(rcall, icol, lchnk, s, p, qt, T, qst, Tfg)
!-----------------------------------------------------------------------
! Inverts entropy s, pressure p and total water qt for temperature T and
! saturated vapor mixing ratio qst, via Brent's method.
! p(mb), Tfg/T(K), qt/qst(kg/kg), s(J/kg).
!
! Unmodified copy of "ientropy" in zm_conv.F90.
!-----------------------------------------------------------------------
    use phys_grid, only: get_rlon_p, get_rlat_p

    integer,  intent(in)  :: icol, lchnk, rcall
    real(r8), intent(in)  :: s, p, Tfg, qt
    real(r8), intent(out) :: qst, T

    real(r8) :: est, this_lat, this_lon
    real(r8) :: a,b,c,d,ebr,fa,fb,fc,pbr,qbr,rbr,sbr,tol1,xm,tol
    integer  :: i
    logical  :: converged

    integer,  parameter :: LOOPMAX = 100
    real(r8), parameter :: EPS = 3.e-8_r8

    converged = .false.

    T = Tfg           ! first guess, based on T profile from parcel ascent

    a = Tfg-10._r8     ! low bracket
    b = Tfg+10._r8     ! high bracket

    fa = entropy(a,p,qt) - s
    fb = entropy(b,p,qt) - s

    c = b;  fc = fb
    tol = 0.001_r8

    converge: do i = 0,LOOPMAX
       if ((fb > 0._r8 .and. fc > 0._r8) .or. (fb < 0._r8 .and. fc < 0._r8)) then
          c = a;  fc = fa
          d = b-a;  ebr = d
       end if
       if (abs(fc) < abs(fb)) then
          a = b;  b = c;  c = a
          fa = fb;  fb = fc;  fc = fa
       end if

       tol1 = 2._r8*EPS*abs(b) + 0.5_r8*tol
       xm = 0.5_r8*(c-b)
       converged = (abs(xm) <= tol1 .or. fb == 0._r8)
       if (converged) exit converge

       if (abs(ebr) >= tol1 .and. abs(fa) > abs(fb)) then
          sbr = fb/fa
          if (a == c) then
             pbr = 2._r8*xm*sbr
             qbr = 1._r8-sbr
          else
             qbr = fa/fc
             rbr = fb/fc
             pbr = sbr*(2._r8*xm*qbr*(qbr-rbr)-(b-a)*(rbr-1._r8))
             qbr = (qbr-1._r8)*(rbr-1._r8)*(sbr-1._r8)
          end if
          if (pbr > 0._r8) qbr = -qbr
          pbr = abs(pbr)
          if (2._r8*pbr < min(3._r8*xm*qbr-abs(tol1*qbr), abs(ebr*qbr))) then
             ebr = d;  d = pbr/qbr
          else
             d = xm;  ebr = d
          end if
       else
          d = xm;  ebr = d
       end if
       a = b;  fa = fb
       b = b + merge(d, sign(tol1,xm), abs(d) > tol1)

       fb = entropy(b,p,qt) - s
    end do converge

    T = b
    call qsat_hPa(T, p, est, qst)

    if (.not. converged) then
       this_lat = get_rlat_p(lchnk,icol)*57.296_r8
       this_lon = get_rlon_p(lchnk,icol)*57.296_r8
       write(iulog,*) '*** ZM_IDEEP: IENTROPY: Failed and about to exit, info follows ****'
       write(iulog,100) 'ZM_IDEEP: IENTROPY. Details: call#,lchnk,icol= ',rcall,lchnk,icol, &
            ' lat: ',this_lat,' lon: ',this_lon, &
            ' P(mb)= ', p, ' Tfg(K)= ', Tfg, ' qt(g/kg) = ', 1000._r8*qt, &
            ' qst(g/kg) = ', 1000._r8*qst,', s(J/kg) = ',s
       call endrun('**** ZM_IDEEP IENTROPY: Tmix did not converge ****')
    end if

100 format (A,I1,I4,I4,7(A,F6.2))

  end subroutine ientropy

  ! Wrapper for qsat_water that does translation between Pa and hPa.
  ! qsat_water uses Pa internally, so get it right, need to pass in Pa.
  ! Afterward, set es back to hPa. Unmodified copy of "qsat_hPa" in
  ! zm_conv.F90 -- this is what ties the parcel calculation to CAM's own
  ! saturation vapor pressure formulation (wv_saturation).
  subroutine qsat_hPa(t, p, es, qm)
    use wv_saturation, only: qsat_water

    ! Inputs
    real(r8), intent(in) :: t    ! Temperature (K)
    real(r8), intent(in) :: p    ! Pressure (hPa)
    ! Outputs
    real(r8), intent(out) :: es  ! Saturation vapor pressure (hPa)
    real(r8), intent(out) :: qm  ! Saturation mass mixing ratio
                                 ! (vapor mass over dry mass, kg/kg)

    call qsat_water(t, p*100._r8, es, qm)

    es = es*0.01_r8

  end subroutine qsat_hPa

end module zm_ideep
