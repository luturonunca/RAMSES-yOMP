#if NDIM==3
subroutine star_formation(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH , twopi
  use random
  use imf_commons
  use mpi_mod
#ifdef _OPENMP
  use omp_lib
#endif
  implicit none
#ifndef WITHOUTMPI
  integer::info,info2,dummy_io
  integer,parameter::tag=1120
#endif
  integer::ilevel
  !----------------------------------------------------------------------
  ! Description: This subroutine spawns star-particle of constant mass
  ! using a Poisson probability law if some gas condition are fulfilled.
  ! It modifies hydrodynamic variables according to mass conservation
  ! and assumes an isothermal transformation...
  ! On exit, the gas velocity and sound speed are unchanged.
  ! New star particles are synchronized with other collisionless particles.
  ! Array flag2 is used as temporary work space.
  ! Yann Rasera  10/2002-01/2003
  !----------------------------------------------------------------------

  ! MC Tracer patch
  integer :: ip, ipart
  real(dp) :: delta_m_over_m
  integer,save :: nattach
  integer, dimension(1:nvector) :: itracer, istar_tracer
  real(dp), dimension(1:nvector, 1:3) :: xstar
  real(dp), dimension(1:nvector) :: proba
  logical :: move_tracer

  real(dp)::t0,d0
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:twotondim,1:3)::xc
  ! other variables
  integer(i8b) :: index_star,index_star_omp
  integer ::ncache,nnew,ivar,ngrid,icpu,ndebris_tot,ilun=10
  integer ::igrid,ix,iy,iz,ind,i,n,iskip,nx_loc,idim
  integer ::ntot,ntot_all
  logical ::ok_free
  real(dp)::d,x,y,z,u,v,w,tg,zg
  real(dp)::mstar,dstar,nISM,nCOM
  real(dp)::trel,uvar
  real(dp)::birth_epoch,factG
  real(kind=8)::mlost_all,mtot_all
#ifndef WITHOUTMPI
  real(kind=8)::mlost,mtot
#endif
  real(kind=8)::RandNum
  real(dp),parameter::pi=0.5*twopi
  real(dp),dimension(1:3)::skip_loc
  real(dp)::dx,dx_loc,scale,vol_loc,dx_min,vol_min
  real(dp)::mdebris
  integer ,dimension(1:ncpu,1:IRandNumSize)::allseed
  integer ,dimension(1:nvector)::ind_grid,ind_cell,ind_part
  integer ,dimension(1:nvector)::ind_grid_new,ind_cell_new
  integer ,dimension(1:nvector)::ind_debris
  logical ,dimension(1:nvector)::ok,ok_new
  integer(i8b) ,dimension(1:ncpu)::ntot_star_cpu,ntot_star_all
  character(LEN=80)::filename,filedir,fileloc,filedirini
  character(LEN=80)::filename_cbc,fileloc_cbc
  character(LEN=5)::nchar,ncharcpu
  integer :: ilun_cbc = 20   ! CbC per-event diagnostic log unit
  logical::file_exist
#ifdef SOLVERmhd
  real(dp)::bx1,bx2,by1,by2,bz1,bz2,A,B,C,emag,beta,fbeta
#endif
#if NENER>0
  integer::irad
#endif
#ifdef NCHEM
  real(dp),dimension(1:nchem) :: chem1
  integer::ich
#endif
  ! Initial kick
  real(dp)::v_kick(1:3),v_kick_mag,kms
  real(dp) :: mstar_nsn,scale_msun
  ! CbC cluster sampling buffers
  integer  :: ntot_cbc, nevents_cbc, iev, n_cl_tmp, ioff_cbc, icl_off
  integer,  allocatable :: cbc_cell(:), cbc_igrid(:), cbc_ncl(:), cbc_norig(:), cbc_offset(:)
  real(dp), allocatable :: cbc_mass_buf(:), cbc_Mjsun(:), cbc_xyz(:,:), cbc_uvw(:,:), cbc_zmet(:)
  real(dp), allocatable :: cbc_Msf(:), cbc_avir(:), cbc_imfs(:), cbc_mcl(:)
  real(dp) :: clid_cbc
  real(dp) :: eta_cbc_log, msnii_cbc_log
  integer,  dimension(IRandNumSize) :: localseed_saved
  real(dp), allocatable :: tmp_cluster_masses(:)
  real(dp) :: M_sf_msun, Mj_msun, d_cgs, ceff2_cgs, sigma2_cbc
  real(dp) :: sigma_lnM_ev, nH_cbc, Rchar_ev, Rchar_pc, dxloc_pc, dstar_cbc

  integer,dimension(1:IRandNumSize),save :: ompseed,ompseed_tracer
!$omp threadprivate(ompseed,ompseed_tracer)

  common /omp_star_formation/ xc,skip_loc,scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,d0,mstar,dstar,nISM,trel, &
        & birth_epoch,factG,dx_loc,scale,vol_loc

  if(numbtot(1,ilevel)==0) return
  if(.not. hydro)return
  if(ndim.ne.3)return
  if(static)return
  if(eps_star==0d0)return

  if(verbose)write(*,*)' Entering star_formation'

  if(sf_log_properties.and.ifout.gt.1) then
     call title(ifout-1,nchar)
     if(IOGROUPSIZEREP>0) then
        filedirini='output_'//TRIM(nchar)//'/'
        filedir='output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/'
     else
        filedir='output_'//TRIM(nchar)//'/'
     endif
     filename=TRIM(filedir)//'stars_'//TRIM(nchar)//'.out'
     ilun=myid+10
     call title(myid,nchar)
     fileloc=TRIM(filename)//TRIM(nchar)
     ! Wait for the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if (mod(myid-1,IOGROUPSIZE)/=0) then
           call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
        end if
     endif
#endif

     inquire(file=fileloc,exist=file_exist)
     if((.not.file_exist).or.(abs(t-trestart).lt.dtnew(ilevel))) then
        open(ilun, file=fileloc, form='formatted')
        write(ilun,'(A24)',advance='no') '# event id  ilevel  mp  '
        do idim=1,ndim
           write(ilun,'(A2,I1,A2)',advance='no') 'xp',idim,'  '
        enddo
        do idim=1,ndim
           write(ilun,'(A2,I1,A2)',advance='no') 'vp',idim,'  '
        enddo
        do ivar=1,nvar
           if(ivar.ge.10) then
              write(ilun,'(A1,I2,A2)',advance='no') 'u',ivar,'  '
           else
              write(ilun,'(A1,I1,A2)',advance='no') 'u',ivar,'  '
           endif
        enddo
        write(ilun,'(A5)',advance='no') 'tag  '
        write(ilun,'(A12)',advance='no') 'Mj_or_eta_sn'
        if(sf_cluster_sampling) write(ilun,'(A26)',advance='no') '  alpha_vir  imf_s  eta_sn'
        write(ilun,'(A1)') ' '
     else
        open(ilun, file=fileloc, status="old", position="append", action="write", form='formatted')
     endif
  endif

  ! CbC diagnostic log: one line per SF event, recording the mass budget
  ! (M_sf) alongside the kernel parameters it was sampled against (Mcl_char,
  ! sigma_lnM) and the resulting fragment count (n_cl), to diagnose whether
  ! the sampled cluster masses are actually consistent with the fragmentation
  ! kernel or collapsing to a single cluster (see doc/cbc_cluster_sampling_notes.tex).
  if(sf_log_properties.and.sf_cluster_sampling.and.ifout.gt.1) then
     ilun_cbc=myid+10+ncpu
     call title(ifout-1,nchar)
     filename_cbc=TRIM(filedir)//'cbc_events_'//TRIM(nchar)//'.out'
     call title(myid,nchar)
     fileloc_cbc=TRIM(filename_cbc)//TRIM(nchar)
     inquire(file=fileloc_cbc,exist=file_exist)
     if((.not.file_exist).or.(abs(t-trestart).lt.dtnew(ilevel))) then
        open(ilun_cbc, file=fileloc_cbc, form='formatted')
        write(ilun_cbc,'(A)') &
             '# ilevel  n_orig  M_sf_msun  Mcl_char_msun  sigma_lnM  M_sf_over_Mcl  nH_cgs  Rchar_pc  dxloc_pc  n_cl'
     else
        open(ilun_cbc, file=fileloc_cbc, status="old", position="append", action="write", form='formatted')
     endif
  endif

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  ! MT: add TKFB initial kick !
  kms = scale_v/1d5
  scale_msun = scale_l**3*scale_d/1.989d33
  ! -------------------!


  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  dx_min=scale*0.5d0**(nlevelmax-nlevelsheld)
  vol_min=dx_min**ndim

  ! Star formation time scale from Gyr to code units
  ! SFR apply here for long lived stars only
  t0=t_star*(1d9*365.*24.*3600.)/scale_t
  trel=sf_trelax*1d6*(365.*24.*3600.)/scale_t

  ! ISM density threshold from H/cc to code units
  nISM = n_star
  if(cosmo)then
     nCOM = del_star*omega_b*rhoc*(h0/100.)**2/aexp**3*XH/mH
     nISM = MAX(nCOM,nISM)
  endif
  d0   = nISM/scale_nH

  !------------------------------------------------------
  ! Set the star particle mass from the number of SN [TK]
  !------------------------------------------------------
  if(nsn2mass>0.and.fstar_min<0)then
     ! Mesh spacing
     mstar_nsn  = (nsn2mass*M_SNII)/eta_sn/scale_msun
     ! ISM density threshold from H/cc to code units
     mstar      = n_star/(scale_nH*aexp**3)*vol_min
     fstar_min  = mstar_nsn/mstar
     if(myid==1) write(*,*) ">>>TKNOTE: Mstar,min=",mstar_nsn*scale_msun,fstar_min
  endif

  ! Initial star particle mass
  if(m_star < 0d0)then
     mstar=n_star/(scale_nH*aexp**3)*vol_min*fstar_min
  else
     mstar=m_star*mass_sph
  endif
  dstar=mstar/vol_loc

  factG = 1d0
  if(cosmo) factG = 3d0/4d0/twopi*omega_m*aexp

  ! Birth epoch as proper time
  if(use_proper_time)then
     birth_epoch=texp
  else
     birth_epoch=t
  endif

  ! Cells center position relative to grid center position
  do ind=1,twotondim
     iz=(ind-1)/4
     iy=(ind-1-4*iz)/2
     ix=(ind-1-2*iy-4*iz)
     xc(ind,1)=(dble(ix)-0.5D0)*dx
     xc(ind,2)=(dble(iy)-0.5D0)*dx
     xc(ind,3)=(dble(iz)-0.5D0)*dx
  end do

  ! If necessary, initialize random number generator
  if(localseed(1)==-1)then
     call rans(ncpu,iseed,allseed)
     localseed=allseed(myid,1:IRandNumSize)
  end if

#ifdef _OPENMP
!$omp parallel
  ! Give slight offsets for each OMP threads
  ompseed=MOD(localseed+omp_get_thread_num()+1,4096)
  ompseed_tracer=MOD(tracer_seed+omp_get_thread_num()+1,4096)
!$omp end parallel
#else
  ompseed=MOD(localseed+1,4096)
  ompseed_tracer=MOD(tracer_seed+1,4096)
#endif
  call ranf(localseed,RandNum)
  call ranf(tracer_seed,RandNum)
  !------------------------------------------------
  ! Convert hydro variables to primitive variables
  !------------------------------------------------
  ncache=active(ilevel)%ngrid
!$omp parallel do private(ngrid,ind_grid) schedule(static)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     call starform1(ind_grid,ngrid)
  end do

! get values of uold for density and velocities in virtual boundaries
#ifndef WITHOUTMPI
  do ivar=1,4
     call make_virtual_fine_dp(uold(1,ivar),ilevel)
  end do
#endif

  !------------------------------------------------
  ! Compute number of new stars in each cell
  !------------------------------------------------
  ntot=0
  ndebris_tot=0
  if(sf_cluster_sampling .and. trim(sf_cluster_kernel)=='lognormal') then
     allocate(cbc_mclchar_buf(0:ubound(flag2,1)), cbc_sigmalnm_buf(0:ubound(flag2,1)), &
              cbc_rchar_buf(0:ubound(flag2,1)))
  endif
  if(sf_cluster_sampling) then
     allocate(cbc_mgas_buf(0:ubound(flag2,1)), cbc_avir_buf(0:ubound(flag2,1)))
  endif
  ! Loop over grids
  ncache=active(ilevel)%ngrid
!$omp parallel do private(ngrid,ind_grid) reduction(+:ntot,mstar_tot,mstar_lost) schedule(static)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     call starform2(ind_grid,ngrid,ilevel,ntot,mstar_tot,mstar_lost,ompseed)
  end do

  !------------------------------------------------------------------
  ! CbC pre-pass: decompose SF events into cluster populations
  ! Phase 1 collects event metadata and advances localseed to count n_cl.
  ! Phase 2 restores localseed and fills the flat mass buffer identically.
  !------------------------------------------------------------------
  ntot_cbc    = 0
  nevents_cbc = 0
  if(sf_cluster_sampling .and. ntot > 0) then
    if(trim(sf_cluster_kernel)=='lognormal' .and. sf_model/=1) then
       if(myid==1) write(*,*) 'sf_cluster_kernel=lognormal requires sf_model=1 -- STOP'
       call clean_stop
    endif
    if(sf_cluster_imf_avir_crit>0.0d0 .and. sf_model/=1) then
       if(myid==1) write(*,*) 'sf_cluster_imf_avir_crit>0 requires sf_model=1 -- STOP'
       call clean_stop
    endif
    if(count([sf_cluster_imf_zdep, sf_cluster_imf_avir_crit>0.0d0, &
              sf_cluster_imf_avircl_crit>0.0d0]) > 1) then
       if(myid==1) write(*,*) 'CbC IMF: choose one of sf_cluster_imf_zdep, _avir_crit, _avircl_crit -- STOP'
       call clean_stop
    endif
    if(sf_cluster_imf_avircl_crit>0.0d0 .and. .not.sf_cluster_clump) then
       if(myid==1) write(*,*) 'sf_cluster_imf_avircl_crit>0 requires sf_cluster_clump -- STOP'
       call clean_stop
    endif
    if(sf_cluster_imf_zdep .and. .not.metal) then
       if(myid==1) write(*,*) 'sf_cluster_imf_zdep requires metal=.true. -- STOP'
       call clean_stop
    endif
    allocate(tmp_cluster_masses(max_clusters_per_event))
    allocate(cbc_cell(ntot), cbc_igrid(ntot), cbc_norig(ntot), cbc_ncl(ntot))
    allocate(cbc_Mjsun(ntot), cbc_xyz(ntot,3), cbc_uvw(ntot,3), cbc_zmet(ntot))
    allocate(cbc_Msf(ntot), cbc_avir(ntot), cbc_imfs(ntot), cbc_mcl(ntot))
    localseed_saved = localseed
    ncache = active(ilevel)%ngrid
    do igrid = 1, ncache, nvector
      ngrid = MIN(nvector, ncache - igrid + 1)
      do i = 1, ngrid
        ind_grid(i) = active(ilevel)%igrid(igrid + i - 1)
      end do
      do ind = 1, twotondim
        iskip = ncoarse + (ind-1)*ngridmax
        do i = 1, ngrid
          ind_cell(i) = iskip + ind_grid(i)
        end do
        do i = 1, ngrid
          if(flag2(ind_cell(i)) > 0) then
            n          = flag2(ind_cell(i))
            ! M_sf = continuous SF-law budget (cbc_mgas_buf, captured in
            ! starform2 before Poisson quantization), not the quantized
            ! n*mstar -- avoids rounding every event onto the same mstar
            ! grid regardless of local density/turbulence
            M_sf_msun  = cbc_mgas_buf(ind_cell(i)) * scale_msun
            if(trim(sf_cluster_kernel)=='lognormal') then
              ! Centre not capped by M_sf: clusters larger than the budget
              ! form stochastically (see sample_lognormal_clusters)
              Mj_msun      = cbc_mclchar_buf(ind_cell(i))
              sigma_lnM_ev = cbc_sigmalnm_buf(ind_cell(i))
              Rchar_ev     = cbc_rchar_buf(ind_cell(i))
              call sample_lognormal_clusters(M_sf_msun, Mj_msun, &
                   cbc_sigmalnm_buf(ind_cell(i)), sf_cluster_mmin, sf_cluster_mmax, &
                   0.9d0*uold(ind_cell(i),1)*vol_loc*scale_msun, &
                   localseed, tmp_cluster_masses, n_cl_tmp)
            else
              d_cgs      = uold(ind_cell(i),1) * scale_d
              sigma2_cbc = 0.0d0
              if(sf_virial) sigma2_cbc = max(uold(ind_cell(i),ivirial1), 0.0d0)
              ceff2_cgs  = ((gamma-1.0d0)*uold(ind_cell(i),5) + sigma2_cbc) * scale_v**2
              Mj_msun    = (pi**2.5d0/6.0d0) * ceff2_cgs**1.5d0 &
                           / (6.674d-8**1.5d0 * sqrt(max(d_cgs,1.0d-40))) / 1.989d33
              sigma_lnM_ev = 0.0d0
              Rchar_ev     = 0.0d0
              call sample_cmf_clusters(M_sf_msun, Mj_msun, sf_cluster_mmin, &
                   sf_cluster_mmax, sf_cluster_fcap, sf_cluster_mJref, &
                   sf_cluster_delta, localseed, tmp_cluster_masses, n_cl_tmp)
            endif
            if(sf_log_properties.and.sf_cluster_sampling) then
              nH_cbc   = uold(ind_cell(i),1) * scale_nH
              Rchar_pc = Rchar_ev * scale_l / 3.08d18
              dxloc_pc = dx_loc   * scale_l / 3.08d18
              write(ilun_cbc,'(2I10,7E16.6,I10)') ilevel, n, M_sf_msun, Mj_msun, &
                   sigma_lnM_ev, M_sf_msun/max(Mj_msun,1.0d-30), nH_cbc, &
                   Rchar_pc, dxloc_pc, n_cl_tmp
            endif
            nevents_cbc            = nevents_cbc + 1
            cbc_cell (nevents_cbc) = ind_cell(i)
            cbc_igrid(nevents_cbc) = ind_grid(i)
            cbc_norig(nevents_cbc) = n
            cbc_ncl  (nevents_cbc) = n_cl_tmp
            cbc_Mjsun(nevents_cbc) = Mj_msun
            cbc_Msf  (nevents_cbc) = M_sf_msun
            ! IMF high-mass slope at birth, one model per run: metallicity-dependent
            ! (sf_cluster_imf_zdep), cell alpha_vir threshold, or constant s_th.
            ! With sf_cluster_imf_avircl_crit>0 it is Chabrier here and set at the
            ! first link to a gas clump (link_cbc_clusters)
            cbc_avir (nevents_cbc) = cbc_avir_buf(ind_cell(i))
            cbc_imfs (nevents_cbc) = chab_alpha
            if(sf_cluster_imf_zdep) then
               if(metal) cbc_imfs(nevents_cbc) = imf_slope_z(uold(ind_cell(i),imetal))
            else if(sf_cluster_imf_avircl_crit <= 0.0d0 .and. &
                 (sf_cluster_imf_avir_crit <= 0.0d0 .or. &
                  cbc_avir(nevents_cbc) < sf_cluster_imf_avir_crit)) then
               cbc_imfs(nevents_cbc) = sf_cluster_imf_s_th
            endif
            ntot_cbc               = ntot_cbc + n_cl_tmp
            cbc_xyz(nevents_cbc,1) = (xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
            cbc_xyz(nevents_cbc,2) = (xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
            cbc_xyz(nevents_cbc,3) = (xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale
            cbc_uvw(nevents_cbc,1) = uold(ind_cell(i),2)
            cbc_uvw(nevents_cbc,2) = uold(ind_cell(i),3)
            cbc_uvw(nevents_cbc,3) = uold(ind_cell(i),4)
            if(metal) then
              cbc_zmet(nevents_cbc) = uold(ind_cell(i),imetal)
            else
              cbc_zmet(nevents_cbc) = 0.0d0
            end if
            flag2(ind_cell(i)) = 0
          end if
        end do
      end do
    end do
    ! Phase 2: restore seed, fill flat mass buffer with identical draws
    localseed = localseed_saved
    allocate(cbc_mass_buf(ntot_cbc), cbc_offset(nevents_cbc+1))
    ioff_cbc = 1
    do iev = 1, nevents_cbc
      cbc_offset(iev) = ioff_cbc
      M_sf_msun = cbc_Msf(iev)
      if(trim(sf_cluster_kernel)=='lognormal') then
        call sample_lognormal_clusters(M_sf_msun, cbc_Mjsun(iev), &
             cbc_sigmalnm_buf(cbc_cell(iev)), sf_cluster_mmin, sf_cluster_mmax, &
             0.9d0*uold(cbc_cell(iev),1)*vol_loc*scale_msun, &
             localseed, tmp_cluster_masses, n_cl_tmp)
      else
        call sample_cmf_clusters(M_sf_msun, cbc_Mjsun(iev), sf_cluster_mmin, &
             sf_cluster_mmax, sf_cluster_fcap, sf_cluster_mJref, &
             sf_cluster_delta, localseed, tmp_cluster_masses, n_cl_tmp)
      endif
      cbc_mass_buf(ioff_cbc:ioff_cbc+n_cl_tmp-1) = tmp_cluster_masses(1:n_cl_tmp)
      ioff_cbc = ioff_cbc + n_cl_tmp
    end do
    cbc_offset(nevents_cbc+1) = ioff_cbc
    ! Parent cluster mass label per event (cmf kernel only), drawn after the
    ! Phase 2 replay so the cluster-mass draws above stay identical. Lognormal
    ! kernel: no label, every particle is its own cluster (cbc_mcl=0)
    cbc_mcl = 0.0d0
    if(trim(sf_cluster_kernel)/='lognormal') then
      do iev = 1, nevents_cbc
        call sample_cluster_label(cbc_Mjsun(iev), sf_cluster_mmin, sf_cluster_mmax, &
             sf_cluster_fcap, sf_cluster_mJref, sf_cluster_delta, localseed, cbc_mcl(iev))
      end do
    endif
    ntot = ntot_cbc
  end if
  if(allocated(cbc_mclchar_buf))  deallocate(cbc_mclchar_buf)
  if(allocated(cbc_sigmalnm_buf)) deallocate(cbc_sigmalnm_buf)
  if(allocated(cbc_rchar_buf))    deallocate(cbc_rchar_buf)
  if(allocated(cbc_mgas_buf))     deallocate(cbc_mgas_buf)
  if(allocated(cbc_avir_buf))     deallocate(cbc_avir_buf)

  !---------------------------------
  ! Check for free particle memory
  !---------------------------------
  if(sf_cluster_sampling.and.ntot_cbc>0) &
       write(*,'(A,I10,A,I10,A,I3)') &
            '>>> CbC: ntot_cbc=',ntot_cbc,' numbp_free=',numbp_free,' ilevel=',ilevel
  ok_free=(numbp_free-ntot-ndebris_tot)>=0
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(numbp_free,numbp_free_tot,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  numbp_free_tot=numbp_free
#endif
  if(.not. ok_free)then
     write(*,*)'No more free memory for particles'
     write(*,*)'Increase npartmax'
#ifndef WITHOUTMPI
    call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
    stop
#endif
  end if

  !---------------------------------
  ! Compute global stars statistics
  !---------------------------------
#ifndef WITHOUTMPI
  mlost=mstar_lost; mtot=mstar_tot
  call MPI_ALLREDUCE(ntot,ntot_all,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(mtot,mtot_all,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(mlost,mlost_all,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  ntot_all=ntot
  mtot_all=mstar_tot
  mlost_all=mstar_lost
#endif
  ntot_star_cpu=0; ntot_star_all=0
  ntot_star_cpu(myid)=ntot
#ifndef WITHOUTMPI
#ifndef LONGINT
  call MPI_ALLREDUCE(ntot_star_cpu,ntot_star_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  call MPI_ALLREDUCE(ntot_star_cpu,ntot_star_all,ncpu,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif
  ntot_star_cpu(1)=ntot_star_all(1)
#endif
  do icpu=2,ncpu
     ntot_star_cpu(icpu)=ntot_star_cpu(icpu-1)+ntot_star_all(icpu)
  end do
  nstar_tot=nstar_tot+ntot_all
  if(myid==1)then
     if(ntot_all.gt.0)then
        write(*,'(" Level=",I6," New star=",I6," Tot=",I10," Mass=",1PE10.3," Lost=",0PF5.1,"%")')&
             & ilevel,ntot_all,nstar_tot,mtot_all,mlost_all/(mlost_all+mtot_all)*100.
     endif
  end if

  !------------------------------
  ! Create new star particles
  !------------------------------
  ! Starting identity number
  if(myid==1)then
     index_star=nstar_tot-ntot_all
  else
     index_star=nstar_tot-ntot_all+ntot_star_cpu(myid-1)
  end if

  ok_new=.true.

  ! Loop over grids
  ncache=active(ilevel)%ngrid
!$omp parallel private(ngrid,ind_grid,iskip,ind_cell,ok,nnew,ind_grid_new,ind_cell_new,ind_part, &
!$omp & index_star_omp,n,d,u,v,w,x,y,z,tg,zg,Randnum,v_kick,v_kick_mag,mdebris, &
!$omp & delta_m_over_m,ipart,ip,move_tracer,itracer,proba,xstar,istar_tracer,nattach)
  nattach = 0
!$omp do schedule(static)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do

     ! Loop over cells
     do ind=1,twotondim
        iskip=ncoarse+(ind-1)*ngridmax
        do i=1,ngrid
           ind_cell(i)=iskip+ind_grid(i)
        end do

        ! Flag cells with at least one new star
        do i=1,ngrid
           ok(i)=flag2(ind_cell(i))>0
        end do

        ! Gather new star arrays
        nnew=0
        do i=1,ngrid
           if (ok(i))then
              nnew=nnew+1
              ind_grid_new(nnew)=ind_grid(i)
              ind_cell_new(nnew)=ind_cell(i)
           end if
        end do

        ! Update linked list for stars
        call remove_free(ind_part,nnew)
        call add_list(ind_part,ind_grid_new,ok_new,nnew)

        ! Update linked list for debris
        if(f_w>0 .and. .not. mechanical_feedback)then
           call remove_free(ind_debris,nnew)
           call add_list(ind_debris,ind_grid_new,ok_new,nnew)
        endif

        ! Calculate new star particle and modify gas density
        do i=1,nnew
!$omp atomic capture
           index_star=index_star+1
           index_star_omp=index_star
!$omp end atomic
           ! Get gas variables
           n=flag2(ind_cell_new(i))
           d=uold(ind_cell_new(i),1)
           u=uold(ind_cell_new(i),2)
           v=uold(ind_cell_new(i),3)
           w=uold(ind_cell_new(i),4)
           x=(xg(ind_grid_new(i),1)+xc(ind,1)-skip_loc(1))*scale
           y=(xg(ind_grid_new(i),2)+xc(ind,2)-skip_loc(2))*scale
           z=(xg(ind_grid_new(i),3)+xc(ind,3)-skip_loc(3))*scale
           tg=uold(ind_cell_new(i),5)*(gamma-1)*scale_T2
           if(metal) then
              zg=uold(ind_cell_new(i),imetal)
           end if
#ifdef NCHEM
           chem1 = 0d0
           do ich=1,nchem
              chem1(ich) = uold(ind_cell_new(i),ichem+ich-1)
           enddo
#endif

           ! Set star particle variables
           tp(ind_part(i)) = birth_epoch  ! Birth epoch
           if(sn2_real_delay)tpl(ind_part(i)) = birth_epoch  ! Birth epoch
           mp(ind_part(i)) = n*mstar      ! Mass
           if(use_initial_mass) then
              mp0(ind_part(i)) = mp(ind_part(i)) ! Initial Mass
           endif
           levelp(ind_part(i)) = ilevel   ! Level
           idp(ind_part(i)) = index_star_omp  ! Star identity
           if(write_stellar_densities) then
              st_n_tp(ind_part(i))=d       ! Cell density                   !SD
!              st_n_SN(ind_part(i))=0d0                                      !SD
!              st_e_SN(ind_part(i))=0d0                                      !SD
           endif
           typep(ind_part(i))%family = FAM_STAR
           typep(ind_part(i))%tag = TAG_STAR_ACTIVE
           xp(ind_part(i),1) = x
           xp(ind_part(i),2) = y
           xp(ind_part(i),3) = z
           vp(ind_part(i),1) = u
           vp(ind_part(i),2) = v
           vp(ind_part(i),3) = w

           if (metal) then
              zp(ind_part(i)) = zg  ! Initial star metallicity
           end if
#ifdef NCHEM
           if(nchem>0) then
              do ich=1,nchem
                 chp(ind_part(i),ich) = chem1(ich)  ! Initial chemical abudance
              enddo
           end if
#endif

           ! Random kick, added by Joki, Jan 19th 2016 -------------------
           if(SF_kick_kms .gt. 0d0) then
              call ranf(ompseed,RandNum)
              v_kick(1) = (Randnum - 0.5) * 2.
              call ranf(ompseed,RandNum)
              v_kick(2) = (Randnum - 0.5) * 2.
              call ranf(ompseed,RandNum)
              v_kick(3) = (Randnum - 0.5) * 2.
              v_kick_mag = sqrt(sum((v_kick(1:3))**2))
              if(v_kick_mag .gt. 0d0) then
                 v_kick = v_kick / v_kick_mag ! Normalize to unit length
              endif
              call ranf(ompseed,RandNum)
              ! 0-SF_kick km/s kick:
              v_kick_mag = Randnum * SF_kick_kms*1d5 / scale_v
              v_kick = v_kick * v_kick_mag
              vp(ind_part(i),1)   = vp(ind_part(i),1) + v_kick(1)
              vp(ind_part(i),2)   = vp(ind_part(i),2) + v_kick(2)
              vp(ind_part(i),3)   = vp(ind_part(i),3) + v_kick(3)
           endif
           ! End random kick ---------------------------------------------

           ! Set GMC particle variables
           if(f_w>0 .and. .not. mechanical_feedback)then
              ! Compute GMC mass without more than 50% of gas depletion
              mdebris=min(f_w*n*mstar,0.5*d*vol_loc-n*mstar)
              ! Add supernova ejecta
              mdebris=mdebris+eta_sn*n*mstar
              ! Remove ejecta from the long lived star mass
              mp(ind_part(i))=n*mstar-eta_sn*n*mstar
              ! Set GMC particle variables
              tp(ind_debris(i))=birth_epoch  ! Birth epoch
              mp(ind_debris(i))=mdebris      ! Mass
              levelp(ind_debris(i))=ilevel   ! Level
              idp(ind_debris(i))=-n          ! Number of individual stars
              typep(ind_debris(i))%family = FAM_DEBRIS
              typep(ind_debris(i))%tag = 0
              xp(ind_debris(i),1)=x
              xp(ind_debris(i),2)=y
              xp(ind_debris(i),3)=z
              vp(ind_debris(i),1)=u
              vp(ind_debris(i),2)=v
              vp(ind_debris(i),3)=w
              ! GMC metallicity + yield from ejecta
              if(metal)zp(ind_debris(i))=zg+eta_sn*yield*(1-zg)*n*mstar/mdebris
           endif

           if(sf_log_properties) then
              write(ilun,'(I10)',advance='no') 0
              write(ilun,'(2I10,E24.12)',advance='no') idp(ind_part(i)),ilevel,mp(ind_part(i))
              do idim=1,ndim
                 write(ilun,'(E24.12)',advance='no') xp(ind_part(i),idim)
              enddo
              do idim=1,ndim
                 write(ilun,'(E24.12)',advance='no') vp(ind_part(i),idim)
              enddo
              write(ilun,'(E24.12)',advance='no') uold(ind_cell_new(i),1)
              do ivar=2,nvar
                 if(ivar.eq.ndim+2)then
                    ! Temperature
                    uvar=(gamma-1.0)*(uold(ind_cell_new(i),ndim+2))*scale_T2
                 else
                    uvar=uold(ind_cell_new(i),ivar)
                 endif
                 write(ilun,'(E24.12)',advance='no') uvar
              enddo
              write(ilun,'(I10)',advance='no') typep(ind_part(i))%tag
              write(ilun,'(E24.12)',advance='no') eta_sn
              write(ilun,'(A1)') ' '
           endif

        end do
        ! End loop over new star particles

        ! Modify gas density according to mass depletion
        do i=1,nnew
           n=flag2(ind_cell_new(i))
           d=uold(ind_cell_new(i),1)
           if(.not. mechanical_feedback) then
              delta_m_over_m = min(n*dstar*(1.0+f_w), 0.5_dp*d) / d
              uold(ind_cell_new(i),1)=max(d-n*dstar*(1.0+f_w), 0.5*d)
           else
              delta_m_over_m = n*dstar / d
              uold(ind_cell_new(i),1)=d-n*dstar
           end if

           if (MC_tracer) then
              ! Loop over particles in grid
              ipart = headp(ind_grid_new(i))

              ! Get star location
              x=xp(ind_part(i), 1)
              y=xp(ind_part(i), 2)
              z=xp(ind_part(i), 3)

              do ip = 1, numbp(ind_grid_new(i))
                 ! Keep only *UNMOVED* tracer particles attached to cell containing new stars
                 move_tracer = (is_gas_tracer(typep(ipart)) .and. partp(ipart) == ind_cell_new(i))
                 if (move_tracer) then
                    nattach = nattach + 1
                    itracer(nattach)      = ipart
                    istar_tracer(nattach) = ind_part(i)
                    proba(nattach)        = delta_m_over_m
                    ! The star tracers are moved in the move fine routine
                    ! This here is just to give a non exact yet approximative location
                    ! for the tracer
                    xstar(nattach, 1)     = x
                    xstar(nattach, 2)     = y
                    xstar(nattach, 3)     = z
                 end if

                 if (nattach == nvector) then
                    call tracer2star(itracer, proba, xstar, istar_tracer, nattach, ompseed)
                    nattach = 0
                    itracer = 0
                    istar_tracer = 0
                    proba = 0
                    xstar = 0
                 end if

                 ipart = nextp(ipart)
              end do
           end if
        end do

     end do
     ! End loop over cells

  end do
  ! End loop over grids

  ! Empty tracer part cache
  if (MC_tracer .and. nattach > 0) then
     call tracer2star(itracer, proba, xstar, istar_tracer, nattach, ompseed)
     nattach = 0
  end if
!$omp end parallel

  !------------------------------------------------------------------
  ! CbC serial creation: spawn one particle per cluster
  !------------------------------------------------------------------
  if(sf_cluster_sampling .and. nevents_cbc > 0) then
    do iev = 1, nevents_cbc
      ! Cluster id = id of the first star particle of the event (label regime)
      clid_cbc = dble(index_star + 1)
      do icl_off = cbc_offset(iev), cbc_offset(iev+1)-1
        index_star          = index_star + 1
        ok_new(1)           = .true.
        ind_grid_new(1)     = cbc_igrid(iev)
        call remove_free(ind_part, 1)
        call add_list(ind_part, ind_grid_new, ok_new, 1)
        tp(ind_part(1))              = birth_epoch
        if(sn2_real_delay) tpl(ind_part(1)) = birth_epoch
        mp(ind_part(1))              = cbc_mass_buf(icl_off) / scale_msun
        if(use_initial_mass) mp0(ind_part(1)) = mp(ind_part(1))
        levelp(ind_part(1))          = ilevel
        idp(ind_part(1))             = index_star
        if(write_stellar_densities) &
          st_n_tp(ind_part(1))       = uold(cbc_cell(iev),1)
        typep(ind_part(1))%family    = FAM_STAR
        typep(ind_part(1))%tag       = TAG_STAR_ACTIVE
        xp(ind_part(1),1)            = cbc_xyz(iev,1)
        xp(ind_part(1),2)            = cbc_xyz(iev,2)
        xp(ind_part(1),3)            = cbc_xyz(iev,3)
        vp(ind_part(1),1)            = cbc_uvw(iev,1)
        vp(ind_part(1),2)            = cbc_uvw(iev,2)
        vp(ind_part(1),3)            = cbc_uvw(iev,3)
        if(metal) zp(ind_part(1))    = cbc_zmet(iev)
        st_imfs_tp(ind_part(1))      = cbc_imfs(iev)
        st_clid_tp(ind_part(1))      = clid_cbc
        st_mcl_tp(ind_part(1))       = cbc_mcl(iev)
        if(cbc_mcl(iev) <= 0.0d0) st_mcl_tp(ind_part(1)) = cbc_mass_buf(icl_off)
        ! Split regime: each particle is its own cluster, with its own id
        if(cbc_mcl(iev) <= 0.0d0) st_clid_tp(ind_part(1)) = dble(idp(ind_part(1)))
        if(sf_log_properties) then
          write(ilun,'(I10)',advance='no') 0
          write(ilun,'(2I10,E24.12)',advance='no') idp(ind_part(1)),ilevel,mp(ind_part(1))
          do idim=1,ndim
            write(ilun,'(E24.12)',advance='no') xp(ind_part(1),idim)
          enddo
          do idim=1,ndim
            write(ilun,'(E24.12)',advance='no') vp(ind_part(1),idim)
          enddo
          write(ilun,'(E24.12)',advance='no') uold(cbc_cell(iev),1)
          do ivar=2,nvar
            if(ivar.eq.ndim+2)then
              uvar=(gamma-1.0)*(uold(cbc_cell(iev),ndim+2))*scale_T2
            else
              uvar=uold(cbc_cell(iev),ivar)
            endif
            write(ilun,'(E24.12)',advance='no') uvar
          enddo
          write(ilun,'(I10)',advance='no') typep(ind_part(1))%tag
          write(ilun,'(E24.12)',advance='no') cbc_Mjsun(iev)
          call eta_sn_cluster_s(st_mcl_tp(ind_part(1)), cbc_imfs(iev), eta_cbc_log, msnii_cbc_log)
          write(ilun,'(E24.12)',advance='no') cbc_avir(iev)
          write(ilun,'(E24.12)',advance='no') cbc_imfs(iev)
          write(ilun,'(E24.12)',advance='no') eta_cbc_log
          write(ilun,'(A1)') ' '
        endif
      end do
      ! Gas depletion: deplete the mass of the clusters actually formed in
      ! this event (zero, M_sf, or more than M_sf for a stochastic cluster)
      d = uold(cbc_cell(iev),1)
      dstar_cbc = (sum(cbc_mass_buf(cbc_offset(iev):cbc_offset(iev+1)-1))/scale_msun)/vol_loc
      if(.not. mechanical_feedback) then
        uold(cbc_cell(iev),1) = max(d - dstar_cbc*(1.0d0+f_w), 0.5d0*d)
      else
        uold(cbc_cell(iev),1) = d - dstar_cbc
      end if
    end do
    deallocate(cbc_cell, cbc_igrid, cbc_norig, cbc_ncl)
    deallocate(cbc_Mjsun, cbc_xyz, cbc_uvw, cbc_zmet)
    deallocate(cbc_Msf, cbc_avir, cbc_imfs, cbc_mcl)
    deallocate(cbc_mass_buf, cbc_offset)
    deallocate(tmp_cluster_masses)
  end if

  !---------------------------------------------------------
  ! Convert hydro variables back to conservative variables
  !---------------------------------------------------------
  ncache=active(ilevel)%ngrid
!$omp parallel do private(ngrid,ind_grid) schedule(static)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     call starform4(ind_grid,ngrid)
  end do

  if(sf_log_properties) close(ilun)
  if(sf_log_properties.and.sf_cluster_sampling) close(ilun_cbc)

end subroutine star_formation
#endif
!################################################################
!################################################################
!################################################################
!################################################################
subroutine starform1(ind_grid,ngrid)
  use amr_commons
  use hydro_commons
  integer ::ngrid
  integer ::ind,i,iskip,ivar
  real(dp)::d,u,v,w,e
  integer ,dimension(1:nvector)::ind_grid,ind_cell

  do ind=1,twotondim
     iskip=ncoarse+(ind-1)*ngridmax
     do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
     end do
     do i=1,ngrid
        d=max(uold(ind_cell(i),1), smallr)
        u=uold(ind_cell(i),2)/d
        v=uold(ind_cell(i),3)/d
        w=uold(ind_cell(i),4)/d
        e=uold(ind_cell(i),5)
#ifdef SOLVERmhd
        bx1=uold(ind_cell(i),6)
        by1=uold(ind_cell(i),7)
        bz1=uold(ind_cell(i),8)
        bx2=uold(ind_cell(i),nvar+1)
        by2=uold(ind_cell(i),nvar+2)
        bz2=uold(ind_cell(i),nvar+3)
        e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
        e=e-0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=0,nener-1
           e=e-uold(ind_cell(i),inener+irad)
        end do
#endif
        uold(ind_cell(i),1)=d
        uold(ind_cell(i),2)=u
        uold(ind_cell(i),3)=v
        uold(ind_cell(i),4)=w
        uold(ind_cell(i),5)=e/d
     end do
     do ivar=imetal,nvar
        do i=1,ngrid
           d=max(uold(ind_cell(i),1), smallr)
           w=uold(ind_cell(i),ivar)/d
           uold(ind_cell(i),ivar)=w
        end do
     end do
  end do
end subroutine starform1
!################################################################
!################################################################
!################################################################
!################################################################
subroutine starform2(ind_grid,ngrid,ilevel,ntot,mstar_tot_tmp,mstar_lost_tmp,seed)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module, ONLY: twopi
  use random
  use imf_commons
  integer::ilevel
  ! local constants
  real(dp)::d0,mgas,mcell
  real(dp)::rho_frag,Rchar,Mgchar    ! CbC lognormal fragmentation kernel (sf_cluster_kernel='lognormal')
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:twotondim,1:3)::xc
  ! other variables
  integer ::ngrid
  integer ::ind,i,iskip
  integer ::ntot,nstar_corrected,ncell
  real(dp)::d,mstar_tot_tmp,mstar_lost_tmp
  real(dp)::mstar,dstar,tstar,nISM,phi_t,phi_x,theta,sigs,scrit,b_turb,zeta
  real(dp)::T2,nH,T_poly,cs2,cs2_poly,trel,t_dyn,t_ff,tdec
  real(dp)::ul,ur,fl,fr,trgv,alpha0
  real(dp)::sigma2,sigma2_comp,sigma2_sole,lapld,flong,ftot,pcomp
  real(dp)::divv,divv2,curlv,curlva,curlvb,curlvc,curlv2
  real(dp)::birth_epoch,factG
  real(kind=8)::PoissMean
  real(dp),dimension(1:3)::skip_loc
  real(dp)::pi
  real(dp)::dx_loc,scale,vol_loc,d1,d2,d3,d4,d5,d6
  real(dp),dimension(1:nvector)::sfr_ff
  integer ,dimension(1:nvector)::ind_grid,ind_cell,ind_cell2,nstar
  integer ,dimension(1:nvector,0:twondim)::ind_nbor
  logical ,dimension(1:nvector)::ok
#ifdef SOLVERmhd
  real(dp)::A,B,C,emag,beta,fbeta
#endif
#if NENER>0
  integer::irad
#endif
  ! TODO: when f2008 is obligatory - remove this and replace erfc_pre_f08 below by
  ! the f2008 intrinsic erfc() function:
  real(dp) :: erfc_pre_f08

  integer,dimension(1:IRandNumSize)::seed

  common /omp_star_formation/ xc,skip_loc,scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,d0,mstar,dstar,nISM,trel, &
        & birth_epoch,factG,dx_loc,scale,vol_loc

  pcomp=0.3
  pi=0.5*twopi

  ! Star formation criterion ---> logical array ok(i)
  do ind=1,twotondim
     iskip=ncoarse+(ind-1)*ngridmax
     do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
     end do
     ! Flag leaf cells
     do i=1,ngrid
        ok(i) = (son(ind_cell(i))==0)
     end do


     if(sf_model/=0)then
        do i=1,ngrid
           ! if cell is a leaf cell
           if (ok(i)) then
              ! Subgrid turbulence deca
              if(sf_virial)then
                 if(sf_tdiss.gt.0d0) then
                    if(sf_compressive) then
                       tdec = sf_tdiss*dx_loc/sqrt(uold(ind_cell(i),ivirial1)+uold(ind_cell(i),ivirial2))
                       if(uold(ind_cell(i),ivirial1).gt.0d0) uold(ind_cell(i),ivirial1) = uold(ind_cell(i),ivirial1)*exp(-dtold(ilevel)/tdec)
                       if(uold(ind_cell(i),ivirial2).gt.0d0) uold(ind_cell(i),ivirial2) = uold(ind_cell(i),ivirial2)*exp(-dtold(ilevel)/tdec)
                    else
                       tdec = sf_tdiss*dx_loc/sqrt(uold(ind_cell(i),ivirial1))
                       if(uold(ind_cell(i),ivirial1).gt.0d0) uold(ind_cell(i),ivirial1) = uold(ind_cell(i),ivirial1)*exp(-dtold(ilevel)/tdec)
                    endif
                 endif
              endif
              d         = uold(ind_cell(i),1)
              ! Compute temperature in K/mu
              T2        = (gamma-1.0)*uold(ind_cell(i),5)*scale_T2
              ! Correct from polytrope
              T_poly    = T2_star*(uold(ind_cell(i),1)*scale_nH/nISM)**(g_star-1.0)
              T2        = T2-T_poly
              ! Compute sound speed squared
              cs2       = (gamma-1.0)*uold(ind_cell(i),5)
#if NENER>0
              ! Add radiation pressure to sound speed calculation (MT: is that OK?)
              do irad = 1,nener
                 cs2 = cs2 + uold(ind_cell(i),5+irad) / d * (gamma_rad(irad)-1.0) * gamma_rad(irad)
              end do
#endif
              ! prevent numerical crash due to negative temperature
              cs2       = max(cs2,smallc**2)
              ! Correct from polytrope
              cs2_poly  = (T2_star/scale_T2)*(uold(ind_cell(i),1)*scale_nH/nISM)**(g_star-1.0)
              cs2       = cs2-cs2_poly
              ! We need to estimate the norm of the gradient of the velocity field in the cell (tensor of 2nd rank)
              ! i.e. || A ||^2 = trace( A A^T) where A = grad vec(v) is the tensor.
              ! So construct values of velocity field on the 6 faces of the cell using simple linear interpolation
              ! from neighbouring cell values and differentiate.
              ! Get neighbor cells if they exist, otherwise use straight injection from local cell
              ncell = 1 ! we just want the neighbors of that cell
              ind_cell2(1) = ind_cell(i)
              call getnbor(ind_cell2,ind_nbor,ncell,ilevel)
              d1           = uold(ind_nbor(1,1),1) ; d2 = uold(ind_nbor(1,2),1) ; d3 = uold(ind_nbor(1,3),1)
              d4           = uold(ind_nbor(1,4),1) ; d5 = uold(ind_nbor(1,5),1) ; d6 = uold(ind_nbor(1,6),1)
              sigma2       = 0d0 ; sigma2_comp = 0d0 ; sigma2_sole = 0d0
              trgv         = 0d0 ; divv = 0d0 ; curlva = 0d0 ; curlvb = 0d0 ; curlvc = 0d0
              flong        = 0d0
              !!!!!!!!!!!!!!!!!!
              ! Divergence terms
              !!!!!!!!!!!!!!!!!!
              ul        = (d2*uold(ind_nbor(1,2),2) + d*uold(ind_cell(i),2))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),2) + d*uold(ind_cell(i),2))/(d1+d)
              if(sf_model.le.2) then
                 fl     = (d2*f(ind_nbor(1,2),1)    + d*f(ind_cell(i),1))/(d2+d)
                 fr     = (d1*f(ind_nbor(1,1),1)    + d*f(ind_cell(i),1))/(d1+d)
                 flong  = flong+max((d2+d)/2*ul*fl-(d1+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ul        = (d4*uold(ind_nbor(1,4),3) + d*uold(ind_cell(i),3))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),3) + d*uold(ind_cell(i),3))/(d3+d)
              if(sf_model.le.2) then
                 fl     = (d4*f(ind_nbor(1,4),2)    + d*f(ind_cell(i),2))/(d4+d)
                 fr     = (d3*f(ind_nbor(1,3),2)    + d*f(ind_cell(i),2))/(d3+d)
                 flong  = flong+max((d4+d)/2*ul*fl-(d3+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ul        = (d6*uold(ind_nbor(1,6),4) + d*uold(ind_cell(i),4))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),4) + d*uold(ind_cell(i),4))/(d5+d)
              if(sf_model.le.2) then
                 fl     = (d6*f(ind_nbor(1,6),3)    + d*f(ind_cell(i),3))/(d6+d)
                 fr     = (d5*f(ind_nbor(1,5),3)    + d*f(ind_cell(i),3))/(d5+d)
                 flong  = flong+max((d6+d)/2*ul*fl-(d5+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ftot      = flong
              !!!!!!!!!!!!
              ! Curl terms
              !!!!!!!!!!!!
              ul        = (d6*uold(ind_nbor(1,6),3) + d*uold(ind_cell(i),3))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),3) + d*uold(ind_cell(i),3))/(d5+d)
              if(sf_model.le.2) then
                 fl     = (d6*f(ind_nbor(1,6),2)    + d*f(ind_cell(i),2))/(d6+d)
                 fr     = (d5*f(ind_nbor(1,5),2)    + d*f(ind_cell(i),2))/(d5+d)
                 ftot   = ftot+abs((d6+d)/2*ul*fl-(d5+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlva    = curlva-(ur-ul)
              ul        = (d4*uold(ind_nbor(1,4),4) + d*uold(ind_cell(i),4))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),4) + d*uold(ind_cell(i),4))/(d3+d)
              if(sf_model.le.2) then
                 fl     = (d4*f(ind_nbor(1,4),3)    + d*f(ind_cell(i),3))/(d4+d)
                 fr     = (d3*f(ind_nbor(1,3),3)    + d*f(ind_cell(i),3))/(d3+d)
                 ftot   = ftot+abs((d4+d)/2*ul*fl-(d3+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlva    = (curlva + (ur-ul))
              ul        = (d6*uold(ind_nbor(1,6),2) + d*uold(ind_cell(i),2))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),2) + d*uold(ind_cell(i),2))/(d5+d)
              if(sf_model.le.2) then
                 fl     = (d6*f(ind_nbor(1,6),1)    + d*f(ind_cell(i),1))/(d6+d)
                 fr     = (d5*f(ind_nbor(1,5),1)    + d*f(ind_cell(i),1))/(d5+d)
                 ftot   = ftot+abs((d6+d)/2*ul*fl-(d5+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvb    = curlvb+(ur-ul)
              ul        = (d2*uold(ind_nbor(1,2),4) + d*uold(ind_cell(i),4))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),4) + d*uold(ind_cell(i),4))/(d1+d)
              if(sf_model.le.2) then
                 fl     = (d2*f(ind_nbor(1,2),3)    + d*f(ind_cell(i),3))/(d2+d)
                 fr     = (d1*f(ind_nbor(1,1),3)    + d*f(ind_cell(i),3))/(d1+d)
                 ftot   = ftot+abs((d2+d)/2*ul*fl-(d1+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvb    = (curlvb - (ur-ul))
              ul        = (d4*uold(ind_nbor(1,4),2) + d*uold(ind_cell(i),2))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),2) + d*uold(ind_cell(i),2))/(d3+d)
              if(sf_model.le.2) then
                 fl     = (d4*f(ind_nbor(1,4),1)    + d*f(ind_cell(i),1))/(d4+d)
                 fr     = (d3*f(ind_nbor(1,3),1)    + d*f(ind_cell(i),1))/(d3+d)
                 ftot   = ftot+abs((d4+d)/2*ul*fl-(d3+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvc    = curlvc-(ur-ul)
              ul        = (d2*uold(ind_nbor(1,2),3) + d*uold(ind_cell(i),3))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),3) + d*uold(ind_cell(i),3))/(d1+d)
              if(sf_model.le.2) then
                 fl     = (d2*f(ind_nbor(1,2),2)    + d*f(ind_cell(i),2))/(d2+d)
                 fr     = (d1*f(ind_nbor(1,1),2)    + d*f(ind_cell(i),2))/(d1+d)
                 ftot   = ftot+abs((d2+d)/2*ul*fl-(d1+d)/2*ur*fr)
                 pcomp  = flong/ftot
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvc    = (curlvc + (ur-ul))
              sigma2    = sigma2_comp+sigma2_sole
              ! Trace of gradient velocity tensor
              trgv      = sigma2/dx_loc**2
              ! Velocity vector divergence
              divv      = divv/dx_loc
              ! Velocity vector curl
              curlv     = (curlva+curlvb+curlvc)/dx_loc
              divv2     = divv**2
              curlv2    = curlv**2
              ! Advect unresolved turbulence if a decay time is defined
              if(sf_virial)then ! avoid overwriting on refmask
                 if(sf_tdiss.gt.0d0) then
                    if(sf_compressive)then
                       uold(ind_cell(i),ivirial1) = max(uold(ind_cell(i),ivirial1),0d0)+sigma2_comp
                       uold(ind_cell(i),ivirial2) = max(uold(ind_cell(i),ivirial2),0d0)+sigma2_sole
                       sigma2_comp = uold(ind_cell(i),ivirial1)
                       sigma2_sole = uold(ind_cell(i),ivirial2)
                       sigma2      = sigma2_sole+sigma2_comp
                    else
                       uold(ind_cell(i),ivirial1) = max(uold(ind_cell(i),ivirial1),0d0)+sigma2
                       sigma2 = uold(ind_cell(i),ivirial1)
                    endif
                 else
                    if(sf_compressive)then
                       uold(ind_cell(i),ivirial1) = sigma2_comp
                       uold(ind_cell(i),ivirial2) = sigma2_sole
                    else
                       uold(ind_cell(i),ivirial1) = sigma2
                    endif
                 endif
              endif
              ! Density criterion
              if(d<=d0) ok(i)=.false.
              if(ok(i)) then
                 SELECT CASE (sf_model)
                    ! Multi-ff KM model
                    CASE (1)
                       ! Virial parameter
                       alpha0    = (5.0*sigma2)/(pi*factG*d*dx_loc**2)
                       if(sf_cluster_sampling) cbc_avir_buf(ind_cell(i)) = alpha0
                       ! Turbulent forcing parameter (Federrath 2008 & 2010)
                       if(pcomp*ndim-1.0.eq.0d0) then
                          zeta   = 0.5
                       else
                          zeta   = ((pcomp-1.0)+sqrt((pcomp**2-pcomp)*(1.0-ndim)))/(pcomp*ndim-1.0)
                       endif
                       b_turb    = 1.0+(1.0/ndim-1.0)*zeta
#ifdef SOLVERmhd
                       ! Best fit values to the Multi-ff KM model (MHD)
                       phi_t     = 0.46
                       phi_x     = 0.17
                       A         = 0.5*(uold(ind_cell(i),6)+uold(ind_cell(i),nvar+1))
                       B         = 0.5*(uold(ind_cell(i),7)+uold(ind_cell(i),nvar+2))
                       C         = 0.5*(uold(ind_cell(i),8)+uold(ind_cell(i),nvar+3))
                       emag      = 0.5*(A**2+B**2+C**2)
                       beta      = uold(ind_cell(i),5)*d/max(emag,smallc**2*smallr)
                       sigs      = log(1.0+(b_turb**2)*(sigma2/cs2)*beta/(beta+1.0))
                       scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2)/(1.0+1.0/beta))
#else
                       ! Best fit values to the Multi-ff KM model (Hydro)
                       phi_t     = 0.49
                       phi_x     = 0.19
                       sigs      = log(1.0+(b_turb**2)*(sigma2/cs2))
                       scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2))
#endif
                       if(sigma2/cs2.ge.sf_mach_threshold**2) then  ! MT
                          sfr_ff(i) = (eps_star*phi_t/2.0)*exp(3.0/8.0*sigs)*(2.0-erfc_pre_f08((sigs-scrit)/sqrt(2.0*sigs)))
                       else
                          sfr_ff(i) = 0.0d0
                       end if
                       ! CbC subgrid fragmentation kernel: characteristic cluster mass and
                       ! lognormal width from the same turbulent density PDF (sigs,scrit)
                       if(sf_cluster_sampling .and. trim(sf_cluster_kernel)=='lognormal') then
                          ! SF-weighted fragmentation density: closed-form ratio of the same
                          ! Gaussian-in-s tail integrals used for sfr_ff above (exponents 5/2,3/2)
                          rho_frag  = d*exp(1.5d0*sigs) &
                               * erfc_pre_f08((scrit-2.0d0*sigs)/sqrt(2.0d0*sigs)) &
                               / max(erfc_pre_f08((scrit-sigs)/sqrt(2.0d0*sigs)), 1.0d-30)
                          ! Coherent scale where alpha_vir(R_char)=1, sigma(R)^2 ~ R^(2*sf_cluster_turb_index)
                          Rchar     = (pi*factG*rho_frag*dx_loc**(2.0d0*sf_cluster_turb_index) &
                               / (5.0d0*sigma2))**(1.0d0/(2.0d0*sf_cluster_turb_index-2.0d0))
                          Mgchar    = (4.0d0/3.0d0)*pi*(rho_frag*scale_d)*(Rchar*scale_l)**3/1.989d33
                          cbc_mclchar_buf (ind_cell(i)) = sf_cluster_eps_cl*Mgchar
                          ! Fixed width (HC08/PN02: CMF width ~0.3-0.5 dex, roughly
                          ! Mach-independent) rather than the turbulent density-PDF
                          ! width sqrt(sigs), which measures a different quantity
                          ! (see doc/cbc_cluster_sampling_notes.tex)
                          cbc_sigmalnm_buf(ind_cell(i)) = sf_cluster_sigma_dex*log(10.0d0)
                          cbc_rchar_buf   (ind_cell(i)) = Rchar
                       endif
                    ! Multi-ff PN model
                    CASE (2)
                       ! Virial parameter
                       alpha0    = (5.0*sigma2)/(pi*factG*d*dx_loc**2)
                       ! Turbulent forcing parameter (Federrath 2008 & 2010)
                       if(pcomp*ndim-1.0.eq.0d0) then
                          zeta   = 0.5
                       else
                          zeta   = ((pcomp-1.0)+sqrt((pcomp**2-pcomp)*(1.0-ndim)))/(pcomp*ndim-1.0)
                       endif
                       b_turb    = 1.0+(1.0/ndim-1.0)*zeta
#ifdef SOLVERmhd
                       ! Best fit values to the Multi-ff PN model (MHD)
                       phi_t     = 0.47
                       theta     = 1.00
                       A         = 0.5*(uold(ind_cell(i),6)+uold(ind_cell(i),nvar+1))
                       B         = 0.5*(uold(ind_cell(i),7)+uold(ind_cell(i),nvar+2))
                       C         = 0.5*(uold(ind_cell(i),8)+uold(ind_cell(i),nvar+3))
                       emag      = 0.5*(A**2+B**2+C**2)
                       beta      = uold(ind_cell(i),5)*d/max(emag,smallc**2*smallr)
                       fbeta     = ((1+0.925*beta**(-3.0/2.0))**(2.0/3.0))/((1+1.0/beta)**2)
                       sigs      = log(1.0+(b_turb**2)*(sigma2/cs2)*beta/(beta+1.0))
                       scrit     = log(0.067/(theta**2)*alpha0*(sigma2/cs2)*fbeta)
#else
                       ! Best fit values to the Multi-ff PN model (Hydro)
                       phi_t     = 0.49
                       theta     = 0.97
                       sigs      = log(1.0+(b_turb**2)*(sigma2/cs2))
                       scrit     = log(0.067/(theta**2)*alpha0*(sigma2/cs2))
#endif
                       if(sigma2/cs2.ge.sf_mach_threshold**2) then  ! MT
                          sfr_ff(i) = (eps_star*phi_t/2.0)*exp(3.0/8.0*sigs)*(2.0-erfc_pre_f08((sigs-scrit)/sqrt(2.0*sigs)))
                       else
                          sfr_ff(i) = 0.0d0
                       endif
                    ! Virial criterion simple model
                    CASE (3)
                       ! Laplacian rho
                       lapld     =       ((d1+d)/2.0)-2.0*d+((d2+d)/2.0)
                       lapld     = lapld+((d3+d)/2.0)-2.0*d+((d4+d)/2.0)
                       lapld     = lapld+((d5+d)/2.0)-2.0*d+((d6+d)/2.0)
                       lapld     = lapld/(dx_loc/2.0)**2
                       alpha0    = (trgv-cs2*lapld/d)/(4*pi*factG*d)
                       if(alpha0<1.0.and.lapld<0.0) then
                          sfr_ff(i) = eps_star
                       else
                          sfr_ff(i) = 0.0
                          ok(i)     = .false.
                       endif
                    ! Padoan 2012 "a simple SF law"
                    CASE (4)
                       ! Feedback efficiency
                       t_dyn     = dx_loc/(2.0*sqrt(sigma2+cs2))
                       t_ff      = 0.5427*sqrt(1.0/(factG*max(d,smallr)))
                       sfr_ff(i) = eps_star*exp(-1.6*t_ff/t_dyn)
                    ! Hopkins 2013
                    CASE (5)
                       alpha0    = 0.5*(divv2+curlv2)/(factG*d)
                       if(alpha0<1.0) then
                          sfr_ff(i) = eps_star
                       else
                          sfr_ff(i) = 0.0
                          ok(i)     = .false.
                       endif
                    !  Federrath+ (2012) best fit model, see Kimm+ (2017) but with no jeans criterion, equivalent to NH but without sound speed term on virial parameter
                    CASE (6)
                       alpha0    = (5.0*sigma2)/(pi*factG*d*dx_loc**2)
                       b_turb    = 0.4
                       phi_t     = 0.57
                       theta     = 0.33
                       sigs      = log(1.0+(b_turb**2)*(sigma2/cs2))
                       scrit     = log(0.067/(theta**2)*alpha0*(sigma2/cs2))

                       sfr_ff(i) = eps_star/2.0*phi_t*exp(3.0/8.0*sigs)*(2.0-erfc_pre_f08((sigs-scrit)/sqrt(2.0*sigs)))
                    END SELECT
              endif
           endif
        end do
     else
        do i=1,ngrid
           ! Density criterion
           d=uold(ind_cell(i),1)
           if(d<=d0)then
              ok(i)=.false.
           else
              ! Temperature criterion
              T2=uold(ind_cell(i),5)*scale_T2*(gamma-1.0)
              nH=max(uold(ind_cell(i),1),smallr)*scale_nH
              T_poly=T2_star*(nH/nISM)**(g_star-1.0)
              T2=T2-T_poly
              if(T2>2e4)then
                 ok(i)=.false.
              else
                 if(tsfr_damp_IC>0.)then
                    sfr_ff(i) = eps_star*MIN(1.0d0,t/(tsfr_damp_IC*3.15d13/scale_t))
                 else
                 sfr_ff(i) = eps_star
              endif
           endif
           endif
        end do
     endif

     ! Geometrical criterion
     if(ivar_refine>0)then
        do i=1,ngrid
           d=uold(ind_cell(i),ivar_refine)
           if(d<=var_cut_refine) ok(i)=.false.
        end do
     endif

     ! Calculate number of new stars in each cell using Poisson statistics
     do i=1,ngrid
        nstar(i)=0
        if(ok(i))then
           ! Compute mean number of events
           d=uold(ind_cell(i),1)
           mcell=d*vol_loc
           ! Free fall time of an homogeneous sphere
           tstar= .5427*sqrt(1.0/(factG*max(d,smallr)))
           ! Gas mass to be converted into stars
           mgas=dtnew(ilevel)*(sfr_ff(i)/tstar)*mcell
           ! Poisson mean
           PoissMean=mgas/mstar
           if((trel>0.).and.(.not.cosmo)) PoissMean = PoissMean*min((t/trel),1._dp)
           ! Compute Poisson realisation
           call poissdev(seed,PoissMean,nstar(i))
           ! CbC: continuous SF-law budget (M_sf), captured before mgas is
           ! overwritten below by the Poisson-quantized n*mstar value. Capped
           ! at the same 90% depletion safety limit as the quantized path.
           ! Divided by the trigger probability P(nstar>0)=1-exp(-PoissMean)
           ! so that the expected mass formed per step is M_sf (unbiased for
           ! M_sf<mstar; budget -> mstar for small PoissMean, -> M_sf for large).
           if(sf_cluster_sampling .and. nstar(i)>0) cbc_mgas_buf(ind_cell(i)) = &
                min(mgas/(1.0d0-exp(-PoissMean)), 0.9d0*mcell)
           ! Compute depleted gas mass
           mgas=nstar(i)*mstar
           ! Security to prevent more than 90% of gas depletion
           if (mgas > 0.9*mcell) then
              nstar_corrected=int(0.9*mcell/mstar)
              mstar_lost_tmp=mstar_lost_tmp+(nstar(i)-nstar_corrected)*mstar
              nstar(i)=nstar_corrected
           endif
           ! Compute new stars local statistics
           mstar_tot_tmp=mstar_tot_tmp+nstar(i)*mstar
           if(nstar(i)>0)then
              ntot=ntot+1
              !if(f_w>0 .and. mechanical_feedback==0)ndebris_tot=ndebris_tot+1
           endif
        endif
     enddo
     ! Store nstar in array flag2
     do i=1,ngrid
        flag2(ind_cell(i))=nstar(i)
     end do
  end do
end subroutine starform2
!################################################################
!################################################################
!################################################################
!################################################################
subroutine starform4(ind_grid,ngrid)
  use amr_commons
  use hydro_commons
  integer ::ngrid
  integer ::ind,i,iskip
  real(dp)::d,u,v,w,e
  integer ,dimension(1:nvector)::ind_grid,ind_cell
  do ind=1,twotondim
     iskip=ncoarse+(ind-1)*ngridmax
     do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
     end do
     do i=1,ngrid

        d=uold(ind_cell(i),1)
        u=uold(ind_cell(i),2)
        v=uold(ind_cell(i),3)
        w=uold(ind_cell(i),4)
        e=uold(ind_cell(i),5)*d
#ifdef SOLVERmhd
        bx1=uold(ind_cell(i),6)
        by1=uold(ind_cell(i),7)
        bz1=uold(ind_cell(i),8)
        bx2=uold(ind_cell(i),nvar+1)
        by2=uold(ind_cell(i),nvar+2)
        bz2=uold(ind_cell(i),nvar+3)
        e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
        e=e+0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=0,nener-1
           e=e+uold(ind_cell(i),inener+irad)
        end do
#endif
        uold(ind_cell(i),1)=d
        uold(ind_cell(i),2)=d*u
        uold(ind_cell(i),3)=d*v
        uold(ind_cell(i),4)=d*w
        uold(ind_cell(i),5)=e
     end do
     do ivar=imetal,nvar
        do i=1,ngrid
           d=uold(ind_cell(i),1)
           w=uold(ind_cell(i),ivar)
           uold(ind_cell(i),ivar)=d*w
        end do
     end do
  end do
end subroutine starform4
!################################################################
!################################################################
!################################################################
!################################################################
subroutine tracer2star(ind_tracer, proba, xstar, istar, nattach, seed)
  use amr_commons
  use random
  use pm_commons
  implicit none

  integer, intent(in) :: nattach
  integer, dimension(1:nvector), intent(in) :: ind_tracer, istar
  real(dp), dimension(1:nvector), intent(in) :: proba
  real(dp), dimension(1:nvector, 1:3), intent(in) :: xstar

  logical, dimension(1:nvector) :: attach
  integer :: i, idim, n
  real(dp) :: r

  integer,dimension(1:IRandNumSize) :: seed

  attach = .false.

  n = 0
  do i = 1, nattach
     call ranf(seed, r)
     attach(i) = r < proba(i)
  end do

  ! Change particle pointer and kind
  do i = 1, nattach
     if (attach(i)) then
        n = n + 1
        partp(ind_tracer(i)) = istar(i)
        ! Tag particle with star id
        partp(ind_tracer(i)) = istar(i)
        typep(ind_tracer(i))%family = FAM_TRACER_STAR
     end if
  end do

  ! Change particle location
  do idim = 1, ndim
     do i = 1, nattach
        if (attach(i)) then
           xp(ind_tracer(i), idim) = xstar(i, idim)
        end if
     end do
  end do

  ! Save state of the particle
  do i = 1, nattach
     if (attach(i)) then
        ! Set move_flag to 1 to prevent further move
        move_flag(ind_tracer(i)) = 1
     end if
  end do

end subroutine tracer2star
!################################################################
!################################################################
!################################################################
!################################################################
subroutine getnbor(ind_cell,ind_father,ncell,ilevel)
  use amr_commons
  implicit none
  integer::ncell,ilevel
  integer,dimension(1:nvector)::ind_cell
  integer,dimension(1:nvector,0:twondim)::ind_father
  !-----------------------------------------------------------------
  ! This subroutine determines the 2*ndim neighboring cells
  ! cells of the input cell (ind_cell).
  ! If for some reasons they don't exist, the routine returns
  ! the input cell.
  !-----------------------------------------------------------------
  integer::i,j,iok,ind
  integer,dimension(1:nvector)::ind_grid_father,pos
  integer,dimension(1:nvector,0:twondim)::igridn,igridn_ok
  integer,dimension(1:nvector,1:twondim)::icelln_ok


  if(ilevel==1)then
     write(*,*) 'Warning: attempting to form stars on level 1 --> this is not allowed ...'
     return
  endif

  ! Get father cell
  do i=1,ncell
     ind_father(i,0)=ind_cell(i)
  end do

  ! Get father cell position in the grid
  do i=1,ncell
     pos(i)=(ind_father(i,0)-ncoarse-1)/ngridmax+1
  end do

  ! Get father grid
  do i=1,ncell
     ind_grid_father(i)=ind_father(i,0)-ncoarse-(pos(i)-1)*ngridmax
  end do

  ! Get neighboring father grids
  call getnborgrids(ind_grid_father,igridn,ncell)

  ! Loop over position
  do ind=1,twotondim

     ! Select father cells that sit at position ind
     do j=0,twondim
        iok=0
        do i=1,ncell
           if(pos(i)==ind)then
              iok=iok+1
              igridn_ok(iok,j)=igridn(i,j)
           end if
        end do
     end do

     ! Get neighboring cells for selected cells
     if(iok>0)call getnborcells(igridn_ok,ind,icelln_ok,iok)

     ! Update neighboring father cells for selected cells
     do j=1,twondim
        iok=0
        do i=1,ncell
           if(pos(i)==ind)then
              iok=iok+1
              if(icelln_ok(iok,j)>0)then
                 ind_father(i,j)=icelln_ok(iok,j)
              else
                 ind_father(i,j)=ind_cell(i)
              end if
           end if
        end do
     end do

  end do


end subroutine getnbor
!##############################################################
!##############################################################
!##############################################################
!##############################################################
function erfc_pre_f08(x)

! complementary error function
  use amr_commons, ONLY: dp
  implicit none
  real(dp) erfc_pre_f08
  real(dp) x, y
  real(kind=8) pv, ph
  real(kind=8) q0, q1, q2, q3, q4, q5, q6, q7
  real(kind=8) p0, p1, p2, p3, p4, p5, p6, p7
  parameter(pv= 1.26974899965115684d+01, ph= 6.10399733098688199d+00)
  parameter(p0= 2.96316885199227378d-01, p1= 1.81581125134637070d-01)
  parameter(p2= 6.81866451424939493d-02, p3= 1.56907543161966709d-02)
  parameter(p4= 2.21290116681517573d-03, p5= 1.91395813098742864d-04)
  parameter(p6= 9.71013284010551623d-06, p7= 1.66642447174307753d-07)
  parameter(q0= 6.12158644495538758d-02, q1= 5.50942780056002085d-01)
  parameter(q2= 1.53039662058770397d+00, q3= 2.99957952311300634d+00)
  parameter(q4= 4.95867777128246701d+00, q5= 7.41471251099335407d+00)
  parameter(q6= 1.04765104356545238d+01, q7= 1.48455557345597957d+01)

  y = x*x
  y = EXP(-y)*x*(p7/(y+q7)+p6/(y+q6) + p5/(y+q5)+p4/(y+q4)+p3/(y+q3) &
       &       + p2/(y+q2)+p1/(y+q1)+p0/(y+q0))
  if (x < ph) y = y+2d0/(exp(pv*x)+1.0)
  erfc_pre_f08 = y

  return

end function erfc_pre_f08
