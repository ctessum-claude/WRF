!WRF:MEDIATION_LAYER:SOLVER

#define BENCH_START(A)
#define BENCH_END(A)

MODULE module_first_rk_step_part2

CONTAINS

  SUBROUTINE first_rk_step_part2 (   grid , config_flags        &
                             , moist , moist_old , moist_tend   &
                             , chem  , chem_tend                &
                             , tracer, tracer_tend              &
                             , scalar , scalar_tend             &
                             , fdda3d, fdda2d                   &
                             , ru_tendf, rv_tendf               &
                             , rw_tendf, t_tendf                &
                             , ph_tendf, mu_tendf               &
                             , tke_tend                         &
                             , adapt_step_flag , curr_secs      &
                             , psim , psih , gz1oz0 , chklowq   &
                             , cu_act_flag , hol , th_phy       &
                             , pi_phy , p_phy , t_phy           &
                             , dz8w , p8w , t8w                 &
                             , nba_mij, n_nba_mij               & !JDM
                             , nba_rij, n_nba_rij               & !JDM
                             , ids, ide, jds, jde, kds, kde     &
                             , ims, ime, jms, jme, kms, kme     &
                             , ips, ipe, jps, jpe, kps, kpe     &
                             , imsx,imex,jmsx,jmex,kmsx,kmex    &
                             , ipsx,ipex,jpsx,jpex,kpsx,kpex    &
                             , imsy,imey,jmsy,jmey,kmsy,kmey    &
                             , ipsy,ipey,jpsy,jpey,kpsy,kpey    &
                             , k_start , k_end                  &
                            )
    USE module_state_description
    USE module_model_constants
    USE module_domain, ONLY : domain
    USE module_configure, ONLY : grid_config_rec_type, model_config_rec
    USE module_big_step_utilities_em, ONLY : conv_t_tendf_to_moist
#ifdef DM_PARALLEL
    USE module_dm, ONLY : local_communicator, mytask, ntasks, ntasks_x, ntasks_y, local_communicator_periodic, &
                          wrf_dm_maxval, wrf_err_message, local_communicator_x, local_communicator_y
    USE module_comm_dm, ONLY : halo_em_tke_c_sub,halo_em_tke_d_sub,halo_em_tke_e_sub            &
            ,halo_em_phys_pbl_sub,halo_em_phys_shcu_sub &
            ,halo_em_fdda_sub,halo_em_phys_diffusion_sub,halo_em_tke_3_sub &
            ,halo_em_tke_5_sub,halo_obs_nudge_sub,period_bdy_em_a1_sub,period_bdy_em_phy_bc_sub &
            ,period_bdy_em_fdda_bc_sub,period_bdy_em_chem_sub,halo_em_phys_cu_sub,halo_em_helicity_sub
#endif

    USE module_driver_constants
    USE module_diffusion_em, ONLY : phy_bc, cal_deform_and_div, compute_diff_metrics, &
                                    vertical_diffusion_2, horizontal_diffusion_2, calculate_km_kh, &
                                    tke_rhs, cal_helicity, &
                                    nonlocal_flux,meso_length_scale,free_atmos_length, &
                                    vertical_diffusion_implicit !XZ 
    USE module_em, ONLY : calculate_phy_tend
    USE module_fddaobs_driver, ONLY : fddaobs_driver
    USE module_bc, ONLY : set_physical_bc3d, set_physical_bc2d
    USE module_physics_addtendc, ONLY : update_phy_ten
    USE module_esm_dump, ONLY : esm_dump_want, esm_dump_open, esm_dump_close, esm_dump_var, esm_dump_col
    USE module_diffusion_em, ONLY : esm_tke_terms

    USE module_sfs_driver !JDM
    USE module_stoch, ONLY : update_stoch_ten, perturb_physics_tend, RAND_PERT_UPDATE, contiguize_2d


    IMPLICIT NONE

    TYPE ( domain ), INTENT(INOUT) :: grid
    TYPE ( grid_config_rec_type ), INTENT(IN) :: config_flags

    INTEGER, INTENT(IN) :: ids, ide, jds, jde, kds, kde,     &
                           ims, ime, jms, jme, kms, kme,     &
                           ips, ipe, jps, jpe, kps, kpe,     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,    &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,    &
                           imsy,imey,jmsy,jmey,kmsy,kmey,    &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey



    LOGICAL ,INTENT(IN)                        :: adapt_step_flag
    REAL, INTENT(IN)                           :: curr_secs

    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_moist),INTENT(INOUT)   :: moist
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_moist),INTENT(IN)      :: moist_old
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_moist),INTENT(INOUT)   :: moist_tend
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_chem),INTENT(INOUT)   :: chem
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_chem),INTENT(INOUT)   :: chem_tend
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_tracer),INTENT(INOUT)   :: tracer
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_tracer),INTENT(INOUT)   :: tracer_tend
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_scalar),INTENT(INOUT)   :: scalar
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_scalar),INTENT(INOUT)   :: scalar_tend
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme,num_fdda3d),INTENT(INOUT)  :: fdda3d
    REAL    ,DIMENSION(ims:ime,1:1,jms:jme,num_fdda2d),INTENT(INOUT)      :: fdda2d
    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: psim
    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: psih
    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: gz1oz0
    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: chklowq
    LOGICAL ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: cu_act_flag
    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT)         :: hol

    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: th_phy
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: pi_phy
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: p_phy
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: t_phy
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: dz8w
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: p8w
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: t8w

    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: ru_tendf
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: rv_tendf
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: rw_tendf
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: ph_tendf
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: t_tendf
    REAL    ,DIMENSION(ims:ime,kms:kme,jms:jme), INTENT(INOUT) :: tke_tend

    REAL    ,DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: mu_tendf

    INTEGER , INTENT(IN)                          ::  k_start, k_end

!JDM
  INTEGER, INTENT(  IN ) :: n_nba_mij, n_nba_rij

  REAL ,DIMENSION(grid%sm31:grid%em31,grid%sm32:grid%em32,grid%sm33:grid%em33,n_nba_mij) &
  :: nba_mij

  REAL ,DIMENSION(grid%sm31:grid%em31,grid%sm32:grid%em32,grid%sm33:grid%em33,n_nba_rij) &
  :: nba_rij

! Local

    REAL, DIMENSION( ims:ime, jms:jme ) :: ht_loc
    REAL :: scale_factor
    INTEGER, DIMENSION( ims:ime, jms:jme ) :: shadowmask 
    INTEGER                             :: ij
    INTEGER  num_roof_layers
    INTEGER  num_wall_layers
    INTEGER  num_road_layers
    INTEGER  iswater
    INTEGER  rk_step 
    INTEGER  n
    LOGICAL :: stepsp_test
    ! EarthSciML instrumentation (module_esm_dump): 'theta_m_conv' dump around conv_t_tendf_to_moist
    LOGICAL :: esm_thm
    INTEGER :: esm_i, esm_j, esm_kc, esm_ie, esm_je, esm_ke
    LOGICAL :: esm_tk
    INTEGER :: esm_im
    CHARACTER(LEN=16) :: esm_nm
    REAL, ALLOCATABLE :: esm_ru(:,:,:), esm_rv(:,:,:), esm_rw(:,:,:), esm_rt(:,:,:), esm_rk(:,:,:), esm_rq(:,:,:,:)

#if ( WRF_DFI_RADAR == 1 )
    INTEGER  i_start,i_end,j_start,j_end,i,j,k
#endif

    REAL, DIMENSION(ims:ime,jms:jme) :: SPFORCS3d_loc, SPFORCC3d_loc, SP_AMP3d_loc

 ! initialize all tendencies to zero in order to update physics
 ! tendencies first (separate from dry dynamics).

   rk_step = 1

      IF ((grid%skebs_on==1).and.(grid%id .EQ. 1 )) then
          ! update and backtransform T
          CALL RAND_PERT_UPDATE(grid,'T',                                     &
                          grid%SPTFORCS,grid%SPTFORCC,                        &
                          grid%SPT_AMP,grid%ALPH_T,                           &
                          ips, ipe, jps, jpe, kps, kpe,                       &
                          ids, ide, jds, jde, kds, kde,                       &
                          ims, ime, jms, jme, kms, kme,                       &
                          k_start, k_end,                                     &
                          imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                          ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                          imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                          ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                          grid%num_stoch_levels,grid%num_stoch_levels,        &
                          grid%num_stoch_levels,grid%num_stoch_levels,        &
                          config_flags%restart, grid%iseedarr_skebs,          &
                          config_flags%seed_dim,                              &
                          grid%DX,grid%DY,grid%skebs_vertstruc,               &
                          grid%rt_tendf_stoch,                                &
                          grid%stddev_cutoff_sppt,grid%gridpt_stddev_sppt, & 
                          grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPUV      )
          ! Update streamfunction, backtransform U
           CALL RAND_PERT_UPDATE(grid,'U',                                    &
                           grid%SPSTREAMFORCS,grid%SPSTREAMFORCC,             &
                           grid%SPSTREAM_AMP,grid%ALPH_PSI,                   &
                           ips, ipe, jps, jpe, kps, kpe,                      &
                           ids, ide, jds, jde, kds, kde,                      &
                           ims, ime, jms, jme, kms, kme,                      &
                           k_start, k_end,                                    &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                     &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                     &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                     &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                     &
                           grid% num_stoch_levels,grid% num_stoch_levels,     &
                           grid% num_stoch_levels,grid% num_stoch_levels,     &
                           config_flags%restart, grid%iseedarr_skebs,         &
                           config_flags%seed_dim,                             &
                           grid%DX,grid%DY,grid%skebs_vertstruc,              &
                           grid%ru_tendf_stoch,                               &
                           grid%stddev_cutoff_sppt,grid%gridpt_stddev_sppt, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPUV     )
          ! Don't update streamfunction, backtransform V
           CALL RAND_PERT_UPDATE(grid,'V',                                    &
                           grid%SPSTREAMFORCS,grid%SPSTREAMFORCC,             &
                           grid%SPSTREAM_AMP,grid%ALPH_PSI,                   &
                           ips, ipe, jps, jpe, kps, kpe,                      &
                           ids, ide, jds, jde, kds, kde,                      &
                           ims, ime, jms, jme, kms, kme,                      &
                           k_start, k_end,                                    &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                     &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                     &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                     &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                     &
                           grid% num_stoch_levels,grid% num_stoch_levels,     &
                           grid% num_stoch_levels,grid% num_stoch_levels,     &
                           config_flags%restart, grid%iseedarr_skebs,         &
                           config_flags%seed_dim,                             &
                           grid%DX,grid%DY,grid%skebs_vertstruc,              &
                           grid%rv_tendf_stoch,                               &
                           grid%stddev_cutoff_sppt,grid%gridpt_stddev_sppt, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT      )
       ENDIF !skebs_on 

     if ((grid%sppt_on==1).and.(grid%id .EQ. 1 )) then
          CALL RAND_PERT_UPDATE(grid,'T',                                     &
                          grid%SPPTFORCS,grid%SPPTFORCC,                      &
                          grid%SPPT_AMP,grid%ALPH_SPPT,                       &
                          ips, ipe, jps, jpe, kps, kpe,                       &
                          ids, ide, jds, jde, kds, kde,                       &
                          ims, ime, jms, jme, kms, kme,                       &
                          k_start, k_end,                                     &
                          imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                          ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                          imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                          ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                          grid%num_stoch_levels,grid%num_stoch_levels,        &
                          grid%num_stoch_levels,grid%num_stoch_levels,        &
                          config_flags%restart, grid%iseedarr_sppt,           &
                          config_flags%seed_dim,                              &
                          grid%DX,grid%DY,grid%sppt_vertstruc,                &
                          grid%rstoch,                                        &
                          grid%stddev_cutoff_sppt,grid%gridpt_stddev_sppt, & 
                          grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT       )
       ENDIF !sppt_on

      if ((grid%rand_perturb_on==1).and.(grid%id .EQ. 1 )) then
           CALL RAND_PERT_UPDATE(grid,'T',                                     &
                           grid%SPFORCS,grid%SPFORCC,                          &
                           grid%SP_AMP,grid%ALPH_RAND,                         &
                           ips, ipe, jps, jpe, kps, kpe,                       &
                           ids, ide, jds, jde, kds, kde,                       &
                           ims, ime, jms, jme, kms, kme,                       &
                           k_start, k_end,                                     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           config_flags%restart, grid%iseedarr_rand_pert,      &
                           config_flags%seed_dim,                              &
                           grid%DX,grid%DY,grid%rand_pert_vertstruc,           &
                           grid%RAND_PERT,                                     &
                           grid%stddev_cutoff_rand_pert,grid%gridpt_stddev_rand_pert, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT       )
      ENDIF !rand_perturb_on

      IF ( grid%stepsp > 0 ) THEN
         stepsp_test = ( MOD(grid%itimestep, grid%stepsp) == 0 )
      ELSE
         stepsp_test = .FALSE.
      END IF
      If_multi_perturb: if ((config_flags%multi_perturb==1).and.(grid%id == 1) .and. &
          (stepsp_test .or. grid%itimestep == 1)) then
        Loop_multi_perturb: DO n = 2, config_flags%num_pert_3d
           CALL contiguize_2d ( .TRUE. , grid%SPFORCS3d, SPFORCS3d_loc, n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
           CALL contiguize_2d ( .TRUE. , grid%SPFORCC3d, SPFORCC3d_loc, n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
           CALL contiguize_2d ( .TRUE. , grid%SP_AMP3d,  SP_AMP3d_loc,  n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
           CALL RAND_PERT_UPDATE(grid,'T',                                     &
                           SPFORCS3d_loc, SPFORCC3d_loc, SP_AMP3d_loc,         &
                           grid%ALPH_RAND3d(n),                                &
                           ips, ipe, jps, jpe, kps, kpe,                       &
                           ids, ide, jds, jde, kds, kde,                       &
                           ims, ime, jms, jme, kms, kme,                       &
                           k_start, k_end,                                     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           config_flags%restart, grid%iseedarr_mult3d(:,n),    &
                           config_flags%seed_dim,                              &
                           grid%DX,grid%DY,grid%mult3d_vertstruc(n),           &
                           grid%PERT3D(:,:,:,n),                               &
                           grid%stddev_cutoff_mult3d(n),                       &
                           grid%gridpt_stddev_mult3d(n),                       &
                           grid%VERTSTRUCC3d(:,:,:,n),                         &
                           grid%VERTSTRUCS3d(:,:,:,n),                         &
                           grid%VERTAMPT3d(:,n)                                )
           CALL contiguize_2d ( .FALSE., grid%SPFORCS3d, SPFORCS3d_loc, n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
           CALL contiguize_2d ( .FALSE., grid%SPFORCC3d, SPFORCC3d_loc, n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
           CALL contiguize_2d ( .FALSE., grid%SP_AMP3d,  SP_AMP3d_loc,  n,       &
                                ips, ipe, jps, jpe, 1, config_flags%num_pert_3d, &
                                ids, ide, jds, jde, 1, config_flags%num_pert_3d, &
                                ims, ime, jms, jme, 1, config_flags%num_pert_3d  )
        END DO Loop_multi_perturb
      ENDIF If_multi_perturb

      if ((grid%spp_conv==1).and.(grid%id .EQ. 1 )) then
           CALL RAND_PERT_UPDATE(grid,'T',                                     &
                           grid%SPFORCS2,grid%SPFORCC2,                        &
                           grid%SP_AMP2,grid%ALPH_RAND2,                       &
                           ips, ipe, jps, jpe, kps, kpe,                       &
                           ids, ide, jds, jde, kds, kde,                       &
                           ims, ime, jms, jme, kms, kme,                       &
                           k_start, k_end,                                     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           config_flags%restart, grid%iseedarr_spp_conv,       &
                           config_flags%seed_dim,                              &
                           grid%DX,grid%DY,grid%vertstruc_spp_conv,            &
                           grid%pattern_spp_conv,                              & 
                           grid%stddev_cutoff_spp_conv,grid%gridpt_stddev_spp_conv, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT       )
      ENDIF !spp_conv
      if ((grid%spp_pbl==1).and.(grid%id .EQ. 1 )) then
           CALL RAND_PERT_UPDATE(grid,'T',                                     &
                           grid%SPFORCS3,grid%SPFORCC3,                        &
                           grid%SP_AMP3,grid%ALPH_RAND3,                       &
                           ips, ipe, jps, jpe, kps, kpe,                       &
                           ids, ide, jds, jde, kds, kde,                       &
                           ims, ime, jms, jme, kms, kme,                       &
                           k_start, k_end,                                     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           config_flags%restart, grid%iseedarr_spp_pbl,        &
                           config_flags%seed_dim,                              &
                           grid%DX,grid%DY,grid%vertstruc_spp_pbl,             &
                           grid%pattern_spp_pbl,                               & 
                           grid%stddev_cutoff_spp_pbl,grid%gridpt_stddev_spp_pbl, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT       )
      ENDIF !spp_pbl
      if ((grid%spp_lsm==1).and.(grid%id .EQ. 1 )) then
           CALL RAND_PERT_UPDATE(grid,'T',                                     &
                           grid%SPFORCS4,grid%SPFORCC4,                        &
                           grid%SP_AMP4,grid%ALPH_RAND4,                       &
                           ips, ipe, jps, jpe, kps, kpe,                       &
                           ids, ide, jds, jde, kds, kde,                       &
                           ims, ime, jms, jme, kms, kme,                       &
                           k_start, k_end,                                     &
                           imsx,imex,jmsx,jmex,kmsx,kmex,                      &
                           ipsx,ipex,jpsx,jpex,kpsx,kpex,                      &
                           imsy,imey,jmsy,jmey,kmsy,kmey,                      &
                           ipsy,ipey,jpsy,jpey,kpsy,kpey,                      &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           grid%num_stoch_levels,grid%num_stoch_levels,        &
                           config_flags%restart, grid%iseedarr_spp_lsm,        &
                           config_flags%seed_dim,                              &
                           grid%DX,grid%DY,grid%vertstruc_spp_lsm,             &
                           grid%pattern_spp_lsm,                               & 
                           grid%stddev_cutoff_spp_lsm,grid%gridpt_stddev_spp_lsm, & 
                           grid%VERTSTRUCC,grid%VERTSTRUCS,grid%VERTAMPT       )
      ENDIF !spp_lsm

! calculate_phy_tend

BENCH_START(cal_phy_tend)
      !$OMP PARALLEL DO   &
      !$OMP PRIVATE ( ij )

      DO ij = 1 , grid%num_tiles

        CALL wrf_debug ( 200 , ' call calculate_phy_tend' )
        CALL calculate_phy_tend (config_flags,grid%c1h,grid%c2h,       &
                     grid%mut,grid%muu,grid%muv,pi_phy,                &
                     grid%rthraten,                                    &
                     grid%rublten,grid%rvblten,grid%rthblten,          &
                     grid%rqvblten,grid%rqcblten,grid%rqiblten,        &
                     grid%rucuten,grid%rvcuten,grid%rthcuten,          &
                     grid%rqvcuten,grid%rqccuten,grid%rqrcuten,        &
                     grid%rqicuten,grid%rqscuten,                      &
                     grid%rushten,grid%rvshten,grid%rthshten,          &
                     grid%rqvshten,grid%rqcshten,grid%rqrshten,        &
                     grid%rqishten,grid%rqsshten,grid%rqgshten,        &
                     grid%RUNDGDTEN,grid%RVNDGDTEN,grid%RTHNDGDTEN,grid%RQVNDGDTEN, &
                     grid%RMUNDGDTEN,                                  &
                     grid%ruiauten,grid%rviauten,grid%rthiauten,       &
                     grid%rqviauten,grid%rqciauten,grid%rqriauten,     &
                     grid%rqiiauten,grid%rqsiauten,grid%rqgiauten,     &
                     grid%rmuiauten,grid%rphiauten,                    &
                     grid%u_iau,grid%v_iau,grid%t_iau,grid%ph_iau,     &
                     grid%mu_iau,grid%qv_iau,grid%qc_iau,grid%qr_iau,  &
                     grid%qs_iau,grid%qi_iau,grid%qg_iau,              &
                     grid%itimestep,                                   &
                     scalar, scalar_tend, num_scalar,                  &
                     tracer, tracer_tend, num_tracer,                  &
                     ids,ide, jds,jde, kds,kde,                        &
                     ims,ime, jms,jme, kms,kme,                        &
                     grid%i_start(ij), min(grid%i_end(ij),ide-1),      &
                     grid%j_start(ij), min(grid%j_end(ij),jde-1),      &
                     k_start    , min(k_end,kde-1)                     )

      ENDDO
      !$OMP END PARALLEL DO
BENCH_END(cal_phy_tend)

! tke diffusion

       IF(config_flags%diff_opt .eq. 2 .OR. config_flags%diff_opt .eq. 1) THEN
       esm_tk = config_flags%diff_opt .eq. 2 .AND. grid%num_tiles == 1 .AND. grid%i_start(1) == ids .AND. grid%j_start(1) == jds
       IF ( esm_tk .AND. esm_dump_want('tke3d_in') ) THEN
         CALL esm_dump_open('tke3d_in')
         CALL esm_dump_var('itimestep', grid%itimestep)
         CALL esm_dump_var('dt', grid%dt)
         CALL esm_dump_var('dx', grid%dx)
         CALL esm_dump_var('dy', grid%dy)
         CALL esm_dump_var('rdx', grid%rdx)
         CALL esm_dump_var('rdy', grid%rdy)
         CALL esm_dump_var('cf1', grid%cf1)
         CALL esm_dump_var('cf2', grid%cf2)
         CALL esm_dump_var('cf3', grid%cf3)
         CALL esm_dump_var('diff_opt', config_flags%diff_opt)
         CALL esm_dump_var('km_opt', config_flags%km_opt)
         CALL esm_dump_var('mix_isotropic', config_flags%mix_isotropic)
         CALL esm_dump_var('mix_full_fields', config_flags%mix_full_fields)
         CALL esm_dump_var('mix_upper_bound', grid%mix_upper_bound)
         CALL esm_dump_var('damp_opt', config_flags%damp_opt)
         CALL esm_dump_var('zdamp', grid%zdamp)
         CALL esm_dump_var('dampcoef', grid%dampcoef)
         CALL esm_dump_var('khdif', grid%khdif)
         CALL esm_dump_var('kvdif', grid%kvdif)
         CALL esm_dump_var('c_k', config_flags%c_k)
         CALL esm_dump_var('c_s', config_flags%c_s)
         CALL esm_dump_var('tke_upper_bound', config_flags%tke_upper_bound)
         CALL esm_dump_var('tke_drag_coefficient', config_flags%tke_drag_coefficient)
         CALL esm_dump_var('tke_heat_flux', config_flags%tke_heat_flux)
         CALL esm_dump_var('isfflx', config_flags%isfflx)
         CALL esm_dump_var('sf_sfclay_physics', config_flags%sf_sfclay_physics)
         CALL esm_dump_var('bl_pbl_physics', config_flags%bl_pbl_physics)
         CALL esm_dump_var('use_theta_m', config_flags%use_theta_m)
         CALL esm_dump_var('warm_rain', grid%warm_rain)
         CALL esm_dump_var('num_moist', num_moist)
         CALL esm_dump_var('num_scalar', num_scalar)
         CALL esm_dump_var('param_first_scalar', PARAM_FIRST_SCALAR)
         CALL esm_dump_var('p_qv', P_QV)
         CALL esm_dump_var('open_xs', config_flags%open_xs)
         CALL esm_dump_var('open_xe', config_flags%open_xe)
         CALL esm_dump_var('open_ys', config_flags%open_ys)
         CALL esm_dump_var('open_ye', config_flags%open_ye)
         CALL esm_dump_var('periodic_x', config_flags%periodic_x)
         CALL esm_dump_var('periodic_y', config_flags%periodic_y)
         CALL esm_dump_var('g', g)
         CALL esm_dump_var('r_d', r_d)
         CALL esm_dump_var('r_v', r_v)
         CALL esm_dump_var('cp', cp)
         CALL esm_dump_var('t0', t0)
         CALL esm_dump_var('p1000mb', p1000mb)
         CALL esm_dump_var('rcp', rcp)
         CALL esm_dump_var('xlv', xlv)
         CALL esm_dump_var('ep_2', ep_2)
         CALL esm_dump_var('u_2', grid%u_2(ids:ide,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('v_2', grid%v_2(ids:ide-1,kds:kde-1,jds:jde))
         CALL esm_dump_var('w_2', grid%w_2(ids:ide-1,kds:kde,jds:jde-1))
         CALL esm_dump_var('t_2', grid%t_2(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('tke_2', grid%tke_2(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('ph_2', grid%ph_2(ids:ide-1,kds:kde,jds:jde-1))
         CALL esm_dump_var('phb', grid%phb(ids:ide-1,kds:kde,jds:jde-1))
         CALL esm_dump_var('mut', grid%mut(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('muu', grid%muu(ids:ide,jds:jde-1))
         CALL esm_dump_var('muv', grid%muv(ids:ide-1,jds:jde))
         CALL esm_dump_var('th_phy', th_phy(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('p_phy', p_phy(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('t_phy', t_phy(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('pi_phy', pi_phy(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('p8w', p8w(ids:ide-1,kds:kde,jds:jde-1))
         CALL esm_dump_var('t8w', t8w(ids:ide-1,kds:kde,jds:jde-1))
         CALL esm_dump_var('rho', grid%rho(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('alt', grid%alt(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('hfx', grid%hfx(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('qfx', grid%qfx(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('ust', grid%ust(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('ustm', grid%ustm(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('u_base', grid%u_base(kds:kde-1))
         CALL esm_dump_var('v_base', grid%v_base(kds:kde-1))
         CALL esm_dump_var('t_base', grid%t_base(kds:kde-1))
         CALL esm_dump_var('qv_base', grid%qv_base(kds:kde-1))
         CALL esm_dump_var('t_init', grid%t_init(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('c1h', grid%c1h(kds:kde))
         CALL esm_dump_var('c2h', grid%c2h(kds:kde))
         CALL esm_dump_var('c1f', grid%c1f(kds:kde))
         CALL esm_dump_var('c2f', grid%c2f(kds:kde))
         CALL esm_dump_var('fnm', grid%fnm(kds:kde))
         CALL esm_dump_var('fnp', grid%fnp(kds:kde))
         CALL esm_dump_var('dn', grid%dn(kds:kde))
         CALL esm_dump_var('dnw', grid%dnw(kds:kde))
         CALL esm_dump_var('rdn', grid%rdn(kds:kde))
         CALL esm_dump_var('rdnw', grid%rdnw(kds:kde))
         CALL esm_dump_var('znu', grid%znu(kds:kde))
         CALL esm_dump_var('znw', grid%znw(kds:kde))
         CALL esm_dump_var('msftx', grid%msftx(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('msfty', grid%msfty(ids:ide-1,jds:jde-1))
         CALL esm_dump_var('msfux', grid%msfux(ids:ide,jds:jde-1))
         CALL esm_dump_var('msfuy', grid%msfuy(ids:ide,jds:jde-1))
         CALL esm_dump_var('msfvx', grid%msfvx(ids:ide-1,jds:jde))
         CALL esm_dump_var('msfvy', grid%msfvy(ids:ide-1,jds:jde))
         CALL esm_dump_var('ht', grid%ht(ids:ide-1,jds:jde-1))
         DO esm_im = 1, num_moist
           WRITE(esm_nm,'(A,I0)') 'moist_', esm_im
           CALL esm_dump_var(TRIM(esm_nm), moist(ids:ide-1,kds:kde-1,jds:jde-1,esm_im))
         END DO
         CALL esm_dump_close()
       END IF

BENCH_START(comp_diff_metrics_tim)
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles
           CALL wrf_debug ( 200 , ' call compute_diff_metrics ' )
           CALL compute_diff_metrics ( config_flags, grid%ph_2, grid%phb, grid%z, grid%rdz, grid%rdzw, &
                                       grid%zx, grid%zy, grid%rdx, grid%rdy,                      &
                                       ids, ide, jds, jde, kds, kde,          &
                                       ims, ime, jms, jme, kms, kme,          &
                                       grid%i_start(ij), grid%i_end(ij),      &
                                       grid%j_start(ij), grid%j_end(ij),      &
                                       k_start    , k_end                    )
         ENDDO
         !$OMP END PARALLEL DO
BENCH_END(comp_diff_metrics_tim)

#ifdef DM_PARALLEL
#  include "HALO_EM_TKE_C.inc"
#  include "PERIOD_BDY_EM_A1.inc"
#endif

BENCH_START(tke_diff_bc_tim)
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )

         DO ij = 1 , grid%num_tiles

           CALL wrf_debug ( 200 , ' call bc for diffusion_metrics ' )
           CALL set_physical_bc3d( grid%rdzw , 'w', config_flags,           &
                                   ids, ide, jds, jde, kds, kde,       &
                                   ims, ime, jms, jme, kms, kme,       &
                                   ips, ipe, jps, jpe, kps, kpe,       &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij),   &
                                   k_start    , k_end                 )
           CALL set_physical_bc3d( grid%rdz , 'w', config_flags,            &
                                   ids, ide, jds, jde, kds, kde,       &
                                   ims, ime, jms, jme, kms, kme,       &
                                   ips, ipe, jps, jpe, kps, kpe,       &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij),   &
                                   k_start    , k_end                 )
           CALL set_physical_bc3d( grid%z , 'w', config_flags,              &
                                   ids, ide, jds, jde, kds, kde,       &
                                   ims, ime, jms, jme, kms, kme,       &
                                   ips, ipe, jps, jpe, kps, kpe,       &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij),   &
                                   k_start    , k_end                 )
           CALL set_physical_bc3d( grid%zx , 'e', config_flags,             &
                                   ids, ide, jds, jde, kds, kde,       &
                                   ims, ime, jms, jme, kms, kme,       &
                                   ips, ipe, jps, jpe, kps, kpe,       &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij),   &
                                   k_start    , k_end                 )
           CALL set_physical_bc3d( grid%zy , 'f', config_flags,             &
                                   ids, ide, jds, jde, kds, kde,       &
                                   ims, ime, jms, jme, kms, kme,       &
                                   ips, ipe, jps, jpe, kps, kpe,       &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij),   &
                                   k_start    , k_end                 )
           CALL set_physical_bc2d( grid%ustm, 't', config_flags,            &
                                   ids, ide, jds, jde,                 &
                                   ims, ime, jms, jme,                 &
                                   ips, ipe, jps, jpe,                 &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij)   )
          CALL set_physical_bc2d( grid%ust, 't', config_flags,              &
                                   ids, ide, jds, jde,                 &
                                   ims, ime, jms, jme,                 &
                                   ips, ipe, jps, jpe,                 &
                                   grid%i_start(ij), grid%i_end(ij),   &
                                   grid%j_start(ij), grid%j_end(ij)   )
 
         ENDDO
         !$OMP END PARALLEL DO
BENCH_END(tke_diff_bc_tim)

BENCH_START(deform_div_tim)

         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )

         DO ij = 1 , grid%num_tiles

           CALL wrf_debug ( 200 , ' call cal_deform_and_div' )
           CALL cal_deform_and_div ( config_flags,grid%u_2,grid%v_2,grid%w_2,grid%div,  &
                                     grid%defor11,grid%defor22,grid%defor33,            &
                                     grid%defor12,grid%defor13,grid%defor23,            &
                                     nba_rij, n_nba_rij,                                & !JDM
                                     grid%u_base, grid%v_base,grid%msfux,grid%msfuy,    &
                                     grid%msfvx,grid%msfvy,grid%msftx,grid%msfty,       &
                                     grid%rdx, grid%rdy, grid%dn, grid%dnw, grid%rdz,   &
                                     grid%rdzw,grid%fnm,grid%fnp,grid%cf1,grid%cf2,     &
                                     grid%cf3,grid%zx,grid%zy,            &
                                     ids, ide, jds, jde, kds, kde,        &
                                     ims, ime, jms, jme, kms, kme,        &
                                     grid%i_start(ij), grid%i_end(ij),    &
                                     grid%j_start(ij), grid%j_end(ij),    &
                                     k_start    , k_end                  )
         ENDDO
         !$OMP END PARALLEL DO
BENCH_END(deform_div_tim)

! Updraft helicity between output times

#ifdef DM_PARALLEL
#     include "HALO_EM_HELICITY.inc"
#endif

       IF ( ( config_flags%nwp_diagnostics .eq. 1 ) .OR. &
            ( ( config_flags%afwa_diag_opt .eq. 1 ) .AND. ( config_flags%afwa_severe_opt .EQ. 1 ) ) ) THEN
BENCH_START(helicity_tim)

       !$OMP PARALLEL DO   &
       !$OMP PRIVATE ( ij )

       DO ij = 1 , grid%num_tiles

          CALL wrf_debug ( 200 , ' call cal_helicity' )
          CALL cal_helicity ( config_flags,grid%u_2,grid%v_2,grid%w_2,  &
                              grid%uh,                             &
                              grid%up_heli_max,                    &
                              grid%ph_2,grid%phb,                  &
                              grid%msfux,grid%msfuy,               &
                              grid%msfvx,grid%msfvy,               &
                              grid%ht,                             &
                              grid%rdx, grid%rdy, grid%dn, grid%dnw, grid%rdz, grid%rdzw,   &
                              grid%fnm,grid%fnp,grid%cf1,grid%cf2,grid%cf3,grid%zx,grid%zy, &
                              ids, ide, jds, jde, kds, kde,        &
                              ims, ime, jms, jme, kms, kme,        &
                              grid%i_start(ij), grid%i_end(ij),    &
                              grid%j_start(ij), grid%j_end(ij),    &
                              k_start    , k_end                  )
       ENDDO
       !$OMP END PARALLEL DO
BENCH_END(helicity_tim)
       ENDIF

#ifdef DM_PARALLEL
#     include "HALO_EM_TKE_D.inc"
#endif

! calculate tke, kmh, and kmv

BENCH_START(calc_tke_tim)
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles

!XZ
         IF( config_flags%diff_opt .eq. 2 .and. config_flags%km_opt .eq. 5 ) THEN
           CALL nonlocal_flux(config_flags,grid%nlflux,grid%gamu,grid%gamv,      &
                              grid%pblh,grid%kpbl,grid%dx,grid%dy,grid%dt,       &
                              grid%ust,grid%hfx,grid%qfx,grid%br,ep_1,ep_2,      & 
                              karman,grid%u_phy,grid%v_phy,th_phy,grid%rho,      & 
                              moist,num_moist,                                   &
                              grid%msftx,grid%msfty,grid%rdzw,                   &
                              grid%u10,grid%v10,grid%wspd,                       &
                              ids, ide, jds, jde, kds, kde,                      &
                              ims, ime, jms, jme, kms, kme,                      &
                              grid%i_start(ij), grid%i_end(ij),                  &
                              grid%j_start(ij), grid%j_end(ij),                  &
                              k_start, k_end  )
 
           CALL free_atmos_length(config_flags,grid%dx,grid%dy,grid%rdzw,        &
                                  grid%rdz,grid%tke_2,th_phy,grid%elmin,         &
                                  grid%hfx,grid%qfx,moist,num_moist,             &
                                  ids, ide, jds, jde, kds, kde,                  &
                                  ims, ime, jms, jme, kms, kme,                  &
                                  grid%i_start(ij),grid%i_end(ij),               &
                                  grid%j_start(ij), grid%j_end(ij),              &
                                  k_start, k_end  )
  
           CALL meso_length_scale(config_flags,grid%dx,grid%dy,grid%rdzw,        &
                                  grid%rdz,grid%tke_2,p8w,t8w,th_phy,            &
                                  grid%dlk,grid%pblh,grid%elmin,                 &
                                  grid%rmol,grid%rho,grid%hfx,grid%qfx,          &
                                  moist,num_moist,                               &
                                  ids, ide, jds, jde, kds, kde,                  &
                                  ims, ime, jms, jme, kms, kme,                  &
                                  grid%i_start(ij), grid%i_end(ij),              &
                                  grid%j_start(ij), grid%j_end(ij),              &
                                  k_start, k_end  ) 
         ENDIF
!!

           CALL wrf_debug ( 200 , ' call calculate_km_kh' )
           CALL calculate_km_kh( config_flags,grid%dt,grid%dampcoef,grid%zdamp,         &
                                 config_flags%damp_opt,                                 &
                                 grid%xkmh,grid%xkmv,grid%xkhh,grid%xkhv,grid%bn2,      &
                                 grid%khdif,grid%kvdif,grid%div,                        &
                                 grid%defor11,grid%defor22,grid%defor33,grid%defor12,   &
                                 grid%defor13,grid%defor23,                             &
                                 grid%tke_2,p8w,t8w,th_phy,                             &
                                 t_phy,p_phy,moist,grid%dn,grid%dnw,                    &
                                 grid%dx,grid%dy,grid%rdz,grid%rdzw,                    &
                                 config_flags%mix_isotropic,num_moist,                  &
                                 grid%cf1, grid%cf2, grid%cf3, grid%warm_rain,          &
                                 grid%mix_upper_bound,                                  &
                                 grid%msftx, grid%msfty,                                &
                                 grid%zx, grid%zy,                                      &
                                 grid%pblh, grid%dlk, grid%xkmv_meso,                   &  
                                 ids,ide, jds,jde, kds,kde,                             &
                                 ims,ime, jms,jme, kms,kme,                             &
                                 grid%i_start(ij), grid%i_end(ij),                      &
                                 grid%j_start(ij), grid%j_end(ij),                      &
                                 k_start    , k_end                          )
         ENDDO
       !$OMP END PARALLEL DO
BENCH_END(calc_tke_tim)

       ! EarthSciML: km_opt 4 (smag2d_km) K and its deformation inputs, before phy_bc
       IF ( esm_dump_want('smag_km') .AND. grid%num_tiles == 1 ) THEN
         CALL esm_dump_open('smag_km')
         CALL esm_dump_var('dx', grid%dx)
         CALL esm_dump_var('dy', grid%dy)
         CALL esm_dump_var('c_s', config_flags%c_s)
         CALL esm_dump_var('rdx', grid%rdx)
         CALL esm_dump_var('rdy', grid%rdy)
         CALL esm_dump_var('u_2', grid%u_2(ids:ide, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('v_2', grid%v_2(ids:ide-1, kds:kde-1, jds:jde))
         CALL esm_dump_var('w_2', grid%w_2(ids:ide-1, kds:kde, jds:jde-1))
         CALL esm_dump_var('ph_2', grid%ph_2(ids:ide-1, kds:kde, jds:jde-1))
         CALL esm_dump_var('phb', grid%phb(ids:ide-1, kds:kde, jds:jde-1))
         CALL esm_dump_var('msftx', grid%msftx(ids:ide-1, jds:jde-1))
         CALL esm_dump_var('msfty', grid%msfty(ids:ide-1, jds:jde-1))
         CALL esm_dump_var('msfux', grid%msfux(ids:ide, jds:jde-1))
         CALL esm_dump_var('msfuy', grid%msfuy(ids:ide, jds:jde-1))
         CALL esm_dump_var('msfvx', grid%msfvx(ids:ide-1, jds:jde))
         CALL esm_dump_var('msfvy', grid%msfvy(ids:ide-1, jds:jde))
         CALL esm_dump_var('rdnw', grid%rdnw(kds:kde-1))
         CALL esm_dump_var('rdn', grid%rdn(kds:kde))
         CALL esm_dump_var('fnm', grid%fnm(kds:kde))
         CALL esm_dump_var('fnp', grid%fnp(kds:kde))
         CALL esm_dump_var('cf1', grid%cf1)
         CALL esm_dump_var('cf2', grid%cf2)
         CALL esm_dump_var('cf3', grid%cf3)
         CALL esm_dump_var('cfn', grid%cfn)
         CALL esm_dump_var('cfn1', grid%cfn1)
         CALL esm_dump_var('xkmh', grid%xkmh(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('xkmv', grid%xkmv(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('xkhh', grid%xkhh(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor11', grid%defor11(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor22', grid%defor22(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor12', grid%defor12(ids:ide, kds:kde-1, jds:jde))
         CALL esm_dump_close()
       ENDIF


#ifdef DM_PARALLEL
#     include "HALO_EM_TKE_E.inc"
#endif

       ENDIF

#ifdef DM_PARALLEL
#      include "PERIOD_BDY_EM_PHY_BC.inc"
       IF ( config_flags%grid_fdda .eq. 1) THEN
#      include "PERIOD_BDY_EM_FDDA_BC.inc"
       ENDIF
#      include "PERIOD_BDY_EM_CHEM.inc"
#endif

BENCH_START(phy_bc_tim)
       !$OMP PARALLEL DO   &
       !$OMP PRIVATE ( ij )

       DO ij = 1 , grid%num_tiles

         CALL wrf_debug ( 200 , ' call phy_bc' )
         CALL phy_bc (config_flags,grid%div,grid%defor11,grid%defor22,grid%defor33,            &
                      grid%defor12,grid%defor13,grid%defor23,      &
                      grid%xkmh,grid%xkmv,grid%xkhh,grid%xkhv,     &
                      grid%tke_2,grid%rho,                         &
                      grid%rublten, grid%rvblten,                  &
                      grid%rucuten, grid%rvcuten,                  &
                      grid%rushten, grid%rvshten,                  &
                      grid%gamu, grid%gamv, grid%xkmv_meso,        &  ! XZ
                      ids, ide, jds, jde, kds, kde,                &
                      ims, ime, jms, jme, kms, kme,                &
                      ips, ipe, jps, jpe, kps, kpe,                &
                      grid%i_start(ij), grid%i_end(ij),            &
                      grid%j_start(ij), grid%j_end(ij),            &
                      k_start    , k_end                           )
       ENDDO
       !$OMP END PARALLEL DO
BENCH_END(phy_bc_tim)

       ! EarthSciML: the same K and deformation after phy_bc (what the diffusion reads)
       IF ( esm_dump_want('smag_bc') .AND. grid%num_tiles == 1 ) THEN
         CALL esm_dump_open('smag_bc')
         CALL esm_dump_var('xkmh', grid%xkmh(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('xkmv', grid%xkmv(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('xkhh', grid%xkhh(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor11', grid%defor11(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor22', grid%defor22(ids:ide-1, kds:kde-1, jds:jde-1))
         CALL esm_dump_var('defor12', grid%defor12(ids:ide, kds:kde-1, jds:jde))
         CALL esm_dump_close()
       ENDIF

       IF ( esm_tk .AND. esm_dump_want('tke3d_km') ) THEN
         CALL esm_dump_open('tke3d_km')
         CALL esm_dump_var('itimestep', grid%itimestep)
         CALL esm_dump_var('z', grid%z(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('rdz', grid%rdz(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('rdzw', grid%rdzw(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('zx', grid%zx(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('zy', grid%zy(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('div', grid%div(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor11', grid%defor11(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor22', grid%defor22(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor33', grid%defor33(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor12', grid%defor12(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor13', grid%defor13(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('defor23', grid%defor23(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('xkmh', grid%xkmh(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('xkmv', grid%xkmv(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('xkhh', grid%xkhh(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('xkhv', grid%xkhv(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('bn2', grid%bn2(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('tke_2', grid%tke_2(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_var('rho', grid%rho(ids:ide,kds:kde,jds:jde))
         CALL esm_dump_close()
       END IF

!JDM
IF ( ( config_flags%sfs_opt .GT. 0 ) .AND. ( config_flags%diff_opt .eq. 2 ) ) THEN

 CALL sfs_driver( grid, config_flags,     &
                  nba_mij, n_nba_mij,     & 
                  nba_rij, n_nba_rij      ) 

ENDIF

#ifdef DM_PARALLEL
!-----------------------------------------------------------------------
!
! MPP for some physics tendency, km, kh, deformation, and divergence
!
!                                                         * * * * * * *
!                                            * * * * *    * * * * * * *
!               *                     *      * * * * *    * * * * * * *
!             * + *      * + *        +      * * + * *    * * * + * * *
!               *                     *      * * * * *    * * * * * * *
!                                            * * * * *    * * * * * * *
!                                                         * * * * * * *
!
! (for PBL)
! rublten                  x
! rvblten                             x
!
! (for Cumulus)
! rucuten                  x
! rvcuten                             x
!
! (for Shallow Cumulus)
! rushten                  x
! rvshten                             x
!
! (for FDDA)
! rundgdten     x
! rvndgdten     x
!
! (for TKE3)
! tke_2                                          x               
! (for TKE5)
! tke_2                                                         x
!
! (for diff_opt >= 1)
! defor11                  x
! defor22                             x
! defor12       x
! defor13                  x
! defor23                             x
! div           x
! xkmv          x
! xkmh          x
! xkhv          x
! xkhh          x
! tke           x
!
!-----------------------------------------------------------------------
       IF ( config_flags%bl_pbl_physics .ge. 1 ) THEN
#      include "HALO_EM_PHYS_PBL.inc"
       ENDIF
       IF ( config_flags%shcu_physics .gt. 1 ) THEN
#      include "HALO_EM_PHYS_SHCU.inc"
       ENDIF
       IF ( config_flags%cu_physics == SASSCHEME      .or.   &
            config_flags%cu_physics == TIEDTKESCHEME  .or.   &
            config_flags%cu_physics == NTIEDTKESCHEME .or.   &
            config_flags%cu_physics == MSKFSCHEME     .or.   &
            config_flags%cu_physics == CAMZMSCHEME    .or.   &
            config_flags%cu_physics == SCALESASSCHEME .or.   &
            config_flags%cu_physics == NSASSCHEME     .or.   &
            config_flags%cu_physics == KSASSCHEME ) THEN
#      include "HALO_EM_PHYS_CU.inc"
       ENDIF
       IF ( config_flags%grid_fdda .ge. 1) THEN
#      include "HALO_EM_FDDA.inc"
       ENDIF
       IF ( config_flags%diff_opt .ge. 1 ) THEN
#      include "HALO_EM_PHYS_DIFFUSION.inc"
       ENDIF

       IF      ( config_flags%h_sca_adv_order <= 4 ) THEN
#       include "HALO_EM_TKE_3.inc"
       ELSE IF ( config_flags%h_sca_adv_order <= 6 ) THEN
#       include "HALO_EM_TKE_5.inc"
       ELSE
         WRITE(wrf_err_message,*)'solve_em: invalid h_sca_adv_order = ',config_flags%h_sca_adv_order
         CALL wrf_error_fatal(TRIM(wrf_err_message))
       ENDIF
#endif

BENCH_START(update_phy_ten_tim)
       !$OMP PARALLEL DO   &
       !$OMP PRIVATE ( ij )

       DO ij = 1 , grid%num_tiles

         CALL wrf_debug ( 200 , ' call update_phy_ten' )
#if ( WRF_DFI_RADAR == 1 )
         if (config_flags%cu_physics .gt. 0) then
           i_start = grid%i_start(ij)
           i_end   = min( grid%i_end(ij),ide-1 )
           j_start = grid%j_start(ij)
           j_end   = min( grid%j_end(ij),jde-1 )
           if (grid%dfi_stage == DFI_FWD ) &
                 CALL wrf_debug ( 200 , ' Zero out cu_physics' )
           DO j = j_start, j_end
           DO k = k_start, min( k_end,kde-1 ) - 1
           DO i = i_start, i_end
             if (grid%dfi_stage ==DFI_FWD  &
             .and. grid%dfi_tten_rad(i,k,j) >= 1.0e-7 .and.  &
                   grid%dfi_tten_rad(i,k,j) <= 10.) then
! zero out cu-param temp tendency
                grid%rthcuten(i,k,j) = 0.0
             endif
           ENDDO
           ENDDO
           ENDDO
         ENDIF
#endif
         CALL update_phy_ten(ph_tendf,t_tendf, ru_tendf, rv_tendf,moist_tend ,&
                           scalar_tend, mu_tendf,                           &
                           grid%rthraten,grid%rthblten,grid%rthcuten,grid%rthshten, &
                           grid%rublten,grid%rucuten,grid%rushten,          &
                           grid%rvblten,grid%rvcuten,grid%rvshten,          &
                           grid%rqvblten,grid%rqcblten,grid%rqiblten,       &
                           grid%rqniblten,                                  & !CAMUWPBL scheme
                           grid%rqvcuten,grid%rqccuten,grid%rqrcuten,       &
                           grid%rqicuten,grid%rqscuten,                     &
                           grid%rqcncuten,grid%rqincuten,                   & !BSINGH - Added two CU tends
                           grid%rqvshten,grid%rqcshten,grid%rqrshten,       &
                           grid%rqishten,grid%rqsshten,grid%rqgshten,       &
                           grid%rqcnshten,grid%rqinshten,                   &!BSINGH - Added two SHCU tends
                           grid%RUNDGDTEN,                                  &
                           grid%RVNDGDTEN,grid%RTHNDGDTEN,grid%RPHNDGDTEN,  &
                           grid%RQVNDGDTEN,grid%RMUNDGDTEN,                 &
                           grid%rthfrten,grid%rqvfrten,                     &  ! fire
                           grid%ruiauten,grid%rviauten,grid%rthiauten,      &
                           grid%rqviauten,grid%rqciauten,grid%rqriauten,    &
                           grid%rqiiauten,grid%rqsiauten,grid%rqgiauten,    &
                           grid%rphiauten,grid%rmuiauten,                   &
                           num_moist,num_scalar,config_flags,rk_step,       &
                           grid%adv_moist_cond,                             &
                           ids, ide, jds, jde, kds, kde,                    &
                           ims, ime, jms, jme, kms, kme,                    &
                           grid%i_start(ij), grid%i_end(ij),                &
                           grid%j_start(ij), grid%j_end(ij),                &
                           k_start, k_end                               )

       END DO
       !$OMP END PARALLEL DO
BENCH_END(update_phy_ten_tim)

      IF (grid%skebs_on==1) then
          !$OMP PARALLEL DO   &
          !$OMP PRIVATE ( ij )
          DO ij = 1 , grid%num_tiles
               CALL wrf_debug ( 200 , ' call update_stoch_ten' )
                CALL update_stoch_ten(ru_tendf, rv_tendf, t_tendf,&
                               grid%ru_tendf_stoch,                          &
                               grid%rv_tendf_stoch,                          &
                               grid%rt_tendf_stoch,                          &
                               grid%mu_2, grid%mub, grid%c1h, grid%c2h,      &
                               ids, ide, jds, jde, kds, kde,                 &
                               ims, ime, jms, jme, kms, kme,                 &
                               grid%i_start(ij), grid%i_end(ij),             &
                               grid%j_start(ij), grid%j_end(ij),             &
                               k_start, k_end,                               &
                               grid%num_stoch_levels,grid%num_stoch_levels   )

           ENDDO
           !$OMP END PARALLEL DO
      ENDIF !skebs_on

      IF (grid%sppt_on==1) then
          !$OMP PARALLEL DO   &
          !$OMP PRIVATE ( ij )
          DO ij = 1 , grid%num_tiles
                 call perturb_physics_tend(grid%gridpt_stddev_sppt,          &
                        grid%stddev_cutoff_sppt,grid%rstoch,                 &
                        ru_tendf,rv_tendf,t_tendf,                           &
                        moist_tend(ims,kms,jms,p_qv),                        &
                        ids, ide, jds, jde, kds, kde,                        &
                        ims, ime, jms, jme, kms, kme,                        &
                        grid%i_start(ij), grid%i_end(ij),                    &
                        grid%j_start(ij), grid%j_end(ij),                    &
                        k_start, k_end,                                      &
                        grid%num_stoch_levels,grid%num_stoch_levels          )
           ENDDO
          !$OMP END PARALLEL DO
  ENDIF

#ifdef PLANET
       ! do rayleigh (and zonal-average newtonian) damping during
       ! first iteration of RK loop only

=============================================================
INTENTIONALLY PLACED HERE TO BREAK COMPILE
1. The DAMPTOP routine needs to have 1d column arrays c1 and c2
to correctly use the column pressures mut, muu, and muv.
2. The DAMPTOP routine needs to have the grid%t_2 evaluated
to see if perturbation of moist potential temperature is OK.
=============================================================

       IF ( (config_flags%damp_opt == 101) .OR. &
            (config_flags%damp_opt == 103)      ) THEN
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles
           CALL damptop( grid%u_2, grid%v_2, grid%t_2, &
                         grid%mut, grid%muu, grid%muv, &
                         pi_phy,                                &
                         t_tendf, ru_tendf, rv_tendf, P2SI,     &
                         ids, ide, jds, jde, kds, kde,          &
                         ims, ime, jms, jme, kms, kme,          &
                         grid%i_start(ij), grid%i_end(ij),      &
                         grid%j_start(ij), grid%j_end(ij),      &
                         k_start, k_end                         )
         END DO
         !$OMP END PARALLEL DO
       END IF
#endif

       IF( config_flags%diff_opt .eq. 2 .and. ( config_flags%km_opt .eq. 2 .or. &
           config_flags%km_opt .eq. 5 ) ) THEN  ! XZ

       IF ( esm_tk .AND. esm_dump_want('tke3d_rhs') .AND. config_flags%diff_opt .eq. 2 .AND. config_flags%km_opt .eq. 2 ) THEN
         CALL esm_dump_open('tke3d_rhs')
         CALL esm_dump_var('itimestep', grid%itimestep)
         CALL esm_dump_var('tke_tend_in', tke_tend(ids:ide-1,kds:kde-1,jds:jde-1))
         esm_tke_terms = .true.
       END IF
BENCH_START(tke_rhs_tim)
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles

           CALL tke_rhs  ( tke_tend,grid%bn2,                           &
                         config_flags,grid%defor11,grid%defor22,      &
                         grid%defor33,                                &
                         grid%defor12,grid%defor13,grid%defor23,      &
                         grid%u_2,grid%v_2,grid%w_2,grid%div,         &
                         grid%tke_2,grid%mut,grid%c1h,grid%c2h,       &
                         th_phy,p_phy,p8w,t8w,grid%z,grid%fnm,        & 
                         grid%fnp,grid%cf1,grid%cf2,grid%cf3,         &     
                         grid%msftx,grid%msfty,grid%xkmh,             &
                         grid%xkmv,grid%xkhv,grid%rdx,grid%rdy,       &
                         grid%dx,grid%dy,grid%dt,grid%zx,grid%zy,     &
                         grid%rdz,grid%rdzw,grid%dn,                  &
                         grid%dnw,config_flags%mix_isotropic,         &
                         grid%hfx, grid%qfx, moist(ims,kms,jms,P_QV), &
                         grid%ustm, grid%rho,                         &
                         grid%l_diss, grid%nlflux,                    & !XZ
                         grid%pblh, grid%dlk,                         & !XZ 
                         ids, ide, jds, jde, kds, kde,                &
                         ims, ime, jms, jme, kms, kme,                &
                         grid%i_start(ij), grid%i_end(ij),            &
                         grid%j_start(ij), grid%j_end(ij),            &
                         k_start    , k_end                           )

         ENDDO
         !$OMP END PARALLEL DO
BENCH_END(tke_rhs_tim)
       IF ( esm_tke_terms ) THEN
         esm_tke_terms = .false.
         CALL esm_dump_var('tke_tend_out', tke_tend(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_var('l_diss', grid%l_diss(ids:ide-1,kds:kde-1,jds:jde-1))
         CALL esm_dump_close()
       END IF

       ENDIF

       IF ( grid%obs_nudge_opt .EQ. 1 .AND. grid%xtime <= grid%fdda_end ) THEN
# ifdef DM_PARALLEL
#       include "HALO_OBS_NUDGE.inc"
#endif
!***********************************************************************
! This section for obs nudging
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )

         DO ij = 1 , grid%num_tiles

           CALL fddaobs_driver (grid%grid_id, model_config_rec%grid_id, &
                   model_config_rec%parent_id, config_flags%restart,    &
                   config_flags,                                        &
                   grid%obs_nudge_opt,                                  &
                   grid%obs_ipf_errob,                                  &
                   grid%obs_ipf_nudob,                                  &
                   grid%fdda_start,                                     &
                   grid%fdda_end,                                       &
                   grid%obs_nudge_wind,                                 &
                   grid%obs_nudge_temp,                                 &
                   grid%obs_nudge_mois,                                 &
                   grid%obs_nudge_pstr,                                 &
                   grid%obs_coef_wind,                                  &
                   grid%obs_coef_temp,                                  &
                   grid%obs_coef_mois,                                  &
                   grid%obs_coef_pstr,                                  &             
                   grid%obs_rinxy,                                      &
                   grid%obs_rinsig,                                     &
                   grid%obs_npfi,                                       &
                   grid%obs_ionf,                                       &
                   grid%obs_prt_max,                                    &
                   grid%obs_prt_freq,                                   &
                   grid%obs_idynin,                                     &
                   grid%obs_dtramp,                                     &
                   grid%parent_grid_ratio,                              &
                   grid%max_dom, grid%itimestep,                        &
                   grid%xtime,                                          &
                   grid%dt, grid%gmt, grid%julday, grid%fdob,           &
                   grid%max_obs,                                        &
                   model_config_rec%nobs_ndg_vars,                      &
                   model_config_rec%nobs_err_flds,                      &
                   grid%fdob%nstat, grid%fdob%varobs, grid%fdob%errf,   &
                   grid%dx, grid%KPBL,grid%HT,                          &
                   grid%mut, grid%muu, grid%muv, grid%c1h, grid%c2h,    &
                   grid%msftx, grid%msfty, grid%msfux, grid%msfuy, grid%msfvx, grid%msfvy, &
                   p_phy, t_tendf, t0,                                  &
                   grid%u_2, grid%v_2, grid%th_phy_m_t0,                &
                   moist(ims,kms,jms,P_QV),                             &
                   grid%pb, grid%p_top, grid%p, grid%phb, grid%ph_2,    &
                   grid%uratx, grid%vratx, grid%tratx,                  &
                   ru_tendf, rv_tendf,                                  &
                   moist_tend(ims,kms,jms,P_QV), grid%obs_savwt,        &
                   grid%regime, grid%pblh, grid%z_at_w, grid%z,         &
                   ids,ide, jds,jde, kds,kde,                           &
                   ims,ime, jms,jme, kms,kme,                           &
                   grid%i_start(ij), min(grid%i_end(ij),ide-1),         &
                   grid%j_start(ij), min(grid%j_end(ij),jde-1),         &
                   k_start    , min(k_end,kde-1)                     )
 
         ENDDO
         !$OMP END PARALLEL DO
       ENDIF  ! obs_nudge_opt .eq. 1

       ! EarthSciML instrumentation: inputs and output of conv_t_tendf_to_moist for one column
       esm_thm = .false.
       IF ( config_flags%use_theta_m .EQ. 1 ) esm_thm = esm_dump_want('theta_m_conv')
       IF ( esm_thm ) THEN
         esm_i = esm_dump_col(grid%i_start(1)); esm_j = grid%j_start(1); esm_kc = kde-1
         CALL esm_dump_open('theta_m_conv')
         CALL esm_dump_var('i', esm_i); CALL esm_dump_var('j', esm_j); CALL esm_dump_var('kc', esm_kc)
         CALL esm_dump_var('k_start', k_start); CALL esm_dump_var('k_end', k_end)
         CALL esm_dump_var('itimestep', grid%itimestep); CALL esm_dump_var('xtime', grid%xtime); CALL esm_dump_var('dt', grid%dt)
         CALL esm_dump_var('r_v', R_v); CALL esm_dump_var('r_d', R_d); CALL esm_dump_var('t0', T0); CALL esm_dump_var('rvovrd', rvovrd)
         CALL esm_dump_var('mut', grid%mut(esm_i,esm_j)); CALL esm_dump_var('c1h', grid%c1h(1:esm_kc)); CALL esm_dump_var('c2h', grid%c2h(1:esm_kc))
         CALL esm_dump_var('t_1', grid%t_1(esm_i,1:esm_kc,esm_j)); CALL esm_dump_var('t_2', grid%t_2(esm_i,1:esm_kc,esm_j))
         CALL esm_dump_var('qv_old', moist_old(esm_i,1:esm_kc,esm_j,P_qv)); CALL esm_dump_var('qv', moist(esm_i,1:esm_kc,esm_j,P_qv))
         CALL esm_dump_var('qv_tend', moist_tend(esm_i,1:esm_kc,esm_j,P_qv))
         CALL esm_dump_var('t_tendf_in', t_tendf(esm_i,1:esm_kc,esm_j))
       END IF
       IF ( config_flags%use_theta_m .EQ. 1 ) THEN
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles
           CALL conv_t_tendf_to_moist ( grid%t_1 , moist_old(ims,kms,jms,P_qv) ,  &
                                        t_tendf  , moist_tend(ims,kms,jms,P_qv) , &
                                        ids, ide, jds, jde, kds, kde ,            &
                                        ims, ime, jms, jme, kms, kme ,            &
                                        grid%i_start(ij), grid%i_end(ij),         &
                                        grid%j_start(ij), grid%j_end(ij),         &
                                        k_start    , k_end                        )
         END DO 
         !$OMP END PARALLEL DO
       END IF ! use moist theta
       IF ( esm_thm ) THEN
         CALL esm_dump_var('t_tendf_out', t_tendf(esm_i,1:esm_kc,esm_j))
         CALL esm_dump_close()
       END IF
      ! EarthSciML: full-domain physics tendencies as the dynamics receives them (after calculate_phy_tend,
      ! update_phy_ten and conv_t_tendf_to_moist): coupled *blten / rthraten and the ru/rv/t/moist tendf arrays
      IF (esm_dump_want('phys3d_out') .AND. grid%num_tiles == 1 .AND. grid%i_start(1) == ids .AND. grid%j_start(1) == jds) THEN
        esm_ie = ide-1; esm_je = jde-1; esm_ke = kde-1
        CALL esm_dump_open('phys3d_out')
        CALL esm_dump_var('itimestep', grid%itimestep); CALL esm_dump_var('dt', grid%dt)
        CALL esm_dump_var('use_theta_m', config_flags%use_theta_m); CALL esm_dump_var('rvovrd', rvovrd)
        CALL esm_dump_var('mut', grid%mut(ids:esm_ie,jds:esm_je))
        CALL esm_dump_var('c1h', grid%c1h(kds:esm_ke)); CALL esm_dump_var('c2h', grid%c2h(kds:esm_ke))
        CALL esm_dump_var('t_1', grid%t_1(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('qv_old', moist_old(ids:esm_ie,kds:esm_ke,jds:esm_je,P_qv))
        CALL esm_dump_var('rublten', grid%rublten(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('rvblten', grid%rvblten(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('rthblten', grid%rthblten(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('rqvblten', grid%rqvblten(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('rthraten', grid%rthraten(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('ru_tendf', ru_tendf(ids:ide,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('rv_tendf', rv_tendf(ids:esm_ie,kds:esm_ke,jds:jde))
        CALL esm_dump_var('rw_tendf', rw_tendf(ids:esm_ie,kds:kde,jds:esm_je))
        CALL esm_dump_var('t_tendf', t_tendf(ids:esm_ie,kds:esm_ke,jds:esm_je))
        CALL esm_dump_var('ph_tendf', ph_tendf(ids:esm_ie,kds:kde,jds:esm_je))
        CALL esm_dump_var('qv_tend', moist_tend(ids:esm_ie,kds:esm_ke,jds:esm_je,P_qv))
        IF (P_QC >= PARAM_FIRST_SCALAR) CALL esm_dump_var('qc_tend', moist_tend(ids:esm_ie,kds:esm_ke,jds:esm_je,P_QC))
        IF (P_QI >= PARAM_FIRST_SCALAR) CALL esm_dump_var('qi_tend', moist_tend(ids:esm_ie,kds:esm_ke,jds:esm_je,P_QI))
        CALL esm_dump_close()
      END IF

! calculate vertical diffusion first and then horizontal
! (keep this order)

       IF(config_flags%diff_opt .eq. 2) THEN
         esm_tk = esm_tk .AND. esm_dump_want('tke3d_diff')
         IF ( esm_tk ) THEN
           CALL esm_dump_open('tke3d_diff')
         CALL esm_dump_var('itimestep', grid%itimestep)
           ALLOCATE( esm_ru(ids:ide,kds:kde-1,jds:jde-1), esm_rv(ids:ide-1,kds:kde-1,jds:jde), esm_rw(ids:ide-1,kds:kde,jds:jde-1), esm_rt(ids:ide-1,kds:kde-1,jds:jde-1), esm_rk(ids:ide-1,kds:kde-1,jds:jde-1), esm_rq(ids:ide-1,kds:kde-1,jds:jde-1,num_moist) )
           esm_ru = ru_tendf(ids:ide,kds:kde-1,jds:jde-1); esm_rv = rv_tendf(ids:ide-1,kds:kde-1,jds:jde); esm_rw = rw_tendf(ids:ide-1,kds:kde,jds:jde-1)
           esm_rt = t_tendf(ids:ide-1,kds:kde-1,jds:jde-1); esm_rk = tke_tend(ids:ide-1,kds:kde-1,jds:jde-1); esm_rq = moist_tend(ids:ide-1,kds:kde-1,jds:jde-1,:)
         END IF

         IF (config_flags%bl_pbl_physics .eq. 0) THEN

!XZ    implicit solver for vertical diffusion tendency
         IF( config_flags%km_opt .eq. 5 ) THEN
              !$OMP PARALLEL DO   &
              !$OMP PRIVATE ( ij )
              DO ij = 1 , grid%num_tiles
              CALL vertical_diffusion_implicit(ru_tendf, rv_tendf, rw_tendf,                              &
                                               t_tendf, tke_tend,                                         &
                                               moist_tend, num_moist,                                     &
                                               chem_tend, num_chem,                                       &
                                               scalar_tend, num_scalar,                                   &
                                               tracer_tend, num_tracer,                                   &
                                               grid%u_2, grid%v_2,grid%w_2,grid%dt,                       &
                                               grid%t_2,grid%u_base,grid%v_base,grid%t_base,grid%qv_base, &
                                               grid%mut,grid%tke_2,th_phy,config_flags,                   &
                                               moist, chem, scalar, tracer,                               &
                                               grid%xkmv, grid%xkhv, grid%xkmh, config_flags%km_opt,      &
                                               grid%fnm, grid%fnp, grid%dn, grid%dnw, grid%rdz, grid%rdzw,&
                                               grid%hfx, grid%qfx, grid%ustm, grid%rho,                   &
                                               grid%nlflux, grid%gamu, grid%gamv,                         & 
                                               grid%xkmv_meso, grid%l_diss,                               &
                                               grid%c1h, grid%c2h, grid%c1f, grid%c2f,                    &
                                               ids, ide, jds, jde, kds, kde,                              &
                                               ims, ime, jms, jme, kms, kme,                              &
                                               grid%i_start(ij), grid%i_end(ij),                          &
                                               grid%j_start(ij), grid%j_end(ij),                          &
                                               k_start, k_end      )
              ENDDO
              !$OMP END PARALLEL DO

         ELSE  ! original explicit 

BENCH_START(vert_diff_tim)
           !$OMP PARALLEL DO   &
           !$OMP PRIVATE ( ij )
           DO ij = 1 , grid%num_tiles

             CALL wrf_debug ( 200 , ' call vertical_diffusion_2 ' )
             CALL vertical_diffusion_2( ru_tendf, rv_tendf, rw_tendf,            &
                                      t_tendf, tke_tend,                         &
                                      moist_tend, num_moist,                      &
                                      chem_tend, num_chem,                       &
                                      scalar_tend, num_scalar,                     &
                                      tracer_tend, num_tracer,                     &
                                      grid%u_2, grid%v_2,                                  &
                                      grid%t_2,grid%u_base,grid%v_base,grid%t_base,grid%qv_base,          &
                                      grid%tke_2, th_phy, config_flags,              &
                                      grid%defor13,grid%defor23,grid%defor33,                   &
                                      nba_mij, num_nba_mij,          & !JDM
                                      grid%div, moist, chem, scalar,tracer,         &
                                      grid%xkmv, grid%xkhv, grid%xkmh, config_flags%km_opt,       & ! xkmh added Oct2013
                                      grid%fnm, grid%fnp, grid%dn, grid%dnw, grid%rdz, grid%rdzw, &
                                      grid%hfx, grid%qfx, grid%ustm, grid%rho,   &
                                      ids, ide, jds, jde, kds, kde,              &
                                      ims, ime, jms, jme, kms, kme,              &
                                      grid%i_start(ij), grid%i_end(ij),          &
                                      grid%j_start(ij), grid%j_end(ij),          &
                                      k_start, k_end                             )

           ENDDO
           !$OMP END PARALLEL DO
BENCH_END(vert_diff_tim)

         ENDIF
        ENDIF
!
         IF ( esm_tk ) THEN
         CALL esm_dump_var('v_ru', ru_tendf(ids:ide,kds:kde-1,jds:jde-1) - esm_ru)
         CALL esm_dump_var('v_rv', rv_tendf(ids:ide-1,kds:kde-1,jds:jde) - esm_rv)
         CALL esm_dump_var('v_rw', rw_tendf(ids:ide-1,kds:kde,jds:jde-1) - esm_rw)
         CALL esm_dump_var('v_t', t_tendf(ids:ide-1,kds:kde-1,jds:jde-1) - esm_rt)
         CALL esm_dump_var('v_tke', tke_tend(ids:ide-1,kds:kde-1,jds:jde-1) - esm_rk)
         DO esm_im = 1, num_moist
           WRITE(esm_nm,'(A,I0)') 'v_moist_', esm_im
           CALL esm_dump_var(TRIM(esm_nm), moist_tend(ids:ide-1,kds:kde-1,jds:jde-1,esm_im) - esm_rq(:,:,:,esm_im))
         END DO
           esm_ru = ru_tendf(ids:ide,kds:kde-1,jds:jde-1); esm_rv = rv_tendf(ids:ide-1,kds:kde-1,jds:jde); esm_rw = rw_tendf(ids:ide-1,kds:kde,jds:jde-1)
           esm_rt = t_tendf(ids:ide-1,kds:kde-1,jds:jde-1); esm_rk = tke_tend(ids:ide-1,kds:kde-1,jds:jde-1); esm_rq = moist_tend(ids:ide-1,kds:kde-1,jds:jde-1,:)
         END IF
BENCH_START(hor_diff_tim)
         !$OMP PARALLEL DO   &
         !$OMP PRIVATE ( ij )
         DO ij = 1 , grid%num_tiles

           CALL wrf_debug ( 200 , ' call horizontal_diffusion_2' )
           CALL horizontal_diffusion_2( t_tendf, ru_tendf, rv_tendf, rw_tendf, &
                                      tke_tend,                              &
                                      moist_tend, num_moist,                  &
                                      chem_tend, num_chem,                   &
                                      scalar_tend, num_scalar,                 &
                                      tracer_tend, num_tracer,                 &
                                      grid%t_2, th_phy,                           &
                                      grid%tke_2, config_flags,              &
                                      grid%defor11, grid%defor22, grid%defor12,             &
                                      grid%defor13, grid%defor23,   &
                                      nba_mij, num_nba_mij,         & !JDM
                                      grid%div,                     &
                                      moist, chem, scalar,tracer,               &
                                      grid%msfux,grid%msfuy, grid%msfvx,grid%msfvy, grid%msftx,  &
                                      grid%msfty, grid%xkmh, grid%xkmv, grid%xkhh, config_flags%km_opt,     &
                                      grid%rdx, grid%rdy, grid%rdz, grid%rdzw,                   &
                                      grid%fnm, grid%fnp, grid%cf1, grid%cf2, grid%cf3,          &
                                      grid%zx, grid%zy, grid%dn, grid%dnw, grid%rho,             &
                                      ids, ide, jds, jde, kds, kde,          &
                                      ims, ime, jms, jme, kms, kme,          &
                                      grid%i_start(ij), grid%i_end(ij),      &
                                      grid%j_start(ij), grid%j_end(ij),      &
                                      k_start    , k_end                    )
         ENDDO
         !$OMP END PARALLEL DO
BENCH_END(hor_diff_tim)
         IF ( esm_tk ) THEN
         CALL esm_dump_var('h_ru', ru_tendf(ids:ide,kds:kde-1,jds:jde-1) - esm_ru)
         CALL esm_dump_var('h_rv', rv_tendf(ids:ide-1,kds:kde-1,jds:jde) - esm_rv)
         CALL esm_dump_var('h_rw', rw_tendf(ids:ide-1,kds:kde,jds:jde-1) - esm_rw)
         CALL esm_dump_var('h_t', t_tendf(ids:ide-1,kds:kde-1,jds:jde-1) - esm_rt)
         CALL esm_dump_var('h_tke', tke_tend(ids:ide-1,kds:kde-1,jds:jde-1) - esm_rk)
         DO esm_im = 1, num_moist
           WRITE(esm_nm,'(A,I0)') 'h_moist_', esm_im
           CALL esm_dump_var(TRIM(esm_nm), moist_tend(ids:ide-1,kds:kde-1,jds:jde-1,esm_im) - esm_rq(:,:,:,esm_im))
         END DO
           CALL esm_dump_close()
           DEALLOCATE( esm_ru, esm_rv, esm_rw, esm_rt, esm_rk, esm_rq )
         END IF
       ENDIF

! 
!***********************************************************************

  END SUBROUTINE first_rk_step_part2

END MODULE module_first_rk_step_part2

