! Copyright (c) 2026, The Neko Authors
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
!   * Redistributions of source code must retain the above copyright
!     notice, this list of conditions and the following disclaimer.
!
!   * Redistributions in binary form must reproduce the above
!     copyright notice, this list of conditions and the following
!     disclaimer in the documentation and/or other materials provided
!     with the distribution.
!
!   * Neither the name of the authors nor the names of its
!     contributors may be used to endorse or promote products derived
!     from this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
! POSSIBILITY OF SUCH DAMAGE.
!
!> Defines overset interface vector boundary conditions
module overset_interface_vector
  use comm, only : NEKO_GLOBAL_COMM
  use neko_config, only : NEKO_BCKND_DEVICE
  use registry, only : neko_registry
  use num_types, only : rp
  use coefs, only : coef_t
  use dirichlet, only : dirichlet_t
  use global_interpolation, only : global_interpolation_t, &
       global_interpolation_settings_t
  use mask, only : mask_t
  use dofmap, only : dofmap_t
  use bc, only : bc_t, BC_DIRICHLET
  use bc_list, only : bc_list_t
  use utils, only : split_string
  use field, only : field_t
  use field_series, only : field_series_t
  use field_list, only : field_list_t
  use math, only : masked_copy_0, copy
  use device_math, only : device_masked_copy_0, device_copy
  use dofmap, only : dofmap_t
  use vector, only : vector_t
  use vector_list, only : vector_list_t
  use vector_series, only : vector_series_t
  use vector_math, only : vector_masked_gather_copy, &
       vector_masked_scatter_copy, vector_add2s2, &
       vector_cmult, vector_cmult2, vector_glsc2
  use device, only : DEVICE_TO_HOST, HOST_TO_DEVICE
  use vector_math, only : vector_copy
  use field_dirichlet, only : field_dirichlet_t, field_dirichlet_update
  use overset_interface, only : morph_overset_interface
  use utils, only : neko_error, nonlinear_index, linear_index
  use stack, only : stack_i4_t
  use json_module, only : json_file
  use json_utils, only : json_get_or_default, json_get_or_lookup
  use field_list, only : field_list_t
  use boundary_data, only : boundary_data_t
  use gs_ops, only : GS_OP_ADD
  use math, only : masked_gather_copy
  use iextm_time_scheme, only : iextm_time_scheme_t
  use, intrinsic :: iso_c_binding, only : c_ptr, c_size_t
  use profiler, only : profiler_start_region, profiler_end_region
  use time_state, only : time_state_t
  use mpi_f08, only : MPI_Allreduce, MPI_INTEGER, MPI_SUM
  use scratch_registry, only : neko_scratch_registry
  use logger, only : neko_log, LOG_SIZE


  implicit none
  private

  !> Extension of the user defined dirichlet condition `overset_interface`
  ! for the application on a vector field.
  type, public, extends(bc_t) :: overset_interface_vector_t
     ! The bc for the first compoent.
     type(field_dirichlet_t) :: bc_u
     ! The bc for the second compoent.
     type(field_dirichlet_t) :: bc_v
     ! The bc for the third compoent.
     type(field_dirichlet_t) :: bc_w
     !> A field list to store the bcs for passing to various subroutines.
     type(field_list_t) :: field_list
     !> Interpolator
     type(global_interpolation_t) :: interface_interpolator
     !> Mask for the overset interface points.
     type(mask_t) :: interface_dof_mask
     type(mask_t) :: domain_element_mask
     !> Vectors holding the dof coordinates for cases where mesh moves
     type(vector_t) :: x_dof, y_dof, z_dof
     type(vector_t) :: x_interface_dof, y_interface_dof, z_interface_dof
     type(vector_t) :: u_interface, v_interface, w_interface
     type(vector_series_t) :: u_interface_lag, v_interface_lag, w_interface_lag
     integer :: iextm_order = 1
     !> Under-relaxation factor for updated interface values.
     real(kind=rp) :: relaxation = 1.0_rp
     integer :: last_tstep = -1
     type(vector_list_t) :: interface_dof, interface_field
     !> Interpolation settings.
     type(global_interpolation_settings_t) :: interpolation_settings
     integer :: n_int_tot = 0
     logical :: find_interface = .false.
     logical :: setup = .false.
     logical :: log = .false.
     !> Skip donor interpolation on the first update after restoring history.
     logical :: restart_pending = .false.

     !> Whether the net flux through the interface is corrected to a target.
     logical :: flux_correction = .false.
     !> Whether to log the flux correction at every update.
     logical :: flux_correction_log = .false.
     !> Target net flux leaving the subdomain through the interface, used
     !! when no inflow zones are given.
     real(kind=rp) :: flux_target = 0.0_rp
     !> Sum of `d . w` over the interface (the area of a flat interface).
     real(kind=rp) :: flux_area = 0.0_rp
     !> Labelled zones whose flux the interface balances (optional).
     integer, allocatable :: flux_inflow_zones(:)
     !> Boundary data of the inflow zones, normals out of the fluid.
     type(boundary_data_t) :: flux_inflow_bd
     !> Flux weights `w = n * area` at the interface dofs.
     type(vector_t) :: flux_wx, flux_wy, flux_wz
     !> Unit correction direction `d` at the interface dofs.
     type(vector_t) :: flux_dx, flux_dy, flux_dz

     !> Function pointer to the user routine performing the update of the values
     !! of the boundary fields.
     procedure(morph_overset_interface), nopass, pointer :: &
          morph_interface => null()

   contains
     !> Constructor.
     procedure, pass(this) :: init => overset_interface_vector_init
     !> Constructor from components.
     procedure, pass(this) :: init_from_components => &
          overset_interface_vector_init_from_components
     !> Destructor.
     procedure, pass(this) :: free => overset_interface_vector_free
     !> Finalize.
     procedure, pass(this) :: finalize => overset_interface_vector_finalize
     !> Apply scalar by performing a masked copy.
     procedure, pass(this) :: apply_scalar => &
          overset_interface_vector_apply_scalar
     !> (No-op) Apply vector.
     procedure, pass(this) :: apply_vector => &
          overset_interface_vector_apply_vector
     !> (No-op) Apply vector (device).
     procedure, pass(this) :: apply_vector_dev => &
          overset_interface_vector_apply_vector_dev
     !> Apply scalar (device).
     procedure, pass(this) :: apply_scalar_dev => &
          overset_interface_vector_apply_scalar_dev
     procedure, pass(this) :: update => overset_interface_update
     !> Restore interface history from checkpointed solution fields.
     procedure, pass(this) :: restart_vector => &
          overset_interface_vector_restart

     !> Build the masks for the overset interface.
     procedure, pass(this), private :: build_masks_ => build_masks_
     !> Gather the dofs at the interface.
     procedure, pass(this), private :: gather_interface_dofs_ => &
          gather_interface_dofs_
     !> Set up the interpolator.
     procedure, pass(this), private :: setup_interpolator_ => &
          setup_interpolator_
     !> Log interface interpolation error diagnostics.
     procedure, pass(this), private :: log_interface_error_ => &
          log_interface_error_
     !> Under-relax the new interface values with the previously applied ones.
     procedure, pass(this), private :: relax_interface_values_ => &
          relax_interface_values_
     !> Read the `flux_correction` settings from the JSON object.
     procedure, pass(this), private :: parse_flux_correction_ => &
          parse_flux_correction_
     !> Compute the flux weights, the correction direction and its area.
     procedure, pass(this), private :: setup_flux_correction_ => &
          setup_flux_correction_
     !> Shift the interface values so that their flux equals the target.
     procedure, pass(this), private :: apply_flux_correction_ => &
          apply_flux_correction_
  end type overset_interface_vector_t

contains

  !> Constructor
  !! @param[in] coef The SEM coefficients.
  !! @param[inout] json The JSON object configuring the boundary condition.
  subroutine overset_interface_vector_init(this, coef, json)
    class(overset_interface_vector_t), intent(inout), target :: this
    type(coef_t), target, intent(in) :: coef
    type(json_file), intent(inout) ::json
    real(kind=rp) :: tol, pad, relaxation
    logical :: log

    !> Parse the interpolation settings
    call json_get_or_default(json, "interpolation.tolerance", &
         tol, -1.0_rp)
    call json_get_or_default(json, "interpolation.padding", &
         pad, -1.0_rp)
    call json_get_or_default(json, "order", this%iextm_order, 1)
    if (this%iextm_order .lt. 1 .or. this%iextm_order .gt. 3) then
       call neko_error("The order of the IEXTm time scheme must be 1 to 3.")
    end if
    call json_get_or_default(json, "relaxation", relaxation, 1.0_rp)
    if (relaxation .le. 0.0_rp .or. relaxation .gt. 1.0_rp) then
       call neko_error("The overset relaxation factor must be in (0, 1].")
    end if
    call json_get_or_default(json, "log", log, .false.)

    call this%init_from_components(coef, tol, pad, log, relaxation)

    !> Optional mass-flux correction, off unless the object is present
    if (json%valid_path("flux_correction")) then
       call this%parse_flux_correction_(json)
    end if

  end subroutine overset_interface_vector_init

  !> Constructor from components
  !! @param[in] coef The SEM coefficients.
  !! @param[in] tol The tolerance for the interpolation.
  !! @param[in] pad The padding for the interpolation.
  !! @param[in] log Whether to log the interpolation.
  !! @param[in] relaxation Under-relaxation factor for interface updates.
  subroutine overset_interface_vector_init_from_components(this, coef, tol, &
       pad, log, relaxation)
    class(overset_interface_vector_t), intent(inout), target :: this
    type(coef_t), intent(in) :: coef
    real(kind=rp), intent(in), optional :: tol, pad, relaxation
    logical, intent(in), optional :: log

    !> This initializes coef, dof, msh, and Xh pointers
    call this%init_base(coef)

    this%bc_type = BC_DIRICHLET
    this%relaxation = 1.0_rp
    this%last_tstep = -1
    this%restart_pending = .false.
    this%flux_correction = .false.

    !> Set the interpolation settings
    if (present(tol)) then
       if (tol .gt. 0.0_rp) this%interpolation_settings%tolerance = tol
    end if
    if (present(pad)) then
       if (pad .gt. 0.0_rp) this%interpolation_settings%padding = pad
    end if
    if (present(log)) then
       this%log = log
    end if
    if (present(relaxation)) then
       if (relaxation .le. 0.0_rp .or. relaxation .gt. 1.0_rp) then
          call neko_error("The overset relaxation factor must be in (0, 1].")
       end if
       this%relaxation = relaxation
    end if

    call this%bc_u%init_from_components(coef, "u")
    call this%bc_v%init_from_components(coef, "v")
    call this%bc_w%init_from_components(coef, "w")

    call this%field_list%init(3)
    call this%field_list%assign_to_field(1, this%bc_u%field_bc)
    call this%field_list%assign_to_field(2, this%bc_v%field_bc)
    call this%field_list%assign_to_field(3, this%bc_w%field_bc)

    !> init coord vectors
    call this%x_dof%init(this%dof%size(), 'x')
    call this%y_dof%init(this%dof%size(), 'y')
    call this%z_dof%init(this%dof%size(), 'z')

    !> Copy the dof coordinates to the internal vectors
    !> keep this to later check if the coordinates have changed.
    if (NEKO_BCKND_DEVICE .eq. 1) then
       ! copy
       call device_copy(this%x_dof%x_d, this%dof%x%x_d, this%dof%size())
       call device_copy(this%y_dof%x_d, this%dof%y%x_d, this%dof%size())
       call device_copy(this%z_dof%x_d, this%dof%z%x_d, this%dof%size())
       ! synchronize
       call this%x_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%y_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%z_dof%copy_from(DEVICE_TO_HOST, sync = .true.)
    else
       call copy(this%x_dof%x, this%dof%x%x, this%dof%size())
       call copy(this%y_dof%x, this%dof%y%x, this%dof%size())
       call copy(this%z_dof%x, this%dof%z%x, this%dof%size())
    end if

  end subroutine overset_interface_vector_init_from_components

  !> Destructor. Currently unused as is, all field_dirichlet attributes
  !! are freed in `fluid_scheme_incompressible::free`.
  subroutine overset_interface_vector_free(this)
    class(overset_interface_vector_t), target, intent(inout) :: this

    call this%bc_u%free()
    call this%bc_v%free()
    call this%bc_w%free()

    call this%field_list%free()
    call this%interface_dof%free()
    call this%interface_field%free()

    call this%x_dof%free()
    call this%y_dof%free()
    call this%z_dof%free()

    call this%x_interface_dof%free()
    call this%y_interface_dof%free()
    call this%z_interface_dof%free()
    call this%u_interface%free()
    call this%v_interface%free()
    call this%w_interface%free()
    call this%u_interface_lag%free()
    call this%v_interface_lag%free()
    call this%w_interface_lag%free()
    call this%interface_interpolator%free()
    call this%interface_dof_mask%free()
    call this%domain_element_mask%free()

    call this%flux_wx%free()
    call this%flux_wy%free()
    call this%flux_wz%free()
    call this%flux_dx%free()
    call this%flux_dy%free()
    call this%flux_dz%free()
    call this%flux_inflow_bd%free()
    if (allocated(this%flux_inflow_zones)) deallocate(this%flux_inflow_zones)

    call this%free_base()

    this%restart_pending = .false.
    this%flux_correction = .false.

    !if (associated(this%update_)) then
    !   nullify(this%update_)
    !end if
  end subroutine overset_interface_vector_free

  !> Restore interface history from checkpointed solution fields.
  !! Values are inserted from oldest to newest, leaving the current accepted
  !! value in the base interface vectors. The next regular update shifts that
  !! value into the first lag position before extrapolation. This must be
  !! called after the fluid restart has restored continuity of interpolated
  !! checkpoint fields.
  subroutine overset_interface_vector_restart(this, u, v, w, ulag, vlag, &
       wlag)
    class(overset_interface_vector_t), intent(inout) :: this
    type(field_t), intent(in) :: u, v, w
    type(field_series_t), intent(in) :: ulag, vlag, wlag
    integer :: i, n_previous

    call this%u_interface_lag%reset()
    call this%v_interface_lag%reset()
    call this%w_interface_lag%reset()

    n_previous = min(this%iextm_order - 1, ulag%size())

    ! Insert older snapshots in reverse field-series order. Each update moves
    ! the previously gathered (older) snapshot into the lag series.
    do i = n_previous, 1, -1
       call vector_masked_gather_copy(this%u_interface, &
            ulag%lf(i)%x(:,1,1,1), this%interface_dof_mask, &
            ulag%lf(i)%dof%size())
       call vector_masked_gather_copy(this%v_interface, &
            vlag%lf(i)%x(:,1,1,1), this%interface_dof_mask, &
            vlag%lf(i)%dof%size())
       call vector_masked_gather_copy(this%w_interface, &
            wlag%lf(i)%x(:,1,1,1), this%interface_dof_mask, &
            wlag%lf(i)%dof%size())

       call this%u_interface_lag%update()
       call this%v_interface_lag%update()
       call this%w_interface_lag%update()
    end do

    ! Keep the most recent accepted value in the base vectors. The first
    ! regular update after restart will shift it into lag position one.
    call vector_masked_gather_copy(this%u_interface, &
         u%x(:,1,1,1), this%interface_dof_mask, u%dof%size())
    call vector_masked_gather_copy(this%v_interface, &
         v%x(:,1,1,1), this%interface_dof_mask, v%dof%size())
    call vector_masked_gather_copy(this%w_interface, &
         w%x(:,1,1,1), this%interface_dof_mask, w%dof%size())

    this%restart_pending = .true.
  end subroutine overset_interface_vector_restart

  !> No-op apply scalar.
  !! @param x Field onto which to copy the values (e.g. u,v,w,p or s).
  !! @param n Size of the array `x`.
  !! @param t Current time state.
  subroutine overset_interface_vector_apply_scalar(this, x, n, time, strong)
    class(overset_interface_vector_t), intent(inout) :: this
    integer, intent(in) :: n
    real(kind=rp), intent(inout), dimension(n) :: x
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong

    call neko_error("overset_interface_vector cannot apply scalar BCs.&
    & Use overset_interface_vector::apply_vector instead!")

  end subroutine overset_interface_vector_apply_scalar

  !> No-op apply scalar (device).
  !! @param x_d Device pointer to the field onto which to copy the values.
  !! @param time The current time state.
  subroutine overset_interface_vector_apply_scalar_dev(this, x_d, time, &
       strong, strm)
    class(overset_interface_vector_t), intent(inout), target :: this
    type(c_ptr), intent(inout) :: x_d
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    type(c_ptr), intent(inout) :: strm

    call neko_error("overset_interface_vector cannot apply scalar BCs.&
    & Use overset_interface_vector::apply_vector instead!")

  end subroutine overset_interface_vector_apply_scalar_dev

  !> Apply the boundary condition to a vector field.
  !! @param x x-component of the field onto which to apply the values.
  !! @param y y-component of the field onto which to apply the values.
  !! @param z z-component of the field onto which to apply the values.
  !! @param n Size of the `x`, `y` and `z` arrays.
  !! @param time The current time state.
  subroutine overset_interface_vector_apply_vector(this, x, y, z, n, time, &
       strong)
    class(overset_interface_vector_t), intent(inout) :: this
    integer, intent(in) :: n
    real(kind=rp), intent(inout), dimension(n) :: x
    real(kind=rp), intent(inout), dimension(n) :: y
    real(kind=rp), intent(inout), dimension(n) :: z
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    logical :: strong_

    if (present(strong)) then
       strong_ = strong
    else
       strong_ = .true.
    end if

    if (strong_) then
       call profiler_start_region('Overset vector apply')

       ! We can send any of the 3 bcs we have as argument, since they are all
       ! the same boundary.
       !$omp single
       if (.not. this%updated) then
          call this%update(time)
          this%updated = .true.
       end if
       !$omp end single

       !> TODO: Change the mask to mask_t
       call masked_copy_0(x, this%bc_u%field_bc%x, this%msk, n, this%msk(0))
       call masked_copy_0(y, this%bc_v%field_bc%x, this%msk, n, this%msk(0))
       call masked_copy_0(z, this%bc_w%field_bc%x, this%msk, n, this%msk(0))
       call profiler_end_region('Overset vector apply')
    end if

  end subroutine overset_interface_vector_apply_vector

  !> Apply the boundary condition to a vector field on the device.
  !! @param x x-component of the field onto which to apply the values.
  !! @param y y-component of the field onto which to apply the values.
  !! @param z z-component of the field onto which to apply the values.
  !! @param time The current time state.
  !! @param strm Device stream
  subroutine overset_interface_vector_apply_vector_dev(this, x_d, y_d, z_d, &
       time, strong, strm)
    class(overset_interface_vector_t), intent(inout), target :: this
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr), intent(inout) :: y_d
    type(c_ptr), intent(inout) :: z_d
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    type(c_ptr), intent(inout) :: strm
    logical :: strong_

    if (present(strong)) then
       strong_ = strong
    else
       strong_ = .true.
    end if

    if (strong_) then
       call profiler_start_region('Overset vector apply')
       !$omp single
       if (.not. this%updated) then
          call this%update(time)
          this%updated = .true.
       end if
       !$omp end single

       if (this%msk(0) .gt. 0) then
          call device_masked_copy_0(x_d, this%bc_u%field_bc%x_d, &
               this%bc_u%msk_d, this%bc_u%dof%size(), this%msk(0), &
               strm) ! adperez: change the masks used here
          call device_masked_copy_0(y_d, this%bc_v%field_bc%x_d, &
               this%bc_v%msk_d, this%bc_v%dof%size(), this%msk(0), strm)
          call device_masked_copy_0(z_d, this%bc_w%field_bc%x_d, &
               this%bc_w%msk_d, this%bc_w%dof%size(), this%msk(0), strm)
       end if
       call profiler_end_region('Overset vector apply')
    end if

  end subroutine overset_interface_vector_apply_vector_dev

  !> Finalize by building the mask arrays and propagating to underlying bcs.
  subroutine overset_interface_vector_finalize(this)
    class(overset_interface_vector_t), target, intent(inout) :: this

    !> From field_dirichlet_vector_t
    call this%finalize_base()

    call this%bc_u%mark_facets(this%marked_facet)
    call this%bc_v%mark_facets(this%marked_facet)
    call this%bc_w%mark_facets(this%marked_facet)

    call this%bc_u%finalize()
    call this%bc_v%finalize()
    call this%bc_w%finalize()

    !> Build heper masks
    call this%build_masks_()

    !> Gather the interface boundary points
    call this%x_interface_dof%init(this%interface_dof_mask%size(), &
         'x_interface')
    call this%y_interface_dof%init(this%interface_dof_mask%size(), &
         'y_interface')
    call this%z_interface_dof%init(this%interface_dof_mask%size(), &
         'z_interface')
    call this%gather_interface_dofs_()

    !> Initialize the interpolator and find the points
    call this%setup_interpolator_()

    !> Keep a vector list that holds the values of interface fields
    call this%u_interface%init(this%interface_dof_mask%size(), 'u_interface')
    call this%v_interface%init(this%interface_dof_mask%size(), 'v_interface')
    call this%w_interface%init(this%interface_dof_mask%size(), 'w_interface')

    !> Fill the vector lists
    call this%interface_dof%init(3)
    call this%interface_dof%assign_to_vector(1, this%x_interface_dof)
    call this%interface_dof%assign_to_vector(2, this%y_interface_dof)
    call this%interface_dof%assign_to_vector(3, this%z_interface_dof)

    call this%interface_field%init(3)
    call this%interface_field%assign_to_vector(1, this%u_interface)
    call this%interface_field%assign_to_vector(2, this%v_interface)
    call this%interface_field%assign_to_vector(3, this%w_interface)

    !> Initialize the lag arrays
    call this%u_interface_lag%init(this%u_interface, this%iextm_order)
    call this%v_interface_lag%init(this%v_interface, this%iextm_order)
    call this%w_interface_lag%init(this%w_interface, this%iextm_order)

    call MPI_Allreduce(this%u_interface%size(), this%n_int_tot, 1, MPI_INTEGER, &
         MPI_SUM, NEKO_GLOBAL_COMM)

    !> Weights and direction of the mass-flux correction
    if (this%flux_correction) call this%setup_flux_correction_()

  end subroutine overset_interface_vector_finalize

  !> Update the values at the interfaces
  subroutine overset_interface_update(this, time)
    class(overset_interface_vector_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u, v, w
    type(iextm_time_scheme_t) :: time_scheme
    integer :: nhist, ihist
    real(kind=rp) :: iextm_coeffs(4)
    logical :: new_tstep


    call profiler_start_region('Overset vector update')

    !> Change the coordinates of the interface if set up by the user
    call this%morph_interface(this%interface_dof, this%interface_field, &
         this%interface_dof_mask, time, this%name, &
         this%find_interface)

    !> Update in sub-step 1 should be an extrapolation of the boundary values
    ! not implemented for now
    ! if (substep .eq. 1) then
    !   call this%extrapolate()
    ! end if

    call profiler_start_region('Overset vector interp')

    !> Find points if needed - later make sure only in first substep
    if (this%find_interface) then

       ! sync
       call this%x_interface_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%y_interface_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%z_interface_dof%copy_from(DEVICE_TO_HOST, sync = .true.)

       call this%interface_interpolator%find_points(this%x_interface_dof%x, &
            this%y_interface_dof%x, this%z_interface_dof%x, &
            this%x_interface_dof%size())
       this%find_interface = .false.

    end if

    !> Interpolate
    u => neko_registry%get_field("u")
    v => neko_registry%get_field("v")
    w => neko_registry%get_field("w")

    ! The current accepted interface value is restored locally from the
    ! checkpoint, so cross-domain interpolation is unnecessary once.
    if (.not. this%restart_pending) then
       call this%interface_interpolator%evaluate_masked(this%u_interface%x, &
            u%x, this%domain_element_mask, .false.)
       call this%interface_interpolator%evaluate_masked(this%v_interface%x, &
            v%x, this%domain_element_mask, .false.)
       call this%interface_interpolator%evaluate_masked(this%w_interface%x, &
            w%x, this%domain_element_mask, .false.)
    end if

    call profiler_end_region('Overset vector interp')

    if (.not. this%restart_pending) then
       if (this%log) then
          call this%log_interface_error_(u, v, w)
       end if
    end if


    new_tstep = time%tstep .ne. this%last_tstep

    !> If this is the first substep, then we do the extrapolation
    if (new_tstep) then
       call profiler_start_region('Overset vector extrap')
       ! Update the last steps
       this%last_tstep = time%tstep

       ! Update the lag arrays with the value just got from the last step
       call this%u_interface_lag%update()
       call this%v_interface_lag%update()
       call this%w_interface_lag%update()

       ! Get the coefficients for the extrapolation
       nhist = min(this%u_interface_lag%filled_size(), this%iextm_order)
       call time_scheme%compute_coeffs(iextm_coeffs, &
            real(time%dtlag, kind=rp), nhist)

       ! Perform the extrapolation using the lag arrays
       call vector_cmult2(this%u_interface, this%u_interface_lag%lv(1), &
            iextm_coeffs(1))
       call vector_cmult2(this%v_interface, this%v_interface_lag%lv(1), &
            iextm_coeffs(1))
       call vector_cmult2(this%w_interface, this%w_interface_lag%lv(1), &
            iextm_coeffs(1))
       do ihist = 2, nhist
          call vector_add2s2(this%u_interface, &
               this%u_interface_lag%lv(ihist), iextm_coeffs(ihist))
          call vector_add2s2(this%v_interface, &
               this%v_interface_lag%lv(ihist), iextm_coeffs(ihist))
          call vector_add2s2(this%w_interface, &
               this%w_interface_lag%lv(ihist), iextm_coeffs(ihist))
       end do

       this%restart_pending = .false.
       call profiler_end_region('Overset vector extrap')

    end if

    ! Preserve the IEXT prediction on the first pass of every physical
    ! timestep. Relax only subsequent Schwarz corrections at the same tstep.
    if (.not. new_tstep) call this%relax_interface_values_()

    !> Correct the net flux of the values about to be applied. The lag
    !! history above keeps the uncorrected interpolated values.
    if (this%flux_correction) call this%apply_flux_correction_(u, v, w)

    !> Scatter them to the bc fields
    call vector_masked_scatter_copy(this%bc_u%field_bc%x(:,1,1,1), &
         this%u_interface, &
         this%interface_dof_mask, this%bc_u%dof%size())
    call vector_masked_scatter_copy(this%bc_v%field_bc%x(:,1,1,1), &
         this%v_interface, &
         this%interface_dof_mask, this%bc_v%dof%size())
    call vector_masked_scatter_copy(this%bc_w%field_bc%x(:,1,1,1), &
         this%w_interface, &
         this%interface_dof_mask, this%bc_w%dof%size())

    call profiler_end_region('Overset vector update')

  end subroutine overset_interface_update

  !> Under-relax a Schwarz correction using the previously applied interface.
  !! For each velocity component, blend the new donor value `g_new` with the
  !! preceding Schwarz iterate `g_old` as
  !! `g = relaxation * g_new + (1 - relaxation) * g_old`.
  !! The caller skips this routine on the first pass of every physical
  !! timestep, preserving the temporal accuracy of the IEXT prediction.
  subroutine relax_interface_values_(this)
    class(overset_interface_vector_t), intent(inout) :: this
    type(vector_t), pointer :: previous
    integer :: ind(1)
    logical :: clear_scratch = .false.

    ! A factor of one recovers the original, unrelaxed Schwarz iteration.
    if (this%relaxation .ge. 1.0_rp) return

    ! Reuse one scratch vector to hold the preceding iterate component.
    call neko_scratch_registry%request_vector(previous, ind(1), &
         this%u_interface%size(), clear_scratch)

    ! Relax the new x-velocity donor data against the preceding iterate.
    call vector_masked_gather_copy(previous, this%bc_u%field_bc%x(:,1,1,1), &
         this%interface_dof_mask, this%bc_u%dof%size())
    call vector_cmult(this%u_interface, this%relaxation)
    call vector_add2s2(this%u_interface, previous, &
         1.0_rp - this%relaxation)

    ! Relax the new y-velocity donor data against the preceding iterate.
    call vector_masked_gather_copy(previous, this%bc_v%field_bc%x(:,1,1,1), &
         this%interface_dof_mask, this%bc_v%dof%size())
    call vector_cmult(this%v_interface, this%relaxation)
    call vector_add2s2(this%v_interface, previous, &
         1.0_rp - this%relaxation)

    ! Relax the new z-velocity donor data against the preceding iterate.
    call vector_masked_gather_copy(previous, this%bc_w%field_bc%x(:,1,1,1), &
         this%interface_dof_mask, this%bc_w%dof%size())
    call vector_cmult(this%w_interface, this%relaxation)
    call vector_add2s2(this%w_interface, previous, &
         1.0_rp - this%relaxation)

    ! Return the temporary storage to the scratch registry.
    call neko_scratch_registry%relinquish(ind)

  end subroutine relax_interface_values_

  !> Log interface RMSE for each vector component.
  subroutine log_interface_error_(this, u, v, w)
    class(overset_interface_vector_t), intent(inout) :: this
    type(field_t), pointer, intent(in) :: u, v, w
    real(kind=rp) :: u_int_norm, v_int_norm, w_int_norm
    type(vector_t), pointer :: error
    integer :: ind(1)
    logical :: clear_scratch = .false.
    character(len=256) :: log_buf

    call neko_scratch_registry%request_vector(error, ind(1), this%u_interface%size(), &
         clear_scratch)

    !> Compute the L2 norm (RMSE in reality) of the error at the interface points
    call vector_masked_gather_copy(error, u%x(:,1,1,1), this%interface_dof_mask, &
         this%dof%size())
    call vector_add2s2(error, this%u_interface, -1.0_rp)
    u_int_norm = sqrt(vector_glsc2(error, error)) / sqrt(real(this%n_int_tot, kind=rp))

    call vector_masked_gather_copy(error, v%x(:,1,1,1), this%interface_dof_mask, &
         this%dof%size())
    call vector_add2s2(error, this%v_interface, -1.0_rp)
    v_int_norm = sqrt(vector_glsc2(error, error)) / sqrt(real(this%n_int_tot, kind=rp))

    call vector_masked_gather_copy(error, w%x(:,1,1,1), this%interface_dof_mask, &
         this%dof%size())
    call vector_add2s2(error, this%w_interface, -1.0_rp)
    w_int_norm = sqrt(vector_glsc2(error, error)) / sqrt(real(this%n_int_tot, kind=rp))

    call neko_scratch_registry%relinquish(ind)

    !> Log the errors
    write(log_buf, '(A12,A3,A10,1x,A1,E15.7,A1,E15.7,A1,E15.7,A1)') &
         'Interface BC', ' | ', 'L2 Error: ', '(', &
         u_int_norm, ',', v_int_norm, ',', w_int_norm, ')'
    call neko_log%message(log_buf)

  end subroutine log_interface_error_

  !===================
  ! Helper subroutines
  !===================

  !> Build masks
  subroutine build_masks_(this)
    class(overset_interface_vector_t), intent(inout) :: this
    type(mask_t) :: temp_mask
    logical, allocatable :: found(:)
    integer :: i, j, k, e, new_size, nelems
    integer :: lx, ly, lz
    integer :: nonlinear_idx(4), linear_idx
    type(stack_i4_t) :: stack

    !> Create a new mask_t based on the 0-mask for the overset boundary points
    call this%interface_dof_mask%init(this%msk(1:this%msk(0)), this%msk(0))

    !> Create a mask that marks the full elements
    !! containing overset boundary points
    lx = this%Xh%lx
    ly = this%Xh%ly
    lz = this%Xh%lz
    allocate(found(this%msh%nelv))
    found = .false.
    !! Find sem elements that contain the boundary points
    do i = 1, this%msk(0)
       linear_idx = this%msk(i)
       nonlinear_idx = nonlinear_index(linear_idx, lx, ly, lz)
       found(nonlinear_idx(4)) = .true.
    end do
    !! fill the stack containing the gll indices
    nelems = 0
    call stack%init()
    do e = 1, this%msh%nelv
       if (found(e)) then
          nelems = nelems + 1
          do k = 1, this%Xh%lz
             do j = 1, this%Xh%ly
                do i = 1, this%Xh%lx
                   linear_idx = linear_index(i, j, k, e, lx, ly, lz)
                   call stack%push(linear_idx)
                end do
             end do
          end do
       end if
    end do
    deallocate(found)
    call temp_mask%init(stack%array(), stack%size())
    call stack%free()

    !> Create a domain mask that exclude the boundary elements.
    call this%domain_element_mask%invert_mask(temp_mask, this%dof%size())

    call temp_mask%free()

  end subroutine build_masks_

  !> Gather interface dofs
  subroutine gather_interface_dofs_(this)
    class(overset_interface_vector_t), intent(inout) :: this

    !> Gather the coordinates to the vectors
    call vector_masked_gather_copy(this%x_interface_dof, &
         this%dof%x%x(:,1,1,1), &
         this%interface_dof_mask, &
         this%dof%size())
    call vector_masked_gather_copy(this%y_interface_dof, &
         this%dof%y%x(:,1,1,1), &
         this%interface_dof_mask, &
         this%dof%size())
    call vector_masked_gather_copy(this%z_interface_dof, &
         this%dof%z%x(:,1,1,1), &
         this%interface_dof_mask, &
         this%dof%size())
    !> synchronize if on device
    call this%x_interface_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
    call this%y_interface_dof%copy_from(DEVICE_TO_HOST, sync = .false.)
    call this%z_interface_dof%copy_from(DEVICE_TO_HOST, sync = .true.)

  end subroutine gather_interface_dofs_


  !> Set up the interpolator
  subroutine setup_interpolator_(this)
    class(overset_interface_vector_t), intent(inout) :: this

    !> Initialize the interpolator with the mask and the dof coords
    call this%interface_interpolator%init(this%dof, &
         comm=NEKO_GLOBAL_COMM, &
         tol=this%interpolation_settings%tolerance, &
         pad=this%interpolation_settings%padding, &
         mask=this%domain_element_mask)

    !> Find the interface points on the global domain
    call this%interface_interpolator%find_points(this%x_interface_dof%x, &
         this%y_interface_dof%x, &
         this%z_interface_dof%x, &
         this%x_interface_dof%size())

  end subroutine setup_interpolator_

  !> Read the `flux_correction` object of the boundary condition.
  !! @details Keys: `enabled` (default false), `inflow_zone_indices` (the
  !! interface balances the flux through these zones) or `target_flux` (net
  !! flux leaving the subdomain through the interface, default 0), and `log`
  !! (default false). Giving both `inflow_zone_indices` and `target_flux` is
  !! an error.
  !! @param[inout] json The JSON object configuring the boundary condition.
  subroutine parse_flux_correction_(this, json)
    class(overset_interface_vector_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    logical :: has_zones, has_target

    call json_get_or_default(json, "flux_correction.enabled", &
         this%flux_correction, .false.)
    if (.not. this%flux_correction) return

    has_zones = json%valid_path("flux_correction.inflow_zone_indices")
    has_target = json%valid_path("flux_correction.target_flux")
    if (has_zones .and. has_target) then
       call neko_error("Overset flux correction: give either " // &
            "inflow_zone_indices or target_flux, not both.")
    end if

    if (allocated(this%flux_inflow_zones)) deallocate(this%flux_inflow_zones)
    if (has_zones) then
       call json_get_or_lookup(json, "flux_correction.inflow_zone_indices", &
            this%flux_inflow_zones)
       if (size(this%flux_inflow_zones) .eq. 0) then
          call neko_error("Overset flux correction: " // &
               "inflow_zone_indices is empty.")
       end if
    else
       call json_get_or_default(json, "flux_correction.target_flux", &
            this%flux_target, 0.0_rp)
    end if

    call json_get_or_default(json, "flux_correction.log", &
         this%flux_correction_log, .false.)

  end subroutine parse_flux_correction_

  !> Set up the mass-flux correction.
  !! @details The weights `w = sum over the marked facets of n * area` give
  !! the discrete flux `Q(g) = sum g . w` of interface values `g`. The
  !! direction `d` is `w` summed over shared dofs (gather-scatter) and
  !! normalised, so that the correction is single valued. The scale is
  !! `S = sum d . w`. Must be called after the masks are built.
  subroutine setup_flux_correction_(this)
    class(overset_interface_vector_t), target, intent(inout) :: this
    type(field_t) :: fx, fy, fz
    integer, pointer :: msk(:)
    integer :: i, k, f, e, a, b, n, m
    integer :: idx(4)
    real(kind=rp) :: nrm
    character(len=256) :: log_buf

    call this%coef%require_facets('overset_interface_vector')

    !> An inflow zone listed twice or shared with the interface is an error
    if (allocated(this%flux_inflow_zones)) then
       do i = 1, size(this%flux_inflow_zones)
          k = this%flux_inflow_zones(i)
          if (count(this%flux_inflow_zones .eq. k) .gt. 1) then
             call neko_error("Overset flux correction: a zone appears " // &
                  "twice in inflow_zone_indices.")
          end if
          if (allocated(this%zone_indices)) then
             if (any(this%zone_indices .eq. k)) then
                call neko_error("Overset flux correction: an inflow zone " // &
                     "is also a zone of the interface.")
             end if
          end if
       end do
    end if

    n = this%dof%size()
    m = this%interface_dof_mask%size()

    call fx%init(this%dof, 'flux_corr_x')
    call fy%init(this%dof, 'flux_corr_y')
    call fz%init(this%dof, 'flux_corr_z')

    !> Accumulate n * area of every marked facet at its nodes (host)
    do i = 1, this%facet_node_msk(0)
       k = this%facet_node_msk(i)
       f = this%facet(i)
       idx = nonlinear_index(k, this%Xh%lx, this%Xh%ly, this%Xh%lz)
       select case (f)
       case (1, 2)
          a = idx(2)
          b = idx(3)
       case (3, 4)
          a = idx(1)
          b = idx(3)
       case default
          a = idx(1)
          b = idx(2)
       end select
       e = idx(4)
       fx%x(k,1,1,1) = fx%x(k,1,1,1) + &
            this%coef%nx(a, b, f, e) * this%coef%area(a, b, f, e)
       fy%x(k,1,1,1) = fy%x(k,1,1,1) + &
            this%coef%ny(a, b, f, e) * this%coef%area(a, b, f, e)
       fz%x(k,1,1,1) = fz%x(k,1,1,1) + &
            this%coef%nz(a, b, f, e) * this%coef%area(a, b, f, e)
    end do

    call this%flux_wx%init(m, 'flux_wx')
    call this%flux_wy%init(m, 'flux_wy')
    call this%flux_wz%init(m, 'flux_wz')
    call this%flux_dx%init(m, 'flux_dx')
    call this%flux_dy%init(m, 'flux_dy')
    call this%flux_dz%init(m, 'flux_dz')

    !> Weights at the interface dofs, before the gather-scatter
    if (m .gt. 0) then
       msk => this%interface_dof_mask%get()
       call masked_gather_copy(this%flux_wx%x, fx%x, msk, n, m)
       call masked_gather_copy(this%flux_wy%x, fy%x, msk, n, m)
       call masked_gather_copy(this%flux_wz%x, fz%x, msk, n, m)
    end if

    !> Sum the weights over shared dofs (elements, ranks, periodic faces)
    call fx%copy_from(HOST_TO_DEVICE, sync = .false.)
    call fy%copy_from(HOST_TO_DEVICE, sync = .false.)
    call fz%copy_from(HOST_TO_DEVICE, sync = .true.)
    call this%coef%gs_h%op(fx, GS_OP_ADD)
    call this%coef%gs_h%op(fy, GS_OP_ADD)
    call this%coef%gs_h%op(fz, GS_OP_ADD)
    call fx%copy_from(DEVICE_TO_HOST, sync = .false.)
    call fy%copy_from(DEVICE_TO_HOST, sync = .false.)
    call fz%copy_from(DEVICE_TO_HOST, sync = .true.)

    !> Unit direction where the summed weight is non-zero, zero elsewhere
    if (m .gt. 0) then
       do i = 1, m
          k = msk(i)
          nrm = sqrt(fx%x(k,1,1,1)**2 + fy%x(k,1,1,1)**2 + &
               fz%x(k,1,1,1)**2)
          if (nrm .gt. 0.0_rp) then
             this%flux_dx%x(i) = fx%x(k,1,1,1) / nrm
             this%flux_dy%x(i) = fy%x(k,1,1,1) / nrm
             this%flux_dz%x(i) = fz%x(k,1,1,1) / nrm
          end if
       end do
    end if

    call fx%free()
    call fy%free()
    call fz%free()

    call this%flux_wx%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%flux_wy%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%flux_wz%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%flux_dx%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%flux_dy%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%flux_dz%copy_from(HOST_TO_DEVICE, sync = .true.)

    this%flux_area = vector_glsc2(this%flux_dx, this%flux_wx) + &
         vector_glsc2(this%flux_dy, this%flux_wy) + &
         vector_glsc2(this%flux_dz, this%flux_wz)
    if (this%flux_area .le. 0.0_rp) then
       call neko_error("Overset flux correction: the interface has no " // &
            "positive area.")
    end if

    !> Keep the coef convention for the inflow normals (out of the fluid)
    if (allocated(this%flux_inflow_zones)) then
       call this%flux_inflow_bd%init(this%coef, this%flux_inflow_zones, &
            outward_normals = .false.)
    end if

    if (this%flux_correction_log) then
       write(log_buf, '(A,E15.7)') 'Interface BC | Flux corr.: S = ', &
            this%flux_area
       call neko_log%message(log_buf)
    end if

  end subroutine setup_flux_correction_

  !> Correct the interface values so that their net flux equals the target.
  !! @details `g = g + gamma * d` with `gamma = (Q_target - Q(g)) / S`, so
  !! that `Q(g) = Q_target` afterwards. `Q_target` is minus the flux through
  !! the inflow zones, if given, or the fixed target flux.
  !! @param u The x-velocity in the registry.
  !! @param v The y-velocity in the registry.
  !! @param w The z-velocity in the registry.
  subroutine apply_flux_correction_(this, u, v, w)
    class(overset_interface_vector_t), intent(inout) :: this
    type(field_t), intent(in) :: u, v, w
    real(kind=rp) :: q, q_target, shift
    character(len=256) :: log_buf

    q = vector_glsc2(this%u_interface, this%flux_wx) + &
         vector_glsc2(this%v_interface, this%flux_wy) + &
         vector_glsc2(this%w_interface, this%flux_wz)

    if (allocated(this%flux_inflow_zones)) then
       q_target = -this%flux_inflow_bd%flux(u, v, w)
    else
       q_target = this%flux_target
    end if

    shift = (q_target - q) / this%flux_area

    call vector_add2s2(this%u_interface, this%flux_dx, shift)
    call vector_add2s2(this%v_interface, this%flux_dy, shift)
    call vector_add2s2(this%w_interface, this%flux_dz, shift)

    if (this%flux_correction_log) then
       write(log_buf, '(A,E15.7,A,E15.7,A,E15.7)') &
            'Interface BC | Flux corr.: Q = ', q, ', Q_target = ', &
            q_target, ', gamma = ', shift
       call neko_log%message(log_buf)
    end if

  end subroutine apply_flux_correction_

end module overset_interface_vector
