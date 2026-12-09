! ***********************************************************************
!
!   Copyright (C) 2010-2021  The MESA Team
!
!   MESA is free software; you can use it and/or modify
!   it under the combined terms and restrictions of the MESA MANIFESTO
!   and the GNU General Library Public License as published
!   by the Free Software Foundation; either version 2 of the License,
!   or (at your option) any later version.
!
!   You should have received a copy of the MESA MANIFESTO along with
!   this software; if not, it is available at the mesa website:
!   http://mesa.sourceforge.net/
!
!   MESA is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Library General Public License for more details.
!
!   You should have received a copy of the GNU Library General Public License
!   along with this software; if not, write to the Free Software
!   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA
!
! ***********************************************************************


module turb_support

use star_private_def
use const_def
use num_lib
use utils_lib
use auto_diff_support
use star_utils
use turb

implicit none

private
public :: get_gradT, do1_mlt_eval, Get_results,modify_MLT_vars, read_data_for_RMMLT

integer, parameter :: N = 81926  !274*299 

real(dp), dimension(N), target :: rossby_grid, alfven_grid, vitesse_tilde_grid, k_tilde_grid, eps_tilde_grid
real(dp), parameter ::  cos2_theta = 1.d0!/3.d0


contains

   !> Determines if it is safe (physically) to use TDC instead of MLT.
   !!
   !! Currently we only know we have to fall back to MLT in cells that get touched
   !! by adjust_mass, because there the convection speeds at the start of the
   !! step can be badly out of whack.
   !!
   !! @param s star pointer
   !! @param k face index
   !! @param fallback False if we can use TDC, True if we can fall back to MLT.
   logical function check_if_must_fall_back_to_MLT(s, k) result(fallback)
      type (star_info), pointer :: s
      integer, intent(in) :: k

      fallback = .false.
      if (abs(s%mstar_dot) > 1d-99 .and. k < s% k_const_mass) then
         fallback = .true.
      end if
   end function check_if_must_fall_back_to_MLT

   subroutine get_gradT(s, MLT_option, & ! used to create models
         r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
         iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
         mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
      type (star_info), pointer :: s
      character (len=*), intent(in) :: MLT_option
      real(dp), intent(in) :: &
         r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
         XH1, cgrav, m, gradL_composition_term, mixing_length_alpha
      integer, intent(in) :: iso
      real(dp), intent(out) :: gradT, Y_face, conv_vel, D, Gamma
      integer, intent(out) :: mixing_type, ierr 
      type(auto_diff_real_star_order1) :: &
         gradr_ad, grada_ad, scale_height_ad, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, &
         Gamma_ad, r_ad, L_ad, T_ad, P_ad, opacity_ad, rho_ad, dV_ad, chiRho_ad, chiT_ad, Cp_ad
      ierr = 0
      r_ad = r
      L_ad = L
      T_ad = T
      P_ad = P
      opacity_ad = opacity
      rho_ad = rho
      dV_ad = 0d0
      chiRho_ad = chiRho
      chiT_ad = chiT
      Cp_ad = Cp
      gradr_ad = gradr
      grada_ad = grada
      scale_height_ad = scale_height
      call Get_results(s, 0, MLT_option, &
         r_ad, L_ad, T_ad, P_ad, opacity_ad, rho_ad, dV_ad, chiRho_ad, chiT_ad, Cp_ad, &
         gradr_ad, grada_ad, scale_height_ad, &
         iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
         s% alpha_semiconvection, s% thermohaline_coeff, &
         mixing_type, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, Gamma_ad, ierr)
      gradT = gradT_ad%val
      Y_face = Y_face_ad%val
      conv_vel = mlt_vc_ad%val
      D = D_ad%val
      Gamma = Gamma_ad%val
   end subroutine get_gradT
   
      
   subroutine do1_mlt_eval( &
         s, k, MLT_option, gradL_composition_term, &
         gradr_in, grada, scale_height, mixing_length_alpha, &
         mixing_type, gradT, Y_face, mlt_vc, D, Gamma, ierr)
      use chem_def, only: ih1
      use starspots, only: starspot_tweak_gradr
      type (star_info), pointer :: s
      integer, intent(in) :: k
      character (len=*), intent(in) :: MLT_option
      type(auto_diff_real_star_order1), intent(in) :: gradr_in, grada, scale_height
      real(dp), intent(in) :: gradL_composition_term, mixing_length_alpha
      integer, intent(out) :: mixing_type
      type(auto_diff_real_star_order1), intent(out) :: &
         gradT, Y_face, mlt_vc, D, Gamma
      integer, intent(out) :: ierr 
              
      real(dp) :: cgrav, m, XH1, gradL_old, grada_face_old
      integer :: iso, old_mix_type
      type(auto_diff_real_star_order1) :: gradr, r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp
      include 'formats'
      ierr = 0

      gradr = gradr_in
      
      cgrav = s% cgrav(k)
      m = s% m_grav(k)
      L = wrap_L_00(s,k)
      T = get_T_face(s,k)
      P = get_Peos_face(s,k)
      r = wrap_r_00(s,k)
      opacity = get_kap_face(s,k)
      rho = get_Rho_face(s,k)
      dV = 1d0/rho - 1d0/s% rho_start(k)
      chiRho = get_ChiRho_face(s,k)
      chiT = get_ChiT_face(s,k)
      Cp = get_Cp_face(s,k)
      iso = s% dominant_iso_for_thermohaline(k)
      XH1 = s% xa(s% net_iso(ih1),k)
      
      if (s% use_other_mlt_results) then
         call s% other_mlt_results(s% id, k, MLT_option, &
            r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT, Y_face, mlt_vc, D, Gamma, ierr)
      else
         ! starspot YREC routine
         if (s% do_starspots) then
            !dV = 0d0 ! dV = 1/rho - 1/rho_start and we assume rho = rho_start.
            call starspot_tweak_gradr(s, P, gradr_in, gradr)
         end if
         call Get_results(s, k, MLT_option, &
            r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT, Y_face, mlt_vc, D, Gamma, ierr)
         
      end if
   end subroutine do1_mlt_eval


   subroutine Get_results(s, k, MLT_option, &  ! NOTE: k=0 is a valid arg
         r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
         iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
         alpha_semiconvection, thermohaline_coeff, &
         mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
      use star_utils
      type (star_info), pointer :: s
      integer, intent(in) :: k
      character (len=*), intent(in) :: MLT_option
      type(auto_diff_real_star_order1), intent(in) :: &
         r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height
      integer, intent(in) :: iso
      real(dp), intent(in) :: &
         XH1, cgrav, m, gradL_composition_term, &
         mixing_length_alpha, alpha_semiconvection, thermohaline_coeff
      integer, intent(out) :: mixing_type
      type(auto_diff_real_star_order1), intent(out) :: gradT, Y_face, conv_vel, D, Gamma
      integer, intent(out) :: ierr
      
      type(auto_diff_real_star_order1) :: Pr, Pg, grav, Lambda, gradL, beta
      real(dp) :: conv_vel_start, scale

      ! these are used by use_superad_reduction
      real(dp) :: Gamma_limit, scale_value1, scale_value2, diff_grads_limit, reduction_limit, lambda_limit
      type(auto_diff_real_star_order1) :: Lrad_div_Ledd, Gamma_inv_threshold, Gamma_factor, alfa0, &
         diff_grads_factor, Gamma_term, exp_limit, grad_scale, gradr_scaled

      character (len=256) :: message        
      logical ::  test_partials, using_TDC
      logical, parameter :: report = .false.
      include 'formats'

      ! Pre-calculate some things. 
      Pr = crad*pow4(T)/3d0
      Pg = P - Pr
      beta = Pg / P
      Lambda = mixing_length_alpha*scale_height
      grav = cgrav*m/pow2(r)   
      if (s% use_Ledoux_criterion) then
         gradL = grada + gradL_composition_term ! Ledoux temperature gradient
      else
         gradL = grada
      end if

      ! Initialize with no mixing
      mixing_type = no_mixing
      gradT = gradr
      Y_face = gradT - gradL
      conv_vel = 0d0
      D = 0d0
      Gamma = 0d0  
      if (k /= 0) s% superad_reduction_factor(k) = 1d0

      ! Bail if we asked for no mixing, or if parameters are bad.
      if (MLT_option == 'none' .or. beta < 1d-10 .or. mixing_length_alpha <= 0d0 .or. &
            opacity%val < 1d-10 .or. P%val < 1d-20 .or. T%val < 1d-10 .or. Rho%val < 1d-20 &
            .or. m < 1d-10 .or. r%val < 1d-10 .or. cgrav < 1d-10) return

      !test_partials = (k == s% solver_test_partials_k)
      test_partials = .false.
      ierr = 0
      if (k > 0) then
         s% tdc_num_iters(k) = 0
      end if

      if (report) then
         write(*,'(A)')
         write(*,4) 'enter Get_results k slvr_itr model gradr grada scale_height ' // trim(MLT_option), &
            k, s% solver_iter, s% model_number, gradr%val, grada%val, scale_height%val
      end if


      ! check if this particular k can be done with TDC
      using_TDC = .false.
      if (s% MLT_option == 'TDC') using_TDC = .true.
      if (.not. s% have_mlt_vc) using_TDC = .false.
      if (k <= 0 .or. s%dt <= 0d0) using_TDC = .false.
      if (using_TDC) using_TDC = .not. check_if_must_fall_back_to_MLT(s, k)

      if (k >= 1) then
         s% dvc_dt_TDC(k) = 0d0
      end if
      if (using_TDC) then
         if (report) write(*,3) 'call set_TDC', k, s% solver_iter
         if (s% okay_to_set_mlt_vc) then
            conv_vel_start = s% mlt_vc_old(k)
         else
            conv_vel_start = s% mlt_vc(k)
         end if

         ! Set scale for judging the TDC luminosity equation Q(Y)=0.
         ! Q has units of a luminosity, so the scale should be a luminosity.
         if (s% solver_iter == 0) then
            scale = max(abs(s% L(k)), 1d-3*maxval(s% L(1:s% nz)))
         else
            scale = max(abs(s% L_start(k)), 1d-3*maxval(s% L_start(1:s% nz)))
         end if

         call set_TDC(&
            conv_vel_start, mixing_length_alpha, s% alpha_TDC_DAMP, s%alpha_TDC_DAMPR, s%alpha_TDC_PtdVdt, s%dt, cgrav, m, report, &
            mixing_type, scale, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, s%tdc_num_iters(k), ierr)
         s% dvc_dt_TDC(k) = (conv_vel%val - conv_vel_start) / s%dt

            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_TDC'
               return
            end if

         ! Experimental method to lower superadiabaticity. Call TDC again with an artificially reduced
         ! gradr if the resulting gradT would lead to the radiative luminosity approaching the Eddington
         ! limit, or when a density inversion is expected to happen.
         ! This is meant as an implicit alternative to okay_to_reduce_gradT_excess
         if (s% use_superad_reduction) then
            call set_superad_reduction
            if (Gamma_factor > 1d0) then
               call set_TDC(&
                  conv_vel_start, mixing_length_alpha, s% alpha_TDC_DAMP, s%alpha_TDC_DAMPR, s%alpha_TDC_PtdVdt, s%dt, cgrav, m, report, &
                  mixing_type, scale, chiT, chiRho, gradr_scaled, r, P, T, rho, dV, Cp, opacity, &
                  scale_height, gradL, grada, conv_vel, D, Y_face, gradT, s%tdc_num_iters(k), ierr)
               s% dvc_dt_TDC(k) = (conv_vel%val - conv_vel_start) / s%dt
               if (ierr /= 0) then
                  if (s% report_ierr) write(*,*) 'ierr from set_TDC when using superad_reduction'
                  return
               end if
            end if
         end if

      else if (gradr > gradL) then
         if (report) write(*,3) 'call set_MLT', k, s% solver_iter
         call set_MLT(MLT_option, mixing_length_alpha, s% Henyey_MLT_nu_param, s% Henyey_MLT_y_param, &
                        chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                        gradr, grada, gradL, &
                        Gamma, gradT, Y_face, conv_vel, D, mixing_type, ierr)

         if (ierr /= 0) then
            if (s% report_ierr) write(*,*) 'ierr from set_MLT'
            return
         end if

         ! Experimental method to lower superadiabaticity. Call MLT again with an artificially reduced
         ! gradr if the resulting gradT would lead to the radiative luminosity approaching the Eddington
         ! limit, or when a density inversion is expected to happen.
         ! This is meant as an implicit alternative to okay_to_reduce_gradT_excess
         if (s% use_superad_reduction) then
            call set_superad_reduction
            if (Gamma_factor > 1d0) then
               call set_MLT(MLT_option, mixing_length_alpha, s% Henyey_MLT_nu_param, s% Henyey_MLT_y_param, &
                              chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                              gradr_scaled, grada, gradL, &
                              Gamma, gradT, Y_face, conv_vel, D, mixing_type, ierr)
               if (ierr /= 0) then
                  if (s% report_ierr) write(*,*) 'ierr from set_MLT when using superad_reduction'
                  return
               end if
            end if
         end if
      end if

      ! If we're not convecting, try thermohaline and semiconvection.
      if (mixing_type == no_mixing) then
         if (gradL_composition_term < 0) then
            if (report) write(*,3) 'call set_thermohaline', k, s% solver_iter
            call set_thermohaline(s%thermohaline_option, Lambda, grada, gradr, T, opacity, rho, Cp, gradL_composition_term, &
                              iso, XH1, thermohaline_coeff, &
                              D, gradT, Y_face, conv_vel, mixing_type, ierr)
            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_thermohaline'
               return
            end if
         else if (gradr > grada) then
            if (report) write(*,3) 'call set_semiconvection', k, s% solver_iter
            call set_semiconvection(L, Lambda, m, T, P, Pr, beta, opacity, rho, alpha_semiconvection, &
                                    s% semiconvection_option, cgrav, Cp, gradr, grada, gradL, &
                                    gradL_composition_term, &
                                    gradT, Y_face, conv_vel, D, mixing_type, ierr)
            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_semiconvection'
               return
            end if
         end if
      end if 

      ! If there's too-little mixing to bother, or we hit a bad value, fall back on no mixing.
      if (D%val < s% remove_small_D_limit .or. is_bad(D%val)) then
         if (report) write(*,2) 'D < s% remove_small_D_limit', k, D%val, s% remove_small_D_limit
         mixing_type = no_mixing
         gradT = gradr
         Y_face = gradT - gradL
         conv_vel = 0d0
         D = 0d0
         Gamma = 0d0
      end if
      contains

      subroutine set_superad_reduction()
         Gamma_limit = s% superad_reduction_Gamma_limit
         scale_value1 = s% superad_reduction_Gamma_limit_scale
         scale_value2 = s% superad_reduction_Gamma_inv_scale
         diff_grads_limit = s% superad_reduction_diff_grads_limit
         reduction_limit = s% superad_reduction_limit
         Lrad_div_Ledd = 4d0*crad/3d0*pow4(T)/P*gradT
         Gamma_inv_threshold = 4d0*(1d0-beta)/(4d0-3*beta)

         Gamma_factor = 1d0
         if (gradT > gradL) then
            if (Lrad_div_Ledd > Gamma_limit .or. Lrad_div_Ledd > Gamma_inv_threshold) then
               alfa0 = (gradT-gradL)/diff_grads_limit
               if (alfa0 < 1d0) then
                  diff_grads_factor = -alfa0*alfa0*alfa0*(-10d0 + alfa0*(15d0 - 6d0*alfa0))
               else
                  diff_grads_factor = 1d0
               end if

               Gamma_term = 0d0
               !if (Lrad_div_Ledd > Gamma_limit) then
               !   Gamma_term = Gamma_term + scale_value1*pow2(Lrad_div_Ledd/Gamma_limit-1d0)
               !end if
               !if (Lrad_div_Ledd% val > Gamma_inv_threshold) then
               !   Gamma_term = Gamma_term + scale_value2*pow2(Lrad_div_Ledd/Gamma_inv_threshold-1d0)
               !end if
               if (Lrad_div_Ledd > Gamma_limit) then
                  alfa0 = Lrad_div_Ledd/Gamma_limit-1d0
                  if (alfa0 < 1d0) then
                     Gamma_term = Gamma_term + scale_value1*(0.5d0*alfa0*alfa0)
                  else
                     Gamma_term = Gamma_term + scale_value1*(alfa0-0.5d0)
                  end if
                  !Gamma_term = Gamma_term + scale_value1*pow2(Lrad_div_Ledd/Gamma_limit-1d0)
               end if
               if (Lrad_div_Ledd% val > Gamma_inv_threshold) then
                  alfa0 = Lrad_div_Ledd/Gamma_inv_threshold-1d0
                  if (alfa0 < 1d0) then
                     Gamma_term = Gamma_term + scale_value1*(0.5d0*alfa0*alfa0)
                  else
                     Gamma_term = Gamma_term + scale_value1*(alfa0-0.5d0)
                  end if
                  !Gamma_term = Gamma_term + scale_value2*pow2(Lrad_div_Ledd/Gamma_inv_threshold-1d0)
               end if
               
               if (Gamma_term > 0d0) then
                  Gamma_factor = Gamma_term/pow(beta,0.5d0)*diff_grads_factor
                  Gamma_factor = Gamma_factor + 1d0
                  if (reduction_limit > 1d0) then
                     lambda_limit = 2d0/(reduction_limit-1d0)
                     exp_limit = exp(-lambda_limit*(Gamma_factor-1d0))
                     Gamma_factor = 2d0*(reduction_limit-1d0)*(1d0/(1d0+exp_limit)-0.5d0)+1d0
                  end if
               end if
            end if
         end if 
         if (k /= 0) s% superad_reduction_factor(k) = Gamma_factor% val
         if (Gamma_factor > 1d0) then
            grad_scale = (gradr-gradL)/(Gamma_factor*gradr) + gradL/gradr
            gradr_scaled = grad_scale*gradr
         end if
      end
   end subroutine Get_results

   ! added by PA: modifications to MLT by Bessila et al. due to rotation and/or magnetic field
   subroutine modify_MLT_vars(s, k,  &
        gradL_composition_term, grada,  &
          scale_height, mixing_length_alpha, &
         mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)

      use star_utils
      type (star_info), pointer :: s
      integer, intent(in) :: k
      type(auto_diff_real_star_order1), intent(in) :: grada, scale_height
      real(dp), intent(in) :: gradL_composition_term, mixing_length_alpha
      integer, intent(in) :: mixing_type
      type(auto_diff_real_star_order1) :: gradT, Y_face, conv_vel, D, Gamma
      type(auto_diff_real_star_order1) :: Lambda, gradL, opacity, rho, Cp, T
      integer, intent(out) :: ierr
      
      real(dp):: R0, A, u_tilda, k_tilda, e_tilda, B2
      real(dp), parameter :: tiny = 1d-12
      include 'formats'

      ierr = 0
      ! Check for convective mixing
      if ((mixing_type /= convective_mixing).or.(conv_vel% val <= tiny)) return

      u_tilda = 1.d0
      k_tilda = 1.d0
      e_tilda = 1.d0
      R0 = 0.d0
      A = 0.d0
      Lambda = mixing_length_alpha*scale_height

      ! R0 is the convective rossby number
      ! check for rotation first
      if (s% rotation_flag .and. (s% omega(k) > tiny)) R0 = conv_vel% val / (2* s% omega(k)*Lambda% val)

      ! A is the inverse alfven number 
      if ((trim(s% MLT_modification_option)=='magnetic') .or. (trim(s% MLT_modification_option)=='magnetorotational')) then
            select case (trim(s% B_source))
               case('magnetostrophy') 
                  ! magnetostrophy: lorentz force balances Coriolis; gives maximum B
                  ! modifications to mlt for B field when B is given by magnetostrophy (Astoul et al. 2019)
                  A = sqrt((2* s% omega(k)*Lambda% val)/conv_vel% val)
               case('equipartition') 
                  ! Equipartition: lorentz force balances KE of the fluid; gives minimum B
                  ! modifications to mlt for B field when B is given by Equipartition
                  A = 1.d0
               case('spruit_taylor') 
                  ! use B from spruit taylor dynamo
                  B2 = s% dynamo_B_r(k)* s% dynamo_B_r(k)+s% dynamo_B_phi(k)*s% dynamo_B_phi(k)
                  A = sqrt(B2/conv_vel% val*conv_vel% val*s% rho(k))   
               case default
                  print*, 'Invalid option for magnetic field'
                  ierr = 1
                  return
            end select
      endif
      
      select case (trim(s% MLT_modification_option))
         case('rotation')
            if (R0>tiny) call rotating_MLT(R0, u_tilda, k_tilda, e_tilda,ierr)   
         case('magnetic')
            if (A> tiny) call magnetic_MLT(A, u_tilda, k_tilda,e_tilda)
         case ('magnetorotational') 
            ! Amax = 2.372169276064804 
            ! Amin = -5.690105612981479  
            ! R0_max = 3.1929557402873447 
            ! R0_min = -6.035328219535549 
            if ((R0>tiny) .and. (R0< 1d3))then
               if (A> 1d-6) then
                  call magnetorotational_MLT(R0, A, u_tilda, k_tilda,e_tilda) 
               else
                  ! magnetic field is too small
                  call rotating_MLT(R0, u_tilda, k_tilda, e_tilda,ierr)  
               endif
            else
               ! R0<tiny or rotation is too small
               if (A> tiny) call magnetic_MLT(A, u_tilda, k_tilda,e_tilda)
            endif
         case default
               print*, "invalid MLT_modification_option ", s% MLT_modification_option
               print*, "Use one of: rotation, magnetic or magnetorotational"
               ierr = 1
               return
      end select

      if (ierr /= 0) then 
         print *, "Newton's method gave unphysical root", R0, conv_vel% val, s% omega(k),k
         return
      endif

      if (abs(k_tilda-1.d0)>tiny) then
         ! conv vel from mod MLT
         conv_vel% val = conv_vel% val * u_tilda
         Lambda% val = Lambda% val/k_tilda
         D = conv_vel*Lambda/3d0    ! diffusion coefficient [cm^2/sec]
         !! @param Y_face The superadiabaticity (dlnT/dlnP - grada, output).
         Y_face = Y_face * e_tilda
         if (s% use_Ledoux_criterion) then
            gradL = grada + gradL_composition_term ! Ledoux temperature gradient
         else
            gradL = grada
         end if
         
         gradT = Y_face + gradL
         !  convective efficiency, Gamma from C&G 14.39
         T = get_T_face(s,k)
         opacity = get_kap_face(s,k)
         rho = get_Rho_face(s,k)
         Cp = get_Cp_face(s,k)
         Gamma = Cp*opacity*pow2(rho)*conv_vel*Lambda/(6*crad*clight*pow3(T))
      endif
      
      s% u_tilda(k) = u_tilda
      s% k_tilda(k) = k_tilda
      s% e_tilda(k) = e_tilda
      s% Ainv(k) = A
      s% R0(k) = R0
      contains 

      subroutine rotating_MLT(R0, u_tilda, k_tilda, e_tilda,ierr1)
         real(dp), intent(in) :: R0
         real(dp), intent(out) :: u_tilda, k_tilda,e_tilda
         integer, intent(out) :: ierr1
         real(dp) :: var_s, c, c0, z, z0, sqrt_z

         !the following computation assume value at pole, theta=0
         ierr1 = -1
         var_s = 0.5707277056455107       !s = 2**(1/3)* 3**(1/2) * 5**(-5/6)
         c0 = pow2(5*pi*R0)
         c = c0*pow2(var_s) 
         z0 = 1.357208808297453     !(2/5)**(-1/3) 
         ! Call Newton's method
         z = newton_for_rot(c, z0)
         if (z>0.d0) then
            sqrt_z = sqrt(z)
            u_tilda = 2.041241452319315* var_s/sqrt_z
            k_tilda = 0.6324555320336759*(sqrt_z**3) 
            e_tilda = (c*(z**5)+6*cos2_theta)/(c0*(pow3(z)-1))
            ierr1 = 0
         endif
        
      end subroutine rotating_MLT

      ! Newton's method for root finding
      real(dp) function newton_for_rot(c, initial_guess)
         real(dp), intent(in) :: c, initial_guess
         integer, parameter :: max_iter = 1000
         real(dp), parameter :: tol = 1.0d-6
         real(dp) :: z, z_new, f, f_prime
         integer :: i

         newton_for_rot = -1.d0
         z = initial_guess
         do i = 1, max_iter
            ! Eq. 46 from Augustson & Mathis (2019)
            f = 2.0d0*z**5 - 5.0d0*z**2 - (18*cos2_theta/c)
            f_prime = 10.0d0*z**4 - 10.0d0*z
            z_new = z - f / f_prime
            if (abs(z_new - z) < tol) then
               newton_for_rot = z_new
               return
            end if
            z = z_new
         end do
         
      end function newton_for_rot
        
      subroutine magnetic_MLT(A, uB_tilda, kB_tilda, eB_tilda)
         real(dp), intent(in):: A
         real(dp), intent(out):: uB_tilda, kB_tilda, eB_tilda
         real(dp) :: uB_coeff(0:12), kB_coeff(0:12), eB_coeff(0:12)
         real(dp) :: A_max, A_min, logA

         data uB_coeff / &
               0.16332385d0, -0.92325736d0,  0.43025852d0,  2.47665911d0, -1.58044849d0, -2.85725104d0, &
               1.41369458d0,  1.93787186d0, -0.2781712d0,  -0.86858972d0, -0.50495295d0, -0.2024458d0, &
               -0.044392d0  /

   
         data kB_coeff / &
               0.51279656d0, -0.45128656d0, -1.75581928d0, 1.1755226d0, 2.56699548d0, -0.97659755d0, &
               -2.03805955d0, 0.03682934d0, 0.83321596d0, 0.45234062d0, 0.17654007d0, 0.06572427d0, &
               0.0135241d0 /


         data eB_coeff / &
               0.59612214d0, -0.5259545d0, -2.05943751d0, 1.34350722d0, 3.08785848d0, -1.03236181d0, &
               -2.55051211d0, -0.17526711d0,  1.05975301d0, 0.81448762d0, 0.44832736d0, 0.19021108d0, &
               0.04120569d0 /


         uB_tilda = 1.d0
         kB_tilda = 1.d0
         eB_tilda = 1.d0

         logA = log10(A)

         A_min = 0.12228215861581715d0
         A_max = 14.608708876567624d0

         if (A>=A_min .and. A<=A_max) then
            uB_tilda = power_series(uB_coeff,logA)
            uB_tilda  = 10**(uB_tilda)

            kB_tilda = power_series(kB_coeff,logA)
            kB_tilda = 10**(kB_tilda)
         elseif(A>A_max)then
            uB_tilda = exp(0.3740318976227641d0) * A**(-1.0003210331452213d0)
            kB_tilda = exp(-0.8946001752309051d0) * A**(0.9974494585937763d0)
         endif

         A_min = 0.10156236866058523d0
         A_max = 14.480987830804617d0

         if (A>=A_min .and. A<=A_max) then
            eB_tilda = power_series(eB_coeff,logA)
            eB_tilda  = 10**(eB_tilda)
         elseif(A>A_max)then
            eB_tilda = exp(-1.7555706747837518d0) * A**(1.9934427513511537d0)
         endif
      end subroutine magnetic_MLT

      real(dp) function power_series(y,x)
         real(dp), intent(in) :: y(0:12), x
         real(dp) :: sum
         integer  :: i
        
         sum = y(0)
         do i = 1, 12
            sum = sum * x + y(i)
         end do
         power_series = sum

         ! coeff[0]*x**(12) + coeff[1]*x**(11) + ... + coeff[11]*x + coeff[12]
      end function power_series

      subroutine magnetorotational_MLT(R0, A, u_tilda, k_tilda,e_tilda)

         real(dp),intent(in) :: R0, A
         real(dp), intent(out) :: u_tilda, k_tilda, e_tilda

         integer :: i
         real(dp) :: val(3)
         real(dp), pointer:: F(:), X(:), Y(:)

         !Rossby_grid
         call get_grid_ptr(4,X)
         ! Alfven_grid
         call get_grid_ptr(5,Y)

         do i = 1,3
            call get_grid_ptr(i,F)
            val(i) = iwd_radius(X,Y, F,log10(R0),log10(A))
            nullify(F)
         end do

         u_tilda = 10**val(1)
         k_tilda = 10**val(2)
         e_tilda = 10**val(3)
         nullify(X,Y)

      end subroutine magnetorotational_MLT

      function iwd_radius(x, y, f, x_val, y_val) result(f_val)
         real(dp), intent(in) :: x(:), y(:), f(:)
         real(dp), intent(in) :: x_val, y_val
         real(dp) :: f_val

         integer :: n, i, j, k, min_index
         real(dp) :: d2, w, dx, dy, total_w, weighted_sum
         real(dp) :: power, radius2, eps2, min_d

         power = 3
         radius2 = 0.01d0
         eps2 = 1d-6

         min_d = huge(0.0d0)    !largest float
         min_index = 0
         n  = size(x)
         f_val = 0.0d0
         total_w = 0.0d0
         weighted_sum = 0.0d0
         do k = 1, n
            dx = x(k) - x_val
            dy = y(k) - y_val
            d2 = dx**2 + dy**2
            if (d2 <= radius2) then
               ! distance is too small
               if (d2 < eps2) then
                  f_val = f(k)
                  return
               endif
               w = 1.0d0 / (sqrt(d2)**power)
               weighted_sum = weighted_sum + w * f(k)
               total_w = total_w + w
            elseif (d2<min_d) then
               min_d = d2
               min_index = k
            end if
         end do
         if (total_w > 0) then
            f_val = weighted_sum / total_w
         else
            f_val = f(min_index)
         endif
         
      end function iwd_radius

      end subroutine modify_MLT_vars 

subroutine get_grid_ptr(i,grid_ptr)
      integer, intent(in):: i
         real(dp), dimension(:), pointer :: grid_ptr

          select case(i)
               case(1)
                grid_ptr => vitesse_tilde_grid
               case(2)
                grid_ptr => k_tilde_grid
               case(3)
                grid_ptr => eps_tilde_grid
               case(4)
                grid_ptr => rossby_grid   
               case(5)
                grid_ptr => alfven_grid   
            end select
      end subroutine get_grid_ptr

      subroutine read_data_for_RMMLT(ierr)
         use const_def, only: mesa_data_dir

         character (len=256) :: filename
         integer, intent(out) :: ierr
         integer :: iounit

         filename  = trim(mesa_data_dir)//'/MLT_data/rossby_grid.bin'
         iounit = alloc_iounit(ierr); if (ierr /= 0) return
         open(unit=iounit, file=trim(filename), status='old', access='stream', form='unformatted')
         read(iounit) rossby_grid
         close(iounit)
         call free_iounit(iounit)

         filename  = trim(mesa_data_dir)//'/MLT_data/alfven_grid.bin'
         iounit = alloc_iounit(ierr); if (ierr /= 0) return
         open(unit=iounit, file=trim(filename), status='old', access='stream', form='unformatted')
         read(iounit) alfven_grid
         close(iounit)
         call free_iounit(iounit)

         filename  = trim(mesa_data_dir)//'/MLT_data/vitesse_tilde_grid.bin'
         iounit = alloc_iounit(ierr); if (ierr /= 0) return
         open(unit=iounit, file=trim(filename), status='old', access='stream', form='unformatted')
         read(iounit) vitesse_tilde_grid
         close(iounit)
         call free_iounit(iounit)

         filename  = trim(mesa_data_dir)//'/MLT_data/k_tilde_grid.bin'
         iounit = alloc_iounit(ierr); if (ierr /= 0) return
         open(unit=iounit, file=trim(filename), status='old', access='stream', form='unformatted')
         read(iounit) k_tilde_grid
         close(iounit)
         call free_iounit(iounit)

         filename  = trim(mesa_data_dir)//'/MLT_data/eps_tilde_grid.bin'
         iounit = alloc_iounit(ierr); if (ierr /= 0) return
         open(unit=iounit, file=trim(filename), status='old', access='stream', form='unformatted')
         read(iounit) eps_tilde_grid
         close(iounit)
         call free_iounit(iounit)

      end subroutine read_data_for_RMMLT
  
end module turb_support
