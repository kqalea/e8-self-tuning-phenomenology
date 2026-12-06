module

public import E8Core.Link1_MinamiKomatsu
public import E8Core.Rings.GoldenInt
public import E8Core.Link2_E8LatticeD6
public import E8Core.Link3_IcosahedronK4
public import E8Core.Link4_CliffordDW
public import E8Core.Link5_QuantumEntropy
public import E8Core.Link6_AxiomIVSelfTuning
public import E8Core.Link7_PS3Generation
public import E8Core.Link8_A5AndDualWall
public import E8Core.LogBridge

/-! # Audit — `#print axioms` for every public theorem of the formalisation chain.

The `verify_lean.sh` gate parses this output and requires every dependency set to lie inside a
subset of `{propext, Classical.choice, Quot.sound}`. -/

public section

/- E8Core.Link1 -/
#print axioms E8Core.Link1.Delta_eq_one_sub
#print axioms E8Core.Link1.Delta_eq_cj_sq_sub_si_sq
#print axioms E8Core.Link1.Delta_eq_ci_sq_sub_sj_sq
#print axioms E8Core.Link1.fg_EE_coeff_zero
#print axioms E8Core.Link1.fg_BB_coeff_zero
#print axioms E8Core.Link1.fg_EB_coeff
#print axioms E8Core.Link1.fg_BE_coeff
#print axioms E8Core.Link1.mk_general
#print axioms E8Core.Link1.mk_no_intrinsic_EB
#print axioms E8Core.Link1.dipole_cleared
#print axioms E8Core.Link1.d353_independent
#print axioms E8Core.Link1.co_probe_cleared
#print axioms E8Core.Link1.canonical_sin4psi_bounded

/- E8Core.Rings -/
#print axioms E8Core.Rings.phi_sq
#print axioms E8Core.Rings.phi_sq_pow
#print axioms E8Core.Rings.phi_ne_zero
#print axioms E8Core.Rings.phi_ne_one
#print axioms E8Core.Rings.phi_neg_sq
#print axioms E8Core.Rings.phi_four

/- E8Core.Link3 -/
#print axioms E8Core.Link3.icosa_k4
#print axioms E8Core.Link3.cube_axis
#print axioms E8Core.Link3.cube_diag
#print axioms E8Core.Link3.cube_gap
#print axioms E8Core.Link3.cube_gap_pos
#print axioms E8Core.Link3.perms_nodup
#print axioms E8Core.Link3.Ih_card
#print axioms E8Core.Link3.g3p_mem
#print axioms E8Core.Link3.g5p_mem
#print axioms E8Core.Link3.gNp_mem
#print axioms E8Core.Link3.Ih_closed_g3
#print axioms E8Core.Link3.Ih_closed_g5
#print axioms E8Core.Link3.Ih_closed_gN
#print axioms E8Core.Link3.Ih_iso

/- E8Core.Link2 -/
#print axioms E8Core.Link2.G_symm
#print axioms E8Core.Link2.G_diag
#print axioms E8Core.Link2.G_form
#print axioms E8Core.Link2.G_even
#print axioms E8Core.Link2.G_det
#print axioms E8Core.Link2.G_minor1
#print axioms E8Core.Link2.G_minor2
#print axioms E8Core.Link2.G_minor3
#print axioms E8Core.Link2.G_minor4
#print axioms E8Core.Link2.G_minor5
#print axioms E8Core.Link2.G_minor6
#print axioms E8Core.Link2.G_minor7
#print axioms E8Core.Link2.G_minor8
#print axioms E8Core.Link2.D6_perp_iff
#print axioms E8Core.Link2.D6_perp_minimal
#print axioms E8Core.Link2.int_sq_pair
#print axioms E8Core.Link2.mem_halfIntRoots
#print axioms E8Core.Link2.mem_intRoots
#print axioms E8Core.Link2.dot_self
#print axioms E8Core.Link2.odd_sq_ge_one
#print axioms E8Core.Link2.sq_one_eq
#print axioms E8Core.Link2.odd_case
#print axioms E8Core.Link2.pairRoot_swap
#print axioms E8Core.Link2.even_case
#print axioms E8Core.Link2.int_case
#print axioms E8Core.Link2.half_case
#print axioms E8Core.Link2.root_completeness

/- E8Core.Link4 -/
#print axioms E8Core.Link4.beta_sq
#print axioms E8Core.Link4.gamma5_sq
#print axioms E8Core.Link4.beta_gamma5_anticomm
#print axioms E8Core.Link4.alpha0_beta
#print axioms E8Core.Link4.alpha1_beta
#print axioms E8Core.Link4.alpha2_beta
#print axioms E8Core.Link4.alpha0_sq
#print axioms E8Core.Link4.alpha1_sq
#print axioms E8Core.Link4.alpha2_sq
#print axioms E8Core.Link4.alpha01_anticomm
#print axioms E8Core.Link4.alpha02_anticomm
#print axioms E8Core.Link4.alpha12_anticomm
#print axioms E8Core.Link4.gamma5_alpha0
#print axioms E8Core.Link4.gamma5_alpha1
#print axioms E8Core.Link4.gamma5_alpha2
#print axioms E8Core.Link4.alpha5_beta
#print axioms E8Core.Link4.alpha5_alpha0
#print axioms E8Core.Link4.alpha5_alpha1
#print axioms E8Core.Link4.alpha5_alpha2
#print axioms E8Core.Link4.alpha5_sq
#print axioms E8Core.Link4.ii_mul_neg
#print axioms E8Core.Link4.alpha5_eq
#print axioms E8Core.Link4.B3_conj
#print axioms E8Core.Link4.B3_not_naive
#print axioms E8Core.Link4.B3_not_naive_real
#print axioms E8Core.Link4.kaplan_recurrence
#print axioms E8Core.Link4.psi_right
#print axioms E8Core.Link4.psi_left
#print axioms E8Core.Link4.psi_decay_right
#print axioms E8Core.Link4.psi_decay_left
#print axioms E8Core.Link4.d1_two_hop_iff

/- E8Core.Link5 -/
#print axioms E8Core.Link5.flat_scalar_value
#print axioms E8Core.Link5.flat_dirac_value
#print axioms E8Core.Link5.flat_weyl_value
#print axioms E8Core.Link5.flat_vector_two_pol
#print axioms E8Core.Link5.flat_vector_with_edge
#print axioms E8Core.Link5.flat_graviton_value
#print axioms E8Core.Link5.cBH_pure_gravity
#print axioms E8Core.Link5.cBH_singlet
#print axioms E8Core.Link5.cBH_increment_scalar
#print axioms E8Core.Link5.cBH_increment_dirac
#print axioms E8Core.Link5.cBH_increment_vector
#print axioms E8Core.Link5.cBH_astrophysical
#print axioms E8Core.Link5.cBH_standard_model
#print axioms E8Core.Link5.cBH_add_scalar
#print axioms E8Core.Link5.cBH_add_dirac
#print axioms E8Core.Link5.cBH_add_vector
#print axioms E8Core.Link5.cBH_pure_gravity_pos
#print axioms E8Core.Link5.flat_order

/- E8Core.Link6 -/
#print axioms E8Core.Link6.rhoVac_neg_of_nonpos
#print axioms E8Core.Link6.rhoVac_eq_zero_iff
#print axioms E8Core.Link6.condensation_unique
#print axioms E8Core.Link6.eVac_at_xZero
#print axioms E8Core.Link6.eVac_strict_min
#print axioms E8Core.Link6.chiInv_at_xZero_pos
#print axioms E8Core.Link6.chiInv_pos_iff
#print axioms E8Core.Link6.spinodal_cube_iff
#print axioms E8Core.Link6.sqrt_six_eq
#print axioms E8Core.Link6.two_div_sqrt_six
#print axioms E8Core.Link6.bracket
#print axioms E8Core.Link6.frame_Kdot
#print axioms E8Core.Link6.jordan_einstein_constraint

/- E8Core.Link8 -/
#print axioms E8Core.Link8.ew_det_zero
#print axioms E8Core.Link8.photon_massless
#print axioms E8Core.Link8.photon_Z_orthogonal
#print axioms E8Core.Link8.Z_mass
#print axioms E8Core.Link8.rho_eq_one
#print axioms E8Core.Link8.omega_four
#print axioms E8Core.Link8.omega_five
#print axioms E8Core.Link8.omega_six
#print axioms E8Core.Link8.cube_sum_zero
#print axioms E8Core.Link8.z3_general
#print axioms E8Core.Link8.z3_sum_one
#print axioms E8Core.Link8.z3_sum_two
#print axioms E8Core.Link8.z3_sum_three
#print axioms E8Core.Link8.kick_cancel
#print axioms E8Core.Link8.drift_invariant

/- E8Core.Link8.1 -/
#print axioms E8Core.Link8.gr1_U_sq
#print axioms E8Core.Link8.gr1_U_det
#print axioms E8Core.Link8.gr1_S0_sq
#print axioms E8Core.Link8.gr1_S_sq
#print axioms E8Core.Link8.gr1_SU_comm
#print axioms E8Core.Link8.gr1_S0_eig1
#print axioms E8Core.Link8.gr1_S_eig1
#print axioms E8Core.Link8.gr1_sin_sq
#print axioms E8Core.Link8.gr1_tan

/- E8Core.Link7 -/
#print axioms E8Core.Link7.sm_nF
#print axioms E8Core.Link7.sm_nScal
#print axioms E8Core.Link7.sm_b1
#print axioms E8Core.Link7.sm_b2
#print axioms E8Core.Link7.sm_b3
#print axioms E8Core.Link7.sm_B11
#print axioms E8Core.Link7.sm_B12
#print axioms E8Core.Link7.sm_B13
#print axioms E8Core.Link7.sm_B21
#print axioms E8Core.Link7.sm_B22
#print axioms E8Core.Link7.sm_B23
#print axioms E8Core.Link7.sm_B31
#print axioms E8Core.Link7.sm_B32
#print axioms E8Core.Link7.sm_B33
#print axioms E8Core.Link7.ps3_nF
#print axioms E8Core.Link7.ps3_nScal
#print axioms E8Core.Link7.ps3_b4c
#print axioms E8Core.Link7.ps3_b2L
#print axioms E8Core.Link7.ps3_b2R
#print axioms E8Core.Link7.ps3_nF_three
#print axioms E8Core.Link7.ps3_nB
#print axioms E8Core.Link7.generation_sandwich
#print axioms E8Core.Link7.ps2_excluded
#print axioms E8Core.Link7.mssm_excluded

/- E8Core.LogBridge -/
#print axioms E8Core.LogBridge.spinodal_ratio_exact
#print axioms E8Core.LogBridge.spinodal_ratio_bracket
#print axioms E8Core.LogBridge.b4c_at_three
#print axioms E8Core.LogBridge.b2L_at_three
#print axioms E8Core.LogBridge.b2R_at_three
#print axioms E8Core.LogBridge.b4c_bracket
#print axioms E8Core.LogBridge.b2R_bracket
#print axioms E8Core.LogBridge.sqrt5_bounds
#print axioms E8Core.LogBridge.golden_bracket
#print axioms E8Core.LogBridge.golden_eq_inv_phi
#print axioms E8Core.LogBridge.roots_total
#print axioms E8Core.LogBridge.a5_order_bracket
#print axioms E8Core.LogBridge.ih_order_bracket

end
