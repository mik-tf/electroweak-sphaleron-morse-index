/-
  AxiomsCheck.lean

  Prints the exact kernel axioms of every major theorem in Sphaleron (including
  the root re-export `Sphaleron.main_morse_index_one`) to prove zero custom
  axioms and zero sorryAx.
-/
import Sphaleron

#print axioms Sphaleron.comm_twoT_01
#print axioms Sphaleron.comm_twoT_twoR
#print axioms Sphaleron.higgs_gf_identity
#print axioms Sphaleron.custodial_vac_cancel
#print axioms Sphaleron.custodial_cov_deriv_vac
#print axioms Sphaleron.higgs_Tperp_sq_eq_half
#print axioms Sphaleron.gauge_Tperp_le_two
#print axioms Sphaleron.block_dims_sum
#print axioms Sphaleron.max_block_dim_le_seven
#print axioms Sphaleron.Q_k0e_exact
#print axioms Sphaleron.Q_k0o_exact
#print axioms Sphaleron.Q_k1e_exact
#print axioms Sphaleron.Q_k1o_exact
#print axioms Sphaleron.Q_k2e_exact
#print axioms Sphaleron.translation_zero_mode_components
#print axioms Sphaleron.tail_margin_K5_int
#print axioms Sphaleron.OrderedRing.tail_threshold_all_K_ge_5
#print axioms Sphaleron.OrderedRing.reverse_triangle_quad
#print axioms Sphaleron.GhostSplitData.kernel_eq_phys
#print axioms Sphaleron.GhostSplitData.neg_mode_projects_neg
#print axioms Sphaleron.GhostSplitData.neg_subspace_injective
#print axioms Sphaleron.codim_one_no_2d_neg_subspace
#print axioms Sphaleron.inverse_riccati_crossing_positive
#print axioms Sphaleron.block_counts_exact
#print axioms Sphaleron.sphaleron_morse_index_one
#print axioms Sphaleron.main_morse_index_one
