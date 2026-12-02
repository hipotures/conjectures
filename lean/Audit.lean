import ErdosGyarfas
import StructuredMM
import OctonionMM

/-! Axiom audit: run `python3 scripts/check_axioms.py` from the repository root. -/

#print axioms ErdosGyarfas.liftGraph_cycle_dichotomy
#print axioms ErdosGyarfas.liftGraph_no_cycle
#print axioms ErdosGyarfas.liftGraph_minDeg3
#print axioms ErdosGyarfas.liftGraph_isCubic
#print axioms ErdosGyarfas.f_delta3_4_le_73
#print axioms ErdosGyarfas.f_delta3_4_le_73_alt
#print axioms ErdosGyarfas.f_cubic_5_le_370
#print axioms ErdosGyarfas.f_delta3_5_le_345
#print axioms ErdosGyarfas.f_cubic_6_4packing
#print axioms ErdosGyarfas.f_cubic_6_4packing_N2048
#print axioms ErdosGyarfas.tc_double_counting_eq
#print axioms ErdosGyarfas.tc_double_counting_bound
#print axioms ErdosGyarfas.tc_cubic_a15_ge_18
#print axioms ErdosGyarfas.tc_delta3_a15_ge_14
#print axioms ErdosGyarfas.tc_delta3_a15_15_c7_le_3
#print axioms ErdosGyarfas.tc_delta3_a15_ge_16_order_ge_346
#print axioms ErdosGyarfas.tc_delta3_lt_345_cases
#print axioms ErdosGyarfas.tc_slack_card_sound
#print axioms ErdosGyarfas.tc_slack_card_n354_cubic
#print axioms ErdosGyarfas.tc_slack_card_n338_delta3
#print axioms ErdosGyarfas.tc_slack_card_n362_cubic
#print axioms ErdosGyarfas.tc_slack_card_mixed3_delta3
#print axioms ErdosGyarfas.f_cubic_6_source_8packing
#print axioms ErdosGyarfas.f_cubic_6_source_8packing_N702_S4
#print axioms ErdosGyarfas.cage310_1_certified
#print axioms ErdosGyarfas.cage310_2_certified
#print axioms ErdosGyarfas.cage310_3_certified
#print axioms ErdosGyarfas.k3_g16_n702_bipartite
#print axioms ErdosGyarfas.k3_g16_n702_girth16
#print axioms ErdosGyarfas.f_cubic_6_le_10498
#print axioms ErdosGyarfas.bipartite_cycle_even
#print axioms ErdosGyarfas.bipartite_no_c4_c8_dichotomy
#print axioms ErdosGyarfas.CubicBipConfig.toGraph_no_C4
#print axioms ErdosGyarfas.CubicBipConfig.check_c6_witness_sound
#print axioms ErdosGyarfas.CubicBipConfig.check_c8_witness_sound
#print axioms ErdosGyarfas.CubicBipConfig.check_c16_witness_sound
#print axioms ErdosGyarfas.CubicBipConfig.c6_two_orbit_dichotomy
#print axioms ErdosGyarfas.CubicBipConfig.girth10_moore_tree_62
#print axioms ErdosGyarfas.liftGraph_is2Connected
#print axioms ErdosGyarfas.f_cubic_4_le_78
#print axioms ErdosGyarfas.pet73v1_is2Connected
#print axioms ErdosGyarfas.pet73v2_is2Connected
#print axioms ErdosGyarfas.tc345_is2Connected
#print axioms ErdosGyarfas.tc370_is2Connected

#print axioms StructuredMM.st6_rank_le_56
#print axioms StructuredMM.wt6_rank_le_68
#print axioms StructuredMM.kt6_rank_le_57
#print axioms StructuredMM.ut6_rank_le_49
#print axioms StructuredMM.uu6_rank_le_50
#print axioms StructuredMM.wt5_rank_le_41
#print axioms StructuredMM.kt6_rank_le_55
#print axioms StructuredMM.kk5_rank_le_45
#print axioms StructuredMM.uw5_rank_le_53
#print axioms StructuredMM.ss5_rank_le_58
#print axioms StructuredMM.ww5_rank_le_66
#print axioms StructuredMM.sw5_rank_le_60
#print axioms StructuredMM.sw4_rank_le_33
#print axioms StructuredMM.T_gt_eq_TP_ug
#print axioms StructuredMM.ug_gt_same_length
#print axioms StructuredMM.kg_le_wg
#print axioms StructuredMM.kk_le_ww
#print axioms StructuredMM.dropL_le
#print axioms StructuredMM.dropR_le
#print axioms OctonionMM.oct_rank_le_25
#print axioms OctonionMM.oct_rank_le_30
#print axioms OctonionMM.oct_rank_le_21_mod3
#print axioms OctonionMM.oct_r24_certificate
#print axioms OctonionMM.oct_r24_two_unit
#print axioms OctonionMM.R24.norm_omul
#print axioms OctonionMM.R24.S3_aut
