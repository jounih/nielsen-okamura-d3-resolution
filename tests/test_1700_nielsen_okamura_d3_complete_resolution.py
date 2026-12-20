"""Regression tests for Probe 1700: Nielsen–Okamura Conjecture 9.1 in d = 3."""

from __future__ import annotations

import importlib


def test_theorem_a_fast_exact_z_certificates():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_theorem_a_orbit_rigidity(include_full_6var=False)
    assert res["axial_certs_count"] == 9
    assert res["tpq_certs_count"] == 24
    assert res["total_exact_z_identities"] == 33
    assert res["t_fifth_rank"] == 29
    assert res["t_fifth_yq"] == 8820


def test_split_dipole_q1_q2_full_rank_and_row0_kill():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_split_dipole_q1_q2()
    assert res["det_a_29x29"] == "-20616183182209843200*k**8"
    assert res["row0_zero"] is True
    assert res["q0_int"] == 12


def test_weighted_degree_bound_and_c_iso_harmonic_curve():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_weighted_degree_bound_and_c_iso()
    assert res["weighted_degree_bound"] == 2865
    assert res["c_iso_mod_10007_irreducible_deg10"] is True
    assert res["c_iso_nullity_at_h0"] == 6
    assert res["c_iso_isotropic_normal"] == [5268, 2650, 1]


def test_c_iso_gamma_field_and_complete_splitting_prime():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_c_iso_gamma_field_isomorphism()
    assert res["h10_max_coeff"] == 260
    assert res["f10_of_U0_mod_h10_zero"] is True
    assert res["p_split"] == 33595469
    assert res["f10_linear_roots_count"] == 10
    assert res["h10_linear_roots_count"] == 10


def test_char0_T_pmi_15_exact_Qi_certificate():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_char0_T_pmi_15_over_Qi()
    assert res["order_ideal_mons"] == 377
    assert res["exact_Qi_dual_nullity"] == 25
    assert res["exact_Qi_torsion_lower_bound"] == 15


def test_key_fibers_and_fiber_lifting_joint_eigenspaces():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    fib = p1700.verify_key_fibers()
    assert fib["boundary_W0_dim_affine"] == (35, 5)
    assert fib["accidental_4288_dim_affine"] == (35, 5)
    assert fib["c_iso_7276_dim_affine"] == (70, 5)
    assert fib["t_pmi_3501_dim_affine"] == (38, 8)
    lift = p1700.verify_fiber_lifting_joint_eigenspaces()
    assert lift["T_pmi_on_L1"]["unique_point"] is True
    assert lift["T_pmi_on_L1"]["joint_eigenspace_dim"] == 2
    assert lift["T_emb_on_L1"]["unique_point"] is True
    assert lift["T_emb_on_L1"]["joint_eigenspace_dim"] == 2


def test_c_iso_r0_eq_4_mod_p_split():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_c_iso_r0_eq_4_mod_p_split()
    assert res["p_split"] == 33595469
    assert res["basepoint_L1"] == [4672684, 14018059]
    assert res["P1_h_mod_p"] != 0 and res["P2_h_mod_p"] != 0
    assert res["T_cubic_deg"] == 3 and res["T_cubic_squarefree_and_finite"] is True
    assert res["Harm_gram_deg_squarefree"] == (5, True)
    assert res["Harm_bin_deg_squarefree"] == (10, True)
    assert res["shared_gcd_deg"] == 1
    assert res["char0_r0_upper_bound"] == 4


def test_mod_10007_minors_and_unit_pivots():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_mod_10007_minors_and_unit_pivots()
    assert res["unit_pivot_block_sizes"] == [45, 180, 450, 900, 1575, 2520]
    assert res["deg_D1_L1"] == 2865
    assert res["deg_gcd_D1_D2"] == 1455
    assert res["accidental_factor"] == "U + 5719"
    assert res["D3_at_4288_2864"] == 7668
    assert res["deg_gcd_D1_D2_D3"] == 1454


def test_five_curve_H_sneaky_exclusions():
    p1700 = importlib.import_module("analysis.1700_nielsen_okamura_d3_complete_resolution")
    res = p1700.verify_five_curve_H_sneaky_exclusions()
    assert res["all_5_eliminants_irred_and_coprime"] is True
    assert res["Q1_Q2_smooth_fibers_dim_affine"] == [(36, 6), (36, 6)]
    assert res["T_emb_normal_rank"] == 5
    assert res["T_emb_deg2_normal_minors_rank"] == 10
    assert res["T_emb_all_14_quad_minors_rank"] == 14
    assert res["T_emb_full_Z7_20_quad_minors_rank"] == 18
    tpmi = res["T_pmi_exact_Qi_right_inverse_certs"]
    assert tpmi["regime_A_exponents"] == {"dt": 4, "du": 2, "w1": 6, "w2": 6}
    assert tpmi["regime_B_dk_exponents"] == {"dt": 2, "du": 2, "w1": 3, "w2": 3}
    ciso = res["C_iso_exact_Q_certs"]
    assert ciso["h5_nilpotent_Q0"]["nilpotent_Q_slots"] == 185
    assert ciso["Harm_gram_rank"] == 30 and ciso["Harm_bin_rank"] == 30
