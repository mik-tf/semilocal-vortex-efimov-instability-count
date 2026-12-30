/-
  Prüfer Phase Derivative, Transformed Quadratic Form, and Logarithmic Efimov
  Instability Counting Inequality for the 2D Semilocal Vortex.
  Zero Mathlib dependency; pure Lean 4.36.0.
-/
import SemilocalVortex.AlgebraicIdentities

namespace SemilocalVortex

/-- Transformed effective potential identity for u = f * v:
    (n - a)^2 - ((n^2 - k^2) - 2*(n - k)*a) = (k - a)^2. -/
theorem transformed_potential_identity {R : Type} (F : OrderedFieldOps R) (n k a : R) :
    F.sub (F.mul (F.sub n a) (F.sub n a))
          (F.sub (F.sub (F.mul n n) (F.mul k k))
                 (F.mul (ofNat F 2) (F.mul (F.sub n k) a))) =
      F.mul (F.sub k a) (F.sub k a) := by
  have h1 : F.sub (F.mul (F.sub n a) (F.sub n a)) (F.mul (F.sub k a) (F.sub k a)) =
      F.mul (F.sub n k) (F.sub (F.add n k) (F.mul (ofNat F 2) a)) :=
    channel_sq_diff_identity F n k a
  have h2 : F.mul (F.sub n k) (F.sub (F.add n k) (F.mul (ofNat F 2) a)) =
      F.sub (F.sub (F.mul n n) (F.mul k k))
            (F.mul (ofNat F 2) (F.mul (F.sub n k) a)) := by
    rw [F.sub_eq (F.add n k), F.left_distrib, ← sq_diff_factor F n k,
        F.mul_neg, F.mul_comm (F.sub n k) (F.mul (ofNat F 2) a),
        F.mul_assoc (ofNat F 2) a (F.sub n k), F.mul_comm a (F.sub n k), ← F.sub_eq]
  rw [← h2, ← h1, sub_sub_self_left]

/-- Trigonometric cross bound |2 * S * C| <= 1 whenever S^2 + C^2 = 1:
    derived from (S - C)^2 >= 0 and (S + C)^2 >= 0. -/
theorem two_sin_cos_le_one {R : Type} (F : OrderedFieldOps R) {S C : R}
    (h_pyth : F.add (F.mul S S) (F.mul C C) = F.one) :
    F.le (F.mul (ofNat F 2) (F.mul S C)) F.one ∧
    F.le (F.neg F.one) (F.mul (ofNat F 2) (F.mul S C)) := by
  have h_sub_sq : F.le F.zero (F.mul (F.sub S C) (F.sub S C)) := F.sq_nonneg _
  have h_add_sq : F.le F.zero (F.mul (F.add S C) (F.add S C)) := F.sq_nonneg _
  have h_sub_exp : F.mul (F.sub S C) (F.sub S C) =
      F.sub F.one (F.mul (ofNat F 2) (F.mul S C)) := by
    rw [F.sub_eq, F.left_distrib, F.right_distrib, F.right_distrib,
        F.neg_mul, F.mul_neg, F.neg_mul, F.mul_neg, F.neg_neg, F.mul_comm C S]
    have h4 : F.add (F.add (F.mul S S) (F.neg (F.mul S C)))
                    (F.add (F.neg (F.mul S C)) (F.mul C C)) =
        F.add (F.add (F.mul S S) (F.mul C C))
              (F.add (F.neg (F.mul S C)) (F.neg (F.mul S C))) :=
      add_four_swap24 F (F.mul S S) (F.neg (F.mul S C)) (F.neg (F.mul S C)) (F.mul C C)
    rw [h4, h_pyth, ← neg_add, ← mul_two_eq_add, ← F.sub_eq]
  have h_add_exp : F.mul (F.add S C) (F.add S C) =
      F.add F.one (F.mul (ofNat F 2) (F.mul S C)) := by
    rw [F.left_distrib, F.right_distrib, F.right_distrib, F.mul_comm C S]
    have h4 : F.add (F.add (F.mul S S) (F.mul S C)) (F.add (F.mul S C) (F.mul C C)) =
        F.add (F.add (F.mul S S) (F.mul C C)) (F.add (F.mul S C) (F.mul S C)) :=
      add_four_swap24 F (F.mul S S) (F.mul S C) (F.mul S C) (F.mul C C)
    rw [h4, h_pyth, ← mul_two_eq_add]
  rw [h_sub_exp] at h_sub_sq
  rw [h_add_exp] at h_add_sq
  constructor
  · exact le_of_sub_nonneg F h_sub_sq
  · have h_ge := F.add_le_add_left (F.neg F.one) h_add_sq
    rw [F.add_zero, ← F.add_assoc, F.add_comm (F.neg F.one) F.one, F.add_neg, F.zero_add] at h_ge
    exact h_ge

/-- S^2 <= 1 whenever S^2 + C^2 = 1. -/
theorem sin_sq_le_one {R : Type} (F : OrderedFieldOps R) {S C : R}
    (h_pyth : F.add (F.mul S S) (F.mul C C) = F.one) :
    F.le (F.mul S S) F.one := by
  apply le_of_sub_nonneg F
  have h_c2 : F.le F.zero (F.mul C C) := F.sq_nonneg C
  have h_eq : F.sub F.one (F.mul S S) = F.mul C C := by
    rw [← h_pyth, F.sub_eq, F.add_comm (F.mul S S) (F.mul C C),
        F.add_assoc, F.add_neg, F.add_zero]
  rw [h_eq]
  exact h_c2

/-- Exact Prüfer phase derivative identity:
    If v = rho * S, v_s = mu * rho * C, S^2 + C^2 = 1, rho != 0, mu != 0, and
      v_ss = -2 * q * v_s - (mu^2 - 2*(n - k)*a) * v,
    then
      theta_s := (v_s^2 / mu - v * v_ss / mu) / rho^2
               = mu + 2 * q * S * C - (2 * (n - k) * a / mu) * S^2. -/
theorem prufer_phase_derivative_identity {R : Type} (F : OrderedFieldOps R)
    (v vs vss rho S C mu q n k a : R)
    (h_rho : rho ≠ F.zero) (h_mu : mu ≠ F.zero)
    (h_pyth : F.add (F.mul S S) (F.mul C C) = F.one)
    (h_v : v = F.mul rho S)
    (h_vs : vs = F.mul mu (F.mul rho C))
    (h_vss : vss = F.sub (F.neg (F.mul (ofNat F 2) (F.mul q vs)))
                         (F.mul (F.sub (F.mul mu mu) (F.mul (ofNat F 2) (F.mul (F.sub n k) a))) v)) :
    let theta_s := F.div (F.sub (F.div (F.mul vs vs) mu) (F.div (F.mul v vss) mu))
                         (F.mul rho rho)
    let rhs := F.sub (F.add mu (F.mul (ofNat F 2) (F.mul q (F.mul S C))))
                     (F.mul (F.div (F.mul (ofNat F 2) (F.mul (F.sub n k) a)) mu) (F.mul S S))
    theta_s = rhs := by
  dsimp only
  let rho2 := F.mul rho rho
  let two := ofNat F 2
  let K := F.mul two (F.mul (F.sub n k) a)
  have h_rho2_nz : rho2 ≠ F.zero := by
    intro h0
    rcases F.mul_eq_zero_iff h0 with hr | hr <;> exact h_rho hr
  have h_vs2_div : F.div (F.mul vs vs) mu = F.mul mu (F.mul rho2 (F.mul C C)) := by
    rw [h_vs]
    have h_rc2 : F.mul (F.mul rho C) (F.mul rho C) = F.mul rho2 (F.mul C C) := by
      calc F.mul (F.mul rho C) (F.mul rho C)
          = F.mul rho (F.mul C (F.mul rho C)) := F.mul_assoc _ _ _
        _ = F.mul rho (F.mul (F.mul rho C) C) := by rw [F.mul_comm C (F.mul rho C)]
        _ = F.mul rho (F.mul rho (F.mul C C)) := by rw [F.mul_assoc rho C C]
        _ = F.mul rho2 (F.mul C C) := (F.mul_assoc rho rho (F.mul C C)).symm
    have h_eq : F.mul (F.mul mu (F.mul rho C)) (F.mul mu (F.mul rho C)) =
        F.mul (F.mul mu (F.mul rho2 (F.mul C C))) mu := by
      calc F.mul (F.mul mu (F.mul rho C)) (F.mul mu (F.mul rho C))
          = F.mul mu (F.mul (F.mul rho C) (F.mul mu (F.mul rho C))) := F.mul_assoc _ _ _
        _ = F.mul mu (F.mul (F.mul mu (F.mul rho C)) (F.mul rho C)) := by
            rw [F.mul_comm (F.mul rho C) (F.mul mu (F.mul rho C))]
        _ = F.mul mu (F.mul mu (F.mul (F.mul rho C) (F.mul rho C))) := by
            rw [F.mul_assoc mu (F.mul rho C) (F.mul rho C)]
        _ = F.mul mu (F.mul mu (F.mul rho2 (F.mul C C))) := by rw [h_rc2]
        _ = F.mul mu (F.mul (F.mul rho2 (F.mul C C)) mu) := by
            rw [F.mul_comm mu (F.mul rho2 (F.mul C C))]
        _ = F.mul (F.mul mu (F.mul rho2 (F.mul C C))) mu := (F.mul_assoc _ _ _).symm
    rw [h_eq]
    exact mul_div_cancel_right F h_mu
  have h_vvss : F.neg (F.div (F.mul v vss) mu) =
      F.add (F.mul two (F.mul q (F.mul rho2 (F.mul S C))))
            (F.sub (F.mul mu (F.mul rho2 (F.mul S S)))
                   (F.mul (F.div K mu) (F.mul rho2 (F.mul S S)))) := by
    have h_neg_num : F.neg (F.mul v vss) =
        F.mul (F.add (F.mul two (F.mul q (F.mul rho2 (F.mul S C))))
                     (F.sub (F.mul mu (F.mul rho2 (F.mul S S)))
                            (F.mul (F.div K mu) (F.mul rho2 (F.mul S S))))) mu := by
      have h_vss_exp : vss = F.neg (F.add (F.mul two (F.mul q vs))
                                          (F.mul (F.sub (F.mul mu mu) K) v)) := by
        rw [h_vss, F.sub_eq, neg_add]
      rw [h_vss_exp, F.mul_neg, F.neg_neg, h_v, h_vs, F.left_distrib]
      rw [F.right_distrib]
      congr 1
      · have h_rsc : F.mul (F.mul rho S) (F.mul rho C) = F.mul rho2 (F.mul S C) := by
          calc F.mul (F.mul rho S) (F.mul rho C)
              = F.mul rho (F.mul S (F.mul rho C)) := F.mul_assoc _ _ _
            _ = F.mul rho (F.mul (F.mul rho C) S) := by rw [F.mul_comm S (F.mul rho C)]
            _ = F.mul rho (F.mul rho (F.mul C S)) := by rw [F.mul_assoc rho C S]
            _ = F.mul rho2 (F.mul S C) := by rw [← F.mul_assoc rho rho, F.mul_comm C S]
        calc F.mul (F.mul rho S) (F.mul two (F.mul q (F.mul mu (F.mul rho C))))
            = F.mul two (F.mul q (F.mul mu (F.mul (F.mul rho S) (F.mul rho C)))) := by
                rw [F.mul_comm (F.mul rho S), F.mul_assoc two, F.mul_assoc q,
                    F.mul_assoc mu, F.mul_comm (F.mul rho C) (F.mul rho S)]
          _ = F.mul (F.mul two (F.mul q (F.mul rho2 (F.mul S C)))) mu := by
                rw [h_rsc, F.mul_comm mu, ← F.mul_assoc q, ← F.mul_assoc two]
      · have h_rs2 : F.mul (F.mul rho S) (F.mul rho S) = F.mul rho2 (F.mul S S) := by
          calc F.mul (F.mul rho S) (F.mul rho S)
              = F.mul rho (F.mul S (F.mul rho S)) := F.mul_assoc _ _ _
            _ = F.mul rho (F.mul (F.mul rho S) S) := by rw [F.mul_comm S (F.mul rho S)]
            _ = F.mul rho (F.mul rho (F.mul S S)) := by rw [F.mul_assoc rho S S]
            _ = F.mul rho2 (F.mul S S) := (F.mul_assoc rho rho (F.mul S S)).symm
        calc F.mul (F.mul rho S) (F.mul (F.sub (F.mul mu mu) K) (F.mul rho S))
            = F.mul (F.sub (F.mul mu mu) K) (F.mul rho2 (F.mul S S)) := by
                rw [F.mul_comm (F.mul rho S), F.mul_assoc, h_rs2]
          _ = F.sub (F.mul (F.mul mu mu) (F.mul rho2 (F.mul S S)))
                    (F.mul K (F.mul rho2 (F.mul S S))) := by
                rw [F.sub_eq, F.right_distrib, F.neg_mul, ← F.sub_eq]
          _ = F.mul (F.sub (F.mul mu (F.mul rho2 (F.mul S S)))
                           (F.mul (F.div K mu) (F.mul rho2 (F.mul S S)))) mu := by
                rw [F.sub_eq, F.sub_eq, F.right_distrib, F.neg_mul]
                congr 1
                · rw [F.mul_assoc mu mu, F.mul_comm mu (F.mul rho2 (F.mul S S)), ← F.mul_assoc,
                      F.mul_comm (F.mul rho2 (F.mul S S)) mu]
                · congr 1
                  rw [F.mul_comm (F.mul (F.div K mu) (F.mul rho2 (F.mul S S))) mu,
                      ← F.mul_assoc mu (F.div K mu), F.mul_div_cancel h_mu]
    have h_div_neg : F.neg (F.div (F.mul v vss) mu) = F.div (F.neg (F.mul v vss)) mu := by
      apply eq_of_sub_eq_zero F
      have h_mul_eq : F.mul (F.sub (F.neg (F.div (F.mul v vss) mu)) (F.div (F.neg (F.mul v vss)) mu)) mu = F.zero := by
        rw [F.sub_eq, F.right_distrib, F.neg_mul, F.div_mul_cancel h_mu, F.neg_mul,
            F.div_mul_cancel h_mu, F.neg_neg, F.add_comm (F.neg (F.mul v vss)), F.add_neg]
      rcases F.mul_eq_zero_iff h_mul_eq with h0 | hm
      · exact h0
      · exact False.elim (h_mu hm)
    rw [h_div_neg, h_neg_num]
    exact mul_div_cancel_right F h_mu
  have h_num : F.sub (F.div (F.mul vs vs) mu) (F.div (F.mul v vss) mu) =
      F.mul (F.sub (F.add mu (F.mul two (F.mul q (F.mul S C))))
                   (F.mul (F.div K mu) (F.mul S S))) rho2 := by
    rw [F.sub_eq, h_vs2_div, h_vvss]
    calc F.add (F.mul mu (F.mul rho2 (F.mul C C)))
               (F.add (F.mul two (F.mul q (F.mul rho2 (F.mul S C))))
                      (F.sub (F.mul mu (F.mul rho2 (F.mul S S)))
                             (F.mul (F.div K mu) (F.mul rho2 (F.mul S S)))))
        = F.add (F.add (F.mul mu (F.mul rho2 (F.mul C C))) (F.mul mu (F.mul rho2 (F.mul S S))))
                (F.add (F.mul two (F.mul q (F.mul rho2 (F.mul S C))))
                       (F.neg (F.mul (F.div K mu) (F.mul rho2 (F.mul S S))))) := by
            rw [F.sub_eq, ← F.add_assoc (F.mul two _),
                F.add_comm (F.mul two _) (F.mul mu (F.mul rho2 (F.mul S S))),
                F.add_assoc (F.mul mu (F.mul rho2 (F.mul S S))),
                ← F.add_assoc (F.mul mu (F.mul rho2 (F.mul C C)))]
      _ = F.add (F.mul mu rho2)
                (F.add (F.mul (F.mul two (F.mul q (F.mul S C))) rho2)
                       (F.neg (F.mul (F.mul (F.div K mu) (F.mul S S)) rho2))) := by
            congr 1
            · rw [← F.left_distrib, ← F.left_distrib, F.add_comm (F.mul C C) (F.mul S S), h_pyth, F.mul_one]
            · congr 1
              · rw [F.mul_comm rho2 (F.mul S C), ← F.mul_assoc q, ← F.mul_assoc two]
              · congr 1
                rw [F.mul_comm rho2 (F.mul S S), ← F.mul_assoc (F.div K mu)]
      _ = F.mul (F.sub (F.add mu (F.mul two (F.mul q (F.mul S C))))
                       (F.mul (F.div K mu) (F.mul S S))) rho2 := by
            rw [F.sub_eq, F.right_distrib, F.right_distrib, F.neg_mul, F.add_assoc]
  rw [h_num]
  exact mul_div_cancel_right F h_rho2_nz

/-- Prüfer phase derivative bound:
    |theta_s - mu| <= q + 2*(n - k)*a / mu whenever S^2 + C^2 = 1, q >= 0, a >= 0, n - k >= 0, mu > 0. -/
theorem prufer_phase_error_bound {R : Type} (F : OrderedFieldOps R)
    {S C mu q n k a : R}
    (h_pyth : F.add (F.mul S S) (F.mul C C) = F.one)
    (h_mu : F.lt F.zero mu) (hq : F.le F.zero q)
    (ha : F.le F.zero a) (hnk : F.le F.zero (F.sub n k)) :
    let rhs := F.sub (F.add mu (F.mul (ofNat F 2) (F.mul q (F.mul S C))))
                     (F.mul (F.div (F.mul (ofNat F 2) (F.mul (F.sub n k) a)) mu) (F.mul S S))
    let err := F.add q (F.div (F.mul (ofNat F 2) (F.mul (F.sub n k) a)) mu)
    F.le (F.sub rhs mu) err ∧ F.le (F.neg err) (F.sub rhs mu) := by
  dsimp only
  let two := ofNat F 2
  let Kdiv := F.div (F.mul two (F.mul (F.sub n k) a)) mu
  have h_diff : F.sub (F.sub (F.add mu (F.mul two (F.mul q (F.mul S C))))
                             (F.mul Kdiv (F.mul S S))) mu =
      F.sub (F.mul two (F.mul q (F.mul S C))) (F.mul Kdiv (F.mul S S)) := by
    rw [F.sub_eq _ mu, F.sub_eq (F.add mu _), F.add_assoc mu,
        F.add_comm (F.add mu _) (F.neg mu),
        ← F.add_assoc (F.neg mu) mu, F.add_comm (F.neg mu) mu, F.add_neg, F.zero_add, ← F.sub_eq]
  change F.le (F.sub (F.sub (F.add mu (F.mul two (F.mul q (F.mul S C))))
                            (F.mul Kdiv (F.mul S S))) mu) (F.add q Kdiv) ∧
         F.le (F.neg (F.add q Kdiv))
              (F.sub (F.sub (F.add mu (F.mul two (F.mul q (F.mul S C))))
                            (F.mul Kdiv (F.mul S S))) mu)
  rw [h_diff]
  have h_sc := two_sin_cos_le_one F h_pyth
  have h_s2 := sin_sq_le_one F h_pyth
  have h_qsc_eq : F.mul two (F.mul q (F.mul S C)) = F.mul q (F.mul two (F.mul S C)) := by
    rw [← F.mul_assoc two q, F.mul_comm two q, F.mul_assoc q two]
  have h_K_pos : F.le F.zero Kdiv := by
    have h2pos : F.le F.zero two := F.le_of_lt (ofNat_pos F 1)
    have h_num : F.le F.zero (F.mul two (F.mul (F.sub n k) a)) :=
      F.mul_nonneg h2pos (F.mul_nonneg hnk ha)
    rcases F.lt_or_eq_of_le h_num with hp | h0
    · exact F.le_of_lt (F.div_pos hp h_mu)
    · have hdz : Kdiv = F.zero := by
        change F.div (F.mul two (F.mul (F.sub n k) a)) mu = F.zero
        rw [← h0]
        have hnz := pos_ne_zero F h_mu
        have h_z2 : F.mul (F.sub (F.div F.zero mu) F.zero) mu = F.zero := by
          rw [F.sub_eq, neg_zero, F.add_zero, F.div_mul_cancel hnz]
        rcases F.mul_eq_zero_iff h_z2 with h1 | h2
        · rw [F.sub_eq, neg_zero, F.add_zero] at h1; exact h1
        · exact False.elim (hnz h2)
      rw [hdz]; exact F.le_refl _
  have h_q_ub : F.le (F.mul q (F.mul two (F.mul S C))) q := by
    apply le_of_sub_nonneg F
    have h_eq : F.sub q (F.mul q (F.mul two (F.mul S C))) =
        F.mul q (F.sub F.one (F.mul two (F.mul S C))) := by
      rw [F.sub_eq, F.sub_eq F.one, F.left_distrib, F.mul_one, F.mul_neg]
    rw [h_eq]
    exact F.mul_nonneg hq (sub_nonneg_of_le F h_sc.1)
  have h_q_lb : F.le (F.neg q) (F.mul q (F.mul two (F.mul S C))) := by
    apply le_of_sub_nonneg F
    have h_eq : F.sub (F.mul q (F.mul two (F.mul S C))) (F.neg q) =
        F.mul q (F.sub (F.mul two (F.mul S C)) (F.neg F.one)) := by
      rw [F.sub_eq, F.neg_neg, F.sub_eq, F.neg_neg, F.left_distrib, F.mul_one]
    rw [h_eq]
    exact F.mul_nonneg hq (sub_nonneg_of_le F h_sc.2)
  have h_ks2_nn : F.le F.zero (F.mul Kdiv (F.mul S S)) := F.mul_nonneg h_K_pos (F.sq_nonneg S)
  have h_ks2_ub : F.le (F.mul Kdiv (F.mul S S)) Kdiv := by
    apply le_of_sub_nonneg F
    have h_eq : F.sub Kdiv (F.mul Kdiv (F.mul S S)) = F.mul Kdiv (F.sub F.one (F.mul S S)) := by
      rw [F.sub_eq, F.sub_eq F.one, F.left_distrib, F.mul_one, F.mul_neg]
    rw [h_eq]
    exact F.mul_nonneg h_K_pos (sub_nonneg_of_le F h_s2)
  rw [h_qsc_eq]
  constructor
  · rw [F.sub_eq]
    have h_neg_ks2 : F.le (F.neg (F.mul Kdiv (F.mul S S))) Kdiv :=
      F.le_trans (neg_nonpos_of_nonneg F h_ks2_nn) h_K_pos
    have h1 := F.add_le_add_left q h_neg_ks2
    have h2 := F.add_le_add_left (F.neg (F.mul Kdiv (F.mul S S))) h_q_ub
    rw [F.add_comm (F.neg (F.mul Kdiv (F.mul S S))) (F.mul q _),
        F.add_comm (F.neg (F.mul Kdiv (F.mul S S))) q] at h2
    exact F.le_trans h2 h1
  · rw [neg_add, F.sub_eq]
    have h_lb_ks2 : F.le (F.neg Kdiv) (F.neg (F.mul Kdiv (F.mul S S))) := by
      apply le_of_sub_nonneg F
      rw [F.sub_eq, F.neg_neg, F.add_comm, ← F.sub_eq]
      exact sub_nonneg_of_le F h_ks2_ub
    have h1 := F.add_le_add_left (F.neg q) h_lb_ks2
    have h2 := F.add_le_add_left (F.neg (F.mul Kdiv (F.mul S S))) h_q_lb
    rw [F.add_comm (F.neg (F.mul Kdiv (F.mul S S))) (F.neg q),
        F.add_comm (F.neg (F.mul Kdiv (F.mul S S))) (F.mul q _)] at h2
    exact F.le_trans h1 h2

/-- Efimov Prüfer counting inequality:
    Given:
      - domain splitting bounds: N_ann <= N_total <= N_ann + C_split,
      - Sturm-Prüfer annulus bounds: theta_pi - 1 <= N_ann <= theta_pi,
      - Prüfer phase integral error: theta_pi - target <= err and target - theta_pi <= err,
    conclude:
      -(1 + err) <= N_total - target <= C_split + err. -/
theorem efimov_prufer_counting_bound {R : Type} (F : OrderedFieldOps R)
    {N_total N_ann theta_pi target C_split err : R}
    (h_split_lb : F.le N_ann N_total)
    (h_split_ub : F.le N_total (F.add N_ann C_split))
    (h_sturm_lb : F.le (F.sub theta_pi F.one) N_ann)
    (h_sturm_ub : F.le N_ann theta_pi)
    (h_phase_ub : F.le (F.sub theta_pi target) err)
    (h_phase_lb : F.le (F.sub target theta_pi) err) :
    F.le (F.neg (F.add F.one err)) (F.sub N_total target) ∧
    F.le (F.sub N_total target) (F.add C_split err) := by
  constructor
  · apply le_of_sub_nonneg F
    have h1 : F.le (F.sub theta_pi target) (F.sub (F.add N_ann F.one) target) := by
      have ht : F.le theta_pi (F.add N_ann F.one) := by
        have h := F.add_le_add_left F.one h_sturm_lb
        rw [F.sub_eq, F.add_comm F.one (F.add theta_pi (F.neg F.one)),
            F.add_assoc, F.add_comm (F.neg F.one) F.one, F.add_neg, F.add_zero,
            F.add_comm F.one N_ann] at h
        exact h
      have h_sub := F.add_le_add_left (F.neg target) ht
      rw [F.add_comm (F.neg target) theta_pi, ← F.sub_eq,
          F.add_comm (F.neg target) (F.add N_ann F.one), ← F.sub_eq] at h_sub
      exact h_sub
    have h2 : F.le (F.sub (F.add N_ann F.one) target) (F.sub (F.add N_total F.one) target) := by
      have ht := F.add_le_add_left F.one h_split_lb
      rw [F.add_comm F.one N_ann, F.add_comm F.one N_total] at ht
      have h3 := F.add_le_add_left (F.neg target) ht
      rw [F.add_comm (F.neg target) (F.add N_ann F.one), ← F.sub_eq,
          F.add_comm (F.neg target) (F.add N_total F.one), ← F.sub_eq] at h3
      exact h3
    have h_neg_err : F.le (F.neg err) (F.sub theta_pi target) := by
      have h_op : F.le (F.sub (F.sub target theta_pi) err) F.zero := sub_nonpos_of_le F h_phase_lb
      have h_neg := neg_nonneg_of_nonpos F h_op
      rw [F.sub_eq, neg_add, F.neg_neg, F.sub_eq, neg_add, F.neg_neg,
          F.add_comm (F.neg target) theta_pi, ← F.sub_eq, F.add_comm] at h_neg
      have h_final := F.add_le_add_left (F.neg err) h_neg
      rw [F.add_zero, ← F.add_assoc, F.add_comm (F.neg err) err, F.add_neg, F.zero_add] at h_final
      exact h_final
    have h_chain := F.le_trans h_neg_err (F.le_trans h1 h2)
    have h_eq : F.sub (F.sub N_total target) (F.neg (F.add F.one err)) =
        F.add (F.sub (F.add N_total F.one) target) err := by
      rw [F.sub_eq, F.neg_neg, F.sub_eq, F.sub_eq]
      calc F.add (F.add N_total (F.neg target)) (F.add F.one err)
          = F.add (F.add (F.add N_total (F.neg target)) F.one) err := (F.add_assoc _ _ _).symm
        _ = F.add (F.add N_total (F.add (F.neg target) F.one)) err := by
            rw [F.add_assoc N_total (F.neg target) F.one]
        _ = F.add (F.add N_total (F.add F.one (F.neg target))) err := by
            rw [F.add_comm (F.neg target) F.one]
        _ = F.add (F.add (F.add N_total F.one) (F.neg target)) err := by
            rw [← F.add_assoc N_total F.one (F.neg target)]
    rw [h_eq]
    have h_add := F.add_le_add_left err h_chain
    rw [F.add_neg, F.add_comm err (F.sub (F.add N_total F.one) target)] at h_add
    exact h_add
  · have h1 : F.le (F.sub N_total target) (F.sub (F.add N_ann C_split) target) := by
      have h := F.add_le_add_left (F.neg target) h_split_ub
      rw [F.add_comm (F.neg target) N_total, ← F.sub_eq,
          F.add_comm (F.neg target) (F.add N_ann C_split), ← F.sub_eq] at h
      exact h
    have h2 : F.le (F.sub (F.add N_ann C_split) target) (F.add (F.sub theta_pi target) C_split) := by
      have h := F.add_le_add_left C_split h_sturm_ub
      rw [F.add_comm C_split N_ann, F.add_comm C_split theta_pi] at h
      have h3 := F.add_le_add_left (F.neg target) h
      rw [F.add_comm (F.neg target) (F.add N_ann C_split), ← F.sub_eq,
          F.add_comm (F.neg target) (F.add theta_pi C_split),
          F.add_assoc theta_pi C_split (F.neg target),
          F.add_comm C_split (F.neg target), ← F.add_assoc theta_pi (F.neg target) C_split,
          ← F.sub_eq] at h3
      exact h3
    have h3 : F.le (F.add (F.sub theta_pi target) C_split) (F.add C_split err) := by
      have h := F.add_le_add_left C_split h_phase_ub
      rw [F.add_comm C_split (F.sub theta_pi target)] at h
      exact h
    exact F.le_trans h1 (F.le_trans h2 h3)

/-- Integer channel law: for integers k and n, if |k| < n then n^2 - k^2 > 0. -/
theorem int_mu_sq_pos (n k : Int) (_hn : 0 < n) (hk_lo : -n < k) (hk_hi : k < n) :
    0 < n * n - k * k := by
  have h1 : 0 < n - k := by omega
  have h2 : 0 < n + k := by omega
  have h_id : n * n - k * k = (n - k) * (n + k) := by
    have hkn : n * k = k * n := Int.mul_comm n k
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, hkn]
    omega
  rw [h_id]
  exact Int.mul_pos h1 h2

end SemilocalVortex
