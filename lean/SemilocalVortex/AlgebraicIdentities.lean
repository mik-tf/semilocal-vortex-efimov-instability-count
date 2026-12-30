/-
  Algebraic Identities, Bogomolny Factorization, and Channel Comparison Inequalities
  for the 2D Semilocal Vortex Transverse Spectrum.
  Zero Mathlib dependency; pure Lean 4.36.0.
-/

namespace SemilocalVortex

/-- Abstract ordered field interface (zero Mathlib dependency). -/
structure OrderedFieldOps (R : Type) where
  zero : R
  one : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  div : R → R → R
  neg : R → R
  le : R → R → Prop
  lt : R → R → Prop
  add_comm : ∀ a b : R, add a b = add b a
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_zero : ∀ a : R, add a zero = a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_comm : ∀ a b : R, mul a b = mul b a
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a : R, mul a one = a
  one_mul : ∀ a : R, mul one a = a
  mul_zero : ∀ a : R, mul a zero = zero
  zero_mul : ∀ a : R, mul zero a = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  sub_eq : ∀ a b : R, sub a b = add a (neg b)
  div_mul_cancel : ∀ {a b : R}, b ≠ zero → mul (div a b) b = a
  mul_div_cancel : ∀ {a b : R}, b ≠ zero → mul b (div a b) = a
  neg_mul : ∀ a b : R, mul (neg a) b = neg (mul a b)
  mul_neg : ∀ a b : R, mul a (neg b) = neg (mul a b)
  neg_neg : ∀ a : R, neg (neg a) = a
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_total : ∀ a b : R, le a b ∨ le b a
  lt_of_lt_of_le : ∀ {a b c : R}, lt a b → le b c → lt a c
  lt_of_le_of_lt : ∀ {a b c : R}, le a b → lt b c → lt a c
  lt_irrefl : ∀ a : R, ¬ lt a a
  le_of_lt : ∀ {a b : R}, lt a b → le a b
  lt_or_eq_of_le : ∀ {a b : R}, le a b → lt a b ∨ a = b
  add_lt_add_left : ∀ {a b : R} (c : R), lt a b → lt (add c a) (add c b)
  add_le_add_left : ∀ {a b : R} (c : R), le a b → le (add c a) (add c b)
  mul_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (mul a b)
  mul_nonneg : ∀ {a b : R}, le zero a → le zero b → le zero (mul a b)
  sq_nonneg : ∀ a : R, le zero (mul a a)
  zero_lt_one : lt zero one
  mul_eq_zero_iff : ∀ {a b : R}, mul a b = zero → a = zero ∨ b = zero
  lt_neg_of_pos : ∀ {a : R}, lt zero a → lt (neg a) zero
  div_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (div a b)

/-- Build natural scalar inside `OrderedFieldOps`. -/
def ofNat {R : Type} (F : OrderedFieldOps R) : Nat → R
  | 0 => F.zero
  | n + 1 => F.add (ofNat F n) F.one

theorem ofNat_pos {R : Type} (F : OrderedFieldOps R) :
    ∀ n : Nat, F.lt F.zero (ofNat F (n + 1))
  | 0 => by
    change F.lt F.zero (F.add F.zero F.one)
    rw [F.zero_add]
    exact F.zero_lt_one
  | n + 1 => by
    have ih := ofNat_pos F n
    change F.lt F.zero (F.add (ofNat F (n + 1)) F.one)
    have h1 : F.lt (ofNat F (n + 1)) (F.add (ofNat F (n + 1)) F.one) := by
      have h := F.add_lt_add_left (ofNat F (n + 1)) F.zero_lt_one
      rw [F.add_zero] at h
      exact h
    exact F.lt_of_lt_of_le ih (F.le_of_lt h1)

theorem pos_ne_zero {R : Type} (F : OrderedFieldOps R) {a : R} (ha : F.lt F.zero a) :
    a ≠ F.zero := by
  intro h0
  rw [h0] at ha
  exact F.lt_irrefl F.zero ha

theorem neg_add {R : Type} (F : OrderedFieldOps R) (a b : R) :
    F.neg (F.add a b) = F.add (F.neg a) (F.neg b) := by
  have h : F.add (F.add a b) (F.add (F.neg a) (F.neg b)) = F.zero := by
    calc F.add (F.add a b) (F.add (F.neg a) (F.neg b))
        = F.add (F.add a (F.neg a)) (F.add b (F.neg b)) := by
            rw [F.add_assoc, ← F.add_assoc b (F.neg a) (F.neg b),
                F.add_comm b (F.neg a), F.add_assoc (F.neg a) b (F.neg b), ← F.add_assoc]
      _ = F.add F.zero F.zero := by rw [F.add_neg, F.add_neg]
      _ = F.zero := F.add_zero F.zero
  have h2 : F.add (F.neg (F.add a b)) (F.add (F.add a b) (F.add (F.neg a) (F.neg b))) =
      F.add (F.neg (F.add a b)) F.zero := by rw [h]
  rw [← F.add_assoc, F.add_comm (F.neg (F.add a b)) (F.add a b), F.add_neg, F.zero_add, F.add_zero] at h2
  exact h2.symm

theorem neg_zero {R : Type} (F : OrderedFieldOps R) : F.neg F.zero = F.zero := by
  have h := F.add_neg F.zero
  rw [F.zero_add] at h
  exact h

theorem sub_self {R : Type} (F : OrderedFieldOps R) (a : R) : F.sub a a = F.zero := by
  rw [F.sub_eq, F.add_neg]

theorem eq_of_sub_eq_zero {R : Type} (F : OrderedFieldOps R) {a b : R}
    (h : F.sub a b = F.zero) : a = b := by
  have h1 := congrArg (fun x => F.add x b) h
  rw [F.sub_eq, F.add_assoc, F.add_comm (F.neg b) b, F.add_neg, F.add_zero, F.zero_add] at h1
  exact h1

theorem mul_div_cancel_right {R : Type} (F : OrderedFieldOps R) {a b : R}
    (hb : b ≠ F.zero) : F.div (F.mul a b) b = a := by
  apply eq_of_sub_eq_zero F
  have h_mul : F.mul (F.sub (F.div (F.mul a b) b) a) b = F.zero := by
    rw [F.sub_eq, F.right_distrib, F.div_mul_cancel hb, F.neg_mul, F.add_neg]
  rcases F.mul_eq_zero_iff h_mul with h0 | hb0
  · exact h0
  · exact False.elim (hb hb0)

theorem sub_sub_self_left {R : Type} (F : OrderedFieldOps R) (a b : R) :
    F.sub a (F.sub a b) = b := by
  rw [F.sub_eq, F.sub_eq, neg_add, F.neg_neg, ← F.add_assoc, F.add_neg, F.zero_add]

theorem sub_pos_of_lt {R : Type} (F : OrderedFieldOps R) {a b : R} :
    F.lt b a → F.lt F.zero (F.sub a b) := by
  intro h
  have h1 := F.add_lt_add_left (F.neg b) h
  rw [F.add_comm (F.neg b) b, F.add_neg, F.add_comm (F.neg b) a, ← F.sub_eq] at h1
  exact h1

theorem sub_nonneg_of_le {R : Type} (F : OrderedFieldOps R) {a b : R} :
    F.le b a → F.le F.zero (F.sub a b) := by
  intro h
  have h1 := F.add_le_add_left (F.neg b) h
  rw [F.add_comm (F.neg b) b, F.add_neg, F.add_comm (F.neg b) a, ← F.sub_eq] at h1
  exact h1

theorem le_of_sub_nonneg {R : Type} (F : OrderedFieldOps R) {a b : R} :
    F.le F.zero (F.sub a b) → F.le b a := by
  intro h
  have h1 := F.add_le_add_left b h
  rw [F.add_zero, F.sub_eq, F.add_comm b (F.add a (F.neg b)),
      F.add_assoc, F.add_comm (F.neg b) b, F.add_neg, F.add_zero] at h1
  exact h1

theorem sub_nonpos_of_le {R : Type} (F : OrderedFieldOps R) {a b : R} :
    F.le a b → F.le (F.sub a b) F.zero := by
  intro h
  have h1 := F.add_le_add_left (F.neg b) h
  rw [F.add_comm (F.neg b) b, F.add_neg, F.add_comm (F.neg b) a, ← F.sub_eq] at h1
  exact h1

theorem add_nonneg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le F.zero a) (hb : F.le F.zero b) : F.le F.zero (F.add a b) := by
  have h := F.add_le_add_left a hb
  rw [F.add_zero] at h
  exact F.le_trans ha h

theorem add_nonpos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le a F.zero) (hb : F.le b F.zero) : F.le (F.add a b) F.zero := by
  have h := F.add_le_add_left a hb
  rw [F.add_zero] at h
  exact F.le_trans h ha

theorem add_pos_nonneg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt F.zero a) (hb : F.le F.zero b) : F.lt F.zero (F.add a b) := by
  have h := F.add_le_add_left a hb
  rw [F.add_zero] at h
  exact F.lt_of_lt_of_le ha h

theorem add_nonneg_pos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (F.add a b) := by
  rw [F.add_comm]
  exact add_pos_nonneg F hb ha

theorem add_pos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (F.add a b) :=
  add_pos_nonneg F ha (F.le_of_lt hb)

theorem neg_pos_of_neg {R : Type} (F : OrderedFieldOps R) {a : R}
    (ha : F.lt a F.zero) : F.lt F.zero (F.neg a) := by
  have h := F.add_lt_add_left (F.neg a) ha
  rw [F.add_comm (F.neg a) a, F.add_neg, F.add_zero] at h
  exact h

theorem neg_neg_of_pos {R : Type} (F : OrderedFieldOps R) {a : R}
    (ha : F.lt F.zero a) : F.lt (F.neg a) F.zero :=
  F.lt_neg_of_pos ha

theorem neg_nonneg_of_nonpos {R : Type} (F : OrderedFieldOps R) {a : R}
    (ha : F.le a F.zero) : F.le F.zero (F.neg a) := by
  have h := F.add_le_add_left (F.neg a) ha
  rw [F.add_comm (F.neg a) a, F.add_neg, F.add_zero] at h
  exact h

theorem neg_nonpos_of_nonneg {R : Type} (F : OrderedFieldOps R) {a : R}
    (ha : F.le F.zero a) : F.le (F.neg a) F.zero := by
  have h := F.add_le_add_left (F.neg a) ha
  rw [F.add_comm (F.neg a) a, F.add_neg, F.add_zero] at h
  exact h

theorem mul_neg_pos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt a F.zero) (hb : F.lt F.zero b) : F.lt (F.mul a b) F.zero := by
  have hna : F.lt F.zero (F.neg a) := neg_pos_of_neg F ha
  have hp : F.lt F.zero (F.mul (F.neg a) b) := F.mul_pos hna hb
  rw [F.neg_mul] at hp
  have hn := neg_neg_of_pos F hp
  rw [F.neg_neg] at hn
  exact hn

theorem mul_pos_neg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt F.zero a) (hb : F.lt b F.zero) : F.lt (F.mul a b) F.zero := by
  rw [F.mul_comm]
  exact mul_neg_pos F hb ha

theorem mul_neg_neg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt a F.zero) (hb : F.lt b F.zero) : F.lt F.zero (F.mul a b) := by
  have hna : F.lt F.zero (F.neg a) := neg_pos_of_neg F ha
  have hnb : F.lt F.zero (F.neg b) := neg_pos_of_neg F hb
  have hp := F.mul_pos hna hnb
  rw [F.neg_mul, F.mul_neg, F.neg_neg] at hp
  exact hp

theorem mul_nonpos_nonpos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le a F.zero) (hb : F.le b F.zero) : F.le F.zero (F.mul a b) := by
  have hna := neg_nonneg_of_nonpos F ha
  have hnb := neg_nonneg_of_nonpos F hb
  have hp := F.mul_nonneg hna hnb
  rw [F.neg_mul, F.mul_neg, F.neg_neg] at hp
  exact hp

theorem mul_two_eq_add {R : Type} (F : OrderedFieldOps R) (x : R) :
    F.mul (ofNat F 2) x = F.add x x := by
  change F.mul (F.add (F.add F.zero F.one) F.one) x = F.add x x
  rw [F.zero_add, F.right_distrib, F.one_mul]

theorem sub_sub_cancel_mid {R : Type} (F : OrderedFieldOps R) (a b c : R) :
    F.sub (F.sub a c) (F.sub b c) = F.sub a b := by
  rw [F.sub_eq, F.sub_eq, F.sub_eq, neg_add, F.neg_neg,
      F.add_assoc, ← F.add_assoc (F.neg c) (F.neg b) c,
      F.add_comm (F.neg c) (F.neg b), F.add_assoc (F.neg b) (F.neg c) c,
      F.add_comm (F.neg c) c, F.add_neg, F.add_zero, ← F.sub_eq]

theorem sq_diff_factor {R : Type} (F : OrderedFieldOps R) (x y : R) :
    F.sub (F.mul x x) (F.mul y y) = F.mul (F.sub x y) (F.add x y) := by
  rw [F.sub_eq, F.sub_eq, F.right_distrib, F.left_distrib, F.left_distrib,
      F.neg_mul, F.neg_mul, F.mul_comm y x, F.add_assoc,
      ← F.add_assoc (F.mul x y) (F.neg (F.mul x y)) (F.neg (F.mul y y)),
      F.add_neg, F.zero_add]

theorem add_four_assoc {R : Type} (F : OrderedFieldOps R) (a b c d : R) :
    F.add (F.add a b) (F.add c d) = F.add (F.add a c) (F.add b d) := by
  calc F.add (F.add a b) (F.add c d)
      = F.add a (F.add b (F.add c d)) := F.add_assoc _ _ _
    _ = F.add a (F.add (F.add b c) d) := by rw [F.add_assoc b c d]
    _ = F.add a (F.add (F.add c b) d) := by rw [F.add_comm b c]
    _ = F.add a (F.add c (F.add b d)) := by rw [F.add_assoc c b d]
    _ = F.add (F.add a c) (F.add b d) := (F.add_assoc a c _).symm

/-- Theorem 2 channel comparison identity:
    (k - a)^2 - (n - a)^2 = (k - n) * (k + n - 2*a). -/
theorem channel_sq_diff_identity {R : Type} (F : OrderedFieldOps R) (k n a : R) :
    F.sub (F.mul (F.sub k a) (F.sub k a)) (F.mul (F.sub n a) (F.sub n a)) =
      F.mul (F.sub k n) (F.sub (F.add k n) (F.mul (ofNat F 2) a)) := by
  rw [sq_diff_factor, sub_sub_cancel_mid]
  congr 1
  rw [F.sub_eq, F.sub_eq, F.sub_eq, mul_two_eq_add, neg_add,
      F.add_assoc, ← F.add_assoc (F.neg a) n (F.neg a),
      F.add_comm (F.neg a) n, F.add_assoc n (F.neg a) (F.neg a), ← F.add_assoc]

/-- Identity: (k + n - 2a) = (k - n) + 2(n - a). -/
theorem channel_sum_pos_split {R : Type} (F : OrderedFieldOps R) (k n a : R) :
    F.sub (F.add k n) (F.mul (ofNat F 2) a) =
      F.add (F.sub k n) (F.mul (ofNat F 2) (F.sub n a)) := by
  rw [F.sub_eq, F.sub_eq, F.sub_eq, mul_two_eq_add, mul_two_eq_add, neg_add]
  have hL : F.add (F.add k n) (F.add (F.neg a) (F.neg a)) =
      F.add k (F.add n (F.add (F.neg a) (F.neg a))) := F.add_assoc _ _ _
  have hR : F.add (F.add k (F.neg n)) (F.add (F.add n (F.neg a)) (F.add n (F.neg a))) =
      F.add k (F.add n (F.add (F.neg a) (F.neg a))) := by
    calc F.add (F.add k (F.neg n)) (F.add (F.add n (F.neg a)) (F.add n (F.neg a)))
        = F.add k (F.add (F.neg n) (F.add (F.add n (F.neg a)) (F.add n (F.neg a)))) := by
            rw [F.add_assoc]
      _ = F.add k (F.add (F.add (F.neg n) (F.add n (F.neg a))) (F.add n (F.neg a))) := by
            rw [← F.add_assoc (F.neg n)]
      _ = F.add k (F.add (F.add (F.add (F.neg n) n) (F.neg a)) (F.add n (F.neg a))) := by
            rw [← F.add_assoc (F.neg n) n (F.neg a)]
      _ = F.add k (F.add (F.neg a) (F.add n (F.neg a))) := by
            rw [F.add_comm (F.neg n) n, F.add_neg, F.zero_add]
      _ = F.add k (F.add n (F.add (F.neg a) (F.neg a))) := by
            rw [← F.add_assoc (F.neg a) n (F.neg a), F.add_comm (F.neg a) n,
                F.add_assoc n (F.neg a) (F.neg a)]
  rw [hL, hR]

/-- Channel comparison for k >= n and a <= n: (k - a)^2 >= (n - a)^2. -/
theorem channel_comparison_ge_pos {R : Type} (F : OrderedFieldOps R) {k n a : R}
    (hkn : F.le n k) (han : F.le a n) :
    F.le (F.mul (F.sub n a) (F.sub n a)) (F.mul (F.sub k a) (F.sub k a)) := by
  apply le_of_sub_nonneg F
  rw [channel_sq_diff_identity, channel_sum_pos_split]
  have h1 : F.le F.zero (F.sub k n) := sub_nonneg_of_le F hkn
  have h2 : F.le F.zero (F.sub n a) := sub_nonneg_of_le F han
  have h3 : F.le F.zero (F.mul (ofNat F 2) (F.sub n a)) := by
    rw [mul_two_eq_add]
    exact add_nonneg F h2 h2
  exact F.mul_nonneg h1 (add_nonneg F h1 h3)

/-- Channel comparison for k <= -n, n >= 0, a >= 0: (k - a)^2 >= (n - a)^2. -/
theorem channel_comparison_le_neg {R : Type} (F : OrderedFieldOps R) {k n a : R}
    (hkn : F.le k (F.neg n)) (ha0 : F.le F.zero a) (hn0 : F.le F.zero n) :
    F.le (F.mul (F.sub n a) (F.sub n a)) (F.mul (F.sub k a) (F.sub k a)) := by
  apply le_of_sub_nonneg F
  rw [channel_sq_diff_identity]
  have hk_neg_n : F.le (F.add k n) F.zero := by
    have h := F.add_le_add_left n hkn
    rw [F.add_neg, F.add_comm n k] at h
    exact h
  have h_nn : F.le (F.neg n) n :=
    F.le_trans (neg_nonpos_of_nonneg F hn0) hn0
  have h_kn_le : F.le (F.sub k n) F.zero := by
    apply sub_nonpos_of_le F
    exact F.le_trans hkn h_nn
  have h_neg2a : F.le (F.neg (F.mul (ofNat F 2) a)) F.zero := by
    rw [mul_two_eq_add]
    exact neg_nonpos_of_nonneg F (add_nonneg F ha0 ha0)
  have h_sum_le : F.le (F.sub (F.add k n) (F.mul (ofNat F 2) a)) F.zero := by
    rw [F.sub_eq]
    exact add_nonpos F hk_neg_n h_neg2a
  exact mul_nonpos_nonpos F h_kn_le h_sum_le

/-- Theorem 1 (Bogomolny threshold factorization at beta = 1 in log-radius s = ln r):
    In log-radius s = ln r, r^2 D_k^* D_k u = -(d_s + k - a)(d_s - (k - a)) u
    = -u_ss + ((k - a)^2 - a_s) u.
    When the Bogomolny gauge equation a_s = r^2 (1 - f^2) holds, this equals
    r^2 L_k u = -u_ss + ((k - a)^2 + r^2 (f^2 - 1)) u identically. -/
theorem add_four_swap24 {R : Type} (F : OrderedFieldOps R) (a b c d : R) :
    F.add (F.add a b) (F.add c d) = F.add (F.add a d) (F.add b c) := by
  rw [F.add_comm c d, add_four_assoc]

theorem bogomolny_inner_helper {R : Type} (F : OrderedFieldOps R) (d us uss u as_ : R) :
    F.add (F.sub uss (F.sub (F.mul d us) (F.mul as_ u))) (F.mul d (F.sub us (F.mul d u))) =
      F.add uss (F.sub (F.mul as_ u) (F.mul (F.mul d d) u)) := by
  rw [F.sub_eq, F.sub_eq, F.sub_eq, F.sub_eq, F.left_distrib, F.mul_neg, neg_add,
      F.neg_neg, ← F.mul_assoc]
  calc F.add (F.add uss (F.add (F.neg (F.mul d us)) (F.mul as_ u)))
             (F.add (F.mul d us) (F.neg (F.mul (F.mul d d) u)))
      = F.add uss (F.add (F.add (F.neg (F.mul d us)) (F.mul as_ u))
                         (F.add (F.mul d us) (F.neg (F.mul (F.mul d d) u)))) := F.add_assoc _ _ _
    _ = F.add uss (F.add (F.add (F.neg (F.mul d us)) (F.mul d us))
                         (F.add (F.mul as_ u) (F.neg (F.mul (F.mul d d) u)))) := by
          rw [add_four_assoc]
    _ = F.add uss (F.add (F.mul as_ u) (F.neg (F.mul (F.mul d d) u))) := by
          rw [F.add_comm (F.neg (F.mul d us)) (F.mul d us), F.add_neg, F.zero_add]

theorem bogomolny_factorization_identity {R : Type} (F : OrderedFieldOps R)
    (u us uss k a as_ r2 f : R)
    (h_bog_gauge : as_ = F.mul r2 (F.sub F.one (F.mul f f))) :
    let d := F.sub k a
    let r2_Dkstar_Dk_u := F.neg (F.add (F.sub uss (F.sub (F.mul d us) (F.mul as_ u)))
                                       (F.mul d (F.sub us (F.mul d u))))
    let r2_Lk_u := F.add (F.neg uss)
                         (F.mul (F.add (F.mul d d) (F.mul r2 (F.sub (F.mul f f) F.one))) u)
    r2_Dkstar_Dk_u = r2_Lk_u := by
  dsimp only
  rw [bogomolny_inner_helper, neg_add, F.sub_eq, neg_add, F.neg_neg, h_bog_gauge]
  congr 1
  have h_sign : F.neg (F.mul (F.mul r2 (F.sub F.one (F.mul f f))) u) =
      F.mul (F.mul r2 (F.sub (F.mul f f) F.one)) u := by
    rw [← F.neg_mul]
    congr 1
    rw [← F.mul_neg]
    congr 1
    rw [F.sub_eq, F.sub_eq, neg_add, F.neg_neg, F.add_comm]
  rw [h_sign, F.add_comm, F.right_distrib]

/-- Algebraic expansion of (k - a)^2 - (k - n)^2 - (n - a)^2 = 2*(k - n)*(n - a). -/
theorem kn_na_cross_identity {R : Type} (F : OrderedFieldOps R) (k n a : R) :
    F.sub (F.sub (F.mul (F.sub k a) (F.sub k a)) (F.mul (F.sub k n) (F.sub k n)))
          (F.mul (F.sub n a) (F.sub n a)) =
      F.mul (ofNat F 2) (F.mul (F.sub k n) (F.sub n a)) := by
  have h_ka : F.sub k a = F.add (F.sub k n) (F.sub n a) := by
    rw [F.sub_eq, F.sub_eq, F.sub_eq, F.add_assoc,
        ← F.add_assoc (F.neg n) n (F.neg a), F.add_comm (F.neg n) n, F.add_neg, F.zero_add]
  rw [h_ka, F.left_distrib, F.right_distrib, F.right_distrib, F.mul_comm (F.sub n a) (F.sub k n)]
  have h_sq : F.add (F.add (F.mul (F.sub k n) (F.sub k n)) (F.mul (F.sub k n) (F.sub n a)))
                    (F.add (F.mul (F.sub k n) (F.sub n a)) (F.mul (F.sub n a) (F.sub n a))) =
      F.add (F.add (F.mul (F.sub k n) (F.sub k n)) (F.mul (F.sub n a) (F.sub n a)))
            (F.add (F.mul (F.sub k n) (F.sub n a)) (F.mul (F.sub k n) (F.sub n a))) :=
    add_four_swap24 F _ _ _ _
  have h_cancel_ab : ∀ x y z : R,
      F.sub (F.sub (F.add (F.add x y) z) x) y = z := by
    intro x y z
    rw [F.sub_eq, F.sub_eq, F.add_assoc (F.add x y) z (F.neg x),
        F.add_comm z (F.neg x), ← F.add_assoc (F.add x y) (F.neg x) z,
        F.add_assoc x y (F.neg x), F.add_comm y (F.neg x), ← F.add_assoc x (F.neg x) y,
        F.add_neg, F.zero_add, F.add_assoc y z (F.neg y), F.add_comm z (F.neg y),
        ← F.add_assoc y (F.neg y) z, F.add_neg, F.zero_add]
  rw [h_sq, h_cancel_ab, mul_two_eq_add]

/-- Helper for log-radius coefficient cancellation. -/
theorem log_radius_coeff_cancel {R : Type} (F : OrderedFieldOps R) (P A Q C B : R) :
    F.add (F.add P (F.neg B)) (F.neg (F.sub (F.add (F.add A Q) C) B)) =
      F.sub (F.sub (F.sub P A) C) Q := by
  rw [F.sub_eq (F.add (F.add A Q) C) B, neg_add, F.neg_neg,
      F.add_assoc P (F.neg B), F.add_comm (F.neg (F.add (F.add A Q) C)) B,
      ← F.add_assoc (F.neg B) B, F.add_comm (F.neg B) B, F.add_neg, F.zero_add,
      neg_add, neg_add, F.sub_eq, F.sub_eq, F.sub_eq, F.add_assoc,
      F.add_comm (F.neg Q) (F.neg C), ← F.add_assoc (F.neg A) (F.neg C) (F.neg Q),
      ← F.add_assoc P (F.add (F.neg A) (F.neg C)) (F.neg Q),
      ← F.add_assoc P (F.neg A) (F.neg C)]

/-- Theorem 2 log-radius identity:
    For u = r^{k-n} f with q = f_s / f and f_ss = (n - a)^2 f - beta * r^2 (1 - f^2) f,
    we have r^2 L_k(u) = ((k - a)^2 + beta*r^2(f^2 - 1)) u - u_ss = -2(k - n)(q - (n - a)) u. -/
theorem log_radius_supersolution_identity {R : Type} (F : OrderedFieldOps R)
    (u uss k n a q beta r2 f : R)
    (h_uss : uss = F.mul (F.sub (F.add (F.add (F.mul (F.sub k n) (F.sub k n))
                                               (F.mul (ofNat F 2) (F.mul (F.sub k n) q)))
                                        (F.mul (F.sub n a) (F.sub n a)))
                                 (F.mul beta (F.mul r2 (F.sub F.one (F.mul f f))))) u) :
    let r2_Lk_u := F.sub (F.mul (F.add (F.mul (F.sub k a) (F.sub k a))
                                       (F.mul beta (F.mul r2 (F.sub (F.mul f f) F.one)))) u) uss
    r2_Lk_u = F.mul (F.neg (F.mul (ofNat F 2) (F.mul (F.sub k n) (F.sub q (F.sub n a))))) u := by
  dsimp only
  rw [h_uss, F.sub_eq, ← F.neg_mul, ← F.right_distrib]
  congr 1
  have h_b : F.mul beta (F.mul r2 (F.sub (F.mul f f) F.one)) =
      F.neg (F.mul beta (F.mul r2 (F.sub F.one (F.mul f f)))) := by
    rw [← F.mul_neg, ← F.mul_neg]
    congr 2
    rw [F.sub_eq, F.sub_eq, neg_add, F.neg_neg, F.add_comm]
  rw [h_b]
  rw [log_radius_coeff_cancel F (F.mul (F.sub k a) (F.sub k a))
        (F.mul (F.sub k n) (F.sub k n)) (F.mul (ofNat F 2) (F.mul (F.sub k n) q))
        (F.mul (F.sub n a) (F.sub n a)) (F.mul beta (F.mul r2 (F.sub F.one (F.mul f f))))]
  rw [kn_na_cross_identity F k n a]
  symm
  rw [F.sub_eq, F.sub_eq, F.left_distrib, F.left_distrib,
      F.mul_neg, F.mul_neg, neg_add, F.neg_neg, F.add_comm, ← F.sub_eq]

/-- At beta = 1 (q = n - a), r^2 L_k(r^{k-n} f) = 0 identically. -/
theorem bogomolny_kernel_vanishes {R : Type} (F : OrderedFieldOps R)
    (u uss k n a r2 f : R)
    (h_q : uss = F.mul (F.sub (F.add (F.add (F.mul (F.sub k n) (F.sub k n))
                                            (F.mul (ofNat F 2) (F.mul (F.sub k n) (F.sub n a))))
                                     (F.mul (F.sub n a) (F.sub n a)))
                              (F.mul F.one (F.mul r2 (F.sub F.one (F.mul f f))))) u) :
    F.sub (F.mul (F.add (F.mul (F.sub k a) (F.sub k a))
                        (F.mul F.one (F.mul r2 (F.sub (F.mul f f) F.one)))) u) uss = F.zero := by
  rw [log_radius_supersolution_identity F u uss k n a (F.sub n a) F.one r2 f h_q]
  rw [sub_self, F.mul_zero, F.mul_zero, neg_zero, F.zero_mul]

/-- For beta < 1 (q > n - a) and k < n with u > 0, r^2 L_k(u) > 0 (positive supersolution). -/
theorem subcritical_supersolution_pos {R : Type} (F : OrderedFieldOps R)
    {u uss k n a q beta r2 f : R}
    (h_kn : F.lt k n) (h_q : F.lt (F.sub n a) q) (hu : F.lt F.zero u)
    (h_uss : uss = F.mul (F.sub (F.add (F.add (F.mul (F.sub k n) (F.sub k n))
                                               (F.mul (ofNat F 2) (F.mul (F.sub k n) q)))
                                        (F.mul (F.sub n a) (F.sub n a)))
                                 (F.mul beta (F.mul r2 (F.sub F.one (F.mul f f))))) u) :
    F.lt F.zero (F.sub (F.mul (F.add (F.mul (F.sub k a) (F.sub k a))
                                     (F.mul beta (F.mul r2 (F.sub (F.mul f f) F.one)))) u) uss) := by
  rw [log_radius_supersolution_identity F u uss k n a q beta r2 f h_uss]
  have h_kn_neg : F.lt (F.sub k n) F.zero := by
    have h := F.add_lt_add_left (F.neg n) h_kn
    rw [F.add_comm (F.neg n) n, F.add_neg, F.add_comm (F.neg n) k, ← F.sub_eq] at h
    exact h
  have h_q_pos : F.lt F.zero (F.sub q (F.sub n a)) := sub_pos_of_lt F h_q
  have h_prod_neg : F.lt (F.mul (F.sub k n) (F.sub q (F.sub n a))) F.zero :=
    mul_neg_pos F h_kn_neg h_q_pos
  have h_2prod_neg : F.lt (F.mul (ofNat F 2) (F.mul (F.sub k n) (F.sub q (F.sub n a)))) F.zero :=
    mul_pos_neg F (ofNat_pos F 1) h_prod_neg
  exact F.mul_pos (neg_pos_of_neg F h_2prod_neg) hu

/-- For beta > 1 (q < n - a) and k < n with u > 0, r^2 L_k(u) < 0 (negative Rayleigh test core). -/
theorem supercritical_negative_test {R : Type} (F : OrderedFieldOps R)
    {u uss k n a q beta r2 f : R}
    (h_kn : F.lt k n) (h_q : F.lt q (F.sub n a)) (hu : F.lt F.zero u)
    (h_uss : uss = F.mul (F.sub (F.add (F.add (F.mul (F.sub k n) (F.sub k n))
                                               (F.mul (ofNat F 2) (F.mul (F.sub k n) q)))
                                        (F.mul (F.sub n a) (F.sub n a)))
                                 (F.mul beta (F.mul r2 (F.sub F.one (F.mul f f))))) u) :
    F.lt (F.sub (F.mul (F.add (F.mul (F.sub k a) (F.sub k a))
                               (F.mul beta (F.mul r2 (F.sub (F.mul f f) F.one)))) u) uss) F.zero := by
  rw [log_radius_supersolution_identity F u uss k n a q beta r2 f h_uss]
  have h_kn_neg : F.lt (F.sub k n) F.zero := by
    have h := F.add_lt_add_left (F.neg n) h_kn
    rw [F.add_comm (F.neg n) n, F.add_neg, F.add_comm (F.neg n) k, ← F.sub_eq] at h
    exact h
  have h_q_neg : F.lt (F.sub q (F.sub n a)) F.zero := by
    have h := F.add_lt_add_left (F.neg (F.sub n a)) h_q
    rw [F.add_comm (F.neg (F.sub n a)) (F.sub n a), F.add_neg,
        F.add_comm (F.neg (F.sub n a)) q, ← F.sub_eq] at h
    exact h
  have h_prod_pos : F.lt F.zero (F.mul (F.sub k n) (F.sub q (F.sub n a))) :=
    mul_neg_neg F h_kn_neg h_q_neg
  have h_2prod_pos : F.lt F.zero (F.mul (ofNat F 2) (F.mul (F.sub k n) (F.sub q (F.sub n a)))) :=
    F.mul_pos (ofNat_pos F 1) h_prod_pos
  exact mul_neg_pos F (neg_neg_of_pos F h_2prod_pos) hu

end SemilocalVortex
