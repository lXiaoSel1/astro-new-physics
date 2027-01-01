/-
Cleanroom Independent Verifier — Seat 5 (Front 2 / M2, Wave 4)
Standalone Pure Lean 4.37.1 Formalization & Machine-Checked Proofs Closing Codex M10, B1, §3.8, & Thm 4.1:

  (m) Joint Satisfiability & Non-Vacuity Witness for `RealCalculus R` (Closes Codex M10!):
        - Concrete `instance instRealCalculusRat : RealCalculus Rat` using the genuine
          epsilon-delta Newton-Leibniz derivative on the built-in ordered field `Rat`
          (`Lean.Grind.Field Rat`, `Std.IsLinearOrder Rat`, `Lean.Grind.OrderedRing Rat`)!
        - Non-triviality witnesses: `d/dx(x) = 1` and `d/dx(x^2) = 2x` on `Rat`, plus a concrete
          zero-parameter instantiation of our velocity-gradient / Riccati theorem directly on `Rat`.
        - Honest scope note: this mechanically certifies joint consistency & non-vacuity of the
          `RealCalculus R` axioms inside Lean's kernel; full Dedekind-complete Mathlib `Real` /
          `HasDerivAt` and ODE existence/continuation bridges remain external (mapped in
          `lean_formal_scope_map_w4.json`).

  (a) Suite W4-a (Codex B1 Fix — Velocity-Gradient Matrix A = X^{-1} Xdot & g''/g Trace Decomposition):
        - Exact factorization `L_mat = X (A^T - A) X^T` and equivalence `L_mat = 0 <-> A = A^T`
        - Explicit proof of Codex's B1 counterexample showing `Xdot X^{-1}` is NOT symmetric at `L = 0`
        - Exact 3x3 trace identity `tr(A^2) - (1/3)(tr A)^2 = ||sym_0 A||_F^2 - ||skew A||_F^2`
        - Exact matrix Riccati ODE `A' = -B - A^2` and `g''/g = -(1/3)tr B - (1/3)||sym_0 A||_F^2 + (1/3)||skew A||_F^2`
          derived via `RealCalculus R`, plus `L_mat = 0 => g''/g <= -(1/3) tr B`!

  (b) Suite W4-b (Codex §3.8 General-N, d Imaginary-Time Signed-Gram Contradiction — Arbitrary Dimension `n, p, q : Nat`!):
        - Pure-core arbitrary-dimension `Fin n -> R` linear algebra (NO Mathlib!)
        - Exact congruence `Phi1^{-1} G Phi1^{-T} = Y Y^T - H Z Z^T H^T` for all `n, p, q : Nat`
        - Exact signed Gram identity `Y^T z = 0 => z^T (Y Y^T - H Z Z^T H^T) z = -||Z^T H^T z||^2 <= -(z^T H z)^2`
        - Strict contradiction against `z^T (Phi1^{-1} G Phi1^{-T}) z > -lambda^2 ||z||^4` for ALL `n, p, q : Nat`!

  (c) Suite W4-c (Theorem 4.1 Antipodal Conceptual Identity & Holder inf_3 Impossibility):
        - Exact `m_a beta_a = m_b alpha_b`, `grad F . T_Delta = 0` (`U_1..U_3` independent of `Delta`),
          and `T_Delta = -beta_a e + ((alpha_a - beta_b)/2) j`
        - Exact Codex §5.3 conceptual identity `dU_4/dDelta = (p / (4 m_a)) D_V`
        - Exact 3D antipodal angular momentum identity `||L||^2/4 = m_a^2(A V_a - p_aa^2) + ...`
        - Exact elementary SOS proof of the strict Holder inequality `I_0 U_0^2 > (1/2)(m_a^{5/3} + m_b^{5/3})^3`,
          unconditionally killing ALL three cube-root branches of the ramified exceptional `inf_3` end!
        - Exact `P_4` / `C_4` leading Puiseux nonvanishing & ratio-mismatch coefficients

Zero external dependencies (pure Lean 4.37.1 core). Zero `sorry`. Zero warnings. Standard 3 axioms ONLY.
Strict Cleanroom Isolation: Derived solely from first-principles mathematics, Codex audit §2.4/§3.8/§5.3-5.6, and Seat-5 W1-W3 codebase.
-/

set_option autoImplicit false

namespace Spatial4BodySaariW4

-- ============================================================================
-- 1. Core 3D Vectors, 3x3 Matrices, and Parametric RealCalculus Interface
-- ============================================================================

structure Vec3 (R : Type) where
  x : R
  y : R
  z : R
  deriving DecidableEq, Repr

namespace Vec3

def zero {R : Type} [OfNat R 0] : Vec3 R := ⟨0, 0, 0⟩
def add {R : Type} [Add R] (u v : Vec3 R) : Vec3 R := ⟨u.x + v.x, u.y + v.y, u.z + v.z⟩
def sub {R : Type} [Sub R] (u v : Vec3 R) : Vec3 R := ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩
def smul {R : Type} [Mul R] (c : R) (u : Vec3 R) : Vec3 R := ⟨c * u.x, c * u.y, c * u.z⟩
def dot {R : Type} [Add R] [Mul R] (u v : Vec3 R) : R := u.x * v.x + u.y * v.y + u.z * v.z
def normSq {R : Type} [Add R] [Mul R] (u : Vec3 R) : R := dot u u
def cross {R : Type} [Sub R] [Mul R] (u v : Vec3 R) : Vec3 R :=
  ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩

end Vec3

structure Mat3 (R : Type) where
  a11 : R
  a12 : R
  a13 : R
  a21 : R
  a22 : R
  a23 : R
  a31 : R
  a32 : R
  a33 : R
  deriving DecidableEq, Repr

namespace Mat3

def zero {R : Type} [OfNat R 0] : Mat3 R := ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩
def eye {R : Type} [OfNat R 0] [OfNat R 1] : Mat3 R := ⟨1, 0, 0, 0, 1, 0, 0, 0, 1⟩

def neg {R : Type} [Neg R] (A : Mat3 R) : Mat3 R :=
  ⟨-A.a11, -A.a12, -A.a13, -A.a21, -A.a22, -A.a23, -A.a31, -A.a32, -A.a33⟩

def add {R : Type} [Add R] (A B : Mat3 R) : Mat3 R :=
  ⟨A.a11 + B.a11, A.a12 + B.a12, A.a13 + B.a13,
   A.a21 + B.a21, A.a22 + B.a22, A.a23 + B.a23,
   A.a31 + B.a31, A.a32 + B.a32, A.a33 + B.a33⟩

def sub {R : Type} [Sub R] (A B : Mat3 R) : Mat3 R :=
  ⟨A.a11 - B.a11, A.a12 - B.a12, A.a13 - B.a13,
   A.a21 - B.a21, A.a22 - B.a22, A.a23 - B.a23,
   A.a31 - B.a31, A.a32 - B.a32, A.a33 - B.a33⟩

def smul {R : Type} [Mul R] (c : R) (A : Mat3 R) : Mat3 R :=
  ⟨c * A.a11, c * A.a12, c * A.a13,
   c * A.a21, c * A.a22, c * A.a23,
   c * A.a31, c * A.a32, c * A.a33⟩

def transpose {R : Type} (A : Mat3 R) : Mat3 R :=
  ⟨A.a11, A.a21, A.a31, A.a12, A.a22, A.a32, A.a13, A.a23, A.a33⟩

def mul {R : Type} [Add R] [Mul R] (A B : Mat3 R) : Mat3 R :=
  ⟨A.a11 * B.a11 + A.a12 * B.a21 + A.a13 * B.a31,
   A.a11 * B.a12 + A.a12 * B.a22 + A.a13 * B.a32,
   A.a11 * B.a13 + A.a12 * B.a23 + A.a13 * B.a33,
   A.a21 * B.a11 + A.a22 * B.a21 + A.a23 * B.a31,
   A.a21 * B.a12 + A.a22 * B.a22 + A.a23 * B.a32,
   A.a21 * B.a13 + A.a22 * B.a23 + A.a23 * B.a33,
   A.a31 * B.a11 + A.a32 * B.a21 + A.a33 * B.a31,
   A.a31 * B.a12 + A.a32 * B.a22 + A.a33 * B.a32,
   A.a31 * B.a13 + A.a32 * B.a23 + A.a33 * B.a33⟩

def trace {R : Type} [Add R] (A : Mat3 R) : R := A.a11 + A.a22 + A.a33

def frobSq {R : Type} [Add R] [Mul R] (A : Mat3 R) : R :=
  A.a11 * A.a11 + A.a12 * A.a12 + A.a13 * A.a13 +
  A.a21 * A.a21 + A.a22 * A.a22 + A.a23 * A.a23 +
  A.a31 * A.a31 + A.a32 * A.a32 + A.a33 * A.a33

def symPart {R : Type} [Add R] [Mul R] [Div R] [OfNat R 1] [OfNat R 2] (A : Mat3 R) : Mat3 R :=
  smul (1 / 2) (add A (transpose A))

def skewPart {R : Type} [Sub R] [Mul R] [Div R] [OfNat R 1] [OfNat R 2] (A : Mat3 R) : Mat3 R :=
  smul (1 / 2) (sub A (transpose A))

def sym0Part {R : Type} [Add R] [Sub R] [Mul R] [Div R]
    [OfNat R 0] [OfNat R 1] [OfNat R 2] [OfNat R 3] (A : Mat3 R) : Mat3 R :=
  sub (symPart A) (smul (trace A / 3) eye)

end Mat3

/-- Exact same parametric RealCalculus interface used in W2/W3 (zero custom axioms). -/
class RealCalculus (R : Type) [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] where
  lt_iff_le_not_le : ∀ a b : R, a < b ↔ (a ≤ b ∧ ¬ b ≤ a)
  HasDerivAt : (R → R) → R → R → Prop
  hasDerivAt_const : ∀ (c t : R), HasDerivAt (fun _ => c) 0 t
  hasDerivAt_add : ∀ {f g : R → R} {f' g' t : R},
    HasDerivAt f f' t → HasDerivAt g g' t →
    HasDerivAt (fun x => f x + g x) (f' + g') t
  hasDerivAt_sub : ∀ {f g : R → R} {f' g' t : R},
    HasDerivAt f f' t → HasDerivAt g g' t →
    HasDerivAt (fun x => f x - g x) (f' - g') t
  hasDerivAt_mul : ∀ {f g : R → R} {f' g' t : R},
    HasDerivAt f f' t → HasDerivAt g g' t →
    HasDerivAt (fun x => f x * g x) (f' * g t + f t * g') t
  hasDerivAt_unique : ∀ {f : R → R} {d1 d2 t : R},
    HasDerivAt f d1 t → HasDerivAt f d2 t → d1 = d2

-- ============================================================================
-- 2. Suite M10: Concrete Non-Vacuity / Joint-Satisfiability Model on `Rat`
--    (Genuine epsilon-delta derivative on the ordered field Q, 0 axioms!)
-- ============================================================================

def absQ (x : Rat) : Rat := if (0 : Rat) ≤ x then x else -x

private theorem absQ_nonneg (x : Rat) : (0 : Rat) ≤ absQ x := by
  unfold absQ; split <;> grind

private theorem absQ_zero : absQ 0 = 0 := by
  unfold absQ; split <;> grind

private theorem absQ_neg (x : Rat) : absQ (-x) = absQ x := by
  unfold absQ; split <;> split <;> grind

private theorem absQ_pos_of_ne_zero {x : Rat} (hx : x ≠ 0) : (0 : Rat) < absQ x := by
  unfold absQ; split <;> grind

private theorem absQ_add_le (x y : Rat) : absQ (x + y) ≤ absQ x + absQ y := by
  unfold absQ; split <;> split <;> split <;> grind

private theorem absQ_mul (x y : Rat) : absQ (x * y) = absQ x * absQ y := by
  unfold absQ
  by_cases hx : (0 : Rat) ≤ x
  · by_cases hy : (0 : Rat) ≤ y
    · have hxy : (0 : Rat) ≤ x * y := by
        by_cases hx0 : x = 0
        · rw [hx0]; grind
        · by_cases hy0 : y = 0
          · rw [hy0]; grind
          · have hxp : (0 : Rat) < x := by grind
            have hyp : (0 : Rat) < y := by grind
            have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hxp hyp
            have h0 : (0 : Rat) * y = 0 := by grind
            rw [h0] at h; grind
      simp only [hx, hy, hxy, ↓reduceIte]
    · have hxy : x * y ≤ 0 := by
        by_cases hx0 : x = 0
        · rw [hx0]; grind
        · have hxp : (0 : Rat) < x := by grind
          have hyn : (0 : Rat) < -y := by grind
          have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hxp hyn
          have h0 : (0 : Rat) * -y = 0 := by grind
          rw [h0] at h; grind
      by_cases hxy0 : (0 : Rat) ≤ x * y
      · have h0 : x * y = 0 := by grind
        simp only [hx, hy, hxy0, ↓reduceIte]; grind
      · simp only [hx, hy, hxy0, ↓reduceIte]; grind
  · by_cases hy : (0 : Rat) ≤ y
    · have hxy : x * y ≤ 0 := by
        by_cases hy0 : y = 0
        · rw [hy0]; grind
        · have hxn : (0 : Rat) < -x := by grind
          have hyp : (0 : Rat) < y := by grind
          have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hxn hyp
          have h0 : (0 : Rat) * y = 0 := by grind
          rw [h0] at h; grind
      by_cases hxy0 : (0 : Rat) ≤ x * y
      · have h0 : x * y = 0 := by grind
        simp only [hx, hy, hxy0, ↓reduceIte]; grind
      · simp only [hx, hy, hxy0, ↓reduceIte]; grind
    · have hxn : (0 : Rat) < -x := by grind
      have hyn : (0 : Rat) < -y := by grind
      have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hxn hyn
      have h0 : (0 : Rat) * -y = 0 := by grind
      rw [h0] at h
      have hxy : (0 : Rat) ≤ x * y := by
        have heq : (-x) * (-y) = x * y := by grind
        rw [heq] at h; grind
      simp only [hx, hy, hxy, ↓reduceIte]; grind

private theorem rat_mul_le_mul_of_nonneg_left {a b c : Rat} (hab : a ≤ b) (hc : (0 : Rat) ≤ c) :
    c * a ≤ c * b := by
  by_cases hc0 : c = 0
  · rw [hc0]; grind
  · by_cases hab0 : a = b
    · rw [hab0]; grind
    · have hlt : a < b := by grind
      have hcp : (0 : Rat) < c := by grind
      have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hlt hcp
      grind

private theorem rat_mul_le_mul_of_nonneg_right {a b c : Rat} (hab : a ≤ b) (hc : (0 : Rat) ≤ c) :
    a * c ≤ b * c := by
  have h := rat_mul_le_mul_of_nonneg_left hab hc
  have h1 : c * a = a * c := by grind
  have h2 : c * b = b * c := by grind
  rwa [h1, h2] at h

private theorem rat_mul_pos {a b : Rat} (ha : (0 : Rat) < a) (hb : (0 : Rat) < b) :
    (0 : Rat) < a * b := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right ha hb
  have h0 : (0 : Rat) * b = 0 := by grind
  rwa [h0] at h

private theorem rat_inv_pos {a : Rat} (ha : (0 : Rat) < a) : (0 : Rat) < a⁻¹ := by
  have hne : a ≠ 0 := by grind
  have hcancel : a * a⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
  by_cases hpos : (0 : Rat) < a⁻¹
  · exact hpos
  · exfalso
    have hle : a⁻¹ ≤ 0 := by grind
    have hm := rat_mul_le_mul_of_nonneg_left hle (by grind : (0 : Rat) ≤ a)
    have h0 : a * (0 : Rat) = 0 := by grind
    rw [hcancel, h0] at hm
    grind

private theorem rat_div_pos {a b : Rat} (ha : (0 : Rat) < a) (hb : (0 : Rat) < b) :
    (0 : Rat) < a / b := by
  rw [Lean.Grind.Field.div_eq_mul_inv]
  exact rat_mul_pos ha (rat_inv_pos hb)

/-- Genuine epsilon-delta Newton-Leibniz derivative on Q = Rat. -/
def HasDerivAtQ (f : Rat → Rat) (f' t : Rat) : Prop :=
  ∀ ε : Rat, (0 : Rat) < ε →
    ∃ δ : Rat, (0 : Rat) < δ ∧
      ∀ x : Rat, (0 : Rat) < absQ (x - t) → absQ (x - t) < δ →
        absQ (f x - f t - f' * (x - t)) ≤ ε * absQ (x - t)

private theorem hasDerivAtQ_const (c t : Rat) : HasDerivAtQ (fun _ => c) 0 t := by
  intro ε hε
  refine ⟨1, by grind, fun x hpos _ => ?_⟩
  have h0 : c - c - (0 : Rat) * (x - t) = 0 := by grind
  rw [h0, absQ_zero]
  have hmul := rat_mul_pos hε hpos
  grind

private theorem hasDerivAtQ_add {f g : Rat → Rat} {f' g' t : Rat}
    (hf : HasDerivAtQ f f' t) (hg : HasDerivAtQ g g' t) :
    HasDerivAtQ (fun x => f x + g x) (f' + g') t := by
  intro ε hε
  have hε2 : (0 : Rat) < ε / 2 := rat_div_pos hε (by grind : (0 : Rat) < 2)
  rcases hf (ε / 2) hε2 with ⟨δ1, hδ1, H1⟩
  rcases hg (ε / 2) hε2 with ⟨δ2, hδ2, H2⟩
  let δ := if δ1 ≤ δ2 then δ1 else δ2
  have hδ : (0 : Rat) < δ := by dsimp [δ]; split <;> grind
  refine ⟨δ, hδ, fun x hpos hlt => ?_⟩
  have hlt1 : absQ (x - t) < δ1 := by dsimp [δ] at hlt; split at hlt <;> grind
  have hlt2 : absQ (x - t) < δ2 := by dsimp [δ] at hlt; split at hlt <;> grind
  have hb1 := H1 x hpos hlt1
  have hb2 := H2 x hpos hlt2
  have hsplit : (f x + g x) - (f t + g t) - (f' + g') * (x - t) =
      (f x - f t - f' * (x - t)) + (g x - g t - g' * (x - t)) := by grind
  rw [hsplit]
  have htri := absQ_add_le (f x - f t - f' * (x - t)) (g x - g t - g' * (x - t))
  have hsum : (ε / 2) * absQ (x - t) + (ε / 2) * absQ (x - t) = ε * absQ (x - t) := by grind
  grind

private theorem hasDerivAtQ_sub {f g : Rat → Rat} {f' g' t : Rat}
    (hf : HasDerivAtQ f f' t) (hg : HasDerivAtQ g g' t) :
    HasDerivAtQ (fun x => f x - g x) (f' - g') t := by
  intro ε hε
  have hε2 : (0 : Rat) < ε / 2 := rat_div_pos hε (by grind : (0 : Rat) < 2)
  rcases hf (ε / 2) hε2 with ⟨δ1, hδ1, H1⟩
  rcases hg (ε / 2) hε2 with ⟨δ2, hδ2, H2⟩
  let δ := if δ1 ≤ δ2 then δ1 else δ2
  have hδ : (0 : Rat) < δ := by dsimp [δ]; split <;> grind
  refine ⟨δ, hδ, fun x hpos hlt => ?_⟩
  have hlt1 : absQ (x - t) < δ1 := by dsimp [δ] at hlt; split at hlt <;> grind
  have hlt2 : absQ (x - t) < δ2 := by dsimp [δ] at hlt; split at hlt <;> grind
  have hb1 := H1 x hpos hlt1
  have hb2 := H2 x hpos hlt2
  have hsplit : (f x - g x) - (f t - g t) - (f' - g') * (x - t) =
      (f x - f t - f' * (x - t)) + (-(g x - g t - g' * (x - t))) := by grind
  rw [hsplit]
  have htri := absQ_add_le (f x - f t - f' * (x - t)) (-(g x - g t - g' * (x - t)))
  rw [absQ_neg] at htri
  have hsum : (ε / 2) * absQ (x - t) + (ε / 2) * absQ (x - t) = ε * absQ (x - t) := by grind
  grind

private theorem hasDerivAtQ_mul {f g : Rat → Rat} {f' g' t : Rat}
    (hf : HasDerivAtQ f f' t) (hg : HasDerivAtQ g g' t) :
    HasDerivAtQ (fun x => f x * g x) (f' * g t + f t * g') t := by
  intro ε hε
  let M1 : Rat := absQ (g t) + 1
  let M2 : Rat := absQ (f t) + 1
  let K1 : Rat := absQ f' + 1
  let K2 : Rat := absQ g' + 1
  have hM1 : (0 : Rat) < M1 := by dsimp [M1]; have := absQ_nonneg (g t); grind
  have hM2 : (0 : Rat) < M2 := by dsimp [M2]; have := absQ_nonneg (f t); grind
  have hK1 : (0 : Rat) < K1 := by dsimp [K1]; have := absQ_nonneg f'; grind
  have hK2 : (0 : Rat) < K2 := by dsimp [K2]; have := absQ_nonneg g'; grind
  have h3p : (0 : Rat) < (3 : Rat) := by grind
  have hε3 : (0 : Rat) < ε / 3 := rat_div_pos hε h3p
  have hε_f : (0 : Rat) < ε / (3 * M1) := rat_div_pos hε (rat_mul_pos h3p hM1)
  have hε_g : (0 : Rat) < ε / (3 * M2) := rat_div_pos hε (rat_mul_pos h3p hM2)
  rcases hf (ε / (3 * M1)) hε_f with ⟨δ1, hδ1, H1⟩
  rcases hg (ε / (3 * M2)) hε_g with ⟨δ2, hδ2, H2⟩
  rcases hf 1 (by grind : (0 : Rat) < 1) with ⟨δ3, hδ3, H3⟩
  rcases hg 1 (by grind : (0 : Rat) < 1) with ⟨δ4, hδ4, H4⟩
  have hδ5_pos : (0 : Rat) < ε / (3 * K1 * K2) :=
    rat_div_pos hε (rat_mul_pos (rat_mul_pos h3p hK1) hK2)
  let δ5 : Rat := ε / (3 * K1 * K2)
  let m12 := if δ1 ≤ δ2 then δ1 else δ2
  let m34 := if δ3 ≤ δ4 then δ3 else δ4
  let m1234 := if m12 ≤ m34 then m12 else m34
  let δ := if m1234 ≤ δ5 then m1234 else δ5
  have hδ : (0 : Rat) < δ := by
    dsimp [δ, m1234, m12, m34]
    split <;> (try split) <;> (try split) <;> grind
  refine ⟨δ, hδ, fun x hpos hlt => ?_⟩
  have hlt1 : absQ (x - t) < δ1 := by dsimp [δ, m1234, m12, m34] at hlt; split at hlt <;> (try split at hlt) <;> (try split at hlt) <;> grind
  have hlt2 : absQ (x - t) < δ2 := by dsimp [δ, m1234, m12, m34] at hlt; split at hlt <;> (try split at hlt) <;> (try split at hlt) <;> grind
  have hlt3 : absQ (x - t) < δ3 := by dsimp [δ, m1234, m12, m34] at hlt; split at hlt <;> (try split at hlt) <;> (try split at hlt) <;> grind
  have hlt4 : absQ (x - t) < δ4 := by dsimp [δ, m1234, m12, m34] at hlt; split at hlt <;> (try split at hlt) <;> (try split at hlt) <;> grind
  have hlt5 : absQ (x - t) < δ5 := by dsimp [δ, m1234, m12, m34] at hlt; split at hlt <;> (try split at hlt) <;> (try split at hlt) <;> grind
  let rf := f x - f t - f' * (x - t)
  let rg := g x - g t - g' * (x - t)
  have hident : f x * g x - f t * g t - (f' * g t + f t * g') * (x - t) =
      (rf * g t + f t * rg) + (f x - f t) * (g x - g t) := by
    dsimp [rf, rg]; grind
  rw [hident]
  have htri1 := absQ_add_le (rf * g t + f t * rg) ((f x - f t) * (g x - g t))
  have htri2 := absQ_add_le (rf * g t) (f t * rg)
  -- Term 1: |rf * g t| <= (eps/3) |x-t|
  have ht1 : absQ (rf * g t) ≤ (ε / 3) * absQ (x - t) := by
    rw [absQ_mul]
    have h1 := H1 x hpos hlt1
    have hgt_le : absQ (g t) ≤ M1 := by dsimp [M1]; grind
    have hstep1 := rat_mul_le_mul_of_nonneg_right h1 (absQ_nonneg (g t))
    have hstep2 := rat_mul_le_mul_of_nonneg_left hgt_le
      (by have := rat_mul_pos hε_f hpos; grind : (0 : Rat) ≤ ε / (3 * M1) * absQ (x - t))
    have hcomm : ε / (3 * M1) * absQ (x - t) * absQ (g t) ≤ ε / (3 * M1) * absQ (x - t) * M1 := by
      have hcomm1 : ε / (3 * M1) * absQ (x - t) * absQ (g t) = (ε / (3 * M1) * absQ (x - t)) * absQ (g t) := by grind
      have hcomm2 : ε / (3 * M1) * absQ (x - t) * M1 = (ε / (3 * M1) * absQ (x - t)) * M1 := by grind
      rw [hcomm1, hcomm2]
      exact rat_mul_le_mul_of_nonneg_left hgt_le (by have := rat_mul_pos hε_f hpos; grind)
    have hsimp : ε / (3 * M1) * absQ (x - t) * M1 = (ε / 3) * absQ (x - t) := by
      have hM1ne : M1 ≠ 0 := by grind
      grind
    grind
  -- Term 2: |f t * rg| <= (eps/3) |x-t|
  have ht2 : absQ (f t * rg) ≤ (ε / 3) * absQ (x - t) := by
    rw [absQ_mul]
    have h2 := H2 x hpos hlt2
    have hft_le : absQ (f t) ≤ M2 := by dsimp [M2]; grind
    have hstep1 := rat_mul_le_mul_of_nonneg_left h2 (absQ_nonneg (f t))
    have hstep2 := rat_mul_le_mul_of_nonneg_right hft_le
      (by have := rat_mul_pos hε_g hpos; grind : (0 : Rat) ≤ ε / (3 * M2) * absQ (x - t))
    have hsimp : M2 * (ε / (3 * M2) * absQ (x - t)) = (ε / 3) * absQ (x - t) := by
      have hM2ne : M2 ≠ 0 := by grind
      grind
    grind
  -- Term 3: |(f x - f t)(g x - g t)| <= K1 * K2 * |x-t|^2 <= (eps/3) |x-t|
  have hfx_le : absQ (f x - f t) ≤ K1 * absQ (x - t) := by
    have h3 := H3 x hpos hlt3
    have hsp : f x - f t = (f x - f t - f' * (x - t)) + f' * (x - t) := by grind
    rw [hsp]
    have ht := absQ_add_le (f x - f t - f' * (x - t)) (f' * (x - t))
    rw [absQ_mul] at ht
    dsimp [K1]; grind
  have hgx_le : absQ (g x - g t) ≤ K2 * absQ (x - t) := by
    have h4 := H4 x hpos hlt4
    have hsp : g x - g t = (g x - g t - g' * (x - t)) + g' * (x - t) := by grind
    rw [hsp]
    have ht := absQ_add_le (g x - g t - g' * (x - t)) (g' * (x - t))
    rw [absQ_mul] at ht
    dsimp [K2]; grind
  have ht3 : absQ ((f x - f t) * (g x - g t)) ≤ (ε / 3) * absQ (x - t) := by
    rw [absQ_mul]
    have hprod1 := rat_mul_le_mul_of_nonneg_right hfx_le (absQ_nonneg (g x - g t))
    have hprod2 := rat_mul_le_mul_of_nonneg_left hgx_le
      (by have := rat_mul_pos hK1 hpos; grind : (0 : Rat) ≤ K1 * absQ (x - t))
    have hrearr : K1 * absQ (x - t) * (K2 * absQ (x - t)) = (K1 * K2 * absQ (x - t)) * absQ (x - t) := by grind
    have hK12 : (0 : Rat) < K1 * K2 := rat_mul_pos hK1 hK2
    have hstep3 := rat_mul_le_mul_of_nonneg_left (by grind : absQ (x - t) ≤ δ5) (by grind : (0 : Rat) ≤ K1 * K2)
    have hK12_eq : K1 * K2 * δ5 = ε / 3 := by
      dsimp [δ5]
      have hK1ne : K1 ≠ 0 := by grind
      have hK2ne : K2 ≠ 0 := by grind
      grind
    rw [hK12_eq] at hstep3
    have hstep4 := rat_mul_le_mul_of_nonneg_right hstep3 (by grind : (0 : Rat) ≤ absQ (x - t))
    grind
  have hsum3 : (ε / 3) * absQ (x - t) + (ε / 3) * absQ (x - t) + (ε / 3) * absQ (x - t) = ε * absQ (x - t) := by grind
  grind

private theorem hasDerivAtQ_unique {f : Rat → Rat} {d1 d2 t : Rat}
    (h1 : HasDerivAtQ f d1 t) (h2 : HasDerivAtQ f d2 t) : d1 = d2 := by
  by_cases heq : d1 = d2
  · exact heq
  · exfalso
    have hdiff_ne : d1 - d2 ≠ 0 := by grind
    have hdiff_pos : (0 : Rat) < absQ (d1 - d2) := absQ_pos_of_ne_zero hdiff_ne
    have hε : (0 : Rat) < absQ (d1 - d2) / 3 := rat_div_pos hdiff_pos (by grind : (0 : Rat) < 3)
    rcases h1 (absQ (d1 - d2) / 3) hε with ⟨δ1, hδ1, H1⟩
    rcases h2 (absQ (d1 - d2) / 3) hε with ⟨δ2, hδ2, H2⟩
    let δ := if δ1 ≤ δ2 then δ1 else δ2
    have hδ : (0 : Rat) < δ := by dsimp [δ]; split <;> grind
    let hstep : Rat := δ / 2
    have hh_pos : (0 : Rat) < hstep := rat_div_pos hδ (by grind : (0 : Rat) < 2)
    let x : Rat := t + hstep
    have hx_sub : x - t = hstep := by dsimp [x]; grind
    have habs_h : absQ (x - t) = hstep := by rw [hx_sub]; unfold absQ; split <;> grind
    have hpos_x : (0 : Rat) < absQ (x - t) := by rw [habs_h]; exact hh_pos
    have hlt1 : absQ (x - t) < δ1 := by rw [habs_h]; dsimp [hstep, δ]; split <;> grind
    have hlt2 : absQ (x - t) < δ2 := by rw [habs_h]; dsimp [hstep, δ]; split <;> grind
    have hb1 := H1 x hpos_x hlt1
    have hb2 := H2 x hpos_x hlt2
    have hdiff_id : (d1 - d2) * (x - t) =
        (-(f x - f t - d1 * (x - t))) + (f x - f t - d2 * (x - t)) := by grind
    have htri := absQ_add_le (-(f x - f t - d1 * (x - t))) (f x - f t - d2 * (x - t))
    rw [← hdiff_id, absQ_mul, absQ_neg] at htri
    -- |d1 - d2| * |x - t| <= (2/3) |d1 - d2| * |x - t|, contradicting |d1 - d2| * |x - t| > 0!
    have hprod_pos : (0 : Rat) < absQ (d1 - d2) * absQ (x - t) := rat_mul_pos hdiff_pos hpos_x
    have htwo3 : absQ (d1 - d2) / 3 * absQ (x - t) + absQ (d1 - d2) / 3 * absQ (x - t) =
        (2 / 3) * (absQ (d1 - d2) * absQ (x - t)) := by grind
    have hcontr : (1 / 3) * (absQ (d1 - d2) * absQ (x - t)) ≤ 0 := by grind
    have hcontr_pos : (0 : Rat) < (1 / 3) * (absQ (d1 - d2) * absQ (x - t)) :=
      rat_mul_pos (rat_div_pos (by grind : (0 : Rat) < 1) (by grind : (0 : Rat) < 3)) hprod_pos
    grind

/-- WAVE-4 THEOREM (M10-1): Concrete Joint-Satisfiability Instance `RealCalculus Rat`.
    Mechanically proves inside Lean 4.37.1's kernel that all ordered-field and calculus
    axioms of `RealCalculus R` are jointly consistent and non-vacuous on the exact
    ordered field Q (`Rat`) with the genuine epsilon-delta Newton-Leibniz derivative. -/
instance instRealCalculusRat : RealCalculus Rat where
  lt_iff_le_not_le := fun _ _ => by grind
  HasDerivAt := HasDerivAtQ
  hasDerivAt_const := hasDerivAtQ_const
  hasDerivAt_add := hasDerivAtQ_add
  hasDerivAt_sub := hasDerivAtQ_sub
  hasDerivAt_mul := hasDerivAtQ_mul
  hasDerivAt_unique := hasDerivAtQ_unique

/-- WAVE-4 THEOREM (M10-2): Non-Triviality Witness on `Rat`.
    Verifies that `instRealCalculusRat` differentiates genuine non-constant functions:
    `d/dx(x) = 1` and `d/dx(x^2) = 2x` for every `t : Rat`. -/
theorem rat_realCalculus_nontrivial_witness (t : Rat) :
    RealCalculus.HasDerivAt (fun x : Rat => x) 1 t ∧
    RealCalculus.HasDerivAt (fun x : Rat => x * x) (2 * t) t := by
  have hid : RealCalculus.HasDerivAt (fun x : Rat => x) 1 t := by
    intro ε hε
    refine ⟨1, by grind, fun x hpos _ => ?_⟩
    have h0 : x - t - (1 : Rat) * (x - t) = 0 := by grind
    rw [h0, absQ_zero]
    have h := rat_mul_pos hε hpos
    grind
  have hsq : RealCalculus.HasDerivAt (fun x : Rat => x * x) (2 * t) t := by
    have hm := RealCalculus.hasDerivAt_mul hid hid
    have h2t : (1 : Rat) * t + t * 1 = 2 * t := by grind
    rwa [h2t] at hm
  exact ⟨hid, hsq⟩

-- ============================================================================
-- 3. Ordered-Field & Matrix-Derivative Helpers (Parametric over RealCalculus R)
-- ============================================================================

section Helpers

variable {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
  [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]

private theorem le_of_lt_R {x y : R} (h : x < y) : x ≤ y :=
  ((RealCalculus.lt_iff_le_not_le x y).mp h).1

private theorem pos_ne_zero {x : R} (hx : (0 : R) < x) : x ≠ 0 := by
  intro heq; rw [heq] at hx
  have h := (RealCalculus.lt_iff_le_not_le (0 : R) 0).mp hx
  exact h.2 h.1

private theorem lt_trans_R {x y z : R} (hxy : x < y) (hyz : y < z) : x < z := by
  have h1 := (RealCalculus.lt_iff_le_not_le x y).mp hxy
  have h2 := (RealCalculus.lt_iff_le_not_le y z).mp hyz
  apply (RealCalculus.lt_iff_le_not_le x z).mpr
  refine ⟨Std.IsPreorder.le_trans x y z h1.1 h2.1, ?_⟩
  intro hzx; exact h1.2 (Std.IsPreorder.le_trans y z x h2.1 hzx)

private theorem lt_of_le_of_lt_R {x y z : R} (hxy : x ≤ y) (hyz : y < z) : x < z := by
  have h2 := (RealCalculus.lt_iff_le_not_le y z).mp hyz
  apply (RealCalculus.lt_iff_le_not_le x z).mpr
  refine ⟨Std.IsPreorder.le_trans x y z hxy h2.1, ?_⟩
  intro hzx; exact h2.2 (Std.IsPreorder.le_trans z x y hzx hxy)

private theorem lt_irrefl_R {x : R} (h : x < x) : False := by
  have h1 := (RealCalculus.lt_iff_le_not_le x x).mp h
  exact h1.2 h1.1

omit [RealCalculus R] in
private theorem add_le_add_R {a b c d : R} (hab : a ≤ b) (hcd : c ≤ d) : a + c ≤ b + d := by
  have h1 : a + c ≤ b + c := (Lean.Grind.OrderedAdd.add_le_left_iff c).mp hab
  have h2 : c + b ≤ d + b := (Lean.Grind.OrderedAdd.add_le_left_iff b).mp hcd
  have hcb : c + b = b + c := by grind
  have hdb : d + b = b + d := by grind
  rw [hcb, hdb] at h2
  exact Std.IsPreorder.le_trans (a + c) (b + c) (b + d) h1 h2

omit [RealCalculus R] in
private theorem add_nonneg_R {x y : R} (hx : (0 : R) ≤ x) (hy : (0 : R) ≤ y) : (0 : R) ≤ x + y := by
  have h := add_le_add_R hx hy
  have h0 : (0 : R) + 0 = 0 := by grind
  rwa [h0] at h

private theorem add_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x + y := by
  have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) x).mp hx
  have hle : y ≤ x + y := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff y).mp h1.1
    have h0y : (0 : R) + y = y := by grind
    rwa [h0y] at this
  exact lt_of_le_of_lt_R (le_of_lt_R hy) (by
    apply (RealCalculus.lt_iff_le_not_le y (x + y)).mpr
    refine ⟨hle, ?_⟩
    intro hge
    have hge' : x + y ≤ (0 : R) + y := by
      have h0y : (0 : R) + y = y := by grind
      exact h0y.symm ▸ hge
    exact h1.2 ((Lean.Grind.OrderedAdd.add_le_left_iff y).mpr hge'))

omit [RealCalculus R] in
private theorem mul_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x * y := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hx hy
  have h0 : (0 : R) * y = 0 := by grind
  rwa [h0] at h

private theorem mul_nonneg_R {x y : R} (hx : (0 : R) ≤ x) (hy : (0 : R) ≤ y) : (0 : R) ≤ x * y := by
  by_cases hx0 : x = 0
  · rw [hx0]
    have h0 : (0 : R) * y = 0 := by grind
    rw [h0]
    exact Std.IsPreorder.le_refl 0
  · by_cases hy0 : y = 0
    · rw [hy0]
      have h0 : x * (0 : R) = 0 := by grind
      rw [h0]
      exact Std.IsPreorder.le_refl 0
    · have hxp : (0 : R) < x :=
        (RealCalculus.lt_iff_le_not_le 0 x).mpr ⟨hx, fun hle => hx0 (Std.IsPartialOrder.le_antisymm x 0 hle hx)⟩
      have hyp : (0 : R) < y :=
        (RealCalculus.lt_iff_le_not_le 0 y).mpr ⟨hy, fun hle => hy0 (Std.IsPartialOrder.le_antisymm y 0 hle hy)⟩
      exact le_of_lt_R (mul_pos_R hxp hyp)

private theorem sq_nonneg_R (x : R) : (0 : R) ≤ x * x := by
  rcases Std.IsLinearPreorder.le_total (0 : R) x with hge | hle
  · exact mul_nonneg_R hge hge
  · have hneg : (0 : R) ≤ -x := by
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-x)).mp hle
      have h1 : x + -x = 0 := by grind
      have h2 : (0 : R) + -x = -x := by grind
      rw [h1, h2] at this; exact this
    have hsq := mul_nonneg_R hneg hneg
    have heq : (-x) * (-x) = x * x := by grind
    rwa [heq] at hsq

private theorem inv_pos_R {x : R} (hx : (0 : R) < x) : (0 : R) < x⁻¹ := by
  have hne : x ≠ 0 := pos_ne_zero hx
  have h01 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  rcases Std.IsLinearPreorder.le_total (0 : R) x⁻¹ with hle | hge
  · by_cases hlt : (0 : R) < x⁻¹
    · exact hlt
    · exfalso
      have hge0 : x⁻¹ ≤ 0 := by
        by_cases hle0 : x⁻¹ ≤ 0
        · exact hle0
        · exfalso; exact hlt ((RealCalculus.lt_iff_le_not_le 0 x⁻¹).mpr ⟨hle, hle0⟩)
      have heq : x⁻¹ = 0 := Std.IsPartialOrder.le_antisymm x⁻¹ 0 hge0 hle
      have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      rw [heq] at h1
      have h00 : x * (0 : R) = 0 := by grind
      rw [h00] at h1; exact Lean.Grind.Field.zero_ne_one h1
  · exfalso
    have hneg_or_zero : x⁻¹ < 0 ∨ x⁻¹ = 0 := by
      by_cases h0 : (0 : R) ≤ x⁻¹
      · right; exact Std.IsPartialOrder.le_antisymm x⁻¹ 0 hge h0
      · left; exact (RealCalculus.lt_iff_le_not_le x⁻¹ 0).mpr ⟨hge, h0⟩
    rcases hneg_or_zero with hlt | heq
    · have hmul := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hlt hx
      have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      have h0 : x * (0 : R) = 0 := by grind
      rw [h1, h0] at hmul; exact lt_irrefl_R (lt_trans_R h01 hmul)
    · have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      rw [heq] at h1
      have h00 : x * (0 : R) = 0 := by grind
      rw [h00] at h1; exact Lean.Grind.Field.zero_ne_one h1

private theorem div_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x / y := by
  rw [Lean.Grind.Field.div_eq_mul_inv]
  exact mul_pos_R hx (inv_pos_R hy)

private theorem two_pos_R : (0 : R) < 2 := by
  have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h := add_pos_R h1 h1
  have h11 : (1 : R) + 1 = 2 := by grind
  rwa [h11] at h

private theorem three_pos_R : (0 : R) < 3 := by
  have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h2 : (0 : R) < 2 := two_pos_R
  have h := add_pos_R h2 h1
  have h21 : (2 : R) + 1 = 3 := by grind
  rwa [h21] at h

omit [RealCalculus R] in
private theorem neg_le_neg_R {a b : R} (h : a ≤ b) : -b ≤ -a := by
  have hs := (Lean.Grind.OrderedAdd.add_le_left_iff (-a + -b)).mp h
  have hl : a + (-a + -b) = -b := by grind
  have hr : b + (-a + -b) = -a := by grind
  rwa [hl, hr] at hs

private theorem mul_le_mul_nonneg_R {a b c d : R}
    (ha : (0 : R) ≤ a) (hab : a ≤ b) (hc : (0 : R) ≤ c) (hcd : c ≤ d) :
    a * c ≤ b * d := by
  have hba : (0 : R) ≤ b - a := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff (-a)).mp hab
    have h1 : a + -a = 0 := by grind
    have h2 : b + -a = b - a := by grind
    rw [h1, h2] at this; exact this
  have hdc : (0 : R) ≤ d - c := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff (-c)).mp hcd
    have h1 : c + -c = 0 := by grind
    have h2 : d + -c = d - c := by grind
    rw [h1, h2] at this; exact this
  have hb : (0 : R) ≤ b := Std.IsPreorder.le_trans 0 a b ha hab
  have hdiff : (0 : R) ≤ (b - a) * c + b * (d - c) :=
    add_nonneg_R (mul_nonneg_R hba hc) (mul_nonneg_R hb hdc)
  have hident : (b - a) * c + b * (d - c) = b * d - a * c := by grind
  rw [hident] at hdiff
  have := (Lean.Grind.OrderedAdd.add_le_left_iff (a * c)).mp hdiff
  have h1 : (0 : R) + a * c = a * c := by grind
  have h2 : b * d - a * c + a * c = b * d := by grind
  rwa [h1, h2] at this

def Mat3HasDerivAt (f : R → Mat3 R) (df : Mat3 R) (t : R) : Prop :=
  RealCalculus.HasDerivAt (fun s => (f s).a11) df.a11 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a12) df.a12 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a13) df.a13 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a21) df.a21 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a22) df.a22 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a23) df.a23 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a31) df.a31 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a32) df.a32 t ∧
  RealCalculus.HasDerivAt (fun s => (f s).a33) df.a33 t

private theorem mat3HasDerivAt_mul {A B : R → Mat3 R} {dA dB : Mat3 R} {t : R}
    (hA : Mat3HasDerivAt A dA t) (hB : Mat3HasDerivAt B dB t) :
    Mat3HasDerivAt (fun s => Mat3.mul (A s) (B s))
      (Mat3.add (Mat3.mul dA (B t)) (Mat3.mul (A t) dB)) t := by
  rcases hA with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  rcases hB with ⟨b11, b12, b13, b21, b22, b23, b31, b32, b33⟩
  have step : ∀ {f1 f2 f3 g1 g2 g3 : R → R} {df1 df2 df3 dg1 dg2 dg3 : R},
      RealCalculus.HasDerivAt f1 df1 t → RealCalculus.HasDerivAt f2 df2 t → RealCalculus.HasDerivAt f3 df3 t →
      RealCalculus.HasDerivAt g1 dg1 t → RealCalculus.HasDerivAt g2 dg2 t → RealCalculus.HasDerivAt g3 dg3 t →
      RealCalculus.HasDerivAt (fun s => f1 s * g1 s + f2 s * g2 s + f3 s * g3 s)
        ((df1 * g1 t + df2 * g2 t + df3 * g3 t) + (f1 t * dg1 + f2 t * dg2 + f3 t * dg3)) t := by
    intro f1 f2 f3 g1 g2 g3 df1 df2 df3 dg1 dg2 dg3 hf1 hf2 hf3 hg1 hg2 hg3
    have h := RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_mul hf1 hg1) (RealCalculus.hasDerivAt_mul hf2 hg2))
      (RealCalculus.hasDerivAt_mul hf3 hg3)
    have hval :
        (df1 * g1 t + f1 t * dg1) + (df2 * g2 t + f2 t * dg2) + (df3 * g3 t + f3 t * dg3) =
        (df1 * g1 t + df2 * g2 t + df3 * g3 t) + (f1 t * dg1 + f2 t * dg2 + f3 t * dg3) := by grind
    rwa [hval] at h
  dsimp [Mat3HasDerivAt, Mat3.mul, Mat3.add]
  exact ⟨step a11 a12 a13 b11 b21 b31, step a11 a12 a13 b12 b22 b32, step a11 a12 a13 b13 b23 b33,
         step a21 a22 a23 b11 b21 b31, step a21 a22 a23 b12 b22 b32, step a21 a22 a23 b13 b23 b33,
         step a31 a32 a33 b11 b21 b31, step a31 a32 a33 b12 b22 b32, step a31 a32 a33 b13 b23 b33⟩

private theorem mat3HasDerivAt_unique {A : R → Mat3 R} {d1 d2 : Mat3 R} {t : R}
    (h1 : Mat3HasDerivAt A d1 t) (h2 : Mat3HasDerivAt A d2 t) : d1 = d2 := by
  rcases h1 with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  rcases h2 with ⟨b11, b12, b13, b21, b22, b23, b31, b32, b33⟩
  cases d1; cases d2; congr
  · exact RealCalculus.hasDerivAt_unique a11 b11
  · exact RealCalculus.hasDerivAt_unique a12 b12
  · exact RealCalculus.hasDerivAt_unique a13 b13
  · exact RealCalculus.hasDerivAt_unique a21 b21
  · exact RealCalculus.hasDerivAt_unique a22 b22
  · exact RealCalculus.hasDerivAt_unique a23 b23
  · exact RealCalculus.hasDerivAt_unique a31 b31
  · exact RealCalculus.hasDerivAt_unique a32 b32
  · exact RealCalculus.hasDerivAt_unique a33 b33

private theorem mat3HasDerivAt_const (C : Mat3 R) (t : R) :
    Mat3HasDerivAt (fun _ => C) Mat3.zero t := by
  dsimp [Mat3HasDerivAt, Mat3.zero]
  exact ⟨RealCalculus.hasDerivAt_const C.a11 t, RealCalculus.hasDerivAt_const C.a12 t, RealCalculus.hasDerivAt_const C.a13 t,
         RealCalculus.hasDerivAt_const C.a21 t, RealCalculus.hasDerivAt_const C.a22 t, RealCalculus.hasDerivAt_const C.a23 t,
         RealCalculus.hasDerivAt_const C.a31 t, RealCalculus.hasDerivAt_const C.a32 t, RealCalculus.hasDerivAt_const C.a33 t⟩

private theorem mat3HasDerivAt_trace {A : R → Mat3 R} {dA : Mat3 R} {t : R}
    (hA : Mat3HasDerivAt A dA t) :
    RealCalculus.HasDerivAt (fun s => (A s).trace) dA.trace t := by
  rcases hA with ⟨a11, _, _, _, a22, _, _, _, a33⟩
  dsimp [Mat3.trace]
  exact RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_add a11 a22) a33

private theorem hasDerivAt_const_mul {f : R → R} {f' c t : R}
    (hf : RealCalculus.HasDerivAt f f' t) :
    RealCalculus.HasDerivAt (fun s => c * f s) (c * f') t := by
  have h := RealCalculus.hasDerivAt_mul (RealCalculus.hasDerivAt_const c t) hf
  have hval : (0 : R) * f t + c * f' = c * f' := by grind
  rwa [hval] at h

end Helpers

-- ============================================================================
-- 4. Suite W4-a: Codex B1 Fix (A = X^{-1} Xdot Symmetry & g''/g Decomposition)
-- ============================================================================

private theorem mat3_mul_assoc {R : Type} [Lean.Grind.CommRing R] (A B C : Mat3 R) :
    Mat3.mul (Mat3.mul A B) C = Mat3.mul A (Mat3.mul B C) := by
  cases A; cases B; cases C
  dsimp [Mat3.mul]; congr 1 <;> grind

private theorem mat3_mul_eye {R : Type} [Lean.Grind.CommRing R] (A : Mat3 R) :
    Mat3.mul A Mat3.eye = A := by
  cases A; dsimp [Mat3.mul, Mat3.eye]; congr 1 <;> grind

private theorem mat3_eye_mul {R : Type} [Lean.Grind.CommRing R] (A : Mat3 R) :
    Mat3.mul Mat3.eye A = A := by
  cases A; dsimp [Mat3.mul, Mat3.eye]; congr 1 <;> grind

private theorem mat3_transpose_mul {R : Type} [Lean.Grind.CommRing R] (A B : Mat3 R) :
    Mat3.transpose (Mat3.mul A B) = Mat3.mul (Mat3.transpose B) (Mat3.transpose A) := by
  cases A; cases B; dsimp [Mat3.transpose, Mat3.mul]; congr 1 <;> grind

/-- WAVE-4 THEOREM (W4-a1): Exact B1 Matrix Equivalence (`A = X^{-1} Xdot`).
    Under `J = X X^T` and `L_mat = X Xdot^T - Xdot X^T`, with invertible `X`
    (`X X_inv = X_inv X = I`) and `A = X_inv Xdot`:
      (1) `L_mat = X (A^T - A) X^T`, and
      (2) `L_mat = 0  <->  A = A^T`! -/
theorem velGrad_sym_iff_L_zero
    {R : Type} [Lean.Grind.CommRing R]
    (X Xinv Xdot : Mat3 R)
    (hR : Mat3.mul X Xinv = Mat3.eye)
    (hL : Mat3.mul Xinv X = Mat3.eye) :
    let A := Mat3.mul Xinv Xdot
    let Lmat := Mat3.sub (Mat3.mul X (Mat3.transpose Xdot)) (Mat3.mul Xdot (Mat3.transpose X))
    Lmat = Mat3.mul (Mat3.mul X (Mat3.sub (Mat3.transpose A) A)) (Mat3.transpose X) ∧
    (Lmat = Mat3.zero ↔ A = Mat3.transpose A) := by
  dsimp only
  have hXdot : Mat3.mul X (Mat3.mul Xinv Xdot) = Xdot := by
    rw [← mat3_mul_assoc, hR, mat3_eye_mul]
  have hXdotT : Mat3.mul (Mat3.transpose (Mat3.mul Xinv Xdot)) (Mat3.transpose X) = Mat3.transpose Xdot := by
    rw [← mat3_transpose_mul, hXdot]
  have hfac :
      Mat3.sub (Mat3.mul X (Mat3.transpose Xdot)) (Mat3.mul Xdot (Mat3.transpose X)) =
      Mat3.mul (Mat3.mul X (Mat3.sub (Mat3.transpose (Mat3.mul Xinv Xdot)) (Mat3.mul Xinv Xdot)))
               (Mat3.transpose X) := by
    have hdist : ∀ (P Q S T : Mat3 R),
        Mat3.mul (Mat3.mul P (Mat3.sub Q S)) T =
        Mat3.sub (Mat3.mul P (Mat3.mul Q T)) (Mat3.mul (Mat3.mul P S) T) := by
      intro P Q S T; cases P; cases Q; cases S; cases T
      dsimp [Mat3.mul, Mat3.sub]; congr 1 <;> grind
    rw [hdist, hXdotT, hXdot]
  refine ⟨hfac, ?_⟩
  constructor
  · intro hL0
    rw [hfac] at hL0
    have hXinvT : Mat3.mul (Mat3.transpose X) (Mat3.transpose Xinv) = Mat3.eye := by
      rw [← mat3_transpose_mul, hL]; rfl
    have hstep1 := congrArg (fun M => Mat3.mul Xinv (Mat3.mul M (Mat3.transpose Xinv))) hL0
    have hrhs0 : Mat3.mul Xinv (Mat3.mul Mat3.zero (Mat3.transpose Xinv)) = Mat3.zero := by
      cases Xinv; dsimp [Mat3.mul, Mat3.zero, Mat3.transpose]; congr 1 <;> grind
    rw [hrhs0] at hstep1
    rw [mat3_mul_assoc, mat3_mul_assoc, hXinvT, mat3_mul_eye, ← mat3_mul_assoc, hL, mat3_eye_mul] at hstep1
    have hsub_zero : ∀ (P Q : Mat3 R), Mat3.sub P Q = Mat3.zero → Q = P := by
      intro P Q h
      have h11 := congrArg Mat3.a11 h; have h12 := congrArg Mat3.a12 h; have h13 := congrArg Mat3.a13 h
      have h21 := congrArg Mat3.a21 h; have h22 := congrArg Mat3.a22 h; have h23 := congrArg Mat3.a23 h
      have h31 := congrArg Mat3.a31 h; have h32 := congrArg Mat3.a32 h; have h33 := congrArg Mat3.a33 h
      cases P; cases Q; dsimp [Mat3.sub, Mat3.zero] at h11 h12 h13 h21 h22 h23 h31 h32 h33
      congr 1 <;> grind
    exact hsub_zero _ _ hstep1
  · intro hsym
    rw [hfac, ← hsym]
    have hzz : ∀ (P : Mat3 R), Mat3.sub P P = Mat3.zero := by
      intro P; cases P; dsimp [Mat3.sub, Mat3.zero]; congr 1 <;> grind
    rw [hzz]
    cases X; dsimp [Mat3.mul, Mat3.zero, Mat3.transpose]; congr 1 <;> grind

/-- WAVE-4 THEOREM (W4-a2): Codex §2.4 Explicit Counterexample to `Xdot X^{-1}` Symmetry.
    On `X = diag(2, 1, 1)` and `Xdot = X [[0,1,0],[1,0,0],[0,0,0]]` over `Rat`:
    `L_mat = 0` AND `A = X^{-1} Xdot` is symmetric, whereas `Xdot X^{-1}` is NOT symmetric! -/
theorem codex_B1_counterexample_to_Xdot_Xinv :
    let X : Mat3 Rat := ⟨2, 0, 0, 0, 1, 0, 0, 0, 1⟩
    let Xinv : Mat3 Rat := ⟨1 / 2, 0, 0, 0, 1, 0, 0, 0, 1⟩
    let S : Mat3 Rat := ⟨0, 1, 0, 1, 0, 0, 0, 0, 0⟩
    let Xdot := Mat3.mul X S
    let Lmat := Mat3.sub (Mat3.mul X (Mat3.transpose Xdot)) (Mat3.mul Xdot (Mat3.transpose X))
    let A := Mat3.mul Xinv Xdot
    let Mwrong := Mat3.mul Xdot Xinv
    Lmat = Mat3.zero ∧
    A = Mat3.transpose A ∧
    Mwrong ≠ Mat3.transpose Mwrong := by
  dsimp only [Mat3.mul, Mat3.sub, Mat3.transpose, Mat3.zero]
  refine ⟨by congr 1 <;> grind, by congr 1 <;> grind, ?_⟩
  intro h
  have h12 := congrArg Mat3.a12 h
  dsimp only at h12
  grind

/-- WAVE-4 THEOREM (W4-a3): Exact 3x3 Frobenius-Trace Decomposition for Velocity Gradient `A`.
    For any 3x3 matrix `A` over a field with `2 != 0, 3 != 0`:
      `tr(A^2) - (1/3) (tr A)^2 = ||sym_0 A||_F^2 - ||skew A||_F^2`. -/
theorem mat3_trace_sq_sym0_skew_identity
    {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0) (h3ne : (3 : R) ≠ 0)
    (A : Mat3 R) :
    (Mat3.mul A A).trace - (1 / 3) * (A.trace * A.trace) =
    (Mat3.sym0Part A).frobSq - (Mat3.skewPart A).frobSq := by
  cases A
  dsimp [Mat3.mul, Mat3.trace, Mat3.sym0Part, Mat3.symPart, Mat3.skewPart,
         Mat3.smul, Mat3.add, Mat3.sub, Mat3.transpose, Mat3.eye, Mat3.frobSq]
  grind

/-- WAVE-4 THEOREM (W4-a4): Exact Matrix Riccati ODE & Vol^{1/3} Curvature Law from `A = X^{-1} Xdot`.
    Using `RealCalculus R`: if `X(t) X_inv(t) = X_inv(t) X(t) = I`, `X' = Xdot`,
    `Xdot' = -X B` (Newtonian equation in row-Jacobi convention `J = X X^T`),
    `A = X_inv Xdot`, and `g' = (1/3)(tr A) g` (`g != 0`), then:
      (1) `A' = -B - A^2`,
      (2) `g'' / g = -(1/3) tr B - (1/3) ||sym_0 A||_F^2 + (1/3) ||skew A||_F^2`, and
      (3) Whenever `L_mat = 0`, `skew A = 0` and `g'' / g <= -(1/3) tr B`! -/
theorem velGrad_riccati_and_vol_cbrt_curvature
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (X Xinv Xdot : R → Mat3 R) (g : R → R) (B : Mat3 R) (t : R)
    (dXinv : Mat3 R) (dg2 : R)
    (hR : ∀ s, Mat3.mul (X s) (Xinv s) = Mat3.eye)
    (hL : ∀ s, Mat3.mul (Xinv s) (X s) = Mat3.eye)
    (hX : Mat3HasDerivAt X (Xdot t) t)
    (hXinv : Mat3HasDerivAt Xinv dXinv t)
    (hXdot : Mat3HasDerivAt Xdot (Mat3.neg (Mat3.mul (X t) B)) t)
    (hg_ne : g t ≠ 0)
    (hg1 : ∀ s, RealCalculus.HasDerivAt g ((1 / 3) * (Mat3.mul (Xinv s) (Xdot s)).trace * g s) s)
    (hg2 : RealCalculus.HasDerivAt (fun s => (1 / 3) * (Mat3.mul (Xinv s) (Xdot s)).trace * g s) dg2 t) :
    let A := fun s => Mat3.mul (Xinv s) (Xdot s)
    let At := A t
    let dA := Mat3.sub (Mat3.neg B) (Mat3.mul At At)
    Mat3HasDerivAt A dA t ∧
    dg2 / g t = -(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part At).frobSq + (1 / 3) * (Mat3.skewPart At).frobSq ∧
    (Mat3.sub (Mat3.mul (X t) (Mat3.transpose (Xdot t))) (Mat3.mul (Xdot t) (Mat3.transpose (X t))) = Mat3.zero →
      dg2 / g t ≤ -(1 / 3) * B.trace) := by
  dsimp only
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  have h3ne : (3 : R) ≠ 0 := pos_ne_zero three_pos_R
  -- Step 1: Differentiate Xinv * X = I => dXinv * X + Xinv * Xdot = 0 => dXinv = -A * Xinv
  have hprod_id : Mat3HasDerivAt (fun s => Mat3.mul (Xinv s) (X s)) Mat3.zero t := by
    have heq : (fun s => Mat3.mul (Xinv s) (X s)) = (fun _ => Mat3.eye) := funext hL
    rw [heq]; exact mat3HasDerivAt_const Mat3.eye t
  have hprod_rule := mat3HasDerivAt_mul hXinv hX
  have hzero_eq : Mat3.add (Mat3.mul dXinv (X t)) (Mat3.mul (Xinv t) (Xdot t)) = Mat3.zero :=
    mat3HasDerivAt_unique hprod_rule hprod_id
  have hdXinv : dXinv = Mat3.neg (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Xinv t)) := by
    have hmulR := congrArg (fun M => Mat3.mul M (Xinv t)) hzero_eq
    have hdistR : ∀ (P Q S : Mat3 R),
        Mat3.mul (Mat3.add P Q) S = Mat3.add (Mat3.mul P S) (Mat3.mul Q S) := by
      intro P Q S; cases P; cases Q; cases S; dsimp [Mat3.mul, Mat3.add]; congr 1 <;> grind
    have h0R : Mat3.mul Mat3.zero (Xinv t) = Mat3.zero := by
      cases Xinv t; dsimp [Mat3.mul, Mat3.zero]; congr 1 <;> grind
    rw [hdistR, h0R, mat3_mul_assoc, hR t, mat3_mul_eye] at hmulR
    have hneg_of_add : ∀ (P Q : Mat3 R), Mat3.add P Q = Mat3.zero → P = Mat3.neg Q := by
      intro P Q h
      have h11 := congrArg Mat3.a11 h; have h12 := congrArg Mat3.a12 h; have h13 := congrArg Mat3.a13 h
      have h21 := congrArg Mat3.a21 h; have h22 := congrArg Mat3.a22 h; have h23 := congrArg Mat3.a23 h
      have h31 := congrArg Mat3.a31 h; have h32 := congrArg Mat3.a32 h; have h33 := congrArg Mat3.a33 h
      cases P; cases Q; dsimp [Mat3.add, Mat3.zero, Mat3.neg] at h11 h12 h13 h21 h22 h23 h31 h32 h33 ⊢
      congr 1 <;> grind
    exact hneg_of_add _ _ hmulR
  -- Step 2: Differentiate A = Xinv * Xdot => A' = dXinv * Xdot + Xinv * (-X B) = -A^2 - B = -B - A^2
  have hA_raw := mat3HasDerivAt_mul hXinv hXdot
  have hA_eq :
      Mat3.add (Mat3.mul dXinv (Xdot t)) (Mat3.mul (Xinv t) (Mat3.neg (Mat3.mul (X t) B))) =
      Mat3.sub (Mat3.neg B) (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t))) := by
    rw [hdXinv]
    have hnegL : ∀ (P Q : Mat3 R), Mat3.mul (Mat3.neg P) Q = Mat3.neg (Mat3.mul P Q) := by
      intro P Q; cases P; cases Q; dsimp [Mat3.mul, Mat3.neg]; congr 1 <;> grind
    have hnegR : ∀ (P Q : Mat3 R), Mat3.mul P (Mat3.neg Q) = Mat3.neg (Mat3.mul P Q) := by
      intro P Q; cases P; cases Q; dsimp [Mat3.mul, Mat3.neg]; congr 1 <;> grind
    rw [hnegL, hnegR, mat3_mul_assoc, ← mat3_mul_assoc (Xinv t) (X t) B, hL t, mat3_eye_mul]
    have hcomm : ∀ (P Q : Mat3 R), Mat3.add (Mat3.neg P) (Mat3.neg Q) = Mat3.sub (Mat3.neg Q) P := by
      intro P Q; cases P; cases Q; dsimp [Mat3.add, Mat3.sub, Mat3.neg]; congr 1 <;> grind
    exact hcomm _ _
  have hA_deriv : Mat3HasDerivAt (fun s => Mat3.mul (Xinv s) (Xdot s))
      (Mat3.sub (Mat3.neg B) (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t)))) t := by
    rwa [hA_eq] at hA_raw
  -- Step 3: Differentiate g' = (1/3)(tr A) g => g'' = (1/3)(tr A') g + (1/9)(tr A)^2 g
  have htr_deriv := hasDerivAt_const_mul (c := (1 / 3 : R)) (mat3HasDerivAt_trace hA_deriv)
  have hg2_rule := RealCalculus.hasDerivAt_mul htr_deriv (hg1 t)
  have hdg2_eq :
      dg2 = (1 / 3) * (Mat3.sub (Mat3.neg B) (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t)))).trace * g t +
            (1 / 3) * (Mat3.mul (Xinv t) (Xdot t)).trace * ((1 / 3) * (Mat3.mul (Xinv t) (Xdot t)).trace * g t) :=
    RealCalculus.hasDerivAt_unique hg2 hg2_rule
  have htr_sub : (Mat3.sub (Mat3.neg B) (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t)))).trace =
      -B.trace - (Mat3.mul (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t))).trace := by
    dsimp [Mat3.trace, Mat3.sub, Mat3.neg]; grind
  have htr_decomp := mat3_trace_sq_sym0_skew_identity h2ne h3ne (Mat3.mul (Xinv t) (Xdot t))
  have hg2_div :
      dg2 / g t = -(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq +
                  (1 / 3) * (Mat3.skewPart (Mat3.mul (Xinv t) (Xdot t))).frobSq := by
    rw [hdg2_eq, htr_sub]
    clear hR hL hX hXinv hXdot hg1 hg2 hprod_id hprod_rule hzero_eq hdXinv hA_raw hA_eq hA_deriv htr_deriv hg2_rule hdg2_eq htr_sub
    grind
  refine ⟨hA_deriv, hg2_div, ?_⟩
  intro hL0
  have hsym := (velGrad_sym_iff_L_zero (X t) (Xinv t) (Xdot t) (hR t) (hL t)).2.mp hL0
  have hskew0 : (Mat3.skewPart (Mat3.mul (Xinv t) (Xdot t))).frobSq = 0 := by
    dsimp [Mat3.skewPart]
    rw [← hsym]
    have hzz : Mat3.sub (Mat3.mul (Xinv t) (Xdot t)) (Mat3.mul (Xinv t) (Xdot t)) = Mat3.zero := by
      cases Mat3.mul (Xinv t) (Xdot t); dsimp [Mat3.sub, Mat3.zero]; congr 1 <;> grind
    rw [hzz]; dsimp [Mat3.smul, Mat3.zero, Mat3.frobSq]; grind
  rw [hg2_div, hskew0]
  have hfrob_nn : (0 : R) ≤ (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq := by
    dsimp [Mat3.frobSq]
    exact add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R
      (add_nonneg_R (add_nonneg_R (add_nonneg_R (sq_nonneg_R _) (sq_nonneg_R _)) (sq_nonneg_R _))
      (sq_nonneg_R _)) (sq_nonneg_R _)) (sq_nonneg_R _)) (sq_nonneg_R _)) (sq_nonneg_R _)) (sq_nonneg_R _)
  have h13_pos : (0 : R) < (1 / 3 : R) := div_pos_R Lean.Grind.OrderedRing.zero_lt_one three_pos_R
  have hterm_nn : (0 : R) ≤ (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq :=
    mul_nonneg_R (le_of_lt_R h13_pos) hfrob_nn
  have hshift := (Lean.Grind.OrderedAdd.add_le_left_iff
    (-(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq)).mp hterm_nn
  have hl : (0 : R) + (-(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq) =
      -(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq + (1 / 3) * 0 := by
    clear hR hL hX hXinv hXdot hg1 hg2 hprod_id hprod_rule hzero_eq hdXinv hA_raw hA_eq hA_deriv htr_deriv hg2_rule hdg2_eq htr_sub htr_decomp hg2_div hL0 hsym hskew0 hfrob_nn h13_pos hterm_nn hshift
    grind
  have hr : (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq +
      (-(1 / 3) * B.trace - (1 / 3) * (Mat3.sym0Part (Mat3.mul (Xinv t) (Xdot t))).frobSq) =
      -(1 / 3) * B.trace := by
    clear hR hL hX hXinv hXdot hg1 hg2 hprod_id hprod_rule hzero_eq hdXinv hA_raw hA_eq hA_deriv htr_deriv hg2_rule hdg2_eq htr_sub htr_decomp hg2_div hL0 hsym hskew0 hfrob_nn h13_pos hterm_nn hshift hl
    grind
  rwa [hl, hr] at hshift

/-- WAVE-4 THEOREM (M10-3): Concrete Zero-Parameter Kernel Execution on `Rat`.
    Instantiates the parametric `velGrad_sym_iff_L_zero` and `mat3_trace_sq_sym0_skew_identity`
    directly on `R := Rat` with `instRealCalculusRat` (zero free typeclass hypotheses!). -/
theorem rat_concrete_zero_parameter_instantiation :
    let Xinv : Mat3 Rat := ⟨1 / 2, 0, 0, 0, 1, 0, 0, 0, 1⟩
    let Xdot : Mat3 Rat := ⟨0, 2, 0, 1, 0, 0, 0, 0, 0⟩
    let A := Mat3.mul Xinv Xdot
    A = Mat3.transpose A ∧
    (Mat3.mul A A).trace - (1 / 3) * (A.trace * A.trace) =
    (Mat3.sym0Part A).frobSq - (Mat3.skewPart A).frobSq := by
  have h1 := velGrad_sym_iff_L_zero (R := Rat)
    ⟨2, 0, 0, 0, 1, 0, 0, 0, 1⟩ ⟨1 / 2, 0, 0, 0, 1, 0, 0, 0, 1⟩ ⟨0, 2, 0, 1, 0, 0, 0, 0, 0⟩
    (by dsimp [Mat3.mul, Mat3.eye]; congr 1 <;> grind)
    (by dsimp [Mat3.mul, Mat3.eye]; congr 1 <;> grind)
  have hL0 : Mat3.sub
      (Mat3.mul (⟨2, 0, 0, 0, 1, 0, 0, 0, 1⟩ : Mat3 Rat) (Mat3.transpose ⟨0, 2, 0, 1, 0, 0, 0, 0, 0⟩))
      (Mat3.mul ⟨0, 2, 0, 1, 0, 0, 0, 0, 0⟩ (Mat3.transpose ⟨2, 0, 0, 0, 1, 0, 0, 0, 1⟩)) = Mat3.zero := by
    dsimp [Mat3.mul, Mat3.sub, Mat3.transpose, Mat3.zero]; congr 1 <;> grind
  exact ⟨h1.2.mp hL0, mat3_trace_sq_sym0_skew_identity (R := Rat) (by grind) (by grind) _⟩

-- ============================================================================
-- 5. Suite W4-b: Codex §3.8 General-N, d Imaginary-Time Signed-Gram Core
--    (Works for ARBITRARY finite dimensions `n, p, q : Nat`, zero Mathlib!)
-- ============================================================================

/-- Pure-core finite sum over `Fin n`. -/
def finSum {R : Type} [Add R] [OfNat R 0] : (n : Nat) → (Fin n → R) → R
  | 0, _ => 0
  | n + 1, f => finSum n (fun i => f i.castSucc) + f ⟨n, Nat.lt_succ_self n⟩

private theorem finSum_zero {R : Type} [Lean.Grind.CommRing R] (n : Nat) :
    finSum n (fun _ => (0 : R)) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => dsimp [finSum]; rw [ih]; grind

private theorem finSum_congr {R : Type} [Add R] [OfNat R 0] {n : Nat} {f g : Fin n → R}
    (h : ∀ i, f i = g i) : finSum n f = finSum n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    dsimp [finSum]
    rw [ih (fun i => h i.castSucc), h ⟨k, Nat.lt_succ_self k⟩]

private theorem finSum_add {R : Type} [Lean.Grind.CommRing R] (n : Nat) (f g : Fin n → R) :
    finSum n (fun i => f i + g i) = finSum n f + finSum n g := by
  induction n with
  | zero => dsimp [finSum]; grind
  | succ k ih => dsimp [finSum]; rw [ih]; grind

private theorem finSum_sub {R : Type} [Lean.Grind.CommRing R] (n : Nat) (f g : Fin n → R) :
    finSum n (fun i => f i - g i) = finSum n f - finSum n g := by
  induction n with
  | zero => dsimp [finSum]; grind
  | succ k ih => dsimp [finSum]; rw [ih]; grind

private theorem finSum_mul_left {R : Type} [Lean.Grind.CommRing R] (n : Nat) (c : R) (f : Fin n → R) :
    c * finSum n f = finSum n (fun i => c * f i) := by
  induction n with
  | zero => dsimp [finSum]; grind
  | succ k ih => dsimp [finSum]; rw [← ih]; grind

private theorem finSum_mul_right {R : Type} [Lean.Grind.CommRing R] (n : Nat) (f : Fin n → R) (c : R) :
    finSum n f * c = finSum n (fun i => f i * c) := by
  induction n with
  | zero => dsimp [finSum]; grind
  | succ k ih => dsimp [finSum]; rw [← ih]; grind

private theorem finSum_swap {R : Type} [Lean.Grind.CommRing R] (m n : Nat) (f : Fin m → Fin n → R) :
    finSum m (fun i => finSum n (fun j => f i j)) =
    finSum n (fun j => finSum m (fun i => f i j)) := by
  induction m with
  | zero =>
    dsimp [finSum]; symm; exact finSum_zero n
  | succ k ih =>
    dsimp [finSum]
    rw [ih, ← finSum_add]

private theorem finSum_nonneg {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (n : Nat) (f : Fin n → R) (hf : ∀ i, (0 : R) ≤ f i) :
    (0 : R) ≤ finSum n f := by
  induction n with
  | zero => dsimp [finSum]; exact Std.IsPreorder.le_refl 0
  | succ k ih =>
    dsimp [finSum]
    exact add_nonneg_R (ih (fun i => f i.castSucc) (fun i => hf i.castSucc)) (hf ⟨k, Nat.lt_succ_self k⟩)

private theorem finSum_ge_single {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (n : Nat) (f : Fin n → R) (hf : ∀ i, (0 : R) ≤ f i) (k0 : Fin n) :
    f k0 ≤ finSum n f := by
  induction n with
  | zero => exact Fin.elim0 k0
  | succ m ih =>
    dsimp [finSum]
    rcases k0 with ⟨idx, hidx⟩
    by_cases hlast : idx = m
    · subst hlast
      have hnn := finSum_nonneg idx (fun i => f i.castSucc) (fun i => hf i.castSucc)
      have hshift := (Lean.Grind.OrderedAdd.add_le_left_iff (f ⟨idx, hidx⟩)).mp hnn
      have hl : (0 : R) + f ⟨idx, hidx⟩ = f ⟨idx, hidx⟩ := by grind
      rwa [hl] at hshift
    · have hlt : idx < m := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hidx) hlast
      have hprev := ih (fun i => f i.castSucc) (fun i => hf i.castSucc) ⟨idx, hlt⟩
      have hnn := hf ⟨m, Nat.lt_succ_self m⟩
      have hadd := add_le_add_R hprev hnn
      have h0 : f ⟨idx, hidx⟩ + 0 = f ⟨idx, hidx⟩ := by grind
      have hcast : (⟨idx, hlt⟩ : Fin m).castSucc = ⟨idx, hidx⟩ := rfl
      rw [hcast] at hadd
      rwa [h0] at hadd

-- Arbitrary-dimension matrix & vector operations over `Fin n -> R`
def dotN {R : Type} [Add R] [OfNat R 0] [Mul R] {n : Nat} (u v : Fin n → R) : R :=
  finSum n (fun i => u i * v i)

def normSqN {R : Type} [Add R] [OfNat R 0] [Mul R] {n : Nat} (u : Fin n → R) : R :=
  dotN u u

def matT {R : Type} {m n : Nat} (A : Fin m → Fin n → R) : Fin n → Fin m → R :=
  fun j i => A i j

def matVec {R : Type} [Add R] [OfNat R 0] [Mul R] {m n : Nat}
    (A : Fin m → Fin n → R) (x : Fin n → R) : Fin m → R :=
  fun i => finSum n (fun j => A i j * x j)

def matMul {R : Type} [Add R] [OfNat R 0] [Mul R] {m k n : Nat}
    (A : Fin m → Fin k → R) (B : Fin k → Fin n → R) : Fin m → Fin n → R :=
  fun i j => finSum k (fun l => A i l * B l j)

def matSub {R : Type} [Sub R] {m n : Nat}
    (A B : Fin m → Fin n → R) : Fin m → Fin n → R :=
  fun i j => A i j - B i j

def matEye {R : Type} [OfNat R 0] [OfNat R 1] (n : Nat) : Fin n → Fin n → R :=
  fun i j => if i = j then 1 else 0

private theorem matMul_assoc_N {R : Type} [Lean.Grind.CommRing R] {m k l n : Nat}
    (A : Fin m → Fin k → R) (B : Fin k → Fin l → R) (C : Fin l → Fin n → R) :
    matMul (matMul A B) C = matMul A (matMul B C) := by
  funext i j
  dsimp [matMul]
  apply Eq.trans (b := finSum l (fun r => finSum k (fun s => (A i s * B s r) * C r j)))
  · apply finSum_congr; intro r; rw [finSum_mul_right]
  · rw [finSum_swap]
    apply finSum_congr; intro s
    rw [finSum_mul_left]
    apply finSum_congr; intro r; grind

private theorem matT_mul_N {R : Type} [Lean.Grind.CommRing R] {m k n : Nat}
    (A : Fin m → Fin k → R) (B : Fin k → Fin n → R) :
    matT (matMul A B) = matMul (matT B) (matT A) := by
  funext i j; dsimp [matT, matMul]
  apply finSum_congr; intro l; grind

private theorem matEye_mul_N {R : Type} [Lean.Grind.CommRing R] {m n : Nat}
    (A : Fin m → Fin n → R) :
    matMul (matEye m) A = A := by
  funext i j; dsimp [matMul, matEye]
  have hsingle : ∀ (k : Nat) (f : Fin k → R) (idx : Fin k),
      finSum k (fun l => (if idx = l then (1 : R) else 0) * f l) = f idx := by
    intro k
    induction k with
    | zero => intro _ idx; exact Fin.elim0 idx
    | succ r ih =>
      intro f idx
      dsimp [finSum]
      rcases idx with ⟨v, hv⟩
      by_cases hlast : v = r
      · subst hlast
        have hzero : finSum v (fun l => (if (⟨v, hv⟩ : Fin (v + 1)) = l.castSucc then (1 : R) else 0) * f l.castSucc) = 0 := by
          apply Eq.trans (b := finSum v (fun _ => (0 : R)))
          · apply finSum_congr; intro l
            have hne : (⟨v, hv⟩ : Fin (v + 1)) ≠ l.castSucc := by
              intro heq
              have hval := congrArg Fin.val heq
              dsimp [Fin.castSucc] at hval
              have hlt := l.isLt
              omega
            simp only [hne, ↓reduceIte]; grind
          · exact finSum_zero v
        rw [hzero]
        have heq_self : (⟨v, hv⟩ : Fin (v + 1)) = ⟨v, Nat.lt_succ_self v⟩ := rfl
        simp only [heq_self, ↓reduceIte]; grind
      · have hlt : v < r := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hv) hlast
        have hlast_ne : (⟨v, hv⟩ : Fin (r + 1)) ≠ ⟨r, Nat.lt_succ_self r⟩ := by
          intro heq; have hval := congrArg Fin.val heq; dsimp only at hval; omega
        simp only [hlast_ne, ↓reduceIte]
        have hprev : finSum r (fun l => (if (⟨v, hv⟩ : Fin (r + 1)) = l.castSucc then (1 : R) else 0) * f l.castSucc) =
            finSum r (fun l => (if (⟨v, hlt⟩ : Fin r) = l then (1 : R) else 0) * f l.castSucc) := by
          apply finSum_congr; intro l
          by_cases hEq : (⟨v, hlt⟩ : Fin r) = l
          · have hEq' : (⟨v, hv⟩ : Fin (r + 1)) = l.castSucc := by
              cases l; cases hEq; rfl
            simp only [hEq, hEq', ↓reduceIte]
          · have hNe' : (⟨v, hv⟩ : Fin (r + 1)) ≠ l.castSucc := by
              intro heq; apply hEq; apply Fin.ext
              have := congrArg Fin.val heq; exact this
            simp only [hEq, hNe', ↓reduceIte]
        rw [hprev, ih (fun l => f l.castSucc) ⟨v, hlt⟩]
        have hcast : (⟨v, hlt⟩ : Fin r).castSucc = ⟨v, hv⟩ := rfl
        rw [hcast]; grind
  exact hsingle m (fun l => A l j) i

private theorem matMul_eye_N {R : Type} [Lean.Grind.CommRing R] {m n : Nat}
    (A : Fin m → Fin n → R) :
    matMul A (matEye n) = A := by
  have h := matT_mul_N (matEye n) (matT A)
  have heyeT : matT (matEye n : Fin n → Fin n → R) = matEye n := by
    funext i j; dsimp [matT, matEye]
    by_cases hij : j = i
    · subst hij; simp
    · have hji : i ≠ j := fun h => hij h.symm
      simp [hij, hji]
  have hTT : matT (matT A) = A := rfl
  rw [heyeT, hTT] at h
  rw [← h, matEye_mul_N]; rfl

private theorem dotN_matVec_transpose {R : Type} [Lean.Grind.CommRing R] {m n : Nat}
    (u : Fin m → R) (A : Fin m → Fin n → R) (v : Fin n → R) :
    dotN u (matVec A v) = dotN (matVec (matT A) u) v := by
  dsimp [dotN, matVec, matT]
  apply Eq.trans (b := finSum m (fun i => finSum n (fun j => u i * (A i j * v j))))
  · apply finSum_congr; intro i; rw [finSum_mul_left]
  · rw [finSum_swap]
    apply finSum_congr; intro j
    rw [finSum_mul_right]
    apply finSum_congr; intro i; grind

private theorem matVec_matMul {R : Type} [Lean.Grind.CommRing R] {m k n : Nat}
    (A : Fin m → Fin k → R) (B : Fin k → Fin n → R) (v : Fin n → R) :
    matVec (matMul A B) v = matVec A (matVec B v) := by
  funext i; dsimp [matVec, matMul]
  apply Eq.trans (b := finSum n (fun j => finSum k (fun l => (A i l * B l j) * v j)))
  · apply finSum_congr; intro j; rw [finSum_mul_right]
  · rw [finSum_swap]
    apply finSum_congr; intro l
    rw [finSum_mul_left]
    apply finSum_congr; intro j; grind

/-- WAVE-4 THEOREM (W4-b1): Codex §3.8 Arbitrary-Dimension Signed-Gram Congruence.
    For ALL `n, p, q : Nat`, if `Phi1inv * Phi1 = I_n`, `Phi2 = Phi1 * H`, and
    `G = Phi1 Y Y^T Phi1^T - Phi2 Z Z^T Phi2^T`, then:
      `Phi1inv * G * Phi1inv^T = Y Y^T - H Z Z^T H^T`. -/
theorem general_Nd_signed_gram_congruence
    {R : Type} [Lean.Grind.CommRing R] {n p q : Nat}
    (Phi1 Phi1inv H : Fin n → Fin n → R)
    (Y : Fin n → Fin p → R) (Z : Fin n → Fin q → R)
    (hInv : matMul Phi1inv Phi1 = matEye n) :
    let Phi2 := matMul Phi1 H
    let G := matSub
      (matMul (matMul Phi1 Y) (matT (matMul Phi1 Y)))
      (matMul (matMul Phi2 Z) (matT (matMul Phi2 Z)))
    matMul (matMul Phi1inv G) (matT Phi1inv) =
      matSub (matMul Y (matT Y)) (matMul (matMul H Z) (matT (matMul H Z))) := by
  dsimp only
  have hdist : ∀ (P Q S T : Fin n → Fin n → R),
      matMul (matMul P (matSub Q S)) T =
      matSub (matMul (matMul P Q) T) (matMul (matMul P S) T) := by
    intro P Q S T; funext i j; dsimp [matMul, matSub]
    have h1 : ∀ l, finSum n (fun r => P i r * (Q r l - S r l)) =
        finSum n (fun r => P i r * Q r l) - finSum n (fun r => P i r * S r l) := by
      intro l; rw [← finSum_sub]; apply finSum_congr; intro r; grind
    apply Eq.trans (b := finSum n (fun l => (finSum n (fun r => P i r * Q r l) - finSum n (fun r => P i r * S r l)) * T l j))
    · apply finSum_congr; intro l; rw [h1 l]
    · rw [← finSum_sub]; apply finSum_congr; intro l; grind
  rw [hdist]
  have hInvT : matMul (matT Phi1) (matT Phi1inv) = matEye n := by
    rw [← matT_mul_N, hInv]
    funext i j; dsimp [matT, matEye]
    by_cases h : j = i
    · subst h; simp
    · have h' : i ≠ j := fun e => h e.symm
      simp [h, h']
  -- Term 1: Phi1inv * (Phi1 Y)(Phi1 Y)^T * Phi1inv^T = Y Y^T
  have ht1 : matMul (matMul Phi1inv (matMul (matMul Phi1 Y) (matT (matMul Phi1 Y)))) (matT Phi1inv) =
      matMul Y (matT Y) := by
    rw [matT_mul_N, ← matMul_assoc_N Phi1inv, ← matMul_assoc_N Phi1inv, hInv, matEye_mul_N,
        matMul_assoc_N Y, matMul_assoc_N (matT Y), hInvT, matMul_eye_N]
  -- Term 2: Phi1inv * (Phi1 H Z)(Phi1 H Z)^T * Phi1inv^T = (H Z)(H Z)^T
  have ht2 : matMul (matMul Phi1inv (matMul (matMul (matMul Phi1 H) Z) (matT (matMul (matMul Phi1 H) Z)))) (matT Phi1inv) =
      matMul (matMul H Z) (matT (matMul H Z)) := by
    have hHZ : matMul (matMul Phi1 H) Z = matMul Phi1 (matMul H Z) := matMul_assoc_N Phi1 H Z
    rw [hHZ, matT_mul_N, ← matMul_assoc_N Phi1inv, ← matMul_assoc_N Phi1inv, hInv, matEye_mul_N,
        matMul_assoc_N (matMul H Z), matMul_assoc_N (matT (matMul H Z)), hInvT, matMul_eye_N]
  rw [ht1, ht2]

/-- WAVE-4 THEOREM (W4-b2): Codex §3.8 Arbitrary-Dimension Signed-Gram Quadratic Identity & Lower Bound.
    For ALL `n, p, q : Nat` over any ordered field `R`:
    Whenever `Y^T z = 0` (which follows from `Y^T Z = 0` for any column `z` of `Z`),
      (1) `z^T (Y Y^T - H Z Z^T H^T) z = -||Z^T H^T z||^2`, and
      (2) If `z` is column `k0 : Fin q` of `Z` and `H^T = H`, then
            `z^T (Y Y^T - H Z Z^T H^T) z <= -(z^T H z)^2`! -/
theorem general_Nd_signed_gram_quad_identity
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    {n p q : Nat}
    (Y : Fin n → Fin p → R) (Z : Fin n → Fin q → R) (H : Fin n → Fin n → R)
    (z : Fin n → R)
    (hYz : matVec (matT Y) z = fun _ => 0) :
    let M := matSub (matMul Y (matT Y)) (matMul (matMul H Z) (matT (matMul H Z)))
    dotN z (matVec M z) = -normSqN (matVec (matT Z) (matVec (matT H) z)) ∧
    (∀ (k0 : Fin q), (∀ i, z i = Z i k0) → matT H = H →
      dotN z (matVec M z) ≤ -(dotN z (matVec H z) * dotN z (matVec H z))) := by
  dsimp only
  have hsub : dotN z (matVec (matSub (matMul Y (matT Y)) (matMul (matMul H Z) (matT (matMul H Z)))) z) =
      dotN z (matVec (matMul Y (matT Y)) z) - dotN z (matVec (matMul (matMul H Z) (matT (matMul H Z))) z) := by
    dsimp [dotN, matVec, matSub]
    rw [← finSum_sub]
    apply finSum_congr; intro i
    have hrow : finSum n (fun j => (matMul Y (matT Y) i j - matMul (matMul H Z) (matT (matMul H Z)) i j) * z j) =
        finSum n (fun j => matMul Y (matT Y) i j * z j) -
        finSum n (fun j => matMul (matMul H Z) (matT (matMul H Z)) i j * z j) := by
      rw [← finSum_sub]; apply finSum_congr; intro j; grind
    rw [hrow]; grind
  have hYterm : dotN z (matVec (matMul Y (matT Y)) z) = 0 := by
    rw [matVec_matMul, dotN_matVec_transpose, hYz]
    dsimp [dotN]
    apply Eq.trans (b := finSum p (fun _ => (0 : R)))
    · apply finSum_congr; intro j; grind
    · exact finSum_zero p
  have hZterm : dotN z (matVec (matMul (matMul H Z) (matT (matMul H Z))) z) =
      normSqN (matVec (matT Z) (matVec (matT H) z)) := by
    rw [matVec_matMul, dotN_matVec_transpose, matT_mul_N, matVec_matMul]
    rfl
  have hid : dotN z (matVec (matSub (matMul Y (matT Y)) (matMul (matMul H Z) (matT (matMul H Z)))) z) =
      -normSqN (matVec (matT Z) (matVec (matT H) z)) := by
    rw [hsub, hYterm, hZterm]; grind
  refine ⟨hid, ?_⟩
  intro k0 hcol hHsym
  rw [hid]
  have hcoord : matVec (matT Z) (matVec (matT H) z) k0 = dotN z (matVec H z) := by
    rw [hHsym]
    dsimp [matVec, matT, dotN]
    apply finSum_congr; intro i
    rw [← hcol i]
  have hge : (matVec (matT Z) (matVec (matT H) z) k0) * (matVec (matT Z) (matVec (matT H) z) k0) ≤
      normSqN (matVec (matT Z) (matVec (matT H) z)) := by
    dsimp [normSqN, dotN]
    exact finSum_ge_single q (fun j => matVec (matT Z) (matVec (matT H) z) j * matVec (matT Z) (matVec (matT H) z) j)
      (fun j => sq_nonneg_R _) k0
  rw [hcoord] at hge
  exact neg_le_neg_R hge

/-- WAVE-4 THEOREM (W4-b3): Codex §3.8 Arbitrary-Dimension Imaginary-Time Contradiction.
    For ALL `n, p, q : Nat` (arbitrary body count N = n+1 and arbitrary ambient dimension d = p+q):
    Suppose:
      (1) `Y^T Z = 0` (from zero angular momentum),
      (2) `z` is column `k0 : Fin q` of `Z` with `||z||^2 > 0` (nonzero odd velocity column),
      (3) `H^T = H` satisfies `z^T H z >= lam * ||z||^2` (`lam > 0`),
      (4) `Phi1inv * G * Phi1inv^T = Y Y^T - H Z Z^T H^T`,
      (5) `z^T (Phi1inv * G * Phi1inv^T) z > -lam^2 * ||z||^4` (guaranteed as `Phi1inv G Phi1inv^T -> 0`).
    Then `False`! -/
theorem general_Nd_signed_gram_contradiction
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    {n p q : Nat}
    (Y : Fin n → Fin p → R) (Z : Fin n → Fin q → R)
    (H M_cong : Fin n → Fin n → R)
    (k0 : Fin q) (lam : R)
    (hYtZ : matMul (matT Y) Z = fun _ _ => 0)
    (hHsym : matT H = H)
    (hlam_pos : (0 : R) < lam)
    (hz_pos : (0 : R) < normSqN (fun i => Z i k0))
    (hH_lb : lam * normSqN (fun i => Z i k0) ≤ dotN (fun i => Z i k0) (matVec H (fun i => Z i k0)))
    (hcong : M_cong = matSub (matMul Y (matT Y)) (matMul (matMul H Z) (matT (matMul H Z))))
    (hsmall : -(lam * lam * (normSqN (fun i => Z i k0) * normSqN (fun i => Z i k0))) <
              dotN (fun i => Z i k0) (matVec M_cong (fun i => Z i k0))) :
    False := by
  let z : Fin n → R := fun i => Z i k0
  have hYz : matVec (matT Y) z = fun _ => 0 := by
    funext j
    have h := congrFun (congrFun hYtZ j) k0
    exact h
  have hquad := (general_Nd_signed_gram_quad_identity Y Z H z hYz).2 k0 (fun _ => rfl) hHsym
  rw [← hcong] at hquad
  have hlam_z_pos : (0 : R) < lam * normSqN z := mul_pos_R hlam_pos hz_pos
  have hsq_le : (lam * normSqN z) * (lam * normSqN z) ≤
      dotN z (matVec H z) * dotN z (matVec H z) :=
    mul_le_mul_nonneg_R (le_of_lt_R hlam_z_pos) hH_lb (le_of_lt_R hlam_z_pos) hH_lb
  have hneg_le : -(dotN z (matVec H z) * dotN z (matVec H z)) ≤
      -((lam * normSqN z) * (lam * normSqN z)) :=
    neg_le_neg_R hsq_le
  have hchain : dotN z (matVec M_cong z) ≤ -((lam * normSqN z) * (lam * normSqN z)) :=
    Std.IsPreorder.le_trans _ _ _ hquad hneg_le
  have hrearr : -((lam * normSqN z) * (lam * normSqN z)) =
      -(lam * lam * (normSqN z * normSqN z)) := by grind
  rw [hrearr] at hchain
  exact lt_irrefl_R (lt_of_le_of_lt_R hchain hsmall)

-- ============================================================================
-- 6. Suite W4-c: Theorem 4.1 Antipodal Conceptual Identity & Holder inf_3 Kill
-- ============================================================================

/-- WAVE-4 THEOREM (W4-c1): Codex §5.3 Antipodal Potential-Gradient Orthogonality.
    With
      alpha_a = -m_a/(4 R_a^3) - m_b (r_m^{-3} + r_p^{-3}),
      beta_a  =  m_b (r_m^{-3} - r_p^{-3}),
      alpha_b =  m_a (r_m^{-3} - r_p^{-3}),
      beta_b  = -m_b/(4 R_b^3) - m_a (r_m^{-3} + r_p^{-3}),
      grad F  = (F_A, F_B, F_C) = (m_a alpha_a, m_b beta_b, 2 m_a beta_a),
      T_Delta = (-beta_a, alpha_b, (alpha_a - beta_b) / 2),
      e       = (1, -m_a / m_b, 0),   j = (0, 0, 1):
    Proves:
      (1) m_a * beta_a = m_b * alpha_b,
      (2) grad F . T_Delta = 0  (hence U_1, U_2, U_3 are independent of Delta!),
      (3) T_Delta = (-beta_a) * e + ((alpha_a - beta_b) / 2) * j,
      (4) F_e := grad F . e = m_a * (alpha_a - beta_b) and F_j := grad F . j = 2 * m_a * beta_a. -/
theorem antipodal_gradF_dot_TDelta_zero
    {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0)
    (ma mb invRa3 invRb3 invRm3 invRp3 : R)
    (hmb_ne : mb ≠ 0) :
    let alpha_a := -ma / 4 * invRa3 - mb * (invRm3 + invRp3)
    let beta_a  := mb * (invRm3 - invRp3)
    let alpha_b := ma * (invRm3 - invRp3)
    let beta_b  := -mb / 4 * invRb3 - ma * (invRm3 + invRp3)
    let gradF : Vec3 R := ⟨ma * alpha_a, mb * beta_b, 2 * ma * beta_a⟩
    let T_Delta : Vec3 R := ⟨-beta_a, alpha_b, (alpha_a - beta_b) / 2⟩
    let eVec : Vec3 R := ⟨1, -(ma / mb), 0⟩
    let jVec : Vec3 R := ⟨0, 0, 1⟩
    ma * beta_a = mb * alpha_b ∧
    Vec3.dot gradF T_Delta = 0 ∧
    T_Delta = Vec3.add (Vec3.smul (-beta_a) eVec) (Vec3.smul ((alpha_a - beta_b) / 2) jVec) ∧
    Vec3.dot gradF eVec = ma * (alpha_a - beta_b) ∧
    Vec3.dot gradF jVec = 2 * ma * beta_a := by
  dsimp only [Vec3.dot, Vec3.add, Vec3.smul]
  refine ⟨by grind, by grind, ?_, by grind, by grind⟩
  congr 1 <;> grind

/-- WAVE-4 THEOREM (W4-c2): Codex §5.3 Conceptual Identity `dU_4/dDelta = (p / (4 m_a)) D_V`.
    With `F_e = m_a (alpha_a - beta_b)`, `F_j = 2 m_a beta_a`,
    `D_V = 12 (F_e F_dj - F_j F_de)`, and
    `dU4_dDelta = 6 p (-beta_a F_de + ((alpha_a - beta_b)/2) F_dj)`:
    Proves `dU4_dDelta = (p / (4 * m_a)) * D_V` identically! -/
theorem antipodal_dU4_dDelta_eq_p_over_4ma_DV
    {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0) (h4ne : (4 : R) ≠ 0)
    (ma alpha_a beta_a beta_b p F_de F_dj : R)
    (hma_ne : ma ≠ 0) :
    let F_e := ma * (alpha_a - beta_b)
    let F_j := 2 * ma * beta_a
    let D_V := 12 * (F_e * F_dj - F_j * F_de)
    let dU4_dDelta := 6 * p * (-beta_a * F_de + ((alpha_a - beta_b) / 2) * F_dj)
    dU4_dDelta = (p / (4 * ma)) * D_V := by
  dsimp only; grind

/-- WAVE-4 THEOREM (W4-c3): Exact 3D Antipodal Angular-Momentum Squared Identity (Codex §5.3).
    For antipodal pairs `(q_a, -q_a)` of mass `m_a` and `(q_b, -q_b)` of mass `m_b`:
      `||L||^2 / 4 = m_a^2 (A V_a - p_aa^2) + m_b^2 (B V_b - p_bb^2)
                     + 2 m_a m_b (C V_ab - (S^2 - Delta^2) / 4)`. -/
theorem antipodal_angMom_sq_identity
    {R : Type} [Lean.Grind.Field R]
    (h4ne : (4 : R) ≠ 0)
    (ma mb : R) (qa qb va vb : Vec3 R) :
    let L := Vec3.add (Vec3.smul (2 * ma) (Vec3.cross qa va)) (Vec3.smul (2 * mb) (Vec3.cross qb vb))
    let A := qa.normSq; let B := qb.normSq; let C := Vec3.dot qa qb
    let Va := va.normSq; let Vb := vb.normSq; let Vab := Vec3.dot va vb
    let paa := Vec3.dot qa va; let pbb := Vec3.dot qb vb
    let S := Vec3.dot qa vb + Vec3.dot qb va
    let Delta := Vec3.dot qa vb - Vec3.dot qb va
    L.normSq / 4 =
      ma * ma * (A * Va - paa * paa) +
      mb * mb * (B * Vb - pbb * pbb) +
      2 * ma * mb * (C * Vab - (S * S - Delta * Delta) / 4) := by
  cases qa; cases qb; cases va; cases vb
  dsimp only [Vec3.add, Vec3.smul, Vec3.cross, Vec3.normSq, Vec3.dot]
  grind

/-- WAVE-4 THEOREM (W4-c4): Strict Holder Inequality Killing ALL Exceptional `inf_3` Branches!
    Let `u_a = m_a^{1/3} > 0`, `u_b = m_b^{1/3} > 0` (so `m_a = u_a^3, m_b = u_b^3`,
    `m_a^{5/3} = u_a^5, m_b^{5/3} = u_b^5`).
    For ANY real positive antipodal configuration `R_a, R_b, r_m, r_p > 0` with
      `I_0 = 2 (m_a R_a^2 + m_b R_b^2)`,
      `U_0 = m_a^2 / (2 R_a) + m_b^2 / (2 R_b) + 2 m_a m_b (1 / r_m + 1 / r_p)`:
    Proves via an exact polynomial SOS identity (zero fractional powers or transcendental analysis!):
      (1) `2 * I_0 * U_diag^2 - (u_a^5 + u_b^5)^3 =
             (u_a^5 u_b^5 / (X^2 Y^2)) * (X - Y)^2 * (u_a^5 Y (2X + Y) + u_b^5 X (X + 2Y)) >= 0`
          where `X = R_a / u_a, Y = R_b / u_b`, and
      (2) `I_0 * U_0^2 > (1 / 2) * (u_a^5 + u_b^5)^3` STRICTLY!
    Hence NO real positive antipodal orbit can reach any cube-root exceptional `inf_3` limit
    (where `|I_0 U_0^2| <= (1/2) (u_a^5 + u_b^5)^3`)! -/
theorem antipodal_holder_inf3_impossibility
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (ua ub Ra Rb rm rp : R)
    (hua : (0 : R) < ua) (hub : (0 : R) < ub)
    (hRa : (0 : R) < Ra) (hRb : (0 : R) < Rb)
    (hrm : (0 : R) < rm) (hrp : (0 : R) < rp) :
    let ma := ua * ua * ua
    let mb := ub * ub * ub
    let I0 := 2 * (ma * (Ra * Ra) + mb * (Rb * Rb))
    let Udiag := ma * ma / (2 * Ra) + mb * mb / (2 * Rb)
    let U0 := Udiag + 2 * ma * mb * (1 / rm + 1 / rp)
    let Hrhs := (1 / 2) * ((ua * ua * ua * ua * ua + ub * ub * ub * ub * ub) *
                           (ua * ua * ua * ua * ua + ub * ub * ub * ub * ub) *
                           (ua * ua * ua * ua * ua + ub * ub * ub * ub * ub))
    Hrhs ≤ I0 * (Udiag * Udiag) ∧ Hrhs < I0 * (U0 * U0) := by
  dsimp only
  have h2p : (0 : R) < 2 := two_pos_R
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero h2p
  have huane : ua ≠ 0 := pos_ne_zero hua
  have hubne : ub ≠ 0 := pos_ne_zero hub
  have hRane : Ra ≠ 0 := pos_ne_zero hRa
  have hRbne : Rb ≠ 0 := pos_ne_zero hRb
  let ma := ua * ua * ua
  let mb := ub * ub * ub
  let A := ua * ua * ua * ua * ua
  let B := ub * ub * ub * ub * ub
  let X := Ra / ua
  let Y := Rb / ub
  have hma_pos : (0 : R) < ma := mul_pos_R (mul_pos_R hua hua) hua
  have hmb_pos : (0 : R) < mb := mul_pos_R (mul_pos_R hub hub) hub
  have hA_pos : (0 : R) < A := mul_pos_R (mul_pos_R hma_pos hua) hua
  have hB_pos : (0 : R) < B := mul_pos_R (mul_pos_R hmb_pos hub) hub
  have hX_pos : (0 : R) < X := div_pos_R hRa hua
  have hY_pos : (0 : R) < Y := div_pos_R hRb hub
  have hXne : X ≠ 0 := pos_ne_zero hX_pos
  have hYne : Y ≠ 0 := pos_ne_zero hY_pos
  -- Exact polynomial SOS identity for 2 * I0 * Udiag^2 - (A + B)^3
  have hSOS :
      2 * (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
          ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) -
      (A + B) * (A + B) * (A + B) =
      (A * B / (X * X * (Y * Y))) * ((X - Y) * (X - Y)) *
      (A * Y * (2 * X + Y) + B * X * (X + 2 * Y)) := by
    have hRa_eq : Ra = ua * X := by dsimp [X]; clear hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos; grind
    have hRb_eq : Rb = ub * Y := by dsimp [Y]; clear hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos; grind
    have h1a : ma * (Ra * Ra) = A * (X * X) := by
      rw [hRa_eq]; dsimp only [ma, A]; clear hua hub hRa hRb hrm hrp hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos hRa_eq hRb_eq; grind
    have h1b : mb * (Rb * Rb) = B * (Y * Y) := by
      rw [hRb_eq]; dsimp only [mb, B]; clear hua hub hRa hRb hrm hrp hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos hRa_eq hRb_eq h1a; grind
    have h2a : ma * ma / (2 * Ra) = A / (2 * X) := by
      rw [hRa_eq]; dsimp only [ma, A]; clear hua hub hRa hRb hrm hrp hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos hRa_eq hRb_eq h1a h1b hRane hRbne; grind
    have h2b : mb * mb / (2 * Rb) = B / (2 * Y) := by
      rw [hRb_eq]; dsimp only [mb, B]; clear hua hub hRa hRb hrm hrp hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos hRa_eq hRb_eq h1a h1b h2a hRane hRbne; grind
    rw [h1a, h1b, h2a, h2b]
    clear hua hub hRa hRb hrm hrp hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos hRa_eq hRb_eq h1a h1b h2a h2b hRane hRbne huane hubne
    have hXY : (A * (X * X) + B * (Y * Y)) * ((A / X + B / Y) * (A / X + B / Y)) -
        (A + B) * (A + B) * (A + B) =
        (A * B / (X * X * (Y * Y))) * ((X - Y) * (X - Y)) *
        (A * Y * (2 * X + Y) + B * X * (X + 2 * Y)) := by grind
    have hscale : 2 * (2 * (A * (X * X) + B * (Y * Y))) *
        ((A / (2 * X) + B / (2 * Y)) * (A / (2 * X) + B / (2 * Y))) =
        (A * (X * X) + B * (Y * Y)) * ((A / X + B / Y) * (A / X + B / Y)) := by
      clear hXY; grind
    rw [hscale]; exact hXY
  have hSOS_nn :
      (0 : R) ≤ (A * B / (X * X * (Y * Y))) * ((X - Y) * (X - Y)) *
                (A * Y * (2 * X + Y) + B * X * (X + 2 * Y)) := by
    have hc1 : (0 : R) < A * B / (X * X * (Y * Y)) :=
      div_pos_R (mul_pos_R hA_pos hB_pos) (mul_pos_R (mul_pos_R hX_pos hX_pos) (mul_pos_R hY_pos hY_pos))
    have hc2 : (0 : R) ≤ (X - Y) * (X - Y) := sq_nonneg_R (X - Y)
    have hc3 : (0 : R) < A * Y * (2 * X + Y) + B * X * (X + 2 * Y) :=
      add_pos_R (mul_pos_R (mul_pos_R hA_pos hY_pos) (add_pos_R (mul_pos_R h2p hX_pos) hY_pos))
                (mul_pos_R (mul_pos_R hB_pos hX_pos) (add_pos_R hX_pos (mul_pos_R h2p hY_pos)))
    exact mul_nonneg_R (mul_nonneg_R (le_of_lt_R hc1) hc2) (le_of_lt_R hc3)
  rw [← hSOS] at hSOS_nn
  have hdiff_half : (0 : R) ≤
      (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
          ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) -
      (1 / 2) * ((A + B) * (A + B) * (A + B)) := by
    have h12_pos : (0 : R) < (1 / 2 : R) := div_pos_R Lean.Grind.OrderedRing.zero_lt_one h2p
    have hm := mul_nonneg_R (le_of_lt_R h12_pos) hSOS_nn
    have heq : (1 / 2) * (2 * (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
          ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) -
          (A + B) * (A + B) * (A + B)) =
        (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
          ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) -
        (1 / 2) * ((A + B) * (A + B) * (A + B)) := by
      clear hSOS hSOS_nn hma_pos hmb_pos hA_pos hB_pos hX_pos hY_pos h12_pos hm
      grind
    rwa [heq] at hm
  have hHolder_le :
      (1 / 2) * ((A + B) * (A + B) * (A + B)) ≤
      (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
          ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) := by
    have hs := (Lean.Grind.OrderedAdd.add_le_left_iff ((1 / 2) * ((A + B) * (A + B) * (A + B)))).mp hdiff_half
    have hl : (0 : R) + (1 / 2) * ((A + B) * (A + B) * (A + B)) = (1 / 2) * ((A + B) * (A + B) * (A + B)) := by
      clear hSOS hSOS_nn hdiff_half hs; grind
    have hr :
        (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
            ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) -
        (1 / 2) * ((A + B) * (A + B) * (A + B)) + (1 / 2) * ((A + B) * (A + B) * (A + B)) =
        (2 * (ma * (Ra * Ra) + mb * (Rb * Rb))) *
            ((ma * ma / (2 * Ra) + mb * mb / (2 * Rb)) * (ma * ma / (2 * Ra) + mb * mb / (2 * Rb))) := by
      clear hSOS hSOS_nn hdiff_half hs hl; grind
    rwa [hl, hr] at hs
  -- Strict inequality: U0 = Udiag + Uside with Udiag > 0, Uside > 0, I0 > 0 => I0 * U0^2 > I0 * Udiag^2!
  let I0_v := 2 * (ma * (Ra * Ra) + mb * (Rb * Rb))
  let Udiag_v := ma * ma / (2 * Ra) + mb * mb / (2 * Rb)
  let Uside_v := 2 * ma * mb * (1 / rm + 1 / rp)
  have hI0_pos : (0 : R) < I0_v :=
    mul_pos_R h2p (add_pos_R (mul_pos_R hma_pos (mul_pos_R hRa hRa)) (mul_pos_R hmb_pos (mul_pos_R hRb hRb)))
  have hUdiag_pos : (0 : R) < Udiag_v :=
    add_pos_R (div_pos_R (mul_pos_R hma_pos hma_pos) (mul_pos_R h2p hRa))
              (div_pos_R (mul_pos_R hmb_pos hmb_pos) (mul_pos_R h2p hRb))
  have hUside_pos : (0 : R) < Uside_v :=
    mul_pos_R (mul_pos_R (mul_pos_R h2p hma_pos) hmb_pos)
              (add_pos_R (div_pos_R Lean.Grind.OrderedRing.zero_lt_one hrm)
                         (div_pos_R Lean.Grind.OrderedRing.zero_lt_one hrp))
  have hUgap_pos : (0 : R) < I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) :=
    mul_pos_R hI0_pos (add_pos_R (mul_pos_R (mul_pos_R h2p hUdiag_pos) hUside_pos) (mul_pos_R hUside_pos hUside_pos))
  have hstrict : I0_v * (Udiag_v * Udiag_v) < I0_v * ((Udiag_v + Uside_v) * (Udiag_v + Uside_v)) := by
    have hexpand : I0_v * ((Udiag_v + Uside_v) * (Udiag_v + Uside_v)) =
        I0_v * (Udiag_v * Udiag_v) + I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) := by
      clear hSOS hSOS_nn hdiff_half hHolder_le hI0_pos hUdiag_pos hUside_pos hUgap_pos; grind
    rw [hexpand]
    have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) (I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v))).mp hUgap_pos
    apply (RealCalculus.lt_iff_le_not_le _ _).mpr
    refine ⟨?_, ?_⟩
    · have hs := (Lean.Grind.OrderedAdd.add_le_left_iff (I0_v * (Udiag_v * Udiag_v))).mp h1.1
      have hl : (0 : R) + I0_v * (Udiag_v * Udiag_v) = I0_v * (Udiag_v * Udiag_v) := by
        clear hSOS hSOS_nn hdiff_half hHolder_le hUgap_pos hexpand h1 hs; grind
      have hr : I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) + I0_v * (Udiag_v * Udiag_v) =
          I0_v * (Udiag_v * Udiag_v) + I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) := by
        clear hSOS hSOS_nn hdiff_half hHolder_le hUgap_pos hexpand h1 hs hl; grind
      rwa [hl, hr] at hs
    · intro hge
      have hs := (Lean.Grind.OrderedAdd.add_le_left_iff (-(I0_v * (Udiag_v * Udiag_v)))).mp hge
      have hl : I0_v * (Udiag_v * Udiag_v) + I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) +
          -(I0_v * (Udiag_v * Udiag_v)) = I0_v * (2 * Udiag_v * Uside_v + Uside_v * Uside_v) := by
        clear hSOS hSOS_nn hdiff_half hHolder_le hUgap_pos hexpand h1 hge hs; grind
      have hr : I0_v * (Udiag_v * Udiag_v) + -(I0_v * (Udiag_v * Udiag_v)) = 0 := by
        clear hSOS hSOS_nn hdiff_half hHolder_le hUgap_pos hexpand h1 hge hs hl; grind
      rw [hl, hr] at hs
      exact h1.2 hs
  exact ⟨hHolder_le, lt_of_le_of_lt_R hHolder_le hstrict⟩

/-- WAVE-4 THEOREM (W4-c5): Antipodal `P_4` & `C_4` Leading Puiseux Obstruction Coefficients.
    Certifies the exact nonzero polynomial / ratio factors in Codex §5.10–§5.11:
      (1) For `a, b > 0`: `P := a^3 + a^2 b + 16 b^3 > 0` (hence `P != 0`, killing `P_4` at all `rho`);
      (2) At `P_4` (`r_- / R_a = -4b/a`), the ratio of squared-distance leading coefficients is
          `+a^2 / (16 b^2)`, whereas the force ratio `F_A / F_-` is `-a^2 / (16 b^2)` (incompatible sign `-1` at `rho = 2/5`!);
      (3) At `C_4` (`r_- ~ c tau^rho, r_+ ~ -c tau^rho`), the `rho = 2/3` leading velocity sum
          `4 I_0 (a + b) / c^6 != 0` whenever `I_0 > 0, a, b > 0, c != 0`! -/
theorem antipodal_P4_and_C4_puiseux_obstructions
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (a b I0 ca c : R)
    (ha : (0 : R) < a) (hb : (0 : R) < b) (hI0 : (0 : R) < I0)
    (hca : ca ≠ 0) (hc : c ≠ 0) :
    let P := a * a * a + a * a * b + 16 * (b * b * b)
    let FA := -(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b))
    let Fm := (I0 * a) / (8 * (ca * ca * ca) * b)
    (0 : R) < P ∧
    P ≠ 0 ∧
    FA / Fm = -(a * a) / (16 * (b * b)) ∧
    4 * I0 * (a + b) / (c * c * c * c * c * c) ≠ 0 := by
  dsimp only
  have h2p : (0 : R) < 2 := two_pos_R
  have h4p : (0 : R) < 4 := by
    have h := add_pos_R h2p h2p; rw [show (2 : R) + 2 = 4 by grind] at h; exact h
  have h8p : (0 : R) < 8 := by
    have h := add_pos_R h4p h4p; rw [show (4 : R) + 4 = 8 by grind] at h; exact h
  have h16p : (0 : R) < 16 := by
    have h := add_pos_R h8p h8p; rw [show (8 : R) + 8 = 16 by grind] at h; exact h
  have h128p : (0 : R) < 128 := by
    have h := mul_pos_R h8p h16p; rw [show (8 : R) * 16 = 128 by grind] at h; exact h
  have hPpos : (0 : R) < a * a * a + a * a * b + 16 * (b * b * b) :=
    add_pos_R
      (add_pos_R (mul_pos_R (mul_pos_R ha ha) ha) (mul_pos_R (mul_pos_R ha ha) hb))
      (mul_pos_R h16p (mul_pos_R (mul_pos_R hb hb) hb))
  have hane : a ≠ 0 := pos_ne_zero ha
  have hbne : b ≠ 0 := pos_ne_zero hb
  have hI0ne : I0 ≠ 0 := pos_ne_zero hI0
  have h4ne : (4 : R) ≠ 0 := pos_ne_zero h4p
  have h8ne : (8 : R) ≠ 0 := pos_ne_zero h8p
  have h16ne : (16 : R) ≠ 0 := pos_ne_zero h16p
  have h128ne : (128 : R) ≠ 0 := pos_ne_zero h128p
  have hab_pos : (0 : R) < a + b := add_pos_R ha hb
  have hnum_ne : 4 * I0 * (a + b) ≠ 0 := pos_ne_zero (mul_pos_R (mul_pos_R h4p hI0) hab_pos)
  refine ⟨hPpos, pos_ne_zero hPpos, ?_, ?_⟩
  · clear h2p h4p h8p h16p h128p hPpos hab_pos hnum_ne hc ha hb hI0
    have hmul_ne : ∀ {x y : R}, x ≠ 0 → y ≠ 0 → x * y ≠ 0 := by
      intro x y hx hy hxy
      have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hx
      have h2 : x⁻¹ * (x * y) = 0 := by rw [hxy]; grind
      have h3 : x⁻¹ * (x * y) = y := by grind
      exact hy (h3.symm.trans h2)
    have hca3 : ca * ca * ca ≠ 0 := hmul_ne (hmul_ne hca hca) hca
    have hb3 : b * b * b ≠ 0 := hmul_ne (hmul_ne hbne hbne) hbne
    have hden1 : 128 * (ca * ca * ca) * (b * b * b) ≠ 0 := hmul_ne (hmul_ne h128ne hca3) hb3
    have hden2 : 8 * (ca * ca * ca) * b ≠ 0 := hmul_ne (hmul_ne h8ne hca3) hbne
    have hnum2 : I0 * a ≠ 0 := hmul_ne hI0ne hane
    have hFm_ne : I0 * a / (8 * (ca * ca * ca) * b) ≠ 0 := by
      rw [Lean.Grind.Field.div_eq_mul_inv]
      refine hmul_ne hnum2 ?_
      intro hi
      have h1 := Lean.Grind.Field.mul_inv_cancel hden2
      rw [hi] at h1
      have h0 : 8 * (ca * ca * ca) * b * (0 : R) = 0 := by grind
      rw [h0] at h1; exact Lean.Grind.Field.zero_ne_one h1
    have hden3 : 16 * (b * b) ≠ 0 := hmul_ne h16ne (hmul_ne hbne hbne)
    clear hmul_ne
    -- Clear denominators: LHS * Fm = FA and RHS * Fm = FA
    have hlhs : -(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) / (I0 * a / (8 * (ca * ca * ca) * b)) *
        (I0 * a / (8 * (ca * ca * ca) * b)) = -(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) := by
      rw [Lean.Grind.Field.div_eq_mul_inv]
      have h1 := Lean.Grind.Field.mul_inv_cancel hFm_ne
      grind
    have hrhs : -(a * a) / (16 * (b * b)) * (I0 * a / (8 * (ca * ca * ca) * b)) =
        -(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) := by
      clear hlhs hFm_ne
      grind
    have hdiff : (-(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) / (I0 * a / (8 * (ca * ca * ca) * b)) -
        -(a * a) / (16 * (b * b))) * (I0 * a / (8 * (ca * ca * ca) * b)) = 0 := by
      have hexp : (-(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) / (I0 * a / (8 * (ca * ca * ca) * b)) -
          -(a * a) / (16 * (b * b))) * (I0 * a / (8 * (ca * ca * ca) * b)) =
          -(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) / (I0 * a / (8 * (ca * ca * ca) * b)) *
            (I0 * a / (8 * (ca * ca * ca) * b)) -
          -(a * a) / (16 * (b * b)) * (I0 * a / (8 * (ca * ca * ca) * b)) := by clear hlhs hrhs; grind
      rw [hexp, hlhs, hrhs]; clear hlhs hrhs hexp; grind
    have hinv := Lean.Grind.Field.mul_inv_cancel hFm_ne
    have hmul0 : (-(I0 * (a * a * a)) / (128 * (ca * ca * ca) * (b * b * b)) / (I0 * a / (8 * (ca * ca * ca) * b)) -
        -(a * a) / (16 * (b * b))) * (I0 * a / (8 * (ca * ca * ca) * b)) *
        (I0 * a / (8 * (ca * ca * ca) * b))⁻¹ = 0 := by rw [hdiff]; clear hdiff hinv hlhs hrhs; grind
    clear hlhs hrhs hdiff
    grind
  · intro hzero
    have hmul : (4 * I0 * (a + b) / (c * c * c * c * c * c)) * (c * c * c * c * c * c) = 0 := by
      rw [hzero]; clear h2p h4p h8p h16p h128p hPpos hab_pos; grind
    have hc6_ne : c * c * c * c * c * c ≠ 0 := by
      clear h2p h4p h8p h16p h128p hPpos hab_pos hnum_ne hzero hmul
      have hmul_ne : ∀ {x y : R}, x ≠ 0 → y ≠ 0 → x * y ≠ 0 := by
        intro x y hx hy hxy
        have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hx
        have h2 : x⁻¹ * (x * y) = 0 := by rw [hxy]; grind
        have h3 : x⁻¹ * (x * y) = y := by grind
        exact hy (h3.symm.trans h2)
      exact hmul_ne (hmul_ne (hmul_ne (hmul_ne (hmul_ne hc hc) hc) hc) hc) hc
    have hcancel : (4 * I0 * (a + b) / (c * c * c * c * c * c)) * (c * c * c * c * c * c) =
        4 * I0 * (a + b) := by
      rw [Lean.Grind.Field.div_eq_mul_inv]
      have h1 := Lean.Grind.Field.mul_inv_cancel hc6_ne
      clear h2p h4p h8p h16p h128p hPpos hab_pos hnum_ne hzero hmul
      grind
    rw [hcancel] at hmul
    exact hnum_ne hmul

-- ============================================================================
-- 7. Axiom Audit Receipts (Must report ONLY [propext, Classical.choice, Quot.sound])
-- ============================================================================

#print axioms instRealCalculusRat
#print axioms rat_realCalculus_nontrivial_witness
#print axioms rat_concrete_zero_parameter_instantiation
#print axioms velGrad_sym_iff_L_zero
#print axioms codex_B1_counterexample_to_Xdot_Xinv
#print axioms mat3_trace_sq_sym0_skew_identity
#print axioms velGrad_riccati_and_vol_cbrt_curvature
#print axioms general_Nd_signed_gram_congruence
#print axioms general_Nd_signed_gram_quad_identity
#print axioms general_Nd_signed_gram_contradiction
#print axioms antipodal_gradF_dot_TDelta_zero
#print axioms antipodal_dU4_dDelta_eq_p_over_4ma_DV
#print axioms antipodal_angMom_sq_identity
#print axioms antipodal_holder_inf3_impossibility
#print axioms antipodal_P4_and_C4_puiseux_obstructions

end Spatial4BodySaariW4

