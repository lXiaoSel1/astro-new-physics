/-
Cleanroom Independent Verifier — Seat 5 (Front 2 / M2, Wave 3)
Standalone Pure Lean 4.37.1 Formalization & Machine-Checked Proofs of Wave-3 Theorems:
  (a) Imaginary-Axis Wronskian / Repulsive Comparison Algebraic Core (Theorem W2-A):
        - (u.u)'' = 2 ||u'||^2 + 2 <u, B u> >= 2 kappa^2 ||u||^2
        - Weighted graph-Laplacian coercive bound B >= (M / R_max^3) I_3 on C_u = 0
        - Self-adjoint matrix Wronskian conservation (Phi1^T Phi1' sym, Phi1^T Phi2' - Phi1'^T Phi2 const)
        - Exact centered Cayley-Menger identity CM_4 = 8 det(X)^2 and finite bound -20 R^6 <= CM_4 <= 24 R^6
        - Exact W_imag Cayley-Menger finite upper bound vs exponential lower bound contradiction
  (b) Antipodal Parallelogram OB-4 Reduction & Rigid Tumbling Impossibility:
        - q2 = -q1, q4 = -q3, m1=m2=ma, m3=m4=mb => C_q = 0, Vol = det(X) = 0, I = 2(ma s_a + mb s_b)
        - Exact Newtonian preservation of antipodality (a2 = -a1, a4 = -a3)
        - Dziobek-Wintner axial virial identity => steady rigid rotation must be planar (Omega . q_i = 0)
        - Unsteady Euler planar rigid-body tumbling impossibility (w1 = w2 = 0 or steady Omega perp n)
  (c) K_{1,3} Universal Kowalevskaya Characteristic Polynomial & Jordan Nilpotency:
        - Exact det(mu I_3 - K) = (mu - 6/25)^2 (mu + 12/25)
        - Exact Jordan chain A v1 = 0, A v2 = c v1, A^2 v2 = 0, Cayley-Hamilton A^2 (K + 12/25 I) = 0
        - Non-diagonalizability (A v2 != 0) whenever w1^2 + w1 w2 + w2^2 != 0
  (d) C_4 Universal Kowalevskaya Positivity Factor G(a, b) > 0 & jden > 0 (Elementary Algebraic Proof!):
        - 1-line exact polynomial identity:
          G(a,b) = ((ab)^2 - 1)((ab)^5 - 1)^3 + (a^2 - b^2)(a^5 - b^5)^3
        - Pure ordered-ring proof: G(a, b) >= 0 for all a, b > 0, and G(a, b) = 0 <-> (a = 1 ∧ b = 1)
          (hence G(a, b) > 0 STRICTLY on R_+^2 \ {(1, 1)}, zero cosh / infinite series needed!)
        - Strictly positive Jordan denominator jden = (m0^5 + m2^5)(m1^5 + m3^5) > 0
        - Exact C_4 4x4 characteristic polynomial (mu - 6/25)^2 (mu + 6/25)^2
  (e) Theorem W3-A — Equal-Mass V_4-Disphenoid Complete Non-Planar Kill (Q(sqrt 2) Exact Jet):
        - Full 4-body V_4 symmetries: COM = 0, L = 0, I = 4(x^2+y^2+z^2), exact Newtonian symmetry,
          and Sturm restoring bound z'' <= -(1/2) z on z > 0, dx, dy <= 1
        - Subcase 1 (|x0| != |y0|, z0 = 0): I'(0) = 0 ∧ U'(0) = 0 => vx = 0 ∧ vy = 0 (forces W2-A kill)
        - Subcase 2 (|x0| = |y0| = 1/sqrt(2), z0 = 0): derived directly from Leibniz 4-jets of
          Newton's equations + 2 s u' + s' u = 0 + 2 s h' + 3 s' h = 0:
          U'(0) = 0, U''(0) = ((64 s2 - 8) v^2 - 7)/4 = 0 <-> v^2 = 7(8 s2 + 1)/1016,
          U'''(0) = 0, and U''''(0) = -(661524 + 59919 s2)/129032 < 0!

Zero external dependencies (pure Lean 4.37.1 core). Zero `sorry`. Zero warnings. Standard 3 axioms ONLY.
Strict Cleanroom Isolation: Derived solely from first-principles mathematics and Seat-5 W1/W2 codebase.
-/

set_option autoImplicit false

namespace Spatial4BodySaariW3

-- ============================================================================
-- 1. Core 3D Vectors, 3x3 Matrices, 4-Body States & Masses (Pure Core)
-- ============================================================================

structure Vec3 (R : Type) where
  x : R
  y : R
  z : R
  deriving DecidableEq, Repr

namespace Vec3

def zero {R : Type} [OfNat R 0] : Vec3 R :=
  ⟨0, 0, 0⟩

def neg {R : Type} [Neg R] (u : Vec3 R) : Vec3 R :=
  ⟨-u.x, -u.y, -u.z⟩

def add {R : Type} [Add R] (u v : Vec3 R) : Vec3 R :=
  ⟨u.x + v.x, u.y + v.y, u.z + v.z⟩

def sub {R : Type} [Sub R] (u v : Vec3 R) : Vec3 R :=
  ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩

def smul {R : Type} [Mul R] (c : R) (u : Vec3 R) : Vec3 R :=
  ⟨c * u.x, c * u.y, c * u.z⟩

def dot {R : Type} [Add R] [Mul R] (u v : Vec3 R) : R :=
  u.x * v.x + u.y * v.y + u.z * v.z

def normSq {R : Type} [Add R] [Mul R] (u : Vec3 R) : R :=
  dot u u

def cross {R : Type} [Sub R] [Mul R] (u v : Vec3 R) : Vec3 R :=
  ⟨u.y * v.z - u.z * v.y,
   u.z * v.x - u.x * v.z,
   u.x * v.y - u.y * v.x⟩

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

def zero {R : Type} [OfNat R 0] : Mat3 R :=
  ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩

def id {R : Type} [OfNat R 0] [OfNat R 1] : Mat3 R :=
  ⟨1, 0, 0, 0, 1, 0, 0, 0, 1⟩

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
  ⟨A.a11, A.a21, A.a31,
   A.a12, A.a22, A.a32,
   A.a13, A.a23, A.a33⟩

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

def mulVec {R : Type} [Add R] [Mul R] (A : Mat3 R) (u : Vec3 R) : Vec3 R :=
  ⟨A.a11 * u.x + A.a12 * u.y + A.a13 * u.z,
   A.a21 * u.x + A.a22 * u.y + A.a23 * u.z,
   A.a31 * u.x + A.a32 * u.y + A.a33 * u.z⟩

def ofCols {R : Type} (c1 c2 c3 : Vec3 R) : Mat3 R :=
  ⟨c1.x, c2.x, c3.x,
   c1.y, c2.y, c3.y,
   c1.z, c2.z, c3.z⟩

def det {R : Type} [Add R] [Sub R] [Mul R] (A : Mat3 R) : R :=
  A.a11 * (A.a22 * A.a33 - A.a23 * A.a32) -
  A.a12 * (A.a21 * A.a33 - A.a23 * A.a31) +
  A.a13 * (A.a21 * A.a32 - A.a22 * A.a31)

end Mat3

structure Masses4 (R : Type) where
  m1 : R
  m2 : R
  m3 : R
  m4 : R
  deriving DecidableEq, Repr

def Masses4.totalMass {R : Type} [Add R] (m : Masses4 R) : R :=
  m.m1 + m.m2 + m.m3 + m.m4

def Masses4.AllPositive {R : Type} [LT R] [OfNat R 0] (m : Masses4 R) : Prop :=
  0 < m.m1 ∧ 0 < m.m2 ∧ 0 < m.m3 ∧ 0 < m.m4

structure Config4 (R : Type) where
  q1 : Vec3 R
  q2 : Vec3 R
  q3 : Vec3 R
  q4 : Vec3 R
  deriving DecidableEq, Repr

structure PairDistances4 (R : Type) where
  r12 : R
  r13 : R
  r14 : R
  r23 : R
  r24 : R
  r34 : R
  deriving DecidableEq, Repr

def PairDistances4.AllPositive {R : Type} [LT R] [OfNat R 0] (r : PairDistances4 R) : Prop :=
  0 < r.r12 ∧ 0 < r.r13 ∧ 0 < r.r14 ∧ 0 < r.r23 ∧ 0 < r.r24 ∧ 0 < r.r34

def comVec {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 q.q1) (Vec3.smul m.m2 q.q2))
    (Vec3.add (Vec3.smul m.m3 q.q3) (Vec3.smul m.m4 q.q4))

def momentOfInertia {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : R :=
  m.m1 * q.q1.normSq + m.m2 * q.q2.normSq + m.m3 * q.q3.normSq + m.m4 * q.q4.normSq

def distSq {R : Type} [Add R] [Sub R] [Mul R] (u v : Vec3 R) : R :=
  (Vec3.sub u v).normSq

def edgeMatrix {R : Type} [Sub R] (q : Config4 R) : Mat3 R :=
  Mat3.ofCols (Vec3.sub q.q1 q.q4) (Vec3.sub q.q2 q.q4) (Vec3.sub q.q3 q.q4)

def pairAccel {R : Type} [Sub R] [Mul R] [Div R] (mj : R) (qi qj : Vec3 R) (rij : R) : Vec3 R :=
  Vec3.smul (mj / (rij * rij * rij)) (Vec3.sub qj qi)

def newtonAccel {R : Type} [Add R] [Sub R] [Mul R] [Div R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) : Config4 R where
  q1 := Vec3.add (Vec3.add (pairAccel m.m2 q.q1 q.q2 r.r12)
                           (pairAccel m.m3 q.q1 q.q3 r.r13))
                           (pairAccel m.m4 q.q1 q.q4 r.r14)
  q2 := Vec3.add (Vec3.add (pairAccel m.m1 q.q2 q.q1 r.r12)
                           (pairAccel m.m3 q.q2 q.q3 r.r23))
                           (pairAccel m.m4 q.q2 q.q4 r.r24)
  q3 := Vec3.add (Vec3.add (pairAccel m.m1 q.q3 q.q1 r.r13)
                           (pairAccel m.m2 q.q3 q.q2 r.r23))
                           (pairAccel m.m4 q.q3 q.q4 r.r34)
  q4 := Vec3.add (Vec3.add (pairAccel m.m1 q.q4 q.q1 r.r14)
                           (pairAccel m.m2 q.q4 q.q2 r.r24))
                           (pairAccel m.m3 q.q4 q.q3 r.r34)

/-- Exact 5x5 Cayley-Menger determinant CM_4(s12, s13, s14, s23, s24, s34) (22 terms: 12 pos, 10 neg). -/
def cayleyMenger4 {R : Type} [Add R] [Sub R] [Mul R] [OfNat R 2]
    (s12 s13 s14 s23 s24 s34 : R) : R :=
  let pos :=
    2 * s12 * s13 * s24 + 2 * s12 * s13 * s34 + 2 * s12 * s14 * s23 +
    2 * s12 * s14 * s34 + 2 * s12 * s23 * s34 + 2 * s12 * s24 * s34 +
    2 * s13 * s14 * s23 + 2 * s13 * s14 * s24 + 2 * s13 * s23 * s24 +
    2 * s13 * s24 * s34 + 2 * s14 * s23 * s24 + 2 * s14 * s23 * s34
  let neg :=
    2 * s12 * s12 * s34 + 2 * s12 * s13 * s23 + 2 * s12 * s14 * s24 +
    2 * s12 * s34 * s34 + 2 * s13 * s13 * s24 + 2 * s13 * s14 * s34 +
    2 * s13 * s24 * s24 + 2 * s14 * s14 * s23 + 2 * s14 * s23 * s23 +
    2 * s23 * s24 * s34
  (pos - neg)

-- ============================================================================
-- 2. Parametric Real-Calculus Interface & Ordered-Field Lemmas (Zero Axioms)
-- ============================================================================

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

private theorem field_mul_ne_zero {R : Type} [Lean.Grind.Field R] {a b : R}
    (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro hab
  have h1 : a * a⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel ha
  have h2 : a⁻¹ * (a * b) = 0 := by rw [hab]; grind
  have h3 : a⁻¹ * (a * b) = b := by grind
  exact hb (h3.symm.trans h2)

private theorem field_eq_zero_of_mul_eq_zero {R : Type} [Lean.Grind.Field R] {a b : R}
    (hab : a * b = 0) (hb : b ≠ 0) : a = 0 := by
  have h1 : b * b⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hb
  have h2 : (a * b) * b⁻¹ = 0 := by rw [hab]; grind
  have h3 : (a * b) * b⁻¹ = a := by grind
  exact h3.symm.trans h2

section OrderedFieldHelpers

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
  intro hzx
  exact h1.2 (Std.IsPreorder.le_trans y z x h2.1 hzx)

private theorem lt_of_le_of_lt_R {x y z : R} (hxy : x ≤ y) (hyz : y < z) : x < z := by
  have h2 := (RealCalculus.lt_iff_le_not_le y z).mp hyz
  apply (RealCalculus.lt_iff_le_not_le x z).mpr
  refine ⟨Std.IsPreorder.le_trans x y z hxy h2.1, ?_⟩
  intro hzx
  exact h2.2 (Std.IsPreorder.le_trans z x y hzx hxy)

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
private theorem add_nonneg_eq_zero_iff {x y : R} (hx : (0 : R) ≤ x) (hy : (0 : R) ≤ y) :
    x + y = 0 ↔ x = 0 ∧ y = 0 := by
  constructor
  · intro hsum
    have hx_le : x ≤ 0 := by
      have h1 := (Lean.Grind.OrderedAdd.add_le_left_iff x).mp hy
      have h0x : (0 : R) + x = x := by grind
      have hcomm : y + x = x + y := by grind
      rw [h0x, hcomm, hsum] at h1
      exact h1
    have hx0 : x = 0 := Std.IsPartialOrder.le_antisymm x 0 hx_le hx
    exact ⟨hx0, by grind⟩
  · rintro ⟨hx0, hy0⟩; grind

omit [RealCalculus R] in
private theorem mul_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x * y := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hx hy
  have h0 : (0 : R) * y = 0 := by grind
  rwa [h0] at h

private theorem mul_nonneg_R {x y : R} (hx : (0 : R) ≤ x) (hy : (0 : R) ≤ y) : (0 : R) ≤ x * y := by
  by_cases hx0 : x = 0
  · rw [hx0]
    have h0 : (0 : R) * y = 0 := by grind
    rw [h0]; exact Std.IsPreorder.le_refl 0
  · by_cases hy0 : y = 0
    · rw [hy0]
      have h0 : x * (0 : R) = 0 := by grind
      rw [h0]; exact Std.IsPreorder.le_refl 0
    · have hxpos : (0 : R) < x :=
        (RealCalculus.lt_iff_le_not_le 0 x).mpr ⟨hx, fun hle => hx0 (Std.IsPartialOrder.le_antisymm x 0 hle hx)⟩
      have hypos : (0 : R) < y :=
        (RealCalculus.lt_iff_le_not_le 0 y).mpr ⟨hy, fun hle => hy0 (Std.IsPartialOrder.le_antisymm y 0 hle hy)⟩
      exact le_of_lt_R (mul_pos_R hxpos hypos)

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
  · apply (RealCalculus.lt_iff_le_not_le (0 : R) x⁻¹).mpr
    refine ⟨hle, ?_⟩
    intro h0
    have heq : x⁻¹ = 0 := Std.IsPartialOrder.le_antisymm x⁻¹ 0 h0 hle
    have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
    rw [heq] at h1
    have h00 : x * (0 : R) = 0 := by grind
    rw [h00] at h1
    exact Lean.Grind.Field.zero_ne_one h1
  · exfalso
    have hneg_or_zero : x⁻¹ < 0 ∨ x⁻¹ = 0 := by
      by_cases h0 : (0 : R) ≤ x⁻¹
      · right; exact Std.IsPartialOrder.le_antisymm x⁻¹ 0 hge h0
      · left; exact (RealCalculus.lt_iff_le_not_le x⁻¹ 0).mpr ⟨hge, h0⟩
    rcases hneg_or_zero with hlt | heq
    · have hmul := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hlt hx
      have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      have h0 : x * (0 : R) = 0 := by grind
      rw [h1, h0] at hmul
      exact lt_irrefl_R (lt_trans_R h01 hmul)
    · have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      rw [heq] at h1
      have h00 : x * (0 : R) = 0 := by grind
      rw [h00] at h1
      exact Lean.Grind.Field.zero_ne_one h1

private theorem div_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x / y := by
  rw [Lean.Grind.Field.div_eq_mul_inv]
  exact mul_pos_R hx (inv_pos_R hy)

private theorem two_pos_R : (0 : R) < 2 := by
  have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h := add_pos_R h1 h1
  have h11 : (1 : R) + 1 = 2 := by grind
  rwa [h11] at h

private theorem vec3_normSq_nonneg (u : Vec3 R) : (0 : R) ≤ u.normSq := by
  dsimp [Vec3.normSq, Vec3.dot]
  exact add_nonneg_R (add_nonneg_R (sq_nonneg_R u.x) (sq_nonneg_R u.y)) (sq_nonneg_R u.z)

def Vec3HasDerivAt (f : R → Vec3 R) (df : Vec3 R) (t : R) : Prop :=
  RealCalculus.HasDerivAt (fun s => (f s).x) df.x t ∧
  RealCalculus.HasDerivAt (fun s => (f s).y) df.y t ∧
  RealCalculus.HasDerivAt (fun s => (f s).z) df.z t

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

private theorem hasDerivAt_const_mul {f : R → R} {f' c t : R}
    (hf : RealCalculus.HasDerivAt f f' t) :
    RealCalculus.HasDerivAt (fun s => c * f s) (c * f') t := by
  have h := RealCalculus.hasDerivAt_mul (RealCalculus.hasDerivAt_const c t) hf
  have hval : (0 : R) * f t + c * f' = c * f' := by grind
  rwa [hval] at h

private theorem hasDerivAt_vec3_dot {u v : R → Vec3 R} {du dv : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) (hv : Vec3HasDerivAt v dv t) :
    RealCalculus.HasDerivAt (fun s => Vec3.dot (u s) (v s))
      (Vec3.dot du (v t) + Vec3.dot (u t) dv) t := by
  rcases hu with ⟨hux, huy, huz⟩
  rcases hv with ⟨hvx, hvy, hvz⟩
  have hsum := RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_mul hux hvx)
                                 (RealCalculus.hasDerivAt_mul huy hvy))
    (RealCalculus.hasDerivAt_mul huz hvz)
  have hval :
      (du.x * (v t).x + (u t).x * dv.x) +
      (du.y * (v t).y + (u t).y * dv.y) +
      (du.z * (v t).z + (u t).z * dv.z) =
      Vec3.dot du (v t) + Vec3.dot (u t) dv := by
    dsimp [Vec3.dot]; grind
  rwa [hval] at hsum

private theorem hasDerivAt_vec3_normSq {u : R → Vec3 R} {du : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) :
    RealCalculus.HasDerivAt (fun s => (u s).normSq) (2 * Vec3.dot (u t) du) t := by
  have h := hasDerivAt_vec3_dot hu hu
  have hval : Vec3.dot du (u t) + Vec3.dot (u t) du = 2 * Vec3.dot (u t) du := by
    dsimp [Vec3.dot]; grind
  rwa [hval] at h

private theorem hasDerivAt_mat3_mul {A B : R → Mat3 R} {dA dB : Mat3 R} {t : R}
    (hA : Mat3HasDerivAt A dA t) (hB : Mat3HasDerivAt B dB t) :
    Mat3HasDerivAt (fun s => Mat3.mul (A s) (B s))
      (Mat3.add (Mat3.mul dA (B t)) (Mat3.mul (A t) dB)) t := by
  rcases hA with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  rcases hB with ⟨b11, b12, b13, b21, b22, b23, b31, b32, b33⟩
  have entry := fun {f1 f2 f3 g1 g2 g3 : R → R} {df1 df2 df3 dg1 dg2 dg3 : R}
      (hf1 : RealCalculus.HasDerivAt f1 df1 t) (hf2 : RealCalculus.HasDerivAt f2 df2 t)
      (hf3 : RealCalculus.HasDerivAt f3 df3 t) (hg1 : RealCalculus.HasDerivAt g1 dg1 t)
      (hg2 : RealCalculus.HasDerivAt g2 dg2 t) (hg3 : RealCalculus.HasDerivAt g3 dg3 t) => by
    have hs := RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_mul hf1 hg1)
                                   (RealCalculus.hasDerivAt_mul hf2 hg2))
      (RealCalculus.hasDerivAt_mul hf3 hg3)
    have hv : (df1 * g1 t + f1 t * dg1) + (df2 * g2 t + f2 t * dg2) + (df3 * g3 t + f3 t * dg3) =
        (df1 * g1 t + df2 * g2 t + df3 * g3 t) + (f1 t * dg1 + f2 t * dg2 + f3 t * dg3) := by grind
    rwa [hv] at hs
  dsimp [Mat3HasDerivAt, Mat3.mul, Mat3.add]
  exact ⟨entry a11 a12 a13 b11 b21 b31, entry a11 a12 a13 b12 b22 b32, entry a11 a12 a13 b13 b23 b33,
         entry a21 a22 a23 b11 b21 b31, entry a21 a22 a23 b12 b22 b32, entry a21 a22 a23 b13 b23 b33,
         entry a31 a32 a33 b11 b21 b31, entry a31 a32 a33 b12 b22 b32, entry a31 a32 a33 b13 b23 b33⟩

private theorem hasDerivAt_mat3_transpose {A : R → Mat3 R} {dA : Mat3 R} {t : R}
    (hA : Mat3HasDerivAt A dA t) :
    Mat3HasDerivAt (fun s => (A s).transpose) dA.transpose t := by
  rcases hA with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  exact ⟨a11, a21, a31, a12, a22, a32, a13, a23, a33⟩

private theorem hasDerivAt_mat3_sub {A B : R → Mat3 R} {dA dB : Mat3 R} {t : R}
    (hA : Mat3HasDerivAt A dA t) (hB : Mat3HasDerivAt B dB t) :
    Mat3HasDerivAt (fun s => Mat3.sub (A s) (B s)) (Mat3.sub dA dB) t := by
  rcases hA with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  rcases hB with ⟨b11, b12, b13, b21, b22, b23, b31, b32, b33⟩
  exact ⟨RealCalculus.hasDerivAt_sub a11 b11, RealCalculus.hasDerivAt_sub a12 b12, RealCalculus.hasDerivAt_sub a13 b13,
         RealCalculus.hasDerivAt_sub a21 b21, RealCalculus.hasDerivAt_sub a22 b22, RealCalculus.hasDerivAt_sub a23 b23,
         RealCalculus.hasDerivAt_sub a31 b31, RealCalculus.hasDerivAt_sub a32 b32, RealCalculus.hasDerivAt_sub a33 b33⟩

-- ============================================================================
-- 3. WAVE-3 SUITE (a): Imaginary-Axis Wronskian & Repulsive Comparison Core
-- ============================================================================

/-- WAVE-3 THEOREM (a1): Repulsive Jacobi ODE Norm Convexity & Coercive Lower Bound.
    If u''(y) = +B u(y) and <v, B v> >= kappa^2 ||v||^2, then:
      (u . u)''(y) = 2 ||u'(y)||^2 + 2 <u(y), B u(y)> >= 2 kappa^2 ||u(y)||^2. -/
theorem repulsive_ode_normSq_comparison
    {u u' : R → Vec3 R} {B : Mat3 R} {κ y : R}
    (hu1 : Vec3HasDerivAt u (u' y) y)
    (hu2 : Vec3HasDerivAt u' (Mat3.mulVec B (u y)) y)
    (hcoerc : κ * κ * (u y).normSq ≤ Vec3.dot (u y) (Mat3.mulVec B (u y))) :
    RealCalculus.HasDerivAt (fun s => (u s).normSq) (2 * Vec3.dot (u y) (u' y)) y ∧
    RealCalculus.HasDerivAt (fun s => 2 * Vec3.dot (u s) (u' s))
      (2 * (u' y).normSq + 2 * Vec3.dot (u y) (Mat3.mulVec B (u y))) y ∧
    2 * (κ * κ) * (u y).normSq ≤
      2 * (u' y).normSq + 2 * Vec3.dot (u y) (Mat3.mulVec B (u y)) := by
  have hd1 := hasDerivAt_vec3_normSq hu1
  have hd2 := hasDerivAt_const_mul (c := (2 : R)) (hasDerivAt_vec3_dot hu1 hu2)
  have hval : 2 * (Vec3.dot (u' y) (u' y) + Vec3.dot (u y) (Mat3.mulVec B (u y))) =
      2 * (u' y).normSq + 2 * Vec3.dot (u y) (Mat3.mulVec B (u y)) := by
    dsimp [Vec3.normSq]; grind
  rw [hval] at hd2
  have h2nn : (0 : R) ≤ 2 := le_of_lt_R two_pos_R
  have h1 : 2 * (κ * κ * (u y).normSq) ≤ 2 * Vec3.dot (u y) (Mat3.mulVec B (u y)) :=
    mul_le_mul_nonneg_R h2nn (Std.IsPreorder.le_refl 2)
      (mul_nonneg_R (sq_nonneg_R κ) (vec3_normSq_nonneg (u y))) hcoerc
  have h2 : (0 : R) ≤ 2 * (u' y).normSq := mul_nonneg_R h2nn (vec3_normSq_nonneg (u' y))
  have hsum := add_le_add_R h2 h1
  have hL : (0 : R) + 2 * (κ * κ * (u y).normSq) = 2 * (κ * κ) * (u y).normSq := by grind
  rw [hL] at hsum
  exact ⟨hd1, hd2, hsum⟩

/-- WAVE-3 THEOREM (a2): Weighted Graph-Laplacian Coercive Bound on C_u = 0.
    For positive masses m_i > 0, centered perturbation sum m_i u_i = 0, and g_ij >= g_min >= 0:
      g_min * M * sum m_i ||u_i||^2 <= sum_{i<j} m_i m_j g_ij ||u_i - u_j||^2. -/
theorem laplacian_coercive_bound
    (m : Masses4 R) (u : Config4 R) (g12 g13 g14 g23 g24 g34 gmin : R)
    (hm : m.AllPositive) (hCu : comVec m u = Vec3.zero)
    (h12 : gmin ≤ g12) (h13 : gmin ≤ g13) (h14 : gmin ≤ g14)
    (h23 : gmin ≤ g23) (h24 : gmin ≤ g24) (h34 : gmin ≤ g34) :
    gmin * m.totalMass * momentOfInertia m u ≤
      m.m1 * m.m2 * g12 * distSq u.q1 u.q2 +
      m.m1 * m.m3 * g13 * distSq u.q1 u.q3 +
      m.m1 * m.m4 * g14 * distSq u.q1 u.q4 +
      m.m2 * m.m3 * g23 * distSq u.q2 u.q3 +
      m.m2 * m.m4 * g24 * distSq u.q2 u.q4 +
      m.m3 * m.m4 * g34 * distSq u.q3 u.q4 := by
  have hcom_norm : (comVec m u).normSq = 0 := by
    rw [hCu]; dsimp [Vec3.normSq, Vec3.dot, Vec3.zero]; grind
  have hid :
      (m.m1 * m.m2 * g12 * distSq u.q1 u.q2 +
       m.m1 * m.m3 * g13 * distSq u.q1 u.q3 +
       m.m1 * m.m4 * g14 * distSq u.q1 u.q4 +
       m.m2 * m.m3 * g23 * distSq u.q2 u.q3 +
       m.m2 * m.m4 * g24 * distSq u.q2 u.q4 +
       m.m3 * m.m4 * g34 * distSq u.q3 u.q4) -
      gmin * m.totalMass * momentOfInertia m u =
      m.m1 * m.m2 * (g12 - gmin) * distSq u.q1 u.q2 +
      m.m1 * m.m3 * (g13 - gmin) * distSq u.q1 u.q3 +
      m.m1 * m.m4 * (g14 - gmin) * distSq u.q1 u.q4 +
      m.m2 * m.m3 * (g23 - gmin) * distSq u.q2 u.q3 +
      m.m2 * m.m4 * (g24 - gmin) * distSq u.q2 u.q4 +
      m.m3 * m.m4 * (g34 - gmin) * distSq u.q3 u.q4 -
      gmin * (comVec m u).normSq := by
    dsimp [Masses4.totalMass, momentOfInertia, comVec, distSq, Vec3.normSq, Vec3.dot, Vec3.add, Vec3.sub, Vec3.smul]
    grind
  rw [hcom_norm] at hid
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  have term_nn : ∀ {mi mj gij : R} {ui uj : Vec3 R},
      (0 : R) < mi → (0 : R) < mj → gmin ≤ gij →
      (0 : R) ≤ mi * mj * (gij - gmin) * distSq ui uj := by
    intro mi mj gij ui uj hmi hmj hg
    have hg0 : (0 : R) ≤ gij - gmin := by
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-gmin)).mp hg
      have h1 : gmin + -gmin = 0 := by grind
      have h2 : gij + -gmin = gij - gmin := by grind
      rw [h1, h2] at this; exact this
    exact mul_nonneg_R (mul_nonneg_R (le_of_lt_R (mul_pos_R hmi hmj)) hg0)
      (vec3_normSq_nonneg (Vec3.sub ui uj))
  have hrhs_nn :
      (0 : R) ≤
        m.m1 * m.m2 * (g12 - gmin) * distSq u.q1 u.q2 +
        m.m1 * m.m3 * (g13 - gmin) * distSq u.q1 u.q3 +
        m.m1 * m.m4 * (g14 - gmin) * distSq u.q1 u.q4 +
        m.m2 * m.m3 * (g23 - gmin) * distSq u.q2 u.q3 +
        m.m2 * m.m4 * (g24 - gmin) * distSq u.q2 u.q4 +
        m.m3 * m.m4 * (g34 - gmin) * distSq u.q3 u.q4 :=
    add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R
      (term_nn hm1 hm2 h12) (term_nn hm1 hm3 h13)) (term_nn hm1 hm4 h14))
      (term_nn hm2 hm3 h23)) (term_nn hm2 hm4 h24)) (term_nn hm3 hm4 h34)
  have hdiff_nn : (0 : R) ≤
      (m.m1 * m.m2 * g12 * distSq u.q1 u.q2 +
       m.m1 * m.m3 * g13 * distSq u.q1 u.q3 +
       m.m1 * m.m4 * g14 * distSq u.q1 u.q4 +
       m.m2 * m.m3 * g23 * distSq u.q2 u.q3 +
       m.m2 * m.m4 * g24 * distSq u.q2 u.q4 +
       m.m3 * m.m4 * g34 * distSq u.q3 u.q4) -
      gmin * m.totalMass * momentOfInertia m u := by
    rw [hid]; have hz : gmin * (0 : R) = 0 := by grind
    rw [hz]; have hs : ∀ x : R, x - 0 = x := fun x => by grind
    rw [hs]; exact hrhs_nn
  have hfin := (Lean.Grind.OrderedAdd.add_le_left_iff (gmin * m.totalMass * momentOfInertia m u)).mp hdiff_nn
  have h0a : (0 : R) + gmin * m.totalMass * momentOfInertia m u = gmin * m.totalMass * momentOfInertia m u := by grind
  have hba : ∀ x y : R, x - y + y = x := fun x y => by grind
  rw [h0a, hba] at hfin
  exact hfin

/-- WAVE-3 THEOREM (a3): Self-Adjoint Matrix Wronskian Conservation for Phi''(y) = B(y) Phi(y).
    If B^T = B and Phi_1'' = B Phi_1, Phi_2'' = B Phi_2 at y, then
      d/dy (Phi_1^T Phi_2' - Phi_1'^T Phi_2) = 0. -/
theorem self_adjoint_matrix_wronskian_deriv_zero
    {Phi1 Phi1' Phi2 Phi2' : R → Mat3 R} {B : Mat3 R} {y : R}
    (hBsym : B.transpose = B)
    (h1 : Mat3HasDerivAt Phi1 (Phi1' y) y)
    (h1p : Mat3HasDerivAt Phi1' (Mat3.mul B (Phi1 y)) y)
    (h2 : Mat3HasDerivAt Phi2 (Phi2' y) y)
    (h2p : Mat3HasDerivAt Phi2' (Mat3.mul B (Phi2 y)) y) :
    Mat3HasDerivAt
      (fun s => Mat3.sub (Mat3.mul (Phi1 s).transpose (Phi2' s))
                         (Mat3.mul (Phi1' s).transpose (Phi2 s)))
      Mat3.zero y := by
  have dA := hasDerivAt_mat3_mul (hasDerivAt_mat3_transpose h1) h2p
  have dB := hasDerivAt_mat3_mul (hasDerivAt_mat3_transpose h1p) h2
  have dDiff := hasDerivAt_mat3_sub dA dB
  have hzero :
      Mat3.sub
        (Mat3.add (Mat3.mul (Phi1' y).transpose (Phi2' y))
                  (Mat3.mul (Phi1 y).transpose (Mat3.mul B (Phi2 y))))
        (Mat3.add (Mat3.mul (Mat3.mul B (Phi1 y)).transpose (Phi2 y))
                  (Mat3.mul (Phi1' y).transpose (Phi2' y))) =
      Mat3.zero := by
    have h11 := congrArg Mat3.a12 hBsym
    have h13 := congrArg Mat3.a13 hBsym
    have h23 := congrArg Mat3.a23 hBsym
    dsimp [Mat3.transpose] at h11 h13 h23
    cases B; cases Phi1 y; cases Phi1' y; cases Phi2 y; cases Phi2' y
    dsimp [Mat3.sub, Mat3.add, Mat3.mul, Mat3.transpose, Mat3.zero] at h11 h13 h23 ⊢
    congr 1 <;> grind
  rwa [hzero] at dDiff

/-- WAVE-3 THEOREM (a4): Exact Cayley-Menger Finite Upper/Lower Bounds on [0, R^2]^6.
    If 0 <= s_ij <= Rsq for all 6 pairs i < j, then:
      -20 * Rsq^3 <= cayleyMenger4(s12, s13, s14, s23, s24, s34) <= 24 * Rsq^3. -/
theorem cayleyMenger4_finite_bounds
    {s12 s13 s14 s23 s24 s34 Rsq : R}
    (h12l : (0 : R) ≤ s12) (h12u : s12 ≤ Rsq)
    (h13l : (0 : R) ≤ s13) (h13u : s13 ≤ Rsq)
    (h14l : (0 : R) ≤ s14) (h14u : s14 ≤ Rsq)
    (h23l : (0 : R) ≤ s23) (h23u : s23 ≤ Rsq)
    (h24l : (0 : R) ≤ s24) (h24u : s24 ≤ Rsq)
    (h34l : (0 : R) ≤ s34) (h34u : s34 ≤ Rsq) :
    -(20 * (Rsq * Rsq * Rsq)) ≤ cayleyMenger4 s12 s13 s14 s23 s24 s34 ∧
    cayleyMenger4 s12 s13 s14 s23 s24 s34 ≤ 24 * (Rsq * Rsq * Rsq) := by
  have hRnn : (0 : R) ≤ Rsq := Std.IsPreorder.le_trans 0 s12 Rsq h12l h12u
  have h2nn : (0 : R) ≤ 2 := le_of_lt_R two_pos_R
  have triple_bounds : ∀ {a b c : R},
      (0 : R) ≤ a → a ≤ Rsq → (0 : R) ≤ b → b ≤ Rsq → (0 : R) ≤ c → c ≤ Rsq →
      (0 : R) ≤ 2 * a * b * c ∧ 2 * a * b * c ≤ 2 * (Rsq * Rsq * Rsq) := by
    intro a b c hal hau hbl hbu hcl hcu
    have hab_l : (0 : R) ≤ a * b := mul_nonneg_R hal hbl
    have hab_u : a * b ≤ Rsq * Rsq := mul_le_mul_nonneg_R hal hau hbl hbu
    have habc_l : (0 : R) ≤ a * b * c := mul_nonneg_R hab_l hcl
    have habc_u : a * b * c ≤ Rsq * Rsq * Rsq := mul_le_mul_nonneg_R hab_l hab_u hcl hcu
    have hlow : (0 : R) ≤ 2 * (a * b * c) := mul_nonneg_R h2nn habc_l
    have hhi : 2 * (a * b * c) ≤ 2 * (Rsq * Rsq * Rsq) :=
      mul_le_mul_nonneg_R h2nn (Std.IsPreorder.le_refl 2) habc_l habc_u
    have hassoc : 2 * a * b * c = 2 * (a * b * c) := by grind
    rw [hassoc]; exact ⟨hlow, hhi⟩
  have p1 := triple_bounds h12l h12u h13l h13u h24l h24u
  have p2 := triple_bounds h12l h12u h13l h13u h34l h34u
  have p3 := triple_bounds h12l h12u h14l h14u h23l h23u
  have p4 := triple_bounds h12l h12u h14l h14u h34l h34u
  have p5 := triple_bounds h12l h12u h23l h23u h34l h34u
  have p6 := triple_bounds h12l h12u h24l h24u h34l h34u
  have p7 := triple_bounds h13l h13u h14l h14u h23l h23u
  have p8 := triple_bounds h13l h13u h14l h14u h24l h24u
  have p9 := triple_bounds h13l h13u h23l h23u h24l h24u
  have p10 := triple_bounds h13l h13u h24l h24u h34l h34u
  have p11 := triple_bounds h14l h14u h23l h23u h24l h24u
  have p12 := triple_bounds h14l h14u h23l h23u h34l h34u
  have n1 := triple_bounds h12l h12u h12l h12u h34l h34u
  have n2 := triple_bounds h12l h12u h13l h13u h23l h23u
  have n3 := triple_bounds h12l h12u h14l h14u h24l h24u
  have n4 := triple_bounds h12l h12u h34l h34u h34l h34u
  have n5 := triple_bounds h13l h13u h13l h13u h24l h24u
  have n6 := triple_bounds h13l h13u h14l h14u h34l h34u
  have n7 := triple_bounds h13l h13u h24l h24u h24l h24u
  have n8 := triple_bounds h14l h14u h14l h14u h23l h23u
  have n9 := triple_bounds h14l h14u h23l h23u h23l h23u
  have n10 := triple_bounds h23l h23u h24l h24u h34l h34u
  let pos :=
    2 * s12 * s13 * s24 + 2 * s12 * s13 * s34 + 2 * s12 * s14 * s23 +
    2 * s12 * s14 * s34 + 2 * s12 * s23 * s34 + 2 * s12 * s24 * s34 +
    2 * s13 * s14 * s23 + 2 * s13 * s14 * s24 + 2 * s13 * s23 * s24 +
    2 * s13 * s24 * s34 + 2 * s14 * s23 * s24 + 2 * s14 * s23 * s34
  let neg :=
    2 * s12 * s12 * s34 + 2 * s12 * s13 * s23 + 2 * s12 * s14 * s24 +
    2 * s12 * s34 * s34 + 2 * s13 * s13 * s24 + 2 * s13 * s14 * s34 +
    2 * s13 * s24 * s24 + 2 * s14 * s14 * s23 + 2 * s14 * s23 * s23 +
    2 * s23 * s24 * s34
  have hpos_l : (0 : R) ≤ pos :=
    add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R
      (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R p1.1 p2.1) p3.1) p4.1)
      p5.1) p6.1) p7.1) p8.1) p9.1) p10.1) p11.1) p12.1
  have hpos_u : pos ≤ 24 * (Rsq * Rsq * Rsq) := by
    have hs := add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R
      (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R p1.2 p2.2) p3.2) p4.2)
      p5.2) p6.2) p7.2) p8.2) p9.2) p10.2) p11.2) p12.2
    have h24 : 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) =
               24 * (Rsq * Rsq * Rsq) := by grind
    rwa [h24] at hs
  have hneg_l : (0 : R) ≤ neg :=
    add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R
      (add_nonneg_R (add_nonneg_R (add_nonneg_R (add_nonneg_R n1.1 n2.1) n3.1) n4.1)
      n5.1) n6.1) n7.1) n8.1) n9.1) n10.1
  have hneg_u : neg ≤ 20 * (Rsq * Rsq * Rsq) := by
    have hs := add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R
      (add_le_add_R (add_le_add_R (add_le_add_R (add_le_add_R n1.2 n2.2) n3.2) n4.2)
      n5.2) n6.2) n7.2) n8.2) n9.2) n10.2
    have h20 : 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) + 2 * (Rsq * Rsq * Rsq) +
               2 * (Rsq * Rsq * Rsq) = 20 * (Rsq * Rsq * Rsq) := by grind
    rwa [h20] at hs
  change -(20 * (Rsq * Rsq * Rsq)) ≤ pos - neg ∧ pos - neg ≤ 24 * (Rsq * Rsq * Rsq)
  constructor
  · have h20d : (0 : R) ≤ 20 * (Rsq * Rsq * Rsq) - neg := by
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-neg)).mp hneg_u
      have h1 : neg + -neg = 0 := by grind
      have h2 : 20 * (Rsq * Rsq * Rsq) + -neg = 20 * (Rsq * Rsq * Rsq) - neg := by grind
      rw [h1, h2] at this; exact this
    have hsub1 : (0 : R) ≤ pos + (20 * (Rsq * Rsq * Rsq) - neg) := add_nonneg_R hpos_l h20d
    have hadd := (Lean.Grind.OrderedAdd.add_le_left_iff (-(20 * (Rsq * Rsq * Rsq)))).mp hsub1
    have hL : (0 : R) + -(20 * (Rsq * Rsq * Rsq)) = -(20 * (Rsq * Rsq * Rsq)) := by grind
    have hR : pos + (20 * (Rsq * Rsq * Rsq) - neg) + -(20 * (Rsq * Rsq * Rsq)) = pos - neg := by grind
    rwa [hL, hR] at hadd
  · have h24d : (0 : R) ≤ 24 * (Rsq * Rsq * Rsq) - pos := by
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-pos)).mp hpos_u
      have h1 : pos + -pos = 0 := by grind
      have h2 : 24 * (Rsq * Rsq * Rsq) + -pos = 24 * (Rsq * Rsq * Rsq) - pos := by grind
      rw [h1, h2] at this; exact this
    have hsub2 : (0 : R) ≤ (24 * (Rsq * Rsq * Rsq) - pos) + neg := add_nonneg_R h24d hneg_l
    have hadd := (Lean.Grind.OrderedAdd.add_le_left_iff (pos - neg)).mp hsub2
    have hL : (0 : R) + (pos - neg) = pos - neg := by grind
    have hR : (24 * (Rsq * Rsq * Rsq) - pos) + neg + (pos - neg) = 24 * (Rsq * Rsq * Rsq) := by grind
    rwa [hL, hR] at hadd

/-- WAVE-3 THEOREM (a5): W_imag Cayley-Menger Finite Upper Bound vs Exponential Lower Bound Contradiction.
    If along imaginary time y >= 0 all 6 squared distances stay in [0, Rsq], while
    -CM_4(s(y)) >= c0 * E(y) for a positive constant c0 > 0 and unbounded growth factor E(y)
    (e.g. cosh^6(kappa y)) exceeding 20 * Rsq^3 / c0 at some y_star, then False! -/
theorem w_imag_cayley_menger_contradiction
    (s12 s13 s14 s23 s24 s34 E : R → R) (Rsq c0 : R)
    (hc0 : (0 : R) < c0)
    (hbounded : ∀ y,
      (0 ≤ s12 y ∧ s12 y ≤ Rsq) ∧ (0 ≤ s13 y ∧ s13 y ≤ Rsq) ∧
      (0 ≤ s14 y ∧ s14 y ≤ Rsq) ∧ (0 ≤ s23 y ∧ s23 y ≤ Rsq) ∧
      (0 ≤ s24 y ∧ s24 y ≤ Rsq) ∧ (0 ≤ s34 y ∧ s34 y ≤ Rsq))
    (hexp_lower : ∀ y, c0 * E y ≤ -(cayleyMenger4 (s12 y) (s13 y) (s14 y) (s23 y) (s24 y) (s34 y)))
    (hexceed : ∃ ystar, 20 * (Rsq * Rsq * Rsq) / c0 < E ystar) :
    False := by
  rcases hexceed with ⟨ys, hys⟩
  rcases hbounded ys with ⟨⟨a1, a2⟩, ⟨b1, b2⟩, ⟨c1, c2⟩, ⟨d1, d2⟩, ⟨e1, e2⟩, ⟨f1, f2⟩⟩
  have hcm := (cayleyMenger4_finite_bounds a1 a2 b1 b2 c1 c2 d1 d2 e1 e2 f1 f2).1
  have hneg_upper : -(cayleyMenger4 (s12 ys) (s13 ys) (s14 ys) (s23 ys) (s24 ys) (s34 ys)) ≤
      20 * (Rsq * Rsq * Rsq) := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff
      (20 * (Rsq * Rsq * Rsq) - cayleyMenger4 (s12 ys) (s13 ys) (s14 ys) (s23 ys) (s24 ys) (s34 ys))).mp hcm
    have hL : ∀ B x : R, -B + (B - x) = -x := fun B x => by grind
    have hR : ∀ B x : R, x + (B - x) = B := fun B x => by grind
    rwa [hL, hR] at this
  have hmul := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_left hys hc0
  have hc0_ne : c0 ≠ 0 := pos_ne_zero hc0
  have hsimp : c0 * (20 * (Rsq * Rsq * Rsq) / c0) = 20 * (Rsq * Rsq * Rsq) := by grind
  rw [hsimp] at hmul
  have hchain := Std.IsPreorder.le_trans (c0 * E ys) _ (20 * (Rsq * Rsq * Rsq)) (hexp_lower ys) hneg_upper
  exact lt_irrefl_R (lt_of_le_of_lt_R hchain hmul)

end OrderedFieldHelpers

-- ============================================================================
-- 4. WAVE-3 SUITE (b): Antipodal Parallelogram OB-4 & Rigid Tumbling Impossibility
-- ============================================================================

def IsAntipodalMasses {R : Type} (m : Masses4 R) (ma mb : R) : Prop :=
  m.m1 = ma ∧ m.m2 = ma ∧ m.m3 = mb ∧ m.m4 = mb

def IsAntipodalConfig {R : Type} [Neg R] (q : Config4 R) : Prop :=
  q.q2 = Vec3.neg q.q1 ∧ q.q4 = Vec3.neg q.q3

/-- WAVE-3 THEOREM (b1): Antipodal parallelogram has zero COM, zero signed volume det(X) = 0,
    and exact scalar moment of inertia I = 2 (m_a ||q_1||^2 + m_b ||q_3||^2). -/
theorem antipodal_parallelogram_reduction {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q : Config4 R) (ma mb : R)
    (hm : IsAntipodalMasses m ma mb) (hq : IsAntipodalConfig q) :
    comVec m q = Vec3.zero ∧
    (edgeMatrix q).det = 0 ∧
    momentOfInertia m q = 2 * (ma * q.q1.normSq + mb * q.q3.normSq) := by
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  rcases hq with ⟨hq2, hq4⟩
  refine ⟨?_, ?_, ?_⟩
  · dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero]
    rw [hm1, hm2, hm3, hm4, hq2, hq4]
    dsimp [Vec3.neg]
    congr 1 <;> grind
  · dsimp [edgeMatrix, Mat3.ofCols, Mat3.det, Vec3.sub]
    rw [hq2, hq4]
    dsimp [Vec3.neg]
    grind
  · dsimp [momentOfInertia]
    rw [hm1, hm2, hm3, hm4, hq2, hq4]
    dsimp [Vec3.normSq, Vec3.dot, Vec3.neg]
    grind

/-- WAVE-3 THEOREM (b2): Newtonian 4-body acceleration preserves antipodal symmetry
    whenever r_{13} = r_{24} and r_{14} = r_{23}. -/
theorem antipodal_accel_preserves_symmetry {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) (ma mb : R)
    (hm : IsAntipodalMasses m ma mb) (hq : IsAntipodalConfig q)
    (hr13 : r.r13 = r.r24) (hr14 : r.r14 = r.r23) :
    IsAntipodalConfig (newtonAccel m q r) := by
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  rcases hq with ⟨hq2, hq4⟩
  dsimp [IsAntipodalConfig, newtonAccel, pairAccel, Vec3.add, Vec3.sub, Vec3.smul, Vec3.neg]
  rw [hm1, hm2, hm3, hm4, hq2, hq4, hr13, hr14]
  dsimp [Vec3.neg]
  constructor <;> (congr 1 <;> grind)

/-- WAVE-3 THEOREM (b3): Exact Dziobek-Wintner Axial Virial Identity over ANY field:
    sum_{i=1}^4 m_i <Omega, q_i> <Omega, a_i> = -sum_{i<j} (m_i m_j / r_{ij}^3) <Omega, q_i - q_j>^2. -/
theorem dziobek_wintner_axial_virial_identity {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) (Ω : Vec3 R) :
    let a := newtonAccel m q r
    m.m1 * Vec3.dot Ω q.q1 * Vec3.dot Ω a.q1 +
    m.m2 * Vec3.dot Ω q.q2 * Vec3.dot Ω a.q2 +
    m.m3 * Vec3.dot Ω q.q3 * Vec3.dot Ω a.q3 +
    m.m4 * Vec3.dot Ω q.q4 * Vec3.dot Ω a.q4 =
    -(m.m1 * m.m2 / (r.r12 * r.r12 * r.r12) * (Vec3.dot Ω (Vec3.sub q.q1 q.q2) * Vec3.dot Ω (Vec3.sub q.q1 q.q2)) +
      m.m1 * m.m3 / (r.r13 * r.r13 * r.r13) * (Vec3.dot Ω (Vec3.sub q.q1 q.q3) * Vec3.dot Ω (Vec3.sub q.q1 q.q3)) +
      m.m1 * m.m4 / (r.r14 * r.r14 * r.r14) * (Vec3.dot Ω (Vec3.sub q.q1 q.q4) * Vec3.dot Ω (Vec3.sub q.q1 q.q4)) +
      m.m2 * m.m3 / (r.r23 * r.r23 * r.r23) * (Vec3.dot Ω (Vec3.sub q.q2 q.q3) * Vec3.dot Ω (Vec3.sub q.q2 q.q3)) +
      m.m2 * m.m4 / (r.r24 * r.r24 * r.r24) * (Vec3.dot Ω (Vec3.sub q.q2 q.q4) * Vec3.dot Ω (Vec3.sub q.q2 q.q4)) +
      m.m3 * m.m4 / (r.r34 * r.r34 * r.r34) * (Vec3.dot Ω (Vec3.sub q.q3 q.q4) * Vec3.dot Ω (Vec3.sub q.q3 q.q4))) := by
  have hlin : ∀ (c : R) (u w : Vec3 R),
      Vec3.dot Ω (Vec3.smul c (Vec3.sub w u)) = c * (Vec3.dot Ω w - Vec3.dot Ω u) := by
    intro c u w; dsimp [Vec3.dot, Vec3.smul, Vec3.sub]; grind
  have hadd : ∀ (u w : Vec3 R), Vec3.dot Ω (Vec3.add u w) = Vec3.dot Ω u + Vec3.dot Ω w := by
    intro u w; dsimp [Vec3.dot, Vec3.add]; grind
  have hsub : ∀ (u w : Vec3 R), Vec3.dot Ω (Vec3.sub u w) = Vec3.dot Ω u - Vec3.dot Ω w := by
    intro u w; dsimp [Vec3.dot, Vec3.sub]; grind
  dsimp only [newtonAccel, pairAccel]
  rw [hadd, hadd, hadd, hadd, hadd, hadd, hadd, hadd,
      hlin, hlin, hlin, hlin, hlin, hlin, hlin, hlin, hlin, hlin, hlin, hlin,
      hsub, hsub, hsub, hsub, hsub, hsub]
  generalize Vec3.dot Ω q.q1 = z1
  generalize Vec3.dot Ω q.q2 = z2
  generalize Vec3.dot Ω q.q3 = z3
  generalize Vec3.dot Ω q.q4 = z4
  generalize r.r12 * r.r12 * r.r12 = c12
  generalize r.r13 * r.r13 * r.r13 = c13
  generalize r.r14 * r.r14 * r.r14 = c14
  generalize r.r23 * r.r23 * r.r23 = c23
  generalize r.r24 * r.r24 * r.r24 = c24
  generalize r.r34 * r.r34 * r.r34 = c34
  grind

section RigidTumbling

variable {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
  [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]

/-- WAVE-3 THEOREM (b4): Steady Rigid Rotation Impossibility of Non-Planar / Tumbling Motion.
    For ANY centered 4-body configuration with positive masses m_i > 0 and r_ij > 0,
    if a_i = Omega x (Omega x q_i) for i = 1..4, then <Omega, q_i> = 0 for ALL i = 1..4! -/
theorem steady_rigid_rotation_forces_planar
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) (Ω : Vec3 R)
    (hm : m.AllPositive) (hr : r.AllPositive)
    (hcom : comVec m q = Vec3.zero)
    (hrot1 : (newtonAccel m q r).q1 = Vec3.cross Ω (Vec3.cross Ω q.q1))
    (hrot2 : (newtonAccel m q r).q2 = Vec3.cross Ω (Vec3.cross Ω q.q2))
    (hrot3 : (newtonAccel m q r).q3 = Vec3.cross Ω (Vec3.cross Ω q.q3))
    (hrot4 : (newtonAccel m q r).q4 = Vec3.cross Ω (Vec3.cross Ω q.q4)) :
    Vec3.dot Ω q.q1 = 0 ∧ Vec3.dot Ω q.q2 = 0 ∧
    Vec3.dot Ω q.q3 = 0 ∧ Vec3.dot Ω q.q4 = 0 := by
  have horth : ∀ (u : Vec3 R), Vec3.dot Ω (Vec3.cross Ω u) = 0 := by
    intro u; dsimp [Vec3.dot, Vec3.cross]; grind
  have hid := dziobek_wintner_axial_virial_identity m q r Ω
  dsimp only at hid
  rw [hrot1, hrot2, hrot3, hrot4, horth, horth, horth, horth] at hid
  have hsum_zero :
      m.m1 * m.m2 / (r.r12 * r.r12 * r.r12) * (Vec3.dot Ω (Vec3.sub q.q1 q.q2) * Vec3.dot Ω (Vec3.sub q.q1 q.q2)) +
      m.m1 * m.m3 / (r.r13 * r.r13 * r.r13) * (Vec3.dot Ω (Vec3.sub q.q1 q.q3) * Vec3.dot Ω (Vec3.sub q.q1 q.q3)) +
      m.m1 * m.m4 / (r.r14 * r.r14 * r.r14) * (Vec3.dot Ω (Vec3.sub q.q1 q.q4) * Vec3.dot Ω (Vec3.sub q.q1 q.q4)) +
      m.m2 * m.m3 / (r.r23 * r.r23 * r.r23) * (Vec3.dot Ω (Vec3.sub q.q2 q.q3) * Vec3.dot Ω (Vec3.sub q.q2 q.q3)) +
      m.m2 * m.m4 / (r.r24 * r.r24 * r.r24) * (Vec3.dot Ω (Vec3.sub q.q2 q.q4) * Vec3.dot Ω (Vec3.sub q.q2 q.q4)) +
      m.m3 * m.m4 / (r.r34 * r.r34 * r.r34) * (Vec3.dot Ω (Vec3.sub q.q3 q.q4) * Vec3.dot Ω (Vec3.sub q.q3 q.q4)) = 0 := by
    grind
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  rcases hr with ⟨hr12, hr13, hr14, hr23, hr24, hr34⟩
  have tnn : ∀ {mi mj rij d : R}, (0 : R) < mi → (0 : R) < mj → (0 : R) < rij →
      (0 : R) ≤ mi * mj / (rij * rij * rij) * (d * d) := by
    intro mi mj rij d hmi hmj hrij
    exact mul_nonneg_R (le_of_lt_R (div_pos_R (mul_pos_R hmi hmj) (mul_pos_R (mul_pos_R hrij hrij) hrij))) (sq_nonneg_R d)
  have t12 := tnn (d := Vec3.dot Ω (Vec3.sub q.q1 q.q2)) hm1 hm2 hr12
  have t13 := tnn (d := Vec3.dot Ω (Vec3.sub q.q1 q.q3)) hm1 hm3 hr13
  have t14 := tnn (d := Vec3.dot Ω (Vec3.sub q.q1 q.q4)) hm1 hm4 hr14
  have t23 := tnn (d := Vec3.dot Ω (Vec3.sub q.q2 q.q3)) hm2 hm3 hr23
  have t24 := tnn (d := Vec3.dot Ω (Vec3.sub q.q2 q.q4)) hm2 hm4 hr24
  have t34 := tnn (d := Vec3.dot Ω (Vec3.sub q.q3 q.q4)) hm3 hm4 hr34
  have s1 := add_nonneg_R t12 t13
  have s2 := add_nonneg_R s1 t14
  have s3 := add_nonneg_R s2 t23
  have s4 := add_nonneg_R s3 t24
  have ⟨hs4, h34z⟩ := (add_nonneg_eq_zero_iff s4 t34).mp hsum_zero
  have ⟨hs3, h24z⟩ := (add_nonneg_eq_zero_iff s3 t24).mp hs4
  have ⟨hs2, h23z⟩ := (add_nonneg_eq_zero_iff s2 t23).mp hs3
  have ⟨hs1, h14z⟩ := (add_nonneg_eq_zero_iff s1 t14).mp hs2
  have ⟨h12z, h13z⟩ := (add_nonneg_eq_zero_iff t12 t13).mp hs1
  have c12_ne := pos_ne_zero (div_pos_R (mul_pos_R hm1 hm2) (mul_pos_R (mul_pos_R hr12 hr12) hr12))
  have c13_ne := pos_ne_zero (div_pos_R (mul_pos_R hm1 hm3) (mul_pos_R (mul_pos_R hr13 hr13) hr13))
  have c14_ne := pos_ne_zero (div_pos_R (mul_pos_R hm1 hm4) (mul_pos_R (mul_pos_R hr14 hr14) hr14))
  have d12 : Vec3.dot Ω q.q1 = Vec3.dot Ω q.q2 := by
    have hs : Vec3.dot Ω (Vec3.sub q.q1 q.q2) = Vec3.dot Ω q.q1 - Vec3.dot Ω q.q2 := by
      dsimp [Vec3.dot, Vec3.sub]; grind
    rw [hs] at h12z; grind
  have d13 : Vec3.dot Ω q.q1 = Vec3.dot Ω q.q3 := by
    have hs : Vec3.dot Ω (Vec3.sub q.q1 q.q3) = Vec3.dot Ω q.q1 - Vec3.dot Ω q.q3 := by
      dsimp [Vec3.dot, Vec3.sub]; grind
    rw [hs] at h13z; grind
  have d14 : Vec3.dot Ω q.q1 = Vec3.dot Ω q.q4 := by
    have hs : Vec3.dot Ω (Vec3.sub q.q1 q.q4) = Vec3.dot Ω q.q1 - Vec3.dot Ω q.q4 := by
      dsimp [Vec3.dot, Vec3.sub]; grind
    rw [hs] at h14z; grind
  have hM_ne : m.totalMass ≠ 0 := pos_ne_zero (add_pos_R (add_pos_R (add_pos_R hm1 hm2) hm3) hm4)
  have hdot_com : m.m1 * Vec3.dot Ω q.q1 + m.m2 * Vec3.dot Ω q.q2 +
                  m.m3 * Vec3.dot Ω q.q3 + m.m4 * Vec3.dot Ω q.q4 = 0 := by
    have hc := congrArg (Vec3.dot Ω) hcom
    clear horth hid hsum_zero tnn t12 t13 t14 t23 t24 t34 s1 s2 s3 s4 hs1 hs2 hs3 hs4 h12z h13z h14z h23z h24z h34z c12_ne c13_ne c14_ne hrot1 hrot2 hrot3 hrot4 hcom d12 d13 d14 hM_ne
    dsimp [comVec, Vec3.dot, Vec3.add, Vec3.smul, Vec3.zero] at hc ⊢
    grind
  dsimp [Masses4.totalMass] at hM_ne
  clear horth hid hsum_zero tnn t12 t13 t14 t23 t24 t34 s1 s2 s3 s4 hs1 hs2 hs3 hs4 h12z h13z h14z h23z h24z h34z c12_ne c13_ne c14_ne hrot1 hrot2 hrot3 hrot4 hcom
  have hq1 : Vec3.dot Ω q.q1 = 0 := by
    have hfac : (m.m1 + m.m2 + m.m3 + m.m4) * Vec3.dot Ω q.q1 = 0 := by grind
    exact field_eq_zero_of_mul_eq_zero (by rw [show Vec3.dot Ω q.q1 * (m.m1 + m.m2 + m.m3 + m.m4) = (m.m1 + m.m2 + m.m3 + m.m4) * Vec3.dot Ω q.q1 by grind]; exact hfac) hM_ne
  exact ⟨hq1, by rw [← d12, hq1], by rw [← d13, hq1], by rw [← d14, hq1]⟩

/-- WAVE-3 THEOREM (b5): Unsteady Planar Rigid-Body Tumbling Impossibility.
    If a non-collinear planar rigid body (I1 > 0, I2 > 0) obeys Euler's equations
      wd1 = -w2*w3, wd2 = w3*w1, wd3 = ((I1 - I2) / (I1 + I2)) * w1 * w2
    and constant body-frame Newtonian acceleration matrix
      d/dt(w2^2 + w3^2) = 0  and  d/dt(w1 * w2) = 0,
    then EITHER (w1 = 0 ∧ w2 = 0) [pure planar rotation, zero tumbling]
    OR (w3 = 0 ∧ wd1 = 0 ∧ wd2 = 0 ∧ wd3 = 0) [steady end-over-end rotation,
    ruled out by Theorem (b4) whenever Omega != 0 and non-collinear!]. -/
theorem unsteady_planar_rigid_tumbling_dichotomy
    (I1 I2 w1 w2 w3 wd1 wd2 wd3 : R)
    (hI1 : (0 : R) < I1) (hI2 : (0 : R) < I2)
    (hE1 : wd1 = -(w2 * w3))
    (hE2 : wd2 = w3 * w1)
    (hE3 : wd3 = ((I1 - I2) / (I1 + I2)) * w1 * w2)
    (hconst_diag : 2 * w2 * wd2 + 2 * w3 * wd3 = 0)
    (hconst_off : wd1 * w2 + w1 * wd2 = 0)
    (hconst_w3_if_zero : w3 = 0 → wd3 = 0) :
    (w1 = 0 ∧ w2 = 0) ∨ (w3 = 0 ∧ wd1 = 0 ∧ wd2 = 0 ∧ wd3 = 0) := by
  have hI12_ne : I1 + I2 ≠ 0 := pos_ne_zero (add_pos_R hI1 hI2)
  have hI1_ne : I1 ≠ 0 := pos_ne_zero hI1
  have h4_ne : (4 : R) ≠ 0 := by
    have h2p : (0 : R) < 2 := two_pos_R
    have h4p := add_pos_R h2p h2p
    have h22 : (2 : R) + 2 = 4 := by grind
    rw [h22] at h4p; exact pos_ne_zero h4p
  have hw123 : w1 * w2 * w3 = 0 := by
    rw [hE2, hE3] at hconst_diag
    have hfact : 2 * w2 * (w3 * w1) + 2 * w3 * (((I1 - I2) / (I1 + I2)) * w1 * w2) =
        (4 * I1 / (I1 + I2)) * (w1 * w2 * w3) := by grind
    rw [hfact] at hconst_diag
    grind
  by_cases hw3 : w3 = 0
  · right
    refine ⟨hw3, ?_, ?_, hconst_w3_if_zero hw3⟩
    · rw [hE1, hw3]; grind
    · rw [hE2, hw3]; grind
  · left
    rw [hE1, hE2] at hconst_off
    have hsq : w1 * w1 = w2 * w2 := by grind
    have hw12 : w1 * w2 = 0 := by grind
    grind

end RigidTumbling

-- ============================================================================
-- 5. WAVE-3 SUITE (c): K_{1,3} Kowalevskaya Characteristic Polynomial & Jordan Nilpotency
-- ============================================================================

/-- Exact 3x3 K_{1,3} Kowalevskaya matrix K(w1, w2, w3) where w_k = m_k / a_k and w1 + w2 + w3 = 0. -/
def k13KowMat {R : Type} [Add R] [Mul R] [Div R] [OfNat R 0] [OfNat R 1] [OfNat R 6] [OfNat R 25]
    (w1 w2 w3 : R) : Mat3 R :=
  Mat3.smul ((6 : R) / 25)
    ⟨0, 1 + w2 / w1, 1 + w3 / w1,
     1 + w1 / w2, 0, 1 + w3 / w2,
     1 + w1 / w3, 1 + w2 / w3, 0⟩

/-- WAVE-3 THEOREM (c1): Exact K_{1,3} Universal Characteristic Polynomial:
    det(mu I_3 - K) = (mu - 6/25)^2 * (mu + 12/25)  for ALL nonzero w1, w2, w3 with w1 + w2 + w3 = 0! -/
theorem k13_kowalevskaya_charpoly {R : Type} [Lean.Grind.Field R]
    (h5ne : (5 : R) ≠ 0)
    (w1 w2 w3 μ : R) (hw1 : w1 ≠ 0) (hw2 : w2 ≠ 0) (hw3 : w3 ≠ 0)
    (hsum : w1 + w2 + w3 = 0) :
    Mat3.det (Mat3.sub (Mat3.smul μ Mat3.id) (k13KowMat w1 w2 w3)) =
      (μ - 6 / 25) * (μ - 6 / 25) * (μ + 12 / 25) := by
  have h25ne : (25 : R) ≠ 0 := by
    rw [show (25 : R) = 5 * 5 by grind]
    exact field_mul_ne_zero h5ne h5ne
  dsimp [k13KowMat, Mat3.det, Mat3.sub, Mat3.smul, Mat3.id]
  grind

/-- WAVE-3 THEOREM (c2): Exact K_{1,3} Jordan Chain, Jordan Nilpotency, Cayley-Hamilton,
    and Non-Diagonalizability (Rank 2) whenever w1^2 + w1*w2 + w2^2 != 0! -/
theorem k13_jordan_chain_and_nilpotency {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0) (h3ne : (3 : R) ≠ 0) (h5ne : (5 : R) ≠ 0)
    (w1 w2 w3 : R) (hw1 : w1 ≠ 0) (hw2 : w2 ≠ 0) (hw3 : w3 ≠ 0)
    (hsum : w1 + w2 + w3 = 0) :
    let K := k13KowMat w1 w2 w3
    let A := Mat3.sub K (Mat3.smul ((6 : R) / 25) Mat3.id)
    let v1 : Vec3 R := ⟨1, 1, 1⟩
    let v2 : Vec3 R := ⟨1 / w1, 1 / w2, 1 / w3⟩
    let c : R := (6 / 25) * (1 / w1 + 1 / w2 + 1 / w3)
    Mat3.mulVec A v1 = Vec3.zero ∧
    Mat3.mulVec A v2 = Vec3.smul c v1 ∧
    Mat3.mulVec (Mat3.mul A A) v2 = Vec3.zero ∧
    Mat3.mul (Mat3.mul A A) (Mat3.add K (Mat3.smul ((12 : R) / 25) Mat3.id)) = Mat3.zero ∧
    (w1 * w1 + w1 * w2 + w2 * w2 ≠ 0 → Mat3.mulVec A v2 ≠ Vec3.zero) := by
  have h25ne : (25 : R) ≠ 0 := by
    rw [show (25 : R) = 5 * 5 by grind]
    exact field_mul_ne_zero h5ne h5ne
  have h6ne : (6 : R) ≠ 0 := by
    rw [show (6 : R) = 2 * 3 by grind]
    exact field_mul_ne_zero h2ne h3ne
  dsimp only
  have hv1 : Mat3.mulVec (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id)) ⟨1, 1, 1⟩ = Vec3.zero := by
    dsimp [k13KowMat, Mat3.mulVec, Mat3.sub, Mat3.smul, Mat3.id, Vec3.zero]
    congr 1 <;> grind
  have hv2 : Mat3.mulVec (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id)) ⟨1 / w1, 1 / w2, 1 / w3⟩ =
      Vec3.smul ((6 / 25) * (1 / w1 + 1 / w2 + 1 / w3)) ⟨1, 1, 1⟩ := by
    dsimp [k13KowMat, Mat3.mulVec, Mat3.sub, Mat3.smul, Mat3.id, Vec3.smul]
    congr 1 <;> grind
  have hA2v2 : Mat3.mulVec
      (Mat3.mul (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id))
                (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id)))
      ⟨1 / w1, 1 / w2, 1 / w3⟩ = Vec3.zero := by
    have hassoc : ∀ (M : Mat3 R) (u : Vec3 R),
        Mat3.mulVec (Mat3.mul M M) u = Mat3.mulVec M (Mat3.mulVec M u) := by
      intro M u; cases M; cases u; dsimp [Mat3.mul, Mat3.mulVec]; congr 1 <;> grind
    have hsmul : ∀ (M : Mat3 R) (s : R) (u : Vec3 R),
        Mat3.mulVec M (Vec3.smul s u) = Vec3.smul s (Mat3.mulVec M u) := by
      intro M s u; cases M; cases u; dsimp [Mat3.mulVec, Vec3.smul]; congr 1 <;> grind
    rw [hassoc, hv2, hsmul, hv1]
    dsimp [Vec3.smul, Vec3.zero]; congr 1 <;> grind
  have hCH : Mat3.mul
      (Mat3.mul (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id))
                (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id)))
      (Mat3.add (k13KowMat w1 w2 w3) (Mat3.smul (12 / 25) Mat3.id)) = Mat3.zero := by
    dsimp [k13KowMat, Mat3.mul, Mat3.add, Mat3.sub, Mat3.smul, Mat3.id, Mat3.zero]
    congr 1 <;> grind
  have hnd : w1 * w1 + w1 * w2 + w2 * w2 ≠ 0 →
      Mat3.mulVec (Mat3.sub (k13KowMat w1 w2 w3) (Mat3.smul (6 / 25) Mat3.id)) ⟨1 / w1, 1 / w2, 1 / w3⟩ ≠ Vec3.zero := by
    intro hcr heq
    rw [hv2] at heq
    have hx := congrArg Vec3.x heq
    dsimp [Vec3.smul, Vec3.zero] at hx
    -- Note 1/w1 + 1/w2 + 1/w3 = -(w1^2 + w1*w2 + w2^2) / (w1 * w2 * w3)
    have hrec : 1 / w1 + 1 / w2 + 1 / w3 = -(w1 * w1 + w1 * w2 + w2 * w2) / (w1 * w2 * w3) := by grind
    rw [hrec] at hx
    grind
  exact ⟨hv1, hv2, hA2v2, hCH, hnd⟩

-- ============================================================================
-- 6. WAVE-3 SUITE (d): C_4 Positivity Factor G(a, b) > 0, jden > 0, & Charpoly
-- ============================================================================

/-- Seat-4 / C_4 universal positivity polynomial:
    G(a, b) = (a^17 + 1)(b^17 + 1) - (a^15 + a^2)(b^15 + b^2)
              - 3(a^12 + a^5)(b^12 + b^5) + 3(a^10 + a^7)(b^10 + b^7). -/
def c4PositivityPoly {R : Type} [Add R] [Sub R] [Mul R] [HPow R Nat R] [OfNat R 1] [OfNat R 3]
    (a b : R) : R :=
  (a ^ 17 + 1) * (b ^ 17 + 1) -
  (a ^ 15 + a ^ 2) * (b ^ 15 + b ^ 2) -
  3 * (a ^ 12 + a ^ 5) * (b ^ 12 + b ^ 5) +
  3 * (a ^ 10 + a ^ 7) * (b ^ 10 + b ^ 7)

/-- WAVE-3 THEOREM (d1): Exact 1-Line Polynomial Factorization of G(a, b) over ANY Commutative Ring!
    G(a, b) = ((a*b)^2 - 1) * ((a*b)^5 - 1)^3 + (a^2 - b^2) * (a^5 - b^5)^3. -/
theorem c4PositivityPoly_exact_factorization {R : Type} [Lean.Grind.CommRing R] (a b : R) :
    c4PositivityPoly a b =
      ((a * b) ^ 2 - 1) * ((a * b) ^ 5 - 1) ^ 3 + (a ^ 2 - b ^ 2) * (a ^ 5 - b ^ 5) ^ 3 := by
  dsimp [c4PositivityPoly]
  grind

/-- Helper factorization over ANY commutative ring:
    (x^2 - y^2)(x^5 - y^5)^3 = ((x - y)^2)^2 * (x + y) * (x^4 + x^3 y + x^2 y^2 + x y^3 + y^4)^3. -/
private theorem diff_sq_mul_diff_fifth_cube_factor {R : Type} [Lean.Grind.CommRing R] (x y : R) :
    (x ^ 2 - y ^ 2) * (x ^ 5 - y ^ 5) ^ 3 =
      ((x - y) * (x - y)) * ((x - y) * (x - y)) * (x + y) *
        (x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4) ^ 3 := by
  grind

section C4Positivity

variable {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
  [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]

private theorem poly5_sum_pos {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) :
    (0 : R) < x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4 := by
  have hx2 : (0 : R) < x * x := mul_pos_R hx hx
  have hx3 : (0 : R) < x * x * x := mul_pos_R hx2 hx
  have hx4 : (0 : R) < x * x * x * x := mul_pos_R hx3 hx
  have hy2 : (0 : R) < y * y := mul_pos_R hy hy
  have hy3 : (0 : R) < y * y * y := mul_pos_R hy2 hy
  have hy4 : (0 : R) < y * y * y * y := mul_pos_R hy3 hy
  have h1 : x ^ 4 = x * x * x * x := by grind
  have h2 : x ^ 3 * y = x * x * x * y := by grind
  have h3 : x ^ 2 * y ^ 2 = (x * x) * (y * y) := by grind
  have h4 : x * y ^ 3 = x * (y * y * y) := by grind
  have h5 : y ^ 4 = y * y * y * y := by grind
  rw [h1, h2, h3, h4, h5]
  exact add_pos_R (add_pos_R (add_pos_R (add_pos_R hx4 (mul_pos_R hx3 hy))
    (mul_pos_R hx2 hy2)) (mul_pos_R hx hy3)) hy4

private theorem diff_sq_mul_diff_fifth_cube_nonneg_and_zero_iff {x y : R}
    (hx : (0 : R) < x) (hy : (0 : R) < y) :
    (0 : R) ≤ (x ^ 2 - y ^ 2) * (x ^ 5 - y ^ 5) ^ 3 ∧
    ((x ^ 2 - y ^ 2) * (x ^ 5 - y ^ 5) ^ 3 = 0 ↔ x = y) := by
  rw [diff_sq_mul_diff_fifth_cube_factor]
  have hxy_pos : (0 : R) < x + y := add_pos_R hx hy
  have hp5_pos : (0 : R) < x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4 := poly5_sum_pos hx hy
  have hp5_cube_pos : (0 : R) < (x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4) ^ 3 := by
    have h3 : ∀ z : R, z ^ 3 = z * z * z := fun z => by grind
    rw [h3]; exact mul_pos_R (mul_pos_R hp5_pos hp5_pos) hp5_pos
  have hsq : (0 : R) ≤ (x - y) * (x - y) := sq_nonneg_R (x - y)
  have h4th : (0 : R) ≤ ((x - y) * (x - y)) * ((x - y) * (x - y)) := mul_nonneg_R hsq hsq
  have hpos_fac : (0 : R) < (x + y) * (x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4) ^ 3 :=
    mul_pos_R hxy_pos hp5_cube_pos
  have hnn : (0 : R) ≤ ((x - y) * (x - y)) * ((x - y) * (x - y)) * (x + y) *
      (x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4) ^ 3 :=
    mul_nonneg_R (mul_nonneg_R h4th (le_of_lt_R hxy_pos)) (le_of_lt_R hp5_cube_pos)
  refine ⟨hnn, ?_⟩
  have hxy_ne : x + y ≠ 0 := pos_ne_zero hxy_pos
  have hp5_ne : (x ^ 4 + x ^ 3 * y + x ^ 2 * y ^ 2 + x * y ^ 3 + y ^ 4) ^ 3 ≠ 0 := pos_ne_zero hp5_cube_pos
  constructor
  · intro h0
    have h1 := field_eq_zero_of_mul_eq_zero h0 hp5_ne
    have h2 := field_eq_zero_of_mul_eq_zero h1 hxy_ne
    have hsq0 : (x - y) * (x - y) = 0 := by
      by_cases hs : (x - y) * (x - y) = 0
      · exact hs
      · exfalso; exact field_mul_ne_zero hs hs h2
    have hxy0 : x - y = 0 := by
      by_cases hd : x - y = 0
      · exact hd
      · exfalso; exact field_mul_ne_zero hd hd hsq0
    grind
  · intro heq; rw [heq]; grind

/-- WAVE-3 THEOREM (d2): Elementary Pure-Algebraic Positivity of C_4 Factor G(a, b)!
    For ALL a > 0, b > 0:
      (1) 0 <= G(a, b)
      (2) G(a, b) = 0  <->  (a = 1 ∧ b = 1)
      (3) Hence if (a, b) != (1, 1), then G(a, b) > 0 STRICTLY! -/
theorem c4PositivityPoly_pos_iff {a b : R} (ha : (0 : R) < a) (hb : (0 : R) < b) :
    (0 : R) ≤ c4PositivityPoly a b ∧
    (c4PositivityPoly a b = 0 ↔ a = 1 ∧ b = 1) ∧
    (¬(a = 1 ∧ b = 1) → (0 : R) < c4PositivityPoly a b) := by
  rw [c4PositivityPoly_exact_factorization]
  have h1pos : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have hab_pos : (0 : R) < a * b := mul_pos_R ha hb
  have t1 := diff_sq_mul_diff_fifth_cube_nonneg_and_zero_iff hab_pos h1pos
  have t2 := diff_sq_mul_diff_fifth_cube_nonneg_and_zero_iff ha hb
  have h1pow2 : (1 : R) ^ 2 = 1 := by grind
  have h1pow5 : (1 : R) ^ 5 = 1 := by grind
  rw [h1pow2, h1pow5] at t1
  have hnn : (0 : R) ≤ ((a * b) ^ 2 - 1) * ((a * b) ^ 5 - 1) ^ 3 + (a ^ 2 - b ^ 2) * (a ^ 5 - b ^ 5) ^ 3 :=
    add_nonneg_R t1.1 t2.1
  have hzero_iff : ((a * b) ^ 2 - 1) * ((a * b) ^ 5 - 1) ^ 3 + (a ^ 2 - b ^ 2) * (a ^ 5 - b ^ 5) ^ 3 = 0 ↔
      a = 1 ∧ b = 1 := by
    rw [add_nonneg_eq_zero_iff t1.1 t2.1, t1.2, t2.2]
    constructor
    · rintro ⟨hab1, hab_eq⟩
      rw [hab_eq] at hab1
      have hb_ne_neg1 : b + 1 ≠ 0 := pos_ne_zero (add_pos_R hb h1pos)
      have hb1 : b = 1 := by
        have hfac : (b - 1) * (b + 1) = 0 := by grind
        grind
      exact ⟨by rw [hab_eq, hb1], hb1⟩
    · rintro ⟨ha1, hb1⟩; rw [ha1, hb1]; exact ⟨by grind, rfl⟩
  refine ⟨hnn, hzero_iff, ?_⟩
  intro hne
  apply (RealCalculus.lt_iff_le_not_le 0 _).mpr
  refine ⟨hnn, ?_⟩
  intro hle
  have heq0 := Std.IsPartialOrder.le_antisymm _ 0 hle hnn
  exact hne (hzero_iff.mp heq0)

/-- WAVE-3 THEOREM (d3): C_4 Jordan denominator jden = (m0^5 + m2^5)(m1^5 + m3^5) > 0 for all positive masses! -/
theorem c4_jden_pos {m0 m1 m2 m3 : R}
    (h0 : (0 : R) < m0) (h1 : (0 : R) < m1) (h2 : (0 : R) < m2) (h3 : (0 : R) < m3) :
    (0 : R) < (m0 ^ 5 + m2 ^ 5) * (m1 ^ 5 + m3 ^ 5) := by
  have pow5_pos : ∀ {x : R}, (0 : R) < x → (0 : R) < x ^ 5 := by
    intro x hx
    have h5 : x ^ 5 = x * x * x * x * x := by grind
    rw [h5]; exact mul_pos_R (mul_pos_R (mul_pos_R (mul_pos_R hx hx) hx) hx) hx
  exact mul_pos_R (add_pos_R (pow5_pos h0) (pow5_pos h2)) (add_pos_R (pow5_pos h1) (pow5_pos h3))

end C4Positivity

/-- WAVE-3 THEOREM (d4): Exact 4x4 C_4 Kowalevskaya Characteristic Polynomial:
    For the bipartite 4x4 C_4 matrix with p1 + p3 - 1 = t and p2 + p4 - 1 = 1/t (t != 0),
    its characteristic polynomial equals (mu - 6/25)^2 * (mu + 6/25)^2 identically! -/
theorem c4_kowalevskaya_charpoly {R : Type} [Lean.Grind.Field R]
    (h5ne : (5 : R) ≠ 0) (t p1 p2 μ : R) (ht : t ≠ 0) :
    let c : R := (6 : R) / 25
    let p3 : R := 1 + t - p1
    let p4 : R := 1 + 1 / t - p2
    -- Explicit 4x4 det(mu I_4 - c * [[0, p1, 0, 1-p1], [p2, 0, 1-p2, 0], [0, 1-p3, 0, p3], [1-p4, 0, p4, 0]])
    -- By bipartite block factorization det([[mu I, -c A], [-c B, mu I]]) = det(mu^2 I - c^2 A B):
    -- A = [[p1, 1-p1], [1-p3, p3]], B = [[p2, 1-p2], [1-p4, p4]]
    let ab11 := p1 * p2 + (1 - p1) * (1 - p4)
    let ab12 := p1 * (1 - p2) + (1 - p1) * p4
    let ab21 := (1 - p3) * p2 + p3 * (1 - p4)
    let ab22 := (1 - p3) * (1 - p2) + p3 * p4
    ((μ * μ - c * c * ab11) * (μ * μ - c * c * ab22) - (c * c * ab12) * (c * c * ab21) =
      (μ - 6 / 25) * (μ - 6 / 25) * (μ + 6 / 25) * (μ + 6 / 25)) := by
  have h25ne : (25 : R) ≠ 0 := by
    rw [show (25 : R) = 5 * 5 by grind]
    exact field_mul_ne_zero h5ne h5ne
  grind

-- ============================================================================
-- 7. Suite (e): Theorem W3-A — Equal-Mass V_4-Disphenoid Complete Kill
-- ============================================================================

def v4Config {R : Type} [Neg R] (x y z : R) : Config4 R where
  q1 := ⟨x, y, z⟩
  q2 := ⟨x, -y, -z⟩
  q3 := ⟨-x, y, -z⟩
  q4 := ⟨-x, -y, z⟩

def equalUnitMasses {R : Type} [OfNat R 1] : Masses4 R :=
  ⟨1, 1, 1, 1⟩

def totalAngMom {R : Type} [Add R] [Sub R] [Mul R]
    (m : Masses4 R) (q v : Config4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 (Vec3.cross q.q1 v.q1))
              (Vec3.smul m.m2 (Vec3.cross q.q2 v.q2)))
    (Vec3.add (Vec3.smul m.m3 (Vec3.cross q.q3 v.q3))
              (Vec3.smul m.m4 (Vec3.cross q.q4 v.q4)))

/-- WAVE-3 THEOREM (e1): Equal-Mass V_4-Disphenoid Exact Symmetries & Sturm Bound.
    For equal masses m = (1,1,1,1) on the Klein-four disphenoid orbit q_i = V_4 . (x,y,z),
    v_i = V_4 . (vx,vy,vz):
      (1) COM = 0 identically;
      (2) Total angular momentum L = 0 identically;
      (3) I = 4(x^2 + y^2 + z^2);
      (4) Mutual squared distances are 4(y^2+z^2), 4(x^2+z^2), 4(x^2+y^2) in pairs;
      (5) Newtonian acceleration preserves V_4 symmetry and gives
            a1.z = -(1/4) * z * (1 / dx^3 + 1 / dy^3);
      (6) Whenever z > 0 and 0 < dx <= 1, 0 < dy <= 1, a1.z <= -(1/2) * z
          (Sturm oscillation forces a finite-time crossing z(t0) = 0!). -/
theorem v4_disphenoid_symmetries_and_sturm_bound
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (x y z vx vy vz dx dy dz : R)
    (hdx_pos : (0 : R) < dx) (hdy_pos : (0 : R) < dy) (hdz_pos : (0 : R) < dz)
    (hdx_le : dx ≤ 1) (hdy_le : dy ≤ 1) (hz_pos : (0 : R) < z) :
    let m : Masses4 R := equalUnitMasses
    let q := v4Config x y z
    let v := v4Config vx vy vz
    let r : PairDistances4 R := ⟨2 * dx, 2 * dy, 2 * dz, 2 * dz, 2 * dy, 2 * dx⟩
    let a := newtonAccel m q r
    comVec m q = Vec3.zero ∧
    totalAngMom m q v = Vec3.zero ∧
    momentOfInertia m q = 4 * (x * x + y * y + z * z) ∧
    distSq q.q1 q.q2 = 4 * (y * y + z * z) ∧
    distSq q.q1 q.q3 = 4 * (x * x + z * z) ∧
    distSq q.q1 q.q4 = 4 * (x * x + y * y) ∧
    a.q1.z = -(1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)) ∧
    a.q1.z ≤ -(1 / 2) * z := by
  dsimp only
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  have hdxne : dx ≠ 0 := pos_ne_zero hdx_pos
  have hdyne : dy ≠ 0 := pos_ne_zero hdy_pos
  have hdzne : dz ≠ 0 := pos_ne_zero hdz_pos
  have hdx3_pos : (0 : R) < dx * dx * dx := mul_pos_R (mul_pos_R hdx_pos hdx_pos) hdx_pos
  have hdy3_pos : (0 : R) < dy * dy * dy := mul_pos_R (mul_pos_R hdy_pos hdy_pos) hdy_pos
  have hdx3_le : dx * dx * dx ≤ 1 := by
    have h2 : dx * dx ≤ 1 := by
      have s1 := mul_le_mul_nonneg_R (le_of_lt_R hdx_pos) hdx_le (le_of_lt_R hdx_pos) hdx_le
      have s2 : (1 : R) * 1 = 1 := by grind
      rwa [s2] at s1
    have s3 := mul_le_mul_nonneg_R (le_of_lt_R (mul_pos_R hdx_pos hdx_pos)) h2 (le_of_lt_R hdx_pos) hdx_le
    have s4 : (1 : R) * 1 = 1 := by grind
    rwa [s4] at s3
  have hdy3_le : dy * dy * dy ≤ 1 := by
    have h2 : dy * dy ≤ 1 := by
      have s1 := mul_le_mul_nonneg_R (le_of_lt_R hdy_pos) hdy_le (le_of_lt_R hdy_pos) hdy_le
      have s2 : (1 : R) * 1 = 1 := by grind
      rwa [s2] at s1
    have s3 := mul_le_mul_nonneg_R (le_of_lt_R (mul_pos_R hdy_pos hdy_pos)) h2 (le_of_lt_R hdy_pos) hdy_le
    have s4 : (1 : R) * 1 = 1 := by grind
    rwa [s4] at s3
  have hinv_dx3 : (1 : R) ≤ 1 / (dx * dx * dx) := by
    have hpos := inv_pos_R hdx3_pos
    have hm := mul_le_mul_nonneg_R (le_of_lt_R hpos) (Std.IsPreorder.le_refl _) (le_of_lt_R hdx3_pos) hdx3_le
    have hcancel : (dx * dx * dx)⁻¹ * (dx * dx * dx) = 1 := by
      have := Lean.Grind.Field.mul_inv_cancel (pos_ne_zero hdx3_pos)
      grind
    have hmul1 : (dx * dx * dx)⁻¹ * (1 : R) = 1 / (dx * dx * dx) := by
      rw [Lean.Grind.Field.div_eq_mul_inv]; grind
    rwa [hcancel, hmul1] at hm
  have hinv_dy3 : (1 : R) ≤ 1 / (dy * dy * dy) := by
    have hpos := inv_pos_R hdy3_pos
    have hm := mul_le_mul_nonneg_R (le_of_lt_R hpos) (Std.IsPreorder.le_refl _) (le_of_lt_R hdy3_pos) hdy3_le
    have hcancel : (dy * dy * dy)⁻¹ * (dy * dy * dy) = 1 := by
      have := Lean.Grind.Field.mul_inv_cancel (pos_ne_zero hdy3_pos)
      grind
    have hmul1 : (dy * dy * dy)⁻¹ * (1 : R) = 1 / (dy * dy * dy) := by
      rw [Lean.Grind.Field.div_eq_mul_inv]; grind
    rwa [hcancel, hmul1] at hm
  have hsum_ge2 : (2 : R) ≤ 1 / (dx * dx * dx) + 1 / (dy * dy * dy) := by
    have h := add_le_add_R hinv_dx3 hinv_dy3
    have h11 : (1 : R) + 1 = 2 := by grind
    rwa [h11] at h
  have haz : (newtonAccel equalUnitMasses (v4Config x y z)
      ⟨2 * dx, 2 * dy, 2 * dz, 2 * dz, 2 * dy, 2 * dx⟩).q1.z =
      -(1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)) := by
    dsimp [newtonAccel, pairAccel, equalUnitMasses, v4Config, Vec3.add, Vec3.smul, Vec3.sub]
    have h4ne : (4 : R) ≠ 0 := by
      rw [show (4 : R) = 2 * 2 by grind]; exact field_mul_ne_zero h2ne h2ne
    have h8ne : (8 : R) ≠ 0 := by
      rw [show (8 : R) = 4 * 2 by grind]; exact field_mul_ne_zero h4ne h2ne
    have hd1 : (2 * dx) * (2 * dx) * (2 * dx) = 8 * (dx * dx * dx) := by grind
    have hd2 : (2 * dy) * (2 * dy) * (2 * dy) = 8 * (dy * dy * dy) := by grind
    have hd3 : (2 * dz) * (2 * dz) * (2 * dz) = 8 * (dz * dz * dz) := by grind
    rw [hd1, hd2, hd3]
    have hdx3ne : dx * dx * dx ≠ 0 := pos_ne_zero hdx3_pos
    have hdy3ne : dy * dy * dy ≠ 0 := pos_ne_zero hdy3_pos
    have hdz3ne : dz * dz * dz ≠ 0 := pos_ne_zero (mul_pos_R (mul_pos_R hdz_pos hdz_pos) hdz_pos)
    grind
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, haz, ?_⟩
  · dsimp [comVec, equalUnitMasses, v4Config, Vec3.add, Vec3.smul, Vec3.zero]
    congr 1 <;> grind
  · dsimp [totalAngMom, equalUnitMasses, v4Config, Vec3.add, Vec3.smul, Vec3.cross, Vec3.zero]
    congr 1 <;> grind
  · dsimp [momentOfInertia, equalUnitMasses, v4Config, Vec3.normSq, Vec3.dot]; grind
  · dsimp [distSq, v4Config, Vec3.normSq, Vec3.dot, Vec3.sub]; grind
  · dsimp [distSq, v4Config, Vec3.normSq, Vec3.dot, Vec3.sub]; grind
  · dsimp [distSq, v4Config, Vec3.normSq, Vec3.dot, Vec3.sub]; grind
  · rw [haz]
    have h2p : (0 : R) < 2 := two_pos_R
    have h4pos : (0 : R) < 4 := by
      have h := add_pos_R h2p h2p
      have h22 : (2 : R) + 2 = 4 := by grind
      rwa [h22] at h
    have hc_pos : (0 : R) < (1 / 4) * z :=
      mul_pos_R (div_pos_R Lean.Grind.OrderedRing.zero_lt_one h4pos) hz_pos
    have hmul := mul_le_mul_nonneg_R (le_of_lt_R hc_pos) (Std.IsPreorder.le_refl _) (le_of_lt_R h2p) hsum_ge2
    -- (1/4)*z * 2 <= (1/4)*z * (1/dx^3 + 1/dy^3)
    have hneg : -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy))) ≤ -((1 / 4) * z * 2) := by
      have hshift := (Lean.Grind.OrderedAdd.add_le_left_iff
        (-((1 / 4) * z * 2) + -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy))))).mp hmul
      have hl : (1 / 4) * z * 2 +
          (-((1 / 4) * z * 2) + -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)))) =
          -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy))) := by grind
      have hr : (1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)) +
          (-((1 / 4) * z * 2) + -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)))) =
          -((1 / 4) * z * 2) := by grind
      rwa [hl, hr] at hshift
    have hlhs : -((1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy))) =
        -(1 / 4) * z * (1 / (dx * dx * dx) + 1 / (dy * dy * dy)) := by grind
    have hrhs : -((1 / 4) * z * 2) = -(1 / 2) * z := by
      have h4ne : (4 : R) ≠ 0 := pos_ne_zero h4pos
      grind
    rwa [hlhs, hrhs] at hneg

/-- WAVE-3 THEOREM (e2): Equal-Mass V_4-Disphenoid Subcase 1 (|x0| != |y0|).
    At any non-collision coplanar crossing (z = 0, x0 > 0, y0 > 0, x0 != y0),
    I'(0) = 0 (i.e. x0*vx + y0*vy = 0) and U'(0) = 0 (i.e. -(vx/x0^2 + vy/y0^2) = 0)
    uniquely force vx = 0 ∧ vy = 0 (time-reversible pure vertical crossing -> killed by W2-A!). -/
theorem v4_subcase1_distinct_axes_forces_reversible
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (x0 y0 vx vy : R)
    (hx0 : (0 : R) < x0) (hy0 : (0 : R) < y0) (hne : x0 ≠ y0)
    (hI1 : x0 * vx + y0 * vy = 0)
    (hU1 : -(vx / (x0 * x0) + vy / (y0 * y0)) = 0) :
    vx = 0 ∧ vy = 0 := by
  have hx0ne : x0 ≠ 0 := pos_ne_zero hx0
  have hy0ne : y0 ≠ 0 := pos_ne_zero hy0
  have hclear : y0 * y0 * vx + x0 * x0 * vy = 0 := by
    have hmul : (x0 * x0) * (y0 * y0) * (-(vx / (x0 * x0) + vy / (y0 * y0))) = 0 := by
      rw [hU1]; grind
    have hsimp : (x0 * x0) * (y0 * y0) * (-(vx / (x0 * x0) + vy / (y0 * y0))) =
        -(y0 * y0 * vx + x0 * x0 * vy) := by grind
    rw [hsimp] at hmul; grind
  have helim : (y0 - x0) * (y0 * y0 + x0 * y0 + x0 * x0) * vx = 0 := by
    have hcomb : y0 * (y0 * y0 * vx + x0 * x0 * vy) - x0 * x0 * (x0 * vx + y0 * vy) = 0 := by
      rw [hclear, hI1]; grind
    have hfac : y0 * (y0 * y0 * vx + x0 * x0 * vy) - x0 * x0 * (x0 * vx + y0 * vy) =
        (y0 - x0) * (y0 * y0 + x0 * y0 + x0 * x0) * vx := by grind
    rwa [hfac] at hcomb
  have hdiff_ne : y0 - x0 ≠ 0 := by
    intro h0; exact hne (by grind)
  have hquad_pos : (0 : R) < y0 * y0 + x0 * y0 + x0 * x0 :=
    add_pos_R (add_pos_R (mul_pos_R hy0 hy0) (mul_pos_R hx0 hy0)) (mul_pos_R hx0 hx0)
  have hfac_ne : (y0 - x0) * (y0 * y0 + x0 * y0 + x0 * x0) ≠ 0 :=
    field_mul_ne_zero hdiff_ne (pos_ne_zero hquad_pos)
  have hvx : vx = 0 := by
    have hcomm : vx * ((y0 - x0) * (y0 * y0 + x0 * y0 + x0 * x0)) = 0 := by grind
    exact field_eq_zero_of_mul_eq_zero hcomm hfac_ne
  have hvy : vy = 0 := by
    rw [hvx] at hI1
    have hcomm : vy * y0 = 0 := by grind
    exact field_eq_zero_of_mul_eq_zero hcomm hy0ne
  exact ⟨hvx, hvy⟩

private theorem v4_square_jet_field
    {R : Type} [Lean.Grind.Field R]
    (s2 v vz : R)
    (hs2_sq : s2 * s2 = 2)
    (hs2ne : s2 ≠ 0) (h2ne : (2 : R) ≠ 0) (h4ne : (4 : R) ≠ 0)
    (h8ne : (8 : R) ≠ 0) (h16ne : (16 : R) ≠ 0)
    (h1016ne : (1016 : R) ≠ 0) (h129032ne : (129032 : R) ≠ 0)
    (hvirial : 4 * (2 * (v * v) + vz * vz) = 2 * s2 + 1)
    (x2 y2 z2 x3 y3 z3 x4 y4 z4 : R)
    (hx1 hx2 hy1 hy2 hz1 hz2 : R)
    (ux1 ux2 ux3 ux4 uy1 uy2 uy3 uy4 uz1 uz2 uz3 uz4 : R)
    (hsx1 : let y0 := 1 / s2; let z0 := (0 : R)
            let sx1 := 2 * (y0 * (-v) + z0 * vz)
            2 * (1 / 2) * hx1 + 3 * sx1 * (2 * s2) = 0 ∧
            2 * (1 / 2) * ux1 + sx1 * s2 = 0)
    (hsy1 : let x0 := 1 / s2; let z0 := (0 : R)
            let sy1 := 2 * (x0 * v + z0 * vz)
            2 * (1 / 2) * hy1 + 3 * sy1 * (2 * s2) = 0 ∧
            2 * (1 / 2) * uy1 + sy1 * s2 = 0)
    (hsz1 : let x0 := 1 / s2; let y0 := 1 / s2
            let sz1 := 2 * (x0 * v + y0 * (-v))
            2 * 1 * hz1 + 3 * sz1 * 1 = 0 ∧
            2 * 1 * uz1 + sz1 * 1 = 0)
    (hN2 : x2 = -(1 / 4) * (1 / s2) * (2 * s2 + 1) ∧
           y2 = -(1 / 4) * (1 / s2) * (2 * s2 + 1) ∧
           z2 = 0)
    (hN3 : x3 = -(1 / 4) * (v * (2 * s2 + 1) + (1 / s2) * (hy1 + hz1)) ∧
           y3 = -(1 / 4) * ((-v) * (2 * s2 + 1) + (1 / s2) * (hx1 + hz1)) ∧
           z3 = -(1 / 4) * (vz * (2 * s2 + 2 * s2)))
    (hsx2 : let y0 := 1 / s2
            let sx1 := 2 * (y0 * (-v))
            let sx2 := 2 * ((-v) * (-v) + y0 * y2 + vz * vz)
            2 * (1 / 2) * hx2 + 5 * sx1 * hx1 + 3 * sx2 * (2 * s2) = 0 ∧
            2 * (1 / 2) * ux2 + 3 * sx1 * ux1 + sx2 * s2 = 0)
    (hsy2 : let x0 := 1 / s2
            let sy1 := 2 * (x0 * v)
            let sy2 := 2 * (v * v + x0 * x2 + vz * vz)
            2 * (1 / 2) * hy2 + 5 * sy1 * hy1 + 3 * sy2 * (2 * s2) = 0 ∧
            2 * (1 / 2) * uy2 + 3 * sy1 * uy1 + sy2 * s2 = 0)
    (hsz2 : let x0 := 1 / s2; let y0 := 1 / s2
            let sz1 := 2 * (x0 * v + y0 * (-v))
            let sz2 := 2 * (v * v + x0 * x2 + (-v) * (-v) + y0 * y2)
            2 * 1 * hz2 + 5 * sz1 * hz1 + 3 * sz2 * 1 = 0 ∧
            2 * 1 * uz2 + 3 * sz1 * uz1 + sz2 * 1 = 0)
    (hN4 : x4 = -(1 / 4) * (x2 * (2 * s2 + 1) + 2 * v * (hy1 + hz1) + (1 / s2) * (hy2 + hz2)) ∧
           y4 = -(1 / 4) * (y2 * (2 * s2 + 1) + 2 * (-v) * (hx1 + hz1) + (1 / s2) * (hx2 + hz2)) ∧
           z4 = -(1 / 4) * (2 * vz * (hx1 + hy1)))
    (hux34 : let y0 := 1 / s2
             let sx1 := 2 * (y0 * (-v))
             let sx2 := 2 * ((-v) * (-v) + y0 * y2 + vz * vz)
             let sx3 := 2 * (3 * (-v) * y2 + y0 * y3)
             let sx4 := 2 * (3 * y2 * y2 + 4 * (-v) * y3 + y0 * y4 + 4 * vz * z3)
             2 * (1 / 2) * ux3 + 5 * sx1 * ux2 + 4 * sx2 * ux1 + sx3 * s2 = 0 ∧
             2 * (1 / 2) * ux4 + 7 * sx1 * ux3 + 9 * sx2 * ux2 + 5 * sx3 * ux1 + sx4 * s2 = 0)
    (huy34 : let x0 := 1 / s2
             let sy1 := 2 * (x0 * v)
             let sy2 := 2 * (v * v + x0 * x2 + vz * vz)
             let sy3 := 2 * (3 * v * x2 + x0 * x3)
             let sy4 := 2 * (3 * x2 * x2 + 4 * v * x3 + x0 * x4 + 4 * vz * z3)
             2 * (1 / 2) * uy3 + 5 * sy1 * uy2 + 4 * sy2 * uy1 + sy3 * s2 = 0 ∧
             2 * (1 / 2) * uy4 + 7 * sy1 * uy3 + 9 * sy2 * uy2 + 5 * sy3 * uy1 + sy4 * s2 = 0)
    (huz34 : let x0 := 1 / s2; let y0 := 1 / s2
             let sz1 := 2 * (x0 * v + y0 * (-v))
             let sz2 := 2 * (v * v + x0 * x2 + (-v) * (-v) + y0 * y2)
             let sz3 := 2 * (3 * v * x2 + x0 * x3 + 3 * (-v) * y2 + y0 * y3)
             let sz4 := 2 * (3 * x2 * x2 + 4 * v * x3 + x0 * x4 + 3 * y2 * y2 + 4 * (-v) * y3 + y0 * y4)
             2 * 1 * uz3 + 5 * sz1 * uz2 + 4 * sz2 * uz1 + sz3 * 1 = 0 ∧
             2 * 1 * uz4 + 7 * sz1 * uz3 + 9 * sz2 * uz2 + 5 * sz3 * uz1 + sz4 * 1 = 0) :
    ux1 + uy1 + uz1 = 0 ∧
    ux2 + uy2 + uz2 = ((64 * s2 - 8) * (v * v) - 7) / 4 ∧
    (ux2 + uy2 + uz2 = 0 ↔ v * v = 7 * (8 * s2 + 1) / 1016) ∧
    ux3 + uy3 + uz3 = 0 ∧
    (ux2 + uy2 + uz2 = 0 → ux4 + uy4 + uz4 = -(661524 + 59919 * s2) / 129032) := by
  have hinv_s2 : 1 / s2 = s2 / 2 := by
    have hmul : s2 * (1 / s2) = s2 * (s2 / 2) := by
      have h1 : s2 * (1 / s2) = 1 := by
        rw [Lean.Grind.Field.div_eq_mul_inv]
        have := Lean.Grind.Field.mul_inv_cancel hs2ne
        clear hvirial hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34
        grind
      have h2 : s2 * (s2 / 2) = 1 := by
        clear hvirial hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34 h1
        grind
      exact h1.trans h2.symm
    have hdiff : (1 / s2 - s2 / 2) * s2 = 0 := by
      clear hvirial hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34
      grind
    have hz := field_eq_zero_of_mul_eq_zero hdiff hs2ne
    clear hvirial hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34 hmul hdiff
    grind
  rcases hsx1 with ⟨hhx1, hux1⟩
  rcases hsy1 with ⟨hhy1, huy1⟩
  rcases hsz1 with ⟨hhz1, huz1⟩
  rcases hN2 with ⟨hNx2, hNy2, hNz2⟩
  rcases hN3 with ⟨hNx3, hNy3, hNz3⟩
  rcases hsx2 with ⟨hhx2, hux2⟩
  rcases hsy2 with ⟨hhy2, huy2⟩
  rcases hsz2 with ⟨hhz2, huz2⟩
  rcases hN4 with ⟨hNx4, hNy4, hNz4⟩
  rcases hux34 with ⟨hux3, hux4⟩
  rcases huy34 with ⟨huy3, huy4⟩
  rcases huz34 with ⟨huz3, huz4⟩
  have e_ux1 : ux1 = 2 * v := by
    rw [hinv_s2] at hux1
    clear hhx1 hhy1 huy1 hhz1 huz1 hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial hinv_s2 h1016ne h129032ne
    grind
  clear hux1
  have e_uy1 : uy1 = -2 * v := by
    rw [hinv_s2] at huy1
    clear hhx1 hhy1 hhz1 huz1 hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 hinv_s2 h1016ne h129032ne
    grind
  clear huy1
  have e_uz1 : uz1 = 0 := by
    rw [hinv_s2] at huz1
    clear hhx1 hhy1 hhz1 hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 hinv_s2 h1016ne h129032ne
    grind
  clear huz1
  have e_hx1 : hx1 = 12 * v := by
    rw [hinv_s2] at hhx1
    clear hhy1 hhz1 hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 hinv_s2 h1016ne h129032ne
    grind
  clear hhx1
  have e_hy1 : hy1 = -12 * v := by
    rw [hinv_s2] at hhy1
    clear hhz1 hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 hinv_s2 h1016ne h129032ne
    grind
  clear hhy1
  have e_hz1 : hz1 = 0 := by
    rw [hinv_s2] at hhz1
    clear hNx2 hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 hinv_s2 h1016ne h129032ne
    grind
  clear hhz1
  have e_x2 : x2 = -(1 / 2) - s2 / 8 := by
    rw [hinv_s2] at hNx2
    clear hNy2 hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 hinv_s2 h1016ne h129032ne
    grind
  clear hNx2
  have e_y2 : y2 = -(1 / 2) - s2 / 8 := by
    rw [hinv_s2] at hNy2
    clear hNz2 hNx3 hNy3 hNz3 hhx2 hux2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 hinv_s2 h1016ne h129032ne
    grind
  clear hNy2 hNz2
  have e_ux2 : ux2 = 4 * s2 * (v * v) - 2 * s2 * (vz * vz) + s2 / 4 + 1 := by
    rw [hinv_s2, e_ux1, e_y2] at hux2
    clear hNx3 hNy3 hNz3 hhx2 hhy2 huy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 hinv_s2 h1016ne h129032ne
    grind
  clear hux2
  have e_uy2 : uy2 = 4 * s2 * (v * v) - 2 * s2 * (vz * vz) + s2 / 4 + 1 := by
    rw [hinv_s2, e_uy1, e_x2] at huy2
    clear hNx3 hNy3 hNz3 hhx2 hhy2 hhz2 huz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 hinv_s2 h1016ne h129032ne
    grind
  clear huy2
  have e_uz2 : uz2 = -2 * (v * v) + 1 / 4 + s2 / 2 := by
    rw [hinv_s2, e_uz1, e_x2, e_y2] at huz2
    clear hNx3 hNy3 hNz3 hhx2 hhy2 hhz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 hinv_s2 h1016ne h129032ne
    grind
  clear huz2
  have e_hx2 : hx2 = (48 * s2) * (v * v) - (12 * s2) * (vz * vz) + 3 * s2 / 2 + 6 := by
    rw [hinv_s2, e_hx1, e_y2] at hhx2
    clear hNx3 hNy3 hNz3 hhy2 hhz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 hinv_s2 h1016ne h129032ne
    grind
  clear hhx2
  have e_hy2 : hy2 = (48 * s2) * (v * v) - (12 * s2) * (vz * vz) + 3 * s2 / 2 + 6 := by
    rw [hinv_s2, e_hy1, e_x2] at hhy2
    clear hNx3 hNy3 hNz3 hhz2 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 hinv_s2 h1016ne h129032ne
    grind
  clear hhy2
  have e_hz2 : hz2 = -6 * (v * v) + 3 / 4 + 3 * s2 / 2 := by
    rw [hinv_s2, e_hz1, e_x2, e_y2] at hhz2
    clear hNx3 hNy3 hNz3 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 hinv_s2 h1016ne h129032ne
    grind
  clear hhz2
  have e_x3 : x3 = (s2 - 1 / 4) * v := by
    rw [hinv_s2, e_hy1, e_hz1] at hNx3
    clear hNy3 hNz3 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 hinv_s2 h1016ne h129032ne
    grind
  clear hNx3
  have e_y3 : y3 = -(s2 - 1 / 4) * v := by
    rw [hinv_s2, e_hx1, e_hz1] at hNy3
    clear hNz3 hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 hinv_s2 h1016ne h129032ne
    grind
  clear hNy3
  have e_z3 : z3 = -s2 * vz := by
    clear hNx4 hNy4 hNz4 hux3 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 hinv_s2 h1016ne h129032ne
    grind
  clear hNz3
  have e_ux3 : ux3 = 24 * (v * v * v) - 36 * v * (vz * vz) + (5 / 2 + 8 * s2) * v := by
    rw [hinv_s2, e_ux1, e_ux2, e_y2, e_y3] at hux3
    clear hNx4 hNy4 hNz4 hux4 huy3 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 e_z3 hinv_s2 h1016ne h129032ne
    grind
  clear hux3
  have e_uy3 : uy3 = -(24 * (v * v * v) - 36 * v * (vz * vz) + (5 / 2 + 8 * s2) * v) := by
    rw [hinv_s2, e_uy1, e_uy2, e_x2, e_x3] at huy3
    clear hNx4 hNy4 hNz4 hux4 huy4 huz3 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 e_z3 e_ux3 hinv_s2 h1016ne h129032ne
    grind
  clear huy3
  have e_uz3 : uz3 = 0 := by
    rw [hinv_s2, e_uz1, e_uz2, e_x2, e_y2, e_x3, e_y3] at huz3
    clear hNx4 hNy4 hNz4 hux4 huy4 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 hinv_s2 h1016ne h129032ne
    grind
  clear huz3
  have e_x4 : x4 = (-6 + 3 * s2 / 4) * (v * v) + 3 * (vz * vz) - 9 * s2 / 16 - 1 / 2 := by
    rw [hinv_s2, e_x2, e_hy1, e_hz1, e_hy2, e_hz2] at hNx4
    clear hNy4 hNz4 hux4 huy4 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 e_uz3 hinv_s2 h1016ne h129032ne
    grind
  clear hNx4
  have e_y4 : y4 = (-6 + 3 * s2 / 4) * (v * v) + 3 * (vz * vz) - 9 * s2 / 16 - 1 / 2 := by
    rw [hinv_s2, e_y2, e_hx1, e_hz1, e_hx2, e_hz2] at hNy4
    clear hNz4 hux4 huy4 huz4 hvirial e_ux1 e_uy1 e_uz1 e_hx1 e_hy1 e_hz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_hx2 e_hy2 e_hz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 e_uz3 e_x4 hinv_s2 h1016ne h129032ne
    grind
  clear hNy4 hNz4 e_hx1 e_hy1 e_hz1 e_hx2 e_hy2 e_hz2
  have e_ux4 : ux4 = (96 * s2) * (v * v * v * v) - (288 * s2) * (v * v) * (vz * vz) +
      (36 * s2) * (vz * vz * vz * vz) + (116 + 25 * s2 / 2) * (v * v) +
      (-26 - 9 * s2) * (vz * vz) + 4 + 9 * s2 / 2 := by
    rw [hinv_s2, e_ux1, e_ux2, e_ux3, e_y2, e_y3, e_y4, e_z3] at hux4
    clear huy4 huz4 hvirial e_ux1 e_uy1 e_uz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 e_uz3 e_x4 e_y4 hinv_s2 h1016ne h129032ne
    grind
  clear hux4
  have e_uy4 : uy4 = (96 * s2) * (v * v * v * v) - (288 * s2) * (v * v) * (vz * vz) +
      (36 * s2) * (vz * vz * vz * vz) + (116 + 25 * s2 / 2) * (v * v) +
      (-26 - 9 * s2) * (vz * vz) + 4 + 9 * s2 / 2 := by
    rw [hinv_s2, e_uy1, e_uy2, e_uy3, e_x2, e_x3, e_x4, e_z3] at huy4
    clear huz4 hvirial e_ux1 e_uy1 e_uz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 e_uz3 e_x4 e_y4 e_ux4 hinv_s2 h1016ne h129032ne
    grind
  clear huy4
  have e_uz4 : uz4 = 36 * (v * v * v * v) + (-17 / 2 - 20 * s2) * (v * v) -
      (3 * s2) * (vz * vz) + 9 / 2 + 2 * s2 := by
    rw [hinv_s2, e_uz1, e_uz2, e_uz3, e_x2, e_y2, e_x3, e_y3, e_x4, e_y4] at huz4
    clear hvirial e_ux1 e_uy1 e_uz1 e_x2 e_y2 e_ux2 e_uy2 e_uz2 e_x3 e_y3 e_z3 e_ux3 e_uy3 e_uz3 e_x4 e_y4 e_ux4 e_uy4 hinv_s2 h1016ne h129032ne
    grind
  clear huz4 e_x2 e_y2 e_x3 e_y3 e_z3 e_x4 e_y4 hinv_s2
  have hU1_eq : ux1 + uy1 + uz1 = 0 := by rw [e_ux1, e_uy1, e_uz1]; clear e_ux1 e_uy1 e_uz1 e_ux2 e_uy2 e_uz2 e_ux3 e_uy3 e_uz3 e_ux4 e_uy4 e_uz4 hvirial; grind
  have hU3_eq : ux3 + uy3 + uz3 = 0 := by rw [e_ux3, e_uy3, e_uz3]; clear e_ux1 e_uy1 e_uz1 e_ux2 e_uy2 e_uz2 e_ux3 e_uy3 e_uz3 e_ux4 e_uy4 e_uz4 hvirial hU1_eq; grind
  clear e_ux1 e_uy1 e_uz1 e_ux3 e_uy3 e_uz3
  have hvz2 : vz * vz = (2 * s2 + 1) / 4 - 2 * (v * v) := by
    clear e_ux2 e_uy2 e_uz2 e_ux4 e_uy4 e_uz4 hU1_eq hU3_eq; grind
  clear hvirial
  have hU2_eq : ux2 + uy2 + uz2 = ((64 * s2 - 8) * (v * v) - 7) / 4 := by
    rw [e_ux2, e_uy2, e_uz2, hvz2]
    clear e_ux2 e_uy2 e_uz2 e_ux4 e_uy4 e_uz4 hU1_eq hU3_eq hvz2; grind
  clear e_ux2 e_uy2 e_uz2
  have hU2_iff : ux2 + uy2 + uz2 = 0 ↔ v * v = 7 * (8 * s2 + 1) / 1016 := by
    rw [hU2_eq]
    clear e_ux4 e_uy4 e_uz4 hU1_eq hU3_eq hvz2 hU2_eq
    constructor
    · intro h0
      have hlin : (64 * s2 - 8) * (v * v) = 7 := by grind
      have hconj : (8 * s2 + 1) * ((64 * s2 - 8) * (v * v)) = (8 * s2 + 1) * 7 := by rw [hlin]
      have hlhs : (8 * s2 + 1) * ((64 * s2 - 8) * (v * v)) = 1016 * (v * v) := by grind
      rw [hlhs] at hconj; grind
    · intro hv2
      rw [hv2]; grind
  refine ⟨hU1_eq, hU2_eq, hU2_iff, hU3_eq, ?_⟩
  intro hU2z
  have hv2_val : v * v = 7 * (8 * s2 + 1) / 1016 := hU2_iff.mp hU2z
  rw [e_ux4, e_uy4, e_uz4]
  clear e_ux4 e_uy4 e_uz4 hU1_eq hU3_eq hU2_eq hU2_iff hU2z
  have hv4_val : v * v * v * v = (v * v) * (v * v) := by clear hvz2 hv2_val; grind
  have hvz4_val : vz * vz * vz * vz = (vz * vz) * (vz * vz) := by clear hvz2 hv2_val hv4_val; grind
  rw [hv4_val, hvz4_val, hvz2, hv2_val]
  clear hv4_val hvz4_val hvz2 hv2_val
  grind

/-- WAVE-3 THEOREM (e3): Equal-Mass V_4-Disphenoid Subcase 2 (Square Crossing |x0|=|y0|=1/sqrt(2)).
    Derived directly from the Leibniz 4-jets of:
      (i)   s_x = y^2+z^2, s_y = x^2+z^2, s_z = x^2+y^2,
      (ii)  2 s u' + s' u = 0 (u = s^{-1/2}) up to order 4,
      (iii) 2 s h' + 3 s' h = 0 (h = s^{-3/2}) up to order 2,
      (iv)  Newton's equations x'' = -(1/4) x (h_y + h_z), y'' = -(1/4) y (h_x + h_z),
            z'' = -(1/4) z (h_x + h_y) up to order 4,
      (v)   Square crossing initial data x0 = y0 = 1/s2, z0 = 0, x1 = v, y1 = -v, z1 = vz
            with s2 > 0, s2^2 = 2, and virial 4*(2*v^2 + vz^2) = 2*s2 + 1:
    Proves:
      (1) U'(0) = 0;
      (2) U''(0) = ((64 * s2 - 8) * v^2 - 7) / 4;
      (3) U''(0) = 0 <-> v^2 = 7 * (8 * s2 + 1) / 1016;
      (4) U'''(0) = 0;
      (5) Whenever U''(0) = 0:
            U''''(0) = -(661524 + 59919 * s2) / 129032  AND  U''''(0) < 0  AND  U''''(0) != 0! -/
theorem v4_subcase2_square_crossing_Q_sqrt2_obstruction
    {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]
    (s2 v vz : R)
    (hs2_pos : (0 : R) < s2) (hs2_sq : s2 * s2 = 2)
    (hvirial : 4 * (2 * (v * v) + vz * vz) = 2 * s2 + 1)
    (x2 y2 z2 x3 y3 z3 x4 y4 z4 : R)
    (hx1 hx2 hy1 hy2 hz1 hz2 : R)
    (ux1 ux2 ux3 ux4 uy1 uy2 uy3 uy4 uz1 uz2 uz3 uz4 : R)
    (hsx1 : let y0 := 1 / s2; let z0 := (0 : R)
            let sx1 := 2 * (y0 * (-v) + z0 * vz)
            2 * (1 / 2) * hx1 + 3 * sx1 * (2 * s2) = 0 ∧
            2 * (1 / 2) * ux1 + sx1 * s2 = 0)
    (hsy1 : let x0 := 1 / s2; let z0 := (0 : R)
            let sy1 := 2 * (x0 * v + z0 * vz)
            2 * (1 / 2) * hy1 + 3 * sy1 * (2 * s2) = 0 ∧
            2 * (1 / 2) * uy1 + sy1 * s2 = 0)
    (hsz1 : let x0 := 1 / s2; let y0 := 1 / s2
            let sz1 := 2 * (x0 * v + y0 * (-v))
            2 * 1 * hz1 + 3 * sz1 * 1 = 0 ∧
            2 * 1 * uz1 + sz1 * 1 = 0)
    (hN2 : x2 = -(1 / 4) * (1 / s2) * (2 * s2 + 1) ∧
           y2 = -(1 / 4) * (1 / s2) * (2 * s2 + 1) ∧
           z2 = 0)
    (hN3 : x3 = -(1 / 4) * (v * (2 * s2 + 1) + (1 / s2) * (hy1 + hz1)) ∧
           y3 = -(1 / 4) * ((-v) * (2 * s2 + 1) + (1 / s2) * (hx1 + hz1)) ∧
           z3 = -(1 / 4) * (vz * (2 * s2 + 2 * s2)))
    (hsx2 : let y0 := 1 / s2
            let sx1 := 2 * (y0 * (-v))
            let sx2 := 2 * ((-v) * (-v) + y0 * y2 + vz * vz)
            2 * (1 / 2) * hx2 + 5 * sx1 * hx1 + 3 * sx2 * (2 * s2) = 0 ∧
            2 * (1 / 2) * ux2 + 3 * sx1 * ux1 + sx2 * s2 = 0)
    (hsy2 : let x0 := 1 / s2
            let sy1 := 2 * (x0 * v)
            let sy2 := 2 * (v * v + x0 * x2 + vz * vz)
            2 * (1 / 2) * hy2 + 5 * sy1 * hy1 + 3 * sy2 * (2 * s2) = 0 ∧
            2 * (1 / 2) * uy2 + 3 * sy1 * uy1 + sy2 * s2 = 0)
    (hsz2 : let x0 := 1 / s2; let y0 := 1 / s2
            let sz1 := 2 * (x0 * v + y0 * (-v))
            let sz2 := 2 * (v * v + x0 * x2 + (-v) * (-v) + y0 * y2)
            2 * 1 * hz2 + 5 * sz1 * hz1 + 3 * sz2 * 1 = 0 ∧
            2 * 1 * uz2 + 3 * sz1 * uz1 + sz2 * 1 = 0)
    (hN4 : x4 = -(1 / 4) * (x2 * (2 * s2 + 1) + 2 * v * (hy1 + hz1) + (1 / s2) * (hy2 + hz2)) ∧
           y4 = -(1 / 4) * (y2 * (2 * s2 + 1) + 2 * (-v) * (hx1 + hz1) + (1 / s2) * (hx2 + hz2)) ∧
           z4 = -(1 / 4) * (2 * vz * (hx1 + hy1)))
    (hux34 : let y0 := 1 / s2
             let sx1 := 2 * (y0 * (-v))
             let sx2 := 2 * ((-v) * (-v) + y0 * y2 + vz * vz)
             let sx3 := 2 * (3 * (-v) * y2 + y0 * y3)
             let sx4 := 2 * (3 * y2 * y2 + 4 * (-v) * y3 + y0 * y4 + 4 * vz * z3)
             2 * (1 / 2) * ux3 + 5 * sx1 * ux2 + 4 * sx2 * ux1 + sx3 * s2 = 0 ∧
             2 * (1 / 2) * ux4 + 7 * sx1 * ux3 + 9 * sx2 * ux2 + 5 * sx3 * ux1 + sx4 * s2 = 0)
    (huy34 : let x0 := 1 / s2
             let sy1 := 2 * (x0 * v)
             let sy2 := 2 * (v * v + x0 * x2 + vz * vz)
             let sy3 := 2 * (3 * v * x2 + x0 * x3)
             let sy4 := 2 * (3 * x2 * x2 + 4 * v * x3 + x0 * x4 + 4 * vz * z3)
             2 * (1 / 2) * uy3 + 5 * sy1 * uy2 + 4 * sy2 * uy1 + sy3 * s2 = 0 ∧
             2 * (1 / 2) * uy4 + 7 * sy1 * uy3 + 9 * sy2 * uy2 + 5 * sy3 * uy1 + sy4 * s2 = 0)
    (huz34 : let x0 := 1 / s2; let y0 := 1 / s2
             let sz1 := 2 * (x0 * v + y0 * (-v))
             let sz2 := 2 * (v * v + x0 * x2 + (-v) * (-v) + y0 * y2)
             let sz3 := 2 * (3 * v * x2 + x0 * x3 + 3 * (-v) * y2 + y0 * y3)
             let sz4 := 2 * (3 * x2 * x2 + 4 * v * x3 + x0 * x4 + 3 * y2 * y2 + 4 * (-v) * y3 + y0 * y4)
             2 * 1 * uz3 + 5 * sz1 * uz2 + 4 * sz2 * uz1 + sz3 * 1 = 0 ∧
             2 * 1 * uz4 + 7 * sz1 * uz3 + 9 * sz2 * uz2 + 5 * sz3 * uz1 + sz4 * 1 = 0) :
    let U1 := ux1 + uy1 + uz1
    let U2 := ux2 + uy2 + uz2
    let U3 := ux3 + uy3 + uz3
    let U4 := ux4 + uy4 + uz4
    U1 = 0 ∧
    U2 = ((64 * s2 - 8) * (v * v) - 7) / 4 ∧
    (U2 = 0 ↔ v * v = 7 * (8 * s2 + 1) / 1016) ∧
    U3 = 0 ∧
    (U2 = 0 → U4 = -(661524 + 59919 * s2) / 129032 ∧ U4 < 0 ∧ U4 ≠ 0) := by
  dsimp only
  have h1p : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h2p : (0 : R) < 2 := two_pos_R
  have h4p : (0 : R) < 4 := by
    have h := add_pos_R h2p h2p; rw [show (2 : R) + 2 = 4 by grind] at h; exact h
  have h8p : (0 : R) < 8 := by
    have h := add_pos_R h4p h4p; rw [show (4 : R) + 4 = 8 by grind] at h; exact h
  have h16p : (0 : R) < 16 := by
    have h := add_pos_R h8p h8p; rw [show (8 : R) + 8 = 16 by grind] at h; exact h
  have h127p : (0 : R) < 127 := by
    have h32 := add_pos_R h16p h16p
    have h64' := add_pos_R h32 h32
    have h32eq : (16 : R) + 16 = 32 := by grind
    have h64eq : (32 : R) + 32 = 64 := by grind
    rw [h32eq] at h32; rw [h32eq, h64eq] at h64'
    have h127 := add_pos_R (add_pos_R (add_pos_R (add_pos_R (add_pos_R (add_pos_R h64' h32) h16p) h8p) h4p) h2p) h1p
    rw [show (64 : R) + 32 + 16 + 8 + 4 + 2 + 1 = 127 by grind] at h127
    exact h127
  have h1016p : (0 : R) < 1016 := by
    have h := mul_pos_R h8p h127p
    rw [show (8 : R) * 127 = 1016 by grind] at h; exact h
  have h129032p : (0 : R) < 129032 := by
    have h := mul_pos_R h1016p h127p
    rw [show (1016 : R) * 127 = 129032 by grind] at h; exact h
  have hcore := v4_square_jet_field s2 v vz hs2_sq (pos_ne_zero hs2_pos) (pos_ne_zero h2p)
    (pos_ne_zero h4p) (pos_ne_zero h8p) (pos_ne_zero h16p)
    (pos_ne_zero h1016p) (pos_ne_zero h129032p) hvirial
    x2 y2 z2 x3 y3 z3 x4 y4 z4 hx1 hx2 hy1 hy2 hz1 hz2
    ux1 ux2 ux3 ux4 uy1 uy2 uy3 uy4 uz1 uz2 uz3 uz4
    hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34
  rcases hcore with ⟨hU1_eq, hU2_eq, hU2_iff, hU3_eq, hU4_imp⟩
  refine ⟨hU1_eq, hU2_eq, hU2_iff, hU3_eq, ?_⟩
  intro hU2z
  have hU4_val := hU4_imp hU2z
  have h129032ne : (129032 : R) ≠ 0 := pos_ne_zero h129032p
  clear hvirial hsx1 hsy1 hsz1 hN2 hN3 hsx2 hsy2 hsz2 hN4 hux34 huy34 huz34 hU1_eq hU2_eq hU2_iff hU3_eq hU4_imp hU2z
  -- Prove strictly negative: 661524 + 59919 * s2 > 0 and 129032 > 0
  have hpos_num : (0 : R) < 661524 + 59919 * s2 := by
    have h1000p : (0 : R) < 1000 := by
      have h10p : (0 : R) < 10 := by
        have h := add_pos_R h8p h2p; rw [show (8 : R) + 2 = 10 by grind] at h; exact h
      have h100p := mul_pos_R h10p h10p
      have h1000 := mul_pos_R h100p h10p
      rw [show (10 : R) * 10 * 10 = 1000 by grind] at h1000; exact h1000
    have h661524p : (0 : R) < 661524 := by
      have h524p : (0 : R) < 524 := by
        have h512 := mul_pos_R (mul_pos_R h8p h8p) h8p
        have h12 := add_pos_R h8p h4p
        have h := add_pos_R h512 h12
        rw [show (8 : R) * 8 * 8 + (8 + 4) = 524 by grind] at h; exact h
      have h661p : (0 : R) < 661 := by
        have h512 := mul_pos_R (mul_pos_R h8p h8p) h8p
        have h149 := add_pos_R (add_pos_R (add_pos_R h127p h16p) h4p) h2p
        have h := add_pos_R h512 h149
        rw [show (8 : R) * 8 * 8 + (127 + 16 + 4 + 2) = 661 by grind] at h; exact h
      have h := add_pos_R (mul_pos_R h661p h1000p) h524p
      rw [show (661 : R) * 1000 + 524 = 661524 by grind] at h; exact h
    have h59919p : (0 : R) < 59919 := by
      have h59p : (0 : R) < 59 := by
        have h32 := add_pos_R h16p h16p
        have hsum := add_pos_R (add_pos_R (add_pos_R (add_pos_R h32 h16p) h8p) h2p) h1p
        rw [show (16 : R) + 16 + 16 + 8 + 2 + 1 = 59 by grind] at hsum; exact hsum
      have h919p : (0 : R) < 919 := by
        have h896 := mul_pos_R (add_pos_R (add_pos_R h4p h2p) h1p) (add_pos_R h127p h1p)
        have h23 := add_pos_R (add_pos_R (add_pos_R h16p h4p) h2p) h1p
        have hsum := add_pos_R h896 h23
        rw [show ((4 : R) + 2 + 1) * (127 + 1) + (16 + 4 + 2 + 1) = 919 by grind] at hsum; exact hsum
      have h := add_pos_R (mul_pos_R h59p h1000p) h919p
      rw [show (59 : R) * 1000 + 919 = 59919 by grind] at h; exact h
    exact add_pos_R h661524p (mul_pos_R h59919p hs2_pos)
  have hpos_frac : (0 : R) < (661524 + 59919 * s2) / 129032 :=
    div_pos_R hpos_num h129032p
  have hneg_U4 : -(661524 + 59919 * s2) / 129032 < 0 := by
    have heq : -(661524 + 59919 * s2) / 129032 = -((661524 + 59919 * s2) / 129032) := by
      clear hU4_val hpos_num hpos_frac; grind
    rw [heq]
    have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) ((661524 + 59919 * s2) / 129032)).mp hpos_frac
    have hle : -((661524 + 59919 * s2) / 129032) ≤ 0 := by
      have hs := (Lean.Grind.OrderedAdd.add_le_left_iff (-((661524 + 59919 * s2) / 129032))).mp h1.1
      have hl : (0 : R) + -((661524 + 59919 * s2) / 129032) = -((661524 + 59919 * s2) / 129032) := by clear hU4_val hpos_num hpos_frac h1 hs; grind
      have hr : (661524 + 59919 * s2) / 129032 + -((661524 + 59919 * s2) / 129032) = 0 := by clear hU4_val hpos_num hpos_frac h1 hs hl; grind
      rwa [hl, hr] at hs
    apply (RealCalculus.lt_iff_le_not_le (-((661524 + 59919 * s2) / 129032)) 0).mpr
    refine ⟨hle, ?_⟩
    intro hge
    have hs := (Lean.Grind.OrderedAdd.add_le_left_iff ((661524 + 59919 * s2) / 129032)).mp hge
    have hl : (0 : R) + (661524 + 59919 * s2) / 129032 = (661524 + 59919 * s2) / 129032 := by clear hU4_val hpos_num hpos_frac h1 hle hge hs; grind
    have hr : -((661524 + 59919 * s2) / 129032) + (661524 + 59919 * s2) / 129032 = 0 := by clear hU4_val hpos_num hpos_frac h1 hle hge hs hl; grind
    rw [hl, hr] at hs
    exact h1.2 hs
  have hne_U4 : -(661524 + 59919 * s2) / 129032 ≠ 0 := by
    intro h0; rw [h0] at hneg_U4; exact lt_irrefl_R hneg_U4
  rw [hU4_val]
  exact ⟨rfl, hneg_U4, hne_U4⟩

-- ============================================================================
-- 8. Axiom Audit Receipts (Must report ONLY [propext, Classical.choice, Quot.sound])
-- ============================================================================

#print axioms repulsive_ode_normSq_comparison
#print axioms laplacian_coercive_bound
#print axioms self_adjoint_matrix_wronskian_deriv_zero
#print axioms cayleyMenger4_finite_bounds
#print axioms w_imag_cayley_menger_contradiction
#print axioms antipodal_parallelogram_reduction
#print axioms antipodal_accel_preserves_symmetry
#print axioms dziobek_wintner_axial_virial_identity
#print axioms steady_rigid_rotation_forces_planar
#print axioms unsteady_planar_rigid_tumbling_dichotomy
#print axioms k13_kowalevskaya_charpoly
#print axioms k13_jordan_chain_and_nilpotency
#print axioms c4PositivityPoly_exact_factorization
#print axioms c4PositivityPoly_pos_iff
#print axioms c4_jden_pos
#print axioms c4_kowalevskaya_charpoly
#print axioms v4_disphenoid_symmetries_and_sturm_bound
#print axioms v4_subcase1_distinct_axes_forces_reversible
#print axioms v4_subcase2_square_crossing_Q_sqrt2_obstruction

end Spatial4BodySaariW3
