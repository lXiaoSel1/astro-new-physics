/-
Cleanroom Independent Verifier — Seat 5 (Front 2 / M2)
Standalone Lean 4.37.1 Formal Problem Statement & Base Identity Proofs
for the Spatial 4-Body Saari Conjecture in R^3 (Arbitrary Positive Masses).

Zero external dependencies (pure Lean 4 core). Zero `sorry`. Zero custom global `axiom`s.
Strict Cleanroom Isolation: Derived solely from CHARTER.md and Newtonian mechanics.
-/

set_option autoImplicit false

namespace Spatial4BodySaari

-- ============================================================================
-- 1. Core 3D Vectors, 4-Body Masses, Configurations, and Phase-Space States
-- ============================================================================

structure Vec3 (R : Type) where
  x : R
  y : R
  z : R
  deriving DecidableEq, Repr

namespace Vec3

def zero {R : Type} [OfNat R 0] : Vec3 R :=
  ⟨0, 0, 0⟩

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

/-- Exact 3D 4-body phase-space state (q_1..q_4, v_1..v_4) in (R^3)^4 x (R^3)^4. -/
structure State4 (R : Type) where
  pos : Config4 R
  vel : Config4 R
  deriving DecidableEq, Repr

-- ============================================================================
-- 2. Center of Mass, Moment of Inertia, Mutual Distances, Energy, Angular Momentum
-- ============================================================================

def comVec {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 q.q1) (Vec3.smul m.m2 q.q2))
    (Vec3.add (Vec3.smul m.m3 q.q3) (Vec3.smul m.m4 q.q4))

def IsCentered {R : Type} [Add R] [Mul R] [OfNat R 0] (m : Masses4 R) (q : Config4 R) : Prop :=
  comVec m q = Vec3.zero

/-- Scalar moment of inertia I = sum_{i=1}^4 m_i ||q_i||^2. -/
def momentOfInertia {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : R :=
  m.m1 * q.q1.normSq + m.m2 * q.q2.normSq + m.m3 * q.q3.normSq + m.m4 * q.q4.normSq

def distSq {R : Type} [Add R] [Sub R] [Mul R] (u v : Vec3 R) : R :=
  (Vec3.sub u v).normSq

/-- Weighted mutual-distance numerator sum_{1 <= i < j <= 4} m_i m_j r_{ij}^2. -/
def mutualDistanceInertiaNum {R : Type} [Add R] [Sub R] [Mul R] (m : Masses4 R) (q : Config4 R) : R :=
  m.m1 * m.m2 * distSq q.q1 q.q2 +
  m.m1 * m.m3 * distSq q.q1 q.q3 +
  m.m1 * m.m4 * distSq q.q1 q.q4 +
  m.m2 * m.m3 * distSq q.q2 q.q3 +
  m.m2 * m.m4 * distSq q.q2 q.q4 +
  m.m3 * m.m4 * distSq q.q3 q.q4

/-- Mutual-distance expression (1/M) * sum_{1 <= i < j <= 4} m_i m_j r_{ij}^2. -/
def mutualDistanceInertia {R : Type} [Add R] [Sub R] [Mul R] [Div R]
    (m : Masses4 R) (q : Config4 R) : R :=
  mutualDistanceInertiaNum m q / m.totalMass

/-- 2T = sum_{i=1}^4 m_i ||v_i||^2. -/
def twiceKineticEnergy {R : Type} [Add R] [Mul R] (m : Masses4 R) (v : Config4 R) : R :=
  m.m1 * v.q1.normSq + m.m2 * v.q2.normSq + m.m3 * v.q3.normSq + m.m4 * v.q4.normSq

/-- Kinetic energy T = (1/2) sum_{i=1}^4 m_i ||v_i||^2. -/
def kineticEnergy {R : Type} [Add R] [Mul R] [Div R] [OfNat R 2]
    (m : Masses4 R) (v : Config4 R) : R :=
  twiceKineticEnergy m v / 2

/-- Virial inner product sum_{i=1}^4 m_i <q_i, v_i> (note I' = 2 * virialDot). -/
def virialDot {R : Type} [Add R] [Mul R] (m : Masses4 R) (q v : Config4 R) : R :=
  m.m1 * Vec3.dot q.q1 v.q1 + m.m2 * Vec3.dot q.q2 v.q2 +
  m.m3 * Vec3.dot q.q3 v.q3 + m.m4 * Vec3.dot q.q4 v.q4

/-- Total angular momentum L = sum_{i=1}^4 m_i (q_i x v_i). -/
def angularMomentum {R : Type} [Add R] [Sub R] [Mul R] (m : Masses4 R) (s : State4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 (Vec3.cross s.pos.q1 s.vel.q1))
              (Vec3.smul m.m2 (Vec3.cross s.pos.q2 s.vel.q2)))
    (Vec3.add (Vec3.smul m.m3 (Vec3.cross s.pos.q3 s.vel.q3))
              (Vec3.smul m.m4 (Vec3.cross s.pos.q4 s.vel.q4)))

/-- Explicit 6-tuple of pairwise Euclidean distances r_{ij} for 1 <= i < j <= 4. -/
structure PairDistances4 (R : Type) where
  r12 : R
  r13 : R
  r14 : R
  r23 : R
  r24 : R
  r34 : R
  deriving DecidableEq, Repr

def PairDistances4.MatchesConfig {R : Type} [Add R] [Sub R] [Mul R]
    (r : PairDistances4 R) (q : Config4 R) : Prop :=
  r.r12 * r.r12 = distSq q.q1 q.q2 ∧
  r.r13 * r.r13 = distSq q.q1 q.q3 ∧
  r.r14 * r.r14 = distSq q.q1 q.q4 ∧
  r.r23 * r.r23 = distSq q.q2 q.q3 ∧
  r.r24 * r.r24 = distSq q.q2 q.q4 ∧
  r.r34 * r.r34 = distSq q.q3 q.q4

def PairDistances4.AllNonzero {R : Type} [OfNat R 0] (r : PairDistances4 R) : Prop :=
  r.r12 ≠ 0 ∧ r.r13 ≠ 0 ∧ r.r14 ≠ 0 ∧ r.r23 ≠ 0 ∧ r.r24 ≠ 0 ∧ r.r34 ≠ 0

def PairDistances4.AllPositive {R : Type} [LT R] [OfNat R 0] (r : PairDistances4 R) : Prop :=
  0 < r.r12 ∧ 0 < r.r13 ∧ 0 < r.r14 ∧ 0 < r.r23 ∧ 0 < r.r24 ∧ 0 < r.r34

/-- Gravitational potential U = sum_{1 <= i < j <= 4} m_i m_j / r_{ij}. -/
def potentialEnergy {R : Type} [Add R] [Mul R] [Div R]
    (m : Masses4 R) (r : PairDistances4 R) : R :=
  m.m1 * m.m2 / r.r12 + m.m1 * m.m3 / r.r13 + m.m1 * m.m4 / r.r14 +
  m.m2 * m.m3 / r.r23 + m.m2 * m.m4 / r.r24 + m.m3 * m.m4 / r.r34

/-- Pairwise Newtonian gravitational acceleration vector m_j * (q_j - q_i) / r_{ij}^3. -/
def pairAccel {R : Type} [Sub R] [Mul R] [Div R] (mj : R) (qi qj : Vec3 R) (rij : R) : Vec3 R :=
  Vec3.smul (mj / (rij * rij * rij)) (Vec3.sub qj qi)

/-- Exact Newtonian 4-body acceleration field a_i = sum_{j != i} m_j (q_j - q_i) / r_{ij}^3. -/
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

-- ============================================================================
-- 3. Machine-Checked Algebraic Identities (ZERO `sorry`, ZERO Custom Axioms)
-- ============================================================================

/-- Unshifted mutual-distance inertia identity over ANY commutative ring:
    M * sum_{i=1}^4 m_i ||q_i||^2 = sum_{i<j} m_i m_j ||q_i - q_j||^2 + ||sum_i m_i q_i||^2. -/
theorem unshifted_mutual_distance_inertia_identity {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q : Config4 R) :
    m.totalMass * momentOfInertia m q =
      mutualDistanceInertiaNum m q + (comVec m q).normSq := by
  dsimp [Masses4.totalMass, momentOfInertia, mutualDistanceInertiaNum, comVec,
         distSq, Vec3.normSq, Vec3.dot, Vec3.add, Vec3.sub, Vec3.smul]
  grind

/-- Exact mutual-distance inertia identity under center-of-mass constraint sum m_i q_i = 0:
    I = (1/M) * sum_{1 <= i < j <= 4} m_i m_j r_{ij}^2. -/
theorem moment_of_inertia_eq_mutual_distance_sum {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R)
    (hM : m.totalMass ≠ 0) (hcom : IsCentered m q) :
    momentOfInertia m q = mutualDistanceInertia m q := by
  have h0 := unshifted_mutual_distance_inertia_identity m q
  have hcom_norm : (comVec m q).normSq = 0 := by
    rw [hcom]
    dsimp [Vec3.normSq, Vec3.dot, Vec3.zero]
    grind
  rw [hcom_norm] at h0
  dsimp [mutualDistanceInertia]
  grind

/-- Conservation core: total Newtonian internal force vanishes identically,
    sum_{i=1}^4 m_i a_i = 0. -/
theorem total_force_eq_zero {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) :
    comVec m (newtonAccel m q r) = Vec3.zero := by
  dsimp [comVec, newtonAccel, pairAccel, Vec3.add, Vec3.sub, Vec3.smul, Vec3.zero]
  cases q with | mk q1 q2 q3 q4 =>
  cases q1; cases q2; cases q3; cases q4
  congr 1 <;> grind

/-- Conservation core: total Newtonian internal torque vanishes identically,
    sum_{i=1}^4 m_i (q_i x a_i) = 0. -/
theorem total_torque_eq_zero {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) :
    angularMomentum m ⟨q, newtonAccel m q r⟩ = Vec3.zero := by
  dsimp [angularMomentum, newtonAccel, pairAccel, Vec3.add, Vec3.sub, Vec3.smul, Vec3.cross, Vec3.zero]
  cases q with | mk q1 q2 q3 q4 =>
  cases q1; cases q2; cases q3; cases q4
  congr 1 <;> grind

private theorem pair_virial_term {R : Type} [Lean.Grind.Field R]
    (mi mj rij : R) (qi qj : Vec3 R)
    (hr_ne : rij ≠ 0) (hr_sq : rij * rij = distSq qi qj) :
    mi * Vec3.dot qi (pairAccel mj qi qj rij) +
    mj * Vec3.dot qj (pairAccel mi qj qi rij) = -(mi * mj / rij) := by
  have h1 : mi * Vec3.dot qi (pairAccel mj qi qj rij) +
            mj * Vec3.dot qj (pairAccel mi qj qi rij) =
            -(mi * mj * distSq qi qj / (rij * rij * rij)) := by
    dsimp [pairAccel, distSq, Vec3.normSq, Vec3.dot, Vec3.sub, Vec3.smul]
    grind
  rw [h1, ← hr_sq]
  grind

/-- Algebraic core of Lagrange-Jacobi: sum_{i=1}^4 m_i <q_i, a_i> = -U(q). -/
theorem virial_force_sum_eq_neg_potential {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R)
    (hr_ne : r.AllNonzero) (hr_eq : r.MatchesConfig q) :
    virialDot m q (newtonAccel m q r) = -potentialEnergy m r := by
  rcases hr_ne with ⟨h12n, h13n, h14n, h23n, h24n, h34n⟩
  rcases hr_eq with ⟨h12s, h13s, h14s, h23s, h24s, h34s⟩
  have t12 := pair_virial_term m.m1 m.m2 r.r12 q.q1 q.q2 h12n h12s
  have t13 := pair_virial_term m.m1 m.m3 r.r13 q.q1 q.q3 h13n h13s
  have t14 := pair_virial_term m.m1 m.m4 r.r14 q.q1 q.q4 h14n h14s
  have t23 := pair_virial_term m.m2 m.m3 r.r23 q.q2 q.q3 h23n h23s
  have t24 := pair_virial_term m.m2 m.m4 r.r24 q.q2 q.q4 h24n h24s
  have t34 := pair_virial_term m.m3 m.m4 r.r34 q.q3 q.q4 h34n h34s
  have hsplit : virialDot m q (newtonAccel m q r) =
      (m.m1 * Vec3.dot q.q1 (pairAccel m.m2 q.q1 q.q2 r.r12) +
       m.m2 * Vec3.dot q.q2 (pairAccel m.m1 q.q2 q.q1 r.r12)) +
      (m.m1 * Vec3.dot q.q1 (pairAccel m.m3 q.q1 q.q3 r.r13) +
       m.m3 * Vec3.dot q.q3 (pairAccel m.m1 q.q3 q.q1 r.r13)) +
      (m.m1 * Vec3.dot q.q1 (pairAccel m.m4 q.q1 q.q4 r.r14) +
       m.m4 * Vec3.dot q.q4 (pairAccel m.m1 q.q4 q.q1 r.r14)) +
      (m.m2 * Vec3.dot q.q2 (pairAccel m.m3 q.q2 q.q3 r.r23) +
       m.m3 * Vec3.dot q.q3 (pairAccel m.m2 q.q3 q.q2 r.r23)) +
      (m.m2 * Vec3.dot q.q2 (pairAccel m.m4 q.q2 q.q4 r.r24) +
       m.m4 * Vec3.dot q.q4 (pairAccel m.m2 q.q4 q.q2 r.r24)) +
      (m.m3 * Vec3.dot q.q3 (pairAccel m.m4 q.q3 q.q4 r.r34) +
       m.m4 * Vec3.dot q.q4 (pairAccel m.m3 q.q4 q.q3 r.r34)) := by
    dsimp [virialDot, newtonAccel, Vec3.dot, Vec3.add]
    grind
  rw [hsplit, t12, t13, t14, t23, t24, t34]
  dsimp [potentialEnergy]
  grind

/-- Cosine-law core of Albouy-Chenciner mutual-distance equations over any commutative ring:
    2 <q_i - q_j, q_k - q_i> = ||q_j - q_k||^2 - ||q_i - q_j||^2 - ||q_i - q_k||^2. -/
theorem albouy_chenciner_cosine_law {R : Type} [Lean.Grind.CommRing R]
    (qi qj qk : Vec3 R) :
    2 * Vec3.dot (Vec3.sub qi qj) (Vec3.sub qk qi) =
      distSq qj qk - distSq qi qj - distSq qi qk := by
  dsimp [distSq, Vec3.normSq, Vec3.dot, Vec3.sub]
  grind

/-- Vector triple-product identity for rigid rotation: <w, q x (w x q)> = ||w x q||^2. -/
theorem dot_cross_cross_eq_normSq {R : Type} [Lean.Grind.CommRing R] (w q : Vec3 R) :
    Vec3.dot w (Vec3.cross q (Vec3.cross w q)) = (Vec3.cross w q).normSq := by
  dsimp [Vec3.normSq, Vec3.dot, Vec3.cross]
  grind

/-- Orthogonality of rigid-rotation velocity to displacement: <u, w x u> = 0. -/
theorem dot_self_cross_eq_zero {R : Type} [Lean.Grind.CommRing R] (w u : Vec3 R) :
    Vec3.dot u (Vec3.cross w u) = 0 := by
  dsimp [Vec3.dot, Vec3.cross]
  grind

/-- Exact identity on any rigidly rotating configuration v_i = w x q_i:
    <w, L> = sum_{i=1}^4 m_i ||v_i||^2 = 2T. -/
theorem rigid_rotation_angmom_dot_omega {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q : Config4 R) (w : Vec3 R) :
    let v : Config4 R := ⟨Vec3.cross w q.q1, Vec3.cross w q.q2,
                          Vec3.cross w q.q3, Vec3.cross w q.q4⟩
    Vec3.dot w (angularMomentum m ⟨q, v⟩) = twiceKineticEnergy m v := by
  dsimp [angularMomentum, twiceKineticEnergy, Vec3.normSq, Vec3.dot, Vec3.cross, Vec3.add, Vec3.smul]
  grind

-- ============================================================================
-- 4. Minimal Typeclass Interface for Real 1D Calculus (Zero Global Axioms)
-- ============================================================================

/-- Parametric typeclass packaging 1D differentiation on an ordered field R.
    Keeps this standalone file free of global `axiom`s and directly instantiable
    by Mathlib's `Real` + `HasDerivAt`. -/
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
  hasDerivAt_congr_open : ∀ {f g : R → R} {f' a b t : R},
    a < t → t < b →
    (∀ s, a < s → s < b → f s = g s) →
    HasDerivAt f f' t → HasDerivAt g f' t
  hasDerivAt_unique : ∀ {f : R → R} {d1 d2 t : R},
    HasDerivAt f d1 t → HasDerivAt f d2 t → d1 = d2

section Calculus

variable {R : Type} [Lean.Grind.Field R] [LE R] [LT R]
  [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R]

def OpenInterval (a b : R) (t : R) : Prop :=
  a < t ∧ t < b

def Vec3HasDerivAt (f : R → Vec3 R) (df : Vec3 R) (t : R) : Prop :=
  RealCalculus.HasDerivAt (fun s => (f s).x) df.x t ∧
  RealCalculus.HasDerivAt (fun s => (f s).y) df.y t ∧
  RealCalculus.HasDerivAt (fun s => (f s).z) df.z t

def Config4HasDerivAt (f : R → Config4 R) (df : Config4 R) (t : R) : Prop :=
  Vec3HasDerivAt (fun s => (f s).q1) df.q1 t ∧
  Vec3HasDerivAt (fun s => (f s).q2) df.q2 t ∧
  Vec3HasDerivAt (fun s => (f s).q3) df.q3 t ∧
  Vec3HasDerivAt (fun s => (f s).q4) df.q4 t

private theorem hasDerivAt_const_mul {f : R → R} {f' c t : R}
    (hf : RealCalculus.HasDerivAt f f' t) :
    RealCalculus.HasDerivAt (fun s => c * f s) (c * f') t := by
  have h := RealCalculus.hasDerivAt_mul (RealCalculus.hasDerivAt_const c t) hf
  have hval : (0 : R) * f t + c * f' = c * f' := by grind
  rw [hval] at h
  exact h

private theorem hasDerivAt_vec3_dot {u v : R → Vec3 R} {du dv : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) (hv : Vec3HasDerivAt v dv t) :
    RealCalculus.HasDerivAt (fun s => Vec3.dot (u s) (v s))
      (Vec3.dot du (v t) + Vec3.dot (u t) dv) t := by
  rcases hu with ⟨hux, huy, huz⟩
  rcases hv with ⟨hvx, hvy, hvz⟩
  have hx := RealCalculus.hasDerivAt_mul hux hvx
  have hy := RealCalculus.hasDerivAt_mul huy hvy
  have hz := RealCalculus.hasDerivAt_mul huz hvz
  have hsum := RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_add hx hy) hz
  have hval :
      (du.x * (v t).x + (u t).x * dv.x) +
      (du.y * (v t).y + (u t).y * dv.y) +
      (du.z * (v t).z + (u t).z * dv.z) =
      Vec3.dot du (v t) + Vec3.dot (u t) dv := by
    dsimp [Vec3.dot]
    grind
  rw [hval] at hsum
  exact hsum

private theorem hasDerivAt_vec3_normSq {u : R → Vec3 R} {du : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) :
    RealCalculus.HasDerivAt (fun s => (u s).normSq) (2 * Vec3.dot (u t) du) t := by
  have h := hasDerivAt_vec3_dot hu hu
  have hval : Vec3.dot du (u t) + Vec3.dot (u t) du = 2 * Vec3.dot (u t) du := by
    dsimp [Vec3.dot]
    grind
  rw [hval] at h
  exact h

private theorem hasDerivAt_vec3_sub {u v : R → Vec3 R} {du dv : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) (hv : Vec3HasDerivAt v dv t) :
    Vec3HasDerivAt (fun s => Vec3.sub (u s) (v s)) (Vec3.sub du dv) t := by
  rcases hu with ⟨hux, huy, huz⟩
  rcases hv with ⟨hvx, hvy, hvz⟩
  exact ⟨RealCalculus.hasDerivAt_sub hux hvx,
         RealCalculus.hasDerivAt_sub huy hvy,
         RealCalculus.hasDerivAt_sub huz hvz⟩

private theorem pos_ne_zero {x : R} (hx : (0 : R) < x) : x ≠ 0 := by
  intro heq
  rw [heq] at hx
  have h := (RealCalculus.lt_iff_le_not_le (0 : R) 0).mp hx
  exact h.2 h.1

private theorem lt_trans_R {x y z : R} (hxy : x < y) (hyz : y < z) : x < z := by
  have h1 := (RealCalculus.lt_iff_le_not_le x y).mp hxy
  have h2 := (RealCalculus.lt_iff_le_not_le y z).mp hyz
  apply (RealCalculus.lt_iff_le_not_le x z).mpr
  refine ⟨Std.IsPreorder.le_trans x y z h1.1 h2.1, ?_⟩
  intro hzx
  exact h1.2 (Std.IsPreorder.le_trans y z x h2.1 hzx)

private theorem add_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x + y := by
  have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) x).mp hx
  have hle : y ≤ x + y := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff y).mp h1.1
    have h0y : (0 : R) + y = y := by grind
    rw [h0y] at this
    exact this
  have hlt : y < x + y := by
    apply (RealCalculus.lt_iff_le_not_le y (x + y)).mpr
    refine ⟨hle, ?_⟩
    intro hge
    have hge' : x + y ≤ (0 : R) + y := by
      have h0y : (0 : R) + y = y := by grind
      exact h0y.symm ▸ hge
    exact h1.2 ((Lean.Grind.OrderedAdd.add_le_left_iff y).mpr hge')
  exact lt_trans_R hy hlt

omit [RealCalculus R] in
private theorem mul_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x * y := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hx hy
  have h0 : (0 : R) * y = 0 := by grind
  rw [h0] at h
  exact h

private theorem inv_pos_R {x : R} (hx : (0 : R) < x) : (0 : R) < x⁻¹ := by
  have hne : x ≠ 0 := pos_ne_zero hx
  have h01 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have htot := Std.IsLinearPreorder.le_total (0 : R) x⁻¹
  rcases htot with hle | hge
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
      have hcontr := lt_trans_R h01 hmul
      have hlt0 := (RealCalculus.lt_iff_le_not_le (0 : R) 0).mp hcontr
      exact hlt0.2 hlt0.1
    · have h1 : x * x⁻¹ = 1 := Lean.Grind.Field.mul_inv_cancel hne
      rw [heq] at h1
      have h00 : x * (0 : R) = 0 := by grind
      rw [h00] at h1
      exact Lean.Grind.Field.zero_ne_one h1

private theorem div_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x / y := by
  rw [Lean.Grind.Field.div_eq_mul_inv]
  exact mul_pos_R hx (inv_pos_R hy)

private theorem potentialEnergy_pos (m : Masses4 R) (r : PairDistances4 R)
    (hm : m.AllPositive) (hr : r.AllPositive) :
    (0 : R) < potentialEnergy m r := by
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  rcases hr with ⟨hr12, hr13, hr14, hr23, hr24, hr34⟩
  dsimp [potentialEnergy]
  have t12 := div_pos_R (mul_pos_R hm1 hm2) hr12
  have t13 := div_pos_R (mul_pos_R hm1 hm3) hr13
  have t14 := div_pos_R (mul_pos_R hm1 hm4) hr14
  have t23 := div_pos_R (mul_pos_R hm2 hm3) hr23
  have t24 := div_pos_R (mul_pos_R hm2 hm4) hr24
  have t34 := div_pos_R (mul_pos_R hm3 hm4) hr34
  exact add_pos_R (add_pos_R (add_pos_R (add_pos_R (add_pos_R t12 t13) t14) t23) t24) t34

-- ============================================================================
-- 5. Classical Collision-Free Newtonian 4-Body Solution & Lagrange-Jacobi Proof
-- ============================================================================

/-- Classical C^2 collision-free centered solution of the 3D Newtonian 4-body problem
    on a nonempty open interval J = (a, b). -/
structure NewtonianSolution4 (m : Masses4 R) (a b : R) where
  pos : R → Config4 R
  vel : R → Config4 R
  acc : R → Config4 R
  dist : R → PairDistances4 R
  interval_nonempty : a < b
  masses_pos : m.AllPositive
  dist_pos : ∀ t, OpenInterval a b t → (dist t).AllPositive
  dist_matches : ∀ t, OpenInterval a b t → (dist t).MatchesConfig (pos t)
  centered : ∀ t, OpenInterval a b t → IsCentered m (pos t)
  deriv_pos : ∀ t, OpenInterval a b t → Config4HasDerivAt pos (vel t) t
  deriv_vel : ∀ t, OpenInterval a b t → Config4HasDerivAt vel (acc t) t
  newton_eq : ∀ t, OpenInterval a b t → acc t = newtonAccel m (pos t) (dist t)

/-- First derivative of scalar moment of inertia: I'(t) = 2 * sum_i m_i <q_i(t), v_i(t)>. -/
theorem lagrange_jacobi_first_deriv {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    RealCalculus.HasDerivAt (fun s => momentOfInertia m (sol.pos s))
      (2 * virialDot m (sol.pos t) (sol.vel t)) t := by
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  have d1 := hasDerivAt_const_mul (c := m.m1) (hasDerivAt_vec3_normSq hq1)
  have d2 := hasDerivAt_const_mul (c := m.m2) (hasDerivAt_vec3_normSq hq2)
  have d3 := hasDerivAt_const_mul (c := m.m3) (hasDerivAt_vec3_normSq hq3)
  have d4 := hasDerivAt_const_mul (c := m.m4) (hasDerivAt_vec3_normSq hq4)
  have hsum := RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_add d1 d2) d3) d4
  have hval :
      m.m1 * (2 * Vec3.dot (sol.pos t).q1 (sol.vel t).q1) +
      m.m2 * (2 * Vec3.dot (sol.pos t).q2 (sol.vel t).q2) +
      m.m3 * (2 * Vec3.dot (sol.pos t).q3 (sol.vel t).q3) +
      m.m4 * (2 * Vec3.dot (sol.pos t).q4 (sol.vel t).q4) =
      2 * virialDot m (sol.pos t) (sol.vel t) := by
    dsimp [virialDot]
    grind
  rw [hval] at hsum
  exact hsum

/-- Full Lagrange-Jacobi identity:
    I''(t) = 2 * (2 T(t) - U(t)) = 2 * (twiceKineticEnergy(t) - potentialEnergy(t)). -/
theorem lagrange_jacobi_second_deriv {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    RealCalculus.HasDerivAt (fun s => 2 * virialDot m (sol.pos s) (sol.vel s))
      (2 * (twiceKineticEnergy m (sol.vel t) - potentialEnergy m (sol.dist t))) t := by
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  rcases sol.deriv_vel t ht with ⟨hv1, hv2, hv3, hv4⟩
  have d1 := hasDerivAt_const_mul (c := m.m1) (hasDerivAt_vec3_dot hq1 hv1)
  have d2 := hasDerivAt_const_mul (c := m.m2) (hasDerivAt_vec3_dot hq2 hv2)
  have d3 := hasDerivAt_const_mul (c := m.m3) (hasDerivAt_vec3_dot hq3 hv3)
  have d4 := hasDerivAt_const_mul (c := m.m4) (hasDerivAt_vec3_dot hq4 hv4)
  have hsum := hasDerivAt_const_mul (c := (2 : R))
    (RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_add d1 d2) d3) d4)
  rcases sol.dist_pos t ht with ⟨h12, h13, h14, h23, h24, h34⟩
  have hr_ne : (sol.dist t).AllNonzero :=
    ⟨pos_ne_zero h12, pos_ne_zero h13, pos_ne_zero h14,
     pos_ne_zero h23, pos_ne_zero h24, pos_ne_zero h34⟩
  have hvir := virial_force_sum_eq_neg_potential m (sol.pos t) (sol.dist t)
    hr_ne (sol.dist_matches t ht)
  have hacc := sol.newton_eq t ht
  have hval :
      2 * (m.m1 * (Vec3.dot (sol.vel t).q1 (sol.vel t).q1 + Vec3.dot (sol.pos t).q1 (sol.acc t).q1) +
           m.m2 * (Vec3.dot (sol.vel t).q2 (sol.vel t).q2 + Vec3.dot (sol.pos t).q2 (sol.acc t).q2) +
           m.m3 * (Vec3.dot (sol.vel t).q3 (sol.vel t).q3 + Vec3.dot (sol.pos t).q3 (sol.acc t).q3) +
           m.m4 * (Vec3.dot (sol.vel t).q4 (sol.vel t).q4 + Vec3.dot (sol.pos t).q4 (sol.acc t).q4)) =
      2 * (twiceKineticEnergy m (sol.vel t) + virialDot m (sol.pos t) (sol.acc t)) := by
    dsimp [twiceKineticEnergy, virialDot, Vec3.normSq]
    grind
  rw [hval, hacc, hvir] at hsum
  have hsub :
      2 * (twiceKineticEnergy m (sol.vel t) + -potentialEnergy m (sol.dist t)) =
      2 * (twiceKineticEnergy m (sol.vel t) - potentialEnergy m (sol.dist t)) := by
    grind
  rw [hsub] at hsum
  exact hsum

/-- If scalar moment of inertia I(t) is constant on J, then 2 T(t) = U(t) for all t in J. -/
theorem constant_inertia_implies_virial {m : Masses4 R} {a b I0 : R}
    (sol : NewtonianSolution4 m a b)
    (hconst : ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0)
    {t : R} (ht : OpenInterval a b t) :
    twiceKineticEnergy m (sol.vel t) = potentialEnergy m (sol.dist t) := by
  have hI'_zero : ∀ s, OpenInterval a b s → 2 * virialDot m (sol.pos s) (sol.vel s) = 0 := by
    intro s hs
    have hd_const := RealCalculus.hasDerivAt_congr_open hs.1 hs.2
      (fun u hua hub => (hconst u ⟨hua, hub⟩).symm)
      (RealCalculus.hasDerivAt_const I0 s)
    have hd_lj := lagrange_jacobi_first_deriv sol hs
    exact RealCalculus.hasDerivAt_unique hd_lj hd_const
  have hd2_zero := RealCalculus.hasDerivAt_congr_open ht.1 ht.2
    (fun u hua hub => (hI'_zero u ⟨hua, hub⟩).symm)
    (RealCalculus.hasDerivAt_const 0 t)
  have hd2_lj := lagrange_jacobi_second_deriv sol ht
  have heq := RealCalculus.hasDerivAt_unique hd2_lj hd2_zero
  have h2ne : (2 : R) ≠ 0 := by
    have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
    have h2pos : (0 : R) < 2 := by
      have h := add_pos_R h1 h1
      have h11 : (1 : R) + 1 = 2 := by grind
      rw [h11] at h
      exact h
    exact pos_ne_zero h2pos
  grind

-- ============================================================================
-- 6. Relative Equilibrium & Exact Frozen Spatial 4-Body Saari Conjecture
-- ============================================================================

/-- Rigid planar rotation (relative equilibrium) in R^3:
    there exists a constant angular velocity vector w in R^3 such that
    all bodies remain in the plane orthogonal to w (<w, q_i(t)> = 0) and
    rotate rigidly with v_i(t) = w x q_i(t) and a_i(t) = w x v_i(t). -/
def IsRelativeEquilibrium {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) : Prop :=
  ∃ w : Vec3 R, ∀ t, OpenInterval a b t →
    (Vec3.dot w (sol.pos t).q1 = 0 ∧
     Vec3.dot w (sol.pos t).q2 = 0 ∧
     Vec3.dot w (sol.pos t).q3 = 0 ∧
     Vec3.dot w (sol.pos t).q4 = 0) ∧
    (sol.vel t).q1 = Vec3.cross w (sol.pos t).q1 ∧
    (sol.vel t).q2 = Vec3.cross w (sol.pos t).q2 ∧
    (sol.vel t).q3 = Vec3.cross w (sol.pos t).q3 ∧
    (sol.vel t).q4 = Vec3.cross w (sol.pos t).q4 ∧
    (sol.acc t).q1 = Vec3.cross w (sol.vel t).q1 ∧
    (sol.acc t).q2 = Vec3.cross w (sol.vel t).q2 ∧
    (sol.acc t).q3 = Vec3.cross w (sol.vel t).q3 ∧
    (sol.acc t).q4 = Vec3.cross w (sol.vel t).q4

/-- Every relative equilibrium has zero time-derivative of every squared mutual distance
    (so every r_{ij}(t) is constant on J). -/
theorem relative_equilibrium_pair_distSq_deriv_zero {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) (hre : IsRelativeEquilibrium sol)
    {t : R} (ht : OpenInterval a b t) :
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q1 (sol.pos s).q2) 0 t ∧
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q1 (sol.pos s).q3) 0 t ∧
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q1 (sol.pos s).q4) 0 t ∧
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q2 (sol.pos s).q3) 0 t ∧
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q2 (sol.pos s).q4) 0 t ∧
    RealCalculus.HasDerivAt (fun s => distSq (sol.pos s).q3 (sol.pos s).q4) 0 t := by
  rcases hre with ⟨w, hw⟩
  rcases hw t ht with ⟨_, hv1, hv2, hv3, hv4, _, _, _, _⟩
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  have pair_zero : ∀ {f g : R → Vec3 R} {df dg : Vec3 R},
      Vec3HasDerivAt f df t → Vec3HasDerivAt g dg t →
      df = Vec3.cross w (f t) → dg = Vec3.cross w (g t) →
      RealCalculus.HasDerivAt (fun s => distSq (f s) (g s)) 0 t := by
    intro f g df dg hf hg hdf hdg
    have hsub := hasDerivAt_vec3_sub hf hg
    have hnorm := hasDerivAt_vec3_normSq hsub
    have hzero : 2 * Vec3.dot (Vec3.sub (f t) (g t)) (Vec3.sub df dg) = 0 := by
      rw [hdf, hdg]
      dsimp [Vec3.dot, Vec3.sub, Vec3.cross]
      grind
    rw [hzero] at hnorm
    exact hnorm
  exact ⟨pair_zero hq1 hq2 hv1 hv2,
         pair_zero hq1 hq3 hv1 hv3,
         pair_zero hq1 hq4 hv1 hv4,
         pair_zero hq2 hq3 hv2 hv3,
         pair_zero hq2 hq4 hv2 hv4,
         pair_zero hq3 hq4 hv3 hv4⟩

/-- EXACT FROZEN STATEMENT — Front 2 (M2): Spatial 4-Body Saari Conjecture in R^3
    (Arbitrary Positive Masses). -/
def Spatial4BodySaariConjecture (R : Type) [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R] : Prop :=
  ∀ (m : Masses4 R) (a b : R) (sol : NewtonianSolution4 m a b),
    (∃ I0 : R, ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0) →
    IsRelativeEquilibrium sol

/-- EXACT SCOPED STATEMENT — Critical Bridge #1 (Zero Angular Momentum L = 0):
    NO collision-free spatial 4-body solution with L(t) = 0 can have constant I(t). -/
def Spatial4BodySaariConjecture_ZeroAngMom (R : Type) [Lean.Grind.Field R] [LE R] [LT R]
    [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] [RealCalculus R] : Prop :=
  ∀ (m : Masses4 R) (a b : R) (sol : NewtonianSolution4 m a b),
    (∀ t, OpenInterval a b t → angularMomentum m ⟨sol.pos t, sol.vel t⟩ = Vec3.zero) →
    ¬ (∃ I0 : R, ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0)

/-- Machine-checked implication: Full Spatial 4-Body Saari implies the L = 0
    non-existence theorem (via <w, L> = 2T = U > 0!). -/
theorem saari_implies_zero_angmom_nonexistence :
    Spatial4BodySaariConjecture R → Spatial4BodySaariConjecture_ZeroAngMom R := by
  intro hsaari m a b sol hL hconst
  have hre : IsRelativeEquilibrium sol := hsaari m a b sol hconst
  -- Pick the midpoint t0 = (a + b) / 2 in (a, b)
  have h2pos : (0 : R) < 2 := by
    have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
    have h := add_pos_R h1 h1
    have h11 : (1 : R) + 1 = 2 := by grind
    rw [h11] at h
    exact h
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero h2pos
  have hinv2_pos : (0 : R) < (2 : R)⁻¹ := inv_pos_R h2pos
  let t0 : R := (a + b) / 2
  have hab : a < b := sol.interval_nonempty
  have hba : (0 : R) < b - a := by
    have h1 := (RealCalculus.lt_iff_le_not_le a b).mp hab
    apply (RealCalculus.lt_iff_le_not_le (0 : R) (b - a)).mpr
    constructor
    · have := (Lean.Grind.OrderedAdd.add_le_left_iff (-a)).mp h1.1
      have haa : a + -a = 0 := by grind
      have hba' : b + -a = b - a := by grind
      rw [haa, hba'] at this
      exact this
    · intro hle
      have := (Lean.Grind.OrderedAdd.add_le_left_iff a).mp hle
      have hba' : b - a + a = b := by grind
      have h0a : (0 : R) + a = a := by grind
      rw [hba', h0a] at this
      exact h1.2 this
  have hhalf : (0 : R) < (b - a) * (2 : R)⁻¹ := mul_pos_R hba hinv2_pos
  have ht0_left : a < t0 := by
    have hdiff : t0 = a + (b - a) * (2 : R)⁻¹ := by
      dsimp [t0]
      grind
    rw [hdiff]
    have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) ((b - a) * (2 : R)⁻¹)).mp hhalf
    apply (RealCalculus.lt_iff_le_not_le a (a + (b - a) * (2 : R)⁻¹)).mpr
    constructor
    · have := (Lean.Grind.OrderedAdd.add_le_left_iff a).mp h1.1
      have h0a : (0 : R) + a = a := by grind
      have hcomm : (b - a) * (2 : R)⁻¹ + a = a + (b - a) * (2 : R)⁻¹ := by grind
      rw [h0a, hcomm] at this
      exact this
    · intro hge
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-a)).mp hge
      have hL1 : a + (b - a) * (2 : R)⁻¹ + -a = (b - a) * (2 : R)⁻¹ := by grind
      have hR1 : a + -a = 0 := by grind
      rw [hL1, hR1] at this
      exact h1.2 this
  have ht0_right : t0 < b := by
    have hdiff : b = t0 + (b - a) * (2 : R)⁻¹ := by
      dsimp [t0]
      grind
    rw [hdiff]
    have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) ((b - a) * (2 : R)⁻¹)).mp hhalf
    apply (RealCalculus.lt_iff_le_not_le t0 (t0 + (b - a) * (2 : R)⁻¹)).mpr
    constructor
    · have := (Lean.Grind.OrderedAdd.add_le_left_iff t0).mp h1.1
      have h0t : (0 : R) + t0 = t0 := by grind
      have hcomm : (b - a) * (2 : R)⁻¹ + t0 = t0 + (b - a) * (2 : R)⁻¹ := by grind
      rw [h0t, hcomm] at this
      exact this
    · intro hge
      have := (Lean.Grind.OrderedAdd.add_le_left_iff (-t0)).mp hge
      have hL1 : t0 + (b - a) * (2 : R)⁻¹ + -t0 = (b - a) * (2 : R)⁻¹ := by grind
      have hR1 : t0 + -t0 = 0 := by grind
      rw [hL1, hR1] at this
      exact h1.2 this
  have ht0 : OpenInterval a b t0 := ⟨ht0_left, ht0_right⟩
  rcases hconst with ⟨I0, hI0⟩
  have hvir : twiceKineticEnergy m (sol.vel t0) = potentialEnergy m (sol.dist t0) :=
    constant_inertia_implies_virial sol hI0 ht0
  have hUpos : (0 : R) < potentialEnergy m (sol.dist t0) :=
    potentialEnergy_pos m (sol.dist t0) sol.masses_pos (sol.dist_pos t0 ht0)
  rcases hre with ⟨w, hw⟩
  rcases hw t0 ht0 with ⟨_, hv1, hv2, hv3, hv4, _, _, _, _⟩
  have hvel_eq : sol.vel t0 =
      ⟨Vec3.cross w (sol.pos t0).q1, Vec3.cross w (sol.pos t0).q2,
       Vec3.cross w (sol.pos t0).q3, Vec3.cross w (sol.pos t0).q4⟩ := by
    cases hvt : sol.vel t0
    simp only [hvt] at hv1 hv2 hv3 hv4
    rw [hv1, hv2, hv3, hv4]
  have hdot := rigid_rotation_angmom_dot_omega m (sol.pos t0) w
  dsimp only at hdot
  rw [← hvel_eq] at hdot
  have hL0 : angularMomentum m ⟨sol.pos t0, sol.vel t0⟩ = Vec3.zero := hL t0 ht0
  rw [hL0] at hdot
  have hdot0 : Vec3.dot w Vec3.zero = 0 := by
    dsimp [Vec3.dot, Vec3.zero]
    grind
  rw [hdot0] at hdot
  have hUzero : potentialEnergy m (sol.dist t0) = 0 := by
    rw [← hvir, ← hdot]
  rw [hUzero] at hUpos
  have hbad := (RealCalculus.lt_iff_le_not_le (0 : R) 0).mp hUpos
  exact hbad.2 hbad.1

end Calculus

-- ============================================================================
-- 7. Concrete Integer Instantiation Sanity Check (Non-Vacuity & Non-Orthogonal Tet)
-- ============================================================================

def sampleMasses : Masses4 Int := ⟨1, 2, 3, 5⟩

/-- Exact non-orthogonal integer-distance 3D tetrahedron with distances (12, 55, 29, 65, 37, 62). -/
def sampleTetInt : Config4 Int :=
  ⟨⟨0, 0, 0⟩, ⟨12, 0, 0⟩, ⟨-44, 33, 0⟩, ⟨-16, -21, 12⟩⟩

theorem sampleTet_distances_exact :
    distSq sampleTetInt.q1 sampleTetInt.q2 = 12 * 12 ∧
    distSq sampleTetInt.q1 sampleTetInt.q3 = 55 * 55 ∧
    distSq sampleTetInt.q1 sampleTetInt.q4 = 29 * 29 ∧
    distSq sampleTetInt.q2 sampleTetInt.q3 = 65 * 65 ∧
    distSq sampleTetInt.q2 sampleTetInt.q4 = 37 * 37 ∧
    distSq sampleTetInt.q3 sampleTetInt.q4 = 62 * 62 := by
  decide

theorem sampleTet_unshifted_inertia_check :
    sampleMasses.totalMass * momentOfInertia sampleMasses sampleTetInt =
      mutualDistanceInertiaNum sampleMasses sampleTetInt +
      (comVec sampleMasses sampleTetInt).normSq :=
  unshifted_mutual_distance_inertia_identity sampleMasses sampleTetInt

-- ============================================================================
-- 8. Axiom Audit Receipts (Must report zero `sorryAx` and zero custom axioms)
-- ============================================================================

#print axioms unshifted_mutual_distance_inertia_identity
#print axioms moment_of_inertia_eq_mutual_distance_sum
#print axioms total_force_eq_zero
#print axioms total_torque_eq_zero
#print axioms virial_force_sum_eq_neg_potential
#print axioms albouy_chenciner_cosine_law
#print axioms rigid_rotation_angmom_dot_omega
#print axioms lagrange_jacobi_first_deriv
#print axioms lagrange_jacobi_second_deriv
#print axioms constant_inertia_implies_virial
#print axioms relative_equilibrium_pair_distSq_deriv_zero
#print axioms saari_implies_zero_angmom_nonexistence

end Spatial4BodySaari
