/-
Cleanroom Independent Verifier — Seat 5 (Front 2 / M2, Wave 2)
Standalone Lean 4.37.1 Formalization & Machine-Checked Proofs of Wave-2 Spatial 4-Body Theorems:
  (a) Exact Regular-Tetrahedron 4th-Order Obstruction (arbitrary positive masses, arbitrary L)
  (b) Exact L = 0 Inertia-Tensor Non-Stationarity (J' + L_mat = 2 sum m_i q_i v_i^T => J' != 0)
  (c) Exact Tumbling-Coplanar Fundamental Identities (OB-4: n x L + J n' = 0 & 2 n'.v_i + n''.q_i = 0)
  (d) Exact L = 0 Vertical-Velocity Coplanarity Law (C_{v,z} = L_x = L_y = 0 <-> m_i w_i = alpha Delta_i)
  (e) Bonus: Exact Algebraic Core of the Vol^(1/3) Universal Curvature Identity

Zero external dependencies (pure Lean 4.37.1 core). Zero `sorry`. Zero warnings. Zero custom global `axiom`s.
Strict Cleanroom Isolation: Derived solely from CHARTER.md, Seat-5 Wave-1 codebase, and Newtonian mechanics.
-/

set_option autoImplicit false

namespace Spatial4BodySaariW2

-- ============================================================================
-- 1. Core 3D Vectors, 3x3 Matrices, 4-Body Masses, Configurations, and States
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

/-- Outer product u * v^T in R^(3x3). -/
def outer {R : Type} [Mul R] (u v : Vec3 R) : Mat3 R :=
  ⟨u.x * v.x, u.x * v.y, u.x * v.z,
   u.y * v.x, u.y * v.y, u.y * v.z,
   u.z * v.x, u.z * v.y, u.z * v.z⟩

/-- Matrix with columns c1, c2, c3. -/
def ofCols {R : Type} (c1 c2 c3 : Vec3 R) : Mat3 R :=
  ⟨c1.x, c2.x, c3.x,
   c1.y, c2.y, c3.y,
   c1.z, c2.z, c3.z⟩

/-- Matrix with rows r1, r2, r3. -/
def ofRows {R : Type} (r1 r2 r3 : Vec3 R) : Mat3 R :=
  ⟨r1.x, r1.y, r1.z,
   r2.x, r2.y, r2.z,
   r3.x, r3.y, r3.z⟩

def trace {R : Type} [Add R] (A : Mat3 R) : R :=
  A.a11 + A.a22 + A.a33

def frobNormSq {R : Type} [Add R] [Mul R] (A : Mat3 R) : R :=
  A.a11 * A.a11 + A.a12 * A.a12 + A.a13 * A.a13 +
  A.a21 * A.a21 + A.a22 * A.a22 + A.a23 * A.a23 +
  A.a31 * A.a31 + A.a32 * A.a32 + A.a33 * A.a33

def det {R : Type} [Add R] [Sub R] [Mul R] (A : Mat3 R) : R :=
  A.a11 * (A.a22 * A.a33 - A.a23 * A.a32) -
  A.a12 * (A.a21 * A.a33 - A.a23 * A.a31) +
  A.a13 * (A.a21 * A.a32 - A.a22 * A.a31)

def adj {R : Type} [Sub R] [Mul R] (A : Mat3 R) : Mat3 R :=
  ⟨A.a22 * A.a33 - A.a23 * A.a32, A.a13 * A.a32 - A.a12 * A.a33, A.a12 * A.a23 - A.a13 * A.a22,
   A.a23 * A.a31 - A.a21 * A.a33, A.a11 * A.a33 - A.a13 * A.a31, A.a13 * A.a21 - A.a11 * A.a23,
   A.a21 * A.a32 - A.a22 * A.a31, A.a12 * A.a31 - A.a11 * A.a32, A.a11 * A.a22 - A.a12 * A.a21⟩

theorem adj_mul_self {R : Type} [Lean.Grind.CommRing R] (A : Mat3 R) :
    Mat3.mul (Mat3.adj A) A = Mat3.smul (Mat3.det A) Mat3.id := by
  cases A
  dsimp [Mat3.mul, Mat3.adj, Mat3.det, Mat3.smul, Mat3.id]
  congr 1 <;> grind

theorem mul_assoc {R : Type} [Lean.Grind.CommRing R] (A B C : Mat3 R) :
    Mat3.mul (Mat3.mul A B) C = Mat3.mul A (Mat3.mul B C) := by
  cases A; cases B; cases C
  dsimp [Mat3.mul]
  congr 1 <;> grind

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

def Masses4.AllNonzero {R : Type} [OfNat R 0] (m : Masses4 R) : Prop :=
  m.m1 ≠ 0 ∧ m.m2 ≠ 0 ∧ m.m3 ≠ 0 ∧ m.m4 ≠ 0

structure Config4 (R : Type) where
  q1 : Vec3 R
  q2 : Vec3 R
  q3 : Vec3 R
  q4 : Vec3 R
  deriving DecidableEq, Repr

structure State4 (R : Type) where
  pos : Config4 R
  vel : Config4 R
  deriving DecidableEq, Repr

structure PairDistances4 (R : Type) where
  r12 : R
  r13 : R
  r14 : R
  r23 : R
  r24 : R
  r34 : R
  deriving DecidableEq, Repr

-- ============================================================================
-- 2. Dynamical Observables, Tensors, Potential Derivatives, and Newtonian ODE
-- ============================================================================

def comVec {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 q.q1) (Vec3.smul m.m2 q.q2))
    (Vec3.add (Vec3.smul m.m3 q.q3) (Vec3.smul m.m4 q.q4))

def IsCentered {R : Type} [Add R] [Mul R] [OfNat R 0] (m : Masses4 R) (q : Config4 R) : Prop :=
  comVec m q = Vec3.zero

def momentOfInertia {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : R :=
  m.m1 * q.q1.normSq + m.m2 * q.q2.normSq + m.m3 * q.q3.normSq + m.m4 * q.q4.normSq

def distSq {R : Type} [Add R] [Sub R] [Mul R] (u v : Vec3 R) : R :=
  (Vec3.sub u v).normSq

def mutualDistanceInertiaNum {R : Type} [Add R] [Sub R] [Mul R] (m : Masses4 R) (q : Config4 R) : R :=
  m.m1 * m.m2 * distSq q.q1 q.q2 +
  m.m1 * m.m3 * distSq q.q1 q.q3 +
  m.m1 * m.m4 * distSq q.q1 q.q4 +
  m.m2 * m.m3 * distSq q.q2 q.q3 +
  m.m2 * m.m4 * distSq q.q2 q.q4 +
  m.m3 * m.m4 * distSq q.q3 q.q4

def twiceKineticEnergy {R : Type} [Add R] [Mul R] (m : Masses4 R) (v : Config4 R) : R :=
  m.m1 * v.q1.normSq + m.m2 * v.q2.normSq + m.m3 * v.q3.normSq + m.m4 * v.q4.normSq

def virialDot {R : Type} [Add R] [Mul R] (m : Masses4 R) (q v : Config4 R) : R :=
  m.m1 * Vec3.dot q.q1 v.q1 + m.m2 * Vec3.dot q.q2 v.q2 +
  m.m3 * Vec3.dot q.q3 v.q3 + m.m4 * Vec3.dot q.q4 v.q4

def angularMomentum {R : Type} [Add R] [Sub R] [Mul R] (m : Masses4 R) (s : State4 R) : Vec3 R :=
  Vec3.add
    (Vec3.add (Vec3.smul m.m1 (Vec3.cross s.pos.q1 s.vel.q1))
              (Vec3.smul m.m2 (Vec3.cross s.pos.q2 s.vel.q2)))
    (Vec3.add (Vec3.smul m.m3 (Vec3.cross s.pos.q3 s.vel.q3))
              (Vec3.smul m.m4 (Vec3.cross s.pos.q4 s.vel.q4)))

/-- Symmetric second-moment inertia tensor J = sum_{i=1}^4 m_i q_i q_i^T. -/
def inertiaTensor {R : Type} [Add R] [Mul R] (m : Masses4 R) (q : Config4 R) : Mat3 R :=
  Mat3.add
    (Mat3.add (Mat3.smul m.m1 (Mat3.outer q.q1 q.q1))
              (Mat3.smul m.m2 (Mat3.outer q.q2 q.q2)))
    (Mat3.add (Mat3.smul m.m3 (Mat3.outer q.q3 q.q3))
              (Mat3.smul m.m4 (Mat3.outer q.q4 q.q4)))

/-- Time derivative of inertia tensor J' = sum_{i=1}^4 m_i (q_i v_i^T + v_i q_i^T). -/
def inertiaTensorDeriv {R : Type} [Add R] [Mul R] (m : Masses4 R) (q v : Config4 R) : Mat3 R :=
  Mat3.add
    (Mat3.add (Mat3.smul m.m1 (Mat3.add (Mat3.outer q.q1 v.q1) (Mat3.outer v.q1 q.q1)))
              (Mat3.smul m.m2 (Mat3.add (Mat3.outer q.q2 v.q2) (Mat3.outer v.q2 q.q2))))
    (Mat3.add (Mat3.smul m.m3 (Mat3.add (Mat3.outer q.q3 v.q3) (Mat3.outer v.q3 q.q3)))
              (Mat3.smul m.m4 (Mat3.add (Mat3.outer q.q4 v.q4) (Mat3.outer v.q4 q.q4))))

/-- Cross-moment matrix sum_{i=1}^4 m_i q_i v_i^T. -/
def crossMomentMatrix {R : Type} [Add R] [Mul R] (m : Masses4 R) (q v : Config4 R) : Mat3 R :=
  Mat3.add
    (Mat3.add (Mat3.smul m.m1 (Mat3.outer q.q1 v.q1))
              (Mat3.smul m.m2 (Mat3.outer q.q2 v.q2)))
    (Mat3.add (Mat3.smul m.m3 (Mat3.outer q.q3 v.q3))
              (Mat3.smul m.m4 (Mat3.outer q.q4 v.q4)))

/-- Skew-symmetric angular-momentum matrix L_mat = sum m_i (q_i v_i^T - v_i q_i^T). -/
def skewOfVec {R : Type} [Neg R] [OfNat R 0] (L : Vec3 R) : Mat3 R :=
  ⟨0, L.z, -L.y,
   -L.z, 0, L.x,
   L.y, -L.x, 0⟩

def angMomMatrix {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [OfNat R 0]
    (m : Masses4 R) (s : State4 R) : Mat3 R :=
  skewOfVec (angularMomentum m s)

/-- 3x3 edge matrix X = [q_1 - q_4, q_2 - q_4, q_3 - q_4]; det X != 0 iff non-coplanar. -/
def edgeMatrix {R : Type} [Sub R] (q : Config4 R) : Mat3 R :=
  Mat3.ofCols (Vec3.sub q.q1 q.q4) (Vec3.sub q.q2 q.q4) (Vec3.sub q.q3 q.q4)

def IsNonCoplanar {R : Type} [Add R] [Sub R] [Mul R] [OfNat R 0] (q : Config4 R) : Prop :=
  (edgeMatrix q).det ≠ 0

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

def PairDistances4.IsRegular {R : Type} (r : PairDistances4 R) (r0 : R) : Prop :=
  r.r12 = r0 ∧ r.r13 = r0 ∧ r.r14 = r0 ∧ r.r23 = r0 ∧ r.r24 = r0 ∧ r.r34 = r0

def potentialEnergy {R : Type} [Add R] [Mul R] [Div R]
    (m : Masses4 R) (r : PairDistances4 R) : R :=
  m.m1 * m.m2 / r.r12 + m.m1 * m.m3 / r.r13 + m.m1 * m.m4 / r.r14 +
  m.m2 * m.m3 / r.r23 + m.m2 * m.m4 / r.r24 + m.m3 * m.m4 / r.r34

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

def pairU1 {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [Div R]
    (mi mj rij : R) (qi qj vi vj : Vec3 R) : R :=
  -(mi * mj * Vec3.dot (Vec3.sub qi qj) (Vec3.sub vi vj) / (rij * rij * rij))

/-- Exact first time-derivative U' = -sum_{i<j} m_i m_j (q_ij . v_ij) / r_ij^3. -/
def potentialFirstDeriv {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [Div R]
    (m : Masses4 R) (q v : Config4 R) (r : PairDistances4 R) : R :=
  pairU1 m.m1 m.m2 r.r12 q.q1 q.q2 v.q1 v.q2 +
  pairU1 m.m1 m.m3 r.r13 q.q1 q.q3 v.q1 v.q3 +
  pairU1 m.m1 m.m4 r.r14 q.q1 q.q4 v.q1 v.q4 +
  pairU1 m.m2 m.m3 r.r23 q.q2 q.q3 v.q2 v.q3 +
  pairU1 m.m2 m.m4 r.r24 q.q2 q.q4 v.q2 v.q4 +
  pairU1 m.m3 m.m4 r.r34 q.q3 q.q4 v.q3 v.q4

def pairU2 {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [Div R] [OfNat R 3]
    (mi mj rij : R) (qi qj vi vj ai aj : Vec3 R) : R :=
  let qij := Vec3.sub qi qj
  let vij := Vec3.sub vi vj
  let aij := Vec3.sub ai aj
  let d := Vec3.dot qij vij
  (-(mi * mj * (vij.normSq + Vec3.dot qij aij) / (rij * rij * rij)) +
    3 * mi * mj * (d * d) / (rij * rij * rij * rij * rij))

/-- Exact second time-derivative U''. -/
def potentialSecondDeriv {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [Div R] [OfNat R 3]
    (m : Masses4 R) (q v a : Config4 R) (r : PairDistances4 R) : R :=
  pairU2 m.m1 m.m2 r.r12 q.q1 q.q2 v.q1 v.q2 a.q1 a.q2 +
  pairU2 m.m1 m.m3 r.r13 q.q1 q.q3 v.q1 v.q3 a.q1 a.q3 +
  pairU2 m.m1 m.m4 r.r14 q.q1 q.q4 v.q1 v.q4 a.q1 a.q4 +
  pairU2 m.m2 m.m3 r.r23 q.q2 q.q3 v.q2 v.q3 a.q2 a.q3 +
  pairU2 m.m2 m.m4 r.r24 q.q2 q.q4 v.q2 v.q4 a.q2 a.q4 +
  pairU2 m.m3 m.m4 r.r34 q.q3 q.q4 v.q3 v.q4 a.q3 a.q4

/-- Sum_{i<j} m_i m_j (q_ij . v_ij)^2 appearing in the regular-tetrahedron U'' obstruction. -/
def weightedRadialVelSqSum {R : Type} [Add R] [Sub R] [Mul R]
    (m : Masses4 R) (q v : Config4 R) : R :=
  let d12 := Vec3.dot (Vec3.sub q.q1 q.q2) (Vec3.sub v.q1 v.q2)
  let d13 := Vec3.dot (Vec3.sub q.q1 q.q3) (Vec3.sub v.q1 v.q3)
  let d14 := Vec3.dot (Vec3.sub q.q1 q.q4) (Vec3.sub v.q1 v.q4)
  let d23 := Vec3.dot (Vec3.sub q.q2 q.q3) (Vec3.sub v.q2 v.q3)
  let d24 := Vec3.dot (Vec3.sub q.q2 q.q4) (Vec3.sub v.q2 v.q4)
  let d34 := Vec3.dot (Vec3.sub q.q3 q.q4) (Vec3.sub v.q3 v.q4)
  m.m1 * m.m2 * (d12 * d12) + m.m1 * m.m3 * (d13 * d13) + m.m1 * m.m4 * (d14 * d14) +
  m.m2 * m.m3 * (d23 * d23) + m.m2 * m.m4 * (d24 * d24) + m.m3 * m.m4 * (d34 * d34)

-- ============================================================================
-- 3. Pure Algebraic Theorems (Wave 1 Foundation + Wave 2 Suites a, b, c, d, e)
-- ============================================================================

theorem unshifted_mutual_distance_inertia_identity {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q : Config4 R) :
    m.totalMass * momentOfInertia m q =
      mutualDistanceInertiaNum m q + (comVec m q).normSq := by
  dsimp [Masses4.totalMass, momentOfInertia, mutualDistanceInertiaNum, comVec,
         distSq, Vec3.normSq, Vec3.dot, Vec3.add, Vec3.sub, Vec3.smul]
  grind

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

/-- Exact work-energy identity: sum_i m_i <v_i, a_i> = U'. -/
theorem kinetic_deriv_eq_potentialFirstDeriv {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q v : Config4 R) (r : PairDistances4 R) :
    virialDot m v (newtonAccel m q r) = potentialFirstDeriv m q v r := by
  dsimp [virialDot, newtonAccel, pairAccel, potentialFirstDeriv, pairU1,
         Vec3.dot, Vec3.add, Vec3.sub, Vec3.smul]
  grind

-- ----------------------------------------------------------------------------
-- Suite (a) Algebraic Core: Regular-Tetrahedron 4th-Order Obstruction
-- ----------------------------------------------------------------------------

/-- At a regular tetrahedron (all r_ij = r0 != 0), pairwise acceleration difference
    satisfies a_i - a_j = -(M / r0^3) * (q_i - q_j) (independent of COM!). -/
private theorem regular_tetrahedron_accel_diff {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) (r0 : R)
    (hreg : r.IsRegular r0) :
    let a := newtonAccel m q r
    let c := -(m.totalMass / (r0 * r0 * r0))
    Vec3.sub a.q1 a.q2 = Vec3.smul c (Vec3.sub q.q1 q.q2) ∧
    Vec3.sub a.q1 a.q3 = Vec3.smul c (Vec3.sub q.q1 q.q3) ∧
    Vec3.sub a.q1 a.q4 = Vec3.smul c (Vec3.sub q.q1 q.q4) ∧
    Vec3.sub a.q2 a.q3 = Vec3.smul c (Vec3.sub q.q2 q.q3) ∧
    Vec3.sub a.q2 a.q4 = Vec3.smul c (Vec3.sub q.q2 q.q4) ∧
    Vec3.sub a.q3 a.q4 = Vec3.smul c (Vec3.sub q.q3 q.q4) := by
  rcases hreg with ⟨h12, h13, h14, h23, h24, h34⟩
  dsimp [newtonAccel, pairAccel, Masses4.totalMass, Vec3.add, Vec3.sub, Vec3.smul]
  rw [h12, h13, h14, h23, h24, h34]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> (congr 1 <;> grind)

/-- Exact general regular-tetrahedron U'' identity over ANY field:
    U'' = (M / r0^3) * (U - 2T) + ||C_v||^2 / r0^3 + (3 / r0^5) * sum_{i<j} m_i m_j (q_ij . v_ij)^2. -/
theorem regular_tetrahedron_U_ddot_general {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q v : Config4 R) (r : PairDistances4 R) (r0 : R)
    (hr0_ne : r0 ≠ 0) (hreg : r.IsRegular r0) (hmatch : r.MatchesConfig q) :
    potentialSecondDeriv m q v (newtonAccel m q r) r =
      (m.totalMass / (r0 * r0 * r0)) * (potentialEnergy m r - twiceKineticEnergy m v) +
      (comVec m v).normSq / (r0 * r0 * r0) +
      (3 / (r0 * r0 * r0 * r0 * r0)) * weightedRadialVelSqSum m q v := by
  have had := regular_tetrahedron_accel_diff m q r r0 hreg
  rcases had with ⟨ha12, ha13, ha14, ha23, ha24, ha34⟩
  rcases hreg with ⟨h12, h13, h14, h23, h24, h34⟩
  rcases hmatch with ⟨s12, s13, s14, s23, s24, s34⟩
  rw [h12] at s12; rw [h13] at s13; rw [h14] at s14
  rw [h23] at s23; rw [h24] at s24; rw [h34] at s34
  have hv_id := unshifted_mutual_distance_inertia_identity m v
  dsimp [potentialSecondDeriv, pairU2]
  rw [ha12, ha13, ha14, ha23, ha24, ha34, h12, h13, h14, h23, h24, h34]
  have hdot : ∀ (c : R) (u : Vec3 R), Vec3.dot u (Vec3.smul c u) = c * u.normSq := by
    intro c u; dsimp [Vec3.dot, Vec3.smul, Vec3.normSq]; grind
  rw [hdot, hdot, hdot, hdot, hdot, hdot]
  have hnsq : ∀ (u w : Vec3 R), (Vec3.sub u w).normSq = distSq u w := fun _ _ => rfl
  rw [hnsq q.q1 q.q2, hnsq q.q1 q.q3, hnsq q.q1 q.q4,
      hnsq q.q2 q.q3, hnsq q.q2 q.q4, hnsq q.q3 q.q4]
  rw [← s12, ← s13, ← s14, ← s23, ← s24, ← s34]
  have hv_mut : mutualDistanceInertiaNum m v =
      m.totalMass * twiceKineticEnergy m v - (comVec m v).normSq := by
    dsimp [twiceKineticEnergy]
    dsimp [momentOfInertia] at hv_id
    grind
  dsimp [mutualDistanceInertiaNum, distSq] at hv_mut
  dsimp [potentialEnergy, weightedRadialVelSqSum]
  rw [h12, h13, h14, h23, h24, h34]
  clear ha12 ha13 ha14 ha23 ha24 ha34 h12 h13 h14 h23 h24 h34 s12 s13 s14 s23 s24 s34 hv_id hdot hnsq
  generalize (Vec3.sub v.q1 v.q2).normSq = v12 at hv_mut ⊢
  generalize (Vec3.sub v.q1 v.q3).normSq = v13 at hv_mut ⊢
  generalize (Vec3.sub v.q1 v.q4).normSq = v14 at hv_mut ⊢
  generalize (Vec3.sub v.q2 v.q3).normSq = v23 at hv_mut ⊢
  generalize (Vec3.sub v.q2 v.q4).normSq = v24 at hv_mut ⊢
  generalize (Vec3.sub v.q3 v.q4).normSq = v34 at hv_mut ⊢
  generalize Vec3.dot (Vec3.sub q.q1 q.q2) (Vec3.sub v.q1 v.q2) = d12
  generalize Vec3.dot (Vec3.sub q.q1 q.q3) (Vec3.sub v.q1 v.q3) = d13
  generalize Vec3.dot (Vec3.sub q.q1 q.q4) (Vec3.sub v.q1 v.q4) = d14
  generalize Vec3.dot (Vec3.sub q.q2 q.q3) (Vec3.sub v.q2 v.q3) = d23
  generalize Vec3.dot (Vec3.sub q.q2 q.q4) (Vec3.sub v.q2 v.q4) = d24
  generalize Vec3.dot (Vec3.sub q.q3 q.q4) (Vec3.sub v.q3 v.q4) = d34
  generalize m.totalMass = M at hv_mut ⊢
  generalize twiceKineticEnergy m v = T2 at hv_mut ⊢
  generalize (comVec m v).normSq = C2 at hv_mut ⊢
  grind

/-- Exact regular-tetrahedron U'' obstruction under C_v = 0 and virial relation 2T = U:
    U'' = (3 / r0^5) * sum_{i<j} m_i m_j (q_ij . v_ij)^2. -/
theorem regular_tetrahedron_U_ddot_virial {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q v : Config4 R) (r : PairDistances4 R) (r0 : R)
    (hr0_ne : r0 ≠ 0) (hreg : r.IsRegular r0) (hmatch : r.MatchesConfig q)
    (hCv : comVec m v = Vec3.zero)
    (hvir : twiceKineticEnergy m v = potentialEnergy m r) :
    potentialSecondDeriv m q v (newtonAccel m q r) r =
      (3 / (r0 * r0 * r0 * r0 * r0)) * weightedRadialVelSqSum m q v := by
  have h := regular_tetrahedron_U_ddot_general m q v r r0 hr0_ne hreg hmatch
  have hCv0 : (comVec m v).normSq = 0 := by
    rw [hCv]; dsimp [Vec3.normSq, Vec3.dot, Vec3.zero]; grind
  rw [h, hvir, hCv0]
  grind

-- ----------------------------------------------------------------------------
-- Suite (b) Algebraic Core: Inertia-Tensor Identity & L = 0 Non-Stationarity
-- ----------------------------------------------------------------------------

/-- Exact matrix identity over ANY commutative ring:
    J' + L_mat = 2 * sum_{i=1}^4 m_i q_i v_i^T. -/
theorem inertia_deriv_add_angMomMatrix {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q v : Config4 R) :
    Mat3.add (inertiaTensorDeriv m q v) (angMomMatrix m ⟨q, v⟩) =
      Mat3.smul 2 (crossMomentMatrix m q v) := by
  dsimp [inertiaTensorDeriv, angMomMatrix, skewOfVec, angularMomentum, crossMomentMatrix,
         Mat3.add, Mat3.smul, Mat3.outer, Vec3.add, Vec3.smul, Vec3.cross]
  congr 1 <;> grind

/-- Eliminating m4 v4 via COM velocity C_v = 0 turns sum_i m_i q_i v_i^T into
    X * V where X = [q1 - q4, q2 - q4, q3 - q4] and rows of V are m1 v1^T, m2 v2^T, m3 v3^T. -/
private theorem crossMoment_eq_edgeMatrix_mul_velMat {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q v : Config4 R) (hCv : comVec m v = Vec3.zero) :
    let V := Mat3.ofRows (Vec3.smul m.m1 v.q1) (Vec3.smul m.m2 v.q2) (Vec3.smul m.m3 v.q3)
    crossMomentMatrix m q v = Mat3.mul (edgeMatrix q) V := by
  have hx : m.m1 * v.q1.x + m.m2 * v.q2.x + m.m3 * v.q3.x + m.m4 * v.q4.x = 0 := by
    have := congrArg Vec3.x hCv
    dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero] at this
    grind
  have hy : m.m1 * v.q1.y + m.m2 * v.q2.y + m.m3 * v.q3.y + m.m4 * v.q4.y = 0 := by
    have := congrArg Vec3.y hCv
    dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero] at this
    grind
  have hz : m.m1 * v.q1.z + m.m2 * v.q2.z + m.m3 * v.q3.z + m.m4 * v.q4.z = 0 := by
    have := congrArg Vec3.z hCv
    dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero] at this
    grind
  dsimp [crossMomentMatrix, edgeMatrix, Mat3.ofCols, Mat3.ofRows, Mat3.mul, Mat3.add,
         Mat3.smul, Mat3.outer, Vec3.sub, Vec3.smul]
  congr 1 <;> grind

/-- Exact algebraic L = 0 non-stationarity theorem over ANY field of char != 2:
    if L = 0, C_v = 0, det X != 0 (non-coplanar), and J' = 0, then all v_i = 0 and 2T = 0. -/
theorem zero_angMom_stationary_inertia_implies_zero_vel {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0) (m : Masses4 R) (q v : Config4 R)
    (hm : m.AllNonzero) (hCv : comVec m v = Vec3.zero)
    (hnc : IsNonCoplanar q)
    (hL : angularMomentum m ⟨q, v⟩ = Vec3.zero)
    (hJ' : inertiaTensorDeriv m q v = Mat3.zero) :
    v.q1 = Vec3.zero ∧ v.q2 = Vec3.zero ∧ v.q3 = Vec3.zero ∧ v.q4 = Vec3.zero ∧
    twiceKineticEnergy m v = 0 := by
  have hid := inertia_deriv_add_angMomMatrix m q v
  have hLmat : angMomMatrix m ⟨q, v⟩ = Mat3.zero := by
    dsimp [angMomMatrix]
    rw [hL]
    dsimp [skewOfVec, Vec3.zero, Mat3.zero]
    congr 1 <;> grind
  rw [hJ', hLmat] at hid
  have hcm0 : crossMomentMatrix m q v = Mat3.zero := by
    have h0 : Mat3.add (Mat3.zero : Mat3 R) Mat3.zero = Mat3.zero := by
      dsimp [Mat3.add, Mat3.zero]; congr 1 <;> grind
    rw [h0] at hid
    have e11 := congrArg Mat3.a11 hid
    have e12 := congrArg Mat3.a12 hid
    have e13 := congrArg Mat3.a13 hid
    have e21 := congrArg Mat3.a21 hid
    have e22 := congrArg Mat3.a22 hid
    have e23 := congrArg Mat3.a23 hid
    have e31 := congrArg Mat3.a31 hid
    have e32 := congrArg Mat3.a32 hid
    have e33 := congrArg Mat3.a33 hid
    dsimp [Mat3.smul, Mat3.zero] at e11 e12 e13 e21 e22 e23 e31 e32 e33
    cases hcm : crossMomentMatrix m q v
    rw [hcm] at e11 e12 e13 e21 e22 e23 e31 e32 e33
    dsimp only at e11 e12 e13 e21 e22 e23 e31 e32 e33
    dsimp [Mat3.zero]
    congr 1 <;> grind
  let V := Mat3.ofRows (Vec3.smul m.m1 v.q1) (Vec3.smul m.m2 v.q2) (Vec3.smul m.m3 v.q3)
  have hXV : Mat3.mul (edgeMatrix q) V = Mat3.zero := by
    rw [← crossMoment_eq_edgeMatrix_mul_velMat m q v hCv, hcm0]
  have hdetV : Mat3.smul (edgeMatrix q).det V = Mat3.zero := by
    have h1 : Mat3.mul (Mat3.adj (edgeMatrix q)) (Mat3.mul (edgeMatrix q) V) = Mat3.zero := by
      rw [hXV]
      cases Mat3.adj (edgeMatrix q)
      dsimp [Mat3.mul, Mat3.zero]
      congr 1 <;> grind
    rw [← Mat3.mul_assoc, Mat3.adj_mul_self] at h1
    have h2 : Mat3.mul (Mat3.smul (edgeMatrix q).det Mat3.id) V =
        Mat3.smul (edgeMatrix q).det V := by
      cases V; dsimp [Mat3.mul, Mat3.smul, Mat3.id]; congr 1 <;> grind
    rw [h2] at h1
    exact h1
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  have hdet_ne : (edgeMatrix q).det ≠ 0 := hnc
  dsimp [V, Mat3.ofRows, Mat3.smul, Mat3.zero, Vec3.smul] at hdetV
  have h11 := congrArg Mat3.a11 hdetV
  have h12 := congrArg Mat3.a12 hdetV
  have h13 := congrArg Mat3.a13 hdetV
  have h21 := congrArg Mat3.a21 hdetV
  have h22 := congrArg Mat3.a22 hdetV
  have h23 := congrArg Mat3.a23 hdetV
  have h31 := congrArg Mat3.a31 hdetV
  have h32 := congrArg Mat3.a32 hdetV
  have h33 := congrArg Mat3.a33 hdetV
  dsimp only at h11 h12 h13 h21 h22 h23 h31 h32 h33
  have hv1 : v.q1 = Vec3.zero := by
    cases h : v.q1; rw [h] at h11 h12 h13; dsimp [Vec3.zero]; congr 1 <;> grind
  have hv2 : v.q2 = Vec3.zero := by
    cases h : v.q2; rw [h] at h21 h22 h23; dsimp [Vec3.zero]; congr 1 <;> grind
  have hv3 : v.q3 = Vec3.zero := by
    cases h : v.q3; rw [h] at h31 h32 h33; dsimp [Vec3.zero]; congr 1 <;> grind
  have hv4 : v.q4 = Vec3.zero := by
    have hcx := congrArg Vec3.x hCv
    have hcy := congrArg Vec3.y hCv
    have hcz := congrArg Vec3.z hCv
    dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero] at hcx hcy hcz
    rw [hv1, hv2, hv3] at hcx hcy hcz
    cases h : v.q4
    rw [h] at hcx hcy hcz
    dsimp [Vec3.zero] at hcx hcy hcz
    dsimp [Vec3.zero]
    congr 1 <;> grind
  have h2T : twiceKineticEnergy m v = 0 := by
    rw [twiceKineticEnergy, hv1, hv2, hv3, hv4]
    dsimp [Vec3.normSq, Vec3.dot, Vec3.zero]
    grind
  exact ⟨hv1, hv2, hv3, hv4, h2T⟩

-- ----------------------------------------------------------------------------
-- Suite (c) Algebraic Core: OB-4 Tumbling-Coplanar Identities
-- ----------------------------------------------------------------------------

private theorem single_body_ob4_id {R : Type} [Lean.Grind.CommRing R]
    (qi vi n ndot : Vec3 R)
    (hq : Vec3.dot qi n = 0)
    (hd : Vec3.dot vi n + Vec3.dot qi ndot = 0) :
    Vec3.add (Vec3.cross n (Vec3.cross qi vi)) (Mat3.mulVec (Mat3.outer qi qi) ndot) = Vec3.zero := by
  dsimp [Vec3.dot] at hq hd
  dsimp [Mat3.mulVec, Mat3.outer, Vec3.add, Vec3.cross, Vec3.zero]
  congr 1 <;> grind

/-- Pure algebraic OB-4 identity over ANY commutative ring:
    if q_i . n = 0 and v_i . n + q_i . ndot = 0 for all i = 1..4, then n x L + J ndot = 0. -/
theorem ob4_angmom_normal_identity {R : Type} [Lean.Grind.CommRing R]
    (m : Masses4 R) (q v : Config4 R) (n ndot : Vec3 R)
    (hq1 : Vec3.dot q.q1 n = 0) (hq2 : Vec3.dot q.q2 n = 0)
    (hq3 : Vec3.dot q.q3 n = 0) (hq4 : Vec3.dot q.q4 n = 0)
    (hd1 : Vec3.dot v.q1 n + Vec3.dot q.q1 ndot = 0)
    (hd2 : Vec3.dot v.q2 n + Vec3.dot q.q2 ndot = 0)
    (hd3 : Vec3.dot v.q3 n + Vec3.dot q.q3 ndot = 0)
    (hd4 : Vec3.dot v.q4 n + Vec3.dot q.q4 ndot = 0) :
    Vec3.add (Vec3.cross n (angularMomentum m ⟨q, v⟩))
             (Mat3.mulVec (inertiaTensor m q) ndot) = Vec3.zero := by
  have b1 := single_body_ob4_id q.q1 v.q1 n ndot hq1 hd1
  have b2 := single_body_ob4_id q.q2 v.q2 n ndot hq2 hd2
  have b3 := single_body_ob4_id q.q3 v.q3 n ndot hq3 hd3
  have b4 := single_body_ob4_id q.q4 v.q4 n ndot hq4 hd4
  clear hq1 hq2 hq3 hq4 hd1 hd2 hd3 hd4
  have hlin :
      Vec3.add (Vec3.cross n (angularMomentum m ⟨q, v⟩))
               (Mat3.mulVec (inertiaTensor m q) ndot) =
      Vec3.add
        (Vec3.add (Vec3.smul m.m1 (Vec3.add (Vec3.cross n (Vec3.cross q.q1 v.q1))
                                            (Mat3.mulVec (Mat3.outer q.q1 q.q1) ndot)))
                  (Vec3.smul m.m2 (Vec3.add (Vec3.cross n (Vec3.cross q.q2 v.q2))
                                            (Mat3.mulVec (Mat3.outer q.q2 q.q2) ndot))))
        (Vec3.add (Vec3.smul m.m3 (Vec3.add (Vec3.cross n (Vec3.cross q.q3 v.q3))
                                            (Mat3.mulVec (Mat3.outer q.q3 q.q3) ndot)))
                  (Vec3.smul m.m4 (Vec3.add (Vec3.cross n (Vec3.cross q.q4 v.q4))
                                            (Mat3.mulVec (Mat3.outer q.q4 q.q4) ndot)))) := by
    dsimp [angularMomentum, inertiaTensor, Mat3.mulVec, Mat3.add, Mat3.smul, Mat3.outer,
           Vec3.add, Vec3.smul, Vec3.cross]
    congr 1 <;> grind
  rw [hlin, b1, b2, b3, b4]
  dsimp [Vec3.add, Vec3.smul, Vec3.zero]
  congr 1 <;> grind

/-- Pure algebraic OB-4 acceleration orthogonality over ANY field:
    if q_i . n = 0 for all i = 1..4, then a_i . n = 0 for all i = 1..4. -/
theorem ob4_accel_dot_normal_zero {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) (n : Vec3 R)
    (hq1 : Vec3.dot q.q1 n = 0) (hq2 : Vec3.dot q.q2 n = 0)
    (hq3 : Vec3.dot q.q3 n = 0) (hq4 : Vec3.dot q.q4 n = 0) :
    let a := newtonAccel m q r
    Vec3.dot a.q1 n = 0 ∧ Vec3.dot a.q2 n = 0 ∧
    Vec3.dot a.q3 n = 0 ∧ Vec3.dot a.q4 n = 0 := by
  dsimp [Vec3.dot] at hq1 hq2 hq3 hq4
  dsimp [newtonAccel, pairAccel, Vec3.dot, Vec3.add, Vec3.sub, Vec3.smul]
  refine ⟨by grind, by grind, by grind, by grind⟩

-- ----------------------------------------------------------------------------
-- Suite (d) Algebraic Core: L = 0 Vertical-Velocity Coplanarity Law
-- ----------------------------------------------------------------------------

/-- Signed doubled barycentric triangle areas Delta_1..Delta_4 with alternating cofactor signs. -/
def baryArea1 {R : Type} [Sub R] [Mul R] (q : Config4 R) : R :=
  (q.q3.x - q.q2.x) * (q.q4.y - q.q2.y) - (q.q3.y - q.q2.y) * (q.q4.x - q.q2.x)

def baryArea2 {R : Type} [Sub R] [Neg R] [Mul R] (q : Config4 R) : R :=
  -((q.q3.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q3.y - q.q1.y) * (q.q4.x - q.q1.x))

def baryArea3 {R : Type} [Sub R] [Mul R] (q : Config4 R) : R :=
  (q.q2.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q4.x - q.q1.x)

def baryArea4 {R : Type} [Sub R] [Neg R] [Mul R] (q : Config4 R) : R :=
  -((q.q2.x - q.q1.x) * (q.q3.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q3.x - q.q1.x))

def IsNonCollinearXY {R : Type} [Sub R] [Neg R] [Mul R] [OfNat R 0] (q : Config4 R) : Prop :=
  baryArea1 q ≠ 0 ∨ baryArea2 q ≠ 0 ∨ baryArea3 q ≠ 0 ∨ baryArea4 q ≠ 0

theorem baryArea_sum_identities {R : Type} [Lean.Grind.CommRing R] (q : Config4 R) :
    (baryArea1 q + baryArea2 q + baryArea3 q + baryArea4 q = 0) ∧
    (q.q1.x * baryArea1 q + q.q2.x * baryArea2 q + q.q3.x * baryArea3 q + q.q4.x * baryArea4 q = 0) ∧
    (q.q1.y * baryArea1 q + q.q2.y * baryArea2 q + q.q3.y * baryArea3 q + q.q4.y * baryArea4 q = 0) := by
  dsimp [baryArea1, baryArea2, baryArea3, baryArea4]
  exact ⟨by grind, by grind, by grind⟩

private theorem baryArea_cross_proportional {R : Type} [Lean.Grind.CommRing R]
    (q : Config4 R) (p1 p2 p3 p4 : R)
    (hs : p1 + p2 + p3 + p4 = 0)
    (hx : q.q1.x * p1 + q.q2.x * p2 + q.q3.x * p3 + q.q4.x * p4 = 0)
    (hy : q.q1.y * p1 + q.q2.y * p2 + q.q3.y * p3 + q.q4.y * p4 = 0) :
    (p1 * baryArea2 q = p2 * baryArea1 q) ∧
    (p1 * baryArea3 q = p3 * baryArea1 q) ∧
    (p1 * baryArea4 q = p4 * baryArea1 q) ∧
    (p2 * baryArea3 q = p3 * baryArea2 q) ∧
    (p2 * baryArea4 q = p4 * baryArea2 q) ∧
    (p3 * baryArea4 q = p4 * baryArea3 q) := by
  dsimp [baryArea1, baryArea2, baryArea3, baryArea4]
  -- Eliminate p4 = -(p1 + p2 + p3) so linear system becomes 2 equations in 3 unknowns
  have hx' : (q.q1.x - q.q4.x) * p1 + (q.q2.x - q.q4.x) * p2 + (q.q3.x - q.q4.x) * p3 = 0 := by grind
  have hy' : (q.q1.y - q.q4.y) * p1 + (q.q2.y - q.q4.y) * p2 + (q.q3.y - q.q4.y) * p3 = 0 := by grind
  -- Cross-multiply 2x2 combinations directly
  have h12 : p1 * (-((q.q3.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q3.y - q.q1.y) * (q.q4.x - q.q1.x))) =
             p2 * ((q.q3.x - q.q2.x) * (q.q4.y - q.q2.y) - (q.q3.y - q.q2.y) * (q.q4.x - q.q2.x)) := by
    have hcomb := congrArg (fun t => t * (q.q3.y - q.q4.y)) hx'
    have hcomb2 := congrArg (fun t => t * (q.q3.x - q.q4.x)) hy'
    grind
  have h13 : p1 * ((q.q2.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q4.x - q.q1.x)) =
             p3 * ((q.q3.x - q.q2.x) * (q.q4.y - q.q2.y) - (q.q3.y - q.q2.y) * (q.q4.x - q.q2.x)) := by
    have hcomb := congrArg (fun t => t * (q.q2.y - q.q4.y)) hx'
    have hcomb2 := congrArg (fun t => t * (q.q2.x - q.q4.x)) hy'
    grind
  have h23 : p2 * ((q.q2.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q4.x - q.q1.x)) =
             p3 * (-((q.q3.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q3.y - q.q1.y) * (q.q4.x - q.q1.x))) := by
    have hcomb := congrArg (fun t => t * (q.q1.y - q.q4.y)) hx'
    have hcomb2 := congrArg (fun t => t * (q.q1.x - q.q4.x)) hy'
    grind
  have h14 : p1 * (-((q.q2.x - q.q1.x) * (q.q3.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q3.x - q.q1.x))) =
             p4 * ((q.q3.x - q.q2.x) * (q.q4.y - q.q2.y) - (q.q3.y - q.q2.y) * (q.q4.x - q.q2.x)) := by
    have hsumA := (baryArea_sum_identities q).1
    dsimp [baryArea1, baryArea2, baryArea3, baryArea4] at hsumA
    grind
  have h24 : p2 * (-((q.q2.x - q.q1.x) * (q.q3.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q3.x - q.q1.x))) =
             p4 * (-((q.q3.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q3.y - q.q1.y) * (q.q4.x - q.q1.x))) := by
    have hsumA := (baryArea_sum_identities q).1
    dsimp [baryArea1, baryArea2, baryArea3, baryArea4] at hsumA
    grind
  have h34 : p3 * (-((q.q2.x - q.q1.x) * (q.q3.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q3.x - q.q1.x))) =
             p4 * ((q.q2.x - q.q1.x) * (q.q4.y - q.q1.y) - (q.q2.y - q.q1.y) * (q.q4.x - q.q1.x)) := by
    have hsumA := (baryArea_sum_identities q).1
    dsimp [baryArea1, baryArea2, baryArea3, baryArea4] at hsumA
    grind
  exact ⟨h12, h13, h14, h23, h24, h34⟩

/-- Exact L = 0 Vertical-Velocity Coplanarity Law over ANY field:
    At any non-collinear coplanar instant (z_i = 0 for i = 1..4),
    (sum m_i w_i = 0 ∧ L_x = 0 ∧ L_y = 0) ↔ ∃ α, ∀ i, m_i w_i = α * Δ_i. -/
theorem vertical_velocity_coplanarity_law {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q v : Config4 R)
    (hz : q.q1.z = 0 ∧ q.q2.z = 0 ∧ q.q3.z = 0 ∧ q.q4.z = 0)
    (hnc : IsNonCollinearXY q) :
    ((comVec m v).z = 0 ∧
     (angularMomentum m ⟨q, v⟩).x = 0 ∧
     (angularMomentum m ⟨q, v⟩).y = 0) ↔
    ∃ α : R,
      m.m1 * v.q1.z = α * baryArea1 q ∧
      m.m2 * v.q2.z = α * baryArea2 q ∧
      m.m3 * v.q3.z = α * baryArea3 q ∧
      m.m4 * v.q4.z = α * baryArea4 q := by
  rcases hz with ⟨hz1, hz2, hz3, hz4⟩
  constructor
  · rintro ⟨hcz, hLx, hLy⟩
    dsimp [comVec, angularMomentum, Vec3.add, Vec3.smul, Vec3.cross] at hcz hLx hLy
    rw [hz1, hz2, hz3, hz4] at hLx hLy
    have hs : m.m1 * v.q1.z + m.m2 * v.q2.z + m.m3 * v.q3.z + m.m4 * v.q4.z = 0 := by grind
    have hx : q.q1.x * (m.m1 * v.q1.z) + q.q2.x * (m.m2 * v.q2.z) +
              q.q3.x * (m.m3 * v.q3.z) + q.q4.x * (m.m4 * v.q4.z) = 0 := by grind
    have hy : q.q1.y * (m.m1 * v.q1.z) + q.q2.y * (m.m2 * v.q2.z) +
              q.q3.y * (m.m3 * v.q3.z) + q.q4.y * (m.m4 * v.q4.z) = 0 := by grind
    rcases baryArea_cross_proportional q (m.m1 * v.q1.z) (m.m2 * v.q2.z)
      (m.m3 * v.q3.z) (m.m4 * v.q4.z) hs hx hy with ⟨h12, h13, h14, h23, h24, h34⟩
    rcases hnc with hd1 | hd2 | hd3 | hd4
    · refine ⟨(m.m1 * v.q1.z) / baryArea1 q, ?_, ?_, ?_, ?_⟩ <;> grind
    · refine ⟨(m.m2 * v.q2.z) / baryArea2 q, ?_, ?_, ?_, ?_⟩ <;> grind
    · refine ⟨(m.m3 * v.q3.z) / baryArea3 q, ?_, ?_, ?_, ?_⟩ <;> grind
    · refine ⟨(m.m4 * v.q4.z) / baryArea4 q, ?_, ?_, ?_, ?_⟩ <;> grind
  · rintro ⟨α, h1, h2, h3, h4⟩
    rcases baryArea_sum_identities q with ⟨hs, hx, hy⟩
    dsimp [comVec, angularMomentum, Vec3.add, Vec3.smul, Vec3.cross]
    rw [hz1, hz2, hz3, hz4]
    refine ⟨by grind, by grind, by grind⟩

-- ----------------------------------------------------------------------------
-- Bonus Suite (e) Algebraic Core: Vol^(1/3) Universal Curvature Decomposition
-- ----------------------------------------------------------------------------

/-- Exact Raychaudhuri trace decomposition for any 3x3 matrix M over a field (char != 2, 3):
    -(1/3) tr(M^2) + (1/9) (tr M)^2 = -(1/3) ||M_sym^circ||_F^2 + (1/3) ||M_skew||_F^2. -/
theorem raychaudhuri_trace_decomposition {R : Type} [Lean.Grind.Field R]
    (h2ne : (2 : R) ≠ 0) (h3ne : (3 : R) ≠ 0) (M : Mat3 R) :
    let Msym := Mat3.smul (1 / (2 : R)) (Mat3.add M (Mat3.transpose M))
    let Mskew := Mat3.smul (1 / (2 : R)) (Mat3.sub M (Mat3.transpose M))
    let Msym0 := Mat3.sub Msym (Mat3.smul (M.trace / 3) Mat3.id)
    (-(Mat3.mul M M).trace / 3 + (M.trace * M.trace) / 9 =
      -(Msym0.frobNormSq / 3) + Mskew.frobNormSq / 3) := by
  cases M
  dsimp [Mat3.smul, Mat3.add, Mat3.sub, Mat3.transpose, Mat3.mul, Mat3.trace,
         Mat3.frobNormSq, Mat3.id]
  grind

/-- Exact Newtonian 4-body edge-matrix acceleration factorization:
    X'' = X * B where tr(B) = -sum_{1 <= i < j <= 4} (m_i + m_j) / r_{ij}^3. -/
def newtonEdgeForceMat {R : Type} [Add R] [Sub R] [Neg R] [Mul R] [Div R] [OfNat R 1]
    (m : Masses4 R) (r : PairDistances4 R) : Mat3 R :=
  let g12 := 1 / (r.r12 * r.r12 * r.r12)
  let g13 := 1 / (r.r13 * r.r13 * r.r13)
  let g14 := 1 / (r.r14 * r.r14 * r.r14)
  let g23 := 1 / (r.r23 * r.r23 * r.r23)
  let g24 := 1 / (r.r24 * r.r24 * r.r24)
  let g34 := 1 / (r.r34 * r.r34 * r.r34)
  ⟨-((m.m1 + m.m4) * g14 + m.m2 * g12 + m.m3 * g13),
     m.m1 * (g12 - g14),
     m.m1 * (g13 - g14),
     m.m2 * (g12 - g24),
   -((m.m2 + m.m4) * g24 + m.m1 * g12 + m.m3 * g23),
     m.m2 * (g23 - g24),
     m.m3 * (g13 - g34),
     m.m3 * (g23 - g34),
   -((m.m3 + m.m4) * g34 + m.m1 * g13 + m.m2 * g23)⟩

theorem newton_edgeMatrix_accel_factorization {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (q : Config4 R) (r : PairDistances4 R) :
    edgeMatrix (newtonAccel m q r) =
      Mat3.mul (edgeMatrix q) (newtonEdgeForceMat m r) := by
  dsimp [edgeMatrix, newtonAccel, pairAccel, newtonEdgeForceMat,
         Mat3.ofCols, Mat3.mul, Vec3.add, Vec3.sub, Vec3.smul]
  congr 1 <;> grind

theorem newton_edgeForceMat_trace {R : Type} [Lean.Grind.Field R]
    (m : Masses4 R) (r : PairDistances4 R) :
    (newtonEdgeForceMat m r).trace =
      -((m.m1 + m.m2) / (r.r12 * r.r12 * r.r12) +
        (m.m1 + m.m3) / (r.r13 * r.r13 * r.r13) +
        (m.m1 + m.m4) / (r.r14 * r.r14 * r.r14) +
        (m.m2 + m.m3) / (r.r23 * r.r23 * r.r23) +
        (m.m2 + m.m4) / (r.r24 * r.r24 * r.r24) +
        (m.m3 + m.m4) / (r.r34 * r.r34 * r.r34)) := by
  dsimp [newtonEdgeForceMat, Mat3.trace]
  grind

-- ============================================================================
-- 4. Minimal Parametric Real-Calculus Typeclass (Zero Global Axioms)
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
  hasDerivAt_inv : ∀ {f : R → R} {f' t : R},
    HasDerivAt f f' t → f t ≠ 0 →
    HasDerivAt (fun x => (f x)⁻¹) (-(f' / (f t * f t))) t
  hasDerivAt_pos_sqrt : ∀ {r s : R → R} {s' a b t : R},
    a < t → t < b →
    (∀ u, a < u → u < b → 0 < r u ∧ r u * r u = s u) →
    HasDerivAt s s' t →
    HasDerivAt r (s' / (2 * r t)) t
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

def Config4HasDerivAt (f : R → Config4 R) (df : Config4 R) (t : R) : Prop :=
  Vec3HasDerivAt (fun s => (f s).q1) df.q1 t ∧
  Vec3HasDerivAt (fun s => (f s).q2) df.q2 t ∧
  Vec3HasDerivAt (fun s => (f s).q3) df.q3 t ∧
  Vec3HasDerivAt (fun s => (f s).q4) df.q4 t

-- Basic ordered-field helper theorems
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

private theorem add_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x + y := by
  have h1 := (RealCalculus.lt_iff_le_not_le (0 : R) x).mp hx
  have hle : y ≤ x + y := by
    have := (Lean.Grind.OrderedAdd.add_le_left_iff y).mp h1.1
    have h0y : (0 : R) + y = y := by grind
    rw [h0y] at this; exact this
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
private theorem add_nonneg_R {x y : R} (hx : (0 : R) ≤ x) (hy : (0 : R) ≤ y) : (0 : R) ≤ x + y := by
  have h1 := (Lean.Grind.OrderedAdd.add_le_left_iff y).mp hx
  have h0y : (0 : R) + y = y := by grind
  rw [h0y] at h1
  exact Std.IsPreorder.le_trans 0 y (x + y) hy h1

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
    have hy0 : y = 0 := by grind
    exact ⟨hx0, hy0⟩
  · rintro ⟨hx0, hy0⟩; grind

omit [RealCalculus R] in
private theorem mul_pos_R {x y : R} (hx : (0 : R) < x) (hy : (0 : R) < y) : (0 : R) < x * y := by
  have h := Lean.Grind.OrderedRing.mul_lt_mul_of_pos_right hx hy
  have h0 : (0 : R) * y = 0 := by grind
  rw [h0] at h; exact h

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
    · have hxpos : (0 : R) < x := by
        apply (RealCalculus.lt_iff_le_not_le 0 x).mpr
        refine ⟨hx, fun hle => hx0 (Std.IsPartialOrder.le_antisymm x 0 hle hx)⟩
      have hypos : (0 : R) < y := by
        apply (RealCalculus.lt_iff_le_not_le 0 y).mpr
        refine ⟨hy, fun hle => hy0 (Std.IsPartialOrder.le_antisymm y 0 hle hy)⟩
      exact ((RealCalculus.lt_iff_le_not_le 0 (x * y)).mp (mul_pos_R hxpos hypos)).1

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
    rw [heq] at hsq; exact hsq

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

private theorem two_pos_R : (0 : R) < 2 := by
  have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h := add_pos_R h1 h1
  have h11 : (1 : R) + 1 = 2 := by grind
  rw [h11] at h; exact h

private theorem three_pos_R : (0 : R) < 3 := by
  have h1 : (0 : R) < 1 := Lean.Grind.OrderedRing.zero_lt_one
  have h := add_pos_R two_pos_R h1
  have h21 : (2 : R) + 1 = 3 := by grind
  rw [h21] at h; exact h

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

-- Basic calculus combinators
private theorem hasDerivAt_const_mul {f : R → R} {f' c t : R}
    (hf : RealCalculus.HasDerivAt f f' t) :
    RealCalculus.HasDerivAt (fun s => c * f s) (c * f') t := by
  have h := RealCalculus.hasDerivAt_mul (RealCalculus.hasDerivAt_const c t) hf
  have hval : (0 : R) * f t + c * f' = c * f' := by grind
  rw [hval] at h; exact h

private theorem hasDerivAt_neg {f : R → R} {f' t : R}
    (hf : RealCalculus.HasDerivAt f f' t) :
    RealCalculus.HasDerivAt (fun s => -f s) (-f') t := by
  have h := RealCalculus.hasDerivAt_sub (RealCalculus.hasDerivAt_const 0 t) hf
  have hfun : (fun s => (0 : R) - f s) = (fun s => -f s) := by funext s; grind
  have hval : (0 : R) - f' = -f' := by grind
  rw [hfun, hval] at h; exact h

private theorem hasDerivAt_div {f g : R → R} {f' g' t : R}
    (hf : RealCalculus.HasDerivAt f f' t) (hg : RealCalculus.HasDerivAt g g' t)
    (hg_ne : g t ≠ 0) :
    RealCalculus.HasDerivAt (fun s => f s / g s) ((f' * g t - f t * g') / (g t * g t)) t := by
  have hinv := RealCalculus.hasDerivAt_inv hg hg_ne
  have hmul := RealCalculus.hasDerivAt_mul hf hinv
  have hfun : (fun s => f s * (g s)⁻¹) = (fun s => f s / g s) := by
    funext s; rw [Lean.Grind.Field.div_eq_mul_inv]
  have hval : f' * (g t)⁻¹ + f t * -(g' / (g t * g t)) = (f' * g t - f t * g') / (g t * g t) := by
    grind
  rw [hfun, hval] at hmul; exact hmul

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
    dsimp [Vec3.dot]; grind
  rw [hval] at hsum; exact hsum

private theorem hasDerivAt_vec3_normSq {u : R → Vec3 R} {du : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) :
    RealCalculus.HasDerivAt (fun s => (u s).normSq) (2 * Vec3.dot (u t) du) t := by
  have h := hasDerivAt_vec3_dot hu hu
  have hval : Vec3.dot du (u t) + Vec3.dot (u t) du = 2 * Vec3.dot (u t) du := by
    dsimp [Vec3.dot]; grind
  rw [hval] at h; exact h

private theorem hasDerivAt_vec3_sub {u v : R → Vec3 R} {du dv : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) (hv : Vec3HasDerivAt v dv t) :
    Vec3HasDerivAt (fun s => Vec3.sub (u s) (v s)) (Vec3.sub du dv) t := by
  rcases hu with ⟨hux, huy, huz⟩
  rcases hv with ⟨hvx, hvy, hvz⟩
  exact ⟨RealCalculus.hasDerivAt_sub hux hvx,
         RealCalculus.hasDerivAt_sub huy hvy,
         RealCalculus.hasDerivAt_sub huz hvz⟩

private theorem hasDerivAt_vec3_outer {u : R → Vec3 R} {du : Vec3 R} {t : R}
    (hu : Vec3HasDerivAt u du t) :
    Mat3HasDerivAt (fun s => Mat3.outer (u s) (u s))
      (Mat3.add (Mat3.outer (u t) du) (Mat3.outer du (u t))) t := by
  rcases hu with ⟨hx, hy, hz⟩
  dsimp [Mat3HasDerivAt, Mat3.outer, Mat3.add]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · have h := RealCalculus.hasDerivAt_mul hx hx
    have hv : du.x * (u t).x + (u t).x * du.x = (u t).x * du.x + du.x * (u t).x := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hx hy
    have hv : du.x * (u t).y + (u t).x * du.y = (u t).x * du.y + du.x * (u t).y := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hx hz
    have hv : du.x * (u t).z + (u t).x * du.z = (u t).x * du.z + du.x * (u t).z := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hy hx
    have hv : du.y * (u t).x + (u t).y * du.x = (u t).y * du.x + du.y * (u t).x := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hy hy
    have hv : du.y * (u t).y + (u t).y * du.y = (u t).y * du.y + du.y * (u t).y := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hy hz
    have hv : du.y * (u t).z + (u t).y * du.z = (u t).y * du.z + du.y * (u t).z := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hz hx
    have hv : du.z * (u t).x + (u t).z * du.x = (u t).z * du.x + du.z * (u t).x := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hz hy
    have hv : du.z * (u t).y + (u t).z * du.y = (u t).z * du.y + du.z * (u t).y := by grind
    rwa [hv] at h
  · have h := RealCalculus.hasDerivAt_mul hz hz
    have hv : du.z * (u t).z + (u t).z * du.z = (u t).z * du.z + du.z * (u t).z := by grind
    rwa [hv] at h

-- ============================================================================
-- 5. Classical Collision-Free Newtonian 4-Body Solutions & Base Derivations
-- ============================================================================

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

/-- Differentiating sum m_i q_i(t) = 0 gives sum m_i v_i(t) = 0 on J. -/
theorem centered_implies_comVel_zero {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    comVec m (sol.vel t) = Vec3.zero := by
  rcases sol.deriv_pos t ht with ⟨⟨hx1, hy1, hz1⟩, ⟨hx2, hy2, hz2⟩, ⟨hx3, hy3, hz3⟩, ⟨hx4, hy4, hz4⟩⟩
  have hdx := RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m1) hx1) (hasDerivAt_const_mul (c := m.m2) hx2))
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m3) hx3) (hasDerivAt_const_mul (c := m.m4) hx4))
  have hdy := RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m1) hy1) (hasDerivAt_const_mul (c := m.m2) hy2))
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m3) hy3) (hasDerivAt_const_mul (c := m.m4) hy4))
  have hdz := RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m1) hz1) (hasDerivAt_const_mul (c := m.m2) hz2))
    (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul (c := m.m3) hz3) (hasDerivAt_const_mul (c := m.m4) hz4))
  have hc0x : RealCalculus.HasDerivAt (fun s => (comVec m (sol.pos s)).x) 0 t :=
    RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (congrArg Vec3.x (sol.centered u ⟨hua, hub⟩)).symm)
      (RealCalculus.hasDerivAt_const 0 t)
  have hc0y : RealCalculus.HasDerivAt (fun s => (comVec m (sol.pos s)).y) 0 t :=
    RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (congrArg Vec3.y (sol.centered u ⟨hua, hub⟩)).symm)
      (RealCalculus.hasDerivAt_const 0 t)
  have hc0z : RealCalculus.HasDerivAt (fun s => (comVec m (sol.pos s)).z) 0 t :=
    RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (congrArg Vec3.z (sol.centered u ⟨hua, hub⟩)).symm)
      (RealCalculus.hasDerivAt_const 0 t)
  have eqx := RealCalculus.hasDerivAt_unique hdx hc0x
  have eqy := RealCalculus.hasDerivAt_unique hdy hc0y
  have eqz := RealCalculus.hasDerivAt_unique hdz hc0z
  dsimp [comVec, Vec3.add, Vec3.smul, Vec3.zero]
  congr 1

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
    dsimp [virialDot]; grind
  rw [hval] at hsum; exact hsum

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
    dsimp [twiceKineticEnergy, virialDot, Vec3.normSq]; grind
  rw [hval, hacc, hvir] at hsum
  have hsub :
      2 * (twiceKineticEnergy m (sol.vel t) + -potentialEnergy m (sol.dist t)) =
      2 * (twiceKineticEnergy m (sol.vel t) - potentialEnergy m (sol.dist t)) := by grind
  rw [hsub] at hsum; exact hsum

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
    exact RealCalculus.hasDerivAt_unique (lagrange_jacobi_first_deriv sol hs) hd_const
  have hd2_zero := RealCalculus.hasDerivAt_congr_open ht.1 ht.2
    (fun u hua hub => (hI'_zero u ⟨hua, hub⟩).symm)
    (RealCalculus.hasDerivAt_const 0 t)
  have heq := RealCalculus.hasDerivAt_unique (lagrange_jacobi_second_deriv sol ht) hd2_zero
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  grind

-- ============================================================================
-- 6. Dynamical Proof of Wave-2 Theorem (a): Regular-Tetrahedron 4th-Order Obstruction
-- ============================================================================

private theorem pair_dist_hasDerivAt {qi qj : R → Vec3 R} {vi vj : Vec3 R} {rij : R → R} {a b t : R}
    (ht : OpenInterval a b t)
    (hpos : ∀ u, OpenInterval a b u → 0 < rij u ∧ rij u * rij u = distSq (qi u) (qj u))
    (hqi : Vec3HasDerivAt qi vi t) (hqj : Vec3HasDerivAt qj vj t) :
    RealCalculus.HasDerivAt rij
      (Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub vi vj) / rij t) t := by
  have hsub := hasDerivAt_vec3_sub hqi hqj
  have hsq := hasDerivAt_vec3_normSq hsub
  have hr := RealCalculus.hasDerivAt_pos_sqrt ht.1 ht.2 (fun u hua hub => hpos u ⟨hua, hub⟩) hsq
  have hr_ne : rij t ≠ 0 := pos_ne_zero (hpos t ht).1
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  have hval : 2 * Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub vi vj) / (2 * rij t) =
      Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub vi vj) / rij t := by grind
  rw [hval] at hr; exact hr

private theorem pair_U_hasDerivAt {mi mj : R} {qi qj : R → Vec3 R} {vi vj : Vec3 R} {rij : R → R} {a b t : R}
    (ht : OpenInterval a b t)
    (hpos : ∀ u, OpenInterval a b u → 0 < rij u ∧ rij u * rij u = distSq (qi u) (qj u))
    (hqi : Vec3HasDerivAt qi vi t) (hqj : Vec3HasDerivAt qj vj t) :
    RealCalculus.HasDerivAt (fun s => mi * mj / rij s)
      (pairU1 mi mj (rij t) (qi t) (qj t) vi vj) t := by
  have hdr := pair_dist_hasDerivAt ht hpos hqi hqj
  have hr_ne : rij t ≠ 0 := pos_ne_zero (hpos t ht).1
  have hdiv := hasDerivAt_div (RealCalculus.hasDerivAt_const (mi * mj) t) hdr hr_ne
  have hval :
      ((0 : R) * rij t - mi * mj * (Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub vi vj) / rij t)) /
        (rij t * rij t) =
      pairU1 mi mj (rij t) (qi t) (qj t) vi vj := by
    dsimp [pairU1]; grind
  rw [hval] at hdiv; exact hdiv

private theorem pair_U1_hasDerivAt {mi mj : R} {qi qj vi vj : R → Vec3 R} {ai aj : Vec3 R} {rij : R → R} {a b t : R}
    (ht : OpenInterval a b t)
    (hpos : ∀ u, OpenInterval a b u → 0 < rij u ∧ rij u * rij u = distSq (qi u) (qj u))
    (hqi : Vec3HasDerivAt qi (vi t) t) (hqj : Vec3HasDerivAt qj (vj t) t)
    (hvi : Vec3HasDerivAt vi ai t) (hvj : Vec3HasDerivAt vj aj t) :
    RealCalculus.HasDerivAt (fun s => pairU1 mi mj (rij s) (qi s) (qj s) (vi s) (vj s))
      (pairU2 mi mj (rij t) (qi t) (qj t) (vi t) (vj t) ai aj) t := by
  have hdr := pair_dist_hasDerivAt ht hpos hqi hqj
  have hr_ne : rij t ≠ 0 := pos_ne_zero (hpos t ht).1
  have hqij := hasDerivAt_vec3_sub hqi hqj
  have hvij := hasDerivAt_vec3_sub hvi hvj
  have hdot := hasDerivAt_vec3_dot hqij hvij
  have hnum := hasDerivAt_const_mul (c := mi * mj) hdot
  have hr2 := RealCalculus.hasDerivAt_mul hdr hdr
  have hr3 := RealCalculus.hasDerivAt_mul hr2 hdr
  have hr3_ne : rij t * rij t * rij t ≠ 0 := by grind
  have hdiv := hasDerivAt_div hnum hr3 hr3_ne
  have hneg := hasDerivAt_neg hdiv
  have hfun : (fun s => -(mi * mj * Vec3.dot (Vec3.sub (qi s) (qj s)) (Vec3.sub (vi s) (vj s)) /
                          (rij s * rij s * rij s))) =
              (fun s => pairU1 mi mj (rij s) (qi s) (qj s) (vi s) (vj s)) := rfl
  rw [hfun] at hneg
  let rv := rij t
  let d := Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub (vi t) (vj t))
  let s := Vec3.dot (Vec3.sub (vi t) (vj t)) (Vec3.sub (vi t) (vj t)) +
           Vec3.dot (Vec3.sub (qi t) (qj t)) (Vec3.sub ai aj)
  have halg :
      -((mi * mj * s * (rv * rv * rv) -
         mi * mj * d * ((d / rv * rv + rv * (d / rv)) * rv + rv * rv * (d / rv))) /
        ((rv * rv * rv) * (rv * rv * rv))) =
      -(mi * mj * s / (rv * rv * rv)) + 3 * mi * mj * (d * d) / (rv * rv * rv * rv * rv) := by
    have hrv : rv ≠ 0 := hr_ne
    grind
  change RealCalculus.HasDerivAt _
    (-((mi * mj * s * (rv * rv * rv) -
        mi * mj * d * ((d / rv * rv + rv * (d / rv)) * rv + rv * rv * (d / rv))) /
       ((rv * rv * rv) * (rv * rv * rv)))) t at hneg
  rw [halg] at hneg
  exact hneg

/-- Literal first time-derivative of gravitational potential U(t). -/
theorem potential_hasDerivAt_first {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    RealCalculus.HasDerivAt (fun s => potentialEnergy m (sol.dist s))
      (potentialFirstDeriv m (sol.pos t) (sol.vel t) (sol.dist t)) t := by
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  have d12 := pair_U_hasDerivAt (mi := m.m1) (mj := m.m2) ht
    (fun u hu => ⟨(sol.dist_pos u hu).1, (sol.dist_matches u hu).1⟩) hq1 hq2
  have d13 := pair_U_hasDerivAt (mi := m.m1) (mj := m.m3) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.1, (sol.dist_matches u hu).2.1⟩) hq1 hq3
  have d14 := pair_U_hasDerivAt (mi := m.m1) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.1, (sol.dist_matches u hu).2.2.1⟩) hq1 hq4
  have d23 := pair_U_hasDerivAt (mi := m.m2) (mj := m.m3) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.1, (sol.dist_matches u hu).2.2.2.1⟩) hq2 hq3
  have d24 := pair_U_hasDerivAt (mi := m.m2) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.2.1, (sol.dist_matches u hu).2.2.2.2.1⟩) hq2 hq4
  have d34 := pair_U_hasDerivAt (mi := m.m3) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.2.2, (sol.dist_matches u hu).2.2.2.2.2⟩) hq3 hq4
  exact RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add
        (RealCalculus.hasDerivAt_add
          (RealCalculus.hasDerivAt_add d12 d13) d14) d23) d24) d34

/-- Literal second time-derivative of gravitational potential U(t). -/
theorem potential_hasDerivAt_second {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    RealCalculus.HasDerivAt (fun s => potentialFirstDeriv m (sol.pos s) (sol.vel s) (sol.dist s))
      (potentialSecondDeriv m (sol.pos t) (sol.vel t) (sol.acc t) (sol.dist t)) t := by
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  rcases sol.deriv_vel t ht with ⟨hv1, hv2, hv3, hv4⟩
  have d12 := pair_U1_hasDerivAt (mi := m.m1) (mj := m.m2) ht
    (fun u hu => ⟨(sol.dist_pos u hu).1, (sol.dist_matches u hu).1⟩) hq1 hq2 hv1 hv2
  have d13 := pair_U1_hasDerivAt (mi := m.m1) (mj := m.m3) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.1, (sol.dist_matches u hu).2.1⟩) hq1 hq3 hv1 hv3
  have d14 := pair_U1_hasDerivAt (mi := m.m1) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.1, (sol.dist_matches u hu).2.2.1⟩) hq1 hq4 hv1 hv4
  have d23 := pair_U1_hasDerivAt (mi := m.m2) (mj := m.m3) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.1, (sol.dist_matches u hu).2.2.2.1⟩) hq2 hq3 hv2 hv3
  have d24 := pair_U1_hasDerivAt (mi := m.m2) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.2.1, (sol.dist_matches u hu).2.2.2.2.1⟩) hq2 hq4 hv2 hv4
  have d34 := pair_U1_hasDerivAt (mi := m.m3) (mj := m.m4) ht
    (fun u hu => ⟨(sol.dist_pos u hu).2.2.2.2.2, (sol.dist_matches u hu).2.2.2.2.2⟩) hq3 hq4 hv3 hv4
  exact RealCalculus.hasDerivAt_add
    (RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add
        (RealCalculus.hasDerivAt_add
          (RealCalculus.hasDerivAt_add d12 d13) d14) d23) d24) d34

/-- On any constant-I solution, U'(t) = 0 and U''(t) = 0 for all t in J
    (proved directly via (2T)' = 2 U' and 2T = U => U' = 0 => U'' = 0, no MVT needed!). -/
theorem constant_inertia_implies_U1_U2_zero {m : Masses4 R} {a b I0 : R}
    (sol : NewtonianSolution4 m a b)
    (hconst : ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0)
    {t : R} (ht : OpenInterval a b t) :
    potentialFirstDeriv m (sol.pos t) (sol.vel t) (sol.dist t) = 0 ∧
    potentialSecondDeriv m (sol.pos t) (sol.vel t) (sol.acc t) (sol.dist t) = 0 := by
  have hU1_all : ∀ s, OpenInterval a b s →
      potentialFirstDeriv m (sol.pos s) (sol.vel s) (sol.dist s) = 0 := by
    intro s hs
    rcases sol.deriv_vel s hs with ⟨hv1, hv2, hv3, hv4⟩
    have d2T : RealCalculus.HasDerivAt (fun u => twiceKineticEnergy m (sol.vel u))
        (2 * virialDot m (sol.vel s) (sol.acc s)) s := by
      have k1 := hasDerivAt_const_mul (c := m.m1) (hasDerivAt_vec3_normSq hv1)
      have k2 := hasDerivAt_const_mul (c := m.m2) (hasDerivAt_vec3_normSq hv2)
      have k3 := hasDerivAt_const_mul (c := m.m3) (hasDerivAt_vec3_normSq hv3)
      have k4 := hasDerivAt_const_mul (c := m.m4) (hasDerivAt_vec3_normSq hv4)
      have hsum := RealCalculus.hasDerivAt_add
        (RealCalculus.hasDerivAt_add (RealCalculus.hasDerivAt_add k1 k2) k3) k4
      have hval :
          m.m1 * (2 * Vec3.dot (sol.vel s).q1 (sol.acc s).q1) +
          m.m2 * (2 * Vec3.dot (sol.vel s).q2 (sol.acc s).q2) +
          m.m3 * (2 * Vec3.dot (sol.vel s).q3 (sol.acc s).q3) +
          m.m4 * (2 * Vec3.dot (sol.vel s).q4 (sol.acc s).q4) =
          2 * virialDot m (sol.vel s) (sol.acc s) := by
        dsimp [virialDot]; grind
      rw [hval] at hsum; exact hsum
    have d2T_eq_U : RealCalculus.HasDerivAt (fun u => potentialEnergy m (sol.dist u))
        (2 * virialDot m (sol.vel s) (sol.acc s)) s :=
      RealCalculus.hasDerivAt_congr_open hs.1 hs.2
        (fun u hua hub => constant_inertia_implies_virial sol hconst ⟨hua, hub⟩) d2T
    have dU := potential_hasDerivAt_first sol hs
    have heq := RealCalculus.hasDerivAt_unique d2T_eq_U dU
    rw [sol.newton_eq s hs, kinetic_deriv_eq_potentialFirstDeriv] at heq
    grind
  have hU2_zero : potentialSecondDeriv m (sol.pos t) (sol.vel t) (sol.acc t) (sol.dist t) = 0 := by
    have hd_const := RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (hU1_all u ⟨hua, hub⟩).symm)
      (RealCalculus.hasDerivAt_const 0 t)
    exact RealCalculus.hasDerivAt_unique (potential_hasDerivAt_second sol ht) hd_const
  exact ⟨hU1_all t ht, hU2_zero⟩

/-- WAVE-2 THEOREM (a): Exact Regular-Tetrahedron 4th-Order Obstruction
    (arbitrary positive masses, arbitrary angular momentum L).
    At any regular tetrahedron (r_ij = r0 > 0) with C_v = 0 and 2T = U:
      (1) U'' = (3 / r0^5) * sum_{i<j} m_i m_j (q_ij . v_ij)^2
      (2) 0 <= U''
      (3) U'' = 0 <-> all 6 pairwise radial velocities (q_ij . v_ij) = 0. -/
theorem regular_tetrahedron_obstruction_nonneg_and_iff
    (m : Masses4 R) (q v : Config4 R) (r : PairDistances4 R) (r0 : R)
    (hm : m.AllPositive) (hr0 : (0 : R) < r0)
    (hreg : r.IsRegular r0) (hmatch : r.MatchesConfig q)
    (hCv : comVec m v = Vec3.zero)
    (hvir : twiceKineticEnergy m v = potentialEnergy m r) :
    let U2 := potentialSecondDeriv m q v (newtonAccel m q r) r
    U2 = (3 / (r0 * r0 * r0 * r0 * r0)) * weightedRadialVelSqSum m q v ∧
    0 ≤ U2 ∧
    (U2 = 0 ↔
      Vec3.dot (Vec3.sub q.q1 q.q2) (Vec3.sub v.q1 v.q2) = 0 ∧
      Vec3.dot (Vec3.sub q.q1 q.q3) (Vec3.sub v.q1 v.q3) = 0 ∧
      Vec3.dot (Vec3.sub q.q1 q.q4) (Vec3.sub v.q1 v.q4) = 0 ∧
      Vec3.dot (Vec3.sub q.q2 q.q3) (Vec3.sub v.q2 v.q3) = 0 ∧
      Vec3.dot (Vec3.sub q.q2 q.q4) (Vec3.sub v.q2 v.q4) = 0 ∧
      Vec3.dot (Vec3.sub q.q3 q.q4) (Vec3.sub v.q3 v.q4) = 0) := by
  have hr0_ne : r0 ≠ 0 := pos_ne_zero hr0
  have heq := regular_tetrahedron_U_ddot_virial m q v r r0 hr0_ne hreg hmatch hCv hvir
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  have hcoef_pos : (0 : R) < 3 / (r0 * r0 * r0 * r0 * r0) :=
    div_pos_R three_pos_R (mul_pos_R (mul_pos_R (mul_pos_R (mul_pos_R hr0 hr0) hr0) hr0) hr0)
  have hcoef_ne : 3 / (r0 * r0 * r0 * r0 * r0) ≠ 0 := pos_ne_zero hcoef_pos
  have term_nonneg : ∀ (mi mj d : R), (0 : R) < mi → (0 : R) < mj → (0 : R) ≤ mi * mj * (d * d) := by
    intro mi mj d hmi hmj
    have hpos := mul_pos_R hmi hmj
    exact mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 (mi * mj)).mp hpos).1 (sq_nonneg_R d)
  have t12 := term_nonneg m.m1 m.m2 (Vec3.dot (Vec3.sub q.q1 q.q2) (Vec3.sub v.q1 v.q2)) hm1 hm2
  have t13 := term_nonneg m.m1 m.m3 (Vec3.dot (Vec3.sub q.q1 q.q3) (Vec3.sub v.q1 v.q3)) hm1 hm3
  have t14 := term_nonneg m.m1 m.m4 (Vec3.dot (Vec3.sub q.q1 q.q4) (Vec3.sub v.q1 v.q4)) hm1 hm4
  have t23 := term_nonneg m.m2 m.m3 (Vec3.dot (Vec3.sub q.q2 q.q3) (Vec3.sub v.q2 v.q3)) hm2 hm3
  have t24 := term_nonneg m.m2 m.m4 (Vec3.dot (Vec3.sub q.q2 q.q4) (Vec3.sub v.q2 v.q4)) hm2 hm4
  have t34 := term_nonneg m.m3 m.m4 (Vec3.dot (Vec3.sub q.q3 q.q4) (Vec3.sub v.q3 v.q4)) hm3 hm4
  have s123 := add_nonneg_R t12 t13
  have s1234 := add_nonneg_R s123 t14
  have s5 := add_nonneg_R s1234 t23
  have s6 := add_nonneg_R s5 t24
  have hsum_nonneg : (0 : R) ≤ weightedRadialVelSqSum m q v := add_nonneg_R s6 t34
  have hU2_nonneg : (0 : R) ≤ potentialSecondDeriv m q v (newtonAccel m q r) r := by
    rw [heq]
    exact mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 _).mp hcoef_pos).1 hsum_nonneg
  have hm1_ne := pos_ne_zero hm1
  have hm2_ne := pos_ne_zero hm2
  have hm3_ne := pos_ne_zero hm3
  have hm4_ne := pos_ne_zero hm4
  refine ⟨heq, hU2_nonneg, ?_⟩
  rw [heq]
  constructor
  · intro h0
    have hsum0 : weightedRadialVelSqSum m q v = 0 := by grind
    dsimp [weightedRadialVelSqSum] at hsum0
    have ⟨h5, h34⟩ := (add_nonneg_eq_zero_iff s6 t34).mp hsum0
    have ⟨h4, h24⟩ := (add_nonneg_eq_zero_iff s5 t24).mp h5
    have ⟨h3, h23⟩ := (add_nonneg_eq_zero_iff s1234 t23).mp h4
    have ⟨h2, h14⟩ := (add_nonneg_eq_zero_iff s123 t14).mp h3
    have ⟨h12, h13⟩ := (add_nonneg_eq_zero_iff t12 t13).mp h2
    refine ⟨by grind, by grind, by grind, by grind, by grind, by grind⟩
  · rintro ⟨d12, d13, d14, d23, d24, d34⟩
    dsimp [weightedRadialVelSqSum]
    rw [d12, d13, d14, d23, d24, d34]
    grind

/-- Full dynamical corollary of Theorem (a): at any regular-tetrahedron instant of a
    constant-I Newtonian 4-body solution, all 6 pairwise radial velocities vanish. -/
theorem constant_inertia_regular_tetrahedron_radial_vel_zero {m : Masses4 R} {a b I0 r0 : R}
    (sol : NewtonianSolution4 m a b)
    (hconst : ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0)
    {t : R} (ht : OpenInterval a b t) (hreg : (sol.dist t).IsRegular r0) :
    Vec3.dot (Vec3.sub (sol.pos t).q1 (sol.pos t).q2) (Vec3.sub (sol.vel t).q1 (sol.vel t).q2) = 0 ∧
    Vec3.dot (Vec3.sub (sol.pos t).q1 (sol.pos t).q3) (Vec3.sub (sol.vel t).q1 (sol.vel t).q3) = 0 ∧
    Vec3.dot (Vec3.sub (sol.pos t).q1 (sol.pos t).q4) (Vec3.sub (sol.vel t).q1 (sol.vel t).q4) = 0 ∧
    Vec3.dot (Vec3.sub (sol.pos t).q2 (sol.pos t).q3) (Vec3.sub (sol.vel t).q2 (sol.vel t).q3) = 0 ∧
    Vec3.dot (Vec3.sub (sol.pos t).q2 (sol.pos t).q4) (Vec3.sub (sol.vel t).q2 (sol.vel t).q4) = 0 ∧
    Vec3.dot (Vec3.sub (sol.pos t).q3 (sol.pos t).q4) (Vec3.sub (sol.vel t).q3 (sol.vel t).q4) = 0 := by
  have hr0_pos : (0 : R) < r0 := by rw [← hreg.1]; exact (sol.dist_pos t ht).1
  have hCv := centered_implies_comVel_zero sol ht
  have hvir := constant_inertia_implies_virial sol hconst ht
  have hU2 := (constant_inertia_implies_U1_U2_zero sol hconst ht).2
  rw [sol.newton_eq t ht] at hU2
  have hobs := regular_tetrahedron_obstruction_nonneg_and_iff
    m (sol.pos t) (sol.vel t) (sol.dist t) r0 sol.masses_pos hr0_pos hreg
    (sol.dist_matches t ht) hCv hvir
  exact hobs.2.2.mp hU2

-- ============================================================================
-- 7. Dynamical Proof of Wave-2 Theorem (b): L = 0 Inertia-Tensor Non-Stationarity
-- ============================================================================

/-- Literal time-derivative of the inertia tensor J(t) = sum m_i q_i(t) q_i(t)^T. -/
theorem inertia_tensor_hasDerivAt {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b) {t : R} (ht : OpenInterval a b t) :
    Mat3HasDerivAt (fun s => inertiaTensor m (sol.pos s))
      (inertiaTensorDeriv m (sol.pos t) (sol.vel t)) t := by
  rcases sol.deriv_pos t ht with ⟨hq1, hq2, hq3, hq4⟩
  rcases hasDerivAt_vec3_outer hq1 with ⟨a11, a12, a13, a21, a22, a23, a31, a32, a33⟩
  rcases hasDerivAt_vec3_outer hq2 with ⟨b11, b12, b13, b21, b22, b23, b31, b32, b33⟩
  rcases hasDerivAt_vec3_outer hq3 with ⟨c11, c12, c13, c21, c22, c23, c31, c32, c33⟩
  rcases hasDerivAt_vec3_outer hq4 with ⟨d11, d12, d13, d21, d22, d23, d31, d32, d33⟩
  dsimp [Mat3HasDerivAt, inertiaTensor, inertiaTensorDeriv, Mat3.add, Mat3.smul]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a11) (hasDerivAt_const_mul b11))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c11) (hasDerivAt_const_mul d11))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a12) (hasDerivAt_const_mul b12))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c12) (hasDerivAt_const_mul d12))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a13) (hasDerivAt_const_mul b13))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c13) (hasDerivAt_const_mul d13))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a21) (hasDerivAt_const_mul b21))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c21) (hasDerivAt_const_mul d21))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a22) (hasDerivAt_const_mul b22))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c22) (hasDerivAt_const_mul d22))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a23) (hasDerivAt_const_mul b23))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c23) (hasDerivAt_const_mul d23))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a31) (hasDerivAt_const_mul b31))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c31) (hasDerivAt_const_mul d31))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a32) (hasDerivAt_const_mul b32))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c32) (hasDerivAt_const_mul d32))
  · exact RealCalculus.hasDerivAt_add
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul a33) (hasDerivAt_const_mul b33))
      (RealCalculus.hasDerivAt_add (hasDerivAt_const_mul c33) (hasDerivAt_const_mul d33))

/-- WAVE-2 THEOREM (b): Exact L = 0 Inertia-Tensor Non-Stationarity.
    On any constant-I collision-free Newtonian 4-body solution with L(t) = 0,
    at any non-coplanar instant t in J (det X != 0), we have J'(t) != 0! -/
theorem zero_angMom_noncoplanar_inertia_nonstationary {m : Masses4 R} {a b I0 : R}
    (sol : NewtonianSolution4 m a b)
    (hconst : ∀ t, OpenInterval a b t → momentOfInertia m (sol.pos t) = I0)
    {t : R} (ht : OpenInterval a b t)
    (hnc : IsNonCoplanar (sol.pos t))
    (hL : angularMomentum m ⟨sol.pos t, sol.vel t⟩ = Vec3.zero) :
    inertiaTensorDeriv m (sol.pos t) (sol.vel t) ≠ Mat3.zero := by
  intro hJ'
  rcases sol.masses_pos with ⟨hm1, hm2, hm3, hm4⟩
  have hm_ne : m.AllNonzero := ⟨pos_ne_zero hm1, pos_ne_zero hm2, pos_ne_zero hm3, pos_ne_zero hm4⟩
  have hCv := centered_implies_comVel_zero sol ht
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  have hzero := zero_angMom_stationary_inertia_implies_zero_vel
    h2ne m (sol.pos t) (sol.vel t) hm_ne hCv hnc hL hJ'
  have hvir := constant_inertia_implies_virial sol hconst ht
  have hUpos := potentialEnergy_pos m (sol.dist t) sol.masses_pos (sol.dist_pos t ht)
  rw [hzero.2.2.2.2] at hvir
  rw [← hvir] at hUpos
  have hbad := (RealCalculus.lt_iff_le_not_le (0 : R) 0).mp hUpos
  exact hbad.2 hbad.1

-- ============================================================================
-- 8. Dynamical Proof of Wave-2 Theorem (c): Tumbling-Coplanar Identities (OB-4)
-- ============================================================================

/-- WAVE-2 THEOREM (c): Exact Tumbling-Coplanar Fundamental Identities (OB-4).
    Whenever a classical Newtonian 4-body solution stays coplanar in a C^2 moving plane
    q_i(s) . n(s) = 0 on J (with ||n(s)||^2 = 1), at every t in J:
      (1) n(t) . n'(t) = 0
      (2) n(t) x L(t) + J(t) n'(t) = 0
      (3) 2 n'(t) . v_i(t) + n''(t) . q_i(t) = 0  for all i = 1, 2, 3, 4. -/
theorem ob4_tumbling_coplanar_fundamental_identities {m : Masses4 R} {a b : R}
    (sol : NewtonianSolution4 m a b)
    (n ndot nddot : R → Vec3 R)
    (hn_unit : ∀ s, OpenInterval a b s → (n s).normSq = 1)
    (hn_deriv1 : ∀ s, OpenInterval a b s → Vec3HasDerivAt n (ndot s) s)
    (hn_deriv2 : ∀ s, OpenInterval a b s → Vec3HasDerivAt ndot (nddot s) s)
    (hcop : ∀ s, OpenInterval a b s →
      Vec3.dot (sol.pos s).q1 (n s) = 0 ∧
      Vec3.dot (sol.pos s).q2 (n s) = 0 ∧
      Vec3.dot (sol.pos s).q3 (n s) = 0 ∧
      Vec3.dot (sol.pos s).q4 (n s) = 0)
    {t : R} (ht : OpenInterval a b t) :
    Vec3.dot (n t) (ndot t) = 0 ∧
    Vec3.add (Vec3.cross (n t) (angularMomentum m ⟨sol.pos t, sol.vel t⟩))
             (Mat3.mulVec (inertiaTensor m (sol.pos t)) (ndot t)) = Vec3.zero ∧
    (2 * Vec3.dot (ndot t) (sol.vel t).q1 + Vec3.dot (nddot t) (sol.pos t).q1 = 0 ∧
     2 * Vec3.dot (ndot t) (sol.vel t).q2 + Vec3.dot (nddot t) (sol.pos t).q2 = 0 ∧
     2 * Vec3.dot (ndot t) (sol.vel t).q3 + Vec3.dot (nddot t) (sol.pos t).q3 = 0 ∧
     2 * Vec3.dot (ndot t) (sol.vel t).q4 + Vec3.dot (nddot t) (sol.pos t).q4 = 0) := by
  have h2ne : (2 : R) ≠ 0 := pos_ne_zero two_pos_R
  -- (1) n . n' = 0 from ||n||^2 = 1
  have hn_orth : Vec3.dot (n t) (ndot t) = 0 := by
    have hd1 := hasDerivAt_vec3_normSq (hn_deriv1 t ht)
    have hd0 := RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (hn_unit u ⟨hua, hub⟩).symm)
      (RealCalculus.hasDerivAt_const 1 t)
    have heq := RealCalculus.hasDerivAt_unique hd1 hd0
    grind
  -- Helper: differentiate q_i(s) . n(s) = 0 twice
  have first_deriv_body : ∀ (qf vf : R → Vec3 R),
      (∀ s, OpenInterval a b s → Vec3HasDerivAt qf (vf s) s) →
      (∀ s, OpenInterval a b s → Vec3.dot (qf s) (n s) = 0) →
      ∀ s, OpenInterval a b s → Vec3.dot (vf s) (n s) + Vec3.dot (qf s) (ndot s) = 0 := by
    intro qf vf hqd hq0 s hs
    have hd1 := hasDerivAt_vec3_dot (hqd s hs) (hn_deriv1 s hs)
    have hd0 := RealCalculus.hasDerivAt_congr_open hs.1 hs.2
      (fun u hua hub => (hq0 u ⟨hua, hub⟩).symm)
      (RealCalculus.hasDerivAt_const 0 s)
    exact RealCalculus.hasDerivAt_unique hd1 hd0
  have second_deriv_body : ∀ (qf vf af : R → Vec3 R),
      (∀ s, OpenInterval a b s → Vec3HasDerivAt qf (vf s) s) →
      (∀ s, OpenInterval a b s → Vec3HasDerivAt vf (af s) s) →
      (∀ s, OpenInterval a b s → Vec3.dot (qf s) (n s) = 0) →
      Vec3.dot (af t) (n t) = 0 →
      2 * Vec3.dot (ndot t) (vf t) + Vec3.dot (nddot t) (qf t) = 0 := by
    intro qf vf af hqd hvd hq0 han
    have hfd := first_deriv_body qf vf hqd hq0
    have hd_a := hasDerivAt_vec3_dot (hvd t ht) (hn_deriv1 t ht)
    have hd_b := hasDerivAt_vec3_dot (hqd t ht) (hn_deriv2 t ht)
    have hd_sum := RealCalculus.hasDerivAt_add hd_a hd_b
    have hd0 := RealCalculus.hasDerivAt_congr_open ht.1 ht.2
      (fun u hua hub => (hfd u ⟨hua, hub⟩).symm)
      (RealCalculus.hasDerivAt_const 0 t)
    have heq := RealCalculus.hasDerivAt_unique hd_sum hd0
    have hcomm1 : Vec3.dot (vf t) (ndot t) = Vec3.dot (ndot t) (vf t) := by dsimp [Vec3.dot]; grind
    have hcomm2 : Vec3.dot (qf t) (nddot t) = Vec3.dot (nddot t) (qf t) := by dsimp [Vec3.dot]; grind
    grind
  -- Apply first derivative to all 4 bodies
  have hd1 := first_deriv_body (fun s => (sol.pos s).q1) (fun s => (sol.vel s).q1)
    (fun s hs => (sol.deriv_pos s hs).1) (fun s hs => (hcop s hs).1) t ht
  have hd2 := first_deriv_body (fun s => (sol.pos s).q2) (fun s => (sol.vel s).q2)
    (fun s hs => (sol.deriv_pos s hs).2.1) (fun s hs => (hcop s hs).2.1) t ht
  have hd3 := first_deriv_body (fun s => (sol.pos s).q3) (fun s => (sol.vel s).q3)
    (fun s hs => (sol.deriv_pos s hs).2.2.1) (fun s hs => (hcop s hs).2.2.1) t ht
  have hd4 := first_deriv_body (fun s => (sol.pos s).q4) (fun s => (sol.vel s).q4)
    (fun s hs => (sol.deriv_pos s hs).2.2.2) (fun s hs => (hcop s hs).2.2.2) t ht
  rcases hcop t ht with ⟨hq1, hq2, hq3, hq4⟩
  -- (2) n x L + J n' = 0
  have hJL := ob4_angmom_normal_identity m (sol.pos t) (sol.vel t) (n t) (ndot t)
    hq1 hq2 hq3 hq4 hd1 hd2 hd3 hd4
  -- (3) a_i . n = 0 from Newton's equations, hence 2 n' . v_i + n'' . q_i = 0
  have ha_orth := ob4_accel_dot_normal_zero m (sol.pos t) (sol.dist t) (n t) hq1 hq2 hq3 hq4
  have hacc := sol.newton_eq t ht
  rw [← hacc] at ha_orth
  rcases ha_orth with ⟨ha1, ha2, ha3, ha4⟩
  have heq1 := second_deriv_body (fun s => (sol.pos s).q1) (fun s => (sol.vel s).q1) (fun s => (sol.acc s).q1)
    (fun s hs => (sol.deriv_pos s hs).1) (fun s hs => (sol.deriv_vel s hs).1) (fun s hs => (hcop s hs).1) ha1
  have heq2 := second_deriv_body (fun s => (sol.pos s).q2) (fun s => (sol.vel s).q2) (fun s => (sol.acc s).q2)
    (fun s hs => (sol.deriv_pos s hs).2.1) (fun s hs => (sol.deriv_vel s hs).2.1) (fun s hs => (hcop s hs).2.1) ha2
  have heq3 := second_deriv_body (fun s => (sol.pos s).q3) (fun s => (sol.vel s).q3) (fun s => (sol.acc s).q3)
    (fun s hs => (sol.deriv_pos s hs).2.2.1) (fun s hs => (sol.deriv_vel s hs).2.2.1) (fun s hs => (hcop s hs).2.2.1) ha3
  have heq4 := second_deriv_body (fun s => (sol.pos s).q4) (fun s => (sol.vel s).q4) (fun s => (sol.acc s).q4)
    (fun s hs => (sol.deriv_pos s hs).2.2.2) (fun s hs => (sol.deriv_vel s hs).2.2.2) (fun s hs => (hcop s hs).2.2.2) ha4
  exact ⟨hn_orth, hJL, ⟨heq1, heq2, heq3, heq4⟩⟩

/-- OB-4 Corollary for L = 0: if L = 0 and J n' = 0 (with positive masses),
    then q_i . n' = 0 for all i = 1..4 (so no non-collinear L = 0 coplanar motion can tumble!). -/
theorem ob4_zero_angmom_forces_q_orthog_ndot
    (m : Masses4 R) (q : Config4 R) (ndot : Vec3 R)
    (hm : m.AllPositive)
    (hJndot : Mat3.mulVec (inertiaTensor m q) ndot = Vec3.zero) :
    Vec3.dot q.q1 ndot = 0 ∧ Vec3.dot q.q2 ndot = 0 ∧
    Vec3.dot q.q3 ndot = 0 ∧ Vec3.dot q.q4 ndot = 0 := by
  have hquad : Vec3.dot ndot (Mat3.mulVec (inertiaTensor m q) ndot) =
      m.m1 * (Vec3.dot q.q1 ndot * Vec3.dot q.q1 ndot) +
      m.m2 * (Vec3.dot q.q2 ndot * Vec3.dot q.q2 ndot) +
      m.m3 * (Vec3.dot q.q3 ndot * Vec3.dot q.q3 ndot) +
      m.m4 * (Vec3.dot q.q4 ndot * Vec3.dot q.q4 ndot) := by
    dsimp [inertiaTensor, Mat3.mulVec, Mat3.add, Mat3.smul, Mat3.outer, Vec3.dot]; grind
  rw [hJndot] at hquad
  have h0 : Vec3.dot ndot Vec3.zero = 0 := by dsimp [Vec3.dot, Vec3.zero]; grind
  rw [h0] at hquad
  rcases hm with ⟨hm1, hm2, hm3, hm4⟩
  have t1 := mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 m.m1).mp hm1).1 (sq_nonneg_R (Vec3.dot q.q1 ndot))
  have t2 := mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 m.m2).mp hm2).1 (sq_nonneg_R (Vec3.dot q.q2 ndot))
  have t3 := mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 m.m3).mp hm3).1 (sq_nonneg_R (Vec3.dot q.q3 ndot))
  have t4 := mul_nonneg_R ((RealCalculus.lt_iff_le_not_le 0 m.m4).mp hm4).1 (sq_nonneg_R (Vec3.dot q.q4 ndot))
  have s12 := add_nonneg_R t1 t2
  have s123 := add_nonneg_R s12 t3
  have ⟨h123, h4⟩ := (add_nonneg_eq_zero_iff s123 t4).mp hquad.symm
  have ⟨h12, h3⟩ := (add_nonneg_eq_zero_iff s12 t3).mp h123
  have ⟨h1, h2⟩ := (add_nonneg_eq_zero_iff t1 t2).mp h12
  have hm1_ne := pos_ne_zero hm1
  have hm2_ne := pos_ne_zero hm2
  have hm3_ne := pos_ne_zero hm3
  have hm4_ne := pos_ne_zero hm4
  exact ⟨by grind, by grind, by grind, by grind⟩

end Calculus

-- ============================================================================
-- 9. Axiom Audit Receipts (Must report ONLY [propext, Classical.choice, Quot.sound])
-- ============================================================================

#print axioms regular_tetrahedron_U_ddot_general
#print axioms regular_tetrahedron_U_ddot_virial
#print axioms regular_tetrahedron_obstruction_nonneg_and_iff
#print axioms constant_inertia_regular_tetrahedron_radial_vel_zero
#print axioms inertia_deriv_add_angMomMatrix
#print axioms zero_angMom_stationary_inertia_implies_zero_vel
#print axioms inertia_tensor_hasDerivAt
#print axioms zero_angMom_noncoplanar_inertia_nonstationary
#print axioms ob4_angmom_normal_identity
#print axioms ob4_accel_dot_normal_zero
#print axioms ob4_tumbling_coplanar_fundamental_identities
#print axioms ob4_zero_angmom_forces_q_orthog_ndot
#print axioms baryArea_sum_identities
#print axioms vertical_velocity_coplanarity_law
#print axioms raychaudhuri_trace_decomposition
#print axioms newton_edgeMatrix_accel_factorization
#print axioms newton_edgeForceMat_trace

end Spatial4BodySaariW2
