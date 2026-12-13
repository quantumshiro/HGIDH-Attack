import Std
namespace Validation
-- Entries in row-major order over F₂.
abbrev Mat := Bool × Bool × Bool × Bool
def bits := [false, true]
def allMatrices : List Mat := bits.flatMap fun a => bits.flatMap fun b =>
  bits.flatMap fun c => bits.map fun d => (a,b,c,d)
def nonsingular : Mat → Bool
  | (a,b,c,d) => (a && d) ^^ (b && c)
def fixedVec (m : Mat) (x y : Bool) : Bool :=
  let (a,b,c,d) := m
  ((((a && x) ^^ (b && y)) == x) &&
   (((c && x) ^^ (d && y)) == y))
def orderOK (m : Mat) : Bool :=
  !(fixedVec m true false) && !(fixedVec m false true)
def passes (m : Mat) : Bool := orderOK m && !(fixedVec m true true)
def valid := allMatrices.filter nonsingular
theorem complete : ∀ a b c d : Bool, (a,b,c,d) ∈ allMatrices := by decide
theorem uniqueEntries : allMatrices.Nodup := by decide
theorem counts :
    valid.length = 6 ∧ (valid.filter orderOK).length = 3 ∧
    (valid.filter passes).length = 2 := by decide
-- Verify the binary linear constraint on the next four digits, for either RHS.
def differential (m h : Mat) : Bool :=
  let (a,b,c,d) := m
  let (x,y,z,w) := h
  (d && x) ^^ (c && y) ^^ (b && z) ^^ (a && w)
theorem liftCount : ∀ a b c d rhs : Bool,
    nonsingular (a,b,c,d) = true →
    (allMatrices.filter (fun h => differential (a,b,c,d) h == rhs)).length = 8 := by
  decide
-- Abstract quotient criterion, for the subgroup interpretation only.
theorem quotientImage {A B V : Type} (R : A → Prop) (φ : A → B)
    (π : B → V) (zero : V)
    (kernel : ∀ b, π b = zero ↔ ∃ a, R a ∧ φ a = b) :
    ∀ a, R a → π (φ a) = zero := by
  intro a ha
  exact (kernel _).mpr ⟨a,ha,rfl⟩
end Validation
