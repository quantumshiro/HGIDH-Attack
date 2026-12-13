import Validation
namespace Validation
-- The carry may depend on the entire path, newest digit first.
abbrev Carry := Mat → List Mat → Bool
def paths (f : Carry) (m : Mat) (history : List Mat) : Nat → List (List Mat)
  | 0 => [history]
  | n+1 =>
    (allMatrices.filter (fun h => differential m h == f m history)).flatMap
      (fun h => paths f m (h :: history) n)

theorem flatCount {α β : Type} (xs : List α) (g : α → List β) (k : Nat)
    (hg : ∀ x ∈ xs, (g x).length = k) :
    (xs.flatMap g).length = xs.length * k := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hh := hg x (by simp)
    have ht := ih (fun y hy => hg y (by simp [hy]))
    simp only [List.flatMap_cons, List.length_append, List.length_cons, hh, ht, Nat.add_mul]
    omega

theorem pathCount (f : Carry) (m : Mat) (hm : nonsingular m = true)
    (n : Nat) (p : List Mat) : (paths f m p n).length = 8^n := by
  induction n generalizing p with
  | zero => simp [paths]
  | succ n ih =>
    rcases m with ⟨a,b,c,d⟩
    rw [paths, flatCount _ _ (8^n) (fun h _ => ih (h :: p)),
        liftCount a b c d _ hm, Nat.pow_succ, Nat.mul_comm]

def population (f : Carry) (test : Mat → Bool) (n : Nat) :=
  ((valid.filter test).flatMap (fun m => paths f m [] n)).length

theorem populationCount (f : Carry) (test : Mat → Bool) (n : Nat) :
    population f test n = (valid.filter test).length * 8^n := by
  unfold population
  apply flatCount
  intro m h
  exact pathCount f m (List.mem_filter.mp (List.mem_filter.mp h).1).2 n []

theorem allDepths (f : Carry) (n : Nat) :
    population f (fun _ => true) n = 6 * 8^n ∧
    population f orderOK n = 3 * 8^n ∧
    population f passes n = 2 * 8^n := by
  simp only [populationCount, counts.2.1, counts.2.2, (show (valid.filter (fun _ => true)).length = 6 by decide),
    and_self]

theorem detExpansion (a b c d x y z w q : Int) :
    (a+q*x)*(d+q*w)-(b+q*y)*(c+q*z)+1 =
    a*d-b*c+1 + q*(d*x-c*y-b*z+a*w) + q*q*(x*w-y*z) := by
  grind
end Validation

namespace Validation
-- The actual integer determinant test reduces to a single parity constraint.
theorem liftCriterion (a b c d x y z w q t r : Int)
    (pos : 0 < q) (even : q = 2*r) (carry : a*d-b*c+1 = q*t) :
    (2*q ∣ (a+q*x)*(d+q*w)-(b+q*y)*(c+q*z)+1) ↔
    (2 ∣ t + (d*x-c*y-b*z+a*w)) := by
  rw [detExpansion, carry]
  constructor
  · rintro ⟨u, hu⟩
    refine ⟨u-r*(x*w-y*z), ?_⟩
    apply Int.eq_of_mul_eq_mul_left (show q ≠ 0 by omega)
    grind
  · rintro ⟨u, hu⟩
    refine ⟨u+r*(x*w-y*z), ?_⟩
    grind
end Validation
