import Std

/-!
An abstract machine-checked core of the HGIDH recovery argument.

Algebraic geometry supplies the hypotheses (`dualKillsPublic`, cardinality
equalities, and `imageComplete`).  These theorems verify the logical steps
from those hypotheses to dual-kernel exposure, original-kernel recovery,
matrix recovery, candidate uniqueness, and session-key compromise.
-/

namespace HGIDH

section Kernels

variable {A J : Type} {zeroA : A} {zeroJ : J}
variable (φ : A → J) (dual : J → A)

def Kernel (f : A → J) (zero : J) : A → Prop := fun x => f x = zero

def ImageOf (f : J → A) (domain : J → Prop) : A → Prop :=
  fun x => ∃ t, domain t ∧ f t = x

/-- Lemma 1 after the finite-cardinality step: the public span is the entire
dual kernel, not merely a subset. -/
theorem dualKernelExposed
    (publicSpan dualKernel : J → Prop)
    (dualKillsPublic : ∀ x, publicSpan x → dualKernel x)
    (equalOrderClosesInclusion : ∀ x, dualKernel x → publicSpan x) :
    ∀ x, dualKernel x ↔ publicSpan x := by
  intro x
  exact ⟨equalOrderClosesInclusion x, dualKillsPublic x⟩

/-- Lemma 3: once both inclusions are certified (the second comes from the
`N^4/N^2=N^2` count), the image of N-torsion under the dual is the original
kernel. -/
theorem originalKernelIsDualImage
    (torsion : J → Prop) (originalKernel : A → Prop)
    (imageLandsInKernel : ∀ t, torsion t → originalKernel (dual t))
    (imageComplete : ∀ x, originalKernel x →
      ∃ t, torsion t ∧ dual t = x) :
    ∀ x, originalKernel x ↔ ImageOf dual torsion x := by
  intro x
  constructor
  · exact imageComplete x
  · rintro ⟨t, ht, rfl⟩
    exact imageLandsInKernel t ht

end Kernels

section MatrixRecovery

variable {R : Type}

/-- Lemma 4 in any associative matrix monoid: from Y=M X and a certified
right inverse of X, recover M=Y X^{-1}. -/
theorem recoverMatrix (op : R → R → R) (one M X Y Xinv : R)
    (associative : ∀ a b c, op (op a b) c = op a (op b c))
    (rightOne : ∀ a, op a one = a)
    (graphEquation : Y = op M X) (rightInverse : op X Xinv = one) :
    op Y Xinv = M := by
  calc
    op Y Xinv = op (op M X) Xinv := by rw [graphEquation]
    _ = op M (op X Xinv) := associative M X Xinv
    _ = op M one := by rw [rightInverse]
    _ = M := rightOne M

/-- The direct public-image formula B=(I-M)^{-1} implies M=I-B^{-1}.
Written additively over a ring, this is exactly the paper formula. -/
theorem recoverFromPublicCoordinates (M Binv : Int)
    (inverseIdentity : Binv = 1 - M) :
    M = 1 - Binv := by
  omega

end MatrixRecovery

section Regeneration

variable {Secret Public Session : Type}

/-- Exhaustive public-key regeneration makes a candidate unique whenever the
public-key map is injective on the admitted candidate list.  This is the
list-local condition used by the attack; no global injectivity assumption on
all syntactically possible secret keys is needed. -/
theorem regenerationSelectsSecret
    (pub : Secret → Public) (admitted : Secret → Prop)
    (secret candidate : Secret)
    (secretAdmitted : admitted secret)
    (candidateAdmitted : admitted candidate)
    (publicInjectiveOnAdmitted : ∀ x, admitted x → ∀ y, admitted y →
      pub x = pub y → x = y)
    (samePublic : pub candidate = pub secret) :
    candidate = secret :=
  publicInjectiveOnAdmitted candidate candidateAdmitted secret secretAdmitted
    samePublic

/-- Protocol-level reduction used in the CryptoVerif model: an exact
public-key recovery function computes the honest session key. -/
theorem recoveredSessionKey
    (pub : Secret → Public)
    (recover : Public → Secret)
    (exchange : Secret → Public → Session)
    (exactRecovery : ∀ s, recover (pub s) = s)
    (alice bob : Secret) :
    exchange (recover (pub alice)) (pub bob) =
      exchange alice (pub bob) := by
  rw [exactRecovery]

end Regeneration

end HGIDH
