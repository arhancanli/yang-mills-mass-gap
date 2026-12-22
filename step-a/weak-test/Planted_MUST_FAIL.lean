import WB4

/-! This file must NOT compile.  It claims the conclusion of the theorem for the `q`-th
weight (index `q - 1`) in place of the `(q+1)`-st (index `q`), and uses the theorem as
proof.  `WB5.variant_index_false` shows that the claim is false. -/

namespace QV.WeakBox

theorem planted (F : BoxFamily) {q B : ℕ} (hq : 1 ≤ q)
    (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1) (h : F.Test q B η)
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B) :
    F.x (fun j => 2 ^ k * w j) (q - 1) ^ q ≤
      cA q B ^ 6 * η * F.x (fun j => 2 ^ k * w j) 0 ^ q :=
  (F.weak_test hq hB hη h k w hw).2.2

end QV.WeakBox
