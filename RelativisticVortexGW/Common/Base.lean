import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace RelativisticVortexGW.Common

/-!
# Базовые определения проекта RelativisticVortexGW
Феноменологические конформные профили перенормировки транспортных коэффициентов
и базовые евклидовы пространства для модового и байесовского анализа.
-/

/-- Феноменологический квадратичный конформный профиль: φ²(ω) = 1 + κ ω² -/
def conformalFactorSqQuad (kappa omega : ℝ) : ℝ :=
  1 + kappa * omega ^ 2

/-- Феноменологический логарифмический конформный профиль: φ²(w) = 1 + κ w² ln(1 + (w/ω₀)²) -/
noncomputable def conformalFactorSqLog (kappa omega0 omega : ℝ) : ℝ :=
  1 + kappa * omega ^ 2 * Real.log (1 + (omega / omega0) ^ 2)

theorem conformalFactorSqQuad_ge_one {kappa : ℝ} (omega : ℝ) (hkap : 0 ≤ kappa) :
    1 ≤ conformalFactorSqQuad kappa omega := by
  unfold conformalFactorSqQuad
  nlinarith [sq_nonneg omega]

theorem conformalFactorSqQuad_pos {kappa : ℝ} (omega : ℝ) (hkap : 0 ≤ kappa) :
    0 < conformalFactorSqQuad kappa omega := by
  linarith [conformalFactorSqQuad_ge_one omega hkap]

theorem conformalFactorSqLog_ge_one {kappa : ℝ} (omega0 omega : ℝ) (hkap : 0 ≤ kappa) :
    1 ≤ conformalFactorSqLog kappa omega0 omega := by
  unfold conformalFactorSqLog
  have h1 : 1 ≤ 1 + (omega / omega0) ^ 2 := by nlinarith [sq_nonneg (omega / omega0)]
  have h2 : 0 ≤ Real.log (1 + (omega / omega0) ^ 2) := Real.log_nonneg h1
  have h3 : 0 ≤ kappa * omega ^ 2 * Real.log (1 + (omega / omega0) ^ 2) := by positivity
  linarith

theorem conformalFactorSqLog_pos {kappa : ℝ} (omega0 omega : ℝ) (hkap : 0 ≤ kappa) :
    0 < conformalFactorSqLog kappa omega0 omega := by
  linarith [conformalFactorSqLog_ge_one omega0 omega hkap]

/-- Нетривиальный свидетель строгого превышения единицы для обоих профилей при ω ≠ 0 -/
theorem witness_conformal_profiles :
    1 < conformalFactorSqQuad 1 1 ∧
    1 < conformalFactorSqLog 1 1 1 := by
  refine ⟨?_, ?_⟩
  · unfold conformalFactorSqQuad
    norm_num
  · unfold conformalFactorSqLog
    have hlog : 0 < Real.log (1 + (1 / 1 : ℝ) ^ 2) := Real.log_pos (by norm_num)
    linarith

/-- Конечномерное вещественное евклидово пространство для векторов SNR и модовых разложений -/
abbrev EucVec (n : ℕ) := EuclideanSpace ℝ (Fin n)

abbrev Vec3 := Fin 3 → ℝ
abbrev Euc3 := EucVec 3

noncomputable def vec3ToEuc3Equiv : Vec3 ≃ₗ[ℝ] Euc3 :=
  (WithLp.linearEquiv 2 ℝ (Fin 3 → ℝ)).symm

def dotVec3 (u w : Vec3) : ℝ :=
  u 0 * w 0 + u 1 * w 1 + u 2 * w 2

theorem dotVec3_eq_inner_euc3 (u w : Vec3) :
    dotVec3 u w = @inner ℝ Euc3 _ (vec3ToEuc3Equiv u) (vec3ToEuc3Equiv w) := by
  rw [EuclideanSpace.inner_eq_star_dotProduct]
  unfold dotVec3 vec3ToEuc3Equiv dotProduct
  simp [Fin.sum_univ_three]
  ring

theorem witness_euc3_orthonormal :
    ∃ (u w : Vec3), dotVec3 u w = 0 ∧ dotVec3 u u = 1 := by
  refine ⟨![1, 0, 0], ![0, 1, 0], ?_, ?_⟩ <;> simp [dotVec3]

end RelativisticVortexGW.Common

#print axioms RelativisticVortexGW.Common.conformalFactorSqQuad_ge_one
#print axioms RelativisticVortexGW.Common.conformalFactorSqLog_ge_one
#print axioms RelativisticVortexGW.Common.witness_conformal_profiles
#print axioms RelativisticVortexGW.Common.dotVec3_eq_inner_euc3
#print axioms RelativisticVortexGW.Common.witness_euc3_orthonormal