import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace CriticalMatter

noncomputable def angle : ℝ := Real.pi / 2
noncomputable def critical : ℝ := 2 / (angle + 1 / angle)

theorem angle_bounds : 1.57 < angle ∧ angle < 1.571 := by
  unfold angle
  constructor <;> linarith [Real.pi_gt_d4, Real.pi_lt_d4]

theorem threshold : 0.9 < critical ∧ critical < 0.91 := by
  obtain ⟨ha, hb⟩ := angle_bounds
  have hp : 0 < angle := by linarith
  have hd : 0 < angle + 1 / angle := by positivity
  have hq : 0.63 < 1 / angle := (lt_div_iff₀ hp).2 (by linarith)
  have hr : 1 / angle < 0.64 := (div_lt_iff₀ hp).2 (by linarith)
  unfold critical
  exact ⟨(lt_div_iff₀ hd).2 (by linarith), (div_lt_iff₀ hd).2 (by linarith)⟩

theorem sharp_cancel (b : ℝ) :
    2 * (b ^ 2 / angle) = critical * (b ^ 2 + (b / angle) ^ 2) := by
  have hp : 0 < angle := by linarith [angle_bounds.1]
  have hd : 0 < angle + 1 / angle := by positivity
  unfold critical
  field_simp

/-- Radial energy after multiplication by r, with u = r ∂ᵣf and v = r ∂ᵣg. -/
theorem radial_flux (u v f g : ℝ) :
    2 * u^2 + (-v - 2*g)^2 + v^2 + 2*g^2 =
    2 * ((u + f)^2 + (-v - 2*g)^2) -
    2 * (f^2 + g^2 + 2*f*u + 2*g*v) := by ring

/-- Differential form of the boundary identity for the harmonic moment. -/
theorem flux_identity {H J : ℝ → ℝ} {h j s : ℝ}
    (hh : HasDerivAt H h s) (hj : HasDerivAt J j s) :
    HasDerivAt (fun x => 2 * H x * J x - H x * H x)
      (((H s - h)^2 - (H s - j)^2) - (h - J s)^2 + (J s)^2 + j^2) s := by
  convert ((hh.const_mul 2).mul hj).sub (hh.mul hh) using 1
  ring

theorem exterior_min (w y : ℝ) :
    -(27 / 256) * w ^ 4 ≤ y ^ 4 - w * y ^ 3 := by
  have h : 0 ≤ (4*y - 3*w)^2 * ((4*y + w)^2 + 2*w^2) := by positivity
  linarith only [h]

theorem angular_trace (x y : ℝ) :
    2 * x * y ≤ 6/5 * x^2 + 5/6 * y^2 := by
  nlinarith [sq_nonneg (6*x - 5*y)]

/-- The input hb follows from the angular moment identity after integration. -/
theorem bulk (x y b j g : ℝ) (hx : 0 ≤ x)
    (hb : g - (b / angle)^2 ≤ angle / 3 * x + j) :
    1.5 * x + 2 * y - critical * j ≤
      2 * (x + y + b^2 / angle) - critical * (b^2 + g) := by
  have hk : 0 ≤ critical := by linarith [threshold.1]
  have hka : critical * angle ≤ 1.5 := by
    nlinarith [threshold.2, angle_bounds.2]
  have h := mul_le_mul_of_nonneg_left hb hk
  linarith only [h, sharp_cancel b, mul_le_mul_of_nonneg_right hka hx]

/-- The two trace inequalities and the regular potential use only
the coercive remainder and a finite boundary allowance. -/
theorem local_absorption (x y b j g f q t p h : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hb : g - (b / angle)^2 ≤ angle / 3 * x + j)
    (hf : 2*f ≤ 6/5*x + 5/6*y) (hq : 2*q ≤ y)
    (hp : p ≤ 0.16*h + 0.29*x + 0.02*y)
    (ht : 2*t + critical*j + 0.16*h ≤ 7) :
    -7 ≤ 2 * (x + y + b^2 / angle) - 2*(f + q + t) -
      critical*(b^2 + g) - p := by
  linarith only [hx, hy, hf, hq, hp, ht, bulk x y b j g hx hb]

/-- Product of the two angular denominators on the unit semicircle. -/
theorem denominators (a b m n : ℝ)
    (ha : a^2 + m^2 = 1) (hb : b^2 + n^2 = 1) :
    ((a+b)^2 + (m-n)^2) * ((a+b)^2 + (m+n)^2) = 4*(a+b)^2 := by
  have h : 1 - a^2 = m^2 := by linarith
  have g : 1 - b^2 = n^2 := by linarith
  calc
    _ = ((a^2+m^2)+(b^2+n^2)+2*a*b)^2 - 4*m^2*n^2 := by ring
    _ = _ := by rw [ha, hb, ← h, ← g]; ring

/-- Comparison of the integrated plane-wave kernels before the common factor.
Here p and q are the upper and lower denominators and w is their difference. -/
theorem kernel_comparison (d p q w : ℝ) (hd : 0 < d)
    (hp : 0 < p) (hq : 0 < q) (hw : 0 < w) (he : p-q = w) :
    d/2 * (1/q + 1/p) - d/w * Real.log (p/q) ≤ d/2 * (1/q - 1/p) := by
  have h := Real.one_sub_inv_le_log_of_pos (div_pos hp hq)
  rw [inv_div] at h
  have heq : 1 - q / p = w / p := by
    rw [← he, sub_div, div_self hp.ne']
  rw [heq] at h
  have ht := mul_le_mul_of_nonneg_left h (div_pos hd hw).le
  have hid : d/w * (w/p) = d * (1/p) := by field_simp
  rw [hid] at ht
  linarith only [ht]

theorem budget (r : ℝ) (hr : 0 ≤ r) :
    (7 + 1.6) * (5 / 4) * r ≤ (137 * critical^2 / 8) * r := by
  apply mul_le_mul_of_nonneg_right _ hr
  nlinarith [threshold.1]

end CriticalMatter

#print axioms CriticalMatter.radial_flux
#print axioms CriticalMatter.flux_identity
#print axioms CriticalMatter.exterior_min
#print axioms CriticalMatter.angular_trace
#print axioms CriticalMatter.local_absorption
#print axioms CriticalMatter.budget
#print axioms CriticalMatter.denominators
#print axioms CriticalMatter.kernel_comparison
