import Std

open Lean.Grind

namespace EntropyTriple

variable {R : Type} [Field R] [LE R] [LT R] [Std.LawfulOrderLT R]
  [Std.IsLinearOrder R] [OrderedRing R]

/-- The bracket in the transform is a positive difference of reciprocals. -/
theorem reciprocalGap (x y : R) (hx : 0 < x) (hxy : x < y) :
    0 < x⁻¹ - y⁻¹ := by
  have hy : 0 < y := by grind
  have hxi := Field.IsOrdered.inv_pos_iff.mpr hx
  have hyi := Field.IsOrdered.inv_pos_iff.mpr hy
  have hxc := Field.mul_inv_cancel (Preorder.ne_of_gt hx)
  have hyc := Field.mul_inv_cancel (Preorder.ne_of_gt hy)
  have hd : 0 < y-x := by grind
  have hp := OrderedRing.mul_pos (OrderedRing.mul_pos hxi hyi) hd
  have he : x⁻¹-y⁻¹ = (x⁻¹*y⁻¹)*(y-x) := by grind
  rw [he]
  exact hp

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [OrderedRing R] in
/-- Polynomial numerator after clearing the two denominators in the bracket. -/
theorem numeratorFactor (a u v : R) :
    (a+u)*(a+v) - (a^2-1) = a*(u+v) + u*v + 1 := by grind

/-- Here u and v stand for the two positive cosine values. -/
theorem transformSign (a u v : R) (ha : 1 < a) (hu : 0 < u) (hv : 0 < v) :
    0 < (a^2-1)⁻¹ - ((a+u)*(a+v))⁻¹ := by
  have ha0 : 0 < a := by grind
  have hx : 0 < a^2-1 := by
    have hp := OrderedRing.mul_pos (show 0 < a-1 by grind) (show 0 < a+1 by grind)
    grind
  have hs : 0 < u+v := by grind
  have hlin := OrderedRing.mul_pos ha0 hs
  have huv := OrderedRing.mul_pos hu hv
  have he := numeratorFactor a u v
  apply reciprocalGap _ _ hx
  grind

#print axioms reciprocalGap
#print axioms numeratorFactor
#print axioms transformSign

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [OrderedRing R] in
/-- After rescaling the denominators to the unit cube, take s = sqrt(5)
and u,v = (s-1)/4,(s+1)/4. Their sum and product fix the numerator. -/
theorem cubeFactor (d l u v s : R) (hsum : 2*(u+v) = s) (hprod : 4*(u*v) = 1) :
    4*((d+u*l)*(d+v*l) - (d^2-l^2)) = l*(2*s*d+5*l) := by grind

#print axioms cubeFactor

end EntropyTriple
