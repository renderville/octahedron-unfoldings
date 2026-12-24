import Boundary

/-! C4. What the finite certificates imply for an arbitrary simple path. -/
namespace Octahedron.C4

def Glued (w : Word) (ts : Strip) : Prop :=
  ts.length = w.length ∧
  (∀ t ∈ ts, t.length = 3 ∧ t.Nodup) ∧
  ts.tail.zipWith outside ts = (List.range (w.length - 1)).map (fun i => [3+i]) ∧
  ∀ h ∈ hinges ts, h.length = 2

def Rim (w : Word) (ts : Strip) (d : Boundary) : Prop :=
  outside (ts.headD []) (ts.tail.headD []) = [d.a] ∧
  outside (ts.reverse.headD []) (ts.reverse.tail.headD []) = [d.b] ∧
  d.vertices.Perm (List.range (w.length + 2)) ∧
  (d.rim ++ joints ts).Nodup ∧
  (allSides ts).Perm (d.rim ++ joints ts ++ joints ts)

def SignedFan (w : Word) (v : Nat) : Prop :=
  fan w v ≠ [] ∧ axis w v < 3 ∧ fan w v <:+: w ∧
  ∀ p ∈ incident w v, p.2.idxOf v = axis w v ∧ p.1.testBit (axis w v) = negative w v

def Fans (w : Word) (d : Boundary) : Prop :=
  fan w d.a = w.take 1 ∧ fan w d.b = w.reverse.take 1 ∧
  (∀ v ∈ d.vertices, SignedFan w v) ∧
  through w d.left = steps w ∧ through w d.right = steps w

theorem certificate (w : Word) (hw : Simple cube w) :
    Glued w (strip w) ∧ Rim w (strip w) (boundary (strip w)) ∧ Fans w (boundary (strip w)) := by
  have h := List.all_eq_true.mp boundary_check w ((mem_paths cube w).mpr hw)
  simpa only [checkAll, checkStrip, checkBoundary, checkFans, checkFan, Bool.and_eq_true,
    List.all_eq_true, List.isPerm_iff, beq_iff_eq, decide_eq_true_eq, Bool.not_eq_true',
    List.isEmpty_eq_false_iff, block_spec, Glued, Rim, Fans, SignedFan, and_assoc] using h

-- Multiplicity one characterizes the two arcs, with no residual sides.
theorem side_counts {w : Word} {ts : Strip} {d : Boundary} (h : Rim w ts d) (e : Edge) :
    ((allSides ts).count e = 1 ↔ e ∈ d.rim) ∧
    ((allSides ts).count e = 2 ↔ e ∈ joints ts) := by
  obtain ⟨_, _, _, hn, hp⟩ := h
  obtain ⟨hr, hj, hd⟩ := List.nodup_append.mp hn
  rw [hp.count_eq, List.count_append, List.count_append, hr.count, hj.count]
  by_cases he : e ∈ d.rim
  · have hj' : e ∉ joints ts := fun hm => hd e he e hm rfl
    simp [he, hj']
  · by_cases hj' : e ∈ joints ts <;> simp [he, hj']

theorem boundary_catalog (w : Word) (hw : ∃ g, Tree g ∧ Simple g w) :
    let ts := strip w
    let d := boundary ts
    shared w = fixedAxes w ∧ Glued w ts ∧ Rim w ts d ∧ Fans w d ∧
    d.vertices.Nodup ∧ d.left.length + d.right.length = w.length ∧
    ∀ e, ((allSides ts).count e = 1 ↔ e ∈ d.rim) ∧
         ((allSides ts).count e = 2 ↔ e ∈ joints ts) := by
  have hs := (tree_paths w).mpr hw
  obtain ⟨hg, hr, hf⟩ := certificate w hs
  have hp := hr.2.2.1
  refine ⟨shared_axes w hs, hg, hr, hf, hp.nodup_iff.mpr List.nodup_range, ?_, side_counts hr⟩
  simpa [Boundary.vertices] using hp.length_eq

theorem strip_orbits (w : Word) :
    w ∈ both paired ↔ (∃ g, Tree g ∧ Simple g w) ∧ shared w = [] := by
  rw [exhaustive, ← tree_paths]
  exact and_congr_right fun hs => (shared_count w hs).symm ▸ List.length_eq_zero_iff

#print axioms certificate
#print axioms side_counts
#print axioms boundary_catalog
#print axioms strip_orbits
end Octahedron.C4
