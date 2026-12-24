import ContactPaths

/-! Simple paths in the labelled cube, for the finite part of C4. -/
namespace Octahedron.C4

def near (g : Graph) (a b : Nat) := g.contains (min a b, max a b)

def branch (xs : Word) (f : Nat → List Word) :=
  xs.flatMap fun a => (f a).map (a :: ·)

theorem mem_branch (xs : Word) (f : Nat → List Word) (a : Nat) (t : Word) :
    a :: t ∈ branch xs f ↔ a ∈ xs ∧ t ∈ f a := by
  simp [branch]

theorem nodup_branch (xs : Word) (f : Nat → List Word) (hx : xs.Nodup)
    (hf : ∀ a, a ∈ xs → (f a).Nodup) : (branch xs f).Nodup := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro a ha
    exact List.pairwise_map.mpr (List.Pairwise.imp (fun h he => h (List.cons.inj he).2) (hf a ha))
  · apply List.Pairwise.imp _ hx
    intro a b hab x hx' y hy' eq
    obtain ⟨_, _, rfl⟩ := List.mem_map.mp hx'
    obtain ⟨_, _, rfl⟩ := List.mem_map.mp hy'
    exact hab (List.cons.inj eq).1

-- xs lists unused faces. The predicate p restricts only the next step.
def build (g : Graph) : Nat → Word → (Nat → Bool) → List Word
  | 0, _, _ => [[]]
  | n+1, xs, p => [] :: branch (xs.filter p) (fun a => build g n (xs.erase a) (near g a))

def starts (p : Nat → Bool) : Word → Bool
  | [] => true
  | a :: _ => p a

theorem mem_build (g : Graph) (n : Nat) (xs : Word) (p : Nat → Bool) (w : Word) (hx : xs.Nodup) :
    w ∈ build g n xs p ↔ w.length ≤ n ∧ w.Nodup ∧ w ⊆ xs ∧
      starts p w = true ∧ occurs g w = true := by
  induction n generalizing xs p w with
  | zero => cases w <;> simp [build, starts, occurs]
  | succ n ih =>
    cases w with
    | nil => simp [build, starts, occurs]
    | cons a t =>
      have step : occurs g (a :: t) = (starts (near g a) t && occurs g t) := by
        cases t <;> simp [occurs, starts, near]
      simp only [build, List.mem_cons, List.cons_ne_nil, false_or, mem_branch,
        List.mem_filter, ih _ _ _ (hx.erase a), List.length_cons, Nat.succ_le_succ_iff, List.nodup_cons,
        List.cons_subset, step, Bool.and_eq_true, starts]
      constructor
      · rintro ⟨⟨ha, hp⟩, hl, hn, hs, hb, ho⟩
        have hna : a ∉ t := fun h => hx.not_mem_erase (hs h)
        exact ⟨hl, ⟨hna, hn⟩, ⟨ha, fun _ h => List.mem_of_mem_erase (hs h)⟩, hp, hb, ho⟩
      · rintro ⟨hl, ⟨hna, hn⟩, ⟨ha, hs⟩, hp, hb, ho⟩
        refine ⟨⟨ha, hp⟩, hl, hn, ?_, hb, ho⟩
        intro b h
        have hne : b ≠ a := fun eq => hna (eq ▸ h)
        exact (List.mem_erase_of_ne hne).mpr (hs h)

theorem nodup_build (g : Graph) (n : Nat) (xs : Word) (p : Nat → Bool)
    (hx : xs.Nodup) : (build g n xs p).Nodup := by
  induction n generalizing xs p with
  | zero => simp [build]
  | succ n ih =>
    rw [build, List.nodup_cons]
    exact ⟨by simp [branch], nodup_branch _ _ (List.Pairwise.filter _ hx)
      (fun a _ => ih _ _ (hx.erase a))⟩

theorem length_bound (w xs : Word) (hn : w.Nodup) (hs : w ⊆ xs) :
    w.length ≤ xs.length := by
  induction w generalizing xs with
  | nil => simp
  | cons a t ih =>
    obtain ⟨hna, ht⟩ := List.nodup_cons.mp hn
    obtain ⟨ha, hs'⟩ := List.cons_subset.mp hs
    have h := ih (xs.erase a) ht (fun b hb =>
      (List.mem_erase_of_ne (show b ≠ a from fun eq => hna (eq ▸ hb))).mpr (hs' hb))
    rw [List.length_erase_of_mem ha] at h
    cases xs <;> simp_all

def Simple (g : Graph) (w : Word) : Prop :=
  2 ≤ w.length ∧ w.Nodup ∧ w ⊆ List.range 8 ∧ occurs g w = true

def paths (g : Graph) :=
  (build g 8 (List.range 8) (fun _ => true)).filter (fun w => 2 ≤ w.length)

theorem mem_paths (g : Graph) (w : Word) : w ∈ paths g ↔ Simple g w := by
  have hs : starts (fun _ => true) w = true := by cases w <;> rfl
  rw [paths, List.mem_filter, mem_build _ _ _ _ _ List.nodup_range, decide_eq_true_eq]
  constructor
  · rintro ⟨⟨_, hn, hsub, _, ho⟩, hl⟩
    exact ⟨hl, hn, hsub, ho⟩
  · rintro ⟨hl, hn, hsub, ho⟩
    exact ⟨⟨by simpa using length_bound _ _ hn hsub, hn, hsub, hs, ho⟩, hl⟩

theorem paths_nodup (g : Graph) : (paths g).Nodup :=
  List.Pairwise.filter _ (nodup_build _ _ _ _ List.nodup_range)

-- A label on axis k survives along the strip exactly when its sign is constant.
def common (w : Word) : Nat :=
  ((List.range 3).filter fun k => w.all fun i => i.testBit k == (w.headD 0).testBit k).length

-- A common signed vertex is one fixed axis and one fixed sign in all faces.
def HasLabel (w : Word) : Prop :=
  ∃ k, k < 3 ∧ ∃ sign : Bool, ∀ i ∈ w, i.testBit k = sign

theorem common_zero (w : Word) : common w = 0 ↔ ¬ HasLabel w := by
  unfold common
  rw [List.length_eq_zero_iff, List.eq_nil_iff_forall_not_mem]
  constructor
  · intro h
    rintro ⟨k, hk, s, hs⟩
    have hall : (w.all fun i => i.testBit k == (w.headD 0).testBit k) = true := by
      apply List.all_eq_true.mpr
      intro i hi
      have hm : w.headD 0 ∈ w := by cases w <;> simp_all
      exact beq_iff_eq.mpr ((hs i hi).trans (hs _ hm).symm)
    exact h k (List.mem_filter.mpr ⟨List.mem_range.mpr hk, hall⟩)
  · intro h k hm
    obtain ⟨hk, hall⟩ := List.mem_filter.mp hm
    exact h ⟨k, List.mem_range.mp hk, (w.headD 0).testBit k,
      fun i hi => beq_iff_eq.mp (List.all_eq_true.mp hall i hi)⟩

def forward (w : Word) := decide (w.headD 0 < w.getLast?.getD 0)
def routes := (paths cube).filter forward
def separated := routes.filter fun w => common w == 0
def mate (w : Word) := (inv w).reverse
def reps := separated.filter fun w => w.lex (mate w)
def profile := [0,1,2,3].map fun k => (routes.filter fun w => common w == k).length

set_option maxHeartbeats 16000000
set_option maxRecDepth 8192

theorem counts :
    (paths cube).length = 888 ∧ routes.length = 444 ∧ profile = [384,48,12,0] ∧
    separated.length = 384 ∧ reps.length = 192 := by decide +kernel

#print axioms counts

def both (ws : List Word) := ws ++ ws.map List.reverse
def paired := reps ++ reps.map mate

-- A bounded partition sort. Only preservation of multiplicities is needed.
def rotateHalf (ws : List Word) :=
  ws.drop (ws.length / 2) ++ ws.take (ws.length / 2)

theorem rotateHalf_perm (ws : List Word) : (rotateHalf ws).Perm ws :=
  List.perm_append_comm.trans (List.Perm.of_eq (List.take_append_drop _ _))

def arrange : Nat → List Word → List Word
  | 0, ws => ws
  | n+1, ws =>
    match rotateHalf ws with
    | [] => []
    | a :: t => arrange n (t.filter (fun w => w.lex a)) ++
      a :: arrange n (t.filter (fun w => !(w.lex a)))

theorem partition_perm (p : Word → Bool) (ws : List Word) :
    (ws.filter p ++ ws.filter (fun w => !p w)).Perm ws := by
  induction ws with
  | nil => simp
  | cons a t ih =>
    cases hp : p a <;> simp [hp]
    · exact (List.perm_middle).trans (ih.cons a)
    · exact ih

theorem arrange_perm (n : Nat) (ws : List Word) : (arrange n ws).Perm ws := by
  induction n generalizing ws with
  | zero => exact List.Perm.refl _
  | succ n ih =>
    refine List.Perm.trans ?_ (rotateHalf_perm ws)
    rw [arrange]
    cases rotateHalf ws with
    | nil => exact List.Perm.refl _
    | cons a t =>
      exact ((ih _).append ((ih _).cons a)).trans
        (List.perm_middle.trans ((partition_perm (fun w => w.lex a) t).cons a))

def ordered := arrange 64

def directed := (paths cube).filter fun w => common w == 0

theorem splits :
    ordered (paths cube) = ordered (both routes) ∧
    ordered separated = ordered paired ∧
    ordered directed = ordered (both paired) ∧
    (routes.filter (fun w => common w == 2)).map List.length = List.replicate 12 2 := by
  decide +kernel

theorem perm_of_ordered {xs ys : List Word} (h : ordered xs = ordered ys) : xs.Perm ys :=
  (arrange_perm 64 xs).symm.trans ((List.Perm.of_eq h).trans (arrange_perm 64 ys))

theorem orientations : (paths cube).Perm (both routes) := perm_of_ordered splits.1
theorem pairs : separated.Perm paired := perm_of_ordered splits.2.1
theorem orbits : directed.Perm (both paired) := perm_of_ordered splits.2.2.1

theorem exhaustive (w : Word) :
    w ∈ both paired ↔ Simple cube w ∧ common w = 0 := by
  rw [← orbits.mem_iff, directed, List.mem_filter, mem_paths, beq_iff_eq]

theorem free : (both paired).Nodup :=
  orbits.nodup_iff.mp (List.Pairwise.filter _ (paths_nodup cube))

-- Extend a path by attaching one unused face at a time. We verify the
-- resulting witness directly, so no assumption about the greedy rule is needed.
def links : Word → Graph
  | a :: b :: t => (min a b, max a b) :: links (b :: t)
  | _ => []

def attach : Nat → Word → Graph → Graph
  | 0, _, g => g
  | n+1, seen, g =>
    match cube.find? (fun (a,b) => seen.contains a != seen.contains b) with
    | none => g
    | some (a,b) => attach n (a :: b :: seen) ((a,b) :: g)

def witness (w : Word) :=
  cube.filter (attach (8 - w.length) w (links w)).contains

def checkTree (w : Word) : Bool :=
  let g := witness w
  g.length == 7 && connected g && occurs g w && occurs g w.reverse

theorem tree_check : routes.all checkTree = true := by decide +kernel

theorem realized (w : Word) (hw : w ∈ routes) :
    Tree (witness w) ∧ occurs (witness w) w = true ∧ occurs (witness w) w.reverse = true := by
  have hc := List.all_eq_true.mp tree_check w hw
  simp only [checkTree, Bool.and_eq_true, beq_iff_eq] at hc
  refine ⟨⟨List.filter_sublist, hc.1.1.1, fun v hv => scans_sound _ 7 _ ?_⟩, hc.1.2, hc.2⟩
  exact List.all_eq_true.mp hc.1.1.2 v (List.mem_range.mpr hv)

theorem occurs_mono (g : Graph) (hg : g ⊆ cube) (w : Word) :
    occurs g w = true → occurs cube w = true := by
  induction w with
  | nil => simp [occurs]
  | cons a t ih =>
    cases t with
    | nil => simp [occurs]
    | cons b l =>
      rw [occurs, occurs, Bool.and_eq_true, Bool.and_eq_true,
          List.contains_iff_mem, List.contains_iff_mem]
      exact fun h => ⟨hg h.1, ih h.2⟩

theorem tree_paths (w : Word) :
    Simple cube w ↔ ∃ g, Tree g ∧ Simple g w := by
  constructor
  · intro hw
    have hm := orientations.mem_iff.mp ((mem_paths cube w).mpr hw)
    obtain ⟨hl, hn, hs, _⟩ := hw
    rcases List.mem_append.mp hm with hf | hr
    · exact ⟨_, (realized w hf).1, hl, hn, hs, (realized w hf).2.1⟩
    · obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hr
      exact ⟨_, (realized v hv).1, hl, hn, hs, (realized v hv).2.2⟩
  · rintro ⟨g, hg, hl, hn, hs, ho⟩
    exact ⟨hl, hn, hs, occurs_mono _ hg.1.subset _ ho⟩

-- Test contiguous subwords, including blocks at either end.
def block (p : Word) : Word → Bool
  | [] => p.isEmpty
  | a :: t => p.isPrefixOf (a :: t) || block p t

theorem block_spec (p w : Word) : block p w = true ↔ p <:+: w := by
  induction w with
  | nil => cases p <;> simp [block]
  | cons a t ih =>
    rw [block, Bool.or_eq_true, List.isPrefixOf_iff_prefix, ih, List.infix_cons_iff]

def longer (p w : Word) :=
  decide (p.length < w.length) && (block p w || block p.reverse w)

def extensions (p : Word) := routes.filter (longer p)

theorem mem_extensions (p w : Word) :
    w ∈ extensions p ↔ Simple cube w ∧ forward w = true ∧ p.length < w.length ∧
      (p <:+: w ∨ p.reverse <:+: w) := by
  simp only [extensions, routes, List.mem_filter, mem_paths, longer, Bool.and_eq_true,
    decide_eq_true_eq, Bool.or_eq_true, block_spec, and_assoc]

def extensionTable : List (List Word) :=
  [[], [],
   [[1,0,4,5,7,3,2], [1,0,4,5,7,3,2,6]],
   [[1,5,4,0,2,3,7,6], [5,4,0,2,3,7,6]],
   [[1,3,7,6,4,0,2], [2,0,4,6,7,3,1,5]],
   [[2,6,4,0,1,3,7,5], [5,7,3,1,0,4,6]]]

theorem all_extensions : words.map extensions = extensionTable := by decide +kernel

theorem path_catalog :
    (∀ w, w ∈ both routes ↔ ∃ g, Tree g ∧ Simple g w) ∧
    (both routes).Nodup ∧ routes.length = 444 ∧ profile = [384,48,12,0] ∧
    separated.length = 384 ∧ reps.length = 192 ∧
    (∀ w, w ∈ both paired ↔ (∃ g, Tree g ∧ Simple g w) ∧ ¬ HasLabel w) ∧
    (both paired).Nodup ∧ words.map extensions = extensionTable := by
  refine ⟨?_, orientations.nodup_iff.mp (paths_nodup cube), counts.2.1,
    counts.2.2.1, counts.2.2.2.1, counts.2.2.2.2, ?_, free, all_extensions⟩
  · intro w
    rw [← orientations.mem_iff, mem_paths, tree_paths]
  · intro w
    rw [exhaustive, tree_paths, common_zero]

#print axioms mem_paths
#print axioms tree_paths
#print axioms orbits
#print axioms mem_extensions
#print axioms path_catalog
end Octahedron.C4

-- Optional export for the independent Python comparison. No input to any proof.
open Octahedron Octahedron.C4 in
def main : IO Unit := do
  for w in routes do
    let edges := (witness w).map fun (a,b) => [a,b]
    IO.println s!"route [{w}, {common w}, {edges}]"
  for w in reps do
    IO.println s!"rep {w}"
  for w in words do
    IO.println s!"extensions [{w}, {extensions w}]"
