import Init

/-! Labelled face trees of the octahedron. See OctahedronShearUniqueness.md, step 4х. -/
namespace Octahedron

abbrev Edge := Nat × Nat
abbrev Graph := List Edge

-- A face is encoded by its three negative signs, from the low bit up.
def cube : Graph := (List.range 8).flatMap fun i =>
  ((List.range 8).filter fun j =>
    i < j && [1, 2, 4].contains (i ^^^ j)).map fun j => (i, j)

theorem cube_edges : cube = [(0,1), (0,2), (0,4), (1,3), (1,5), (2,3),
    (2,6), (3,7), (4,5), (4,6), (5,7), (6,7)] := by decide +kernel

def choose {α : Type} : Nat → List α → List (List α)
  | 0, _ => [[]]
  | _ + 1, [] => []
  | k + 1, a :: xs => (choose k xs).map (a :: ·) ++ choose (k+1) xs

theorem mem_choose {α : Type} (k : Nat) (xs ys : List α) :
    ys ∈ choose k xs ↔ ys.Sublist xs ∧ ys.length = k := by
  induction xs generalizing k ys with
  | nil =>
    cases k <;> cases ys <;> simp [choose]
  | cons a xs ih =>
    cases k with
    | zero => cases ys <;> simp [choose]
    | succ k =>
      simp only [choose, List.mem_append, List.mem_map, ih]
      constructor
      · rintro (⟨zs, ⟨hs, hl⟩, rfl⟩ | ⟨hs, hl⟩)
        · exact ⟨hs.cons₂ a, by simp [hl]⟩
        · exact ⟨hs.cons a, hl⟩
      · rintro ⟨hs, hl⟩
        cases hs with
        | cons _ h => exact Or.inr ⟨h, hl⟩
        | cons₂ _ h => exact Or.inl ⟨_, ⟨h, Nat.succ.inj hl⟩, rfl⟩

theorem nodup_choose {α : Type} (k : Nat) (xs : List α) (hx : xs.Nodup) :
    (choose k xs).Nodup := by
  induction xs generalizing k with
  | nil => cases k <;> simp [choose]
  | cons a xs ih =>
    obtain ⟨ha, hn⟩ := List.nodup_cons.mp hx
    cases k with
    | zero => simp [choose]
    | succ k =>
      rw [choose, List.nodup_append]
      refine ⟨List.pairwise_map.mpr ?_, ih _ hn, ?_⟩
      · exact List.Pairwise.imp (fun h he => h (List.cons.inj he).2) (ih k hn)
      · intro left hleft right hright eq
        obtain ⟨ys, _, rfl⟩ := List.mem_map.mp hleft
        subst right
        exact ha ((mem_choose _ _ _ |>.mp hright).1.subset (by simp))

-- Ordinary, unbounded reachability from face 0 in an undirected graph.
inductive Reach (g : Graph) : Nat → Prop where
  | root : Reach g 0
  | forward {u v} : (u,v) ∈ g → Reach g u → Reach g v
  | backward {u v} : (u,v) ∈ g → Reach g v → Reach g u

def Tree (g : Graph) : Prop :=
  g.Sublist cube ∧ g.length = 7 ∧ ∀ v, v < 8 → Reach g v

-- Bit v records that a walk to v has been found.
def step (s : Nat) (e : Edge) : Nat :=
  if s.testBit e.1 then s ||| 2^e.2
  else if s.testBit e.2 then s ||| 2^e.1 else s

def reached (g : Graph) := Nat.repeat (fun s => g.foldl step s) 7 1
def connected (g : Graph) := (List.range 8).all (reached g).testBit
def closed (g : Graph) : Bool :=
  let s := reached g
  s.testBit 0 && g.all (fun e => s.testBit e.1 == s.testBit e.2)

def trees := (choose 7 cube).filter connected

def Sound (g : Graph) (s : Nat) := ∀ v, s.testBit v = true → Reach g v

theorem step_sound {g : Graph} {e : Edge} {s : Nat} (he : e ∈ g) (hs : Sound g s) :
    Sound g (step s e) := by
  intro v hv
  unfold step at hv
  split at hv
  · rename_i h
    simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hv
    rcases hv with hv | rfl
    · exact hs v hv
    · exact Reach.forward he (hs _ h)
  · split at hv
    · rename_i h
      simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hv
      rcases hv with hv | rfl
      · exact hs v hv
      · exact Reach.backward he (hs _ h)
    · exact hs v hv

theorem sweep_sound {g es : Graph} {s : Nat} (he : es ⊆ g) (hs : Sound g s) :
    Sound g (es.foldl step s) := by
  induction es generalizing s with
  | nil => exact hs
  | cons e es ih =>
    exact ih (fun _ h => he (List.mem_cons_of_mem _ h))
      (step_sound (he (by simp)) hs)

theorem scans_sound (g : Graph) (n : Nat) :
    Sound g (Nat.repeat (fun s => g.foldl step s) n 1) := by
  induction n with
  | zero =>
    intro v hv
    change (2^0 : Nat).testBit v = true at hv
    rw [Nat.testBit_two_pow, decide_eq_true_eq] at hv
    subst v
    exact Reach.root
  | succ n ih =>
    rw [Nat.repeat]
    exact sweep_sound (fun _ h => h) ih

theorem complete {g : Graph} (hc : closed g = true) {v : Nat} (hv : Reach g v) :
    (reached g).testBit v = true := by
  simp only [closed, Bool.and_eq_true, List.all_eq_true, beq_iff_eq] at hc
  induction hv with
  | root => exact hc.1
  | forward he _ ih => exact (hc.2 _ he).symm.trans ih
  | backward he _ ih => exact (hc.2 _ he).trans ih

theorem trees_nodup : trees.Nodup := by
  exact List.Pairwise.filter _ (nodup_choose 7 cube (by decide +kernel))

set_option maxHeartbeats 16000000

abbrev Word := List Nat
def A : Word := [1,0,4,5,7,6,2,3]
def B : Word := [1,0,4,5,7,3]
def C : Word := [2,0,4,6,7,3]
def inv (w : Word) : Word := w.map (7 - ·)
def pair (w : Word) := [w, inv w]
def words := pair A ++ pair B ++ pair C

-- Reversing a path does not change any undirected edge requirement.
def occurs (g : Graph) : Word → Bool
  | a :: b :: rest => g.contains (min a b, max a b) && occurs g (b :: rest)
  | _ => true

theorem paths_valid :
    (words ++ words.map List.reverse).Nodup ∧
    words.all (fun w => decide w.Nodup && occurs cube w) = true := by
  decide +kernel

def countAny (ws : List Word) := (trees.filter fun g => ws.any (occurs g)).length

def singles := words.map (fun w => countAny [w])
def rows := [countAny (pair A), countAny (pair A ++ pair B), countAny (pair B),
             countAny (pair B ++ pair C), countAny words]

-- A single reduction shares the enumeration between the five checks.
theorem census :
    (choose 7 cube).all closed = true ∧
    trees.length = 384 ∧
    singles = [1,1,8,8,8,8] ∧
    trees.all (fun g => (words.filter (occurs g)).length ≤ 1) = true ∧
    rows = [2,18,16,32,34] := by decide +kernel

theorem mem_trees (g : Graph) : g ∈ trees ↔ Tree g := by
  rw [trees, List.mem_filter]
  constructor
  · rintro ⟨hm, hc⟩
    obtain ⟨hs, hl⟩ := (mem_choose _ _ _).mp hm
    refine ⟨hs, hl, fun v hv => scans_sound g 7 v ?_⟩
    exact List.all_eq_true.mp hc v (List.mem_range.mpr hv)
  · rintro ⟨hs, hl, hr⟩
    have hm := (mem_choose _ _ _).mpr ⟨hs, hl⟩
    exact ⟨hm, List.all_eq_true.mpr (fun v hv =>
      complete (List.all_eq_true.mp census.1 g hm) (hr v (List.mem_range.mp hv)))⟩

theorem tree_count : trees.length = 384 := census.2.1
theorem individual_counts : singles = [1,1,8,8,8,8] := census.2.2.1

theorem incompatible (g : Graph) (hg : Tree g) :
    (words.filter (occurs g)).length ≤ 1 :=
  of_decide_eq_true (List.all_eq_true.mp census.2.2.2.1 g ((mem_trees g).mpr hg))

theorem table_counts : rows = [2,18,16,32,34] := census.2.2.2.2

theorem contact_paths :
    (∀ g, g ∈ trees ↔ Tree g) ∧ trees.Nodup ∧ trees.length = 384 ∧
    singles = [1,1,8,8,8,8] ∧
    (∀ g, Tree g → (words.filter (occurs g)).length ≤ 1) ∧
    rows = [2,18,16,32,34] :=
  ⟨mem_trees, trees_nodup, tree_count, individual_counts, incompatible, table_counts⟩

#print axioms cube_edges
#print axioms paths_valid
#print axioms trees_nodup

#print axioms mem_trees
#print axioms tree_count
#print axioms individual_counts
#print axioms incompatible
#print axioms table_counts
#print axioms contact_paths
end Octahedron
