import PathCatalog

/-! C4. Abstract triangles glued along the hinges of an ordered face path. -/
namespace Octahedron.C4

set_option maxHeartbeats 32000000
set_option maxRecDepth 8192

-- A triangle lists its copy IDs in X,Y,Z order. IDs 0,1,2 belong to
-- the first triangle. ID 3+i is born at hinge i, counted from zero.
abbrev Strip := List Word

def glue (i j n : Nat) (t : Word) : Word :=
  (List.range 3).map fun k =>
    if i.testBit k == j.testBit k then t[k]?.getD 0 else n

def grow (n : Nat) (t : Word) : Word → Strip
  | [] => []
  | [_] => [t]
  | i :: j :: w => t :: grow (n+1) (glue i j n t) (j :: w)

def strip := grow 3 [0,1,2]

def shared (w : Word) : Word :=
  let ts := strip w
  (ts.headD []).filter (ts.getLast?.getD []).contains

def fixedAxes (w : Word) : Word :=
  (List.range 3).filter fun k => w.all fun i => i.testBit k == (w.headD 0).testBit k

-- Exact IDs, not just a comparison of cardinalities.
theorem shared_check : (paths cube).all (fun w => shared w == fixedAxes w) = true := by
  decide +kernel

theorem shared_axes (w : Word) (hw : Simple cube w) : shared w = fixedAxes w :=
  beq_iff_eq.mp (List.all_eq_true.mp shared_check w ((mem_paths _ _).mpr hw))

theorem shared_iff (w : Word) (hw : Simple cube w) (k : Nat) :
    k ∈ shared w ↔ k < 3 ∧ ∀ i ∈ w, i.testBit k = (w.headD 0).testBit k := by
  rw [shared_axes w hw]
  simp [fixedAxes]

theorem shared_count (w : Word) (hw : Simple cube w) : (shared w).length = common w := by
  rw [shared_axes w hw]
  rfl

theorem disjoint_iff (w : Word) (hw : Simple cube w) :
    shared w = [] ↔ ¬ HasLabel w := by
  rw [← List.length_eq_zero_iff, shared_count w hw, common_zero]


-- Each successive intersection is a hinge. The two chains remember
-- its endpoints in reverse order of traversal, most recent first.
def overlap (t u : Word) := t.filter u.contains
def outside (t u : Word) := t.filter fun v => !u.contains v
def hinges (ts : Strip) := ts.zipWith overlap ts.tail

def traceHinges (x y : Word) : Strip → Word × Word
  | [] => (x.reverse, y.reverse)
  | h :: more =>
    if h.contains (x.headD 0) then
      traceHinges x ((h.erase (x.headD 0)).headD 0 :: y) more
    else
      traceHinges ((h.erase (y.headD 0)).headD 0 :: x) y more

structure Boundary where
  a : Nat
  b : Nat
  left : Word
  right : Word

def boundary (ts : Strip) : Boundary :=
  let hs := hinges ts
  let h := hs.headD []
  let a := (outside (ts.headD []) h).headD 0
  let b := (outside (ts.getLast?.getD []) (hs.getLast?.getD [])).headD 0
  let (x,y) := traceHinges [h.headD 0] [h.tail.headD 0] hs.tail
  ⟨a,b,x,y⟩

def Boundary.vertices (d : Boundary) := d.a :: d.b :: (d.left ++ d.right)
def Boundary.first (d : Boundary) := d.a :: (d.left ++ [d.b])
def Boundary.second (d : Boundary) := d.a :: (d.right ++ [d.b])
def Boundary.rim (d : Boundary) := links d.first ++ links d.second

-- Independent test against the full multiset of triangle sides.
def sides (t : Word) := links (t ++ t.take 1)
def joints (ts : Strip) := (hinges ts).flatMap links
def allSides (ts : Strip) := ts.flatMap sides

def checkStrip (w : Word) : Bool :=
  let ts := strip w
  ts.length == w.length &&
  ts.all (fun t => t.length == 3 && decide t.Nodup) &&
  ts.tail.zipWith outside ts == (List.range (w.length - 1)).map (fun i => [3+i]) &&
  (hinges ts).all (fun h => h.length == 2)

def checkBoundary (w : Word) : Bool :=
  let ts := strip w
  let d := boundary ts
  let js := joints ts
  let endDiff := fun xs : Strip => outside (xs.headD []) (xs.tail.headD [])
  endDiff ts == [d.a] && endDiff ts.reverse == [d.b] &&
  d.vertices.isPerm (List.range (w.length + 2)) &&
  decide (d.rim ++ js).Nodup &&
  (allSides ts).isPerm (d.rim ++ js ++ js)

-- A fan is read from the incident triangles themselves in path order.
def incident (w : Word) (v : Nat) :=
  (w.zip (strip w)).filter fun p => p.2.contains v

def fan (w : Word) (v : Nat) := (incident w v).map Prod.fst

def axis (w : Word) (v : Nat) :=
  ((incident w v).headD (0,[])).2.idxOf v

def negative (w : Word) (v : Nat) :=
  ((fan w v).headD 0).testBit (axis w v)

def checkFan (w : Word) (v : Nat) : Bool :=
  let k := axis w v
  let fs := fan w v
  let s := negative w v
  !fs.isEmpty && k < 3 && block fs w &&
    (incident w v).all fun p => p.2.idxOf v == k && p.1.testBit k == s

def steps (xs : Word) := xs.zip xs.tail
def through (w vs : Word) := vs.flatMap fun v => steps (fan w v)

def checkFans (w : Word) : Bool :=
  let d := boundary (strip w)
  fan w d.a == w.take 1 && fan w d.b == w.reverse.take 1 &&
    d.vertices.all (checkFan w) &&
    through w d.left == steps w && through w d.right == steps w

def checkAll (w : Word) := checkStrip w && checkBoundary w && checkFans w

-- Split the kernel reductions to limit peak memory. No faces are
-- discarded or identified by symmetry.
def fromFace (i : Nat) :=
  ((build cube 7 ((List.range 8).erase i) (near cube i)).map (i :: ·)).filter
    (fun w => 2 ≤ w.length)

theorem paths_split : paths cube = fromFace 0 ++ (fromFace 1 ++ (fromFace 2 ++
    (fromFace 3 ++ (fromFace 4 ++ (fromFace 5 ++ (fromFace 6 ++ fromFace 7)))))) := by
  rw [paths, build, branch]
  rw [show ((List.range 8).filter (fun _ => true)) = [0,1,2,3,4,5,6,7] from rfl]
  simp only [List.flatMap_cons, List.flatMap_nil, List.append_nil,
    List.filter_cons, List.filter_append, fromFace]
  rfl

private theorem b0 : (fromFace 0).all checkAll = true := by decide +kernel
private theorem b1 : (fromFace 1).all checkAll = true := by decide +kernel
private theorem b2 : (fromFace 2).all checkAll = true := by decide +kernel
private theorem b3 : (fromFace 3).all checkAll = true := by decide +kernel
private theorem b4 : (fromFace 4).all checkAll = true := by decide +kernel
private theorem b5 : (fromFace 5).all checkAll = true := by decide +kernel
private theorem b6 : (fromFace 6).all checkAll = true := by decide +kernel
private theorem b7 : (fromFace 7).all checkAll = true := by decide +kernel

theorem boundary_check : (paths cube).all checkAll = true := by
  rw [paths_split]
  simp only [List.all_append, b0, b1, b2, b3, b4, b5, b6, b7, Bool.and_self]

#print axioms shared_iff
#print axioms boundary_check
end Octahedron.C4
