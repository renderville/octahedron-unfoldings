import BoundaryCatalog

/-! Read-only output for compare_lean_catalog.py. No data enters the proofs. -/
open Octahedron Octahedron.C4

def arcData (w vs : Word) := vs.map fun v =>
  [v, axis w v, (negative w v).toNat] ++ fan w v

#eval show IO Unit from do
  main
  for w in paths cube do
    let ts := strip w
    let d := boundary ts
    IO.println s!"strip [{w}, {ts}, {arcData w d.first}, {arcData w d.second}]"
