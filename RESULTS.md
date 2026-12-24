# Results and evidence

[Start here](README.md) · [Verification record](VERIFY.md) · [Open questions](OPEN_PROBLEMS.md)

The links lead to the Russian research record. A tree is a spanning tree of the cube of face adjacencies. Its seven edges are hinges. There are 384 labelled trees, including ones related by symmetry. For the square equator take ±(1,0,0), ±(0,1,0). All statements concern the final flat placement. No collision-free motion is claimed.

| Family and question | Claim in the notes | Evidence and limits |
|---|---|---|
| [Axial stretch](Geometry/Octahedron.md) with poles at heights ±h or [upper pole only](Geometry/OneApex.md) at h above a fixed lower pole at −1, h > 0 | All 384 avoid interior overlap. The anticipated loss of unfoldability did not occur. | Polynomial calculations and CSV tables. These early tests allow touching. |
| [One moving apex](Geometry/ApexStrict.md) above the same fixed base and lower pole, h > 0 and abs(x)+abs(y) < 1+h | All 384 are simple, including the boundary of each cut disk. | [Certificate](Geometry/ApexCertificate.md) for 384 **paths** with no common vertex, plus a geometric argument for 60 others. These path counts differ in meaning from the tree count. |
| [Opposite poles](Geometry/OctahedronShear.md) ±(t,0,h), t ≥ 0 | At h = 1 first touch occurs at t = 1 + √((1+√17)/2). At t = 3 there are 34 overlaps counted by tree. Moving two vertices suffices where one could not. | Direct geometry, [extension to all heights](Geometry/OctahedronShearHeight.md) and a 442-cell certificate. |
| [Shear C1–C6](Geometry/OctahedronShearCriterion.md), poles ±(x,y,h), h > 0, reduced to x ≥ y ≥ 0 | All are simple iff both angular expressions A and B are positive. The first zero along a ray gives touch only, with 2, 18, 16 or 32 affected trees. Beyond it some tree overlaps. | [Geometric argument](Geometry/OctahedronShearAudit.md), [finite catalogue](Geometry/OctahedronShearCatalog.md) and [469 test positions](Geometry/OctahedronShearFalsify.md). Sampling alone cannot establish the theorem. |
| Same sector, fixed trees as detectors | Path 10457623 and path 104573 with hinges 23 and 67 suffice for the two existence tests. One tree fails as a detector. | At (21/8,0,1) and (7/4,7/4,1) the sets of 2 and 32 failing trees are disjoint. [Counterexample](Geometry/OctahedronShearFalsify.md). Two detectors need not list every overlap. |
| [Directions](Geometry/OctahedronShearAngles.md), fixed h > 0 and displacement length t | The set of directions giving 384 simple trees has 0, 1, 4, 8 or 12 connected components. At h = 3 and t = 2.93 there are 12. | Interval sign checks conditional on the shear criterion. See also the [small-height limit](Geometry/OctahedronShearSmall.md) and [earlier disk argument](Geometry/OctahedronShearDisk.md). |
| [Affine family](Geometry/OctahedronUniversal.md), arbitrary independent X,Y,Z and vertices ±X, ±Y, ±Z | Choose a distribution before measurement. The adversary sees the distribution before the draw. Optimal guaranteed success is 5/6. There are 13,824 optimal six-tree sets. Eight labelled forms share at least two successful trees. Nine can exclude all 384. | Analytic bounds and [rational finite checks](scripts/dev/octa_universal.py). The example with 258 successes rules out uniform sampling of all trees as optimal. No full formal proof. |

## Following a proof

Start at the [dependency map](Geometry/OctahedronProofMap.md). The [foundation](Geometry/OctahedronFoundation.md) fixes labels, the [geometry](Geometry/OctahedronGeometry.md) identifies face pairs, and [closure](Geometry/OctahedronClosure.md) and [turns](Geometry/OctahedronTurn.md) explain how first contact constrains a boundary arc. Follow [C1–C6](Geometry/OctahedronShearCriterion.md) back through its linked lemmas. The [historical log](Geometry/OctahedronPlan.md) preserves the order of work. Files ending in Task.md describe proposed tests. Their companion notes record outcomes. Earlier plans and open items may have been superseded.

## Trace one path from Python to Lean

Read 104573 as six faces, 1 → 0 → 4 → 5 → 7 → 3. Bits 0, 1, 2 indicate negative X, Y, Z. Each step flips one bit. In [Python](scripts/dev/reproduce_shear_catalog.py), assemble the strip and follow the two boundary arcs. [Lean export](Geometry/Lean/ExportCatalog.lean) gives the following copy IDs and incident faces, ordered along the path.

| Copy IDs | Signed labels and face fans |
|---|---|
| 0 → 1 → 5 → 7 | −X(1) → +Y(1045) → −X(573) → +Z(3) |
| 0 → 2 → 3 → 4 → 6 → 7 | −X(1) → +Z(10) → +X(04) → −Z(457) → −Y(73) → +Z(3) |

The [comparison](scripts/dev/compare_lean_catalog.py) matches the first three IDs by axis, checks each triangle and decodes both arcs. Keep the zero in 04. Copies 0 and 5 have the same label but different fans. Merging them changes the turn. Distinct abstract copies can still coincide in the plane. See the [formal scope](Geometry/Lean/README.md).
