# Edge Unfoldings of Octahedra — Research Notes, Computations and Partial Lean Formalization

![One octahedron, one overlapping unfolding and one simple unfolding](example.svg)

**One-time archive · [Русская версия](README.ru.md)**  
The project is closed. Andrey Gubin initiated the work and set its direction. He is unavailable for mathematical questions, support or review of changes. You are welcome to continue independently under [CC0](LICENSE.md). A citation is appreciated.

Keep seven edges as hinges and cut the other five. Can all eight triangular faces lie flat without extra contact? A **simple** unfolding keeps distinct points of the cut surface distinct. Two faces may meet where they are still joined. Even a single unintended touch counts as a failure. We test the final position only.

The drawing uses the four equatorial vertices ±(1,0,0), ±(0,1,0) and poles ±(3,0,1). Of 384 labelled hinge trees, 350 are simple. In the middle, faces 1 and 3 overlap. On the right they separate. The digits give the face order along each chain. Adjacent digits specify hinges. Each panel has its own scale. [Worked example](Geometry/OctahedronShear.md) · [Exact placement code](scripts/dev/check_octa_pair.py)

## Two different choices

Browse [all 384 hinge trees](trees.csv) and [all 444 paths up to reversal](paths.csv). Each tree row lists seven face pairs and its status for the drawing above. The path prefix P preserves leading zeros. The tree IDs join the two tables across 10,752 face-pair occurrences.

* **Before measuring a centrally symmetric shape**, how reliably can you choose a successful tree? The notes give a best worst-case success probability of **5/6**. A uniform choice from six carefully chosen trees achieves it.
* **For a square equator and opposite displaced poles**, how can you tell whether *every* tree succeeds? After symmetry reduction, two fixed trees detect failure. This tests a property of the whole set.

These are internal research claims. External review and priority remain open. Lean covers part of the combinatorics. The geometric arguments need separate review.

[Results and evidence](RESULTS.md) · [Proof map in Russian](Geometry/OctahedronProofMap.md) · [Full path catalogue and generator](Geometry/OctahedronShearCatalog.md) · [Run the checks](VERIFY.md) · [Open problems](OPEN_PROBLEMS.md)

## Credit

Andrey Gubin (project initiator). *Edge Unfoldings of Octahedra — Research Notes, Computations and Partial Lean Formalization*. Research archive, version 1.0.0, 2026. [Citation file](CITATION.cff)

An AI assistant carried out the research work, including exploring conjectures, searching the literature, drafting arguments and notes, writing code and running checks. The initiator does not claim personal verification of the proofs. Separate implementations are internal cross-checks. Attempts to obtain a complete external AI assessment were inconclusive.
