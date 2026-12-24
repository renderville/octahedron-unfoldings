# Reproduction record

Use CPython 3.14.6 with assertions enabled. Run from the extracted root. For a quick check, only the standard library is needed.

    python -B scripts/dev/falsify_shear.py --pair

Expect wet counts 2 and 32, then PASS. The second shape has 32 overlapping trees, and none of them overlap on the first shape.

## Full release check

Use a clean writable extraction. Set PYTHONUTF8=1. Install NumPy 2.5.3 for the apex certificate. The additional pins in [requirements.txt](requirements.txt) are for historical programs, including optional PDF search. Lean 4.22.0 uses Init only. Supply the absolute executable path in place of LEAN below. No project-specific library or network service is needed during the checks.

    python -m pip install numpy==2.5.3
    python -B scripts/dev/check_octa_pair.py
    python -B scripts/dev/octa_universal.py
    python -B scripts/dev/compare_octa_foundation.py
    python -B scripts/dev/compare_octa_geometry.py
    python -B scripts/dev/verify_apex.py
    python -B scripts/dev/check_shear_height.py
    python -B scripts/dev/audit_shear.py
    python -B scripts/dev/compare_shear_catalog.py
    python -B scripts/dev/falsify_shear.py
    python -B scripts/dev/audit_shear_motion.py
    python -B scripts/dev/audit_shear_angles.py
    python -B scripts/dev/compare_lean_catalog.py "LEAN"

### Observed on Windows, 24 December 2026

All runs exited with code 0. Approximate elapsed seconds include interpreter startup for Python. Lean times sum the five module runs. Some runs overlapped.

| Script | Seconds | Output or check |
|---|---:|---|
| falsify_shear --pair | 0.20 | 2, 32, PASS |
| check_octa_pair | 0.39 | Both intersections empty |
| octa_universal | 0.41 | Nine relabellings, PASS |
| compare_octa_foundation | 0.43 | 2, 18, 16, 32 |
| compare_octa_geometry | 61.09 | 384 shift relations, 13,824 apex vertex signs |
| verify_apex | 64.76 | PASS 82879 |
| check_shear_height | 1.27 | 382 paths, 99 classes, 442 leaves, PASS |
| audit_shear | 0.09 | Special arcs, PASS |
| compare_shear_catalog | 0.56 | Both fixed trees verified, PASS |
| falsify_shear | 23.38 | 147 before, 56 at, 266 after, PASS |
| audit_shear_motion | 2.14 | 173 final d intervals, PASS |
| audit_shear_angles | 38.94 | h = 3, t = 293/100 example, PASS |
| compare_lean_catalog | 203.08 | 444 paths, 192 representatives, 6 bases, 8 extensions, 888 directed strips, 1,776 signed arcs, PASS |

Lean built ContactPaths, PathCatalog, Boundary and BoundaryCatalog before running ExportCatalog. Four .olean files are generated locally. For contact_paths, path_catalog, shared_iff, boundary_catalog and strip_orbits the printed axioms were propext, Classical.choice and Quot.sound. The boundary_check lemma used propext alone. See [scope](RESULTS.md).

The test extraction used the same host, an existing Python installation and an explicit Lean executable outside the extraction. The source directory was still accessible. No second host, isolated OS or fresh package installation was tested. Research code and CSV inputs were checked against the final ZIP after documentation edits. SHA256SUMS lists every other entry.

All other scripts are preserved as historical work and were not rerun in this release check. In particular the earlier height-by-height derivations, searches, numerical regressions, priority searches and certificate generators retain their original evidence only. Checking a supplied certificate does not reproduce its discovery. Older notes mention a local .mathdeps installation. Use the pinned packages and explicit Lean path instead. Some generators overwrite CSV files, so run them in a separate copy.
