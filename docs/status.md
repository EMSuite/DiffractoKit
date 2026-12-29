# Status: DiffractoKit 0.30.0 <!-- x-release-please-version -->

DiffractoKit 0.30.0. <!-- x-release-please-version -->
It builds on ImagoKit `"0.2.0"..<"1.0.0"`. Since 0.24.1 the manifest names it at `github.com/EMSuite/ImagoKit` (the old org address only redirected).

Live:

- Cells in the seven systems, Niggli reduction, the conventional cell.
- CIF import with symmetry detection and a completeness check by IT number, by symbol or by Hall symbol (a CIF with no
  operation loop is expanded from its Hall symbol, Hermann–Mauguin symbol or IT number, in pymatgen's setting, with a warning; an operation list that is not its space group is refused, and one that disagrees with the
  Hall symbol warns); space-group-free symmetry from the atoms; reflections and rings.
- The operations of a space group from its IT number (`SpaceGroupType.operations(number:)`), so a phase known by its
  number alone gets its reflection conditions (`ReflectionList.isAllowed`).
- The space-group type the atoms show (`CrystalStructure.spaceGroupType`: IT number, spglib's short symbol and standard
  Hall number, the setting written in), equal to spglib on all 530 settings; the number a source states is kept beside it.
  A cell whose metric is more symmetric than its atoms (Amm2 written on a cube) is not named yet.
- The CIFs people have: `?` and `.` values, deuterium and tritium, dummy atoms (left out with a warning), U and B iso,
  Latin-1 and a byte-order mark, DDLm names, a publication block before the structure; mmCIF and mCIF refused by name,
  a number that is not finite refused with a typed error, and a seeded fuzz of the committed CIFs that never crashes (#117).
- Atom models built elsewhere (ASE, atomsk, VESTA, an MD run): extended XYZ and VASP 5 POSCAR read as `AtomModel` (atomic numbers, Cartesian positions in Å, the cell, periodicity, the frame count), equal to ASE 3.29.0's `ase.io.read` on a corpus of 25 files; a POSCAR without its element line is refused by name, and a million atoms read in under 2 s (#169).
- A cell that is singular, or whose volume, occupancy or metric is not a number, is refused by `UnitCell`,
  `StructureFactors.compute` and the symmetry's metric test instead of computing on an identity inverse or NaN (#147).
- A structure as stored data: `CrystalStructure.Snapshot` (Codable, with a schema version) rebuilds the same
  structure, and `CrystalStructure.fingerprint` changes with any cell parameter, any
  site's element, occupancy or displacement, a position by 1e-6, or the symmetry operations (#148, #220).
- A Materials Project structure with no key: `MaterialsProjectOptimade` searches the keyless OPTIMADE service by
  elements or formula (most stable first; an empty service is told apart from no results) and reads an entry to its
  conventional cell, checked against pymatgen on 14 recorded entries, one per Bravais lattice (#150).
  Each search row names its space group (IT number and short symbol, or its crystal system), read from its atoms as
  the preview reads the entry, since the service states none (#263).
- A Materials Project search with the user's own key: `MaterialsProjectImport.searchRequest` asks the main API by
  elements, chemical system or formula, most stable first, deprecated and GNoME entries left out; `decodeSearch` reads
  the rows (stability, calculated-only and deprecated flags, the stated space group) and `databaseVersion(from:)` the
  database version. The kit holds no key; checked on 20 answers recorded with the owner's key (#151). An entry whose stated group the cell conversion cannot reach imports with the symmetry its atoms show, the tolerance loosened up to the Materials Project's symprec 0.1 Å until the stated group shows and recorded (S mp-77 Fddd at 0.1; In mp-85 I4/mmm and Sn mp-623511 Immm, as spglib reads them without the Materials Project's 5° angle tolerance) (#218).
- Material ids in both forms: the main API serves emmet-core's alphabetical ids (`mp-aaaaaafe`); both routes accept
  them and give every id in the form people know (`MaterialsProjectImport.displayMaterialID`: `mp-134`) (#203).
- Lattice edits within the crystal system: `CrystalStructure.editingLattice` sets the free parameters (cubic a;
  tetragonal and hexagonal a, c; trigonal a, c in hexagonal axes and a, α in rhombohedral axes; orthorhombic a, b, c;
  monoclinic a, b, c, β; triclinic all six), keeps the fractional sites and refuses an edit that changes the Laue class
  (#149).
- A CIF of several structures: `CIFImport.blocks(in:)` lists its `data_` blocks and `read(_:block:)` reads one by name (#157).
- A structure written as CIF (`CIFExport.text(of:options:)`): its operation loop and one site per orbit, numbers to the bit,
  read back before it returns and written in P1 with every site, saying why, when the read-back differs (#168). A
  hexagonal structure with sites at 1/3 and 2/3 keeps its symmetry within pymatgen's reading tolerance (1e-4), the thirds
  written as pymatgen reads them, and reads back with the same content fingerprint (#220).
- Kinematic structure factors (py4DSTEM's scattering-factor table, bit for bit).
- Powder X-ray patterns (`PowderPattern.xray`): pymatgen's `XRDCalculator` peaks, 2θ, intensities and hkl labels for any
  structure, Cu Kα and pymatgen's other lines or any wavelength, a 2θ range and Debye-Waller factors; its X-ray scattering
  table bit for bit (`XRayScatteringFactors`).
- Electron powder rings (`PowderPattern.electron`) from the held ring list with relative intensities: each ring's Σ|F|²
  (multiplicity × |F|²) and its height in an azimuthally averaged profile, Σ|F|² · d² (`profileIntensity`), a drawn profile
  of any powder pattern (`profile(width:range:step:)`), and the overlapped and diagnostic peaks of several shown phases
  (`PowderPattern.marks`).
- Bonds for a crystal view by VESTA's cut-offs, as pymatgen's `CutOffDictNN.from_preset("vesta_2019")` gives them
  (`CrystalStructure.bonds`): metals show none; the table is generated from pymatgen's file.
- Pattern geometry: ring and ellipse fits, calibration, zone axes, indexing; the ring-sequence assignment of a known crystal,
  Δq from several rings, Δq from the spots of a crystal on a stated zone axis, which says what ruled out the other scales or
  refuses a tie (`LinearScale.estimateOnZoneAxis`, #289), and the single-pattern beam centre (`PatternCentre.find`, for a visible beam; `FriedelCentre`
  finds the centre of a pattern with a beam stop), radial profile and spot refinement.
- The spots of one pattern (`PatternSpots`): py4DSTEM's `get_maxima_2D` exactly, then a radial background, the beam left
  out and each spot refined.
- The spot pattern of a structure at any orientation and voltage (`SpotPattern`): py4DSTEM's kinematic pattern, every spot
  with hkl, position, d, excitation error and intensity, and its distance R = L tan 2θ at a camera length.
- The zone axis and full orientation of one measured spot pattern (`ZoneAxisSolver`): lattice-vector pairs scored on every
  spot against the kinematic pattern, the scale and in-plane turn fitted, every spot's hkl, and a verdict (solved, a tie,
  or refused for one row of spots or a poor fit); the half turn about the beam is flagged where the crystal lacks it.
- The tilt planner's kit half: the stereographic projection (orix's), the zone-axis map of an orientation (`ZoneAxisMap`:
  poles to index 3 and the traces of the lowest plane families with their Bragg angles) and a double-tilt holder
  (`DoubleTiltHolder`): the α and β that bring a zone axis onto the beam, whether the holder reaches them, and the tilt
  axis and the sense of the β readout calibrated from two indexed patterns at two tilts, which also settles the half turn
  of one spot pattern; a pair that cannot tell the two β senses apart (one that changes only one tilt) is refused as
  ambiguous, and the sense can be set by hand.
- The spots double diffraction adds to one crystal's pattern or between crystals (a precipitate in its matrix), each with
  its routes (`DoubleDiffraction`).
- Double diffraction between a precipitate and its matrix on the two drawn patterns, each position with its routes,
  weighted by the relative intensities and cut at 0.1 (`SpotPattern.doubleDiffraction(with:routeWeightCut:)`).
- The tilt of an indexed pattern off its zone axis, refined on the spot intensities (`ZoneAxisSolver.refineTilts`), with
  the look-alike tilts that agree as well returned beside the best.
- The full orientation of one spot pattern (`PatternOrientation.index`): template matches and zone-axis solutions each
  refined on positions and intensities, ranked by the intensity agreement times the share of the spots explained (so the
  spots of a second grain hide less), the best with the look-alikes that agree as well, and a flag when the pattern
  cannot decide (an alternative, or a tilt the intensities fix poorly). Orientations that fit equally come in a fixed
  order, a convention, so rounding does not choose the first answer. Checked beside py4DSTEM's own match on simulated
  foils with dynamical intensities: closer to the truth in the median, but with a parallel beam about one unflagged
  answer in five is still more than 2° off. A spot counts as missing only where the camera surely recorded, inside the
  outline of the measured spots, so a square frame or a beam off its centre does not tilt the answer (a beam stop's arm still can).
  A pattern the detector stretches by a few percent (the projector's elliptical distortion) matches at no scale;
  `index(spots:intensities:stretchLimit:)` measures the stretch on the spots, takes it out where that explains more, and
  returns it (`PatternStretch`).
- The thickness from the profile across a two-beam CBED disc (`TwoBeamThickness`): the whole profile fitted by the
  two-beam intensity with the extinction distance inside a window about the phase's structure-factor value, the fringe
  line as the cross-check, and both thicknesses when two fit equally; profiles with fewer than two minima a side are
  refused. Checked on closed forms and discs simulated with abTEM: Si 220 within 3 %, weaker, higher-angle reflections
  of Al, MgO, GaAs, Mg and Ti within 5 % where not flagged (Cu 220 always flagged); strong low-angle reflections are mostly
  refused or flagged. Not yet checked on a measured pattern.
- The ACOM matcher (CPU reference, Metal option, optional in-plane refinement) and vector-matched phase maps.
- The best phase per position across several structures, with ASTAR's phase reliability (`BestPhaseMatching`).
- One orientation value, `CrystalOrientation` (DiffractoCore): py4DSTEM's matrix from a zone axis and an in-plane angle,
  tilts and turns in the lab frame, the nearest zone axis and the angle to it, orix quaternions in and out.
- orix 0.15.0's orientation maths, moved from Electron Microscopy Studio (#179): `Rotation` and `RotationConversions`
  (every representation of Rowenhorst et al. 2015, cubochoric of Roşca et al. 2014), the 38 `PointGroup`s, `OrientationRegion`,
  `Orientations` and `Misorientations` (reduce, disorientation, distance matrix), `FundamentalSector`, `Miller` and
  `CrystalLattice` (with diffpy's `standardBase` and its `inverse`, #267), `OrientationSampling` (cubochoric), the TSL and Euler colour keys (`DirectionColorKeyTSL`,
  `IPFColorKeyTSL`, `IPFKeyImage`, `EulerColorKey`); `StereographicProjection` takes orix's two poles. `Rotation` and
  `CrystalOrientation` convert into each other, and the port's point groups and TSL key equal the kit's own.
- Crystal maps, grains, texture and slip, moved from Electron Microscopy Studio (#180): orix's `CrystalMap` (with a
  plain-array initialiser, so a reader's Euler angles or quaternions, phase ids, x, y, properties and phase headers become a
  map), `PhaseList` and `CrystalPhase` (`crystalLattice`), `NeighbourMisorientation`, `OrientationMaps` (IPF and phase
  colours), `MapAnalysis` (grain table, slip); DefDAP 1.3.1's `GrainMap`, `GrainBoundaries`, `GrainSegmentation`,
  `KernelAverageMisorientation`, `GrainOrientationStatistics` (GOS, GROD), `GrainAnalysis`; orix's `EqualAreaGrid`,
  `PoleDensityFunction` and `PoleFigures`, and the ODF (`OrientationDensity`, MTEX's kernel density, Accelerate); pole figures and
  inverse pole figures smoothed on the sphere, read at any direction (`SphericalDensity`), how strong their strongest place gets by
  chance (`PoleFigures.strongestByChance`), and the disorientations of a sample without texture (`RandomDisorientation`, Mackenzie's
  curve for cubic crystals); DefDAP's
  `SlipSystemSet`, `SlipPhase`, `SlipSystemFile`, `HexagonalAxes` (Oxford's or EDAX's), `SlipTraceAnalysis` (on `Rotation`), `NyeTensor` (GND density) and
  `DefDAPCrystalStructure`.
- Orientation symmetry and IPF keys, misorientation between two groups, `Orientation` from Euler angles with `dot`,
  `dotOuter` and `distanceMatrix`, orientation-relationship variants (beta'' in Al: 12), orientation-map planes.
- Variant orientations of a relationship stated as two pairs (`OrientationRelationship.variantOrientations`): each
  variant's orientation, label, drawn spot pattern and group of look-alikes in the view, and the second pair's misfit
  (beta'', theta' and T1 in Al: 12, 3 and 4).
- The phase finder (`PhaseFinder`): candidate phases ranked on one ring or spot pattern by the numbers ring indexing and
  the zone-axis solver already compute, with ties where the pattern cannot tell phases apart; ranked evidence, never a
  verdict. On spots a phase's own double-diffraction spots do not count against it.

Since 0.21.0: 0.22.0 adds the Materials Project search with the user's own key, extended XYZ and POSCAR atom models, the
CIF writer and the thickness from a two-beam CBED disc. What each version changed, with the migration notes: `CHANGELOG.md`.

## In progress, not wired: phase orientations from the structure alone (#81)

The aim: a crystal structure in, and the scan's phases and their orientations out, with no zone axis typed. Five steps are
merged as kit functions; none is used by `PhaseVectorMatcher.map`. State of 2026-11-11.

| Step | PR | What it is |
|---|---|---|
| 1 | #82 | The matrix orientation of every position, its spots predicted and removed (`matrixOrientations`, `removingMatrixSpots`) |
| 2 | #84 | One orientation per grain (`regularizingMatrixOrientations`) and the guarded free search of the residual (`searchOrientations`) |
| 3 | #85 | Relationships learned from the strong positions, refined, and every position scored against their variants (`learnOrientationRelationships`, `classifyAgainstVariants`); grain overlaps in the removal |
| 4 | #86 | The two passes as one call, scored on the whole pattern, firm rule by default, neighbour rule as a switch (`classifyInTwoPasses`); both passes on worker threads, cancelled between positions (#224) |
| 5 | #88 | The rational relationships near a learned one, listed and never chosen (`rationalRelationships`) |
| guard | #95 | A displaced matrix pattern is never a phase (inside `classifyInTwoPasses`) |
| input | #96 | The detector's distortion measured on the matrix's spots, for a scan with no ring (`matrixSpotDistortion`); an option of the matrix removal in `mapFromStructures`, off by default (#282) |
| guard | #103 | A neighbouring grain's spots are no phase's vectors: a grain boundary is not called a precipitate (inside `classifyInTwoPasses`) |
| guard | #301 | A match that random disks in its place would give as well is no phase: a false discovery rate of 5 % over the scan (inside `classifyInTwoPasses`, `falseDiscoveryRate`), with its own reason (`NoPhaseReason.noBetterThanChance`) |
| report | #107 | Which variants predict the same spots within the reach and cannot be told apart (`indistinguishableVariants`) |
| one call | #99 | Steps 1 to 4 chained with the values they share, returning a `PhaseMap` (`mapFromStructures`); the call an application makes. It runs every position or a choice of them, and says why a position has no phase (#281) |
| stored | 4DSTEM-Studio#576 | A finished run as plain columns and a small Codable header (`StructurePhaseMapping.snapshot`), and the run rebuilt from them and the structures without matching anything again: the same map, orientations, claims and matches |
| report | #289 | One pattern, or a region's mean, against every variant of the given phases with the map's own score: the score turned away from the fit and the margin to the next candidate that draws other spots (`matchVariants`, `StructurePhaseMapping.match`) |

Where it stands against the bar (typed zone axes through `map`):

- Thronsen et al. dataset A, stride 3: 28 771 of 29 241 positions (98.39 %) with 103 matrix positions called a phase,
  against 28 858 (98.69 %) and 104. With the neighbour rule 98.51 % and 112. The positions that decide it show one vector of
  their own: the precipitate edges. Measured before the guard of #301, which is on by default since.
- The guard of #301, measured on the same scan with another disk list (relative threshold 0.15 %, slabs 0.3 and 0.06 1/Å): 97.48 %
  right and 94 matrix positions called a phase, against 97.71 % and 110 without it. At a threshold of 0.05 % it is 86.62 % and 284
  against 33.19 % and 17 513. What it costs, and scan B: `docs/parity.md`, "False precipitates".
- The synthetic three-grain demo: relationship 0.03 degrees from the planted one, all nine precipitates found, nothing
  labelled outside them.
- Planted pairs (`TwoPassOtherMaterialsTests`):

| Pair | Relationship learned | Positions |
|---|---|---|
| alpha-Ti (hcp) + beta-Ti, Burgers | 2.65 degrees off, 12 variants for 6 | all right |
| alpha-Fe (bcc) + cementite, Bagaryatsky | 1.44 degrees off | all right |
| Al + beta'' (monoclinic), Andersen | exact | all right |
| Ni + gamma' Ni3Al, cube on cube | nothing learned | no gamma' found (known gap, pinned by the test) |

It is wired only when Thronsen A reaches the typed result on both numbers and nothing is worse on the demo or the pairs.

Next step: lattice-correspondence proposals in `searchOrientations`. For each position, besides the template proposals,
propose the precipitate orientations that put low-index precipitate lattice vectors onto matrix lattice vectors at that
position's matrix orientation (the free search does not take the matrix orientation today), and score them on the residual.
A phase on the matrix lattice (gamma') leaves only its superlattice spots after the removal and the template match never
proposes its orientation. The case to turn round is Ni + gamma' in `TwoPassOtherMaterialsTests`. Then before and after on
Thronsen A, the demo and the four pairs.

Parked: generating `map`'s entries (zone axis per variant, in-plane pair, slab) from a relationship. The typed Thronsen
entries carry hand-set values (the T1 zone [0 -4 1], a slab of 0.3 for theta'), and reproducing them by rule risks tuning
to that dataset.

Open beside it: the tolerances in Å⁻¹ should follow the disk size and the calibration (#87). Measurements, per step:
`docs/parity.md`.

## Tests

`DiffractoKitParityTests` holds the pinned comparisons against the Python references; the other test targets hold the
fast unit tests; `DiffractoKitTestSupport` holds the helpers both use.

What is checked against what: `docs/parity.md`. Timings against Python: `docs/benchmarks.md`. What is open: the GitHub
issues; known limits: `docs/parity.md`. Where it is going: the issues and their milestones.
