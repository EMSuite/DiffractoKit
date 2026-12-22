# Changelog

All notable changes to DiffractoKit. Versions are semantic (0.x: a minor release may change the API). The numbers each module
reproduces, and against what, are in `docs/parity.md`. From 0.11.0 on, release-please writes each entry from the
conventional-commit titles of the merged pull requests. The entries up to 0.10.0 use Keep a Changelog's sections (Added, Changed, Fixed, Removed, Migration).

## [0.30.0](https://github.com/EMSuite/DiffractoKit/compare/0.29.0...0.30.0) (2026-12-22)


### Features

* the scale from the spots of a stated zone axis, and one pattern matched against every variant ([#290](https://github.com/EMSuite/DiffractoKit/issues/290)) ([f1f0700](https://github.com/EMSuite/DiffractoKit/commit/f1f070099878e52e877b97471503211f14b49cb0))

## [0.29.0](https://github.com/EMSuite/DiffractoKit/compare/0.28.0...0.29.0) (2026-12-22)


### Features

* phase mapping from structures runs chosen positions and says why a position has no phase; matrix spot distortion pairs one disk per spot (its numbers change) ([#283](https://github.com/EMSuite/DiffractoKit/issues/283)) ([8b899c5](https://github.com/EMSuite/DiffractoKit/commit/8b899c5c2a696a46b898832bd385831190f90798))


### Bug Fixes

* the zone axis search turns in steps fine enough for the pattern and judges the best other axis (which axes count as sure changes); a stopped search never returns part of a result ([#288](https://github.com/EMSuite/DiffractoKit/issues/288)) ([7e1df70](https://github.com/EMSuite/DiffractoKit/commit/7e1df70353e2e68bbac8df3b3a90e780e611c40f))

## [0.28.0](https://github.com/EMSuite/DiffractoKit/compare/0.27.0...0.28.0) (2026-12-11)


### Features

* the operations of a space group from its IT number ([#274](https://github.com/EMSuite/DiffractoKit/issues/274)) ([5596c41](https://github.com/EMSuite/DiffractoKit/commit/5596c418c8f740ac5cd4593dc035707f9468995a))

## [0.27.0](https://github.com/EMSuite/DiffractoKit/compare/0.26.0...0.27.0) (2026-11-27)


### Features

* crystal map, grains, texture and deformation maps of an orientation map ([#270](https://github.com/EMSuite/DiffractoKit/issues/270)) ([c707a2e](https://github.com/EMSuite/DiffractoKit/commit/c707a2e0774180744de0d1d8f599f87f925adbb4))

## [0.26.0](https://github.com/EMSuite/DiffractoKit/compare/0.25.0...0.26.0) (2026-11-27)


### Features

* CrystalLattice.standardBase and CrystalLattice.inverse are public ([#267](https://github.com/EMSuite/DiffractoKit/issues/267)) ([4531e8b](https://github.com/EMSuite/DiffractoKit/commit/4531e8be74f606a7ac6c94e165c7a4d3495d1eb1))
* CrystalLattice.standardBase and CrystalLattice.inverse are public ([#269](https://github.com/EMSuite/DiffractoKit/issues/269)) ([4531e8b](https://github.com/EMSuite/DiffractoKit/commit/4531e8be74f606a7ac6c94e165c7a4d3495d1eb1))


### Bug Fixes

* keyless Materials Project search rows name their space group ([#266](https://github.com/EMSuite/DiffractoKit/issues/266)) ([21491bb](https://github.com/EMSuite/DiffractoKit/commit/21491bbb78c0f6b92dc743a8b4f610010531d656))

## [0.25.0](https://github.com/EMSuite/DiffractoKit/compare/0.24.2...0.25.0) (2026-11-27)


### Features

* orix rotations, point groups, fundamental sectors and colour keys on the kit's orientation types ([#264](https://github.com/EMSuite/DiffractoKit/issues/264)) ([a956542](https://github.com/EMSuite/DiffractoKit/commit/a95654227de3dd3831b59bc322abf43fb60d81fe))


### Fixtures and tests

* Index on recorded data, a twinned GaAs nanowire against py4DSTEM ([#261](https://github.com/EMSuite/DiffractoKit/issues/261)) ([5b16c2e](https://github.com/EMSuite/DiffractoKit/commit/5b16c2e86e70540d9ce221b3959e912d67b8f9d6))
* the Index matrix checks PatternOrientation on eight crystals of five systems against py4DSTEM ([#254](https://github.com/EMSuite/DiffractoKit/issues/254)) ([23956fc](https://github.com/EMSuite/DiffractoKit/commit/23956fcd3dc449d3e3b094590e80c3b5f5b7a9cb))

## [0.24.2](https://github.com/EMSuite/DiffractoKit/compare/0.24.1...0.24.2) (2026-11-26)


### Bug Fixes

* the zone-axis solver's seed pairs honour the floor, so a small frame's spots are solved ([#250](https://github.com/EMSuite/DiffractoKit/issues/250)) ([20e5cce](https://github.com/EMSuite/DiffractoKit/commit/20e5cce9aff4431bc4e4780f7f12986d49170dac))

## [0.24.1](https://github.com/EMSuite/DiffractoKit/compare/0.24.0...0.24.1) (2026-11-25)


### Bug Fixes

* the package manifest names ImagoKit at the EMSuite org ([#247](https://github.com/EMSuite/DiffractoKit/issues/247)) ([fe4c427](https://github.com/EMSuite/DiffractoKit/commit/fe4c4276aad420bae76d4f166ea960e31c3ae08f))

## [0.24.0](https://github.com/EMSuite/DiffractoKit/compare/0.23.0...0.24.0) (2026-11-25)


### Features

* double-tilt holder β sense, fitted in the calibration, ambiguous pairs refused ([#236](https://github.com/EMSuite/DiffractoKit/issues/236)) ([1ab06f5](https://github.com/EMSuite/DiffractoKit/commit/1ab06f51a0475304721db376146143e25a12d54c))
* electron rings carry their profile intensity, Σ|F|² · d² ([#239](https://github.com/EMSuite/DiffractoKit/issues/239)) ([8ffe0a6](https://github.com/EMSuite/DiffractoKit/commit/8ffe0a6f74ab4b0320958ddeb6791a5c86458e89))


### Bug Fixes

* hexagonal structures keep their symmetry when written as CIF ([#237](https://github.com/EMSuite/DiffractoKit/issues/237)) ([389036e](https://github.com/EMSuite/DiffractoKit/commit/389036e39828ac8a5728369cd13d3e8eb998d304))
* the ring fit leaves the central Gaussian free in sign, as py4DSTEM does ([#243](https://github.com/EMSuite/DiffractoKit/issues/243)) ([dadfecf](https://github.com/EMSuite/DiffractoKit/commit/dadfecf22da1a772872b0a7bdcc1e280b28aef70))


### Fixtures and tests

* check the million-atom read time only in the benchmark run ([#245](https://github.com/EMSuite/DiffractoKit/issues/245)) ([d544e91](https://github.com/EMSuite/DiffractoKit/commit/d544e9198313e9fbd344947507093ce5a84ea92a))
* the five Python references reproduce on Linux ([#240](https://github.com/EMSuite/DiffractoKit/issues/240)) ([ec6e7d7](https://github.com/EMSuite/DiffractoKit/commit/ec6e7d7fb1a7f43b0949d82c03692a842ab29497))

## [0.23.0](https://github.com/EMSuite/DiffractoKit/compare/0.22.0...0.23.0) (2026-11-24)


### Features

* import a Materials Project entry whose stated group the cell conversion cannot reach ([#234](https://github.com/EMSuite/DiffractoKit/issues/234)) ([f537269](https://github.com/EMSuite/DiffractoKit/commit/f537269571aa1f2c9a5eda876308d7e6913752b0))


### Fixtures and tests

* record the keyed Materials Project answers ([#217](https://github.com/EMSuite/DiffractoKit/issues/217)) ([fb08596](https://github.com/EMSuite/DiffractoKit/commit/fb085966aa927a9c6c411344ff80618f7f5b55eb))

## [0.22.0](https://github.com/EMSuite/DiffractoKit/compare/0.21.0...0.22.0) (2026-11-24)


### Features

* a crystal structure is written as CIF ([#219](https://github.com/EMSuite/DiffractoKit/issues/219)) ([fd9f4cf](https://github.com/EMSuite/DiffractoKit/commit/fd9f4cfecda5a90f278dd188d3b316b79806c6ac))
* Materials Project search with the user's own key ([#208](https://github.com/EMSuite/DiffractoKit/issues/208)) ([21296a9](https://github.com/EMSuite/DiffractoKit/commit/21296a96b3b14caf2c966a643a25c69e9d80d8d5))
* read extended XYZ and POSCAR structure files ([#213](https://github.com/EMSuite/DiffractoKit/issues/213)) ([902d710](https://github.com/EMSuite/DiffractoKit/commit/902d7103cf7875f07f72b255e44783ee8bec302e))
* thickness from a two-beam CBED disc profile ([#211](https://github.com/EMSuite/DiffractoKit/issues/211)) ([1a083a8](https://github.com/EMSuite/DiffractoKit/commit/1a083a84b38d6d24237c3ae39d5e63a3d51d1bad))


### Bug Fixes

* a CIF 2 small-molecule file with Cartesian site columns is read, not refused as macromolecular ([#229](https://github.com/EMSuite/DiffractoKit/issues/229)) ([b171b58](https://github.com/EMSuite/DiffractoKit/commit/b171b58524d77346b318d19f35372ace5aec2b5a))
* Cancel stops the second pass of the two-pass classification ([#228](https://github.com/EMSuite/DiffractoKit/issues/228)) ([3593ed4](https://github.com/EMSuite/DiffractoKit/commit/3593ed4cc00bcfdba8c82ea55152cede5c12b5ef))
* read a Materials Project cell the fixed centring matrix cannot convert ([#216](https://github.com/EMSuite/DiffractoKit/issues/216)) ([b364344](https://github.com/EMSuite/DiffractoKit/commit/b3643444f8c5a91f509250990117a1a3e31d9238))
* read the Materials Project's alphabetical material ids ([#214](https://github.com/EMSuite/DiffractoKit/issues/214)) ([f4b6dbe](https://github.com/EMSuite/DiffractoKit/commit/f4b6dbe3d470ab08567c6124fc9f016f8e4c8a7e))
* the keyless Materials Project search orders equal energies by the id's number, as the keyed one does ([#230](https://github.com/EMSuite/DiffractoKit/issues/230)) ([e483e3a](https://github.com/EMSuite/DiffractoKit/commit/e483e3a2468c1e9af57f3219e6c01827a1e53f87))
* the keyless Materials Project search orders equal energies by the id's number; three duplicated helpers have one copy ([#226](https://github.com/EMSuite/DiffractoKit/issues/226)) ([e483e3a](https://github.com/EMSuite/DiffractoKit/commit/e483e3a2468c1e9af57f3219e6c01827a1e53f87))

## [0.21.0](https://github.com/EMSuite/DiffractoKit/compare/0.20.0...0.21.0) (2026-11-24)


### Features

* bonds of a structure, for the crystal view ([#207](https://github.com/EMSuite/DiffractoKit/issues/207)) ([393b542](https://github.com/EMSuite/DiffractoKit/commit/393b5422bf9de3e9d03331136441fb88f1307602))
* choose a data block of a multi-structure CIF ([#196](https://github.com/EMSuite/DiffractoKit/issues/196)) ([869f110](https://github.com/EMSuite/DiffractoKit/commit/869f1100d39e81085963119549e7be815cfbc1ea))
* double diffraction between two crystals ([#206](https://github.com/EMSuite/DiffractoKit/issues/206)) ([13c8001](https://github.com/EMSuite/DiffractoKit/commit/13c8001367c1dbb456bd19143fd2edeaddfacdd0))
* edit lattice parameters within the crystal system ([#192](https://github.com/EMSuite/DiffractoKit/issues/192)) ([c4f7743](https://github.com/EMSuite/DiffractoKit/commit/c4f77432dae65520dd5e5b4aa890113c3a60c479))
* electron powder rings with intensities, a profile, overlap and diagnostic peaks ([#201](https://github.com/EMSuite/DiffractoKit/issues/201)) ([c39a83f](https://github.com/EMSuite/DiffractoKit/commit/c39a83f03ffcdf4c64902155e69f1886b431cfb5))
* electron powder rings, profile, overlap and diagnostic peaks ([c39a83f](https://github.com/EMSuite/DiffractoKit/commit/c39a83f03ffcdf4c64902155e69f1886b431cfb5))
* name the space group from the detected operations ([#205](https://github.com/EMSuite/DiffractoKit/issues/205)) ([caf72ab](https://github.com/EMSuite/DiffractoKit/commit/caf72ab668ec5aa68f4685549ec2480282c3f3a3))
* phase finder, candidate phases ranked on one pattern with ties ([8b5acaf](https://github.com/EMSuite/DiffractoKit/commit/8b5acaf51b1eab03b88a6a7d905e274c1655bac6))
* rank candidate phases against rings or spots ([#200](https://github.com/EMSuite/DiffractoKit/issues/200)) ([8b5acaf](https://github.com/EMSuite/DiffractoKit/commit/8b5acaf51b1eab03b88a6a7d905e274c1655bac6))
* read a CIF that names its space group without an operation list ([#202](https://github.com/EMSuite/DiffractoKit/issues/202)) ([1e1e3a6](https://github.com/EMSuite/DiffractoKit/commit/1e1e3a68de7b04b13e648bcdf2aa55f089f535a9))
* stereographic projection, zone-axis map and double-tilt holder ([#194](https://github.com/EMSuite/DiffractoKit/issues/194)) ([37ed8f6](https://github.com/EMSuite/DiffractoKit/commit/37ed8f6cfe60d72302f0bb62f45ab8a5e8987be5))
* variant orientations of a relationship, and which look alike in a view ([#198](https://github.com/EMSuite/DiffractoKit/issues/198)) ([7b983c5](https://github.com/EMSuite/DiffractoKit/commit/7b983c56691284e8201c328a670aba41ccf23f9f))

## [0.20.0](https://github.com/EMSuite/DiffractoKit/compare/0.19.0...0.20.0) (2026-11-24)


### Features

* a Codable structure snapshot and a content fingerprint ([#188](https://github.com/EMSuite/DiffractoKit/issues/188)) ([850bb1b](https://github.com/EMSuite/DiffractoKit/commit/850bb1b38dcea259bee306b85acb393f226871ea))
* find and read Materials Project structures without a key (OPTIMADE) ([#189](https://github.com/EMSuite/DiffractoKit/issues/189)) ([a3c5d55](https://github.com/EMSuite/DiffractoKit/commit/a3c5d55ce186f30b0f23b4df5d7b2c1c6ea8e089))
* X-ray scattering factors and powder XRD ([#184](https://github.com/EMSuite/DiffractoKit/issues/184)) ([1e6c5b7](https://github.com/EMSuite/DiffractoKit/commit/1e6c5b700bc479ef2ed38954a37c7d7d41ab29bc))


### Bug Fixes

* a singular cell, a NaN volume or occupancy and a NaN metric are refused ([#174](https://github.com/EMSuite/DiffractoKit/issues/174)) ([1fed672](https://github.com/EMSuite/DiffractoKit/commit/1fed6729bc9d25d3dab79cf320dcf137e387aab1))

## [0.19.0](https://github.com/EMSuite/DiffractoKit/compare/0.18.1...0.19.0) (2026-11-23)


### Features

* double-diffraction spots ([#175](https://github.com/EMSuite/DiffractoKit/issues/175)) ([9bd66bd](https://github.com/EMSuite/DiffractoKit/commit/9bd66bd92198e36e968965182972cf8dcac6f666))
* find the spots of a diffraction pattern ([#145](https://github.com/EMSuite/DiffractoKit/issues/145)) ([71ecae2](https://github.com/EMSuite/DiffractoKit/commit/71ecae2a5cfbb2e21d8fdf73da92f1ecc8c3d42f))
* full orientation of one spot pattern (PatternOrientation.index) ([#185](https://github.com/EMSuite/DiffractoKit/issues/185)) ([24cfc82](https://github.com/EMSuite/DiffractoKit/commit/24cfc8290013b7edb61a35445d57dcc5247eee8a))
* one orientation value (CrystalOrientation) ([#139](https://github.com/EMSuite/DiffractoKit/issues/139)) ([1e651b9](https://github.com/EMSuite/DiffractoKit/commit/1e651b9d90c1beb050fd2f40ac7b7596d2d7dee4))
* spot pattern of a structure at any orientation, with R in mm ([#173](https://github.com/EMSuite/DiffractoKit/issues/173)) ([47d66f3](https://github.com/EMSuite/DiffractoKit/commit/47d66f3dd074633c5698aef0be8570691849f666))
* tilt of an indexed pattern refined on the spot intensities ([#183](https://github.com/EMSuite/DiffractoKit/issues/183)) ([3e4c5bd](https://github.com/EMSuite/DiffractoKit/commit/3e4c5bd3650a237bb04fc93f5a841a84ac4333e7))
* zone axis of one spot pattern (ZoneAxisSolver) ([#176](https://github.com/EMSuite/DiffractoKit/issues/176)) ([2653cfb](https://github.com/EMSuite/DiffractoKit/commit/2653cfbbe3494fe11a661993d57ece9af98cc2cd))


### Bug Fixes

* CIF files with unknown values, isotopes, dummy atoms, old encodings and non-finite numbers ([#142](https://github.com/EMSuite/DiffractoKit/issues/142)) ([c849820](https://github.com/EMSuite/DiffractoKit/commit/c849820eb7321a72021b5066542f0406dc65bf6f))
* the ACOM matcher refuses a NaN excitation error, a non-finite peak and an orientation the reduction refuses ([#137](https://github.com/EMSuite/DiffractoKit/issues/137)) ([a5dcefe](https://github.com/EMSuite/DiffractoKit/commit/a5dcefecf90e59a9dd8c6c590f69867d6af9c0c9))

## [0.18.1](https://github.com/EMSuite/DiffractoKit/compare/0.18.0...0.18.1) (2026-11-18)


### Bug Fixes

* a ring ellipse fit keeps the 1D ring fit when the amorphous-ring profile departs from it, as on crystalline rings ([#135](https://github.com/EMSuite/DiffractoKit/issues/135)) ([88dde22](https://github.com/EMSuite/DiffractoKit/commit/88dde22534aa9c43083a02bf782976058cdfb773))

## [0.18.0](https://github.com/macEMSuite/DiffractoKit/compare/0.17.0...0.18.0) (2026-11-15)


### Features

* the best phase per position across several structures, with ASTAR's phase reliability ([#129](https://github.com/macEMSuite/DiffractoKit/issues/129)) ([b251f72](https://github.com/macEMSuite/DiffractoKit/commit/b251f72e7474bb291c1a7e9db2502b0dc0e96b69))
* which disk each phase claimed, for a map made from the structures ([#131](https://github.com/macEMSuite/DiffractoKit/issues/131)) ([6385c53](https://github.com/macEMSuite/DiffractoKit/commit/6385c53e75e7d7e9510ba47c16ca0820fb7c5a33))

## [0.17.0](https://github.com/macEMSuite/DiffractoKit/compare/0.16.0...0.17.0) (2026-11-14)


### Features

* phase mapping from structures reports progress through its two passes ([#127](https://github.com/macEMSuite/DiffractoKit/issues/127)) ([775356a](https://github.com/macEMSuite/DiffractoKit/commit/775356af661f5ab80c70053a8d231451eb529a91))

## [0.16.0](https://github.com/macEMSuite/DiffractoKit/compare/0.15.1...0.16.0) (2026-11-14)


### Features

* LinearScale.assign takes double-diffraction shells that match later rings only ([#126](https://github.com/macEMSuite/DiffractoKit/issues/126)) ([8b4213d](https://github.com/macEMSuite/DiffractoKit/commit/8b4213d770f1dce70c76ec078f9716405f13bf5a))


### Bug Fixes

* ACOM samples and reduces a -3m1 phase in its own -3m setting ([#122](https://github.com/macEMSuite/DiffractoKit/issues/122)) ([b4156ec](https://github.com/macEMSuite/DiffractoKit/commit/b4156ecb1bf53c0380e8cc0775775a9648ad3e52)), closes [#118](https://github.com/macEMSuite/DiffractoKit/issues/118)

## [0.15.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.15.0...0.15.1) (2026-11-12)


### Bug Fixes

* a structure from a CIF is named by the file's own chemical name ([#111](https://github.com/mac4DSTEM/DiffractoKit/issues/111)) ([3e47866](https://github.com/mac4DSTEM/DiffractoKit/commit/3e47866a54766536f4a6a56e2572eaac3f4a037b)), closes [#110](https://github.com/mac4DSTEM/DiffractoKit/issues/110)

## [0.15.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.14.0...0.15.0) (2026-11-12)


### Features

* say which variants a spot pattern cannot tell apart ([#109](https://github.com/mac4DSTEM/DiffractoKit/issues/109)) ([38c5bc9](https://github.com/mac4DSTEM/DiffractoKit/commit/38c5bc923291eb248769fd5eb6057bbd9494d173))


### Bug Fixes

* a neighbouring grain's spots are not a phase's own vectors ([a51c5c3](https://github.com/mac4DSTEM/DiffractoKit/commit/a51c5c342980c73ed3bdd6ea21612a0319dfb072)), closes [#103](https://github.com/mac4DSTEM/DiffractoKit/issues/103)
* a neighbouring grain's spots are not a phase's own vectors (a grain boundary is not called a precipitate) ([#104](https://github.com/mac4DSTEM/DiffractoKit/issues/104)) ([a51c5c3](https://github.com/mac4DSTEM/DiffractoKit/commit/a51c5c342980c73ed3bdd6ea21612a0319dfb072))
* one matrix tolerance through the second pass of mapFromStructures ([#108](https://github.com/mac4DSTEM/DiffractoKit/issues/108)) ([556b446](https://github.com/mac4DSTEM/DiffractoKit/commit/556b4468db50f28687fe6cf6b61d6aeba01b662e)), closes [#106](https://github.com/mac4DSTEM/DiffractoKit/issues/106)

## [0.14.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.13.0...0.14.0) (2026-11-12)


### Features

* one call that maps a scan's phases from the structures alone ([#101](https://github.com/mac4DSTEM/DiffractoKit/issues/101)) ([19211e3](https://github.com/mac4DSTEM/DiffractoKit/commit/19211e3702ba881fc41127534acb701a8e867884)), closes [#99](https://github.com/mac4DSTEM/DiffractoKit/issues/99)

## [0.13.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.12.1...0.13.0) (2026-11-12)


### Features

* list the rational orientation relationships near a measured one, without choosing ([#88](https://github.com/mac4DSTEM/DiffractoKit/issues/88)) ([b9255ec](https://github.com/mac4DSTEM/DiffractoKit/commit/b9255eca5b47790d02210ef5cbc0d45ced75cf53))
* orientation relationships learned from the scan, and positions classified against their variants ([#85](https://github.com/mac4DSTEM/DiffractoKit/issues/85)) ([73dadb0](https://github.com/mac4DSTEM/DiffractoKit/commit/73dadb06764251fb429bed161a09613c0d2b9531))
* the detector's distortion measured on the matrix's spots ([#97](https://github.com/mac4DSTEM/DiffractoKit/issues/97)) ([8a5d85d](https://github.com/mac4DSTEM/DiffractoKit/commit/8a5d85dee03fffab4ee03acfd84421d849d2dd3c))
* the matrix orientation held to the grain, and a phase search from the structures alone on the residual spots ([#84](https://github.com/mac4DSTEM/DiffractoKit/issues/84)) ([83b679d](https://github.com/mac4DSTEM/DiffractoKit/commit/83b679d0deb631e8f0662f9a25b46d0177e6d09e))
* the matrix orientation per scan position, and the removal of the spots it explains ([#82](https://github.com/mac4DSTEM/DiffractoKit/issues/82)) ([210998f](https://github.com/mac4DSTEM/DiffractoKit/commit/210998f9213f76a4f95805736089344cbf9379ed))
* the two passes as one call, scored on the whole pattern, with planted tests on other material pairs ([#86](https://github.com/mac4DSTEM/DiffractoKit/issues/86)) ([d09aa34](https://github.com/mac4DSTEM/DiffractoKit/commit/d09aa345ba8b80649080b761d51d07e417d472c8))


### Bug Fixes

* a displaced matrix pattern is never classified as a precipitate ([#95](https://github.com/mac4DSTEM/DiffractoKit/issues/95)) ([3c568fb](https://github.com/mac4DSTEM/DiffractoKit/commit/3c568fb66461571a28b20f817a9ba2fe1f8c2d9d))

## [0.12.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.12.0...0.12.1) (2026-11-10)


### Bug Fixes

* LinearScale.assign keeps a spread ring whole and takes the lower shell of one prediction at two scales ([#78](https://github.com/mac4DSTEM/DiffractoKit/issues/78)) ([ebae174](https://github.com/mac4DSTEM/DiffractoKit/commit/ebae1743ba16f978dfb2de2de102616e33c49552))
* LinearScale.assign reads the rings twice and refuses when the two readings disagree ([#80](https://github.com/mac4DSTEM/DiffractoKit/issues/80)) ([60d6134](https://github.com/mac4DSTEM/DiffractoKit/commit/60d61342d5cf8ec4745b4bc8b284cde954c02992))

## [0.12.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.11.0...0.12.0) (2026-11-01)


### ⚠ BREAKING CHANGES

* CIFImportError gains the case inconsistentSymmetryOperations (an exhaustive switch needs it). CIFImport.Policy gains operationMetricTolerance (defaulted, source compatible). Files whose operation list does not fit the cell, is not closed or has another crystal class than the IT number are refused where they were read before; the metric check can be relaxed through the policy.
* CIFImportError gains the case inconsistentSymmetryOperations (an exhaustive switch needs it). CIFImport.Policy gains operationMetricTolerance (defaulted, source compatible). Files whose operation list does not fit the cell, is not closed or has another crystal class than the IT number are refused where they were read before; the metric check can be relaxed through the policy.

### Features

* a CIF read warns when the operation loop and the Hall symbol disagree ([#59](https://github.com/mac4DSTEM/DiffractoKit/issues/59)) ([ea54e1c](https://github.com/mac4DSTEM/DiffractoKit/commit/ea54e1c982a0dcba7bdcf1c515ad943fbc211f82))
* FriedelCentre, the centre of a pattern with a blocked beam ([#53](https://github.com/mac4DSTEM/DiffractoKit/issues/53)) ([cec5d4b](https://github.com/mac4DSTEM/DiffractoKit/commit/cec5d4b94ab9d4d798fc3e1e01c74f060b923790))
* FriedelCentre, the centre of a pattern with a blocked beam (py4DSTEM get_origin_friedel) ([cec5d4b](https://github.com/mac4DSTEM/DiffractoKit/commit/cec5d4b94ab9d4d798fc3e1e01c74f060b923790))
* Orientation from Euler angles, dot, dotOuter and distanceMatrix ([#44](https://github.com/mac4DSTEM/DiffractoKit/issues/44)) ([c6c65a9](https://github.com/mac4DSTEM/DiffractoKit/commit/c6c65a90f89f1e9baa1002504934028dfd1f3479))
* read Hall symbols, expand a Hall-only CIF with its group ([#48](https://github.com/mac4DSTEM/DiffractoKit/issues/48)) ([2c72ae8](https://github.com/mac4DSTEM/DiffractoKit/commit/2c72ae8781c969e0097c8b8592ac0f0fdc757efe))


### Bug Fixes

* ACOM Metal argmax keeps the lowest bin on an exact tie ([#63](https://github.com/mac4DSTEM/DiffractoKit/issues/63)) ([bc22dc5](https://github.com/mac4DSTEM/DiffractoKit/commit/bc22dc598ea68518d5c743b7817acd338b61296b))
* PatternCentre.find refuses a blocked beam instead of returning a Bragg spot or the stop rim ([#55](https://github.com/mac4DSTEM/DiffractoKit/issues/55)) ([b210444](https://github.com/mac4DSTEM/DiffractoKit/commit/b210444ed4f4e1289ce64f1b50154f4170ca490c))
* refuse a CIF operation list that is not its space group ([#49](https://github.com/mac4DSTEM/DiffractoKit/issues/49)) ([1319b34](https://github.com/mac4DSTEM/DiffractoKit/commit/1319b347c7eaf8107765bf5829d31d3ecb3c9715))
* ring profile fit stops runs that cannot improve (R 600 px from 24 s to 5 s) ([#51](https://github.com/mac4DSTEM/DiffractoKit/issues/51)) ([2171e36](https://github.com/mac4DSTEM/DiffractoKit/commit/2171e366009b5247977435abd0950035512261df))


### Performance Improvements

* ACOM Metal path 1.9x faster at 600 beam directions, 3.2x at 2400 ([#61](https://github.com/mac4DSTEM/DiffractoKit/issues/61)) ([e3a8508](https://github.com/mac4DSTEM/DiffractoKit/commit/e3a85085b6e02131fbd052266ba4cf8cdf71b24e))


### Fixtures and tests

* name why orix Misorientation.reduce misses the smallest angle ([#43](https://github.com/mac4DSTEM/DiffractoKit/issues/43)) ([7354509](https://github.com/mac4DSTEM/DiffractoKit/commit/7354509f61d85748b6c7e1a49cf3f1c153b50da8))
* no corner of the ACOM zone is sparser; a pattern between templates lands within the hole ([#60](https://github.com/mac4DSTEM/DiffractoKit/issues/60)) ([c426184](https://github.com/mac4DSTEM/DiffractoKit/commit/c426184c6489296de868c83265227c1a5904afe0))
* retire the apps-parity dumps, name tools, fixtures and tests by subject ([#35](https://github.com/mac4DSTEM/DiffractoKit/issues/35)) ([f0dd2ec](https://github.com/mac4DSTEM/DiffractoKit/commit/f0dd2ec1c19eefe5ac3f97cfdc9e719d2f04464a))
* ring-fit bias follows the gap to the neighbouring ring, shared by py4DSTEM ([#52](https://github.com/mac4DSTEM/DiffractoKit/issues/52)) ([8ddbb98](https://github.com/mac4DSTEM/DiffractoKit/commit/8ddbb988c7c0717502915d88547b0a39f659fd9e))
* ring-list shape tests moved in from an app ([938731a](https://github.com/mac4DSTEM/DiffractoKit/commit/938731ac37e51b8eb0c8eca07c3462933f5718c5))
* ring-list shape tests moved in from macTEM ([#38](https://github.com/mac4DSTEM/DiffractoKit/issues/38)) ([938731a](https://github.com/mac4DSTEM/DiffractoKit/commit/938731ac37e51b8eb0c8eca07c3462933f5718c5))
* the large ACOM off-grid failures are coincidence twins of the truth ([#46](https://github.com/mac4DSTEM/DiffractoKit/issues/46)) ([b87b5d5](https://github.com/mac4DSTEM/DiffractoKit/commit/b87b5d5480b6a7afde3894d21986a52b1344bc78))
* the nine review regression CIF headers say which structure each holds and what it tests (comment lines only; no pin or value changes) ([8bd454a](https://github.com/mac4DSTEM/DiffractoKit/commit/8bd454a46d03807c2e55b7780e41a0c6a2972050))

## [0.11.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.10.0...0.11.0) (2026-10-30)


### ⚠ BREAKING CHANGES

* drop unused public API and split PhaseVectorMatching.swift ([#34](https://github.com/mac4DSTEM/DiffractoKit/issues/34))

### Code Refactoring

* drop unused public API and split PhaseVectorMatching.swift ([#34](https://github.com/mac4DSTEM/DiffractoKit/issues/34)) ([8acda80](https://github.com/mac4DSTEM/DiffractoKit/commit/8acda809ccbb474e7e54558360dc4c009b52473f))

## [0.10.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.9.1...0.10.0) (2026-10-22)

Misorientation, orientation-relationship variants, ring-sequence assignment, and what the consuming applications asked of the kit. Additive except one case in an error enum (see Migration).

### Added
- **Misorientation and orientation** (`DiffractoOrientation`, orix 0.15.0): `Misorientation(matrix, source:, target:)` with `equivalent(grainExchange:)` and `reduce()` /
  `mapIntoSymmetryReducedZone()` between two different groups; `Orientation` with `reduce()`, `angle(with:)` and `inEulerFundamentalRegion()` (Bunge, the MTEX
  procedure, all 11 Laue classes and -3m in both settings). Pinned to orix on 12 group pairs and every class (1e-15). **Deviation:** orix's `reduce()` is not the
  smallest angle on 4 of 492 draws (2.18 against 0.92 rad on one); the kit returns the smallest angle (`docs/parity.md` P36).
- **Orientation-relationship variants:** `OrientationVariantSet` (variants, `nearestVariant(of:)`), `OrientationRelationship.variants(of:matrix:precipitate:)` and
  `.rotation(_:_:precipitate:matrix:)` (the relation from two "parallel to" statements, as `PhaseDefinition` already states them), `observedRelation` for ACOM and phase-map
  orientation matrices. beta'' (Mg5Si6) in Al: 12 variants, four needle variants per <001> axis, variant angles 0/90/120/180, the relation's own disorientation arctan(2/3)
  (planted truth; no Python reference computes the set).
- **`LinearScale.assign`** (and `estimateAssigned`, `LinearScaleAssignment`, `LinearScaleAssignmentError`): which of the crystal's first shells is the first observed ring,
  from the sequence of rings, with named refusals; Al [001] reads {200} and delta q is exact (the old assumption of {111} read 13.4 % low). Moved from mac4DSTEM's `ShellAssignment`.
- **`LinearScale.fit`** (`LinearScaleFit`): delta q from several indexed rings by least squares with a standard error.
- **Single-pattern measurements:** `PatternCentre.find` (the unscattered beam's centre), `PatternRadialProfile.about` (ellipse-corrected radial profile), `PatternSpot.refine` (subpixel
  spot centre). Asked for by macTEM. Planted truth, `validation: "none"`.
- `ReflectionFamily` has a public initialiser. `OrientationSymmetryError.differentSymmetry`.

### Changed: diagnosed, no number changed
- The {111} ring fit reading 0.1 % low (macTEM open item): the cause is the tail of the neighbouring {200} ring inside the annulus, which the one-ring profile model absorbs. A single
  ring is exact to 3e-8 px; the bias is -0.041 px for the annulus 29 to 37, -0.003 px for 29 to 36 and -3e-6 px for 29 to 35, and linear in the neighbour's amplitude
  (`RingFitNeighbourTailTests`). No number changed: end the annulus before the neighbour's tail.
- Already true, now tested: `CIFImportError`, `KinematicError` and `EllipseCalibration.FitError` are `LocalizedError`s with the kit's own text (since 0.2.0); a CIF that names its
  group by Hermann-Mauguin symbol alone is held to the same completeness as one named by number (since 0.9.0).

### Migration
`OrientationSymmetryError` has a new case, `differentSymmetry`: a `switch` over it that has no `default` must handle it. Nothing else changes for a consumer. mac4DSTEM can delete
`ShellAssignment` (marked `delete at DiffractoKit 0.10.x`) and call `LinearScale.assign`; macTEM can delete its `refineSpot` interim.

## [0.9.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.9.0...0.9.1) (2026-10-21)

Tests, docs and one speed fix. No number, default or public symbol changes.

### Changed
- Speed: `SymmetryDetection.closedSubset`, the closure check of the detected operations, no longer composes every pair as a
  heap-allocated matrix and searches linearly. It was 95 % of `CIFImport.read` on a 32-atom P1 supercell (measured: 281 of
  297 ms); rotations get ids and a product table, translations a bucket list, and `translationsEqual` still decides, so the
  returned operations are the same (`ClosureEquivalenceTests` compares it with the old code on closed and broken sets). `read` of that
  file: 67 ms (median), the 0.9.0 table's 351 ms. Still about 27 times pymatgen's parser, which does not detect symmetry;
  the rest is in `docs/open-items.md`, which now lists `cif_import` first with the measured cause.

### Changed: tests
- The 33 parity rows marked [S] (pins stricter than upstream): 31 loosened, 2 lost only the marker (see below). Loosened to the upstream tolerance stated in each row: rtol 1e-7
  (with a 1e-12 floor for exact zeros) where upstream states none, `tol` 1e-5 for the Niggli reduction, orix's allclose
  (atol 1e-8, rtol 1e-5) for the orix rows, `symprec` 0.01 angstrom (as a fraction of the longest edge) for operation translations,
  rtol 1e-7 for the XRD peak sum (pymatgen's `SCALED_INTENSITY_TOL` is a drop threshold, not a comparison tolerance). Files: PinsTests, ReductionTests, ConventionalCellTests,
  ConventionalSymmetryTests, CrystalPresetsTests, MaterialsProjectImportTests, ScatteringPinsTests, RingCalibration{Pins,Q}Tests,
  Slice4PinsTests, OrientationSymmetryTests, Orix{IPFKey,Disorientation,Direction}Tests, Py4DSTEM{,Real}FamilyTests,
  TrigonalSettingTests. No fixture moved. Two rows were not stricter and lost the marker only (P11's SciPy optimum; the P25 spot
  bound is [L], float32 upstream). Closure, orthogonality and the kit's own invariance checks keep their tight bounds.

### Changed: docs
- `docs/parity.md`: no [S] left; the three 0.9.0 numerics have rows (opt-in in-plane parabola refinement: partly, the vertex
  formula is py4DSTEM's but is applied to the kit's own correlation; the mirror flag and pattern-angle planes: partly, no Python
  counterpart; `minimumMatrixEvidence`: partly, no Python counterpart), the Summary counts follow (148 rows, 58 partly).
- pymatgen versions stated once: the disk has pymatgen-core 2026.10.16 under a `pymatgen` 2026.9.24 metapackage; the older
  fixtures record pymatgen-core 2026.9.23; `cif-symmetry-pins.json` records `pymatgen` 2026.9.24 and regenerating it on 2026-10-21
  gave a byte-identical file, so its numbers hold under 2026.10.16 (P35, `docs/benchmarks.md`, `docs/open-items.md`, `pins.py`).
- The 0.9.0 commit skipped the Sonnet review (numerics-touching: ACOM refinement, planes, phase evidence, CIF checks). The 0.9.1 diff (closure rewrite, loosened pins, new rows) had one; its findings are applied (XRD pin to rtol 1e-7, small-angle floor in the orix angle pins, boundary and wrap cases and a seeded generator in `ClosureEquivalenceTests`). The 0.9.0 numerics themselves have still had no review of their own.

### Migration
None.

## [0.9.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.8.1...0.9.0) (2026-10-21)

The kit audit: the three diagnose-first items (phase matching, ACOM mirror and in-plane angle, CIF symmetry) diagnosed with
the experiment named in each test, the parity table and the benchmark table rewritten against the Python sources on disk.
No existing default changes: every new behaviour is opt-in except the two CIF fixes below, which turn a wrong refusal into an
import and a missed refusal into one.

### Added
- `CIFImport`: a group named by Hermann-Mauguin symbol alone (no IT number) is held to the same completeness as one named by
  number (`CIFImportError.incompleteSymmetryOperationsForSymbol`); `requiredOperationCount(hermannMauguin:...)` reads
  the point-group order and the centring from any of the 1 048 spellings spglib 2.8.0 lists (checked against its table).
- `CIFImport.requiredOperationCount(spaceGroup:...rotationsDiagonal:)`: the new argument lets the listed rotations settle
  whether a centred monoclinic cell is conventional.
- `ACOMMatcher(library:refinesInPlaneAngle:)`: the in-plane angle at the vertex of the parabola through the correlation peak
  (CPU `match` and the CPU scan; the Metal path and `result(scores:bins:mirrored:)` carry the bin). Default false.
- `OrientationMapAnalysis.mirroredPlane` and `patternInPlaneAnglePlane`: the per-position mirror flag, and the in-plane angle
  with a mirrored match's added half turn taken off.
- `PhaseVectorSettings.minimumMatrixEvidence` (default 0, off): "the matrix, by exclusion" needs at least this many vectors
  removed as the matrix's, else the position is "not indexed".
- `docs/benchmarks.md` and `tools/benchmarks/` (kit and Python harnesses, results of 2026-10-21); `docs/open-items.md`.

### Fixed
- A primitive C-centred monoclinic cell with beta = 90 (two right angles, like the conventional cell) was refused with its
  correct 4-operation list; the listed rotations (not diagonal in a primitive basis) now decide.

### Changed: diagnosed, nothing changed by default (the experiments are tests)
- Phase matching: `minimumVectors` = 2 is the paper's rule (one or no survivor is the matrix) and the survivor count cannot tell
  "the matrix explained everything" from "nothing was there" (`minimumMatrixEvidence` above). The completeness-aware cross-phase
  ranking loses at small noise (23 wrong of 400 against 0 at sigma 0.003 A^-1) and wins only near the pair radius (20 against
  53 at 0.010), so neither dominates and the default stays.
- ACOM: the 37 to 43 of 200 off-grid self-recovery failures at 1.4 degrees are the in-plane bin (128 bins are 2.8 degrees apart):
  35 fail at 128 bins, 14 with `refinesInPlaneAngle`, 9 at 512 bins, 34 with four times the zone axes. The `mirrored` flag
  already exists on `OrientationResult`; the app's raw `acom_in_plane` lacked it. The 7 of 200 above 10 degrees are zone axes
  whose centrosymmetric pattern has a symmetry of its own.

### Migration
Source-compatible except: (1) `CIFImportError` gains a case, so an exhaustive `switch` on it needs `.incompleteSymmetryOperationsForSymbol`;
(2) `requiredOperationCount(spaceGroup:...)` has a new defaulted argument (call sites compile unchanged). mac4DSTEM: publish
`OrientationMapAnalysis.mirroredPlane` beside `acom_in_plane` (or use `patternInPlaneAnglePlane`), and consider
`ACOMMatcher(library:refinesInPlaneAngle: true)` for the scan. Phase maps: set `minimumMatrixEvidence = 1` to stop vacuum and stray-peak
positions counting as matrix once a labelled scan has cleared it.

## [0.8.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.8.0...0.8.1) (2026-10-21)

### Added
- `OrientationMapAnalysis` in `DiffractoOrientation`: `eulerText`, `reliabilityThreshold(percentile:)`, `fractionOfMatched`, the per-position planes
  (reliability, score, in-plane angle, φ1, Φ, φ2, symmetry disorientation) and `ipfZRGBA` (low-reliability grey mask) over a
  scan's `[OrientationResult]`; moved unchanged from mac4DSTEM's `OrientationMap`, whose container and image types stay in the app.
  No existing number changes.

### Migration
mac4DSTEM (`OrientationMap`): forward its methods to `OrientationMapAnalysis` on `results`, wrapping the planes in `FloatImage` / `RGBAImage`.
Not moved: the learned detector (Paul's decision), `ACOMCrystalSymmetry`'s test-only unreduced fallback; the open phase-matching, ACOM-mirror and CIF-symmetry items are diagnose-first.

## [0.8.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.7.1...0.8.0) (2026-10-21)

The one numeric piece mac4DSTEM still carried that belongs here. No existing number changes.

### Added
- `LinearScale.estimate(radiiPerPosition:referenceRadiusInvAngstrom:secondShellRadiusInvAngstrom:minimumRadiusPixels:)` in
  `DiffractoGeometry`: the linear reciprocal scale Δq (Å⁻¹ per pixel) from the innermost reflection of a known crystal over many
  positions (same-shell cluster mean per position, median over positions, MAD, second-shell ratio beside the crystal's prediction),
  with `LinearScaleEstimate` and `LinearScaleShellCheck`. Ported from mac4DSTEM `KnownCrystalQCalibration.estimate` with the
  app's Bragg-vector and origin types replaced by plain radii; needs no camera length. Reports, refuses nothing.

### Migration
mac4DSTEM: build `radiiPerPosition` from its Bragg vectors (distance of each peak from the origin) and delete
`KnownCrystalQCalibration.estimate` (keep the app's `QCalibrationEstimate` façade or typealias to the kit's).

Not moved, by design: `ACOMCrystalSymmetry` / `OrientationMap` / `MetalACOMMatcher` (app, by the app's own design); the open phase-matching, ACOM-mirror and CIF-symmetry items are diagnose-first behaviour questions, not missing code.

## [0.7.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.7.0...0.7.1) (2026-10-21)

The ImagoKit dependency accepts `"0.2.0"..<"1.0.0"` (was 0.2.x), so a consumer can take ImagoKit 0.4.0. Only `FFT1D` is used; the ACOM, phase and orientation tests pass against ImagoKit 0.4.0.

## [0.7.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.6.0...0.7.0) (2026-10-21)

The ACOM asks of the apps' kit switch: what mac4DSTEM still carries a copy of around `ACOMMatcher` and `ACOMTemplateLibrary`. No
number changes: every addition is checked against the existing CPU route (`match`, `matchAll(peaks:)`), which stays the reference.

### Added
- `ACOMTemplateLibrary.generate(reflections:...)` and `generate(crystal:...)` take `isCancelled` (polled before every beam
  direction) and `progress` (fraction of directions done, from the calling thread, ending at 1). Cancelled: `ACOMError.cancelled`.
- `ACOMMatcher.result(scores:bins:mirrored:)` and `result(forwardScores:forwardBins:mirrorScores:mirrorBins:)`: the winner, the
  distinct runner-up and the symmetry-reduced orientation from per-template scores a caller computed itself (the GPU path of an
  app). The two-pass form merges the passes by `match`'s rule (the mirrored pass wins only when strictly larger). Malformed input
  (wrong lengths, a bin outside the azimuthal grid) is `.empty`. The kit's own Metal path now goes through it.
- `ACOMMatcher.matchAll(width:height:originX:originY:...peaksAt:)`: the peaks of a position come from a closure returning any
  `Collection` of `ACOMPeak` (a `lazy.map` over the app's own peak type), so no `[[ACOMPeak]]` is built; called from worker threads,
  only for selected positions. `match`, `templateScores`, `experimentalPolarImage` and `experimentalFFT` are generic over the same.

### Changed
- `experimentalPolarImage` draws the image for one peak (nil only for none); `match`, `templateScores` and `experimentalFFT` still
  need `minimumPeakCount` (2).
- `CellStandardisation` needs no change for species lists and disorder: a site with several species is one `AtomSite` per species at
  one position (the rule `MaterialsProjectImport.structure(from:)` has applied since 0.6.0); occupancy and label survive the conversion
  (test `CellStandardisationDisorderTests`). The app drops its adapter and calls `MaterialsProjectImport.structure(from:)`.

### Migration
- `ACOMError` has a new case `cancelled`: an exhaustive `switch` over it needs one more branch.
- The generic `match`/`matchAll` overloads accept everything the array forms did; no call site changes.

## [0.6.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.5.0...0.6.0) (2026-10-20)

Orientation symmetry beyond the three app classes, pinned to orix; the py4DSTEM direction families; the preset crystals, the
Materials Project models and the phase model that the two apps carry.

### Added
- The second `-3m` frame. `ThreeBarMSetting` (`.threeBarOneM` = -31m, twofolds between the axes, the default and the kit's original setting;
  `.threeBarMOne` = -3m1, twofolds on a, b and -(a+b): P-3m1, P-3c1, R-3m and R-3c in hexagonal axes), `CrystalOrientationSymmetry(laueClass:setting:)`
  and `.threeBarMSetting`, `PhaseModel.orientationSymmetry(of:)` (the class and, for -3m, the setting the structure has), `PhaseModel.orientationSetting`
  (and an `orientationSetting:` initialiser parameter). `PhaseModel.orientationClass(of:)` now names -3m for P-3m1 and R-3m too: all
  15 pinned space groups are in a standard setting (13 before). The orix IPF key (frame: the identity for -3m1, Rz(-30 degrees) for -31m),
  `reduce`, `disorientation`, `reduceDirection` and the py4DSTEM family work in both. Pinned: the operators equal the proper part of pymatgen / spglib's
  point-group operations of space groups 162 to 167 (gap 0, fractional matrices exact), orix `D3d` (RGB 2.98e-8; reduce and pair angles
  as the other classes). A rhombohedral-axes R-3m cell is still nil (not a standard setting).
- `Py4DSTEMOperatorOrder` and `py4DSTEMDirectionFamily(_:order:)`: `.pymatgen` (the new default) scans the operators in the order a real py4DSTEM
  `Crystal` has them (pymatgen's `get_point_group_operations()`); `.sortedFractional` is the 0.6.0 harness order. Pinned on 57 real
  py4DSTEM `Crystal`s (12 class/setting entries, centrosymmetric space groups, 8 607 matrices): family entries within 1e-12 (measured 4.4e-16). The harness
  order disagreed with real crystals for 2/m and -3m (-31m) on 139 and 136 of 151 matrices (the fallback operator of a direction no operator
  brings into the sector is the first one, the twofold in the sorted list and the identity in a real crystal's); every other class agrees either way on the pins. Space groups of one class that list the operators in another order (origin choice 2, some centred groups)
  gave identical families on every pinned matrix.
- `ACOMBackend` (`.cpu`, the default and the reference; `.metal`), `matchAll(..., backend:)` and `ACOMMatcher.isMetalAvailable`: the template correlation
  and the inverse-angle search on the GPU through Metal, the polar image and forward ring FFTs, the winner/runner-up choice and the symmetry reduction
  on the CPU with the reference's own code. The shader is compiled at run time (no Metal build step; the package builds unchanged where Metal is
  unused, and `.metal` returns nil there). Against the CPU: scores within 1e-6 absolute (measured 3.0e-7), template, in-plane angle, mirror flag
  and Euler angles identical on the app-route pins (14 patterns, margins > 1e-4); on a 156-position synthetic scan two positions took the other pass at a tie
  within rounding (both passes score alike on a mirror-symmetric pattern), counted in the test. About 1.3 times the speed of 8 CPU workers on a 64 x 64 scan at machine load 14
  (`tools/acom-benchmark`; the CPU forward FFTs dominate what is left).
- `IPFColorKey.orix`: orix 0.15.0's `DirectionColorKeyTSL` (the EDAX/TSL key as in MTEX) for all eleven Laue classes, in the kit's
  standard settings. `IPFColorKey.native` now has a key for every class: the app's own m-3m, 6/mmm and b-unique 2/m keys
  are unchanged (pinned to their Float bits), and the other eight classes use the orix key. Measured against orix on 2 777
  poles: worst RGB gap 2.98e-8 (Float rounding). The app's native keys versus orix: m-3m 3.5e-6, 6/mmm 0.30, 2/m 1.0 (different
  conventions for the last two). 2/m and -3m are mapped from orix's settings by a fixed frame (`docs/orientation-symmetry.md`).
- `CrystalOrientationSymmetry.disorientation(from:to:)`: the smallest angle between two orientations of one crystal (Double
  radians) with the reduced matrix. `reduce(_:)` and the pair angle were cross-checked against orix 0.15.0 for all eleven
  classes on seeded random orientations and pairs: Float angle within 1.19e-7 rad, reduced matrix within 6.7e-16, pair angle within
  1.4e-14 rad. **No change to the reduction was needed.**
- `CrystalOrientationSymmetry.py4DSTEMDirectionFamily(_:)`: py4DSTEM f050d207's `symmetry_reduce_directions` (`Orientation.family`),
  all eleven classes, identical to the real function (worst gap 0.0) on 6 990 of 7 161 pinned columns (171 columns on a sector wall are not compared); the operator order is the pin harness's (sorted), which can differ from a real crystal's pymatgen order where several operators qualify. It
  returns families, not a rotation; `reduce` is still the minimum-angle rotation.
- `CrystalPresets` (DiffractoCore): fcc, bcc, simple cubic, diamond, hcp and the cubic families; Au, Al, Ni, Cu, Fe, Si, Mg at the
  apps' lattice constants; beta'' (Mg5Si6, C2/m) and 2H-WS2 from their literature refinements. Pinned to independent pymatgen
  `Structure.from_spacegroup` expansions and spglib (volume and d 4e-16 relative, sites 3e-11, Laue class and operation count exact).
- `MaterialsProjectSummaryResponse` and the other wire types, `MaterialsProjectImport` (`request`, `decode`, `firstDocument`,
  `structure(from:)`, `check`, `parseFormula`, `Failure`), `PhaseExpectation`, `PhaseExpectationVerdict` (DiffractoCore): the
  apps' Materials Project JSON models and verdicts on the kit's `CellStandardisation`; no network access.
- `PhaseModel`, `PhaseModelLibrary`, `PhaseModelSource`, `PhaseModelIssue` (DiffractoOrientation): the apps' `CrystalModel` checks
  (cell, basis, occupancy, close contacts, `unsupported_element`, a declared symmetry the cell does not have), provenance and the
  FNV-1a content fingerprint (recomputed independently), built-in models by id, and `PhaseModel(materialsProject:fetchedAt:)`.
  `PhaseModel.orientationClass(of:)` generalises the apps' cubic / hexagonal / monoclinic test to the eleven classes: a class is
  named only when the structure's own Laue operators in its cell are the class's standard operators (agrees with spglib's Laue class
  on all 15 pinned space groups; it first returned nil for the two -3m1 groups, P-3m1 and R-3m in hexagonal axes, twofolds on a, which the second -3m frame above now covers).
- `tools/orix/` (provision script, `ipf-pins.py`, `disorientation-pins.py`), `tools/symmetry/family-pins.py`, `tools/presets/pins.py`;
  consumer-check 690 checks (was 666).

- `reduceDirection` and `sampleFundamentalZone` cross-checked against orix 0.15.0 (`Vector3d.in_fundamental_sector`, orix's Laue groups) for all eleven classes
  and both -3m settings: 3 765 poles, the reduced pole is in the orbit of the input and of orix's folded pole (1.1e-15) and every orbit member reduces to
  the same pole (9e-16); samples lie in the zone, are pairwise inequivalent, and their covering radii are recorded (`docs/orientation-symmetry.md`). No change to the kit was needed.
- consumer-check: 710 checks (was 690) and negative controls for the 0.6.0 DiffractoOrientation symbols (the controls file had none for them).

### Changed
- `py4DSTEMDirectionFamily(_:)` (unreleased 0.6.0 API, first added above) scans a real crystal's operator order by default; pass `order: .sortedFractional` for the harness order.
- `PhaseModel.provenance` adds `laue_class` and, for -3m, `laue_setting`; it does not carry the app's `validation: none` / monoclinic note for 2/m (an app policy label; the app keeps adding it).
- `OrientationSymmetryError.nativeKeyUnavailable` is no longer thrown (kept so `switch` statements compile).

### Migration
- `CrystalOrientationSymmetry(laueClass: .threeBarM)` is unchanged (-31m). A -3m1 structure (P-3m1, R-3m) now has a class from `PhaseModel.orientationClass(of:)`: build the
  symmetry with `PhaseModel.orientationSymmetry(of:)` (or `CrystalOrientationSymmetry(laueClass: .threeBarM, setting: .threeBarMOne)`) so its operators and colour
  key are the structure's; a consumer that built `CrystalOrientationSymmetry(laueClass: model.orientationClass!)` for a -3m1 model gets the -31m operators, which are wrong for that cell. `PhaseModel.orientationSymmetry` does it right.
- `IPFColorKey` has a new case, `.orix`: an exhaustive `switch` over it needs one more case.
- `ipfColor(direction:key: .native)` for a class other than m-3m, 6/mmm and 2/m no longer throws `nativeKeyUnavailable`; it returns
  the orix colour. A consumer that treated the refusal as "no key" now gets a key.
- Nothing else changes: no existing number moves. mac4DSTEM and macTEM may drop their own `Crystal` presets, `ReferenceStructures`,
  `CrystalModel` checks and `MaterialsProjectImport` wire types for the kit's (their `ACOMCrystalSymmetry` family becomes
  `PhaseModel.orientationClass`; the apps' `.identity` is `nil`, and the kit also reduces tetragonal, orthorhombic, cubic m-3, trigonal
  and 6/m cells that the apps called unreduced).

## [0.5.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.4.1...0.5.0) (2026-10-20)

ACOM matching over a whole scan, so the apps can drop their own scan loop (mac4DSTEM `OrientationMatching.matchAll`, CPU path).

- `ACOMMatcher.matchAll(peaks:width:height:originX:originY:invAngstromPerPixel:selection:maxWorkers:isCancelled:progress:)`:
  positions dealt round-robin over worker threads (default: the active processor count), `isCancelled` polled before every
  position (a cancelled run returns nil), `progress` in 1 % batches, non-decreasing, the last call 1. Each position is exactly `ACOMMatcher.match`,
  so no pinned number moves.
- `ACOMScanSelection` (`full`, `preview(maxDimension:)`, `square(centerX:centerY:radius:)`) and `ACOMScanResults` (the grid,
  `expandedPreview(selection:)`), taken from the app's `ACOMScanSelection` and `OrientationMap` container; the map's presentation
  (Euler read-out text, reliability and IPF-Z images) stays in the app.
- `tools/acom-benchmark`: the speed measurement. On the default 600-direction library (32 x 128 bins, 19 peaks a pattern), under a
  machine load of about 9: 1.45 ms a pattern on one worker, 0.24 ms on eight (4 200 patterns a second; 2026-10-20, load 3); a 256 x 256 scan is about
  2 minutes on one worker and 20 seconds on eight. A cancel request is therefore honoured within one pattern (about 2 ms).

Not here: the apps' Metal backend (measured slower than this CPU path in the app, kept in the app as a named option) and strain
mapping (a Bragg-vector lattice fit with no crystal in it; it belongs to CuboKit).

### Migration
Additive: a consumer of 0.4.1 recompiles unchanged. mac4DSTEM replaces its CPU `matchAll` loop and `ACOMScanSelection` with the
kit's; the Metal path and the `OrientationMap` presentation stay.

## [0.4.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.4.0...0.4.1) (2026-10-16)

Dependency range only; no API, source or number changes.

- ImagoKit is now `.upToNextMinor(from: "0.2.0")` (was `exact: "0.2.0"`), so an app that pins exact kit tags resolves one ImagoKit.

### Migration
None for consumers of 0.4.0 beyond re-pinning to 0.4.1. A consumer may now use any ImagoKit 0.2.x.

## [0.4.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.3.1...0.4.0) (2026-10-16)

Orientation symmetry for all eleven Laue classes, the ACOM matcher, the Materials Project cell import, and helpers for
application front ends (crystal loading, ring overlay, indexing display, ring scale).

### Migration
Additive: no existing signature or number changes, so a consumer of 0.3.1 recompiles unchanged. The one change to the
package graph is a new dependency, ImagoKit 0.2.0 (exact), for `FFT1D` (ImagoFFT), used by `DiffractoOrientation` only;
a consumer that also pins ImagoKit must pin 0.2.0 (0.2.0 is additive over 0.1.1). The 0.3.1 fix (symmetry detection of
non-lattice rotations) is included in this tag.

### Added
- `RingScale` (DiffractoGeometry): |q| of a ring radius and the radius of a |q| under a `RingCalibration` (the exact closed forms with a beam energy, the linear Δq·R without one), the linear helper `RingScale.linear(radius:deltaQ:)` and `fitVersusFile`, ported from an application; its forms agree with `RingCalibration.q`/`radius` (P24). The application's `fileScale` is not ported (the kit has no `CalibrationUnitConversion`).
- `IndexingDisplay.index` and `DisplayedIndexing` (DiffractoGeometry): the numbers a room shows for `RingIndexing`'s decision (sigma_q from a percent tolerance, delta %, |dd|/d, z, margin, odds and the "> 10⁶ : 1" cap text), ported from an application; the decision is untouched (P23).
- `RingOverlay` and `RingEllipse` (DiffractoGeometry): a ring fit as an image-coordinate ellipse (x = column, y = row), the drawing polyline, the predicted ring of another family, and the point-to-ellipse distance, ported from an application (P22).
- `CrystalLoading.load(bytes:fileName:)` and `LoadedCrystal`: a CIF from bytes with a 5 MiB cap, strict UTF-8, `CIFImport` and a lower-case hex SHA-256 of the bytes, ported from an application; refusals `CrystalLoading.Refusal.tooLarge`/`.notUTF8`, importer errors unchanged (P21).
- `CellStandardisation.standardise`: the primitive-to-conventional conversion of a centred cell (fixed ITA matrices for F, I, C, A, B, R) with its guards, its F conversion pinned to pymatgen `SpacegroupAnalyzer` standard cells (P20; I by a closed form). The reference route is `CrystalStructure.detectingSymmetry(...).conventionalSetting`.
- `CrystalOrientationSymmetry`: proper operation tables and minimum-angle rotation reduction for all eleven Laue classes,
  with deterministic quaternion ties, direction folding and fundamental-zone sampling. Standard settings are explicit;
  there is no unknown-class or identity fallback.
- `IPFColorKey.py4DSTEM`: the pinned automatic-sector, full-mask beam key of py4DSTEM f050d207, bit identical after
  converting Python's Double RGB to the public Float RGB type. Pass Python family poles (original poles for 2/m).
- `IPFColorKey.native`: the previously existing m-3m, 6/mmm and b-unique 2/m keys, pinned to its original Float bits. Other
  native keys throw a named refusal. Invalid rotations, poles and sampling counts are refused explicitly.
- Pinned pymatgen point-group operations, SciPy minimum-angle fixtures, py4DSTEM colour fixtures and original-source
  native colours/samples; generator, seed and measured tolerances in `docs/parity.md` (P17–P19).
- ACOM matcher (`DiffractoOrientation`): `ACOMTemplateLibrary` (template library of a simplified polar-correlation
  route: fundamental-zone beam directions of any Laue class, polar images with radial kernel, azimuthal blur, per-ring mean
  subtraction and unit norm, per-ring azimuthal FFT) and `ACOMMatcher` (best template, in-plane angle, score, runner-up
  reliability and the mirror pass, result as `OrientationResult`), with `ACOMTemplateSettings`, `ACOMReflection`, `ACOMPeak`,
  `ACOMError`. `ACOMExcitationModel` chooses the excitation error: `.flat`, `.appCurvature` (the sign used by the applications it was ported from) or `.py4DSTEM`
  (py4DSTEM's `excitation_errors`). This is not py4DSTEM's SO(3) correlogram; docs/parity.md says what is compared. Pinned (P25)
  to a NumPy transcription of the original application source (m-3m, 6/mmm, 2/m) and, for the spots and planted orientations, to py4DSTEM
  f050d207 run (spots 5e-15 relative). Measured: with `.py4DSTEM` the route is within 4 degrees of the truth on 17 of 18 planted
  patterns; one 2/m pattern returns a different beam direction (127 degrees).
- Dependency: ImagoKit 0.2.0 (exact), for `FFT1D` (ImagoFFT), used by DiffractoOrientation only.

### Changed: conventions
- py4DSTEM's direction-family reduction is not ported (returns families, not a rotation). Neither the minimum-angle
  rotation nor the native direction fold substitutes for Python's family array. See `docs/orientation-symmetry.md`.
- Additive API; no orientation-map container added.

## [0.3.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.3.0...0.3.1) (2026-10-15)

### Fixed
- Symmetry detection: a CIF whose operation loop lists rotations that are not symmetries of the cell's lattice (the 48 signed
  permutations of x, y, z written for a 60° rhombohedral primitive cell of MgO) gave `-1` or `-3m` instead of `m-3m`. Such a
  rotation was tested only against the atoms, passed as an operation, and the closure of the set then dropped the others. A
  file's rotation now joins the candidates only if it preserves the cell's metric (to a relative 1e-3); the lattice bounds the
  class and the atoms decide it. Reflections are unchanged on every pinned structure; `SymmetryDetection.Result.candidates` no longer lists such a rotation.
- Not a change: hcp written in a cell with γ = 60° is read as 6/mmm (it is hcp); 0.1.0's 2/m was the metric not being recognised.

## [0.3.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.1.1...0.3.0) (2026-10-15)

One release for two steps (there is no separate 0.2.0 tag): the generality pass, where every policy is a parameter with the
previous value as its documented default, the platform floor is lowered and the docs stand alone (the default path is bit
identical to 0.1.1 on 31,725 outputs); and vector-matched phase mapping with the value types of an orientation result in
`DiffractoOrientation`.

### Added: phase mapping and orientation results (`DiffractoOrientation`)
- `PhaseReferenceLibrary` (`build(phases:settings:)`, `Failure`, `lowIndexZoneAxes` (49 directions), `inPlaneSteps`,
  `projectedVectors`, `rotate`, `reflections(of:kMaxInvAngstrom:)`, `unsupportedElements(of:)`), `PhaseDefinition`,
  `ReferenceVector`, `PhaseOrientationReference` (`chanceMatchFraction`), `LatticeVector`, `OrientationRelationship`,
  `PhaseReferenceSettings` (7 settings).
- `PhaseVectorMatcher` (`map`, `classify`, `classifyKnownVariants`, `fitMatrixOrientation`, `fitZoneAxis`, `claims`,
  `experimentalVectors`, `nearest`, `score`, `containsFriedelPair`, `ZoneAxisFit`), `PhaseVectorSettings` (17 settings,
  `ClassificationRule`), `PhaseVectorResolution`, `PhaseVerdict`, `PhaseVectorResult`, `PhaseMap`, `PhaseDiskClaim`,
  `PeakCoordinates` (detector pixels with the origin subtracted in `Float`, or calibrated Å⁻¹).
- `EulerAngles` (Bunge z-x-z as SciPy, from and to py4DSTEM's orientation matrix), `ZoneAxisFrame` (`detectorBasis(zoneAxis:)`,
  `matrix(detectorBasis:inPlaneAngle:)`), `OrientationResult`.
- Every setting is a parameter with a documented default (the values tuned on measured SPED scans and on Thronsen et al.'s dataset); scans
  are `[[SIMD2<Double>]]`; progress and cancellation are closures; `map(maximumWorkers:)`.
- Regression tests: py4DSTEM f050d207 (`generate_diffraction_pattern` at λ → 0: hkl sets, |q| within 1.1e-15, the in-plane
  frame rotation per zone axis, intensities within py4DSTEM's complex64 precision), SciPy 1.18.1 Euler angles on 1000 rotations
  and the gimbal cases, NumPy closed forms, and the original Swift implementation bit for bit (about 1.68 million values).

### Added: the generality pass
- Policy types, each `Sendable, Equatable` with a defaulted memberwise `init` and `static let default`:
  `ReflectionList.Policy` (k_max cap 4 Å⁻¹, reflection and enumeration caps 1e7 and 1e8, the ring rule 1e-9, absence 1e-9),
  `CrystalStructure.ValidationPolicy` (close contact 0.5 Å, split-site occupancy 0.02), `SymmetryDetection.Policy`,
  `SymmetryOperation(xyz:maximumMagnitude:)` (1000), `CIFImport.Policy`, `EllipseCalibration.Policy` (18 fields plus
  `evidence`), `RingEvidence.Policy` (8), `RingCalibration.Policy`, `RingIndexing` `minimumMargin:` (ln 19). The |F| cut
  (`cut:`, 1e-4 Å⁻²) is documented as a policy. Where each is passed: the doc comment of each type.
- `kinematicReflections(..., retainingAll: Bool = true)`: with `false` the list from before the |F| cut is never held (`all` is
  empty; `kept` and `families` identical). A 30 Å cell at k_max 2.5 (1,767,026 reflections, 441,710 kept): 820 MB peak and
  2.3 s by default, 279 MB and 2.5 s with `false`.
- `CrystalStructure.symmetryRefusal`, `SymmetryDetection.Result.refusal`, `SymmetryDetection.Tolerance.refusal(for:)` and
  `isValid(for:)`, `ConventionalCell.reductionConverged`.
- A standalone README with the first ten minutes, `Examples/diffracto-example`, a DocC catalogue per module, CI.

### Changed
- The platform floor is macOS 15 and iOS 18 (was macOS 27); numbers unchanged there.
- Application names were removed from sources, test names and comments; test names changed accordingly.
- `ReflectionListError.cellTooLargeOrInvalid`'s text names the estimated count, the default limit and the policy field.

### Fixed
- Traps: `EllipseCalibration.Policy(angularBinCount:)` with a huge count; a symmetry position tolerance that is negative,
  denormal or tiny (now refused: the window must be 1e-9 up to 0.5 of a cell axis); a CIF with an absurd cell (overflow in the
  conventional-cell route: refused by validation or flagged `reductionConverged == false`); `IntegerMatrix.determinant` wraps.
- A position tolerance of 0 or NaN returned a structure without the identity operation; it is refused, and the identity is
  always present.
- A cell sheared by hundreds of units was silently left unreduced (found in review); a non-converged reduction is flagged.
- NaN, negative or infinite metric tolerances and Niggli epsilons are read as documented (0, or unreduced and unconverged).
- `RingIndexing.reach` answers NaN where `index` refuses the margin.
- Against the original phase-mapping implementation:
  - A rotation about the beam whose R22 rounds to 1 − 2⁻⁵³ (with R20 = R21 = 0) was lost by the Euler decomposition (both
    angles 0); it is folded into φ1.
  - An exact score tie between two phases was broken by the process's hash seed; it goes to the lower phase index.
  - An in-plane step of 1e-300 degrees trapped in `Int(_:)` and 1e-9 degrees asked for 3.6e11 rotations: `build` throws
    `libraryTooLarge` before allocating, `fitZoneAxis` throws it past `PhaseReferenceLibrary.maximumInPlaneStepCount` (360 000),
    and `inPlaneSteps` holds a finer step at that count. Steps within the cap give the same rotations as before.
  - `PhaseMap(width:height:...)` trapped on a width × height that overflows (it now holds no results); `map` returns nil for a
    hand-built library whose entries name a missing phase (`PhaseReferenceLibrary.isConsistent`); `classify` and
    `classifyKnownVariants` give no verdict for candidate indices outside the library.
  - A cancelled `PhaseReferenceLibrary.build` returned a library silently lacking phases; it now throws `CancellationError`.

### Migration
**Policies.** Nothing is required: every new parameter defaults to the previous value. Notes for a caller who sets policies:
`EllipseCalibration.Policy(angularBinCount:)` derives the degeneracy and sparse bounds, while setting `angularBinCount` on
`.default` keeps 30 and 12; through `RingCalibration.fitRing` the calibration policy's evidence replaces the ellipse policy's,
and loosening coverage needs both `RingCalibration.Policy.minimumOccupiedAngularBins` and the ellipse policy's
`degeneracyBoundBins`; removing the `ReflectionList.Policy` caps removes the memory and time protection (a k_max of 100 reached
10 GB). Error texts quote the default bounds. A kinematic pattern cannot tell +c from −c on a polar structure: no consumer may
claim a polarity from a kinematic match.

**Phase mapping.** An application that carried its own vector matching can delete it when it adopts the kit's. For code moving from such an implementation: `Crystal` becomes `CrystalStructure` (`PhaseDefinition.crystal`); a structure the
kit refuses throws `PhaseReferenceLibrary.Failure.structureRefused`; `BraggVectors` becomes `scan:scanWidth:scanHeight:` with
`PeakCoordinates` (pass each peak's `Float` x, y as `SIMD2<Double>`; the pixel form reproduces the old arithmetic bit for bit);
the cancellation token becomes `progress:` / `isCancelled:` closures; `ACOMOrientation` is `ZoneAxisFrame`; `fitZoneAxis`
throws; a scan whose position count is not width × height gives nil (or `[]`) from every entry point, and an out-of-range
`matrixEntryIndex` makes `map` return nil; a cancelled `build` throws `CancellationError`. The decision rule of `.knownVariants` and its
two constants follow Thronsen et al., Ultramicroscopy 255 (2024) 113861 (CC BY 4.0; NOTICE). No other number moves.

## [0.1.1](https://github.com/mac4DSTEM/DiffractoKit/compare/0.1.0...0.1.1) (2026-10-15)

Niggli reduction, the conventional cell in both settings, the Cartesian symmetry tolerance, detection on a cell list;
the CI type-check fixes.

## [0.1.0](https://github.com/mac4DSTEM/DiffractoKit/compare/0.0.3...0.1.0) (2026-10-15)

Cells of the seven systems, symmetry from the atoms, CIF import, reflections, absences, orbits and rings;
electron scattering factors and structure factors; the wavelength, ring and ellipse calibration, camera length, indexing and
zone axes; error texts; progress and cancellation of the fits.

## [0.0.3](https://github.com/mac4DSTEM/DiffractoKit/releases/tag/0.0.3) (2026-10-15)

Pre-releases (0.0.1 to 0.0.3): the first cells, reflections, scattering factors and ring fits, before the API settled. See the git history.
