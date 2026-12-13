# The STRU file

- [Examples](#examples)
  - [no latname](#no-latname)
  - [latname fcc](#latname-fcc)
- [Structure of the file](#structure-of-the-file)
  - [ATOMIC_SPECIES](#atomic_species)
  - [NUMERICAL_ORBITAL](#numerical_orbital)
  - [LATTICE_CONSTANT](#lattice_constant)
  - [LATTICE_VECTORS](#lattice_vectors)
  - [LATTICE_PARAMETERS](#lattice_parameters)
  - [ATOMIC_POSITIONS](#atomic_positions)
  - [More Key Words](#more-key-words)

## Examples

The `STRU` file contains the information about the lattice geometry, the name(s) and/or location(s) of the pseudopotential and numerical orbital files, as well as the structural information about the system.
We supply two ways of specifying the lattice geometry. Below are two examples of the `STRU` file for the same system:

### No latname

For this example, no need to supply any input to the variable `latname` in the INPUT file. (See [input parameters](input-main.md#latname).)

```
ATOMIC_SPECIES
Si 28.00 Si_ONCV_PBE-1.0.upf upf201 // label; mass; pseudo_file; pseudo_type

NUMERICAL_ORBITAL
Si_gga_8au_60Ry_2s2p1d.orb //numerical_orbital_file

LATTICE_CONSTANT
10.2 // lattice scaling factor (Bohr)

LATTICE_VECTORS
0.5 0.5 0.0 // latvec1
0.5 0.0 0.5 // latvec2
0.0 0.5 0.5 // latvec3

ATOMIC_POSITIONS
Direct //Cartesian or Direct coordinate.
Si // Element type
0.0 // magnetism(Be careful: value 1.0 refers to 1.0 bohr mag, but not fully spin up !!!)
2 // number of atoms
0.00 0.00 0.00 0 0 0
0.25 0.25 0.25 1 1 1
```

### latname fcc

We see that this example is a silicon fcc lattice. Apart from setting the lattice vectors manually, we also provide another solution where only the Bravais lattice type is required, and the lattice vectors will be generated automatically. For this example, we need to set `latname="fcc"` in the INPUT file. (See [input parameters](input-main.md#latname).)
And the `STRU` file becomes:

```
ATOMIC_SPECIES
Si 28.00 Si_ONCV_PBE-1.0.upf // label; mass; pseudo_file

NUMERICAL_ORBITAL
Si_gga_8au_60Ry_2s2p1d.orb //numerical_orbital_file

LATTICE_CONSTANT
10.2 // lattice scaling factor (Bohr)

ATOMIC_POSITIONS
Direct //Cartesian or Direct coordinate.
Si // Element type
0.0 // magnetism
2 // number of atoms
0.00 0.00 0.00 0 0 0//the position of atoms and other parameter specify by key word
0.25 0.25 0.25 1 1 1
```

The LATTICE_VECTORS section is removed.

## Structure of the file

The `STRU` file contains several sections, and each section must start with a keyword like
`ATOMIC_SPECIES`, `NUMERICAL_ORBITAL`, or `LATTICE_CONSTANT`, etc. to signify what type of
information that comes below.

### ATOMIC_SPECIES

  This section provides information about the type of chemical elements contained the unit cell. Each line defines one type of element. The user should specify the name, the mass, and the pseudopotential file used for each element. The mass of the elment is only used in molecular dynamics simulations. For electronic-structure calculations, the actual mass value isn’t important.
  In the above example, we see information is provided for the element `Si`:

  ```
  Si 28.00 Si_ONCV_PBE-1.0.upf upf201 // label; mass; pseudo_file; pseudo_type
  ```
  Here `Si_ONCV_PBE-1.0.upf` is the pseudopotential file. When the path is not specified, the file is assumed to be located in work directory. Otherwise, please explicitly specify the location of the pseudopotential files.

  After the pseudopotential file, `upf201` is the type of pseudopotential. There are five options: `upf`(.UPF format), `upf201`(the new .UPF format), `vwr`(.vwr format), `blps`(bulk-derived local pseudopotential), and `auto`(automatically identified). If no pseudopotential type is assigned, the default value is `auto`, and the pseudopotential type will be automatically identified.

  When [esolver_type](./input-main.md#esolver_type) is set to `lj` or `dp`, the keyword `pseudo_file` and `pseudo_type` is needless.

  Different types of pseudopotentials can be used for different elements, but note that the XC functionals assigned by all pseudopotentials should be the same one. If not, the choice of XC functional must be set explicitly using the [dft_functional](./input-main.md#dft_functional) keyword.

  Common sources of the pseudopotential files include:

  1. [Quantum ESPRESSO](http://www.quantum-espresso.org/pseudopotentials/).
  2. [SG15-ONCV](http://quantum-simulation.org/potentials/sg15_oncv/upf/).
  3. [DOJO](http://www.pseudo-dojo.org/).
  4. [BLPS](https://github.com/PrincetonUniversity/BLPSLibrary).
  5. For additional pseudopotential options and to view the basic benchmark test results of these pseudopotentials in ABACUS, please refer to the [Benchmarks website](https://kirk0830.github.io/ABACUS-Pseudopot-Nao-Square/pseudopotential/pseudopotential.html)

### NUMERICAL_ORBITAL

  Numerical atomic orbitals are only needed for `LCAO` calculations. Thus this section will be neglected in calcultions with plane wave basis. In the above example, numerical atomic orbitals is specified for the element `Si`:

  ```
  Si_gga_8au_60Ry_2s2p1d.orb //numerical_orbital_file
  ```
  ‘Si_gga_8au_60Ry_2s2p1d.orb’ is name of the numerical orbital file. Again here the path is not specified, which means that this file is located in the work directory.

  Numerical atomic orbitals may be downloaded from the [official website](http://abacus.ustc.edu.cn/pseudo/list.htm).
  Recommendation for Pseudopotential and Orbital Sets
For general usage requirements, the APNSv1.0 pseudopotential and orbital set is recommended. You can access it via [AIS square website](https://www.aissquare.com/datasets/detail?pageType=datasets&name=ABACUS-APNS-PPORBs-v1%253Apre-release&id=326)

### LATTICE_CONSTANT

  The lattice constant of the system in unit of Bohr. In output structure files (e.g., `STRU`, `STRU1`, `STRU2`), a trailing comment `# in Bohr` is appended to the value line.
### LATTICE_VECTORS

  The lattice vectors of the unit cell. It is a 3by3 matrix written in 3 lines. Please note that *the lattice vectors given here are scaled by the lattice constant*. This section must be removed if the type Bravais lattice is specified using the input parameter `latname`. (See [input parameters](input-main.md#latname).) In output structure files, a trailing comment `# in units of lat0` is appended to the section header.
### LATTICE_PARAMETERS

  This section is only relevant when `latname` (see [input parameters](input-main.md#latname)) is used to specify the Bravais lattice type. The example above is a fcc lattice, where no additional information except the lattice constant is required to determine the geometry of the lattice.

  However, for other types of Bravais lattice, other parameters might be necessary. In that case, the section `LATTICE_PARAMETERS` must be present. It contains **one single line** with some parameters (separated by blank space if multiple parameters are needed), where the number of parameters required depends on specific type of lattice.

  The three lattice vectors v1, v2, v3 (in units of lattice constant) are generated in the following way:

  - latname = "sc": the LATTICE_PARAMETERS section is not required:

    ```
        v1 = (1, 0, 0)
        v2 = (0, 1, 0)
        v3 = (0, 0, 1)
    ```
  - latname = "fcc": the LATTICE_PARAMETERS section is not required:

    ```
        v1 = (-0.5, 0, 0.5)
        v2 = (0, 0.5, 0.5)
        v3 = (-0.5, 0.5, 0)
    ```
  - latname = "bcc" : the LATTICE_PARAMETERS section is not required:

    ```
        v1 = (0.5, 0.5, 0.5)
        v2 = (-0.5, 0.5, 0.5)
        v3 = (-0.5, -0.5, 0.5)
    ```
  - latname = "hexagonal" : One single parameter is required in the LATTICE_PARAMETERS section, being the ratio between axis length c/a. Denote it by x then:

    ```
        v1 = (1.0, 0, 0)
        v2 = (-0.5, sqrt(3)/2, 0)
        v3 = (0, 0, x)
    ```
  - latname = "trigonal" : One single parameter is required in the LATTICE_PARAMETERS section, which specifies cos&gamma; with &gamma; being the angle between any pair of crystallographic vectors. Denote it by x then:

    ```
        v1 = (tx, -ty, tz)
        v2 = (0, 2ty, tz)
        v3 = (-tx, -ty, tz)
    ```
    where tx=sqrt((1-x)/2), ty=sqrt((1-x)/6), and tz=sqrt((1+2x)/3).
  - latname = "st" (simple tetragonal) : One single parameter is required in the LATTICE_PARAMETERS section, which gives ratio between axis length c/a. Denote it by x then:

    ```
        v1 = (1, 0, 0)
        v2 = (0, 1, 0)
        v3 = (0, 0, x)
    ```
  - latname = "bct" (body-centered tetragonal) : One single parameter is required in the LATTICE_PARAMETERS section, which gives ratio between axis length c/a. Denote it by x then:

    ```
        v1 = (0.5, -0.5, x)
        v2 = (0.5, 0.5, x)
        v3 = (-0.5, -0.5, x)
    ```
  - latname = "so" (simple orthorhombic) : Two parameters are required in the LATTICE_PARAMETERS section, which gives ratios between axis length b/a and c/a. Denote them by x, y then:

    ```
        v1 = (1, 0, 0)
        v2 = (0, x, 0)
        v3 = (0, 0, y)
    ```
  - latname = "baco" (base-centered orthorhombic) : Two parameters are required in the LATTICE_PARAMETERS section, which gives ratios between axis length b/a and c/a. Denote them by x, y then:

    ```
        v1 = (0.5, x/2, 0)
        v2 = (-0.5, x/2, 0)
        v3 = (0, 0, y)
    ```
  - latname = "fco" (face-centered orthorhombic) : Two parameters are required in the LATTICE_PARAMETERS section, which gives ratios between axis length b/a and c/a. Denote them by x, y then:

    ```
        v1 = (0.5, 0, y/2)
        v2 = (0.5, x/2, 0)
        v3 = (0, x/2, y/2)
    ```
  - latname = "bco" (body-centered orthorhombic) : Two parameters are required in the LATTICE_PARAMETERS section, which gives ratios between lattice vector length b/a and c/a. Denote them by x, y then:

    ```
        v1 = (0.5, x/2, y/2)
        v2 = (-0.5, x/2, y/2)
        v3 = (-0.5, -x/2, y/2)
    ```
  - latname = "sm" (simple monoclinic) : Three parameters are required in the LATTICE_PARAMETERS section, which are the ratios of lattice vector length b/a, c/a as well as the cosine of angle between axis a and b. Denote them by x, y, z then:

    ```
        v1 = (1, 0, 0)
        v2 = (x*z, x*sqrt(1-z^2, 0)
        v3 = (0, 0, y)
    ```
  - latname = "bacm" (base-centered monoclinic) : Three parameters are required in the LATTICE_PARAMETERS section, which are the ratios of lattice vector length b/a, c/a as well as the cosine of angle between axis a and b. Denote them by x, y, z then:

    ```
        v1 = (0.5, 0, -y/2)
        v2 = (x*z, x*sqrt(1-z^2), 0)
        v3 = (0.5, 0, y/2)
    ```
  - latname = "triclinic" : Five parameters are required in the LATTICE_PARAMETERS section, namely the ratios b/a, c/a; the cosines of angle ab, ac, bc. Denote them by x,y,m,n,l, then:

    ```
        v1 = (1, 0, 0)
        v2 = (x*m, x*sqrt(1-m^2), 0)
        v3 = (y*n, y*(l-n*m/sqrt(1-m^2)), y*fac)
    ```
    where $fac=\frac{\sqrt{1+2*m*n*l-m^2 -n^2 -l^2 }}{\sqrt{1-m^2}}$
### ATOMIC_POSITIONS

  This section specifies the positions and other information of individual atoms.

  The first line signifies method that atom positions are given, the following options are supported:

  - `Direct` : coordinates of atom positions below would in fraction coordinates.
  - `Cartesian` : Cartesian coordinates in unit of 'LATTICE_CONSTANT'.
  - `Cartesian_au` : Cartesian coordinates in unit of Bohr, same as setting of `Cartesian` with `LATTICE_CONSTANT` = 1.0 .
  - `Cartesian_angstrom` : Cartesian coordinates in unit of Angstrom, same as setting of `Cartesian` with `LATTICE_CONSTANT` = 1.889726125457828 .
  - `Cartesian_angstrom_center_xy` : Cartesian coordinates in unit of Angstrom, relative to the point whose x and y components are those of `(a1 + a2 + a3) / 2` and whose z component is 0.
  - `Cartesian_angstrom_center_xz` : Cartesian coordinates in unit of Angstrom, relative to the point whose x and z components are those of `(a1 + a2 + a3) / 2` and whose y component is 0.
  - `Cartesian_angstrom_center_yz` : Cartesian coordinates in unit of Angstrom, relative to the point whose y and z components are those of `(a1 + a2 + a3) / 2` and whose x component is 0.
  - `Cartesian_angstrom_center_xyz` : Cartesian coordinates in unit of Angstrom, relative to the point `(a1 + a2 + a3) / 2`, i.e. Direct coordinate (0.5, 0.5, 0.5).

  Here `a1`, `a2` and `a3` are the three lattice vectors. When `a1`, `a2` and `a3` lie along x, y and z respectively, the reference points of the `_xy`, `_xz` and `_yz` types are the Direct coordinates (0.5, 0.5, 0.0), (0.5, 0.0, 0.5) and (0.0, 0.5, 0.5). In other cells they can differ. For example, with `LATTICE_CONSTANT` 2.0 and `LATTICE_VECTORS` `8 0 0`, `2 6 0`, `1 1 10`, `(a1 + a2 + a3) / 2` is (5.5, 3.5, 5.0) in unit of `LATTICE_CONSTANT`. An atom written as `0.0 0.0 1.0` under `Cartesian_angstrom_center_xy` is placed at (5.5, 3.5, 0.945) in unit of `LATTICE_CONSTANT`, while the Direct coordinate (0.5, 0.5, 0.0) is at (5.0, 3.0, 0.0).

  The following three lines tells the elemental type (`Fe`), the initial magnetic moment (`1.0`), and the number of atoms for this particular element (`2`) repsectively. Notice this  magnetic moment will be a default value for every atom of this type but will be overrided if one define it for each atom by keyword(see below).

  The last two lines in this example are the coordinates of atomic positions. There are three numbers in each line, which specifies the atomic positions, following by other parameters marked by keywords.

### More Key Words

  Several other parameters could be defined after the atom position using key words :

  - `m` or NO key word: three numbers, which take value in 0 or 1, control how the atom move in geometry relaxation calculations. In example below, the numbers `0 0 0` following the coordinates of the first atom means this atom are *not allowed* to move in all three directions, and the numbers `1 1 1` following the coordinates of the second atom means this atom *can* move in all three directions.
  - `v` or `vel` or `velocity`: set the three components of atomic velocity in atomic units (1 a.u. is about 21.877 Angstrom/fs). MD structure and restart output include this field so the velocities can be read back (e.g., `v 1.0 1.0 1.0`).
  - `mag` or `magmom` : set the start magnetization for each atom. In colinear case only one number should be given. In non-colinear case one have two choice:either set one number for the norm of magnetization here and specify two polar angle later(e. g. see below), or set three number for the xyz commponent of magnetization here (e. g. `mag 0.0 0.0 1.0`). Note that if this parameter is set, the initial magnetic moment setting in the second line will be overrided.
    - `angle1`: in non-colinear case, specify the angle between z-axis and real spin, in angle measure instead of radian measure
    - `angle2`: in non-colinear case, specify angle between x-axis and real spin in projection in xy-plane , in angle measure instead of radian measure

      e.g.:

      ```
      Fe
      1.0
      2
      0.0 0.0 0.0 m 0 0 0 mag 1.0 angle1 90 angle2 0
      0.5 0.5 0.5 m 1 1 1 mag 1.0 angle1 90 angle2 180
      ```

    - Default: If users do not specalize a finite magnetic moment for all atoms in a magnetic calculations (`nspin==2 || nspin == 4`), e.g.:
      ```
      Fe
      0.0
      2
      0.0 0.0 0.0 m 0 0 0
      0.5 0.5 0.5 m 1 1 1

      O
      0.0
      2
      0.0 0.0 0.0 m 0 0 0
      0.5 0.5 0.5 m 1 1 1
      ```
      For `nspin==2`, the atomic magnetic moment is autoset to `1.0`:
      ```
      Fe
      1.0
      2
      0.0 0.0 0.0 m 0 0 0
      0.5 0.5 0.5 m 1 1 1

      Fe
      1.0
      2
      0.0 0.0 0.0 m 0 0 0
      0.5 0.5 0.5 m 1 1 1
      ```
      This autoset is skipped as soon as `STRU` specifies a finite moment for
      any single atom, and also when [`symmetry`](input-main.md#symmetry) is
      `1`, because an all-zero moment is a legitimate nonmagnetic choice under
      the full point group.

      For `nspin==4`, **no** moment is autoset: the calculation starts from a
      zero magnetic moment and a warning is printed. Zero magnetization is a
      stationary point, so such a run stays nonmagnetic. Set `mag` explicitly
      on the magnetic atoms if a magnetic ground state is expected, e.g.:
      ```
      Fe
      0.0
      2
      0.0 0.0 0.0 m 0 0 0 mag 0.0 0.0 2.0
      0.5 0.5 0.5 m 1 1 1 mag 0.0 0.0 2.0

      O
      0.0
      2
      0.0 0.0 0.0 m 0 0 0
      0.5 0.5 0.5 m 1 1 1
      ```
      With [`noncolin`](input-main.md#noncolin) `0`, only the z component of
      `mag` is used; the x/y components are discarded and the number of
      affected atoms is reported per atom type. A moment given purely along
      x/y therefore also leaves a zero starting moment.

  - `lambda`: Lagrange multiplier vector for spin constraint method. Can specify one value (z-component) or three values for x, y, z components (e.g., `lambda 0.5` or `lambda 0.1 0.2 0.3`). Values are in eV and will be converted to Rydberg internally. Used with spin-constrained DFT (enable with `sc_mag_switch` in INPUT file).

  - `sc`: set the spin constraint target magnetization for each atom. Can specify one value (z-component) or three values for x, y, z components (e.g., `sc 1.0` or `sc 0.5 0.5 1.0`). Used with spin-constrained DFT (enable with `sc_mag_switch` in INPUT file).

  - `f` or `force` or `forces`: three numbers giving the per-atom force (fx, fy, fz) in **eV/Angstrom**. This field is *output-only*: it is written into evaluated structure files when [`out_stru`](input-main.md#out_stru) is enabled; MD ordinary frames include it, but `STRU_restart` omits it. When such a file is read back as an input STRU, the `f` values are consumed but ignored -- they are informational only and do not affect the calculation.

### Important Notes for ATOMIC_POSITIONS

1. **Coordinate System Selection**: Choose the appropriate coordinate system based on your needs:
   - Use `Direct` for fractional coordinates (most common for periodic systems)
   - Use `Cartesian_angstrom` when working with molecular structures or experimental data
   - Use centered coordinate systems (`Cartesian_angstrom_center_xy/xz/yz/xyz`) for surface or slab calculations where you want to center the structure

2. **Magnetization Settings**:
   - For collinear calculations (`nspin=2`), only specify one magnetization value per atom
   - For non-collinear calculations (`nspin=4`), you can specify:
     - Three components directly: `mag 1.0 0.0 0.0` (mx, my, mz)
     - Magnitude with angles: `mag 1.0 angle1 90 angle2 0` (magnitude, polar angle, azimuthal angle)
   - If no magnetization is specified for any atom, ABACUS will automatically set default values (1.0 for nspin=2, or (1,1,1) for nspin=4)

3. **Movement Constraints**:
   - Use `m 1 1 1` to allow the atom to move freely in all directions during relaxation
   - Use `m 0 0 0` to fix the atom completely
   - Use `m 1 0 1` to allow movement only in x and z directions (useful for constraining surface atoms)

4. **Keyword Order**: The optional keywords (m, v, mag, angle1, angle2, lambda, sc) can appear in any order after the atomic coordinates, but each keyword should only appear once per atom.

5. **Common Mistakes to Avoid**:
   - Don't mix Direct and Cartesian coordinates in the same STRU file
   - Ensure the number of atoms specified matches the actual number of coordinate lines provided
   - When using vector magnetization (`mag x y z`), don't also specify angles for the same atom
   - Remember that angles are in degrees, not radians

### Header of structure files written by ABACUS

When [`out_stru`](input-main.md#out_stru) writes STRU{istep}, STRU_NOW or STRU_FINAL, the file begins with a fixed **7-line** comment header so that downstream parsers can skip a constant-size block:

```
# ABACUS version: <version>
# Written at <YYYY-MM-DD HH:MM:SS>
# RELAX STEP <istep>[ (FINAL)], Energy: <etot in eV> eV
# Stress (kbar): sxx sxy sxz
# Stress (kbar): syx syy syz
# Stress (kbar): szx szy szz
# NOTE: <state description>
```

Rules:

- Line 3 carries the total energy in eV only when that energy was computed for the geometry written below. If the geometry was proposed by the optimizer but never evaluated (early relaxation exit), line 3 is written as `# RELAX STEP <istep>[ (FINAL)], Energy: N/A` so the energy label and the coordinates always describe the same frame.
- Lines 4-6 always carry the stress tensor in **kbar**, one row per line. If stress was not computed ([`cal_stress`](input-main.md#cal_stress) = 0) or the geometry was proposed by the optimizer but not yet evaluated (early relaxation exit), all three rows are written as `# Stress (kbar): N/A N/A N/A` with no extra inline comment, so every stress line has the same token shape.
- Line 7 is a single `# NOTE:` line describing the state:
  - `# NOTE: stress and forces computed for this geometry` (normal case)
  - `# NOTE: stress not computed (cal_stress=0)`
  - `# NOTE: forces not computed (cal_force=0); per-atom f fields omitted intentionally`
  - `# NOTE: stress not computed (cal_stress=0); forces not computed (cal_force=0); per-atom f fields omitted intentionally`
  - `# NOTE: geometry proposed by optimizer but not evaluated; energy N/A; stress N/A; forces omitted`
- Per-atom `f fx fy fz` fields (forces in eV/Angstrom) are appended to the atom lines only when [`cal_force`](input-main.md#cal_force) is true **and** the geometry was evaluated. They are omitted on early relaxation exit so the geometry and the property data always come from the same configuration.
- The coordinate format line of the ATOMIC_POSITIONS section is always `Cartesian_angstrom`, independent of force availability; `has_force` only controls the per-atom `f` fields. `Direct` and the other coordinate keywords remain fully supported as **input** formats.
