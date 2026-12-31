# fanm – fast Anisotropic Network Model

`fanm` builds an Anisotropic Network Model (ANM) of a protein from a structure
file and computes only its **slowest modes**: the large, collective motions
that are usually what matters. It uses an iterative eigensolver (the
[Spectra](https://spectralib.org/) library, built on
[Eigen](https://eigen.tuxfamily.org/)), so it is much faster than computing
every mode. For hemoglobin (574 nodes, a 1722 × 1722 Hessian) it takes about
1 second, against about 30 seconds for all modes.

There is a second version, **`anm`** ([github.com/drortobi/anm](https://github.com/drortobi/anm)),
that computes **all 3N modes**. Use it when you need the full spectrum, the
fastest modes, or an exact count of the zero modes.

| Program | Modes computed            | Library        | Best for                          |
|---------|---------------------------|----------------|-----------------------------------|
| `anm`   | all 3N                    | TNT/JAMA       | full spectrum, small/medium N     |
| `fanm`  | the `n` slowest (`-s n`)  | Spectra/Eigen  | slow modes only, large N          |

Both give the same slow modes for the same input.

## Nodes

Each amino acid becomes one node, its C-alpha atom (`CA`), including modified
amino acids such as selenomethionine (see [Modified amino acids](#modified-amino-acids)).
Hetero atoms (ligands, cofactors, metal ions) can be added as extra nodes with
`-a`. Two nodes are connected by a spring if they are closer than the cutoff
`Rcut`.

## Files

| Path        | Contents                                                    |
|-------------|-------------------------------------------------------------|
| `fanm.cpp`  | the program                                                 |
| `Spectra/`  | Spectra eigensolver headers (see [Third-party code](#third-party-code)) |
| `Eigen/`    | Eigen linear-algebra headers (see [Third-party code](#third-party-code)) |
| `1BBB.pdb1` | example input: hemoglobin, biological assembly              |
| `nodes.txt` | example hetero-atom list for `-a` (four heme atoms)         |
| `README.md` | this file                                                   |
| `LICENSE`   | MIT License                                                 |

No other libraries are needed. Spectra and Eigen are header-only and come with
the code.

## Compiling

The program needs a C++17 compiler. Run the command from the folder that
contains `fanm.cpp`; `-I .` lets the Spectra headers find Eigen.

**Linux / macOS / WSL** (g++ or clang++):

```
g++ -std=c++17 -O2 -I . fanm.cpp -o fanm
```

**Windows, Visual Studio** (run in *Developer Command Prompt for VS*):

```
cl /std:c++17 /O2 /EHsc /I. fanm.cpp /Fe:fanm.exe
```

In a Visual Studio project, add the folder that contains `fanm.cpp` to
*C/C++ → General → Additional Include Directories*.

**Windows, MinGW / MSYS2:**

```
g++ -std=c++17 -O2 -I . fanm.cpp -o fanm.exe
```

Warnings that come from the `Spectra/` and `Eigen/` files are harmless.

## Usage

```
fanm Rcut <structure file> [-s n] [-n] [-h] [-r] [-c chains] [-m] [-a <hetero atoms file>]
```

`Rcut` is the cutoff distance in Å (for example `15`).

### Input formats

The format is chosen from the file extension (upper or lower case):

| Extension                         | Format     |
|-----------------------------------|------------|
| `.pdb`, `.ent`, `.pdb1`, `.pdb2`… | PDB        |
| `.cif`, `.mmcif`                  | PDBx/mmCIF |

`.pdb1`, `.pdb2`, … are the PDB's biological-assembly files. Both formats give
the same result for the same entry. For mmCIF files the author chain names and
residue numbers are used (`auth_asym_id`, `auth_seq_id`, ...), so the labels
match those in the PDB file.

### Options

| Option      | Meaning |
|-------------|---------|
| `-s n`      | compute and write the `n` slowest non-zero modes (default 10) |
| `-n`        | write the list of nodes |
| `-h`        | write the full Hessian matrix |
| `-r`        | write the covariance matrix of the nodes, from the computed modes |
| `-c chains` | write eigenvector rows (and nodes) only for the amino acids of these chains: `-c AB` for chains A and B, or `-c A,B` (commas are needed for chain names longer than one character). The network is still built from the whole structure. |
| `-m`        | use all models in the file (default: first model only), see [Multiple models](#multiple-models) |
| `-a file`   | use hetero atoms as extra nodes, see [Hetero atoms](#hetero-atoms--a) |

### Examples

```
fanm 15 1BBB.pdb1 -n
fanm 15 1bbb.cif -s 20 -n -c AB
fanm 15 1BBB.pdb1 -n -r -a nodes.txt
```

## Output files

Files are written to the current folder. `<name>` is the input file name
without folder and extension; for example, `data/1BBB.pdb1` gives
`<name>` = `1BBB`.

| File                  | Option | Contents |
|-----------------------|--------|----------|
| `<name>_eigenval.txt` | always | One line per computed mode: index (from 1) and eigenvalue, slowest first. The first 6 lines are the rigid-body modes (eigenvalue 0), then the `n` slow modes. |
| `<name>_eigenvec.txt` | always | One line per coordinate (x, y, z of node 1, then node 2, …), one column per slow mode, slowest first. The zero modes are not written. |
| `<name>_nodes.txt`    | `-n`   | One line per node: residue label (`RES C NNNNI`: residue name, chain, number, insertion code) and x, y, z. |
| `<name>_hessian.txt`  | `-h`   | The 3N × 3N Hessian matrix. |
| `<name>_cv.txt`       | `-r`   | N × N covariance matrix, C<sub>ij</sub> = Σ<sub>k</sub> (v<sub>ik</sub> · v<sub>jk</sub>) / λ<sub>k</sub> over the computed slow modes, where v<sub>ik</sub> is node i's displacement in mode k. Scaled so that the mean absolute value is 0.5. |

## Zero modes

A single connected network has 6 zero-frequency modes: 3 rigid-body
translations and 3 rotations. Every part of the network that has no spring to
the rest (for example a chain or a hetero atom farther than `Rcut` from
everything else) moves as a separate rigid body and adds its own zero modes:
6, or 3 for a single node, or 5 for two nodes.

`fanm` finds the disconnected parts and builds their rigid-body motions
exactly, so the slow modes always start after all of them. (An iterative
solver can miss copies of a repeated eigenvalue, so these modes are removed
before solving rather than computed.) The program warns when the network is
not connected:

```
warning: the network (Rcut = 15) has 2 disconnected parts:
  part 1: 141 node(s), first node VAL A   1
  part 2: 146 node(s), first node MET B   1
  each part moves as a separate rigid body; consider a larger Rcut
warning: 12 zero-frequency modes found (6 expected for one connected network, 12 from the rigid-body motions of its parts)
```

Nodes held by fewer than 3 springs give further, floppy zero modes, which
happens when `Rcut` is too small. `fanm` asks the solver for more modes until
it has `n` non-zero ones, lists the weakly held nodes, and reports a lower
bound on the number of zero modes (`at least …`). Use a larger `Rcut`; `anm`
counts them exactly.

## Modified amino acids

Modified amino acids in the chain, for example selenomethionine (`MSE`) or
phosphoserine (`SEP`), are stored as `HETATM` records. Their C-alpha is used as
a node like any other amino acid, and the program says how many it found:

```
note: 2 modified amino acid(s) (HETATM) used as C-alpha nodes
```

A `HETATM` C-alpha is taken only if its residue belongs to the polymer chain,
so ligands and ions are not picked up by mistake:

- **PDB:** the residue name must be listed for that chain in the `SEQRES` (or
  `MODRES`) records. The atom name must be ` CA ` (column 14), which is a
  C-alpha; calcium is written `CA  ` (column 13) and is never taken.
- **mmCIF:** the row must have a `label_seq_id` (ligands, ions and water have
  `.`).

Files without `SEQRES` (for example models or MD frames) fall back to the
element column: a `HETATM` atom named ` CA ` whose element is carbon (or
blank) is taken. In such files a ligand with a carbon atom named `CA` would
also be taken; check the `-n` node list if in doubt.

## Hetero atoms (-a)

The file given with `-a` lists the hetero atoms to add as nodes, one per line:
atom name, then residue name, separated by spaces. For example (`nodes.txt`):

```
CHA HEM
CHB HEM
CHC HEM
CHD HEM
```

With `-a`, every `HETATM` atom whose atom name and residue name appear in the
file is added to the `CA` atoms. Metal ions and other atoms with two-letter
element names work too, in both formats (for example `FE HEM`, `ZN ZN`).
Write the names as they appear in the file, without the padding blanks.

## Multiple models

Some files hold several models, for example NMR ensembles. By default only the
**first model** is used. When a file has more than one model, the program says
so:

```
note: 1d3z.pdb has 10 models; only the first was used (use -m to use all models)
```

With `-m`, all models are read and put into one network. In biological-assembly
files (`.pdb1`, …) the copies of the molecule are sometimes stored as separate
models; use `-m` to build the network of the whole assembly.

Models are recognized from `MODEL`/`ENDMDL` records in PDB files and from
`pdbx_PDB_model_num` in mmCIF files.

## Notes and limitations

- **Only proteins:** nucleotides are not used as nodes.
- **Alternate locations:** only the first `CA` of a residue is used.
- **Compressed files** (`.gz`) are not read. Uncompress them first.
- **Repeated slow modes:** if two slow modes have exactly the same frequency
  (for example identical copies of a molecule built by symmetry), the
  iterative solver may return only one of them. `anm` does not have this
  limitation.
- **Memory:** the Hessian is stored as a dense 3N × 3N matrix (9·N² numbers:
  about 0.2 GB for 5000 nodes).

## Third-party code

- `Eigen/` is [Eigen](https://eigen.tuxfamily.org/) 3.3.3, licensed under the
  Mozilla Public License 2.0 (MPL2).
- `Spectra/` is [Spectra](https://spectralib.org/) by Yixuan Qiu, licensed
  under the MPL2. The copy here has small local edits; its includes of Eigen
  use the `<Eigen/...>` form, which needs `-I .` (see [Compiling](#compiling)).

The MPL2 text is at <https://mozilla.org/MPL/2.0/>. Both libraries are
included so the project builds without extra downloads.

## License

The fanm code is released under the [MIT License](LICENSE). The bundled
Eigen and Spectra libraries keep their own license, the MPL2 (see
[Third-party code](#third-party-code)).
