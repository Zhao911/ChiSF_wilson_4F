# Wilson-action correlators in the chiSF

Tree-level and one-loop lattice perturbation theory for the chirally rotated
Schrödinger functional with the Wilson plaquette gauge action and clover
fermions. The C executable computes bare correlators and counterterm
insertions at a single lattice size. The included Python reader combines
the contractions into physical correlators and exports CSV tables.
Continuum extrapolation is left to the user.

## Included measurements

The [Wilson dataset](data/) contains all even lattice sizes from 6 to 48
at both `theta=0` and `theta=0.5`. Each file contains the uu and ud
bilinears and the uuud four-fermion contractions, including individual
diagrams and counterterm insertions. The corrected ud current is included.

To read the entire dataset with Python 3.9 or newer, run:

```sh
python3 read_correlators.py --operators --single-k --subtract-log data/ -o correlators.csv
```

This gives 1,584 rows at finite lattice spacing. No compilation, new
simulation or external Python package is required. To inspect individual
diagrams instead, try:

```sh
python3 read_correlators.py --diagrams data/L06_theta0p5.out -o diagrams.csv
```

See the [data guide](data/README.md) for conventions and coverage.

## Build and run

Requirements: a C99 MPI compiler and launcher, GNU Make, CBLAS and LAPACKE
(32-bit LAPACK integers). OpenBLAS with LAPACKE support is sufficient. From
the repository root:

```sh
make -j4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mpirun -np 2 ./build/wilson examples/all.in wilson.out
```

The example runs all nine families at `L=4`, `theta=0.5` and `x0=L/2` for one
choice of flavours, bilinear and four-fermion gamma pair. Use one output file
per input. The output path is overwritten. The driver also accepts `stdin`
instead of an input filename.

The Makefile uses `pkg-config` when available and recognises the standard
Homebrew OpenBLAS locations. To select a bundled installation explicitly:

```sh
make -j4 OPENBLAS_ROOT=/path/to/openblas BLAS_LIBS=-lopenblas LAPACKE_LIBS=
```

For separate Linux libraries, use their development headers and libraries.
For example, with headers in separate subdirectories:

```sh
make -j4 BLAS_CFLAGS=-I/usr/include/cblas LAPACKE_CFLAGS=-I/usr/include/lapacke \
  BLAS_LIBS='-lcblas -lblas' LAPACKE_LIBS=-llapacke
```

Use `make clean` before rebuilding with different libraries or compiler flags.

## Input

Use one key and value per line. The flavour numbers are `1=u`, `2=d`.
The bilinears use `flav1,flav2`. For the four-fermion functions, output A
labels follow `(1,2)(3,4)` and crossed B labels follow `(1,4)(3,2)`.

| Switch | Observable |
| --- | --- |
| `g1`, `l1` | Boundary-to-boundary bilinears |
| `gX` | Boundary-to-bulk local bilinear selected by `bil_type` |
| `gV`, `lV` | Point-split current correlators, printed as `gVt`, `lVt` |
| `GA`, `GB` | Direct and crossed four-fermion contractions |
| `GkA`, `GkB` | Spatial four-fermion contractions for the selected `k_dir` |

- Each switch is either 0 or 1. `bil_type=1,2,3,4` selects V0, A0, S, P.
- `corr_type=1,2` selects S-P or P-S (ordered pairs). Values 3 through 6
  select V-A with component 0 through 3, and 7 through 10 select A-V.
  Values 11 through 16 select tensor-dual-tensor pairs 01, 02, 03, 12, 13, 23.
- `l1` and `lV` already average over the three spatial directions. To obtain
  the spatial average for `GkA` or `GkB`, run `k_dir=1,2,3` and **sum**
  the three outputs: each already contains its factor of one third.
- Use even `L` for a midpoint insertion. `theta` sets the same twist on all
  three spatial axes. The example uses `diag_g=1` for the Wilson gluon.
- `m0`, `zf`, `ds` and `csw` specify the propagator mass, boundary
  parameters and clover coefficient. The legacy `mc` key is accepted for
  input compatibility. The correlator driver uses `m0` for its propagators.
- With `read_f=1`, the driver replaces `m0` and `zf` with the row for `L`
  in `parameters.dat` in the **working directory**. The supplied table gives
  the finite-volume tree-level inputs tuned at `theta=0.5` for even
  `L=6,...,48`. Leave `comp_par=0` for measurements. The optional
  `comp_par=1` tuning mode **rewrites** that table; run it in a separate
  working directory with `read_f=0`.

## Output

Each block gives the kinematics, a `_tree` coefficient, the individual
diagram coefficients, the unit `_m0`, `_zf` and `_ds` insertions and
the raw diagram sum `_1loop`. The two columns are the real and imaginary
parts. The insertions are **not** included in `_1loop`.

## Read the results

The reader uses Python 3.9 or newer and only the standard library.
Try it on the supplied reference without compiling anything:

```sh
python3 read_correlators.py tests/all.reference
python3 read_correlators.py --diagrams wilson.out -o components.csv
```

Pass one or more files, or a directory containing `*.out` files. Without
`-o` the CSV goes to standard output. Output files must be new. Each row
contains the input parameters, an observable name and complex coefficients
split into `_re` and `_im` columns. The reader checks each diagram sum.

| Column | Meaning |
| --- | --- |
| `tree` | Tree-level value |
| `gluon` | Sum of diagrams, corresponding to the C output `_1loop` |
| `m0`, `zf`, `ds` | Unit counterterm insertions |
| `loop` | Complete coefficient of the bare coupling squared |
| `log_subtracted` | Optional result after removing the leading logarithm |

The reader forms `loop = gluon + mc1*m0 + zf1*zf + ds1*ds`.
The default one-loop coefficients for improved SU(3) Wilson fermions
are `(-0.2025565, 0.16759, -0.0006) * 4/3`. They are distinct from
the tree parameters `m_c`, `z_f` and `d_s` in the header. Override
them when using other improvement coefficients. For example, to omit
all counterterms:

```sh
python3 read_correlators.py --mc1 0 --zf1 0 --ds1 0 wilson.out
```

## Obtain all four-fermion operators

From the repository root, after building:

```sh
python3 examples/four_fermions.py build/four --ranks 2
python3 read_correlators.py --operators --subtract-log build/four -o operators.csv
```

This runs 48 small MPI jobs sequentially at `L=4`, `theta=0.5`, with
`m0=0`, `zf=1` and flavours `uuud`. It produces 20 rows, one for each
operator, sign and boundary source. Compare with
[the reference CSV](examples/four_fermions.csv) allowing for roundoff.
For example, `G1_plus_uuud` has imaginary parts −6.39231464 at tree
level and 1.55006692 at one loop before log subtraction.
Use a fresh directory for each run. For example, add
`--L 12 --theta 0` to the first command to use the tuned tree inputs
from `parameters.dat`. The example keeps `csw=1` and `ds=0.5`.

By default the reader exports each contraction separately. With
`--operators` it retains bilinears and combines the four-fermion
contractions as `(A +/- B)/2`, pairing the crossed B flavour labels
automatically. In the C tensor convention the five combinations are:

| Index | Combination |
| --- | --- |
| 1 | VA + AV |
| 2 | VA − AV |
| 3 | PS − SP |
| 4 | PS + SP |
| 5 | 4 times the sum of tensor-dual-tensor pairs over μ < ν |

VA and AV include all four components. G uses pseudoscalar sources.
L sums the three weighted spatial projections. Each supplied family
needs all 16 pairs and both contractions at identical printed parameters.
Supply G only once. Keep runs with different unprinted settings such as
`csw` separate. The reader rejects missing or duplicate operator inputs.

For equal spatial twists on a cubic lattice, cyclic symmetry relates the
directions **after** forming each scalar operator. To use this shortcut,
pass `--single-k` to both commands. For existing data with just one
direction, use:

```sh
python3 read_correlators.py --operators --single-k --subtract-log data/
```

The reader then multiplies the projected L result by three. Do not apply
this factor to individual Dirac components or to the bilinears.

### Log subtraction

`--subtract-log` keeps the full coefficient and adds a separate column.
For a four-fermion vector F it reports

```text
F_loop + (4 gamma_zeta I + gamma) F_tree log(L/a)
```

Here `L/a` is the integer input `L`, `gamma_zeta = 4/(4 pi)^2`, and
`gamma` is the sign-dependent mixing matrix in the operator basis above.
The reader uses the tree vector at the same resolution. For physical
bilinears the coefficient multiplying the tree value and logarithm is
`4 gamma_zeta` for boundary-to-boundary correlators, `2 gamma_zeta`
for axial and vector currents, and zero for scalar and pseudoscalar
densities. The corresponding columns are blank for symmetry-odd
bilinears and individual four-fermion contractions. Results are absolute
correlators, not ratios to tree level or continuum limits.

For conventions see [the chiSF perturbative calculation](https://arxiv.org/abs/1603.00046)
and [the four-fermion mixing matrices](https://arxiv.org/abs/1612.06461).

## Tests and tuning

```sh
make check
make check-reader
make check-example RANKS=2
mpirun -np 2 ./build/tuning 4 0.5 gA 2
```

`make check` checks current conservation, fixed current-diagram values,
momentum partitioning and finite differences of counterterm insertions.
`check-example` uses Python 3 (standard library only) to compare every
complex coefficient of the example with the one-rank production reference.
The optional tuning driver measures `gA`, `gP` or `g1` in the ud channel
with massless tree inputs, writing one JSON record to standard output.
For `g1`, pass `x0=0`.
