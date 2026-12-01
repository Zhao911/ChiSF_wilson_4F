# Wilson-action correlators in the chiSF

Tree-level and one-loop lattice perturbation theory for the chirally rotated
Schrödinger functional with the Wilson plaquette gauge action and clover
fermions. The C executable computes bare correlators and counterterm
insertions at a single lattice size. It does not perform continuum fits.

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
parts. The insertions are **not** included in `_1loop`. Multiply them
by the appropriate one-loop counterterm coefficients before adding them
to the raw sum.

## Tests and tuning

```sh
make check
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
