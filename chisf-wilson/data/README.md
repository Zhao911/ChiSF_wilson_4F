# Wilson correlator data

Each plain-text file is one lattice size and twist. For example,
`L06_theta0p5.out` contains the complete measurement at L/a = 6 and
theta = 0.5. There are 22 even lattice sizes from 6 to 48 and two
twists, 0 and 0.5. The insertion time is T/2 with T = L.

## Contents of each file

| Blocks | Labels | Measurements |
| ---: | --- | --- |
| 8 | uu | g1, l1, gVt, lVt and four local bilinears |
| 8 | ud | The same eight bilinears |
| 32 | GA, GB | 16 Dirac pairs with direct and crossed contractions |
| 32 | GkA, GkB | The same contractions with spatial boundary sources |

Every block begins with `latt_size`. The two numerical columns after each
correlator label are the real and imaginary parts, in that order. Small
components consistent with roundoff have been retained.

The action is Wilson plaquette with tree-level clover coefficient 1.
The header values `m_c` and `z_f` are the finite-volume tree inputs from
[`parameters.dat`](../parameters.dat), tuned at theta = 0.5 and used at
both twists. The tree value of d_s is 0.5.

The suffix `_1loop` gives the gluonic diagram sum. The unit insertions
`_m0`, `_zf` and `_ds` must be multiplied by their one-loop coefficients
and added to that sum. The [reader](../README.md#read-the-results) does
this automatically. The temporal point-split ud current uses the corrected
time sum in diagram 6ab at every size and twist. Its tree and unit insertions
are unchanged. No separate replacement files are needed.

## From contractions to operators

The four-fermion flavour labels are uuud for A and uduu for B because
the second and fourth fields are exchanged in B. The data contain one
spatial direction, k = 1. Use `--operators --single-k` to form the G and L
operators. Cyclic symmetry permits the factor of three for the projected
L operators. It does not relate every individual Dirac component at fixed k.
The l1 and lVt bilinears already include the spatial average.

The reader returns 16 bilinears and 20 four-fermion operators per file.
The optional logarithmic subtraction uses the tree correlators at that
lattice size. The CSV contains absolute correlators before extrapolation.
The dataset includes the three coarsest lattices even though the continuum
fits start at L/a = 12.

To check file integrity on macOS, run `shasum -a 256 -c SHA256SUMS`
from this directory. On Linux use `sha256sum -c SHA256SUMS`.
