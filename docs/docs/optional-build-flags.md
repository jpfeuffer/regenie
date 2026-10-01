## Optional build flags

**regenie**'s CMake build exposes four optional flags that unlock
additional backends or features. None are required for a functional
build — the defaults give a portable binary that depends only on the
bundled/required libraries.

Pass any flag to CMake with `-D<FLAG>=<value>`, e.g.:

```bash
cmake -DREGENIE_BLAS_BACKEND=generic ..
```

---

### `REGENIE_BLAS_BACKEND` — external BLAS/LAPACK for Eigen

**Default:** `none` (Eigen's built-in C++ kernels)

Any value other than `none` sets `EIGEN_USE_BLAS` and `EIGEN_USE_LAPACKE`,
so Eigen dispatches dense matrix operations to an external BLAS/LAPACK.
This can be **2–10× faster** for the large matrix multiplications that
dominate Step 1 ridge regression and Step 2 model fitting.

| Value      | Links                                                              |
|------------|--------------------------------------------------------------------|
| `generic`  | The reference-interface `libblas` + `liblapack` + `liblapacke` (`BLA_VENDOR=Generic`), e.g. conda-forge's switchable BLAS metapackages or a distro's alternatives, so the implementation can be swapped at install time. Pass `-DBLA_VENDOR=...` to pick another vendor. |
| `openblas` | [OpenBLAS](https://www.openblas.net/) specifically (`BLA_VENDOR=OpenBLAS`). |
| `mkl`      | Intel [MKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html), via `find_package(MKL CONFIG)`. |

Setting the `MKLROOT` or `OPENBLAS_ROOT` environment variable selects
`mkl` or `openblas` when the option is left at `none`.

---

### `REGENIE_FAST_MATH` — fast floating-point math

**Default:** ON

Compiles with `-ffast-math -fno-finite-math-only`. Finite-math is kept
off because regenie relies on NaN checks for missing data and
convergence tests.

---

### `WITH_BOOST_IOSTREAM` — Boost IOstreams

**Default:** OFF

Links [Boost.IOstreams](https://www.boost.org/doc/libs/release/libs/iostreams/)
and enables the `HAS_BOOST_IOSTREAM` compile definition used in
`Files.cpp`.

Without this flag, compressed input/output (`.gz` files) goes through
the raw zlib API. With it, **regenie** can use Boost's higher-level
filtering stream layer, which provides:

- Transparent gzip/bzip2 decompression of phenotype and covariate
  files without manual chunk management.
- Compressed association result output.

**Requires:** Boost with the `iostreams` component installed.

---

### `WITH_HTSLIB` — HTSlib / REMETA

**Default:** OFF

The most impactful optional dependency. Enabling it:

1. Links [HTSlib](https://www.htslib.org/) — the C library underlying
   samtools and bcftools — so **regenie** can read `.vcf.gz` and
   `.bcf` genotype files directly in addition to BGEN/PLINK formats.
2. Builds and links the bundled
   [REMETA](https://rgcgithub.github.io/remeta/) library
   (`external_libs/remeta/`) for rare-variant meta-analysis summary
   statistics.

Without this flag the `--anno-file` / REMETA meta-analysis code paths
in `Masks.cpp` and `Joint_Tests.cpp` are compiled out and VCF/BCF
input is not supported.

**Requires:** HTSlib installed and detectable via `pkg-config`.
Optionally, set `HTSLIB_PATH` to the installation prefix if HTSlib is
not on the default `PKG_CONFIG_PATH`.

```bash
cmake -DWITH_HTSLIB=ON -DHTSLIB_PATH=/opt/htslib ..
```
