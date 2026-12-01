# idris2-fits

A pure **Idris 2** library for type-safe astronomical **FITS** (Flexible Image Transport System) I/O, **WCS / TAN-SIP** astrometry, multi-frame celestial coordinate conversions (**ICRS \(\leftrightarrow\) Galactic \(\leftrightarrow\) Ecliptic**), **Multi-Extension FITS (`MEF`)**, **Variable-Length Arrays (`1P` / `1Q`)**, **Tile-Compressed Images (`ZIMAGE = T` with `RICE_1` and `GZIP_1`)**, **Seaman–Pence `DATASUM` / `CHECKSUM`** verification, and **2D Source Detection & Aperture Photometry**.

---

## Features

* **Compile-Time Dimensionality & Pixel Types (`Data.FITS.Types`, `Data.FITS.Binary`)**
  * Type-indexed `FitsImage width height a` backed by `Vect height (Vect width a)`.
  * Full big-endian IEEE 754 and integer support for all five standard `BITPIX` formats (`8`, `16`, `32`, `-32`, `-64`).
* **Seaman–Pence 32-Bit Checksums (`Data.FITS.Checksum`)**
  * Automatic 1's complement `DATASUM` and ASCII-encoded `CHECKSUM` generation on write and verification on read (`verifyHduChecksums`).
* **2D World Coordinate Systems & Multi-Frame Astrometry (`Data.FITS.WCS`)**
  * Forward (`pixelToWorld`) and inverse (`worldToPixel`) gnomonic `TAN` projections with `CDELT` or full `CD` rotation/skew matrices.
  * **Spitzer `TAN-SIP` polynomial distortion** forward evaluation and Newton–Raphson inversion.
  * Official IAU J2000 spherical conversions between **ICRS `(RA, Dec)`**, **Galactic `(l, b)`**, and **Mean Ecliptic `(λ, β)`** (`icrsToGalactic`, `galacticToIcrs`, `icrsToEcliptic`, `eclipticToIcrs`, `galacticToEcliptic`, `eclipticToGalactic`).
* **Multi-Extension FITS & VLA Binary Tables (`Data.FITS.MEF`, `Data.FITS.Header`)**
  * Read and write multi-HDU files containing `IMAGE` extensions and schema-typed `BINTABLE` extensions (`BinRow schema`).
  * Supports scalar, fixed-vector (`Vect n a`), fixed-string, 32-bit Variable-Length Array (`1P<T>`), and 64-bit Variable-Length Array (`1Q<T>`) heap columns.
* **Tile-Compressed Image Extensions (`Data.FITS.Compress`)**
  * Pure-Idris lossless CFITSIO **`RICE_1`** adaptive Golomb-Rice compressor/decompressor (`BytePix1`, `BytePix2`, `BytePix4`).
  * RFC 1952 **`GZIP_1`** tile compression for integer and floating-point images (`ZIMAGE = T`).
* **2D Source Detection, Aperture Photometry & Catalog Export (`Data.FITS.Photometry`)**
  * Matched-filter 2D Gaussian PSF peak detector (`detectSources`) with 8-connected local-maximum search, sharpness filtering (cosmic-ray rejection), and non-maximum suppression.
  * Iterative 2D flux-weighted centroiding (`centroid2D`), κσ-clipped circular sky annulus background estimation (`estimateAnnulusSky`), and sub-pixel circular aperture photometry (`measureSource`).
  * Direct export of `List PhotometryResult` into a verified 17-column FITS `BINTABLE` catalog (`EXTNAME = 'PHOT_CATALOG'`).
* **FITS ASCII Tables (`Data.FITS.AsciiTable`)**
  * Type-safe `XTENSION = 'TABLE'` reader and writer (`AsciiTable`, `AsciiTableExt`, `LoadedAsciiTableExt`) with automatic 1-based `TBCOLn` layout, Fortran `TFORMn` (`Aw`, `Iw`, `Fw.d`, `Ew.d`, `Dw.d`) formatting, and FITS Standard §7.2 space (`0x20`) block padding.
  * Export photometry catalogs in human-readable ASCII format via `writePhotometryAsciiCatalog`.
* **Crowded-Field 2D Gaussian PSF Photometry (`Data.FITS.PsfFit`)**
  * Connected-component blend grouping (`groupBlendedSources`) + simultaneous multi-star Levenberg–Marquardt optimization (`fitPsfCatalog`, `extractPsfSources`) with analytic Jacobians and covariance error estimation.
  * Export deblended PSF catalogs to a verified 22-column FITS `BINTABLE` (`EXTNAME = 'PSF_CATALOG'`) via `writePsfCatalog`.
* **3D Spectral / IFU Data Cubes (`Data.FITS.Types`, `Data.FITS.MEF`)**
  * Compile-time dimension-checked `FitsCube width height depth a` (`NAXIS = 3`, `CubeExt`, `LoadedCubeExt`) with 3D `SpectralAxis` (`CTYPE3`/`CRPIX3`/`CRVAL3`/`CDELT3`/`CUNIT3`) metadata, channel extraction (`extractCubeSlice`), and white-light collapsed projection (`collapseCubeSum`).

---

## Package Structure

```text
idris2-fits/
├── examples
│   └── PipelineDemo.idr
├── idris2-fits.ipkg
├── LICENSE
├── Makefile
├── README.md
├── src
│   └── Data
│       ├── FITS
│       │   ├── AsciiTable.idr
│       │   ├── Binary.idr
│       │   ├── Checksum.idr
│       │   ├── Compress.idr
│       │   ├── Header.idr
│       │   ├── MEF.idr
│       │   ├── Photometry.idr
│       │   ├── PsfFit.idr
│       │   ├── Types.idr
│       │   └── WCS.idr
│       └── FITS.idr
└── tests
    └── TestSuite.idr

5 directories, 17 files
```

---

## Requirements

* **Idris 2** (`>= 0.7.0`, tested with `0.8.0` on Chez Scheme)
* **GNU `gzip`** (used only by `GZIP_1` tile compression in `Data.FITS.Compress`)
* **Python 3 + `astropy`** *(optional, for cross-verifying exported FITS files via `make verify`)*

---

## Installation & Quickstart

### Build, Install Locally, and Run Tests

The included `Makefile` configures `IDRIS2_PREFIX="$HOME/.idris2"` automatically so you do not need `sudo`:

```bash
# Build, install to ~/.idris2, and run the full test suite
make

# Run the survey pipeline demo and verify the output catalog with Astropy
make verify

# Clean build artifacts and generated .fits files
make clean
```

To use `idris2-fits` in your own projects without `make`, add the following to your shell profile (`~/.bashrc` or `~/.zshrc`):

```bash
export IDRIS2_PREFIX="\$HOME/.idris2"
export IDRIS2_PACKAGE_PATH="\$HOME/.idris2/idris2-0.8.0:/usr/lib/idris2-0.8.0"
export IDRIS2_DATA="/usr/lib/idris2-0.8.0/support"
```

Then compile or run any file with `-p idris2-fits`:

```bash
idris2 -p idris2-fits --exec main examples/PipelineDemo.idr
```

---

## Usage Examples

### 1. Blind 2D Source Detection, Photometry & Catalog Export

```idris
module Main

import Data.FITS
import Data.Vect

makeGrid32 : (Nat -> Nat -> Double) -> Vect 32 (Vect 32 Double)
makeGrid32 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

main : IO ()
main = do
  let wcs = icrsTanRotatedWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0) 15.0
      img = MkFitsImage Float32 "M31 Survey" (Just "adu") (Just wcs) (makeGrid32 (\_, _ => 100.0))

      -- 1. Detect PSF peaks, refine centroids, subtract annulus sky, and measure fluxes
      (globalSky, peaks, catalog) = extractSources defaultDetectConfig defaultPhotConfig img

  -- 2. Write a 17-column FITS BINTABLE catalog (EXTNAME = 'PHOT_CATALOG') with checksums
  Right () <- writePhotometryCatalog "survey_catalog.fits" img.object defaultPhotConfig catalog
    | Left err => putStrLn ("Error: " ++ err)
  putStrLn ("Exported " ++ show (length peaks) ++ " sources.")
```

### 2. Multi-Frame Coordinate Transformations

```idris
import Data.FITS

-- Convert M31 ICRS (RA, Dec) to Galactic (l, b) and J2000 Ecliptic (lambda, beta)
m31Icrs : (Double, Double)
m31Icrs = (10.6847, 41.2687)

m31Galactic : (Double, Double)
m31Galactic = icrsToGalactic m31Icrs

m31Ecliptic : (Double, Double)
m31Ecliptic = icrsToEcliptic m31Icrs
```

### 3. Tile-Compressed FITS (`ZIMAGE = T` with `RICE_1`)

```idris
import Data.FITS

saveCompressed : FitsImage 256 256 Bits16 -> IO (Either String (Int, Int))
saveCompressed img = writeCompressedImage "compressed_frame.fits" (Rice1 32) 32 32 img

loadCompressed : IO (Either String (AnyFitsImage, String, Int))
loadCompressed = readCompressedImage "compressed_frame.fits"
```

---

## Exported `PHOT_CATALOG` Schema (`TFIELDS = 17`, `NAXIS1 = 105` bytes)

| # | Column (`TTYPEn`) | `TFORMn` | Unit (`TUNITn`) | Description |
| :- | :--- | :--- | :--- | :--- |
| 1 | `SOURCE_ID` | `1J` | — | 1-based catalog source identifier |
| 2 | `X_CENTER` | `1D` | `pix` | 0-based X centroid coordinate |
| 3 | `Y_CENTER` | `1D` | `pix` | 0-based Y centroid coordinate |
| 4 | `RA` | `1D` | `deg` | ICRS Right Ascension (`NaN` if no WCS) |
| 5 | `DEC` | `1D` | `deg` | ICRS Declination (`NaN` if no WCS) |
| 6 | `GLON` | `1D` | `deg` | Galactic Longitude $l$ (`NaN` if no WCS) |
| 7 | `GLAT` | `1D` | `deg` | Galactic Latitude $b$ (`NaN` if no WCS) |
| 8 | `ELON` | `1D` | `deg` | J2000 Ecliptic Longitude $\lambda$ (`NaN` if no WCS) |
| 9 | `ELAT` | `1D` | `deg` | J2000 Ecliptic Latitude $\beta$ (`NaN` if no WCS) |
| 10 | `SKY_MEDIAN` | `1E` | `adu/pix` | Sigma-clipped annulus sky median |
| 11 | `SKY_RMS` | `1E` | `adu/pix` | Annulus background RMS noise per pixel |
| 12 | `NET_FLUX` | `1D` | `adu` | Background-subtracted circular aperture flux |
| 13 | `FLUX_ERR` | `1D` | `adu` | $1\sigma$ photometric flux uncertainty |
| 14 | `SNR` | `1E` | — | Signal-to-noise ratio (`NET_FLUX / FLUX_ERR`) |
| 15 | `INST_MAG` | `1E` | `mag` | Instrumental magnitude (`NaN` if `NET_FLUX <= 0`) |
| 16 | `MAG_ERR` | `1E` | `mag` | $1\sigma$ magnitude uncertainty (`NaN` if `NET_FLUX <= 0`) |
| 17 | `VALID` | `1L` | — | Quality flag (`T` if `NET_FLUX > 0`, `F` otherwise) |

---

## License

MIT

### 30 Nov 2026 by Oleg G.Kapranov
