# idris2-fits

A pure **Idris 2** library for type-safe astronomical **FITS** (Flexible Image Transport System) I/O, **WCS / TAN-SIP** astrometry, multi-frame celestial coordinate conversions (**ICRS $\leftrightarrow$ Galactic $\leftrightarrow$ Ecliptic**), **Multi-Extension FITS (`MEF`)**, **3D Spectral / IFU Data Cubes (`NAXIS = 3`)**, **Variable-Length Arrays (`1P` / `1Q`)**, **`TDIMn` Multi-Dimensional Cutouts**, **FITS ASCII Tables (`XTENSION = 'TABLE'`)**, **HEASARC / CIAO / DS9 Spatial `REGION` Masks**, **UVFITS Random Groups (`GROUPS = T`)**, **FITS v4.0 `CONTINUE` & ESO `HIERARCH` Headers**, **Tile-Compressed Images (`ZIMAGE = T` with `RICE_1` and `GZIP_1`)**, **Seaman–Pence `DATASUM` / `CHECKSUM`** verification, **2D Source Detection & Aperture Photometry**, and **Crowded-Field Levenberg–Marquardt PSF Photometry**.

---

## Features

* **FITS v4.0 `CONTINUE` Long Strings & ESO `HIERARCH` Headers (`Data.FITS.Header`, `Data.FITS.Binary`)**
  * Automatic wrapping and reassembly of >68-character strings across `CONTINUE` cards (`makeLongStringCards`, `parseAllHeaderCards`) with single-quote escaping (`''` $\leftrightarrow$ `'`).
  * Full support for multi-token ESO `HIERARCH` keywords (`makeHierarchCard`, `lookupHierarch`).
* **`TDIMn` Multi-Dimensional BINTABLE Cutouts (`Data.FITS.Types`, `Data.FITS.Binary`, `Data.FITS.Header`)**
  * Compile-time dimension-checked 2D cutout columns (`ColCutout width height fmt`) backed by `Vect height (Vect width a)` with automatic `TDIMn = '(w,h)'` emission (`tdimCode`) and decoding (`parseTDim`).
* **HEASARC / CIAO / DS9 Spatial Regions (`Data.FITS.Region`)**
  * Type-safe `EXTNAME = 'REGION'` binary table reader and writer (`FitsRegion`, `writeRegionFile`, `readRegionFile`, `regionExtension`) supporting `CIRCLE`, `ANNULUS`, `ELLIPSE`, `BOX`, `POLYGON`, `POINT`, and `PIE` shapes with `!` exclusion masks (`1PD` VLA columns).
  * Pure-Idris 2D geometric point-in-region evaluator (`pointInShape`, `pointInRegions`) for spatial image masking and catalog filtering.
* **UVFITS Random Groups (`Data.FITS.RandomGroups`)**
  * FITS Standard §6 `GROUPS = T` primary HDU reader and writer (`RandomGroupsHdu`, `writeRandomGroups`, `readRandomGroups`) with `PTYPEn`/`PSCALn`/`PZEROn` parameter scaling (`standardUvParamDefs`) and AIPS antenna baseline encoding (`encodeUvBaseline`, `decodeUvBaseline`).
* **Unified FITS Reader & CLI Inspector (`Data.FITS.Reader`)**
  * Single-entry-point `openFits : String -> IO (Either String FitsDocument)` that inspects Primary HDU keywords, verifies Seaman–Pence `DATASUM`/`CHECKSUM` values, and auto-dispatches to `HduPrimaryImage`, `HduRandomGroups`, `HduImageExt`, `HduCubeExt`, `HduCompressed`, `HduRegionExt`, `HduBinTableExt`, or `HduAsciiTable`, paired with `summarizeHdu`.

---

## Package Structure

```text
idris2-fits/
├── examples
│   ├── AsciiDemo.idr          # Standalone FITS ASCII TABLE (XTENSION = 'TABLE') writer
│   ├── CatalogDemo.idr        # WCS astrometry ASCII TABLE export
│   ├── CompressDemo.idr       # RICE_1 & GZIP_1 ZIMAGE = T tile compression
│   ├── InspectDemo.idr        # CLI FITS inspector summarizing any FITS file via openFits
│   ├── MefCubeDemoCutout.idr  # MEF combining 3D spectral cube, white-light image, & TDIMn cutouts
│   ├── MefCubeDemo.idr        # 3D spectral IFU cube (NAXIS = 3) & white-light image collapse
│   ├── PhotometryDemo.idr     # aperture photometry, BINTABLE
│   ├── PipelineDemo.idr       # WCS astrometry, aperture photometry, BINTABLE & ASCII TABLE export
│   ├── PsfDemo.idr            # Crowded-field Levenberg-Marquardt 2D Gaussian PSF deblending
│   ├── RegionDemo.idr         # HEASARC / CIAO / DS9 spatial REGION masks & point-in-region tests
│   └── UvFitsDemo.idr         # UVFITS GROUPS = T radio interferometry visibility writer & reader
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
│       │   ├── RandomGroups.idr
│       │   ├── Reader.idr
│       │   ├── Region.idr
│       │   ├── Types.idr
│       │   └── WCS.idr
│       └── FITS.idr
└── tests
    └── TestSuite.idr

5 directories, 30 files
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

## Runnable Examples (`examples/`)

Every script in `examples/` is self-contained, writes verified FITS files with Seaman–Pence `DATASUM`/`CHECKSUM` headers, and can be executed directly after `make install`:

| Example Script | FITS Features Demonstrated | Generated Output File(s) |
| :--- | :--- | :--- |
| `examples/PipelineDemo.idr` | Rotated ICRS `TAN` WCS, blind 2D source detection, aperture photometry, `BINTABLE`, & `ASCII TABLE` | `survey_catalog.fits`, `ascii_phot.fits`, `obs_log_ascii.fits` |
| `examples/AsciiDemo.idr` | Custom Fortran-formatted `XTENSION = 'TABLE'` (`Aw`, `Iw`, `Fw.d`, `Ew.d`) observation log | `obs_log_ascii.fits` |
| `examples/CatalogDemo.idr` | WCS  Catalog `ASCII TABLE` | `survey_catalog.fits`|
| `examples/PhotometryDemo.idr` | Aperture Photometry `BINTABLE` | `ascii_phot.fits` |
| `examples/PsfDemo.idr` | Connected-component blend grouping & simultaneous Levenberg–Marquardt 2D Gaussian PSF fitting | `psf_catalog.fits` (`22` columns) |
| `examples/CompressDemo.idr` | Lossless `ZIMAGE = T` tile compression with CFITSIO `RICE_1` and RFC 1952 `GZIP_1` | `compressed_rice.fits`, `compressed_gzip.fits` |
| `examples/MefCubeDemo.idr` | `NAXIS = 3` `WAVE` spectral IFU cube & white-light collapsed 2D projection (`collapseCubeSum`) | `mef_observatory.fits` |
| `examples/MefCubeDemoCutout.idr` | Multi-Extension FITS combining 3D spectral cube, white-light image, & `TDIMn = '(8,8)'` cutouts | `mef_observatory_cutout.fits` |
| `examples/RegionDemo.idr` | HEASARC / CIAO / DS9 `EXTNAME = 'REGION'` `1PD` VLA shapes, `!CIRCLE` exclusion, & spatial masking | `acis_mask.fits` |
| `examples/UvFitsDemo.idr` | FITS Standard §6 `GROUPS = T` primary HDU, `PTYPEn`/`PSCALn`/`PZEROn` scaling, & AIPS baselines | `vla_vis.fits` |
| `examples/InspectDemo.idr` | Unified `openFits` auto-dispatcher & `summarizeHdu` CLI inspector for any FITS file | Prints HDU summary to stdout |

Run any example with:

```bash
idris2 -p idris2-fits --exec main examples/AsciiDemo.idr
idris2 -p idris2-fits --exec main examples/CatalogDemo.idr
idris2 -p idris2-fits --exec main examples/CompressDemo.idr
idris2 -p idris2-fits --exec main examples/MefCubeDemo.idr
idris2 -p idris2-fits --exec main examples/MefCubeDemoCutout.idr
idris2 -p idris2-fits --exec main examples/PhotometryDemo.idr
idris2 -p idris2-fits --exec main examples/PipelineDemo.idr
idris2 -p idris2-fits --exec main examples/PsfDemo.idr
idris2 -p idris2-fits --exec main examples/RegionDemo.idr
idris2 -p idris2-fits --exec main examples/UvFitsDemo.idr
idris2 -p idris2-fits --exec main examples/InspectDemo.idr
```

The Idris FITS library supports astronomical data handling, including source detection, coordinate transforms, and catalog exports. Examples of common operations are outlined below:

* **Blind 2D Source Detection & Catalog Export:** Extract PSF peaks, perform photometry, and export to FITS `BINTABLE` or ASCII tables using functions like `extractSources`, `writePhotometryCatalog`, and `writePhotometryAsciiCatalog`.
* **Crowded-Field PSF Photometry:** Jointly fit overlapping stars via Levenberg-Marquardt with `extractPsfSources` and `writePsfCatalog`.
* **Multi-Frame Coordinate Transformations:** Convert ICRS coordinates to Galactic or J2000 Ecliptic frames using `icrsToGalactic` and `icrsToEcliptic`.
* **Tile-Compressed FITS & Data Cubes:** Handle compressed frames (`writeCompressedImage`) and 3D spectral or IFU data cubes (`collapseCubeSum`, `writeFitsMef`).
* **Cutouts, Regions & Radio Visibilities:** Build schema cutouts (`ColCutout`), generate HEASARC/CIAO/DS9 `REGION` masks, and manage UVFITS random groups.

*For complete Idris source code implementations for each of these examples, please refer to the full code blocks in the package repository.*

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

### 4. Crowded-Field 2D Gaussian PSF Photometry & Deblending

```idris
import Data.FITS

deblendCluster : FitsImage 32 32 Double -> IO (Either String ())
deblendCluster img = do
  let (_, _, psfCatalog) = extractPsfSources defaultDetectConfig defaultPsfFitConfig img
  writePsfCatalog "psf_catalog.fits" img.object defaultPsfFitConfig psfCatalog
```

### 5. 3D Spectral / IFU Data Cubes (`NAXIS = 3`)

```idris
import Data.FITS
import Data.Vect

saveSpectralCube : Vect 3 (Vect 4 (Vect 4 Double)) -> IO (Either String ())
saveSpectralCube slices = do
  let wcs2d = icrsTanWcs 2.5 2.5 10.6847 41.2687 (0.2 / 3600.0)
      spec  = MkSpectralAxis "WAVE" 1.0 5000.0 10.0 "Angstrom"
      cube  = MkFitsCube Float32 "MUSE IFU" (Just "10**-20 erg/s/cm2/Angstrom") (Just wcs2d) (Just spec) slices
      whiteLight = collapseCubeSum cube
  writeFitsMef "ifu_cube.fits" (MkMefFile "MUSE Observation" [CubeExt "DATA" 1 cube, ImageExt "WHITE" 1 whiteLight])
```

### 6. FITS v4.0 `CONTINUE` Long Strings & ESO `HIERARCH` Headers

```idris
import Data.FITS

buildLongHeaders : List (String, String)
buildLongHeaders =
  let cards = makeLongStringCards "PROVENANCE"
                "Reduced with idris2-fits pipeline using darks, flats, and Gaia DR3 astrometry."
                "Full reduction provenance"
           ++ [ makeHierarchCard "ESO DET DIT" "120.5" "Integration time (s)" ]
  in parseAllHeaderCards cards
```

### 7. `TDIMn` Multi-Dimensional BINTABLE Postage-Stamp Cutouts

```idris
import Data.FITS
import Data.Vect

alertSchema : List ColDef
alertSchema =
  [ MkColDef "ALERT_ID"  (ColString 12) Nothing
  , MkColDef "SCI_STAMP" (ColCutout 8 8 ScFloat32) (Just "adu")
  ]

writeAlertPacket : Vect 8 (Vect 8 Double) -> IO (Either String ())
writeAlertPacket stamp =
  let tbl = MkBinTable alertSchema [["ZTF26aaabbb1", stamp]]
  in writeFitsMef "alert_cutout.fits" (MkMefFile "Alert Packet" [BinTableExt "ALERTS" 1 tbl])
```

### 8. HEASARC / CIAO / DS9 Spatial `REGION` Masks

```idris
import Data.FITS

saveAndTestMask : IO (Either String Bool)
saveAndTestMask = do
  let regs = [ MkFitsRegion (RegCircle 50.0 50.0 20.0) True 1
             , MkFitsRegion (RegCircle 50.0 50.0 5.0) False 1
             ]
  Right () <- writeRegionFile "acis_mask.fits" "Chandra ACIS" RegionPixels regs
    | Left err => pure (Left err)
  pure (Right (pointInRegions regs (60.0, 50.0)))
```

### 9. UVFITS Random Groups (`GROUPS = T`) Radio Visibilities

```idris
import Data.FITS

saveUvVisibilities : IO (Either String ())
saveUvVisibilities = do
  let jd0   = 2461000.5
      pDefs = standardUvParamDefs jd0
      grp   = MkRandomGroupItem [1.25e-7, -3.40e-7, 0.85e-7, encodeUvBaseline 1 2, jd0 + 0.01]
                                [1.42, -0.31, 1.0, 1.38, -0.29, 1.0]
      uvHdu = MkRandomGroupsHdu "3C 286" "VLA" "WIDAR" pDefs [3, 2, 1] [grp]
  writeRandomGroups "vla_vis.fits" uvHdu
```

---

## Exported `PSF_CATALOG` Schema (`TFIELDS = 22`, `NAXIS1 = 133` bytes)

| # | Column (`TTYPEn`) | `TFORMn` | Unit (`TUNITn`) | Description |
| :- | :--- | :--- | :--- | :--- |
| 1 | `SOURCE_ID` | `1J` | — | 1-based catalog source identifier |
| 2 | `GROUP_ID` | `1J` | — | Connected blend group identifier |
| 3 | `GROUP_SIZE` | `1J` | — | Number of stars fitted simultaneously in blend group |
| 4 | `X_CENTER` | `1D` | `pix` | 0-based fitted PSF X centroid coordinate |
| 5 | `Y_CENTER` | `1D` | `pix` | 0-based fitted PSF Y centroid coordinate |
| 6 | `X_ERR` | `1D` | `pix` | $1\sigma$ X centroid uncertainty from covariance diagonal |
| 7 | `Y_ERR` | `1D` | `pix` | $1\sigma$ Y centroid uncertainty from covariance diagonal |
| 8 | `RA` | `1D` | `deg` | ICRS Right Ascension (`NaN` if no WCS) |
| 9 | `DEC` | `1D` | `deg` | ICRS Declination (`NaN` if no WCS) |
| 10 | `GLON` | `1D` | `deg` | Galactic Longitude $l$ (`NaN` if no WCS) |
| 11 | `GLAT` | `1D` | `deg` | Galactic Latitude $b$ (`NaN` if no WCS) |
| 12 | `ELON` | `1D` | `deg` | J2000 Ecliptic Longitude $\lambda$ (`NaN` if no WCS) |
| 13 | `ELAT` | `1D` | `deg` | J2000 Ecliptic Latitude $\beta$ (`NaN` if no WCS) |
| 14 | `AMPLITUDE` | `1E` | `adu` | Fitted 2D Gaussian PSF peak height |
| 15 | `AMP_ERR` | `1E` | `adu` | $1\sigma$ PSF peak amplitude uncertainty |
| 16 | `SKY_BG` | `1E` | `adu` | Jointly fitted local sky pedestal background |
| 17 | `PSF_FLUX` | `1D` | `adu` | Total integrated 2D Gaussian PSF flux ($2\pi\sigma^2 A$) |
| 18 | `PSF_FLUX_ERR` | `1D` | `adu` | $1\sigma$ integrated PSF flux uncertainty |
| 19 | `SNR` | `1E` | — | Signal-to-noise ratio (`PSF_FLUX / PSF_FLUX_ERR`) |
| 20 | `INST_MAG` | `1E` | `mag` | Instrumental magnitude (`NaN` if `PSF_FLUX <= 0`) |
| 21 | `MAG_ERR` | `1E` | `mag` | $1\sigma$ magnitude uncertainty (`NaN` if `PSF_FLUX <= 0`) |
| 22 | `CHI2_RED` | `1E` | — | Reduced $\chi^2_\nu$ goodness-of-fit for the blend group |

---

## License

MIT

### 30 Nov 2026 by Oleg G.Kapranov
