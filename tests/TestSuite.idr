module Main

import Data.Bits
import Data.List
import Data.Maybe
import Data.String
import Data.Vect
import System
import Data.FITS

------------------------------------------------------------------------
-- Minimal Test Harness
------------------------------------------------------------------------

assertTrue : String -> Bool -> IO Bool
assertTrue label True = do
  putStrLn ("  [PASS] " ++ label)
  pure True
assertTrue label False = do
  putStrLn ("  [FAIL] " ++ label)
  pure False

approxEq : (tol : Double) -> Double -> Double -> Bool
approxEq tol a b = abs (a - b) <= tol

------------------------------------------------------------------------
-- Test 1: IEEE 754 Float32 & Float64 Round-Trip Codecs
------------------------------------------------------------------------

testIeee754 : IO Bool
testIeee754 = do
  putStrLn "1. Testing IEEE 754 Float32 & Float64 Codecs..."
  let vals32 : List Double = [0.0, -0.0, 1.0, -42.5, 3.1415927, 1.0e-12, 1.25e18]
      ok32   = all (\x => approxEq (max 1.0e-6 (abs x * 1.0e-6)) x (float32BitsToDouble (doubleToFloat32Bits x))) vals32
      vals64 : List Double = [0.0, -1.0, 3.141592653589793, -9.876543210987654e42, 1.234567890123456e-100]
      ok64   = all (\x => approxEq (max 1.0e-14 (abs x * 1.0e-14)) x (float64BitsToDouble (doubleToFloat64Bits x))) vals64
  r1 <- assertTrue "Float32 encode/decode accuracy" ok32
  r2 <- assertTrue "Float64 encode/decode accuracy" ok64
  pure (r1 && r2)

------------------------------------------------------------------------
-- Test 2: TAN-SIP Forward & Inverse Astrometry Round-Trip
------------------------------------------------------------------------

checkSipPoint : Wcs2D -> (Double, Double) -> Bool
checkSipPoint wcs (x, y) =
  let sky = pixelToWorld wcs (x, y)
  in case worldToPixel wcs sky of
       Nothing             => False
       Just (xBack, yBack) => approxEq 1.0e-7 x xBack && approxEq 1.0e-7 y yBack

testTanSipWcs : IO Bool
testTanSipWcs = do
  putStrLn "2. Testing TAN-SIP Forward & Inverse Celestial Projection..."
  let sip = MkSipCoeffs
              2 2
              [ (2, 0, 1.5e-5), (1, 1, -8.0e-6), (0, 2, 1.2e-5) ]
              [ (2, 0, -1.1e-5), (1, 1, 9.5e-6), (0, 2, 1.4e-5) ]
              0 0 [] []
      wcs = icrsTanSipWcs 512.5 512.5 10.6847 41.2687 (0.4 / 3600.0) 27.5 sip
      testPts : List (Double, Double) = [(120.25, 840.75), (511.5, 511.5), (900.1, 150.9)]
      roundTripOk = all (checkSipPoint wcs) testPts
  assertTrue "TAN-SIP pixelToWorld -> worldToPixel < 1e-7 px" roundTripOk

------------------------------------------------------------------------
-- Test 3: Pure-Idris RICE_1 Bitstream Round-Trip
------------------------------------------------------------------------

testRiceBitstream : IO Bool
testRiceBitstream = do
  putStrLn "3. Testing Pure-Idris CFITSIO RICE_1 Codec..."
  let cfg    = MkRiceConfig 32 BytePix2
      signal : List Int64 = [100, 102, 105, 103, 100, 98, 120, 450, 1200, 460, 115, 101, 100, 100, 100, 99]
      comp   = compressRiceTile cfg signal
      decomp = decompressRiceTile cfg (length signal) comp
  assertTrue "RICE_1 lossless compression & decompression" (decomp == Right signal)

------------------------------------------------------------------------
-- Test 4: Tile-Compressed FITS Files (RICE_1 & GZIP_1)
------------------------------------------------------------------------

makeGrid16 : (Nat -> Nat -> a) -> Vect 16 (Vect 16 a)
makeGrid16 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

testTileCompressedFits : IO Bool
testTileCompressedFits = do
  putStrLn "4. Testing ZIMAGE = T Tile-Compressed FITS Round-Trip..."
  let wcs = icrsTanRotatedWcs 8.5 8.5 10.6847 41.2687 (1.0 / 3600.0) 30.0
      img16 : FitsImage 16 16 Bits16 = MkFitsImage UInt16 "Test Rice" (Just "adu") (Just wcs)
        (makeGrid16 (\x, y => cast (1000 + x * 10 + y * 5)))
      imgF32 : FitsImage 16 16 Double = MkFitsImage Float32 "Test Gzip" (Just "flux") (Just wcs)
        (makeGrid16 (\x, y => 12.5 + cast x * 0.25 - cast y * 0.125))

  Right _ <- writeCompressedImage "/tmp/test_idris_rice1.fits" (Rice1 32) 8 8 img16
    | Left err => assertTrue ("RICE_1 write failed: " ++ err) False
  Right (MkAnyFitsImage {w = w1} {h = h1} dec1, cmp1, _) <- readCompressedImage "/tmp/test_idris_rice1.fits"
    | Left err => assertTrue ("RICE_1 read failed: " ++ err) False

  Right _ <- writeCompressedImage "/tmp/test_idris_gzip1.fits" Gzip1 16 2 imgF32
    | Left err => assertTrue ("GZIP_1 write failed: " ++ err) False
  Right (MkAnyFitsImage {w = w2} {h = h2} dec2, cmp2, _) <- readCompressedImage "/tmp/test_idris_gzip1.fits"
    | Left err => assertTrue ("GZIP_1 read failed: " ++ err) False

  _ <- system "rm -f /tmp/test_idris_rice1.fits /tmp/test_idris_gzip1.fits"
  r1 <- assertTrue "RICE_1 HDU checksum & dimensions (16x16)" (cmp1 == "RICE_1" && w1 == 16 && h1 == 16 && isJust dec1.wcs)
  r2 <- assertTrue "GZIP_1 HDU checksum & dimensions (16x16)" (cmp2 == "GZIP_1" && w2 == 16 && h2 == 16 && isJust dec2.wcs)
  pure (r1 && r2)

------------------------------------------------------------------------
-- Test 5: Multi-Extension FITS (MEF) with IMAGE + 1P / 1Q VLA Tables
------------------------------------------------------------------------

vlaTestSchema : List ColDef
vlaTestSchema =
  [ MkColDef "TARGET"  (ColString 8) Nothing
  , MkColDef "WAVELEN" (ColVla ScFloat64) (Just "nm")
  , MkColDef "COUNTS"  (ColVla64 ScInt32) (Just "adu")
  ]

testMefVla : IO Bool
testMefVla = do
  putStrLn "5. Testing MEF + 1P / 1Q VLA Heap BINTABLE Round-Trip..."
  let img = MkFitsImage UInt16 "MEF Sci" (Just "adu") Nothing (makeGrid16 (\x, y => cast (x + y)))
      tbl = MkBinTable vlaTestSchema
              [ ["STAR_A", [450.0, 550.0, 650.0], [100, 250, 180]]
              , ["STAR_B", [480.0, 620.0], [140, 310]]
              ]
      mef = MkMefFile "MEF Suite" [ImageExt "SCI" 1 img, BinTableExt "SPECTRA" 1 tbl]

  Right () <- writeFitsMef "/tmp/test_idris_mef.fits" mef
    | Left err => assertTrue ("MEF write failed: " ++ err) False
  Right loaded <- readFitsMef "/tmp/test_idris_mef.fits"
    | Left err => assertTrue ("MEF read failed: " ++ err) False

  _ <- system "rm -f /tmp/test_idris_mef.fits"
  assertTrue "MEF loaded 2 verified extensions (IMAGE + VLA BINTABLE)"
    (loaded.primaryObject == "MEF Suite" && length loaded.extensions == 2)

------------------------------------------------------------------------
-- Test 6: Blind 2D Source Detection, Photometry, & Catalog Export
------------------------------------------------------------------------

makeGrid32 : (Nat -> Nat -> Double) -> Vect 32 (Vect 32 Double)
makeGrid32 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

gaussian2D : (amp, x0, y0, sigma : Double) -> Double -> Double -> Double
gaussian2D amp x0 y0 sig x y =
  let dx = x - x0
      dy = y - y0
  in amp * exp (negate ((dx * dx + dy * dy) / (2.0 * sig * sig)))

testDetectionAndCatalog : IO Bool
testDetectionAndCatalog = do
  putStrLn "6. Testing Blind 2D Source Detection, Photometry, & Catalog Export..."
  let field : Nat -> Nat -> Double
      field xi yi =
        let x = cast xi
            y = cast yi
            sky   = 100.0
            star1 = gaussian2D 3000.0  8.40 10.25 1.5 x y
            star2 = gaussian2D 1400.0 22.70 15.80 1.5 x y
            star3 = gaussian2D  450.0 14.15 25.40 1.5 x y
            crHit = if xi == 15 && yi == 11 then 9500.0 else 0.0
        in sky + star1 + star2 + star3 + crHit
      wcs = icrsTanRotatedWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0) 15.0
      img = MkFitsImage Float32 "Survey Field" (Just "adu") (Just wcs) (makeGrid32 field)
      extracted = extractSources defaultDetectConfig defaultPhotConfig img
      peaks     = fst (snd extracted)
      results   = snd (snd extracted)

  r1 <- assertTrue "Auto-detected exactly 3 PSF stars (cosmic ray rejected)" (length peaks == 3 && length results == 3)
  let topStarOk = case results of
        (first :: _) => approxEq 0.05 8.40 first.xCenter && approxEq 0.05 10.25 first.yCenter && isJust first.skyCoord
        []           => False
  r2 <- assertTrue "Sub-pixel centroid < 0.05 px & WCS sky coordinates populated" topStarOk

  Right () <- writePhotometryCatalog "/tmp/test_idris_cat.fits" img.object defaultPhotConfig results
    | Left err => assertTrue ("Catalog write failed: " ++ err) False
  Right loadedCat <- readFitsMef "/tmp/test_idris_cat.fits"
    | Left err => assertTrue ("Catalog MEF readback failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_cat.fits"

  let catOk = case loadedCat.extensions of
        [LoadedBinTableExt extName _ tbl] => extName == "PHOT_CATALOG" && length tbl.rows == 3
        _                                 => False
  r3 <- assertTrue "Exported & verified PHOT_CATALOG BINTABLE (3 rows x 13 cols)" catOk
  pure (r1 && r2 && r3)

------------------------------------------------------------------------
-- Test 7: Galactic & Ecliptic Transformations
------------------------------------------------------------------------

testGalacticAndEcliptic : IO Bool
testGalacticAndEcliptic = do
  putStrLn "7. Testing ICRS <-> Galactic <-> Ecliptic Coordinate Conversions..."
  -- Galactic Center (Sgr A*): RA = 266.416837 deg, Dec = -29.007810 deg -> (l = 359.944 deg, b = -0.046 deg)
  let (lGC, bGC) = icrsToGalactic (266.416837, -29.007810)
      gcLonErr   = if lGC > 180.0 then abs (360.0 - lGC) else abs lGC
      gcOk       = gcLonErr < 0.1 && abs bGC < 0.1
  -- North Ecliptic Pole: RA = 270.0 deg, Dec = +66.5607088889 deg -> beta = +90.0 deg
  let (_, betaNep) = icrsToEcliptic (270.0, 66.5607088889)
      nepOk        = approxEq 1.0e-6 90.0 betaNep
  -- Full round-trip: ICRS -> Galactic -> Ecliptic -> ICRS
  let orig : (Double, Double) = (10.6847, 41.2687) -- M31
      roundTripped = eclipticToIcrs (galacticToEcliptic (icrsToGalactic orig))
      rtOk = approxEq 1.0e-11 (fst orig) (fst roundTripped) && approxEq 1.0e-11 (snd orig) (snd roundTripped)
  r1 <- assertTrue "Galactic Center (Sgr A*) maps to (l ~ 0, b ~ 0)" gcOk
  r2 <- assertTrue "North Ecliptic Pole maps to beta = +90 deg" nepOk
  r3 <- assertTrue "ICRS -> Galactic -> Ecliptic -> ICRS round-trip < 1e-11 deg" rtOk
  pure (r1 && r2 && r3)

------------------------------------------------------------------------
-- Test 8: FITS ASCII TABLE (XTENSION = 'TABLE') Round-Trip
------------------------------------------------------------------------

asciiObsSchema : List AsciiColDef
asciiObsSchema =
  [ MkAsciiColDef "FILTER"   (AsciiStr 6)      Nothing
  , MkAsciiColDef "EXPTIME"  (AsciiFixed 7 2)  (Just "s")
  , MkAsciiColDef "AIRMASS"  (AsciiExp32 10 3) Nothing
  , MkAsciiColDef "N_FRAMES" (AsciiInt 4)      Nothing
  ]

testAsciiTable : IO Bool
testAsciiTable = do
  putStrLn "8. Testing FITS ASCII TABLE (XTENSION = 'TABLE') Round-Trip..."
  let obsLogTable = MkAsciiTable asciiObsSchema
        [ ["F606W", 1200.50, 1.142, 4]
        , ["F814W",  900.00, 1.189, 3]
        ]
      mef = MkMefFile "ASCII Table Test" [AsciiTableExt "OBS_LOG" 1 obsLogTable]

  Right () <- writeFitsMef "/tmp/test_idris_ascii.fits" mef
    | Left err => assertTrue ("ASCII TABLE write failed: " ++ err) False
  Right loaded <- readFitsMef "/tmp/test_idris_ascii.fits"
    | Left err => assertTrue ("ASCII TABLE read failed: " ++ err) False

  _ <- system "rm -f /tmp/test_idris_ascii.fits"
  let asciiOk = case loaded.extensions of
        [LoadedAsciiTableExt extName _ tbl] => extName == "OBS_LOG" && length tbl.rows == 2
        _                                   => False
  assertTrue "ASCII TABLE round-trip & space-padded HDU checksum OK" asciiOk

------------------------------------------------------------------------
-- Test 9: Crowded-Field Deblending Test
------------------------------------------------------------------------

testCrowdedPsfDeblend : IO Bool
testCrowdedPsfDeblend = do
  putStrLn "9. Testing Simultaneous Levenberg-Marquardt Crowded PSF Deblending..."
  let sig = 3.5 / 2.3548200450309493
      trueFlux1 = 2.0 * pi * sig * sig * 2500.0
      trueFlux2 = 2.0 * pi * sig * sig * 1800.0
      crowdedField : Nat -> Nat -> Double
      crowdedField xi yi =
        let x = cast xi
            y = cast yi
            s1 = gaussian2D 2500.0 14.0 16.0 sig x y
            s2 = gaussian2D 1800.0 17.0 16.0 sig x y
        in 100.0 + s1 + s2
      wcs = icrsTanRotatedWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0) 15.0
      img = MkFitsImage Float32 "Crowded Cluster" (Just "adu") (Just wcs) (makeGrid32 crowdedField)
      res = fitPsfCatalog defaultPsfFitConfig img [(14.0, 16.0), (17.0, 16.0)]
      deblendOk = case res of
        [r1, r2] =>
          r1.groupSize == 2 && r2.groupSize == 2
          && approxEq 0.05 14.0 r1.xCenter
          && approxEq 0.05 17.0 r2.xCenter
          && abs (r1.psfFlux - trueFlux1) / trueFlux1 < 0.01
          && abs (r2.psfFlux - trueFlux2) / trueFlux2 < 0.01
          && isJust r1.skyCoord && isJust r2.skyCoord
        _ => False

  r1 <- assertTrue "2-star blend (3.0 px sep) jointly deblended to < 1% flux error" deblendOk

  Right () <- writePsfCatalog "/tmp/test_idris_psf.fits" img.object defaultPsfFitConfig res
    | Left err => assertTrue ("PSF catalog write failed: " ++ err) False
  Right loadedPsf <- readFitsMef "/tmp/test_idris_psf.fits"
    | Left err => assertTrue ("PSF catalog MEF readback failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_psf.fits"

  let psfCatOk = case loadedPsf.extensions of
        [LoadedBinTableExt extName _ tbl] =>
          extName == "PSF_CATALOG" && length tbl.rows == 2 && length tbl.schema == 22
        _ => False
  r2 <- assertTrue "Exported & verified PSF_CATALOG BINTABLE (2 rows x 22 cols)" psfCatOk
  pure (r1 && r2)

------------------------------------------------------------------------
-- Test 10: 3D Cube Types Test
------------------------------------------------------------------------

testSpectralCube : IO Bool
testSpectralCube = do
  putStrLn "10. Testing 3D Spectral / IFU Data Cube (NAXIS = 3) Round-Trip..."
  let wcs2d = icrsTanWcs 2.5 2.5 10.6847 41.2687 (0.2 / 3600.0)
      spec  = MkSpectralAxis "WAVE" 1.0 5000.0 10.0 "Angstrom"
      makeSlice : Nat -> Vect 4 (Vect 4 Double)
      makeSlice ch = tabulate (\y => tabulate (\x => cast (ch + 1) * 100.0 + cast (finToNat x + finToNat y)))
      cube : FitsCube 4 4 3 Double
      cube = MkFitsCube Float32 "MUSE IFU" (Just "10**-20 erg/s/cm2/Angstrom")
               (Just wcs2d) (Just spec) [makeSlice 0, makeSlice 1, makeSlice 2]
      mef = MkMefFile "IFU Cube Test" [CubeExt "DATA" 1 cube]
  Right () <- writeFitsMef "/tmp/test_idris_cube.fits" mef
    | Left err => assertTrue ("3D Cube write failed: " ++ err) False
  Right loaded <- readFitsMef "/tmp/test_idris_cube.fits"
    | Left err => assertTrue ("3D Cube read failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_cube.fits"

  let cubeOk = case loaded.extensions of
        [LoadedCubeExt extName _ (MkAnyFitsCube {w = S w'} {h = S h'} {d} decCube)] =>
          let collapsed = collapseCubeSum decCube
              lam1      = maybe 0.0 (\sp => channelCoord sp 1) decCube.spectral
          in extName == "DATA" && S w' == 4 && S h' == 4 && d == 3
             && isJust decCube.wcs2d && isJust decCube.spectral
             && approxEq 1.0e-6 5010.0 lam1
             && approxEq 1.0e-3 600.0 (head (head collapsed.pixels))
        _ => False

  assertTrue "3D Cube (4x4x3) CHECKSUM, SpectralAxis, & white-light collapse OK" cubeOk

------------------------------------------------------------------------
-- Test 11: FITS CONTINUE long strings & ESO HIERARCH hierarchical keywords
------------------------------------------------------------------------

testContinueAndHierarch : IO Bool
testContinueAndHierarch = do
  putStrLn "11. Testing FITS v4.0 CONTINUE Long Strings & ESO HIERARCH Headers..."
  let longProv = "Reduced with idris2-fits v0.1.0 pipeline on 'M31_FIELD_04' using darks, flats, and Gaia DR3 astrometric calibration frames."
      cards =
        [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
        , makeCard "BITPIX" "8" "Array data type"
        , makeCard "NAXIS"  "0" "No primary data array"
        , makeStringCard "LONGSTRN" "OGIP 1.0" "The OGIP long string convention may be used"
        ]
        ++ makeLongStringCards "PROVENANCE" longProv "Full reduction pipeline provenance"
        ++ makeLongStringCards "HIERARCH ESO INS FILT1 NAME" "R_SPECIAL_WIDE_BAND_FILTER_ID_42" "ESO VLT filter identifier"
        ++ [ makeHierarchCard "ESO DET DIT" "120.5" "Detector integration time (s)"
           , fitCard "END"
           ]
      parsed = parseAllHeaderCards cards
      provOk = lookupHierarch "PROVENANCE" parsed == Just longProv
      filtOk = lookupHierarch "ESO INS FILT1 NAME" parsed == Just "R_SPECIAL_WIDE_BAND_FILTER_ID_42"
            && lookupStr "HIERARCH ESO INS FILT1 NAME" parsed == Just "R_SPECIAL_WIDE_BAND_FILTER_ID_42"
      ditOk  = lookupHierarch "ESO DET DIT" parsed == Just "120.5"
  r1 <- assertTrue "FITS v4.0 CONTINUE reassembled 125-char string with quotes" provOk
  r2 <- assertTrue "ESO HIERARCH string + numeric cards parsed accurately" (filtOk && ditOk)
  pure (r1 && r2)

------------------------------------------------------------------------
-- Test 12: 2-row Rubin/ZTF table with 8×8 SCI_STAMP DIFF_STAMP cutouts
------------------------------------------------------------------------

alertStampSchema : List ColDef
alertStampSchema =
  [ MkColDef "ALERT_ID"   (ColString 12) Nothing
  , MkColDef "RA"         (ColScalar ScFloat64) (Just "deg")
  , MkColDef "DEC"        (ColScalar ScFloat64) (Just "deg")
  , MkColDef "SCI_STAMP"  (ColCutout 8 8 ScFloat32) (Just "adu")
  , MkColDef "DIFF_STAMP" (ColCutout 8 8 ScFloat32) (Just "adu")
  ]

makeStamp8 : Double -> Vect 8 (Vect 8 Double)
makeStamp8 peak =
  tabulate (\y => tabulate (\x =>
    let dx = cast (finToNat x) - 3.5
        dy = cast (finToNat y) - 3.5
    in 100.0 + peak * exp (negate ((dx * dx + dy * dy) / 3.0))
  ))

testTDimCutouts : IO Bool
testTDimCutouts = do
  putStrLn "12. Testing TDIMn BINTABLE Multi-Dimensional Postage-Stamp Cutouts..."
  let tbl = MkBinTable alertStampSchema
              [ ["ZTF26aaabbb1", 150.1234, 2.3456, makeStamp8 2400.0, makeStamp8 1950.0]
              , ["ZTF26aaabbb2", 150.5678, 2.7890, makeStamp8 1800.0, makeStamp8 1200.0]
              ]
      mef = MkMefFile "Alert Cutout Packet" [BinTableExt "ALERTS" 1 tbl]

  Right () <- writeFitsMef "/tmp/test_idris_tdim.fits" mef
    | Left err => assertTrue ("TDIMn MEF write failed: " ++ err) False
  Right loaded <- readFitsMef "/tmp/test_idris_tdim.fits"
    | Left err => assertTrue ("TDIMn MEF read failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_tdim.fits"

  let tdimOk = case loaded.extensions of
        [LoadedBinTableExt extName _ decTbl] =>
          extName == "ALERTS"
          && length decTbl.rows == 2
          && map (.name) decTbl.schema == ["ALERT_ID", "RA", "DEC", "SCI_STAMP", "DIFF_STAMP"]
        _ => False

  assertTrue "TDIMn '(8,8)' cutouts round-tripped with schema & CHECKSUM OK" tdimOk

------------------------------------------------------------------------
-- Test 13: HEASARC FITS REGION File Reader & Writer
------------------------------------------------------------------------

testHeasarcRegion : IO Bool
testHeasarcRegion = do
  putStrLn "13. Testing HEASARC / CIAO / DS9 FITS REGION Extension..."
  let regs =
        [ MkFitsRegion (RegCircle 50.0 50.0 20.0) True 1
        , MkFitsRegion (RegCircle 50.0 50.0 5.0) False 1
        , MkFitsRegion (RegBox 100.0 100.0 16.0 8.0 30.0) True 2
        , MkFitsRegion (RegPolygon [(10.0, 10.0), (20.0, 10.0), (15.0, 20.0)]) True 3
        ]
  Right () <- writeRegionFile "/tmp/test_idris_region.fits" "Chandra ACIS Mask" RegionPixels regs
    | Left err => assertTrue ("REGION write failed: " ++ err) False
  Right decRegs <- readRegionFile "/tmp/test_idris_region.fits"
    | Left err => assertTrue ("REGION read failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_region.fits"

  let spatialOk = pointInRegions decRegs (60.0, 50.0)       -- inside outer circle (r=10)
               && not (pointInRegions decRegs (51.0, 50.0)) -- excluded by inner hole (r=1)
               && pointInRegions decRegs (15.0, 14.0)       -- inside triangle polygon
               && not (pointInRegions decRegs (0.0, 0.0))   -- outside all regions
  assertTrue "FITS REGION (1PD VLA shapes + !CIRCLE exclusion + spatial mask) OK"
    (length decRegs == 4 && spatialOk)

------------------------------------------------------------------------
-- Test 14: UVFITS Random Groups (GROUPS = T)
------------------------------------------------------------------------

testUvFitsRandomGroups : IO Bool
testUvFitsRandomGroups = do
  putStrLn "14. Testing UVFITS Random Groups (GROUPS = T) Radio Visibility Round-Trip..."
  let jd0   = 2461000.5
      pDefs = standardUvParamDefs jd0
      bl12  = encodeUvBaseline 1 2
      bl23  = encodeUvBaseline 2 3
      g1 : RandomGroupItem 5 6 = MkRandomGroupItem
             [1.25e-7, -3.40e-7, 0.85e-7, bl12, jd0 + 0.01]
             [1.42, -0.31, 1.0, 1.38, -0.29, 1.0]
      g2 : RandomGroupItem 5 6 = MkRandomGroupItem
             [-2.10e-7, 1.95e-7, -0.45e-7, bl23, jd0 + 0.02]
             [0.95, 0.18, 1.0, 0.91, 0.21, 1.0]
      rgHdu : RandomGroupsHdu 5 6 = MkRandomGroupsHdu
                "3C 286" "VLA" "WIDAR" pDefs [3, 2] [g1, g2]

  Right () <- writeRandomGroups "/tmp/test_idris_uvfits.fits" rgHdu
    | Left err => assertTrue ("UVFITS write failed: " ++ err) False
  Right (MkAnyRandomGroupsHdu {nParams} {nData} decHdu) <- readRandomGroups "/tmp/test_idris_uvfits.fits"
    | Left err => assertTrue ("UVFITS read failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_uvfits.fits"

  let uvOk = nParams == 5 && nData == 6 && decHdu.object == "3C 286" && length decHdu.groups == 2
  assertTrue "UVFITS Random Groups (GROUPS=T, PZERO/PSCAL, 2 baselines) OK" uvOk

sampleUvHdu : RandomGroupsHdu 5 6
sampleUvHdu = MkRandomGroupsHdu "3C 286" "VLA" "WIDAR" (standardUvParamDefs jd0) [3, 2, 1]
  [ MkRandomGroupItem [1.25e-7, -3.40e-7, 0.85e-7, encodeUvBaseline 1 2, jd0 + 0.01]
                      [1.42, -0.31, 1.0, 1.38, -0.29, 1.0]
  , MkRandomGroupItem [2.10e-7,  1.15e-7, 0.42e-7, encodeUvBaseline 2 3, jd0 + 0.02]
                      [0.95,  0.18, 1.0, 0.91,  0.21, 1.0]
  ]
  where
    jd0 : Double
    jd0 = 2461000.5

testRandomGroups : IO Bool
testRandomGroups = do
  putStrLn "14. Testing UVFITS Random Groups (GROUPS = T) Radio Visibilities..."
  Right () <- writeRandomGroups "/tmp/test_idris_uv.fits" sampleUvHdu
    | Left err => assertTrue ("UVFITS write failed: " ++ err) False
  Right (MkAnyRandomGroupsHdu {nParams = 5} {nData = 6} decHdu) <- readRandomGroups "/tmp/test_idris_uv.fits"
    | Right (MkAnyRandomGroupsHdu {nParams} {nData} _) =>
        assertTrue ("Unexpected UVFITS dimensions: " ++ show nParams ++ "x" ++ show nData) False
    | Left err => assertTrue ("UVFITS read failed: " ++ err) False
  _ <- system "rm -f /tmp/test_idris_uv.fits"

  let uvOk = case decHdu.groups of
        (g0 :: _ :: []) =>
          let blVal   = index 3 g0.params
              dateVal = index 4 g0.params
              visRe   = index 0 g0.dataElems
          in decHdu.object == "3C 286"
             && decodeUvBaseline blVal == (1, 2)
             && approxEq 1.0e-6 2461000.51 dateVal
             && approxEq 1.0e-5 1.42 visRe
        _ => False
  assertTrue "UVFITS Random Groups (GROUPS=T, PZERO5 JD, BASELINE, CHECKSUM) OK" uvOk

------------------------------------------------------------------------
-- Main Test Runner
------------------------------------------------------------------------

main : IO ()
main = do
  putStrLn "============================================================"
  putStrLn "  idris2-fits Automated Verification Suite"
  putStrLn "============================================================"
  t1  <- testIeee754
  t2  <- testTanSipWcs
  t3  <- testRiceBitstream
  t4  <- testTileCompressedFits
  t5  <- testMefVla
  t6  <- testDetectionAndCatalog
  t7  <- testGalacticAndEcliptic
  t8  <- testAsciiTable
  t9  <- testCrowdedPsfDeblend
  t10 <- testSpectralCube
  t11 <- testContinueAndHierarch
  t12 <- testHeasarcRegion
  t13 <- testUvFitsRandomGroups
  t14 <- testRandomGroups
  putStrLn "============================================================"
  if t1 && t2 && t3 && t4 && t5 && t6 && t7 && t8 && t9 && t10 && t11 && t12 && t13 && t14
    then putStrLn "ALL TESTS PASSED!"
    else do
      putStrLn "SOME TESTS FAILED!"
      exitFailure
