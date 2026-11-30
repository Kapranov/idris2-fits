module Data.FITS.Photometry

import Data.Bits
import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.Vect
import System.File
import System.File.Buffer
import Data.FITS.Types
import Data.FITS.AsciiTable
import Data.FITS.Binary
import Data.FITS.Checksum
import Data.FITS.WCS

------------------------------------------------------------------------
-- 1. Sky Statistics & Sigma-Clipped Sampling
------------------------------------------------------------------------

public export
record SkyStats where
  constructor MkSkyStats
  skyMean    : Double
  skyMedian  : Double
  skyStdDev  : Double
  nSkyPixels : Nat

public export
sampleStats : List Double -> (Double, Double, Double)
sampleStats [] = (0.0, 0.0, 0.0)
sampleStats xs =
  let sorted = sort xs
      n      : Double = cast (length sorted)
      meanV  = foldl (+) 0.0 sorted / n
      varSum = foldl (\acc, v => let d = v - meanV in acc + d * d) 0.0 sorted
      stdV   = if n > 1.0 then sqrt (varSum / (n - 1.0)) else 0.0
      medV   = medianSorted sorted
  in (meanV, medV, stdV)
  where
    medianSorted : List Double -> Double
    medianSorted [] = 0.0
    medianSorted ys =
      let len = length ys
          mid = div len 2
      in if mod len 2 == 1
           then fromMaybe 0.0 (head' (drop mid ys))
           else
             let a = fromMaybe 0.0 (head' (drop (minus mid 1) ys))
                 b = fromMaybe 0.0 (head' (drop mid ys))
             in (a + b) / 2.0

public export
sigmaClipSamples : (iters : Nat) -> (kappa : Double) -> List Double -> SkyStats
sigmaClipSamples Z _ xs =
  let (m, med, s) = sampleStats xs
  in MkSkyStats m med s (length xs)
sigmaClipSamples (S k) kappa xs =
  let (m, med, s) = sampleStats xs
  in if s <= 0.0 || length xs <= 3
       then MkSkyStats m med s (length xs)
       else
         let lo = med - kappa * s
             hi = med + kappa * s
             kept = filter (\v => v >= lo && v <= hi) xs
         in if length kept == length xs
              then MkSkyStats m med s (length xs)
              else sigmaClipSamples k kappa kept

------------------------------------------------------------------------
-- 2. Automated 2D Source Detection (Sigma-Threshold PSF Peak Finder)
------------------------------------------------------------------------

public export
record DetectConfig where
  constructor MkDetectConfig
  thresholdSigma : Double
  fwhmPixels     : Double
  minSeparation  : Double
  edgeMargin     : Nat
  maxSharpness   : Double
  minSharpness   : Double

public export
defaultDetectConfig : DetectConfig
defaultDetectConfig = MkDetectConfig
  { thresholdSigma = 5.0
  , fwhmPixels     = 3.5
  , minSeparation  = 4.0
  , edgeMargin     = 2
  , maxSharpness   = 2.5
  , minSharpness   = 0.2
  }

public export
record DetectedPeak where
  constructor MkDetectedPeak
  xPeak      : Double
  yPeak      : Double
  peakFlux   : Double
  smoothFlux : Double
  detSnr     : Double
  sharpness  : Double

getPixelClamped : {w, h : Nat} -> Vect h (Vect w Double) -> Int -> Int -> Double
getPixelClamped {w = Z} _ _ _ = 0.0
getPixelClamped {h = Z} _ _ _ = 0.0
getPixelClamped {w = S w'} {h = S h'} grid xi yi =
  let cx : Nat = if xi < 0 then 0 else min w' (cast xi)
      cy : Nat = if yi < 0 then 0 else min h' (cast yi)
      row = case natToFin cy (S h') of
        Just rFin => index rFin grid
        Nothing   => head grid
  in case natToFin cx (S w') of
       Just cFin => index cFin row
       Nothing   => head row

gaussianKernel2D : (fwhm : Double) -> List (Int, Int, Double)
gaussianKernel2D fwhm =
  let sigma = max 0.5 (fwhm / 2.3548200450309493)
      rad   : Int = max 1 (cast (ceiling (1.5 * sigma)))
      offs  : List Int = [negate rad .. rad]
      raw   = [ (dx, dy, exp (negate (cast (dx * dx + dy * dy) / (2.0 * sigma * sigma))))
              | dy <- offs, dx <- offs ]
      norm  = foldl (\acc, (_, _, wt) => acc + wt) 0.0 raw
  in if norm <= 0.0
       then [(0, 0, 1.0)]
       else map (\(dx, dy, wt) => (dx, dy, wt / norm)) raw

convolveGrid2D : {w, h : Nat} -> List (Int, Int, Double) -> Vect h (Vect w Double) -> Vect h (Vect w Double)
convolveGrid2D kernel grid =
  tabulate (\yFin =>
    let yi : Int = cast (finToNat yFin)
    in tabulate (\xFin =>
         let xi : Int = cast (finToNat xFin)
         in foldl (\acc, (dx, dy, wt) => acc + wt * getPixelClamped grid (xi + dx) (yi + dy)) 0.0 kernel
       )
  )

isLocalMax8 : {w, h : Nat} -> Vect h (Vect w Double) -> Int -> Int -> Double -> Bool
isLocalMax8 smoothGrid xi yi centerVal =
  let offsets   : List Int = [-1, 0, 1]
      neighbors : List (Int, Int) = [ (xi + dx, yi + dy) | dy <- offsets, dx <- offsets, not (dx == 0 && dy == 0) ]
  in all (\(nx, ny) => centerVal > getPixelClamped smoothGrid nx ny) neighbors

insertPeakSorted : DetectedPeak -> List DetectedPeak -> List DetectedPeak
insertPeakSorted p [] = [p]
insertPeakSorted p (q :: qs) =
  if p.detSnr >= q.detSnr
    then p :: q :: qs
    else q :: insertPeakSorted p qs

sortPeaksDesc : List DetectedPeak -> List DetectedPeak
sortPeaksDesc = foldl (\acc, p => insertPeakSorted p acc) []

suppressClosePeaks : (minSep : Double) -> List DetectedPeak -> List DetectedPeak
suppressClosePeaks minSep sorted = go sorted []
  where
    minSep2 : Double
    minSep2 = minSep * minSep

    farFromAll : DetectedPeak -> List DetectedPeak -> Bool
    farFromAll cand accepted =
      all (\a =>
        let dx = cand.xPeak - a.xPeak
            dy = cand.yPeak - a.yPeak
        in dx * dx + dy * dy >= minSep2
      ) accepted

    go : List DetectedPeak -> List DetectedPeak -> List DetectedPeak
    go [] acc = reverse acc
    go (c :: cs) acc =
      if farFromAll c acc
        then go cs (c :: acc)
        else go cs acc

public export
detectSources : {w, h : Nat} -> DetectConfig -> FitsImage w h a -> (SkyStats, List DetectedPeak)
detectSources {w} {h} cfg img =
  let rawGrid    = toDoubleGrid img.format img.pixels
      flatRaw    = concatMap toList (toList rawGrid)
      globalSky  = sigmaClipSamples 5 3.0 flatRaw
      subGrid    = map (map (\v => v - globalSky.skyMedian)) rawGrid
      kernel     = gaussianKernel2D cfg.fwhmPixels
      smoothGrid = convolveGrid2D kernel subGrid
      kernelNorm = sqrt (foldl (\acc, (_, _, wt) => acc + wt * wt) 0.0 kernel)
      smoothRms  = max 1.0e-6 (globalSky.skyStdDev * kernelNorm)
      margin     = cfg.edgeMargin
      xMax       = minus w (S margin)
      yMax       = minus h (S margin)
      candidates =
        if w <= margin * 2 || h <= margin * 2
          then []
          else
            [ MkDetectedPeak (cast xi) (cast yi) rawSub smVal snr sharp
            | yi <- [margin .. yMax]
            , xi <- [margin .. xMax]
            , let xInt : Int = cast xi
            , let yInt : Int = cast yi
            , let smVal  = getPixelClamped smoothGrid xInt yInt
            , let snr    = smVal / smoothRms
            , snr >= cfg.thresholdSigma
            , isLocalMax8 smoothGrid xInt yInt smVal
            , let rawSub = getPixelClamped subGrid xInt yInt
            , let sharp  = if smVal > 0.0 then rawSub / smVal else 0.0
            , sharp >= cfg.minSharpness && sharp <= cfg.maxSharpness
            ]
      pruned = suppressClosePeaks cfg.minSeparation (sortPeaksDesc candidates)
  in (globalSky, pruned)

------------------------------------------------------------------------
-- 3. Sub-Pixel Circular Aperture Photometry & Annulus Subtraction
------------------------------------------------------------------------

public export
record PhotConfig where
  constructor MkPhotConfig
  rAperture  : Double
  rAnnulusIn : Double
  rAnnulusOut: Double
  gain       : Double
  zeroPoint  : Double
  sigmaClip  : Double
  clipIters  : Nat
  subSample  : Nat

public export
defaultPhotConfig : PhotConfig
defaultPhotConfig = MkPhotConfig 4.0 6.0 10.0 1.5 25.0 3.0 5 5

public export
record PhotometryResult where
  constructor MkPhotometryResult
  xCenter     : Double
  yCenter     : Double
  skyCoord    : Maybe (Double, Double)
  apertureSum : Double
  apertureArea: Double
  skyStats    : SkyStats
  netFlux     : Double
  fluxErr     : Double
  snr         : Double
  instMag     : Maybe Double
  magErr      : Maybe Double

indexedPixels : {w, h : Nat} -> Vect h (Vect w Double) -> List (Double, Double, Double)
indexedPixels grid =
  concatMap (\(rIdx, row) =>
    let y : Double = cast (finToNat rIdx)
    in map (\(cIdx, val) => (cast (finToNat cIdx), y, val)) (toList (zip range row))
  ) (toList (zip range grid))

pixelsInBox : (cx, cy, maxR : Double) -> List (Double, Double, Double) -> List (Double, Double, Double)
pixelsInBox cx cy maxR =
  filter (\(x, y, _) => abs (x - cx) <= maxR && abs (y - cy) <= maxR)

annulusSample : (cx, cy, rIn2, rOut2 : Double) -> (Double, Double, Double) -> Maybe Double
annulusSample cx cy rIn2 rOut2 (x, y, val) =
  let dx = x - cx
      dy = y - cy
      r2 = dx * dx + dy * dy
  in if r2 >= rIn2 && r2 <= rOut2 then Just val else Nothing

public export
estimateAnnulusSky : (cx, cy, rIn, rOut, kappa : Double) -> (clipIters : Nat)
                  -> List (Double, Double, Double) -> SkyStats
estimateAnnulusSky cx cy rIn rOut kappa iters boxPix =
  let rIn2  = rIn * rIn
      rOut2 = rOut * rOut
      annulusVals = mapMaybe (annulusSample cx cy rIn2 rOut2) boxPix
  in sigmaClipSamples iters kappa annulusVals

accumCentroid : (cx, cy, r2Max, skyMed : Double)
             -> (Double, Double, Double) -> (Double, Double, Double) -> (Double, Double, Double)
accumCentroid cx cy r2Max skyMed (wAcc, xAcc, yAcc) (x, y, val) =
  let dx = x - cx
      dy = y - cy
      w  = max 0.0 (val - skyMed)
  in if dx * dx + dy * dy <= r2Max
       then (wAcc + w, xAcc + w * x, yAcc + w * y)
       else (wAcc, xAcc, yAcc)

public export
centroid2D : (nIter : Nat) -> (boxRadius : Double) -> (xGuess, yGuess : Double)
          -> List (Double, Double, Double) -> (Double, Double)
centroid2D Z _ x y _ = (x, y)
centroid2D (S k) boxR cx cy allPix =
  let local = pixelsInBox cx cy (boxR + 1.0) allPix
      (_, skyMed, _) = sampleStats (map (\(_, _, v) => v) local)
      r2Max = boxR * boxR
      (sumW, sumWX, sumWY) = foldl (accumCentroid cx cy r2Max skyMed) (0.0, 0.0, 0.0) local
  in if sumW <= 0.0
       then (cx, cy)
       else
         let nextX = sumWX / sumW
             nextY = sumWY / sumW
         in if abs (nextX - cx) < 1.0e-5 && abs (nextY - cy) < 1.0e-5
              then (nextX, nextY)
              else centroid2D k boxR nextX nextY allPix

pixelApertureWeight : (subN : Nat) -> (cx, cy, rAp, px, py : Double) -> Double
pixelApertureWeight subN cx cy rAp px py =
  let dx = px - cx
      dy = py - cy
      dist = sqrt (dx * dx + dy * dy)
      halfDiag = 0.7071067811865476
  in if dist <= rAp - halfDiag
       then 1.0
       else if dist >= rAp + halfDiag
         then 0.0
         else
           let n : Nat = if subN == 0 then 1 else subN
               nf : Double = cast n
               rAp2 = rAp * rAp
               indices = [0 .. minus n 1]
               insideCount : Nat = length
                 [ (ix, iy)
                 | ix <- indices
                 , iy <- indices
                 , let sx = (px - 0.5) + (cast ix + 0.5) / nf
                 , let sy = (py - 0.5) + (cast iy + 0.5) / nf
                 , let sdx = sx - cx
                 , let sdy = sy - cy
                 , sdx * sdx + sdy * sdy <= rAp2
                 ]
           in cast insideCount / (nf * nf)

accumAperture : (subN : Nat) -> (cx, cy, rAp : Double)
             -> (Double, Double) -> (Double, Double, Double) -> (Double, Double)
accumAperture subN cx cy rAp (fAcc, aAcc) (px, py, val) =
  let wt = pixelApertureWeight subN cx cy rAp px py
  in (fAcc + wt * val, aAcc + wt)

public export
measureSource : {w, h : Nat} -> PhotConfig -> FitsImage w h a
             -> (xInit, yInit : Double) -> (recenter : Bool) -> PhotometryResult
measureSource cfg img xInit yInit recenter =
  let dGrid  = toDoubleGrid img.format img.pixels
      allPix = indexedPixels dGrid
      center : (Double, Double) = if recenter
                   then centroid2D 8 cfg.rAperture xInit yInit allPix
                   else (xInit, yInit)
      (cx, cy) = center
      maxBox = max cfg.rAperture cfg.rAnnulusOut + 2.0
      local  = pixelsInBox cx cy maxBox allPix
      sky    = estimateAnnulusSky cx cy cfg.rAnnulusIn cfg.rAnnulusOut cfg.sigmaClip cfg.clipIters local
      (apSum, apArea) = foldl (accumAperture cfg.subSample cx cy cfg.rAperture) (0.0, 0.0) local
      netFlux  = apSum - apArea * sky.skyMedian
      nSkyF    : Double = max 1.0 (cast sky.nSkyPixels)
      shotVar  = max 0.0 netFlux / max 1.0e-6 cfg.gain
      skyVar   = apArea * sky.skyStdDev * sky.skyStdDev * (1.0 + apArea / nSkyF)
      fluxErr  = sqrt (shotVar + skyVar)
      snr      = if fluxErr > 0.0 then netFlux / fluxErr else 0.0
      instMag  = if netFlux > 0.0
                   then Just (cfg.zeroPoint - 2.5 * (log netFlux / log 10.0))
                   else Nothing
      magErr   = if netFlux > 0.0 && fluxErr > 0.0
                   then Just (1.0857362047581294 * (fluxErr / netFlux))
                   else Nothing
      skyPos   = map (\wcsMeta => pixelToWorld wcsMeta (cx, cy)) img.wcs
  in MkPhotometryResult
       { xCenter      = cx
       , yCenter      = cy
       , skyCoord     = skyPos
       , apertureSum  = apSum
       , apertureArea = apArea
       , skyStats     = sky
       , netFlux      = netFlux
       , fluxErr      = fluxErr
       , snr          = snr
       , instMag      = instMag
       , magErr       = magErr
       }

public export
measureCatalog : {w, h : Nat} -> PhotConfig -> FitsImage w h a
              -> List (Double, Double) -> (recenter : Bool) -> List PhotometryResult
measureCatalog cfg img coords recenter =
  map (\(x, y) => measureSource cfg img x y recenter) coords

public export
extractSources : {w, h : Nat} -> DetectConfig -> PhotConfig -> FitsImage w h a
              -> (SkyStats, List DetectedPeak, List PhotometryResult)
extractSources detCfg photCfg img =
  let (globalSky, peaks) = detectSources detCfg img
      results = map (\pk => measureSource photCfg img pk.xPeak pk.yPeak True) peaks
  in (globalSky, peaks, results)

------------------------------------------------------------------------
-- 4. Photometry BINTABLE Schema & FITS Catalog Exporter
------------------------------------------------------------------------

public export
photometrySchema : List ColDef
photometrySchema =
  [ MkColDef "SOURCE_ID"  ColInt32   Nothing
  , MkColDef "X_CENTER"   ColFloat64 (Just "pix")
  , MkColDef "Y_CENTER"   ColFloat64 (Just "pix")
  , MkColDef "RA"         ColFloat64 (Just "deg")
  , MkColDef "DEC"        ColFloat64 (Just "deg")
  , MkColDef "GLON"       ColFloat64 (Just "deg")
  , MkColDef "GLAT"       ColFloat64 (Just "deg")
  , MkColDef "ELON"       ColFloat64 (Just "deg")
  , MkColDef "ELAT"       ColFloat64 (Just "deg")
  , MkColDef "SKY_MEDIAN" ColFloat32 (Just "adu/pix")
  , MkColDef "SKY_RMS"    ColFloat32 (Just "adu/pix")
  , MkColDef "NET_FLUX"   ColFloat64 (Just "adu")
  , MkColDef "FLUX_ERR"   ColFloat64 (Just "adu")
  , MkColDef "SNR"        ColFloat32 Nothing
  , MkColDef "INST_MAG"   ColFloat32 (Just "mag")
  , MkColDef "MAG_ERR"    ColFloat32 (Just "mag")
  , MkColDef "VALID"      ColBool    Nothing
  ]

fitsNan : Double
fitsNan = 0.0 / 0.0

public export
photometryResultToRow : Int32 -> PhotometryResult -> BinRow
  [ MkColDef "SOURCE_ID"  ColInt32   Nothing
  , MkColDef "X_CENTER"   ColFloat64 (Just "pix")
  , MkColDef "Y_CENTER"   ColFloat64 (Just "pix")
  , MkColDef "RA"         ColFloat64 (Just "deg")
  , MkColDef "DEC"        ColFloat64 (Just "deg")
  , MkColDef "GLON"       ColFloat64 (Just "deg")
  , MkColDef "GLAT"       ColFloat64 (Just "deg")
  , MkColDef "ELON"       ColFloat64 (Just "deg")
  , MkColDef "ELAT"       ColFloat64 (Just "deg")
  , MkColDef "SKY_MEDIAN" ColFloat32 (Just "adu/pix")
  , MkColDef "SKY_RMS"    ColFloat32 (Just "adu/pix")
  , MkColDef "NET_FLUX"   ColFloat64 (Just "adu")
  , MkColDef "FLUX_ERR"   ColFloat64 (Just "adu")
  , MkColDef "SNR"        ColFloat32 Nothing
  , MkColDef "INST_MAG"   ColFloat32 (Just "mag")
  , MkColDef "MAG_ERR"    ColFloat32 (Just "mag")
  , MkColDef "VALID"      ColBool    Nothing
  ]

photometryResultToRow srcId r =
  let eqPair : (Double, Double) = fromMaybe (fitsNan, fitsNan) r.skyCoord
      galPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToGalactic radec
        Nothing    => (fitsNan, fitsNan)
      eclPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToEcliptic radec
        Nothing    => (fitsNan, fitsNan)
      magVal    = fromMaybe fitsNan r.instMag
      magErrVal = fromMaybe fitsNan r.magErr
      isValid   = r.netFlux > 0.0
  in [ srcId
     , r.xCenter
     , r.yCenter
     , fst eqPair
     , snd eqPair
     , fst galPair
     , snd galPair
     , fst eclPair
     , snd eclPair
     , r.skyStats.skyMedian
     , r.skyStats.skyStdDev
     , r.netFlux
     , r.fluxErr
     , r.snr
     , magVal
     , magErrVal
     , isValid
     ]

public export
photometryToBinTable : List PhotometryResult -> BinTable
photometryToBinTable results =
  let numbered = zip [1 .. cast (length results)] results
      rows     = map (\(idx, r) => photometryResultToRow (cast idx) r) numbered
  in MkBinTable photometrySchema rows

buildPhotColCards : Nat -> List ColDef -> List String
buildPhotColCards _ [] = []
buildPhotColCards idx (c :: cs) =
  let nStr = show idx
      base = [ makeStringCard ("TTYPE" ++ nStr) c.name ("Column " ++ nStr ++ " name")
             , makeStringCard ("TFORM" ++ nStr) (tformCode c.fmt Nothing) ("Column " ++ nStr ++ " FITS format")
             ]
      uCard = case c.unit of
        Just u  => [ makeStringCard ("TUNIT" ++ nStr) u ("Column " ++ nStr ++ " physical unit") ]
        Nothing => []
  in base ++ uCard ++ buildPhotColCards (S idx) cs

createPhotCatalogBuffer : BinTable -> IO (Maybe (Buffer, Int))
createPhotCatalogBuffer tbl = do
  let rWidth   = rowByteWidth tbl.schema
      nRows    : Int = cast (length tbl.rows)
      rawBytes = rWidth * nRows
      totalLen = paddedSize rawBytes
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. totalLen - 1]
  _ <- writeRows totalLen 0 tbl.rows buf
  pure (Just (buf, totalLen))
  where
    writeRows : Int -> Int -> List (BinRow tbl.schema) -> Buffer -> IO Int
    writeRows _ off [] _ = pure off
    writeRows heapBase off (r :: rs) buf = do
      (nextOff, _) <- writeBinRowVlaBE buf heapBase off 0 r
      writeRows heapBase nextOff rs buf

public export
writePhotometryCatalog : String -> (objectName : String) -> PhotConfig -> List PhotometryResult -> IO (Either String ())
writePhotometryCatalog filename objectName cfg results = do
  let tbl = photometryToBinTable results
  Just (tblBuf, dataBytes) <- createPhotCatalogBuffer tbl
    | Nothing => pure (Left "Failed to allocate photometry catalog buffer")

  Right file <- openFile filename WriteTruncate
    | Left err => pure (Left ("Error opening file: " ++ show err))

  let mkPrimary = \ds, cs =>
        [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
        , makeCard "BITPIX" "8" "Array data type"
        , makeCard "NAXIS"  "0" "No primary data array"
        , makeCard "EXTEND" "T" "FITS dataset may contain extensions"
        , makeStringCard "OBJECT" objectName "Observed target"
        , makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
        , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
        , fitCard "END"
        ]
  Right () <- writeHduBlocks file mkPrimary Nothing
    | Left err => do closeFile file; pure (Left err)

  let rWidth   = rowByteWidth tbl.schema
      nRows    = length tbl.rows
      nFields  = length tbl.schema
      colCards = buildPhotColCards 1 tbl.schema
      mkExt    = \ds, cs =>
        [ makeStringCard "XTENSION" "BINTABLE" "Binary table extension"
        , makeCard "BITPIX"  "8" "8-bit bytes"
        , makeCard "NAXIS"   "2" "2D binary table"
        , makeCard "NAXIS1"  (show rWidth) "Width of table row in bytes"
        , makeCard "NAXIS2"  (show nRows) "Number of sources in catalog"
        , makeCard "PCOUNT"  "0" "Size of special data area"
        , makeCard "GCOUNT"  "1" "One data group"
        , makeCard "TFIELDS" (show nFields) "Number of columns in catalog"
        , makeStringCard "EXTNAME" "PHOT_CATALOG" "Photometry source catalog"
        , makeCard "EXTVER"  "1" "Extension version"
        , makeCard "PHOT_RAP" (formatFitsDouble cfg.rAperture) "Aperture radius (pixels)"
        , makeCard "PHOT_RIN" (formatFitsDouble cfg.rAnnulusIn) "Sky annulus inner radius (pixels)"
        , makeCard "PHOT_ROT" (formatFitsDouble cfg.rAnnulusOut) "Sky annulus outer radius (pixels)"
        , makeCard "PHOT_ZP"  (formatFitsDouble cfg.zeroPoint) "Instrumental magnitude zero point"
        , makeCard "GAIN"     (formatFitsDouble cfg.gain) "Detector gain (e-/ADU)"
        ]
        ++ colCards
        ++ [ makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
           , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
           , fitCard "END"
           ]
  Right () <- writeHduBlocks file mkExt (Just (tblBuf, dataBytes))
    | Left err => do closeFile file; pure (Left err)

  closeFile file
  pure (Right ())

------------------------------------------------------------------------
-- 5. Photometry FITS ASCII TABLE (XTENSION = 'TABLE') Catalog Exporter
------------------------------------------------------------------------

public export
photometryAsciiSchema : List AsciiColDef
photometryAsciiSchema =
  [ MkAsciiColDef "SOURCE_ID"  (AsciiInt 6)       Nothing
  , MkAsciiColDef "X_CENTER"   (AsciiFixed 10 4)  (Just "pix")
  , MkAsciiColDef "Y_CENTER"   (AsciiFixed 10 4)  (Just "pix")
  , MkAsciiColDef "RA"         (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "DEC"        (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "GLON"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "GLAT"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "ELON"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "ELAT"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "SKY_MEDIAN" (AsciiFixed 10 3)  (Just "adu/pix")
  , MkAsciiColDef "SKY_RMS"    (AsciiFixed 10 3)  (Just "adu/pix")
  , MkAsciiColDef "NET_FLUX"   (AsciiExp64 14 6)  (Just "adu")
  , MkAsciiColDef "FLUX_ERR"   (AsciiExp64 14 6)  (Just "adu")
  , MkAsciiColDef "SNR"        (AsciiFixed 9 3)   Nothing
  , MkAsciiColDef "INST_MAG"   (AsciiFixed 8 4)   (Just "mag")
  , MkAsciiColDef "MAG_ERR"    (AsciiFixed 8 4)   (Just "mag")
  , MkAsciiColDef "VALID"      (AsciiStr 1)       Nothing
  ]

public export
photometryResultToAsciiRow : Int64 -> PhotometryResult -> AsciiRow
  [ MkAsciiColDef "SOURCE_ID"  (AsciiInt 6)       Nothing
  , MkAsciiColDef "X_CENTER"   (AsciiFixed 10 4)  (Just "pix")
  , MkAsciiColDef "Y_CENTER"   (AsciiFixed 10 4)  (Just "pix")
  , MkAsciiColDef "RA"         (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "DEC"        (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "GLON"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "GLAT"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "ELON"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "ELAT"       (AsciiFixed 12 7)  (Just "deg")
  , MkAsciiColDef "SKY_MEDIAN" (AsciiFixed 10 3)  (Just "adu/pix")
  , MkAsciiColDef "SKY_RMS"    (AsciiFixed 10 3)  (Just "adu/pix")
  , MkAsciiColDef "NET_FLUX"   (AsciiExp64 14 6)  (Just "adu")
  , MkAsciiColDef "FLUX_ERR"   (AsciiExp64 14 6)  (Just "adu")
  , MkAsciiColDef "SNR"        (AsciiFixed 9 3)   Nothing
  , MkAsciiColDef "INST_MAG"   (AsciiFixed 8 4)   (Just "mag")
  , MkAsciiColDef "MAG_ERR"    (AsciiFixed 8 4)   (Just "mag")
  , MkAsciiColDef "VALID"      (AsciiStr 1)       Nothing
  ]
photometryResultToAsciiRow srcId r =
  let eqPair : (Double, Double) = fromMaybe (fitsNan, fitsNan) r.skyCoord
      galPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToGalactic radec
        Nothing    => (fitsNan, fitsNan)
      eclPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToEcliptic radec
        Nothing    => (fitsNan, fitsNan)
      magVal    = fromMaybe fitsNan r.instMag
      magErrVal = fromMaybe fitsNan r.magErr
      validFlag = if r.netFlux > 0.0 then "T" else "F"
  in [ srcId
     , r.xCenter
     , r.yCenter
     , fst eqPair
     , snd eqPair
     , fst galPair
     , snd galPair
     , fst eclPair
     , snd eclPair
     , r.skyStats.skyMedian
     , r.skyStats.skyStdDev
     , r.netFlux
     , r.fluxErr
     , r.snr
     , magVal
     , magErrVal
     , validFlag
     ]

public export
photometryToAsciiTable : List PhotometryResult -> AsciiTable
photometryToAsciiTable results =
  let numbered = zip [1 .. cast (length results)] results
      rows     = map (\(idx, r) => photometryResultToAsciiRow (cast idx) r) numbered
  in MkAsciiTable photometryAsciiSchema rows

-- Export a List PhotometryResult as a human-readable FITS ASCII TABLE (XTENSION = 'TABLE')
public export
writePhotometryAsciiCatalog : String -> (objectName : String) -> List PhotometryResult -> IO (Either String ())
writePhotometryAsciiCatalog filename objectName results = do
  let asciiTbl = photometryToAsciiTable results
  Right file <- openFile filename WriteTruncate
    | Left err => pure (Left ("Error opening file: " ++ show err))

  let mkPrimary = \ds, cs =>
        [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
        , makeCard "BITPIX" "8" "Array data type"
        , makeCard "NAXIS"  "0" "No primary data array"
        , makeCard "EXTEND" "T" "FITS dataset may contain extensions"
        , makeStringCard "OBJECT" objectName "Observed target"
        , makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
        , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
        , fitCard "END"
        ]
  Right () <- writeHduBlocks file mkPrimary Nothing
    | Left err => do closeFile file; pure (Left err)

  Right () <- writeAsciiTableExtension file "PHOT_CATALOG" 1 asciiTbl
    | Left err => do closeFile file; pure (Left err)

  closeFile file
  pure (Right ())
