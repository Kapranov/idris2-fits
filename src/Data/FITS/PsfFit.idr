module Data.FITS.PsfFit

import Data.Bits
import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.Vect
import System.File
import System.File.Buffer
import Data.FITS.Types
import Data.FITS.Binary
import Data.FITS.Checksum
import Data.FITS.WCS
import Data.FITS.Photometry

------------------------------------------------------------------------
-- 1. PSF Fitting Configuration & Output Types
------------------------------------------------------------------------

public export
record PsfFitConfig where
  constructor MkPsfFitConfig
  fwhmPixels   : Double  -- Known/measured stellar PSF FWHM in pixels (e.g., 3.5)
  fitRadius    : Double  -- Fitting cutout radius around each star in pixels (e.g., 5.0)
  groupRadius  : Double  -- Distance threshold to jointly deblend nearby stars (e.g., 7.0)
  maxIters     : Nat     -- Maximum Levenberg-Marquardt iterations (e.g., 30)
  gain         : Double  -- Detector gain in e-/ADU (for Poisson pixel weighting)
  zeroPoint    : Double  -- Instrumental magnitude zero point

public export
defaultPsfFitConfig : PsfFitConfig
defaultPsfFitConfig = MkPsfFitConfig
  { fwhmPixels  = 3.5
  , fitRadius   = 5.0
  , groupRadius = 7.5
  , maxIters    = 30
  , gain        = 1.5
  , zeroPoint   = 25.0
  }

public export
record PsfStarResult where
  constructor MkPsfStarResult
  groupId     : Nat
  groupSize   : Nat
  xCenter     : Double
  yCenter     : Double
  xErr        : Double
  yErr        : Double
  skyCoord    : Maybe (Double, Double)
  amplitude   : Double
  ampErr      : Double
  skyBg       : Double
  psfFlux     : Double   -- Exact integrated 2D Gaussian volume: 2 * pi * sigma^2 * A
  psfFluxErr  : Double
  snr         : Double
  instMag     : Maybe Double
  magErr      : Maybe Double
  reducedChi2 : Double

------------------------------------------------------------------------
-- 2. Dense Linear Algebra Solver (Gaussian Elimination with Partial Pivoting)
------------------------------------------------------------------------

replaceAt : Nat -> a -> List a -> List a
replaceAt _ _ [] = []
replaceAt Z val (_ :: xs) = val :: xs
replaceAt (S k) val (x :: xs) = x :: replaceAt k val xs

listGetAt : Nat -> List a -> Maybe a
listGetAt _ [] = Nothing
listGetAt Z (x :: _) = Just x
listGetAt (S k) (_ :: xs) = listGetAt k xs

swapRows : Nat -> Nat -> List a -> List a
swapRows i j xs =
  if i == j
    then xs
    else case (listGetAt i xs, listGetAt j xs) of
           (Just vi, Just vj) => replaceAt j vi (replaceAt i vj xs)
           _                  => xs

-- Solve A * x = b for an n x n dense matrix A using partial pivoting
solveLinearSystem : List (List Double) -> List Double -> Maybe (List Double)
solveLinearSystem mat rhs =
  let aug = zipWith (\row, b => row ++ [b]) mat rhs
      n   = length mat
  in do
    tri <- forwardElim 0 n aug
    backSub n tri
  where
    findPivot : Nat -> Nat -> Nat -> Double -> List (List Double) -> Nat
    findPivot col row bestRow bestVal aug =
      if row >= length aug
        then bestRow
        else
          let curVal = case listGetAt row aug >>= listGetAt col of
                Just v  => abs v
                Nothing => 0.0
          in if curVal > bestVal
               then findPivot col (S row) row curVal aug
               else findPivot col (S row) bestRow bestVal aug

    eliminateBelow : Nat -> Nat -> List Double -> Double -> List (List Double) -> List (List Double)
    eliminateBelow col row pivRow pivVal aug =
      if row >= length aug
        then aug
        else case listGetAt row aug of
          Nothing => aug
          Just curRow =>
            let factor = fromMaybe 0.0 (listGetAt col curRow) / pivVal
                newRow = zipWith (\c, p => c - factor * p) curRow pivRow
            in eliminateBelow col (S row) pivRow pivVal (replaceAt row newRow aug)

    forwardElim : Nat -> Nat -> List (List Double) -> Maybe (List (List Double))
    forwardElim col n aug =
      if col >= n
        then Just aug
        else
          let pivIdx = findPivot col col col 0.0 aug
              aug1   = swapRows col pivIdx aug
          in case listGetAt col aug1 of
               Nothing => Nothing
               Just pivRow =>
                 let pivVal = fromMaybe 0.0 (listGetAt col pivRow)
                 in if abs pivVal < 1.0e-15
                      then Nothing
                      else forwardElim (S col) n (eliminateBelow col (S col) pivRow pivVal aug1)

    backSub : Nat -> List (List Double) -> Maybe (List Double)
    backSub n aug = go n []
      where
        go : Nat -> List Double -> Maybe (List Double)
        go Z acc = Just acc
        go (S k) acc =
          let rowIdx = k
          in case listGetAt rowIdx aug of
               Nothing => Nothing
               Just row =>
                 let diag   = fromMaybe 0.0 (listGetAt rowIdx row)
                     rhsVal = fromMaybe 0.0 (listGetAt n row)
                     tailCoeffs = drop (S rowIdx) (take n row)
                     dotSum = foldl (+) 0.0 (zipWith (*) tailCoeffs acc)
                 in if abs diag < 1.0e-15
                      then Nothing
                      else go k (((rhsVal - dotSum) / diag) :: acc)

-- Invert an n x n matrix column-by-column to extract parameter variances
invertMatrix : List (List Double) -> Maybe (List (List Double))
invertMatrix mat =
  let n = length mat
      cols = traverse (\i => solveLinearSystem mat (unitVec i n)) [0 .. minus n 1]
  in map transposeCols cols
  where
    unitVec : Nat -> Nat -> List Double
    unitVec idx len = map (\j => if j == idx then 1.0 else 0.0) [0 .. minus len 1]

    transposeCols : List (List Double) -> List (List Double)
    transposeCols [] = []
    transposeCols ([] :: _) = []
    transposeCols cs = mapMaybe head' cs :: transposeCols (map (drop 1) cs)

------------------------------------------------------------------------
-- 3. Connected-Component Crowded Star Grouping
------------------------------------------------------------------------

-- Group initial (x, y) positions into connected clusters where any two stars
-- within `groupRadius` pixels are fitted simultaneously
public export
groupBlendedSources : (groupRadius : Double) -> List (Double, Double) -> List (List (Nat, (Double, Double)))
groupBlendedSources gRad coords =
  let indexed = zip [0 .. minus (length coords) 1] coords
      gRad2   = gRad * gRad
  in buildGroups gRad2 indexed []
  where
    closeTo : Double -> (Double, Double) -> (Double, Double) -> Bool
    closeTo r2 (x1, y1) (x2, y2) =
      let dx = x1 - x2
          dy = y1 - y2
      in dx * dx + dy * dy <= r2

    expandCluster : Double
                 -> List (Nat, (Double, Double))
                 -> List (Nat, (Double, Double))
                 -> (List (Nat, (Double, Double)), List (Nat, (Double, Double)))
    expandCluster _ frontier [] = (frontier, [])
    expandCluster r2 frontier remaining =
      let (neighbors, far) = partition (\(_, pt) => any (\(_, fPt) => closeTo r2 pt fPt) frontier) remaining
      in if null neighbors
           then (frontier, far)
           else
             let (subCluster, stillFar) = expandCluster r2 neighbors far
             in (frontier ++ subCluster, stillFar)

    buildGroups : Double
               -> List (Nat, (Double, Double))
               -> List (List (Nat, (Double, Double)))
               -> List (List (Nat, (Double, Double)))
    buildGroups _ [] acc = reverse acc
    buildGroups r2 (seed :: rest) acc =
      let (cluster, remaining) = expandCluster r2 [seed] rest
      in buildGroups r2 remaining (cluster :: acc)

------------------------------------------------------------------------
-- 4. Simultaneous Multi-Gaussian PSF Model & Analytic Jacobian
------------------------------------------------------------------------

record StarParam where
  constructor MkStarParam
  amp : Double
  xc  : Double
  yc  : Double

record GroupModel where
  constructor MkGroupModel
  skyBg : Double
  stars : List StarParam

-- Evaluate model intensity and analytic Jacobian row [dI/dB, dI/dA1, dI/dx1, dI/dy1, ...]
evalModelAndJac : (invTwoSig2 : Double) -> (invSig2 : Double) -> GroupModel -> (Double, Double) -> (Double, List Double)
evalModelAndJac invTwoSig2 invSig2 model (px, py) =
  let (sumStars, revStarJac) = foldl stepStar (0.0, []) model.stars
  in (model.skyBg + sumStars, 1.0 :: reverse revStarJac)
  where
    stepStar : (Double, List Double) -> StarParam -> (Double, List Double)
    stepStar (fAcc, jAcc) st =
      let dx   = px - st.xc
          dy   = py - st.yc
          r2   = dx * dx + dy * dy
          gVal = exp (negate (r2 * invTwoSig2))
          fVal = st.amp * gVal
          dA   = gVal
          dX   = fVal * dx * invSig2
          dY   = fVal * dy * invSig2
      in (fAcc + fVal, dY :: dX :: dA :: jAcc)

-- Weighted chi-square over cutout pixels
computeChi2 : (invTwoSig2, invSig2, skyVar, invGain : Double)
           -> GroupModel -> List (Double, Double, Double) -> Double
computeChi2 invTwoSig2 invSig2 skyVar invGain model pixList =
  foldl (\acc, (px, py, obs) =>
    let (pred, _) = evalModelAndJac invTwoSig2 invSig2 model (px, py)
        res       = obs - pred
        pixVar    = max 1.0e-6 (skyVar + max 0.0 (obs - model.skyBg) * invGain)
    in acc + (res * res) / pixVar
  ) 0.0 pixList

-- Assemble weighted normal equations (J^T W J, J^T W r)
assembleNormalEqs : (invTwoSig2, invSig2, skyVar, invGain : Double)
                 -> GroupModel
                 -> List (Double, Double, Double)
                 -> (List (List Double), List Double)
assembleNormalEqs invTwoSig2 invSig2 skyVar invGain model pixList =
  let nParams = 1 + 3 * length model.stars
      initMat = replicate nParams (replicate nParams 0.0)
      initRhs = replicate nParams 0.0
  in foldl accumPixel (initMat, initRhs) pixList
  where
    accumPixel : (List (List Double), List Double) -> (Double, Double, Double) -> (List (List Double), List Double)
    accumPixel (matAcc, rhsAcc) (px, py, obs) =
      let (pred, jRow) = evalModelAndJac invTwoSig2 invSig2 model (px, py)
          res          = obs - pred
          pixVar       = max 1.0e-6 (skyVar + max 0.0 (obs - model.skyBg) * invGain)
          wt           = 1.0 / pixVar
          newRhs       = zipWith (\b, j => b + wt * j * res) rhsAcc jRow
          newMat       = zipWith (\mRow, ji =>
                           zipWith (\mVal, jj => mVal + wt * ji * jj) mRow jRow
                         ) matAcc jRow
      in (newMat, newRhs)

-- Apply Levenberg-Marquardt damping: diag(A) <- diag(A) * (1 + lambda) + 1e-9
dampMatrix : Double -> List (List Double) -> List (List Double)
dampMatrix lambda mat = go 0 mat
  where
    dampElem : Nat -> (Nat, Double) -> Double
    dampElem diagIdx (colIdx, v) =
      if colIdx == diagIdx
        then v * (1.0 + lambda) + 1.0e-9
        else v

    go : Nat -> List (List Double) -> List (List Double)
    go _ [] = []
    go idx (row :: rows) =
      let indices   = [0 .. minus (length row) 1]
          dampedRow = map (dampElem idx) (zip indices row)
      in dampedRow :: go (S idx) rows

-- Apply parameter delta vector [dB, dA1, dx1, dy1, ...] with positivity & step clamps
applyDelta : GroupModel -> List Double -> GroupModel
applyDelta model deltas =
  case deltas of
    [] => model
    (dB :: rest) =>
      let newBg    = max 0.0 (model.skyBg + clampStep 500.0 dB)
          newStars = updateStars model.stars rest
      in MkGroupModel newBg newStars
  where
    clampStep : Double -> Double -> Double
    clampStep maxAbs d = if d > maxAbs then maxAbs else if d < negate maxAbs then negate maxAbs else d

    updateStars : List StarParam -> List Double -> List StarParam
    updateStars [] _ = []
    updateStars (st :: sts) (dA :: dX :: dY :: ds) =
      let nextA = max 1.0e-3 (st.amp + clampStep (max 100.0 (0.8 * st.amp)) dA)
          nextX = st.xc + clampStep 1.5 dX
          nextY = st.yc + clampStep 1.5 dY
      in MkStarParam nextA nextX nextY :: updateStars sts ds
    updateStars sts _ = sts

-- Iterative Levenberg-Marquardt solver for a blended star group
lmOptimize : (maxIters : Nat)
          -> (invTwoSig2, invSig2, skyVar, invGain : Double)
          -> List (Double, Double, Double)
          -> (lambda : Double)
          -> (curChi2 : Double)
          -> GroupModel
          -> GroupModel
lmOptimize Z _ _ _ _ _ _ _ model = model
lmOptimize (S k) invTwoSig2 invSig2 skyVar invGain pixList lambda curChi2 model =
  let (jtj, jtr) = assembleNormalEqs invTwoSig2 invSig2 skyVar invGain model pixList
      damped   = dampMatrix lambda jtj
  in case solveLinearSystem damped jtr of
       Nothing =>
         -- Increase damping if singular
         lmOptimize k invTwoSig2 invSig2 skyVar invGain pixList (min 1.0e8 (lambda * 10.0)) curChi2 model
       Just deltas =>
         let candModel = applyDelta model deltas
             candChi2  = computeChi2 invTwoSig2 invSig2 skyVar invGain candModel pixList
             maxRelStep = foldl max 0.0 (map abs deltas)
         in if candChi2 < curChi2
              then
                let relImpr = (curChi2 - candChi2) / max 1.0e-9 curChi2
                in if relImpr < 1.0e-7 && maxRelStep < 1.0e-5
                     then candModel
                     else lmOptimize k invTwoSig2 invSig2 skyVar invGain pixList (max 1.0e-6 (lambda * 0.25)) candChi2 candModel
              else
                lmOptimize k invTwoSig2 invSig2 skyVar invGain pixList (min 1.0e8 (lambda * 10.0)) curChi2 model

------------------------------------------------------------------------
-- 5. Public Crowded-Field PSF Photometry Driver
------------------------------------------------------------------------

extractCutoutPixels : {w, h : Nat} -> Vect h (Vect w Double) -> List (Double, Double) -> Double
                   -> List (Double, Double, Double)
extractCutoutPixels grid centers fitRad =
  let r2 = fitRad * fitRad
  in concatMap (processRow r2) (toList (zip range grid))
  where
    processCell : Double -> Double -> (Fin w, Double) -> Maybe (Double, Double, Double)
    processCell r2 y (cIdx, val) =
      let x : Double = cast (finToNat cIdx)
          nearAny = any (\(cx, cy) => (x - cx) * (x - cx) + (y - cy) * (y - cy) <= r2) centers
      in if nearAny then Just (x, y, val) else Nothing

    processRow : Double -> (Fin h, Vect w Double) -> List (Double, Double, Double)
    processRow r2 (rIdx, row) =
      let y : Double = cast (finToNat rIdx)
      in mapMaybe (processCell r2 y) (toList (zip range row))

nearestPeakFlux : List (Double, Double, Double) -> (Double, Double) -> Double -> Double
nearestPeakFlux pixList (cx, cy) skyMed =
  let nearVals = mapMaybe checkNear pixList
  in max 10.0 (foldl max 0.0 nearVals)
  where
    checkNear : (Double, Double, Double) -> Maybe Double
    checkNear (x, y, v) =
      if (x - cx) * (x - cx) + (y - cy) * (y - cy) <= 4.0
        then Just (v - skyMed)
        else Nothing

extractDiagErrors : List (List Double) -> List Double
extractDiagErrors invMat =
  map diagSqrt (zip [0 .. minus (length invMat) 1] invMat)
  where
    diagSqrt : (Nat, List Double) -> Double
    diagSqrt (idx, row) =
      let v = fromMaybe 0.0 (listGetAt idx row)
      in if v > 0.0 then sqrt v else 0.0

fitSingleGroup : {w, h : Nat}
              -> PsfFitConfig
              -> Maybe Wcs2D
              -> Vect h (Vect w Double)
              -> SkyStats
              -> (Nat, List (Nat, (Double, Double)))
              -> List (Nat, PsfStarResult)
fitSingleGroup cfg wcsMeta grid globalSky (grpId, members) =
  let sigma      = max 0.5 (cfg.fwhmPixels / 2.3548200450309493)
      invSig2    = 1.0 / (sigma * sigma)
      invTwoSig2 = 0.5 * invSig2
      invGain    = 1.0 / max 1.0e-6 cfg.gain
      skyVar     = max 1.0e-4 (globalSky.skyStdDev * globalSky.skyStdDev)
      centers    = map Builtin.snd members
      cutout     = extractCutoutPixels grid centers cfg.fitRadius
      initStars  = map (\pt => MkStarParam (nearestPeakFlux cutout pt globalSky.skyMedian) (fst pt) (snd pt)) centers
      initModel  = MkGroupModel globalSky.skyMedian initStars
      initChi2   = computeChi2 invTwoSig2 invSig2 skyVar invGain initModel cutout
      bestModel  = lmOptimize cfg.maxIters invTwoSig2 invSig2 skyVar invGain cutout 1.0e-2 initChi2 initModel
      finalChi2  = computeChi2 invTwoSig2 invSig2 skyVar invGain bestModel cutout
      nParams    = 1 + 3 * length bestModel.stars
      dof        : Double = max 1.0 (cast (minus (length cutout) nParams))
      redChi2    = finalChi2 / dof
      (jtj, _)   = assembleNormalEqs invTwoSig2 invSig2 skyVar invGain bestModel cutout
      paramErrs  = case invertMatrix jtj of
        Just invM => drop 1 (extractDiagErrors invM)
        Nothing   => replicate (3 * length bestModel.stars) 0.0
      psfArea    = 2.0 * pi * sigma * sigma
      grpSize    = length members
  in buildResults members bestModel.stars paramErrs bestModel.skyBg psfArea redChi2 grpSize
  where
    buildResults : List (Nat, (Double, Double)) -> List StarParam -> List Double
                -> Double -> Double -> Double -> Nat -> List (Nat, PsfStarResult)
    buildResults [] _ _ _ _ _ _ = []
    buildResults _ [] _ _ _ _ _ = []
    buildResults ((origIdx, _) :: ms) (st :: sts) errs skyB psfA rChi2 gSz =
      let (errA, errX, errY, remErrs) = case errs of
            (ea :: ex :: ey :: es) => (ea, ex, ey, es)
            _                      => (0.0, 0.0, 0.0, [])
          flux     = psfA * st.amp
          fluxErr  = psfA * errA
          snrVal   = if fluxErr > 0.0 then flux / fluxErr else 0.0
          magVal   = if flux > 0.0 then Just (cfg.zeroPoint - 2.5 * (log flux / log 10.0)) else Nothing
          magErrV  = if flux > 0.0 && fluxErr > 0.0 then Just (1.0857362047581294 * (fluxErr / flux)) else Nothing
          skyPos   = map (\wm => pixelToWorld wm (st.xc, st.yc)) wcsMeta
          res = MkPsfStarResult
                  { groupId     = grpId
                  , groupSize   = gSz
                  , xCenter     = st.xc
                  , yCenter     = st.yc
                  , xErr        = errX
                  , yErr        = errY
                  , skyCoord    = skyPos
                  , amplitude   = st.amp
                  , ampErr      = errA
                  , skyBg       = skyB
                  , psfFlux     = flux
                  , psfFluxErr  = fluxErr
                  , snr         = snrVal
                  , instMag     = magVal
                  , magErr      = magErrV
                  , reducedChi2 = rChi2
                  }
      in (origIdx, res) :: buildResults ms sts remErrs skyB psfA rChi2 gSz

insertByIdx : (Nat, PsfStarResult) -> List (Nat, PsfStarResult) -> List (Nat, PsfStarResult)
insertByIdx item [] = [item]
insertByIdx item (y :: ys) =
  if fst item <= fst y
    then item :: y :: ys
    else y :: insertByIdx item ys

-- Deblend and fit 2D Gaussian PSFs to all given (x, y) source positions
public export
fitPsfCatalog : {w, h : Nat} -> PsfFitConfig -> FitsImage w h a -> List (Double, Double) -> List PsfStarResult
fitPsfCatalog cfg img coords =
  let dGrid      = toDoubleGrid img.format img.pixels
      flatPix    = concatMap toList (toList dGrid)
      globalSky  = sigmaClipSamples 5 3.0 flatPix
      groups     = groupBlendedSources cfg.groupRadius coords
      indexedGrp = zip [1 .. length groups] groups
      fitted     = concatMap (fitSingleGroup cfg img.wcs dGrid globalSky) indexedGrp
      sorted     = foldl (\acc, item => insertByIdx item acc) [] fitted
  in map Builtin.snd sorted

-- End-to-end crowded-field pipeline: detect peaks -> group blends -> simultaneous LM PSF fit
public export
extractPsfSources : {w, h : Nat} -> DetectConfig -> PsfFitConfig -> FitsImage w h a
                 -> (SkyStats, List DetectedPeak, List PsfStarResult)
extractPsfSources detCfg psfCfg img =
  let (globalSky, peaks) = detectSources detCfg img
      initCoords         = map (\pk => (pk.xPeak, pk.yPeak)) peaks
      psfResults         = fitPsfCatalog psfCfg img initCoords
  in (globalSky, peaks, psfResults)

------------------------------------------------------------------------
-- 6. Crowded-Field PSF BINTABLE Schema & FITS Catalog Exporter
------------------------------------------------------------------------

public export
psfSchema : List ColDef
psfSchema =
  [ MkColDef "SOURCE_ID"    ColInt32   Nothing
  , MkColDef "GROUP_ID"     ColInt32   Nothing
  , MkColDef "GROUP_SIZE"   ColInt32   Nothing
  , MkColDef "X_CENTER"     ColFloat64 (Just "pix")
  , MkColDef "Y_CENTER"     ColFloat64 (Just "pix")
  , MkColDef "X_ERR"        ColFloat64 (Just "pix")
  , MkColDef "Y_ERR"        ColFloat64 (Just "pix")
  , MkColDef "RA"           ColFloat64 (Just "deg")
  , MkColDef "DEC"          ColFloat64 (Just "deg")
  , MkColDef "GLON"         ColFloat64 (Just "deg")
  , MkColDef "GLAT"         ColFloat64 (Just "deg")
  , MkColDef "ELON"         ColFloat64 (Just "deg")
  , MkColDef "ELAT"         ColFloat64 (Just "deg")
  , MkColDef "AMPLITUDE"    ColFloat32 (Just "adu")
  , MkColDef "AMP_ERR"      ColFloat32 (Just "adu")
  , MkColDef "SKY_BG"       ColFloat32 (Just "adu")
  , MkColDef "PSF_FLUX"     ColFloat64 (Just "adu")
  , MkColDef "PSF_FLUX_ERR" ColFloat64 (Just "adu")
  , MkColDef "SNR"          ColFloat32 Nothing
  , MkColDef "INST_MAG"     ColFloat32 (Just "mag")
  , MkColDef "MAG_ERR"      ColFloat32 (Just "mag")
  , MkColDef "CHI2_RED"     ColFloat32 Nothing
  ]

psfNan : Double
psfNan = 0.0 / 0.0

public export
psfResultToRow : Int32 -> PsfStarResult -> BinRow
  [ MkColDef "SOURCE_ID"    ColInt32   Nothing
  , MkColDef "GROUP_ID"     ColInt32   Nothing
  , MkColDef "GROUP_SIZE"   ColInt32   Nothing
  , MkColDef "X_CENTER"     ColFloat64 (Just "pix")
  , MkColDef "Y_CENTER"     ColFloat64 (Just "pix")
  , MkColDef "X_ERR"        ColFloat64 (Just "pix")
  , MkColDef "Y_ERR"        ColFloat64 (Just "pix")
  , MkColDef "RA"           ColFloat64 (Just "deg")
  , MkColDef "DEC"          ColFloat64 (Just "deg")
  , MkColDef "GLON"         ColFloat64 (Just "deg")
  , MkColDef "GLAT"         ColFloat64 (Just "deg")
  , MkColDef "ELON"         ColFloat64 (Just "deg")
  , MkColDef "ELAT"         ColFloat64 (Just "deg")
  , MkColDef "AMPLITUDE"    ColFloat32 (Just "adu")
  , MkColDef "AMP_ERR"      ColFloat32 (Just "adu")
  , MkColDef "SKY_BG"       ColFloat32 (Just "adu")
  , MkColDef "PSF_FLUX"     ColFloat64 (Just "adu")
  , MkColDef "PSF_FLUX_ERR" ColFloat64 (Just "adu")
  , MkColDef "SNR"          ColFloat32 Nothing
  , MkColDef "INST_MAG"     ColFloat32 (Just "mag")
  , MkColDef "MAG_ERR"      ColFloat32 (Just "mag")
  , MkColDef "CHI2_RED"     ColFloat32 Nothing
  ]
psfResultToRow srcId r =
  let eqPair : (Double, Double) = fromMaybe (psfNan, psfNan) r.skyCoord
      galPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToGalactic radec
        Nothing    => (psfNan, psfNan)
      eclPair : (Double, Double) = case r.skyCoord of
        Just radec => icrsToEcliptic radec
        Nothing    => (psfNan, psfNan)
      magVal    = fromMaybe psfNan r.instMag
      magErrVal = fromMaybe psfNan r.magErr
  in [ srcId
     , cast r.groupId
     , cast r.groupSize
     , r.xCenter
     , r.yCenter
     , r.xErr
     , r.yErr
     , fst eqPair
     , snd eqPair
     , fst galPair
     , snd galPair
     , fst eclPair
     , snd eclPair
     , r.amplitude
     , r.ampErr
     , r.skyBg
     , r.psfFlux
     , r.psfFluxErr
     , r.snr
     , magVal
     , magErrVal
     , r.reducedChi2
     ]

public export
psfResultsToBinTable : List PsfStarResult -> BinTable
psfResultsToBinTable results =
  let numbered = zip [1 .. cast (length results)] results
      rows     = map (\(idx, r) => psfResultToRow (cast idx) r) numbered
  in MkBinTable psfSchema rows

buildPsfColCards : Nat -> List ColDef -> List String
buildPsfColCards _ [] = []
buildPsfColCards idx (c :: cs) =
  let nStr = show idx
      base = [ makeStringCard ("TTYPE" ++ nStr) c.name ("Column " ++ nStr ++ " name")
             , makeStringCard ("TFORM" ++ nStr) (tformCode c.fmt Nothing) ("Column " ++ nStr ++ " FITS format")
             ]
      uCard = case c.unit of
        Just u  => [ makeStringCard ("TUNIT" ++ nStr) u ("Column " ++ nStr ++ " physical unit") ]
        Nothing => []
  in base ++ uCard ++ buildPsfColCards (S idx) cs

createPsfCatalogBuffer : BinTable -> IO (Maybe (Buffer, Int))
createPsfCatalogBuffer tbl = do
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

-- Export crowded-field PSF photometry results to a verified FITS BINTABLE (EXTNAME = 'PSF_CATALOG')
public export
writePsfCatalog : String -> (objectName : String) -> PsfFitConfig -> List PsfStarResult -> IO (Either String ())
writePsfCatalog filename objectName cfg results = do
  let tbl = psfResultsToBinTable results
  Just (tblBuf, dataBytes) <- createPsfCatalogBuffer tbl
    | Nothing => pure (Left "Failed to allocate PSF catalog buffer")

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
      colCards = buildPsfColCards 1 tbl.schema
      mkExt    = \ds, cs =>
        [ makeStringCard "XTENSION" "BINTABLE" "Binary table extension"
        , makeCard "BITPIX"  "8" "8-bit bytes"
        , makeCard "NAXIS"   "2" "2D binary table"
        , makeCard "NAXIS1"  (show rWidth) "Width of table row in bytes"
        , makeCard "NAXIS2"  (show nRows) "Number of fitted PSF sources"
        , makeCard "PCOUNT"  "0" "Size of special data area"
        , makeCard "GCOUNT"  "1" "One data group"
        , makeCard "TFIELDS" (show nFields) "Number of columns in catalog"
        , makeStringCard "EXTNAME" "PSF_CATALOG" "Crowded-field PSF photometry catalog"
        , makeCard "EXTVER"  "1" "Extension version"
        , makeCard "PSF_FWHM" (formatFitsDouble cfg.fwhmPixels) "PSF model FWHM (pixels)"
        , makeCard "PSF_FRAD" (formatFitsDouble cfg.fitRadius) "PSF fitting cutout radius (pixels)"
        , makeCard "PSF_GRAD" (formatFitsDouble cfg.groupRadius) "Blend grouping radius (pixels)"
        , makeCard "PSF_ZP"   (formatFitsDouble cfg.zeroPoint) "Instrumental magnitude zero point"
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
