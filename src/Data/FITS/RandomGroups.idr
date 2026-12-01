module Data.FITS.RandomGroups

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
import Data.FITS.Header

------------------------------------------------------------------------
-- 1. UVFITS Random Groups Types & AIPS Baseline Helpers
------------------------------------------------------------------------

public export
record RandomParamDef where
  constructor MkRandomParamDef
  ptype : String
  pscal : Double
  pzero : Double

public export
record RandomGroupItem (nParams : Nat) (nData : Nat) where
  constructor MkRandomGroupItem
  params    : Vect nParams Double
  dataElems : Vect nData Double

public export
record RandomGroupsHdu (nParams : Nat) (nData : Nat) where
  constructor MkRandomGroupsHdu
  object     : String
  telescope  : String
  instrument : String
  paramDefs  : Vect nParams RandomParamDef
  dataDims   : List Nat   -- Axes NAXIS2..NAXISn (product must equal nData)
  groups     : List (RandomGroupItem nParams nData)

public export
data AnyRandomGroupsHdu : Type where
  MkAnyRandomGroupsHdu : {nParams, nData : Nat} -> RandomGroupsHdu nParams nData -> AnyRandomGroupsHdu

-- Standard AIPS/UVFITS antenna pair baseline encoding: 256 * ant1 + ant2
public export
encodeUvBaseline : (ant1 : Nat) -> (ant2 : Nat) -> Double
encodeUvBaseline ant1 ant2 = cast (256 * ant1 + ant2)

public export
decodeUvBaseline : Double -> (Nat, Nat)
decodeUvBaseline bl =
  let bInt : Int = cast (bl + 0.5)
  in (cast (div bInt 256), cast (mod bInt 256))

-- Standard 5-parameter UVFITS parameter table: UU, VV, WW (seconds), BASELINE, DATE (JD)
public export
standardUvParamDefs : (jdZero : Double) -> Vect 5 RandomParamDef
standardUvParamDefs jdZero =
  [ MkRandomParamDef "UU"       1.0 0.0
  , MkRandomParamDef "VV"       1.0 0.0
  , MkRandomParamDef "WW"       1.0 0.0
  , MkRandomParamDef "BASELINE" 1.0 0.0
  , MkRandomParamDef "DATE"     1.0 jdZero
  ]

------------------------------------------------------------------------
-- 2. Random Groups Header & Data Buffer Serialization
------------------------------------------------------------------------

buildAxisCards : Nat -> List Nat -> List String
buildAxisCards _ [] = []
buildAxisCards idx (dim :: rest) =
  let card = makeCard ("NAXIS" ++ show idx) (show dim) ("Group array axis " ++ show idx)
  in card :: buildAxisCards (S idx) rest

buildParamCards : Nat -> List RandomParamDef -> List String
buildParamCards _ [] = []
buildParamCards idx (p :: ps) =
  let nStr = show idx
      cards = [ makeStringCard ("PTYPE" ++ nStr) p.ptype ("Random parameter " ++ nStr ++ " name")
              , makeCard ("PSCAL" ++ nStr) (formatFitsDouble p.pscal) ("Random parameter " ++ nStr ++ " scale")
              , makeCard ("PZERO" ++ nStr) (formatFitsDouble p.pzero) ("Random parameter " ++ nStr ++ " zero offset")
              ]
  in cards ++ buildParamCards (S idx) ps

toRawParam : RandomParamDef -> Double -> Double
toRawParam p phys =
  if abs p.pscal < 1.0e-30
    then 0.0
    else (phys - p.pzero) / p.pscal

fromRawParam : RandomParamDef -> Double -> Double
fromRawParam p raw = p.pzero + p.pscal * raw

createRandomGroupsBuffer : {nParams, nData : Nat} -> RandomGroupsHdu nParams nData -> IO (Maybe (Buffer, Int))
createRandomGroupsBuffer {nParams} {nData} hdu = do
  let gCount   : Int = cast (length hdu.groups)
      perGroup : Int = cast (nParams + nData)
      rawBytes = gCount * perGroup * 4
      totalLen = paddedSize rawBytes
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. totalLen - 1]
  _ <- writeGroups 0 hdu.groups buf
  pure (Just (buf, totalLen))
  where
    writeFloats : Int -> List Double -> Buffer -> IO Int
    writeFloats off [] _ = pure off
    writeFloats off (x :: xs) buf = do
      nextOff <- writeScalarBE buf off ScFloat32 x
      writeFloats nextOff xs buf

    writeGroups : Int -> List (RandomGroupItem nParams nData) -> Buffer -> IO Int
    writeGroups off [] _ = pure off
    writeGroups off (g :: gs) buf = do
      let rawParams = zipWith toRawParam (toList hdu.paramDefs) (toList g.params)
      off1 <- writeFloats off rawParams buf
      off2 <- writeFloats off1 (toList g.dataElems) buf
      writeGroups off2 gs buf

-- Write a UVFITS Random Groups file (Primary HDU with GROUPS = T, BITPIX = -32)
public export
writeRandomGroups : {nParams, nData : Nat} -> String -> RandomGroupsHdu nParams nData -> IO (Either String ())
writeRandomGroups filename hdu = do
  let expectedElems = foldl (*) 1 hdu.dataDims
  if expectedElems /= nData
    then pure (Left ("RandomGroups dataDims product (" ++ show expectedElems ++ ") /= nData (" ++ show nData ++ ")"))
    else do
      Just (rgBuf, dataBytes) <- createRandomGroupsBuffer hdu
        | Nothing => pure (Left "Failed to allocate Random Groups buffer")

      Right file <- openFile filename WriteTruncate
        | Left err => pure (Left ("Error opening file: " ++ show err))

      let nAxisTotal = S (length hdu.dataDims)
          axisCards  = buildAxisCards 2 hdu.dataDims
          paramCards = buildParamCards 1 (toList hdu.paramDefs)
          gCount     = length hdu.groups
          mkCards    = \ds, cs =>
            [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
            , makeCard "BITPIX" "-32" "IEEE 754 single-precision floating point"
            , makeCard "NAXIS"  (show nAxisTotal) "Number of axes (axis 1 = 0 for random groups)"
            , makeCard "NAXIS1" "0" "Mandatory zero axis for random groups"
            ]
            ++ axisCards
            ++ [ makeCard "GROUPS" "T" "Random groups data structure"
               , makeCard "PCOUNT" (show nParams) "Number of random parameters per group"
               , makeCard "GCOUNT" (show gCount) "Number of random groups"
               , makeStringCard "OBJECT" hdu.object "Observed astronomical source"
               , makeStringCard "TELESCOP" hdu.telescope "Observatory / array name"
               , makeStringCard "INSTRUME" hdu.instrument "Correlator / receiver"
               ]
            ++ paramCards
            ++ [ makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
               , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
               , fitCard "END"
               ]

      Right () <- writeHduBlocks file mkCards (Just (rgBuf, dataBytes))
        | Left err => do closeFile file; pure (Left err)

      closeFile file
      pure (Right ())

------------------------------------------------------------------------
-- 3. Random Groups Header Parser & Reader
------------------------------------------------------------------------

parseDataDims : Nat -> List (String, String) -> Either String (List Nat)
parseDataDims totalAxes cards = go 2 totalAxes []
  where
    go : Nat -> Nat -> List Nat -> Either String (List Nat)
    go idx maxAx acc =
      if idx > maxAx
        then Right (reverse acc)
        else case lookupInt ("NAXIS" ++ show idx) cards of
               Nothing => Left ("Missing NAXIS" ++ show idx ++ " in Random Groups header")
               Just d  =>
                 if d <= 0
                   then Left ("Non-positive NAXIS" ++ show idx ++ " in Random Groups header")
                   else go (S idx) maxAx (cast d :: acc)

parseParamDefsVect : (nP : Nat) -> List (String, String) -> Vect nP RandomParamDef
parseParamDefsVect nP cards = go 1 nP
  where
    go : Nat -> (rem : Nat) -> Vect rem RandomParamDef
    go _ Z = []
    go idx (S k) =
      let nStr = show idx
          pt   = fromMaybe ("PARAM" ++ nStr) (lookupStr ("PTYPE" ++ nStr) cards)
          ps   = fromMaybe 1.0 (lookupDouble ("PSCAL" ++ nStr) cards)
          pz   = fromMaybe 0.0 (lookupDouble ("PZERO" ++ nStr) cards)
      in MkRandomParamDef pt ps pz :: go (S idx) k

readFloatVect : Buffer -> Int -> (n : Nat) -> BitPix Double -> IO (Vect n Double, Int)
readFloatVect _ off Z _ = pure ([], off)
readFloatVect buf off (S k) fmt = do
  let step = bytesPerPixel fmt
  val <- readPixelBE buf off fmt
  (rest, nextOff) <- readFloatVect buf (off + step) k fmt
  pure (val :: rest, nextOff)

-- Read and verify a UVFITS Random Groups FITS file
public export
readRandomGroups : String -> IO (Either String AnyRandomGroupsHdu)
readRandomGroups filename = do
  Right buf <- createBufferFromFile filename
    | Left err => pure (Left ("Error reading file: " ++ show err))
  fileBytes <- rawSize buf
  Right (cards, dataStart) <- extractHduHeader buf 0 fileBytes
    | Left err => pure (Left err)

  let Just bp      = lookupInt "BITPIX" cards
        | Nothing => pure (Left "Missing BITPIX in Random Groups HDU")
      Just nx      = lookupInt "NAXIS" cards
        | Nothing => pure (Left "Missing NAXIS in Random Groups HDU")
      Just nx1     = lookupInt "NAXIS1" cards
        | Nothing => pure (Left "Missing NAXIS1 in Random Groups HDU")
      Just pcountI = lookupInt "PCOUNT" cards
        | Nothing => pure (Left "Missing PCOUNT in Random Groups HDU")
      Just gcountI = lookupInt "GCOUNT" cards
        | Nothing => pure (Left "Missing GCOUNT in Random Groups HDU")
      grpFlag      = fromMaybe "" (lookupStr "GROUPS" cards)

  if grpFlag /= "T" || nx1 /= 0 || nx < 2 || pcountI < 0 || gcountI < 0
    then pure (Left "Primary HDU is not a valid FITS Random Groups structure (GROUPS=T, NAXIS1=0)")
    else do
      let fmtMaybe : Maybe (BitPix Double) = case bp of
            -32 => Just Float32
            -64 => Just Float64
            _   => Nothing
      Just fmt <- pure fmtMaybe
        | Nothing => pure (Left ("Unsupported floating-point BITPIX in Random Groups: " ++ show bp))

      Right dims <- pure (parseDataDims (cast nx) cards)
        | Left err => pure (Left err)

      let nP : Nat = cast pcountI
          nD : Nat = foldl (*) 1 dims
          gCount : Nat = cast gcountI
          rawBytes = gcountI * (pcountI + cast nD) * bytesPerPixel fmt
          paddedBytes = paddedSize rawBytes

      ok <- verifyHduChecksums buf 0 dataStart paddedBytes
      if not ok
        then pure (Left "CHECKSUM mismatch in Random Groups HDU")
        else do
          let pDefs = parseParamDefsVect nP cards
          grps <- readAllGroups {nD} dataStart gCount pDefs fmt buf
          let obj  = fromMaybe "" (lookupStr "OBJECT" cards)
              tel  = fromMaybe "" (lookupStr "TELESCOP" cards)
              inst = fromMaybe "" (lookupStr "INSTRUME" cards)
              hdu  = MkRandomGroupsHdu obj tel inst pDefs dims grps
          pure (Right (MkAnyRandomGroupsHdu hdu))
  where
    readAllGroups : {nP, nD : Nat} -> Int -> Nat -> Vect nP RandomParamDef
                 -> BitPix Double -> Buffer -> IO (List (RandomGroupItem nP nD))
    readAllGroups _ Z _ _ _ = pure []
    readAllGroups {nP} {nD} off (S rem) pDefs fmt buf = do
      (rawPs, off1) <- readFloatVect buf off nP fmt
      (dVals, off2) <- readFloatVect buf off1 nD fmt
      let physPs = zipWith fromRawParam pDefs rawPs
      rest <- readAllGroups off2 rem pDefs fmt buf
      pure (MkRandomGroupItem physPs dVals :: rest)
