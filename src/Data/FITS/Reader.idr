module Data.FITS.Reader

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
import Data.FITS.MEF
import Data.FITS.Compress
import Data.FITS.Region
import Data.FITS.RandomGroups

------------------------------------------------------------------------
-- 1. Unified Decoded HDU & Document AST
------------------------------------------------------------------------

public export
data DecodedHdu : Type where
  HduPrimaryImage : (cards : List (String, String)) -> AnyFitsImage -> DecodedHdu
  HduRandomGroups : (cards : List (String, String)) -> AnyRandomGroupsHdu -> DecodedHdu
  HduImageExt     : (extName : String) -> (extVer : Int) -> AnyFitsImage -> DecodedHdu
  HduCubeExt      : (extName : String) -> (extVer : Int) -> AnyFitsCube -> DecodedHdu
  HduCompressed   : (extName : String) -> (extVer : Int) -> AnyFitsImage -> DecodedHdu
  HduRegionExt    : (extVer : Int) -> List FitsRegion -> DecodedHdu
  HduBinTableExt  : (extName : String) -> (extVer : Int) -> BinTable -> DecodedHdu
  HduAsciiTable   : (extName : String) -> (extVer : Int) -> AsciiTable -> DecodedHdu

public export
record FitsDocument where
  constructor MkFitsDocument
  filePath     : String
  primaryCards : List (String, String)
  hdus         : List DecodedHdu

------------------------------------------------------------------------
-- 2. HDU Classification & Unified File Reader
------------------------------------------------------------------------

classifyMefExtension : String -> LoadedExtension -> IO (Either String DecodedHdu)
classifyMefExtension _ (LoadedImageExt name ver img) =
  pure (Right (HduImageExt name ver img))
classifyMefExtension _ (LoadedCubeExt name ver cube) =
  pure (Right (HduCubeExt name ver cube))
classifyMefExtension _ (LoadedAsciiTableExt name ver tbl) =
  pure (Right (HduAsciiTable name ver tbl))
classifyMefExtension path (LoadedBinTableExt name ver tbl) =
  let upperName = toUpper (trim name)
  in if upperName == "COMPRESSED_IMAGE"
       then do
         Right (img, objName, extV) <- readCompressedImage path
           | Left err => pure (Left err)
         pure (Right (HduCompressed objName extV img))
       else if upperName == "REGION"
         then case binTableToRegions tbl of
           Right regs => pure (Right (HduRegionExt ver regs))
           Left _     => pure (Right (HduBinTableExt name ver tbl))
         else pure (Right (HduBinTableExt name ver tbl))

readPrimaryGridBE : Buffer -> Int -> (w : Nat) -> (h : Nat) -> BitPix a -> IO (Vect h (Vect w a))
readPrimaryGridBE buf baseOff w h fmt = readRows 0 h
  where
    step : Int
    step = bytesPerPixel fmt

    readCols : Int -> (remW : Nat) -> IO (Vect remW a)
    readCols _ Z = pure []
    readCols off (S c) = do
      px   <- readPixelBE buf off fmt
      rest <- readCols (off + step) c
      pure (px :: rest)

    readRows : Int -> (remH : Nat) -> IO (Vect remH (Vect w a))
    readRows _ Z = pure []
    readRows rowIdx (S r) = do
      let rowOff = baseOff + rowIdx * (cast w * step)
      row  <- readCols rowOff w
      rest <- readRows (rowIdx + 1) r
      pure (row :: rest)

readPrimary2DImage : Buffer -> Int -> List (String, String) -> IO (Either String AnyFitsImage)
readPrimary2DImage buf dataStart cards = do
  let Just bp  = lookupInt "BITPIX" cards
        | Nothing => pure (Left "Missing BITPIX in Primary HDU")
      Just nx1 = lookupInt "NAXIS1" cards
        | Nothing => pure (Left "Missing NAXIS1 in Primary HDU")
      Just nx2 = lookupInt "NAXIS2" cards
        | Nothing => pure (Left "Missing NAXIS2 in Primary HDU")
      Just (MkAnyBitPix fmt) = bitPixFromCode bp
        | Nothing => pure (Left ("Unsupported BITPIX in Primary HDU: " ++ show bp))
      rawBytes    = nx1 * nx2 * bytesPerPixel fmt
      paddedBytes = paddedSize rawBytes
  ok <- verifyHduChecksums buf 0 dataStart paddedBytes
  if not ok
    then pure (Left "CHECKSUM mismatch in Primary IMAGE HDU")
    else do
      grid <- readPrimaryGridBE buf dataStart (cast nx1) (cast nx2) fmt
      let obj     = fromMaybe "" (lookupStr "OBJECT" cards)
          unit    = lookupStr "BUNIT" cards
          wcsMeta = parseWcs cards
      pure (Right (MkAnyFitsImage (MkFitsImage fmt obj unit wcsMeta grid)))

-- Open and decode any FITS file (Primary IMAGE, UVFITS GROUPS=T, ZIMAGE=T, MEF, Cube, REGION, or Table)
public export
openFits : String -> IO (Either String FitsDocument)
openFits path = do
  Right buf <- createBufferFromFile path
    | Left err => pure (Left ("Failed to open FITS file " ++ path ++ ": " ++ show err))
  fileBytes <- rawSize buf
  Right (pCards, dataStart) <- extractHduHeader buf 0 fileBytes
    | Left err => pure (Left err)

  let naxis  = fromMaybe 0 (lookupInt "NAXIS" pCards)
      isGrp  = fromMaybe "" (lookupStr "GROUPS" pCards) == "T"
  if isGrp
    then do
      Right rg <- readRandomGroups path
        | Left err => pure (Left err)
      pure (Right (MkFitsDocument path pCards [HduRandomGroups pCards rg]))
    else if naxis == 2
      then do
        Right pImg <- readPrimary2DImage buf dataStart pCards
          | Left err => pure (Left err)
        pure (Right (MkFitsDocument path pCards [HduPrimaryImage pCards pImg]))
      else do
        Right mef <- readFitsMef path
          | Left err => pure (Left err)
        rawResults <- traverse (classifyMefExtension path) mef.extensions
        case the (Either String (List DecodedHdu)) (sequence rawResults) of
          Left err      => pure (Left err)
          Right decoded => pure (Right (MkFitsDocument path pCards decoded))

------------------------------------------------------------------------
-- 3. Human-Readable HDU Summary Inspector
------------------------------------------------------------------------

public export
summarizeHdu : DecodedHdu -> String
summarizeHdu (HduPrimaryImage _ (MkAnyFitsImage {w} {h} _)) =
  "PRIMARY IMAGE (" ++ show w ++ "x" ++ show h ++ ")"
summarizeHdu (HduRandomGroups _ (MkAnyRandomGroupsHdu {nParams} {nData} hdu)) =
  "UVFITS RANDOM GROUPS (" ++ show (length hdu.groups) ++ " groups, PCOUNT=" ++ show nParams ++ ", NDATA=" ++ show nData ++ ")"
summarizeHdu (HduImageExt name ver (MkAnyFitsImage {w} {h} _)) =
  "IMAGE '" ++ name ++ "' v" ++ show ver ++ " (" ++ show w ++ "x" ++ show h ++ ")"
summarizeHdu (HduCubeExt name ver (MkAnyFitsCube {w} {h} {d} _)) =
  "CUBE '" ++ name ++ "' v" ++ show ver ++ " (" ++ show w ++ "x" ++ show h ++ "x" ++ show d ++ ")"
summarizeHdu (HduCompressed name ver (MkAnyFitsImage {w} {h} _)) =
  "ZIMAGE COMPRESSED '" ++ name ++ "' v" ++ show ver ++ " (" ++ show w ++ "x" ++ show h ++ ")"
summarizeHdu (HduRegionExt ver regs) =
  "REGION v" ++ show ver ++ " (" ++ show (length regs) ++ " shapes)"
summarizeHdu (HduBinTableExt name ver tbl) =
  "BINTABLE '" ++ name ++ "' v" ++ show ver ++ " (" ++ show (length tbl.rows) ++ " rows x " ++ show (length tbl.schema) ++ " cols)"
summarizeHdu (HduAsciiTable name ver tbl) =
  "ASCII TABLE '" ++ name ++ "' v" ++ show ver ++ " (" ++ show (length tbl.rows) ++ " rows x " ++ show (length tbl.schema) ++ " cols)"
