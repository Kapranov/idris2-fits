module Data.FITS.AsciiTable

import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import System.File
import System.File.Buffer
import Data.FITS.Types
import Data.FITS.Binary
import Data.FITS.Checksum
import Data.FITS.Header

------------------------------------------------------------------------
-- 1. Fortran TFORMn Formatting & TBCOLn Layout
------------------------------------------------------------------------

public export
asciiTFormCode : AsciiFormat -> String
asciiTFormCode (AsciiStr w)     = "A" ++ show w
asciiTFormCode (AsciiInt w)     = "I" ++ show w
asciiTFormCode (AsciiFixed w d) = "F" ++ show w ++ "." ++ show d
asciiTFormCode (AsciiExp32 w d) = "E" ++ show w ++ "." ++ show d
asciiTFormCode (AsciiExp64 w d) = "D" ++ show w ++ "." ++ show d

-- Compute 1-based TBCOLn starting offsets (with 1-space separator between columns) and total row width
public export
computeAsciiLayout : List AsciiColDef -> (List Nat, Nat)
computeAsciiLayout cols = go 1 cols []
  where
    go : Nat -> List AsciiColDef -> List Nat -> (List Nat, Nat)
    go _ [] acc = (reverse acc, 0)
    go curCol [c] acc =
      let w = asciiFieldWidth c.fmt
      in (reverse (curCol :: acc), minus (curCol + w) 1)
    go curCol (c :: cs) acc =
      let w = asciiFieldWidth c.fmt
      in go (curCol + w + 1) cs (curCol :: acc)

------------------------------------------------------------------------
-- 2. Fixed-Width Cell Formatting & Parsing
------------------------------------------------------------------------

pow10Nat : Nat -> Double
pow10Nat Z     = 1.0
pow10Nat (S k) = 10.0 * pow10Nat k

fitWidthRight : Nat -> String -> String
fitWidthRight w s =
  let len = length s
  in if len >= w
       then substr (minus len w) w s
       else padLeft w ' ' s

fitWidthLeft : Nat -> String -> String
fitWidthLeft w s =
  let len = length s
  in if len >= w
       then substr 0 w s
       else padRight w ' ' s

formatFixedDecimal : (width : Nat) -> (decimals : Nat) -> Double -> String
formatFixedDecimal w dec x =
  if x /= x
    then fitWidthRight w "NaN"
    else
      let isNeg  = x < 0.0
          absX   = if isNeg then negate x else x
          scale  = pow10Nat dec
          scaled : Integer = cast (absX * scale + 0.5)
          intPart : Integer = div scaled (cast scale)
          fracPart : Integer = mod scaled (cast scale)
          signStr = if isNeg then "-" else ""
          fracStr = if dec == 0
                      then ""
                      else "." ++ padLeft dec '0' (show fracPart)
      in fitWidthRight w (signStr ++ show intPart ++ fracStr)

formatScientific : (expChar : Char) -> (width : Nat) -> (decimals : Nat) -> Double -> String
formatScientific expChar w dec x =
  if x /= x
    then fitWidthRight w "NaN"
    else if x == 0.0
      then
        let frac = if dec == 0 then "" else "." ++ replicate dec '0'
        in fitWidthRight w ("0" ++ frac ++ singleton expChar ++ "+00")
      else
        let isNeg = x < 0.0
            absX  = if isNeg then negate x else x
            e10   : Int = cast (floor (log absX / log 10.0))
            mant  = absX / pow 10.0 (cast e10)
            (normMant, normExp) =
              if mant >= 10.0
                then (mant / 10.0, e10 + 1)
                else if mant < 1.0
                  then (mant * 10.0, e10 - 1)
                  else (mant, e10)
            signedMant = if isNeg then negate normMant else normMant
            mantStr    = trim (formatFixedDecimal (dec + 4) dec signedMant)
            expSign    = if normExp >= 0 then "+" else "-"
            expDigits  = padLeft 2 '0' (show (abs normExp))
        in fitWidthRight w (mantStr ++ singleton expChar ++ expSign ++ expDigits)

public export
formatAsciiCell : (fmt : AsciiFormat) -> AsciiType fmt -> String
formatAsciiCell (AsciiStr w) str     = fitWidthLeft w str
formatAsciiCell (AsciiInt w) val     = fitWidthRight w (show val)
formatAsciiCell (AsciiFixed w d) val = formatFixedDecimal w d val
formatAsciiCell (AsciiExp32 w d) val = formatScientific 'E' w d val
formatAsciiCell (AsciiExp64 w d) val = formatScientific 'D' w d val

public export
formatAsciiRow : {cols : List AsciiColDef} -> AsciiRow cols -> String
formatAsciiRow [] = ""
formatAsciiRow {cols = c :: []} (val :: []) = formatAsciiCell c.fmt val
formatAsciiRow {cols = c :: _} (val :: rest) =
  formatAsciiCell c.fmt val ++ " " ++ formatAsciiRow rest

normalizeExpChar : String -> String
normalizeExpChar s =
  pack (map (\c => if c == 'D' || c == 'd' then 'e' else c) (unpack (trim s)))

public export
parseAsciiCell : (fmt : AsciiFormat) -> String -> Either String (AsciiType fmt)
parseAsciiCell (AsciiStr _) raw = Right (trim raw)
parseAsciiCell (AsciiInt _) raw =
  case parseInteger (trim raw) of
    Just n  => Right n
    Nothing => Left ("Invalid ASCII integer field: '" ++ raw ++ "'")
parseAsciiCell (AsciiFixed _ _) raw =
  let s = trim raw
  in if s == "NaN"
       then Right (0.0 / 0.0)
       else case parseDouble s of
              Just d  => Right d
              Nothing => Left ("Invalid ASCII fixed-point field: '" ++ raw ++ "'")
parseAsciiCell (AsciiExp32 _ _) raw =
  let s = normalizeExpChar raw
  in if s == "NaN"
       then Right (0.0 / 0.0)
       else case parseDouble s of
              Just d  => Right d
              Nothing => Left ("Invalid ASCII E-format field: '" ++ raw ++ "'")
parseAsciiCell (AsciiExp64 _ _) raw =
  let s = normalizeExpChar raw
  in if s == "NaN"
       then Right (0.0 / 0.0)
       else case parseDouble s of
              Just d  => Right d
              Nothing => Left ("Invalid ASCII D-format field: '" ++ raw ++ "'")

------------------------------------------------------------------------
-- 3. ASCII TABLE Header Parser & HDU Serializer / Deserializer
------------------------------------------------------------------------

splitOnDot : String -> (String, Maybe String)
splitOnDot s =
  let chars = unpack s
      (before, after) = break (== '.') chars
  in case after of
       []          => (pack before, Nothing)
       (_ :: rest) => (pack before, Just (pack rest))

public export
parseAsciiTForm : String -> Maybe AsciiFormat
parseAsciiTForm raw =
  case unpack (trim raw) of
    [] => Nothing
    (codeChar :: rest) =>
      let (wStr, dMaybe) = splitOnDot (pack rest)
      in do
        wInt <- parseInteger wStr
        if wInt <= 0
          then Nothing
          else do
            let w : Nat = cast wInt
            case codeChar of
              'A' => Just (AsciiStr w)
              'I' => Just (AsciiInt w)
              'F' => do
                dStr <- dMaybe
                dInt <- parseInteger dStr
                if dInt >= 0 then Just (AsciiFixed w (cast dInt)) else Nothing
              'E' => do
                dStr <- dMaybe
                dInt <- parseInteger dStr
                if dInt >= 0 then Just (AsciiExp32 w (cast dInt)) else Nothing
              'D' => do
                dStr <- dMaybe
                dInt <- parseInteger dStr
                if dInt >= 0 then Just (AsciiExp64 w (cast dInt)) else Nothing
              _ => Nothing

public export
parseAsciiSchema : Nat -> List (String, String) -> Either String (List (AsciiColDef, Nat))
parseAsciiSchema nFields cards = go 1 nFields []
  where
    go : Nat -> Nat -> List (AsciiColDef, Nat) -> Either String (List (AsciiColDef, Nat))
    go _ Z acc = Right (reverse acc)
    go idx (S rem) acc =
      let nStr = show idx
          Just cName = lookupStr ("TTYPE" ++ nStr) cards
            | Nothing => Left ("Missing TTYPE" ++ nStr ++ " in ASCII TABLE")
          Just tformStr = lookupStr ("TFORM" ++ nStr) cards
            | Nothing => Left ("Missing TFORM" ++ nStr ++ " in ASCII TABLE")
          Just tbcolInt = lookupInt ("TBCOL" ++ nStr) cards
            | Nothing => Left ("Missing TBCOL" ++ nStr ++ " in ASCII TABLE")
          Just cFmt = parseAsciiTForm tformStr
            | Nothing => Left ("Unsupported ASCII TFORM" ++ nStr ++ ": " ++ tformStr)
          cUnit = lookupStr ("TUNIT" ++ nStr) cards
      in if tbcolInt <= 0
           then Left ("Invalid non-positive TBCOL" ++ nStr)
           else go (S idx) rem ((MkAsciiColDef cName cFmt cUnit, cast tbcolInt) :: acc)

buildAsciiColCards : Nat -> List AsciiColDef -> List Nat -> List String
buildAsciiColCards _ [] _ = []
buildAsciiColCards idx (c :: cs) tbcols =
  let nStr = show idx
      tbcolVal : Nat = case tbcols of
        (t :: _) => t
        []       => 1
      restCols : List Nat = case tbcols of
        (_ :: ts) => ts
        []        => []
      base = [ makeStringCard ("TTYPE" ++ nStr) c.name ("Column " ++ nStr ++ " name")
             , makeCard       ("TBCOL" ++ nStr) (show tbcolVal) ("Starting column (1-based) for field " ++ nStr)
             , makeStringCard ("TFORM" ++ nStr) (asciiTFormCode c.fmt) ("Fortran format for field " ++ nStr)
             ]
      uCard = case c.unit of
        Just u  => [ makeStringCard ("TUNIT" ++ nStr) u ("Physical unit for field " ++ nStr) ]
        Nothing => []
  in base ++ uCard ++ buildAsciiColCards (S idx) cs restCols

-- Allocate space-padded (0x20) 2880-byte-aligned ASCII TABLE data buffer
public export
createAsciiTableBuffer : AsciiTable -> IO (Maybe (Buffer, Int, Int, List Nat))
createAsciiTableBuffer tbl = do
  let (tbcols, rWidthNat) = computeAsciiLayout tbl.schema
      rWidth   : Int = cast rWidthNat
      nRows    : Int = cast (length tbl.rows)
      rawBytes = rWidth * nRows
      totalLen = paddedSize rawBytes
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  -- FITS Standard §7.2: unused bytes in ASCII TABLE blocks MUST be ASCII spaces (0x20)
  traverse_ (\i => setBits8 buf i 32) [0 .. totalLen - 1]
  writeRows 0 rWidth tbl.rows buf
  pure (Just (buf, totalLen, rWidth, tbcols))
  where
    writeRows : Int -> Int -> List (AsciiRow tbl.schema) -> Buffer -> IO ()
    writeRows _ _ [] _ = pure ()
    writeRows off stride (r :: rs) buf = do
      setString buf off (formatAsciiRow r)
      writeRows (off + stride) stride rs buf

public export
writeAsciiTableExtension : File -> (extName : String) -> (extVer : Int) -> AsciiTable -> IO (Either String ())
writeAsciiTableExtension file extName extVer tbl = do
  Just (tblBuf, paddedBytes, rWidth, tbcols) <- createAsciiTableBuffer tbl
    | Nothing => pure (Left ("Failed to allocate ASCII TABLE buffer for " ++ extName))
  let nRows    = length tbl.rows
      nFields  = length tbl.schema
      colCards = buildAsciiColCards 1 tbl.schema tbcols
      mkCards  = \ds, cs =>
        [ makeStringCard "XTENSION" "TABLE" "ASCII table extension"
        , makeCard "BITPIX"  "8" "8-bit ASCII characters"
        , makeCard "NAXIS"   "2" "2D ASCII table"
        , makeCard "NAXIS1"  (show rWidth) "Width of table row in characters"
        , makeCard "NAXIS2"  (show nRows) "Number of rows in table"
        , makeCard "PCOUNT"  "0" "No special data area"
        , makeCard "GCOUNT"  "1" "One data group"
        , makeCard "TFIELDS" (show nFields) "Number of fields per row"
        , makeStringCard "EXTNAME" extName "Extension name"
        , makeCard "EXTVER"  (show extVer) "Extension version"
        ]
        ++ colCards
        ++ [ makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
           , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
           , fitCard "END"
           ]
  writeHduBlocks file mkCards (Just (tblBuf, paddedBytes))

parseRowAt : Buffer -> (rowOff : Int) -> (cols : List AsciiColDef) -> (tbcols : List Nat)
          -> IO (Either String (AsciiRow cols))
parseRowAt _ _ [] _ = pure (Right [])
parseRowAt buf rowOff (colDef :: restCols) tbcols = do
  let tbcol1 : Nat = case tbcols of
        (t :: _) => t
        []       => 1
      restTbcols : List Nat = case tbcols of
        (_ :: ts) => ts
        []        => []
      relOff : Int = cast (minus tbcol1 1)
      fWidth : Int = cast (asciiFieldWidth colDef.fmt)
  rawStr <- getString buf (rowOff + relOff) fWidth
  case parseAsciiCell colDef.fmt rawStr of
    Left err  => pure (Left err)
    Right val => do
      Right tailVals <- parseRowAt buf rowOff restCols restTbcols
        | Left err => pure (Left err)
      pure (Right (val :: tailVals))

public export
readAsciiTableExtension : Buffer -> Int -> Int -> List (String, String) -> String -> Int
                       -> IO (Either String (LoadedExtension, Int))
readAsciiTableExtension buf hduStart dataStart cards extName extVer = do
  let Just naxis1  = lookupInt "NAXIS1" cards
        | Nothing => pure (Left ("Missing NAXIS1 in ASCII TABLE " ++ extName))
      Just naxis2  = lookupInt "NAXIS2" cards
        | Nothing => pure (Left ("Missing NAXIS2 in ASCII TABLE " ++ extName))
      Just tfields = lookupInt "TFIELDS" cards
        | Nothing => pure (Left ("Missing TFIELDS in ASCII TABLE " ++ extName))
  if naxis1 < 0 || naxis2 < 0 || tfields < 0
    then pure (Left ("Negative dimensions in ASCII TABLE " ++ extName))
    else do
      let rawDataBytes    = naxis1 * naxis2
          paddedDataBytes = paddedSize rawDataBytes
      ok <- verifyHduChecksums buf hduStart dataStart paddedDataBytes
      if not ok
        then pure (Left ("CHECKSUM mismatch in ASCII TABLE extension " ++ extName))
        else case parseAsciiSchema (cast tfields) cards of
          Left err       => pure (Left err)
          Right colSpecs => do
            let cols   = map Builtin.fst colSpecs
                tbcols = map Builtin.snd colSpecs
            Right rows <- readAllRows dataStart naxis1 (cast naxis2) cols tbcols
              | Left err => pure (Left err)
            pure (Right (LoadedAsciiTableExt extName extVer (MkAsciiTable cols rows), dataStart + paddedDataBytes))
  where
    readAllRows : Int -> Int -> Nat -> (cols : List AsciiColDef) -> List Nat
               -> IO (Either String (List (AsciiRow cols)))
    readAllRows _ _ Z _ _ = pure (Right [])
    readAllRows off stride (S rem) cols tbcols = do
      Right row <- parseRowAt buf off cols tbcols
        | Left err => pure (Left err)
      Right rest <- readAllRows (off + stride) stride rem cols tbcols
        | Left err => pure (Left err)
      pure (Right (row :: rest))
