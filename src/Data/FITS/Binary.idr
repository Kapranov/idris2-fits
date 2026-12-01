module Data.FITS.Binary

import Data.Bits
import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.Vect
import Data.FITS.Types

public export
blockSize : Int
blockSize = 2880

public export
paddedSize : Int -> Int
paddedSize rawBytes =
  let rem = mod rawBytes blockSize
  in if rem == 0 then rawBytes else rawBytes + (blockSize - rem)

------------------------------------------------------------------------
-- 1. 80-Byte FITS Header Card Formatting
------------------------------------------------------------------------

public export
fitCard : String -> String
fitCard s =
  if length s >= 80
    then substr 0 80 s
    else padRight 80 ' ' s

public export
formatFitsDouble : Double -> String
formatFitsDouble x =
  pack (map (\c => if c == 'e' then 'E' else c) (unpack (show x)))

public export
makeCard : String -> String -> String -> String
makeCard key val comment =
  let k = padRight 8 ' ' key
      v = padLeft 20 ' ' val
      c = if comment == "" then "" else " / " ++ comment
  in fitCard (k ++ "= " ++ v ++ c)

public export
makeStringCard : String -> String -> String -> String
makeStringCard key val comment =
  let k = padRight 8 ' ' key
      paddedVal = if length val < 8 then padRight 8 ' ' val else val
      q = "'" ++ paddedVal ++ "'"
      v = if length q < 20 then padRight 20 ' ' q else q
      c = if comment == "" then "" else " / " ++ comment
  in fitCard (k ++ "= " ++ v ++ c)

buildTransformCards : WcsTransform -> List String
buildTransformCards (CdeltScale cdelt1 cdelt2) =
  [ makeCard "CDELT1" (formatFitsDouble cdelt1) "Coordinate increment along axis 1"
  , makeCard "CDELT2" (formatFitsDouble cdelt2) "Coordinate increment along axis 2"
  ]
buildTransformCards (CdMatrix cd11 cd12 cd21 cd22) =
  [ makeCard "CD1_1" (formatFitsDouble cd11) "Partial derivative of world 1 wrt pixel 1"
  , makeCard "CD1_2" (formatFitsDouble cd12) "Partial derivative of world 1 wrt pixel 2"
  , makeCard "CD2_1" (formatFitsDouble cd21) "Partial derivative of world 2 wrt pixel 1"
  , makeCard "CD2_2" (formatFitsDouble cd22) "Partial derivative of world 2 wrt pixel 2"
  ]

buildSipTermCards : String -> List (Nat, Nat, Double) -> List String
buildSipTermCards _ [] = []
buildSipTermCards pfx ((p, q, coeff) :: rest) =
  makeCard (pfx ++ "_" ++ show p ++ "_" ++ show q) (formatFitsDouble coeff) "SIP distortion coefficient"
  :: buildSipTermCards pfx rest

buildSipCards : SipCoeffs -> List String
buildSipCards s =
  [ makeCard "A_ORDER" (show s.aOrder) "SIP forward polynomial order axis 1" ]
  ++ buildSipTermCards "A" s.aTerms
  ++ [ makeCard "B_ORDER" (show s.bOrder) "SIP forward polynomial order axis 2" ]
  ++ buildSipTermCards "B" s.bTerms
  ++ (if s.apOrder > 0
        then [ makeCard "AP_ORDER" (show s.apOrder) "SIP inverse polynomial order axis 1" ]
             ++ buildSipTermCards "AP" s.apTerms
        else [])
  ++ (if s.bpOrder > 0
        then [ makeCard "BP_ORDER" (show s.bpOrder) "SIP inverse polynomial order axis 2" ]
             ++ buildSipTermCards "BP" s.bpTerms
        else [])

public export
buildWcsCards : Wcs2D -> List String
buildWcsCards w =
  let base =
        [ makeCard "WCSAXES" "2" "Number of WCS axes"
        , makeStringCard "CTYPE1" w.ctype1 "Coordinate type for axis 1"
        , makeStringCard "CTYPE2" w.ctype2 "Coordinate type for axis 2"
        , makeCard "CRPIX1" (formatFitsDouble w.crpix1) "Reference pixel along axis 1"
        , makeCard "CRPIX2" (formatFitsDouble w.crpix2) "Reference pixel along axis 2"
        , makeCard "CRVAL1" (formatFitsDouble w.crval1) "Coordinate value at reference pixel 1"
        , makeCard "CRVAL2" (formatFitsDouble w.crval2) "Coordinate value at reference pixel 2"
        ]
        ++ buildTransformCards w.transform
        ++ [ makeStringCard "CUNIT1" w.cunit1 "Units of coordinate increment 1"
           , makeStringCard "CUNIT2" w.cunit2 "Units of coordinate increment 2"
           , makeStringCard "RADESYS" w.radesys "Equatorial coordinate system"
           , makeCard "EQUINOX" (formatFitsDouble w.equinox) "Equinox of celestial coordinate system"
           ]
  in case w.sip of
       Just sipCoeffs => base ++ buildSipCards sipCoeffs
       Nothing        => base

public export
buildSpectralCards : SpectralAxis -> List String
buildSpectralCards sp =
  [ makeStringCard "CTYPE3" sp.ctype3 "Coordinate type for spectral axis 3"
  , makeCard "CRPIX3" (formatFitsDouble sp.crpix3) "Reference channel along axis 3"
  , makeCard "CRVAL3" (formatFitsDouble sp.crval3) "Spectral coordinate at reference channel"
  , makeCard "CDELT3" (formatFitsDouble sp.cdelt3) "Spectral increment per channel"
  ]
  ++ (if sp.cunit3 == "" then [] else [ makeStringCard "CUNIT3" sp.cunit3 "Units of spectral axis 3" ])

public export
buildCubeWcsCards : Maybe Wcs2D -> Maybe SpectralAxis -> List String
buildCubeWcsCards Nothing Nothing = []
buildCubeWcsCards (Just w) Nothing = buildWcsCards w
buildCubeWcsCards Nothing (Just sp) =
  [ makeCard "WCSAXES" "3" "Number of WCS axes" ] ++ buildSpectralCards sp
buildCubeWcsCards (Just w) (Just sp) =
  let spatialBody = drop 1 (buildWcsCards w)
  in [ makeCard "WCSAXES" "3" "Number of WCS axes" ]
     ++ spatialBody
     ++ buildSpectralCards sp

------------------------------------------------------------------------
-- 1b. FITS v4.0 CONTINUE Long-String & ESO HIERARCH Card Formatters
------------------------------------------------------------------------

escapeFitsQuotes : String -> String
escapeFitsQuotes s = pack (concatMap (\c => if c == '\'' then ['\'', '\''] else [c]) (unpack s))

-- Split an unescaped string into chunks whose escaped length + trailing '&' fits within maxChunk chars
splitEscapedChunks : (maxChunk : Nat) -> String -> List String
splitEscapedChunks maxChunk raw = go (unpack raw) [] 0 []
  where
    go : List Char -> List Char -> Nat -> List String -> List String
    go [] curRev _ acc = reverse (pack (reverse curRev) :: acc)
    go (c :: cs) curRev curEscLen acc =
      let charEscLen : Nat = if c == '\'' then 2 else 1
      in if curEscLen + charEscLen > maxChunk && curEscLen > 0
           then go (c :: cs) [] 0 (pack (reverse curRev) :: acc)
           else go cs (c :: curRev) (curEscLen + charEscLen) acc

formatContinueTail : List String -> String -> List String
formatContinueTail [] _ = []
formatContinueTail [lastPart] comment =
  let escLast = escapeFitsQuotes lastPart
      base    = "CONTINUE  '" ++ escLast ++ "'"
      full    = if comment == "" then base else base ++ " / " ++ comment
  in [fitCard full]
formatContinueTail (part :: rest) comment =
  let escPart = escapeFitsQuotes part
      card    = fitCard ("CONTINUE  '" ++ escPart ++ "&'")
  in card :: formatContinueTail rest comment

-- Format a string keyword using standard 8-char or HIERARCH prefix, automatically
-- wrapping across FITS v4.0 CONTINUE cards if the value exceeds 68 characters
public export
makeLongStringCards : (key : String) -> (val : String) -> (comment : String) -> List String
makeLongStringCards key val comment =
  let cleanKey    = trim key
      hasHierPfx  = isPrefixOf "HIERARCH " (toUpper cleanKey)
      bareKey     = if hasHierPfx then trim (substr 9 (length cleanKey) cleanKey) else cleanKey
      hasHierChar = any (\c => c == ' ' || c == '.') (unpack bareKey)
      isHier      = hasHierPfx || length bareKey > 8 || hasHierChar
      cardPrefix  = if isHier
                      then "HIERARCH " ++ bareKey ++ " = "
                      else substr 0 8 (padRight 8 ' ' (toUpper bareKey)) ++ "= "
      firstMax : Nat = if length cardPrefix + 3 < 80 then minus 77 (length cardPrefix) else 20
      escFull     = escapeFitsQuotes val
  in if length cardPrefix + length escFull + 2 <= 80
       then
         let base = cardPrefix ++ "'" ++ escFull ++ "'"
             full = if comment == "" then base else base ++ " / " ++ comment
         in [fitCard full]
       else
         case splitEscapedChunks firstMax val of
           [] => [fitCard (cardPrefix ++ "''")]
           [single] =>
             let base = cardPrefix ++ "'" ++ escapeFitsQuotes single ++ "'"
                 full = if comment == "" then base else base ++ " / " ++ comment
             in [fitCard full]
           (firstPart :: restParts) =>
             let firstCard = fitCard (cardPrefix ++ "'" ++ escapeFitsQuotes firstPart ++ "&'")
             in firstCard :: formatContinueTail restParts comment

-- Format a numeric or boolean ESO HIERARCH card (e.g. HIERARCH ESO DET DIT = 120.5 / comment)
public export
makeHierarchCard : (hierKey : String) -> (rawVal : String) -> (comment : String) -> String
makeHierarchCard hierKey rawVal comment =
  let cardPrefix = "HIERARCH " ++ trim hierKey ++ " = "
      base       = cardPrefix ++ trim rawVal
      full       = if comment == "" then base else base ++ " / " ++ comment
  in fitCard full

------------------------------------------------------------------------
-- 2. Column Formats & Byte Width Calculations
------------------------------------------------------------------------

public export
scalarChar : ScalarFormat -> String
scalarChar ScBool    = "L"
scalarChar ScUInt8   = "B"
scalarChar ScInt16   = "I"
scalarChar ScInt32   = "J"
scalarChar ScInt64   = "K"
scalarChar ScFloat32 = "E"
scalarChar ScFloat64 = "D"

public export
tformCode : ColFormat -> Maybe Nat -> String
tformCode (ColScalar sc)  _         = "1" ++ scalarChar sc
tformCode (ColVec n sc)   _         = show n ++ scalarChar sc
tformCode (ColString len) _         = show len ++ "A"
tformCode (ColVla sc)     Nothing   = "1P" ++ scalarChar sc
tformCode (ColVla sc)     (Just mx) = "1P" ++ scalarChar sc ++ "(" ++ show mx ++ ")"
tformCode (ColVla64 sc)   Nothing   = "1Q" ++ scalarChar sc
tformCode (ColVla64 sc)   (Just mx) = "1Q" ++ scalarChar sc ++ "(" ++ show mx ++ ")"
tformCode (ColCutout w h fmt) _     = show (w * h) ++ scalarChar fmt

public export
scalarByteWidth : ScalarFormat -> Int
scalarByteWidth ScBool    = 1
scalarByteWidth ScUInt8   = 1
scalarByteWidth ScInt16   = 2
scalarByteWidth ScInt32   = 4
scalarByteWidth ScInt64   = 8
scalarByteWidth ScFloat32 = 4
scalarByteWidth ScFloat64 = 8

public export
colByteWidth : ColFormat -> Int
colByteWidth (ColScalar sc)      = scalarByteWidth sc
colByteWidth (ColVec n sc)       = cast n * scalarByteWidth sc
colByteWidth (ColVla _)          = 8
colByteWidth (ColVla64 _)        = 16
colByteWidth (ColString len)     = cast len
colByteWidth (ColCutout w h fmt) = cast (w * h) * scalarByteWidth fmt

public export
rowByteWidth : List ColDef -> Int
rowByteWidth [] = 0
rowByteWidth (c :: cs) = colByteWidth c.fmt + rowByteWidth cs

cellHeapBytes : (fmt : ColFormat) -> ColType fmt -> Int
cellHeapBytes (ColVla sc)   val = cast (length val) * scalarByteWidth sc
cellHeapBytes (ColVla64 sc) val = cast (length val) * scalarByteWidth sc
cellHeapBytes _             _   = 0

public export
rowHeapBytes : {cols : List ColDef} -> BinRow cols -> Int
rowHeapBytes [] = 0
rowHeapBytes {cols = c :: _} (val :: rest) =
  cellHeapBytes c.fmt val + rowHeapBytes rest

public export
tableHeapBytes : {cols : List ColDef} -> List (BinRow cols) -> Int
tableHeapBytes [] = 0
tableHeapBytes (r :: rs) = rowHeapBytes r + tableHeapBytes rs

cellVlaLen : (fmt : ColFormat) -> ColType fmt -> Nat
cellVlaLen (ColVla _)   val = length val
cellVlaLen (ColVla64 _) val = length val
cellVlaLen _            _   = 0

maxRowVlaLens : {cols : List ColDef} -> BinRow cols -> List Nat -> List Nat
maxRowVlaLens [] _ = []
maxRowVlaLens {cols = c :: _} (val :: rest) prevMaxes =
  let curMax : Nat = case prevMaxes of
        (m :: _) => m
        []       => 0
      tailMaxes : List Nat = case prevMaxes of
        (_ :: ms) => ms
        []        => []
      thisLen : Nat = cellVlaLen c.fmt val
  in max curMax thisLen :: maxRowVlaLens rest tailMaxes

public export
tableMaxVlaLens : (cols : List ColDef) -> List (BinRow cols) -> List Nat
tableMaxVlaLens cols [] = replicate (length cols) 0
tableMaxVlaLens cols (r :: rs) = maxRowVlaLens r (tableMaxVlaLens cols rs)

------------------------------------------------------------------------
-- 3. Big-Endian IEEE 754 & Buffer Word Primitives
------------------------------------------------------------------------

public export
doubleToFloat32Bits : Double -> Bits32
doubleToFloat32Bits x =
  if x /= x
    then 0x7FC00000
    else
      let signBit : Bits32 = if x < 0.0 then 0x80000000 else 0x00000000
          absX = if x < 0.0 then negate x else x
      in if absX == 0.0
           then signBit
           else if absX > 3.4028234663852886e38
             then signBit .|. 0x7F800000
             else normalize absX 127 signBit
  where
    normalize : Double -> Int -> Bits32 -> Bits32
    normalize m exp sBit =
      if exp <= 0
        then
          let scaled : Bits32 = cast (m * 8388608.0 + 0.5)
          in sBit .|. (scaled .&. 0x007FFFFF)
        else if m >= 2.0
          then normalize (m / 2.0) (exp + 1) sBit
          else if m < 1.0
            then normalize (m * 2.0) (exp - 1) sBit
            else
              let mantissa : Bits32 = cast ((m - 1.0) * 8388608.0 + 0.5)
                  overflowed : (Int, Bits32) =
                    if mantissa >= 0x00800000
                      then (exp + 1, 0)
                      else (exp, mantissa)
                  (finalExp, finalMant) = overflowed
              in if finalExp >= 255
                   then sBit .|. 0x7F800000
                   else
                     let expBits : Bits32 = shiftL (cast finalExp .&. 0xFF) 23
                     in sBit .|. expBits .|. (finalMant .&. 0x007FFFFF)

public export
doubleToFloat64Bits : Double -> Bits64
doubleToFloat64Bits x =
  if x /= x
    then 0x7FF8000000000000
    else
      let signBit : Bits64 = if x < 0.0 then 0x8000000000000000 else 0x0000000000000000
          absX = if x < 0.0 then negate x else x
      in if absX == 0.0
           then signBit
           else if absX > 1.7976931348623157e308
             then signBit .|. 0x7FF0000000000000
             else normalize absX 1023 signBit
  where
    normalize : Double -> Int -> Bits64 -> Bits64
    normalize m exp sBit =
      if exp <= 0
        then
          let scaled : Bits64 = cast (m * 4503599627370496.0 + 0.5)
          in sBit .|. (scaled .&. 0x000FFFFFFFFFFFFF)
        else if m >= 2.0
          then normalize (m / 2.0) (exp + 1) sBit
          else if m < 1.0
            then normalize (m * 2.0) (exp - 1) sBit
            else
              let mantissa : Bits64 = cast ((m - 1.0) * 4503599627370496.0 + 0.5)
                  overflowed : (Int, Bits64) =
                    if mantissa >= 0x0010000000000000
                      then (exp + 1, 0)
                      else (exp, mantissa)
                  (finalExp, finalMant) = overflowed
              in if finalExp >= 2047
                   then sBit .|. 0x7FF0000000000000
                   else
                     let expBits : Bits64 = shiftL (cast finalExp .&. 0x7FF) 52
                     in sBit .|. expBits .|. (finalMant .&. 0x000FFFFFFFFFFFFF)

public export
float32BitsToDouble : Bits32 -> Double
float32BitsToDouble bits =
  let sign : Double = if (bits .&. 0x80000000) /= 0 then -1.0 else 1.0
      expBits : Int   = cast (shiftR bits 23 .&. 0xFF)
      mant : Bits32   = bits .&. 0x007FFFFF
  in if expBits == 255
       then if mant == 0 then sign * (1.0 / 0.0) else (0.0 / 0.0)
       else if expBits == 0
         then if mant == 0
                then sign * 0.0
                else sign * (cast mant / 8388608.0) * pow 2.0 (-126.0)
         else
           let frac : Double = 1.0 + (cast mant / 8388608.0)
           in sign * frac * pow 2.0 (cast (expBits - 127))

public export
float64BitsToDouble : Bits64 -> Double
float64BitsToDouble bits =
  let sign : Double = if (bits .&. 0x8000000000000000) /= 0 then -1.0 else 1.0
      expBits : Int   = cast (shiftR bits 52 .&. 0x7FF)
      mant : Bits64   = bits .&. 0x000FFFFFFFFFFFFF
  in if expBits == 2047
       then if mant == 0 then sign * (1.0 / 0.0) else (0.0 / 0.0)
       else if expBits == 0
         then if mant == 0
                then sign * 0.0
                else sign * (cast mant / 4503599627370496.0) * pow 2.0 (-1022.0)
         else
           let frac : Double = 1.0 + (cast mant / 4503599627370496.0)
           in sign * frac * pow 2.0 (cast (expBits - 1023))

public export
writeBits16BE : Buffer -> Int -> Bits16 -> IO ()
writeBits16BE buf off word =
  let b0 : Bits8 = cast (shiftR word 8 .&. 0xFF)
      b1 : Bits8 = cast (word .&. 0xFF)
  in do
    setBits8 buf off b0
    setBits8 buf (off + 1) b1

public export
writeBits32BE : Buffer -> Int -> Bits32 -> IO ()
writeBits32BE buf off word =
  let b0 : Bits8 = cast (shiftR word 24 .&. 0xFF)
      b1 : Bits8 = cast (shiftR word 16 .&. 0xFF)
      b2 : Bits8 = cast (shiftR word 8  .&. 0xFF)
      b3 : Bits8 = cast (word .&. 0xFF)
  in do
    setBits8 buf off b0
    setBits8 buf (off + 1) b1
    setBits8 buf (off + 2) b2
    setBits8 buf (off + 3) b3

public export
writeBits64BE : Buffer -> Int -> Bits64 -> IO ()
writeBits64BE buf off word =
  let hi : Bits32 = cast (shiftR word 32 .&. 0xFFFFFFFF)
      lo : Bits32 = cast (word .&. 0xFFFFFFFF)
  in do
    writeBits32BE buf off hi
    writeBits32BE buf (off + 4) lo

public export
readBits16BE : Buffer -> Int -> IO Bits16
readBits16BE buf off = do
  b0 <- getBits8 buf off
  b1 <- getBits8 buf (off + 1)
  pure (shiftL (cast b0) 8 .|. cast b1)

public export
readBits32BE : Buffer -> Int -> IO Bits32
readBits32BE buf off = do
  b0 <- getBits8 buf off
  b1 <- getBits8 buf (off + 1)
  b2 <- getBits8 buf (off + 2)
  b3 <- getBits8 buf (off + 3)
  let w0 : Bits32 = shiftL (cast b0) 24
      w1 : Bits32 = shiftL (cast b1) 16
      w2 : Bits32 = shiftL (cast b2) 8
      w3 : Bits32 = cast b3
  pure (w0 .|. w1 .|. w2 .|. w3)

public export
readBits64BE : Buffer -> Int -> IO Bits64
readBits64BE buf off = do
  hi <- readBits32BE buf off
  lo <- readBits32BE buf (off + 4)
  pure (shiftL (cast hi) 32 .|. cast lo)

------------------------------------------------------------------------
-- 4. Image Pixel & BINTABLE Row Codecs (Scalar, Vector, 1P, & 1Q)
------------------------------------------------------------------------

public export
writePixelBE : Buffer -> Int -> BitPix a -> a -> IO ()
writePixelBE buf idx UInt8 val = setBits8 buf idx val
writePixelBE buf idx UInt16 val = writeBits16BE buf (idx * 2) (xor val 0x8000)
writePixelBE buf idx UInt32 val = writeBits32BE buf (idx * 4) (xor val 0x80000000)
writePixelBE buf idx Float32 val = writeBits32BE buf (idx * 4) (doubleToFloat32Bits val)
writePixelBE buf idx Float64 val = writeBits64BE buf (idx * 8) (doubleToFloat64Bits val)

public export
readPixelBE : Buffer -> Int -> BitPix a -> IO a
readPixelBE buf off UInt8 = getBits8 buf off
readPixelBE buf off UInt16 = do
  signedVal <- readBits16BE buf off
  pure (xor signedVal 0x8000)
readPixelBE buf off UInt32 = do
  signedVal <- readBits32BE buf off
  pure (xor signedVal 0x80000000)
readPixelBE buf off Float32 = do
  bits <- readBits32BE buf off
  pure (float32BitsToDouble bits)
readPixelBE buf off Float64 = do
  bits <- readBits64BE buf off
  pure (float64BitsToDouble bits)

public export
writeScalarBE : Buffer -> Int -> (sc : ScalarFormat) -> ScalarType sc -> IO Int
writeScalarBE buf off ScBool b = do
  setBits8 buf off (if b then 84 else 70)
  pure (off + 1)
writeScalarBE buf off ScUInt8 v = do
  setBits8 buf off v
  pure (off + 1)
writeScalarBE buf off ScInt16 v = do
  writeBits16BE buf off (cast v)
  pure (off + 2)
writeScalarBE buf off ScInt32 v = do
  writeBits32BE buf off (cast v)
  pure (off + 4)
writeScalarBE buf off ScInt64 v = do
  writeBits64BE buf off (cast v)
  pure (off + 8)
writeScalarBE buf off ScFloat32 v = do
  writeBits32BE buf off (doubleToFloat32Bits v)
  pure (off + 4)
writeScalarBE buf off ScFloat64 v = do
  writeBits64BE buf off (doubleToFloat64Bits v)
  pure (off + 8)

public export
readScalarBE : Buffer -> Int -> (sc : ScalarFormat) -> IO (ScalarType sc, Int)
readScalarBE buf off ScBool = do
  b <- getBits8 buf off
  pure (b == 84, off + 1)
readScalarBE buf off ScUInt8 = do
  v <- getBits8 buf off
  pure (v, off + 1)
readScalarBE buf off ScInt16 = do
  w <- readBits16BE buf off
  pure (cast w, off + 2)
readScalarBE buf off ScInt32 = do
  w <- readBits32BE buf off
  pure (cast w, off + 4)
readScalarBE buf off ScInt64 = do
  w <- readBits64BE buf off
  pure (cast w, off + 8)
readScalarBE buf off ScFloat32 = do
  bits <- readBits32BE buf off
  pure (float32BitsToDouble bits, off + 4)
readScalarBE buf off ScFloat64 = do
  bits <- readBits64BE buf off
  pure (float64BitsToDouble bits, off + 8)

writeScalarVectBE : Buffer -> Int -> (sc : ScalarFormat) -> Vect n (ScalarType sc) -> IO Int
writeScalarVectBE _ off _ [] = pure off
writeScalarVectBE buf off sc (x :: xs) = do
  nextOff <- writeScalarBE buf off sc x
  writeScalarVectBE buf nextOff sc xs

readScalarVectBE : Buffer -> Int -> (n : Nat) -> (sc : ScalarFormat) -> IO (Vect n (ScalarType sc), Int)
readScalarVectBE _ off Z _ = pure ([], off)
readScalarVectBE buf off (S k) sc = do
  (x, nextOff) <- readScalarBE buf off sc
  (xs, endOff) <- readScalarVectBE buf nextOff k sc
  pure (x :: xs, endOff)

writeScalarListBE : Buffer -> Int -> (sc : ScalarFormat) -> List (ScalarType sc) -> IO Int
writeScalarListBE _ off _ [] = pure off
writeScalarListBE buf off sc (x :: xs) = do
  nextOff <- writeScalarBE buf off sc x
  writeScalarListBE buf nextOff sc xs

readScalarListBE : Buffer -> Int -> Nat -> (sc : ScalarFormat) -> IO (List (ScalarType sc))
readScalarListBE _ _ Z _ = pure []
readScalarListBE buf off (S k) sc = do
  (x, nextOff) <- readScalarBE buf off sc
  xs <- readScalarListBE buf nextOff k sc
  pure (x :: xs)

readHeapSlice : Buffer -> (heapBase : Int) -> (nelem : Int) -> (relOff : Int)
             -> (sc : ScalarFormat) -> IO (List (ScalarType sc))
readHeapSlice buf heapBase nelem relOff sc =
  if nelem <= 0
    then pure []
    else readScalarListBE buf (heapBase + relOff) (cast nelem) sc

-- Helper to write a 2D Vect h (Vect w a) row-by-row into a Buffer
writeCutoutBE : Buffer -> Int -> (sc : ScalarFormat) -> List (Vect w (ScalarType sc)) -> IO Int
writeCutoutBE _ off _ [] = pure off
writeCutoutBE buf off sc (row :: rows) = do
  nextOff <- writeRowElems off (toList row)
  writeCutoutBE buf nextOff sc rows
  where
    writeRowElems : Int -> List (ScalarType sc) -> IO Int
    writeRowElems curOff [] = pure curOff
    writeRowElems curOff (v :: vs) = do
      nextOff <- writeScalarBE buf curOff sc v
      writeRowElems nextOff vs

-- Helper to read a 2D Vect h (Vect w a) row-by-row from a Buffer
readCutoutBE : Buffer -> Int -> (w : Nat) -> (h : Nat) -> (sc : ScalarFormat) -> IO (Vect h (Vect w (ScalarType sc)), Int)
readCutoutBE _ off _ Z _ = pure ([], off)
readCutoutBE buf off w (S remH) sc = do
  (row, nextOff) <- readRowElems off w
  (restRows, finalOff) <- readCutoutBE buf nextOff w remH sc
  pure (row :: restRows, finalOff)
  where
    readRowElems : Int -> (remW : Nat) -> IO (Vect remW (ScalarType sc), Int)
    readRowElems curOff Z = pure ([], curOff)
    readRowElems curOff (S k) = do
      (v, nextOff) <- readScalarBE buf curOff sc
      (vs, endOff) <- readRowElems nextOff k
      pure (v :: vs, endOff)

public export
writeCellVlaBE : Buffer -> (heapBase : Int) -> (mainOff : Int) -> (relHeapOff : Int)
              -> (fmt : ColFormat) -> ColType fmt -> IO (Int, Int)
writeCellVlaBE buf _ off heapOff (ColScalar sc) val = do
  nextOff <- writeScalarBE buf off sc val
  pure (nextOff, heapOff)
writeCellVlaBE buf _ off heapOff (ColVec _ sc) vec = do
  nextOff <- writeScalarVectBE buf off sc vec
  pure (nextOff, heapOff)
writeCellVlaBE buf _ off heapOff (ColString len) str = do
  let padded = if length str >= len then substr 0 len str else padRight len ' ' str
  setString buf off padded
  pure (off + cast len, heapOff)
writeCellVlaBE buf _ mainOff relHeapOff (ColCutout _ _ sc) grid = do
  nextOff <- writeCutoutBE buf mainOff sc (toList grid)
  pure (nextOff, relHeapOff)
writeCellVlaBE buf heapBase off heapOff (ColVla sc) elems = do
  let nelem : Bits32 = cast (length elems)
      hOff  : Bits32 = cast heapOff
  writeBits32BE buf off nelem
  writeBits32BE buf (off + 4) hOff
  endAbsHeapOff <- writeScalarListBE buf (heapBase + heapOff) sc elems
  pure (off + 8, endAbsHeapOff - heapBase)
writeCellVlaBE buf heapBase off heapOff (ColVla64 sc) elems = do
  let nelem64 : Bits64 = cast (length elems)
      hOff64  : Bits64 = cast heapOff
  writeBits64BE buf off nelem64
  writeBits64BE buf (off + 8) hOff64
  endAbsHeapOff <- writeScalarListBE buf (heapBase + heapOff) sc elems
  pure (off + 16, endAbsHeapOff - heapBase)

public export
readCellVlaBE : Buffer -> (heapBase : Int) -> (mainOff : Int)
             -> (fmt : ColFormat) -> IO (ColType fmt, Int)
readCellVlaBE buf _ off (ColScalar sc)  = readScalarBE buf off sc
readCellVlaBE buf _ off (ColVec n sc)   = readScalarVectBE buf off n sc
readCellVlaBE buf _ off (ColString len) = do
  raw <- getString buf off (cast len)
  pure (trim raw, off + cast len)
readCellVlaBE buf _ mainOff (ColCutout w h sc) =
  readCutoutBE buf mainOff w h sc
readCellVlaBE buf heapBase off (ColVla sc) = do
  nelemWord  <- readBits32BE buf off
  relOffWord <- readBits32BE buf (off + 4)
  elems <- readHeapSlice buf heapBase (cast nelemWord) (cast relOffWord) sc
  pure (elems, off + 8)
readCellVlaBE buf heapBase off (ColVla64 sc) = do
  nelemWord64  <- readBits64BE buf off
  relOffWord64 <- readBits64BE buf (off + 8)
  elems <- readHeapSlice buf heapBase (cast nelemWord64) (cast relOffWord64) sc
  pure (elems, off + 16)

public export
writeBinRowVlaBE : Buffer -> Int -> Int -> Int -> {cols : List ColDef} -> BinRow cols -> IO (Int, Int)
writeBinRowVlaBE _ _ off heapOff [] = pure (off, heapOff)
writeBinRowVlaBE buf heapBase off heapOff {cols = c :: _} (val :: rest) = do
  (nextOff, nextHeapOff) <- writeCellVlaBE buf heapBase off heapOff c.fmt val
  writeBinRowVlaBE buf heapBase nextOff nextHeapOff rest

public export
readBinRowVlaBE : Buffer -> Int -> Int -> (cols : List ColDef) -> IO (BinRow cols, Int)
readBinRowVlaBE _ _ off [] = pure ([], off)
readBinRowVlaBE buf heapBase off (c :: cs) = do
  (val, nextOff) <- readCellVlaBE buf heapBase off c.fmt
  (rest, endOff) <- readBinRowVlaBE buf heapBase nextOff cs
  pure (val :: rest, endOff)
