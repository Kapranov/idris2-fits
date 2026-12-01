module Data.FITS.Header

import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.FITS.Types
import Data.FITS.Binary

------------------------------------------------------------------------
-- 1. 80-Byte FITS Card & HDU Header Extraction
------------------------------------------------------------------------

public export
stripQuotes : String -> String
stripQuotes s =
  let trimmed = trim s
      chars   = unpack trimmed
  in case chars of
       ('\'' :: rest) =>
         case reverse rest of
           ('\'' :: innerRev) => trim (pack (reverse innerRev))
           _                  => trimmed
       _ => trimmed

public export
stripComment : String -> String
stripComment s = go False [] (unpack s)
  where
    go : Bool -> List Char -> List Char -> String
    go _ acc [] = trim (pack (reverse acc))
    go inQuote acc ('\'' :: cs) = go (not inQuote) ('\'' :: acc) cs
    go False acc ('/' :: _) = trim (pack (reverse acc))
    go inQuote acc (c :: cs) = go inQuote (c :: acc) cs

public export
parseCard : String -> Maybe (String, String)
parseCard card =
  let key  = trim (substr 0 8 card)
      ind  = substr 8 2 card
      rest = substr 10 70 card
  in if key == "" || key == "COMMENT" || key == "HISTORY"
       then Nothing
       else if key == "END"
         then Just ("END", "")
         else if ind == "= "
           then Just (key, stripComment rest)
           else Nothing

public export
extractHduHeader : Buffer -> Int -> Int -> IO (Either String (List (String, String), Int))
extractHduHeader buf hduStart totalBytes = go hduStart []
  where
    go : Int -> List (String, String) -> IO (Either String (List (String, String), Int))
    go off acc =
      if off + 80 > totalBytes
        then pure (Left "Unexpected EOF while reading FITS header")
        else do
          cardStr <- getString buf off 80
          case parseCard cardStr of
            Just ("END", _) =>
              let hdrLen    = (off + 80) - hduStart
                  dataStart = hduStart + paddedSize hdrLen
              in pure (Right (reverse acc, dataStart))
            Just kv => go (off + 80) (kv :: acc)
            Nothing => go (off + 80) acc

------------------------------------------------------------------------
-- 2. Typed Keyword Lookups
------------------------------------------------------------------------

public export
lookupStr : String -> List (String, String) -> Maybe String
lookupStr k cards = map stripQuotes (lookup k cards)

public export
lookupInt : String -> List (String, String) -> Maybe Int
lookupInt k cards = lookup k cards >>= parseInteger

public export
lookupDouble : String -> List (String, String) -> Maybe Double
lookupDouble k cards = lookup k cards >>= parseDouble

------------------------------------------------------------------------
-- 3. 2D WCS & TAN-SIP Polynomial Distortion Header Parser
------------------------------------------------------------------------

collectSipTerms : String -> Nat -> List (String, String) -> List (Nat, Nat, Double)
collectSipTerms pfx maxOrd cards =
  let indices = [0 .. maxOrd]
  in mapMaybe (\(p, q) =>
       if p + q > maxOrd
         then Nothing
         else map (\val => (p, q, val)) (lookupDouble (pfx ++ "_" ++ show p ++ "_" ++ show q) cards)
     ) [ (p, q) | p <- indices, q <- indices ]

public export
parseSip : List (String, String) -> Maybe SipCoeffs
parseSip cards = do
  aOrdInt <- lookupInt "A_ORDER" cards
  bOrdInt <- lookupInt "B_ORDER" cards
  if aOrdInt < 0 || bOrdInt < 0
    then Nothing
    else do
      let aOrd  : Nat = cast aOrdInt
          bOrd  : Nat = cast bOrdInt
          apOrd : Nat = maybe 0 (\n => if n > 0 then cast n else 0) (lookupInt "AP_ORDER" cards)
          bpOrd : Nat = maybe 0 (\n => if n > 0 then cast n else 0) (lookupInt "BP_ORDER" cards)
          aTms  = collectSipTerms "A" aOrd cards
          bTms  = collectSipTerms "B" bOrd cards
          apTms = if apOrd > 0 then collectSipTerms "AP" apOrd cards else []
          bpTms = if bpOrd > 0 then collectSipTerms "BP" bpOrd cards else []
      pure (MkSipCoeffs aOrd bOrd aTms bTms apOrd bpOrd apTms bpTms)

public export
parseWcs : List (String, String) -> Maybe Wcs2D
parseWcs cards = do
  ct1 <- lookupStr "CTYPE1" cards
  ct2 <- lookupStr "CTYPE2" cards
  px1 <- lookupDouble "CRPIX1" cards
  px2 <- lookupDouble "CRPIX2" cards
  vl1 <- lookupDouble "CRVAL1" cards
  vl2 <- lookupDouble "CRVAL2" cards
  let cu1 = fromMaybe "deg" (lookupStr "CUNIT1" cards)
      cu2 = fromMaybe "deg" (lookupStr "CUNIT2" cards)
      rad = fromMaybe "ICRS" (lookupStr "RADESYS" cards)
      eqx = fromMaybe 2000.0 (lookupDouble "EQUINOX" cards)
  trans <- case (lookupDouble "CD1_1" cards, lookupDouble "CD1_2" cards,
                 lookupDouble "CD2_1" cards, lookupDouble "CD2_2" cards) of
             (Just c11, Just c12, Just c21, Just c22) =>
               Just (CdMatrix c11 c12 c21 c22)
             _ => do
               d1 <- lookupDouble "CDELT1" cards
               d2 <- lookupDouble "CDELT2" cards
               Just (CdeltScale d1 d2)
  pure (MkWcs2D ct1 ct2 px1 px2 vl1 vl2 trans cu1 cu2 rad eqx (parseSip cards))

public export
parseSpectralAxis : List (String, String) -> Maybe SpectralAxis
parseSpectralAxis cards = do
  ct3 <- lookupStr "CTYPE3" cards
  px3 <- lookupDouble "CRPIX3" cards
  vl3 <- lookupDouble "CRVAL3" cards
  dl3 <- lookupDouble "CDELT3" cards
  let cu3 = fromMaybe "" (lookupStr "CUNIT3" cards)
  pure (MkSpectralAxis ct3 px3 vl3 dl3 cu3)

------------------------------------------------------------------------
-- 4. BINTABLE TFORMn & Schema Parser (Scalar, Vector, 1P, & 1Q)
------------------------------------------------------------------------

parseScalarCode : Char -> Maybe ScalarFormat
parseScalarCode 'L' = Just ScBool
parseScalarCode 'B' = Just ScUInt8
parseScalarCode 'I' = Just ScInt16
parseScalarCode 'J' = Just ScInt32
parseScalarCode 'K' = Just ScInt64
parseScalarCode 'E' = Just ScFloat32
parseScalarCode 'D' = Just ScFloat64
parseScalarCode _   = Nothing

stripMaxHint : String -> String
stripMaxHint s = pack (takeWhile (/= '(') (unpack (trim s)))

public export
parseTForm : String -> Maybe ColFormat
parseTForm raw =
  let tf = stripMaxHint raw
  in case reverse (unpack tf) of
       [] => Nothing
       (codeChar :: revPrefix) =>
         case reverse revPrefix of
           ('1' :: 'P' :: []) => map ColVla (parseScalarCode codeChar)
           ('P' :: [])        => map ColVla (parseScalarCode codeChar)
           ('1' :: 'Q' :: []) => map ColVla64 (parseScalarCode codeChar)
           ('Q' :: [])        => map ColVla64 (parseScalarCode codeChar)
           digits => do
             let numStr = pack digits
             repCount : Nat <- if numStr == ""
                                 then Just 1
                                 else do
                                   n <- parseInteger numStr
                                   if n >= 0 then Just (cast n) else Nothing
             if codeChar == 'A'
               then Just (ColString repCount)
               else do
                 sc <- parseScalarCode codeChar
                 if repCount == 1
                   then Just (ColScalar sc)
                   else Just (ColVec repCount sc)

public export
parseSchema : Nat -> List (String, String) -> Either String (List ColDef)
parseSchema nFields cards = go 1 nFields []
  where
    go : Nat -> Nat -> List ColDef -> Either String (List ColDef)
    go _ Z acc = Right (reverse acc)
    go idx (S rem) acc =
      let nStr = show idx
          Just cName = lookupStr ("TTYPE" ++ nStr) cards
            | Nothing => Left ("Missing TTYPE" ++ nStr)
          Just tformStr = lookupStr ("TFORM" ++ nStr) cards
            | Nothing => Left ("Missing TFORM" ++ nStr)
          Just cFmt = parseTForm tformStr
            | Nothing => Left ("Unsupported TFORM" ++ nStr ++ ": " ++ tformStr)
          cUnit = lookupStr ("TUNIT" ++ nStr) cards
      in go (S idx) rem (MkColDef cName cFmt cUnit :: acc)
