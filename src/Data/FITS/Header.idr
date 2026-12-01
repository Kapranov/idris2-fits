module Data.FITS.Header

import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.FITS.Types
import Data.FITS.Binary

------------------------------------------------------------------------
-- 1. 80-Byte FITS Card Parser (with FITS v4.0 CONTINUE & ESO HIERARCH)
------------------------------------------------------------------------


-- Parse a FITS single-quoted string starting at the opening quote, unescaping '' -> '
-- Returns (unescapedString, hadClosingQuote)
parseFitsQuoted : List Char -> List Char -> (String, Bool)
parseFitsQuoted [] acc = (pack (reverse acc), False)
parseFitsQuoted ('\'' :: '\'' :: rest) acc = parseFitsQuoted rest ('\'' :: acc)
parseFitsQuoted ('\'' :: _) acc = (pack (reverse acc), True)
parseFitsQuoted (c :: rest) acc = parseFitsQuoted rest (c :: acc)

-- Strip inline '/ comment' outside single quotes for unquoted values
stripInlineComment : List Char -> List Char -> String
stripInlineComment [] acc = trim (pack (reverse acc))
stripInlineComment ('/' :: _) acc = trim (pack (reverse acc))
stripInlineComment (c :: cs) acc = stripInlineComment cs (c :: acc)

-- Parse the right-hand side of '=' into (parsedValue, isQuotedString)
parseRhsValue : String -> (String, Bool)
parseRhsValue rhsRaw =
  let trimmed = trim rhsRaw
  in case unpack trimmed of
       ('\'' :: rest) =>
         let (strVal, _) = parseFitsQuoted rest []
         in (strVal, True)
       chars =>
         (stripInlineComment chars [], False)

-- Check if a 80-byte card is a FITS v4.0 CONTINUE card (bytes 1..8 = "CONTINUE", bytes 9..10 = "  ")
parseContinueCard : String -> Maybe String
parseContinueCard card80 =
  let kw = substr 0 8 card80
      sep = substr 8 2 card80
  in if kw == "CONTINUE" && sep == "  "
       then
         let rhs = trim (substr 10 70 card80)
         in case unpack rhs of
              ('\'' :: rest) => Just (fst (parseFitsQuoted rest []))
              _              => Nothing
       else Nothing

-- Strip trailing '&' continuation marker if present
stripAmpersand : String -> (String, Bool)
stripAmpersand s =
  case reverse (unpack s) of
    ('&' :: revRest) => (pack (reverse revRest), True)
    _                => (s, False)

-- Consume consecutive CONTINUE cards while string ends with '&'
collectContinuedString : String -> List String -> (String, List String)
collectContinuedString curStr remCards =
  let (stripped, hasAmp) = stripAmpersand curStr
  in if not hasAmp
       then (curStr, remCards)
       else case remCards of
         [] => (stripped, [])
         (nextCard :: rest) =>
           case parseContinueCard nextCard of
             Nothing => (stripped, remCards)
             Just contStr =>
               let (tailJoined, finalRem) = collectContinuedString contStr rest
               in (stripped ++ tailJoined, finalRem)

-- Split a HIERARCH card payload (bytes 9..80) at the first '=' outside quotes
splitHierarchEq : List Char -> Bool -> List Char -> Maybe (String, String)
splitHierarchEq [] _ _ = Nothing
splitHierarchEq ('\'' :: cs) inQ acc = splitHierarchEq cs (not inQ) ('\'' :: acc)
splitHierarchEq ('=' :: cs) False acc = Just (trim (pack (reverse acc)), pack cs)
splitHierarchEq (c :: cs) inQ acc = splitHierarchEq cs inQ (c :: acc)

-- Parse a single logical header entry (consuming any trailing CONTINUE cards)
parseLogicalCard : String -> List String -> (Maybe (String, String), List String)
parseLogicalCard card80 restCards =
  let kw8 = trim (substr 0 8 card80)
  in if kw8 == "" || kw8 == "COMMENT" || kw8 == "HISTORY" || kw8 == "CONTINUE"
       then (Nothing, restCards)
       else if kw8 == "HIERARCH"
         then
           let payload = substr 9 71 card80
           in case splitHierarchEq (unpack payload) False [] of
                Nothing => (Nothing, restCards)
                Just (hierName, rhsRaw) =>
                  let (val, isStr) = parseRhsValue rhsRaw
                      fullKey      = "HIERARCH " ++ hierName
                  in if isStr
                       then
                         let (joined, rem) = collectContinuedString val restCards
                         in (Just (fullKey, joined), rem)
                       else (Just (fullKey, val), restCards)
         else if substr 8 2 card80 /= "= "
           then (Nothing, restCards)
           else
             let rhsRaw       = substr 10 70 card80
                 (val, isStr) = parseRhsValue rhsRaw
             in if isStr
                  then
                    let (joined, rem) = collectContinuedString val restCards
                    in (Just (kw8, joined), rem)
                  else (Just (kw8, val), restCards)

-- Parse a list of raw 80-character header cards into (KEY, VALUE) pairs
public export
parseAllHeaderCards : List String -> List (String, String)
parseAllHeaderCards [] = []
parseAllHeaderCards (c :: cs) =
  let (entry, rem) = parseLogicalCard c cs
  in case entry of
       Just kv => kv :: parseAllHeaderCards rem
       Nothing => parseAllHeaderCards rem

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
extractHduHeader : Buffer -> (startOff : Int) -> (fileBytes : Int) -> IO (Either String (List (String, String), Int))
extractHduHeader buf startOff fileBytes = readBlocks startOff []
  where
    readCardsInBlock : Int -> Int -> List String -> IO (Either String (Either (List String) (List (String, String), Int)))
    readCardsInBlock blockOff cardIdx revCards =
      if cardIdx >= 36
        then pure (Right (Left revCards))
        else do
          let cardOff = blockOff + cardIdx * 80
          cardStr <- getString buf cardOff 80
          if trim (substr 0 8 cardStr) == "END"
            then pure (Right (Right (parseAllHeaderCards (reverse revCards), blockOff + 2880)))
            else readCardsInBlock blockOff (cardIdx + 1) (cardStr :: revCards)

    readBlocks : Int -> List String -> IO (Either String (List (String, String), Int))
    readBlocks blockOff revCards =
      if blockOff + 2880 > fileBytes
        then pure (Left "Unexpected EOF while scanning FITS header for END card")
        else do
          res <- readCardsInBlock blockOff 0 revCards
          case res of
            Left err                  => pure (Left err)
            Right (Left nextRevCards) => readBlocks (blockOff + 2880) nextRevCards
            Right (Right done)        => pure (Right done)

------------------------------------------------------------------------
-- 2. Typed Keyword Lookups
------------------------------------------------------------------------

public export
lookupStr : String -> List (String, String) -> Maybe String
lookupStr k cards = map trim (lookup k cards)

public export
lookupInt : String -> List (String, String) -> Maybe Int
lookupInt k cards = lookup k cards >>= parseInteger

public export
lookupDouble : String -> List (String, String) -> Maybe Double
lookupDouble k cards = lookup k cards >>= parseDouble

-- Look up a HIERARCH keyword either with or without the "HIERARCH " prefix
public export
lookupHierarch : String -> List (String, String) -> Maybe String
lookupHierarch key cards =
  let clean = trim key
  in case lookup clean cards of
       Just v  => Just v
       Nothing =>
         if isPrefixOf "HIERARCH " clean
           then lookup (trim (substr 9 (length clean) clean)) cards
           else lookup ("HIERARCH " ++ clean) cards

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

-- Parse FITS Standard §7.3.2 TDIMn descriptor such as "(16,16)" or "(32, 24)"
public export
parseTDim : String -> Maybe (Nat, Nat)
parseTDim raw =
  let s = trim raw
  in case unpack s of
       ('(' :: rest) =>
         case reverse rest of
           (')' :: innerRev) =>
             let inner = pack (reverse innerRev)
                 (wPart, afterComma) = break (== ',') (unpack inner)
             in case afterComma of
                  (',' :: hChars) => do
                    wInt <- parseInteger (trim (pack wPart))
                    hInt <- parseInteger (trim (pack hChars))
                    if wInt > 0 && hInt > 0
                      then Just (cast wInt, cast hInt)
                      else Nothing
                  _ => Nothing
           _ => Nothing
       _ => Nothing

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
          Just baseFmt = parseTForm tformStr
            | Nothing => Left ("Unsupported TFORM" ++ nStr ++ ": " ++ tformStr)
          cUnit = lookupStr ("TUNIT" ++ nStr) cards
      in case (baseFmt, lookupStr ("TDIM" ++ nStr) cards) of
           (ColVec rep sc, Just tdimStr) =>
             case parseTDim tdimStr of
               Just (w, h) =>
                 if w * h == rep
                   then go (S idx) rem (MkColDef cName (ColCutout w h sc) cUnit :: acc)
                   else Left ("TDIM" ++ nStr ++ " (" ++ show w ++ "x" ++ show h ++ ") mismatches TFORM" ++ nStr ++ " length " ++ show rep)
               Nothing => Left ("Invalid TDIM" ++ nStr ++ " value: " ++ tdimStr)
           _ => go (S idx) rem (MkColDef cName baseFmt cUnit :: acc)
