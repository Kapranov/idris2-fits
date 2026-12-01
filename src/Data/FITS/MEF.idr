module Data.FITS.MEF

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
import Data.FITS.Header

------------------------------------------------------------------------
-- 1. IMAGE & BINTABLE Data Buffer Builders
------------------------------------------------------------------------

createImageDataBuffer : {w, h : Nat} -> FitsImage w h a -> IO (Maybe (Buffer, Int))
createImageDataBuffer {w} {h} img = do
  let nPixels : Int = cast (w * h)
      rawBytes    = nPixels * bytesPerPixel img.format
      totalLen    = paddedSize rawBytes
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. totalLen - 1]
  writeRows 0 (toList img.pixels) buf
  pure (Just (buf, totalLen))
  where
    writeCols : Int -> List a -> Buffer -> IO Int
    writeCols idx [] _ = pure idx
    writeCols idx (px :: pxs) buf = do
      writePixelBE buf idx img.format px
      writeCols (idx + 1) pxs buf

    writeRows : Int -> List (Vect w a) -> Buffer -> IO ()
    writeRows _ [] _ = pure ()
    writeRows idx (r :: rs) buf = do
      nextIdx <- writeCols idx (toList r) buf
      writeRows nextIdx rs buf

createBinTableVlaDataBuffer : BinTable -> IO (Maybe (Buffer, Int, Int))
createBinTableVlaDataBuffer tbl = do
  let rWidth         = rowByteWidth tbl.schema
      nRows    : Int = cast (length tbl.rows)
      mainTableBytes = rWidth * nRows
      pcountBytes    = tableHeapBytes tbl.rows
      rawTotalBytes  = mainTableBytes + pcountBytes
      paddedTotal    = paddedSize rawTotalBytes
  Just buf <- newBuffer paddedTotal
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. paddedTotal - 1]
  _ <- writeRows 0 0 mainTableBytes tbl.rows buf
  pure (Just (buf, paddedTotal, pcountBytes))
  where
    writeRows : Int -> Int -> Int -> List (BinRow tbl.schema) -> Buffer -> IO (Int, Int)
    writeRows off heapOff _ [] _ = pure (off, heapOff)
    writeRows off heapOff heapBase (r :: rs) buf = do
      (nextOff, nextHeapOff) <- writeBinRowVlaBE buf heapBase off heapOff r
      writeRows nextOff nextHeapOff heapBase rs buf

buildColumnCardsVla : Nat -> List ColDef -> List Nat -> List String
buildColumnCardsVla _ [] _ = []
buildColumnCardsVla idx (c :: cs) maxLens =
  let nStr = show idx
      curMax : Maybe Nat = case maxLens of
        (m :: _) => Just m
        []       => Nothing
      tailMax : List Nat = case maxLens of
        (_ :: ms) => ms
        []        => []
      base = [ makeStringCard ("TTYPE" ++ nStr) c.name ("Column " ++ nStr ++ " name")
             , makeStringCard ("TFORM" ++ nStr) (tformCode c.fmt curMax) ("Column " ++ nStr ++ " FITS format")
             ]
      tdimCard = case tdimCode c.fmt of
        Just dimStr => [ makeStringCard ("TDIM" ++ nStr) dimStr ("Column " ++ nStr ++ " array dimensions") ]
        Nothing     => []
      uCard = case c.unit of
        Just u  => [ makeStringCard ("TUNIT" ++ nStr) u ("Column " ++ nStr ++ " physical unit") ]
        Nothing => []
  in base ++ tdimCard ++ uCard ++ buildColumnCardsVla (S idx) cs tailMax

createCubeDataBuffer : {w, h, d : Nat} -> FitsCube w h d a -> IO (Maybe (Buffer, Int))
createCubeDataBuffer {w} {h} {d} cube = do
  let nPixels : Int = cast (w * h * d)
      rawBytes    = nPixels * bytesPerPixel cube.format
      totalLen    = paddedSize rawBytes
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. totalLen - 1]
  writeSlices 0 (toList cube.slices) buf
  pure (Just (buf, totalLen))
  where
    writeCols : Int -> List a -> Buffer -> IO Int
    writeCols idx [] _ = pure idx
    writeCols idx (px :: pxs) buf = do
      writePixelBE buf idx cube.format px
      writeCols (idx + 1) pxs buf

    writeRows : Int -> List (Vect w a) -> Buffer -> IO Int
    writeRows idx [] _ = pure idx
    writeRows idx (r :: rs) buf = do
      nextIdx <- writeCols idx (toList r) buf
      writeRows nextIdx rs buf

    writeSlices : Int -> List (Vect h (Vect w a)) -> Buffer -> IO ()
    writeSlices _ [] _ = pure ()
    writeSlices idx (sl :: sls) buf = do
      nextIdx <- writeRows idx (toList sl) buf
      writeSlices nextIdx sls buf

------------------------------------------------------------------------
-- 2. Multi-Extension FITS (MEF) Writer
------------------------------------------------------------------------

writeExtensionHdu : File -> MefExtension -> IO (Either String ())
writeExtensionHdu file (ImageExt {w} {h} extName extVer img) = do
  Just (imgBuf, dataBytes) <- createImageDataBuffer img
    | Nothing => pure (Left ("Failed to allocate IMAGE buffer for " ++ extName))
  let scaleCards = case img.format of
        UInt16 =>
          [ makeCard "BSCALE" "1" "Physical = BZERO + BSCALE * array_value"
          , makeCard "BZERO"  "32768" "Offset for unsigned 16-bit integers"
          ]
        UInt32 =>
          [ makeCard "BSCALE" "1" "Physical = BZERO + BSCALE * array_value"
          , makeCard "BZERO"  "2147483648" "Offset for unsigned 32-bit integers"
          ]
        _ => []
      unitCards = case img.bunit of
        Just u  => [ makeStringCard "BUNIT" u "Physical pixel unit" ]
        Nothing => []
      wcsCards = case img.wcs of
        Just wcsMeta => buildWcsCards wcsMeta
        Nothing      => []
      mkCards = \ds, cs =>
        [ makeStringCard "XTENSION" "IMAGE" "Image extension"
        , makeCard "BITPIX" (bitpixCode img.format) "Array data type"
        , makeCard "NAXIS"  "2" "Number of array dimensions"
        , makeCard "NAXIS1" (show w) "Axis 1 length (width)"
        , makeCard "NAXIS2" (show h) "Axis 2 length (height)"
        , makeCard "PCOUNT" "0" "Number of random group parameters"
        , makeCard "GCOUNT" "1" "Number of random groups"
        , makeStringCard "EXTNAME" extName "Extension name"
        , makeCard "EXTVER" (show extVer) "Extension version"
        , makeStringCard "OBJECT" img.object "Observed target"
        ]
        ++ scaleCards
        ++ unitCards
        ++ wcsCards
        ++ [ makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
           , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
           , fitCard "END"
           ]
  writeHduBlocks file mkCards (Just (imgBuf, dataBytes))

writeExtensionHdu file (BinTableExt extName extVer tbl) = do
  Just (tblBuf, paddedBytes, pcountBytes) <- createBinTableVlaDataBuffer tbl
    | Nothing => pure (Left ("Failed to allocate BINTABLE buffer for " ++ extName))
  let rWidth   = rowByteWidth tbl.schema
      nRows    = length tbl.rows
      nFields  = length tbl.schema
      maxLens  = tableMaxVlaLens tbl.schema tbl.rows
      colCards = buildColumnCardsVla 1 tbl.schema maxLens
      mkCards  = \ds, cs =>
        [ makeStringCard "XTENSION" "BINTABLE" "Binary table extension"
        , makeCard "BITPIX"  "8" "8-bit bytes"
        , makeCard "NAXIS"   "2" "2D binary table"
        , makeCard "NAXIS1"  (show rWidth) "Width of table row in bytes"
        , makeCard "NAXIS2"  (show nRows) "Number of rows in table"
        , makeCard "PCOUNT"  (show pcountBytes) "Size of VLA heap area in bytes"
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

writeExtensionHdu file (AsciiTableExt extName extVer tbl) =
  writeAsciiTableExtension file extName extVer tbl

writeExtensionHdu file (CubeExt {w} {h} {d} extName extVer cube) = do
  Just (cubeBuf, dataBytes) <- createCubeDataBuffer cube
    | Nothing => pure (Left ("Failed to allocate 3D IMAGE buffer for " ++ extName))
  let scaleCards = case cube.format of
        UInt16 =>
          [ makeCard "BSCALE" "1" "Physical = BZERO + BSCALE * array_value"
          , makeCard "BZERO"  "32768" "Offset for unsigned 16-bit integers"
          ]
        UInt32 =>
          [ makeCard "BSCALE" "1" "Physical = BZERO + BSCALE * array_value"
          , makeCard "BZERO"  "2147483648" "Offset for unsigned 32-bit integers"
          ]
        _ => []
      unitCards = case cube.bunit of
        Just u  => [ makeStringCard "BUNIT" u "Physical pixel unit" ]
        Nothing => []
      wcsCards = buildCubeWcsCards cube.wcs2d cube.spectral
      mkCards = \ds, cs =>
        [ makeStringCard "XTENSION" "IMAGE" "3D Image extension"
        , makeCard "BITPIX" (bitpixCode cube.format) "Array data type"
        , makeCard "NAXIS"  "3" "Number of array dimensions"
        , makeCard "NAXIS1" (show w) "Axis 1 length (width)"
        , makeCard "NAXIS2" (show h) "Axis 2 length (height)"
        , makeCard "NAXIS3" (show d) "Axis 3 length (spectral depth)"
        , makeCard "PCOUNT" "0" "Number of random group parameters"
        , makeCard "GCOUNT" "1" "Number of random groups"
        , makeStringCard "EXTNAME" extName "Extension name"
        , makeCard "EXTVER" (show extVer) "Extension version"
        , makeStringCard "OBJECT" cube.object "Observed target"
        ]
        ++ scaleCards
        ++ unitCards
        ++ wcsCards
        ++ [ makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
           , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
           , fitCard "END"
           ]
  writeHduBlocks file mkCards (Just (cubeBuf, dataBytes))

public export
writeFitsMef : String -> MefFile -> IO (Either String ())
writeFitsMef filename mef = do
  Right file <- openFile filename WriteTruncate
    | Left err => pure (Left ("Error opening file: " ++ show err))

  let mkPrimary = \ds, cs =>
        [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
        , makeCard "BITPIX" "8" "Array data type"
        , makeCard "NAXIS"  "0" "No primary data array"
        , makeCard "EXTEND" "T" "FITS dataset may contain extensions"
        , makeStringCard "OBJECT" mef.primaryObject "Dataset target name"
        , makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
        , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
        , fitCard "END"
        ]
  Right () <- writeHduBlocks file mkPrimary Nothing
    | Left err => do closeFile file; pure (Left err)

  Right () <- writeAll mef.extensions file
    | Left err => do closeFile file; pure (Left err)

  closeFile file
  pure (Right ())
  where
    writeAll : List MefExtension -> File -> IO (Either String ())
    writeAll [] _ = pure (Right ())
    writeAll (ext :: exts) f = do
      Right () <- writeExtensionHdu f ext
        | Left err => pure (Left err)
      writeAll exts f

------------------------------------------------------------------------
-- 3. Multi-Extension FITS (MEF) Reader
------------------------------------------------------------------------

readGridBE : Buffer -> Int -> (w : Nat) -> (h : Nat) -> BitPix a -> IO (Vect h (Vect w a))
readGridBE buf baseOff w h fmt = readRows 0 h
  where
    stride : Int
    stride = bytesPerPixel fmt

    readRow : Int -> (remCols : Nat) -> IO (Vect remCols a)
    readRow _ Z = pure []
    readRow colIdx (S c) = do
      px <- readPixelBE buf (baseOff + colIdx * stride) fmt
      rest <- readRow (colIdx + 1) c
      pure (px :: rest)

    readRows : Int -> (remRows : Nat) -> IO (Vect remRows (Vect w a))
    readRows _ Z = pure []
    readRows rowIdx (S r) = do
      row <- readRow (rowIdx * cast w) w
      rest <- readRows (rowIdx + 1) r
      pure (row :: rest)

readCubeBE : Buffer -> Int -> (w : Nat) -> (h : Nat) -> (d : Nat) -> BitPix a -> IO (Vect d (Vect h (Vect w a)))
readCubeBE buf baseOff w h d fmt = readSlices 0 d
  where
    sliceBytes : Int
    sliceBytes = cast (w * h) * bytesPerPixel fmt

    readSlices : Int -> (remSlices : Nat) -> IO (Vect remSlices (Vect h (Vect w a)))
    readSlices _ Z = pure []
    readSlices slIdx (S s) = do
      sl   <- readGridBE buf (baseOff + slIdx * sliceBytes) w h fmt
      rest <- readSlices (slIdx + 1) s
      pure (sl :: rest)

readAllRowsVlaBE : Buffer -> (heapBase : Int) -> (rowOff : Int) -> (remRows : Nat)
                -> (cols : List ColDef) -> IO (List (BinRow cols))
readAllRowsVlaBE _ _ _ Z _ = pure []
readAllRowsVlaBE buf heapBase off (S r) cols = do
  (row, nextOff) <- readBinRowVlaBE buf heapBase off cols
  rest <- readAllRowsVlaBE buf heapBase nextOff r cols
  pure (row :: rest)

data SomeBitPix : Type where
  MkSomeBitPix : {a : Type} -> BitPix a -> SomeBitPix

resolveBitPix : Int -> Maybe SomeBitPix
resolveBitPix 8     = Just (MkSomeBitPix UInt8)
resolveBitPix 16    = Just (MkSomeBitPix UInt16)
resolveBitPix 32    = Just (MkSomeBitPix UInt32)
resolveBitPix (-32) = Just (MkSomeBitPix Float32)
resolveBitPix (-64) = Just (MkSomeBitPix Float64)
resolveBitPix _     = Nothing

parseImageExt : Buffer -> Int -> Int -> List (String, String) -> String -> Int
             -> IO (Either String (LoadedExtension, Int))
parseImageExt buf hduStart dataStart cards extName extVer = do
  let Just bp   = lookupInt "BITPIX" cards
        | Nothing => pure (Left ("Missing BITPIX in IMAGE extension " ++ extName))
      Just nx   = lookupInt "NAXIS" cards
        | Nothing => pure (Left ("Missing NAXIS in IMAGE extension " ++ extName))
      Just nx1  = lookupInt "NAXIS1" cards
        | Nothing => pure (Left ("Missing NAXIS1 in IMAGE extension " ++ extName))
      Just nx2  = lookupInt "NAXIS2" cards
        | Nothing => pure (Left ("Missing NAXIS2 in IMAGE extension " ++ extName))
      pcount    = fromMaybe 0 (lookupInt "PCOUNT" cards)
      gcount    = fromMaybe 1 (lookupInt "GCOUNT" cards)
  case nx of
    2 =>
      if nx1 <= 0 || nx2 <= 0
        then pure (Left ("Invalid 2D IMAGE dimensions in " ++ extName))
        else do
          let Just (MkSomeBitPix fmt) = resolveBitPix bp
                | Nothing => pure (Left ("Unsupported BITPIX in " ++ extName ++ ": " ++ show bp))
              rawDataBytes    = (nx1 * nx2 + pcount) * gcount * bytesPerPixel fmt
              paddedDataBytes = paddedSize rawDataBytes
          ok <- verifyHduChecksums buf hduStart dataStart paddedDataBytes
          if not ok
            then pure (Left ("CHECKSUM mismatch in IMAGE extension " ++ extName))
            else do
              let w : Nat = cast nx1
                  h : Nat = cast nx2
              grid <- readGridBE buf dataStart w h fmt
              let obj     = fromMaybe "" (lookupStr "OBJECT" cards)
                  unit    = lookupStr "BUNIT" cards
                  wcsMeta = parseWcs cards
              pure (Right (LoadedImageExt extName extVer (MkAnyFitsImage (MkFitsImage fmt obj unit wcsMeta grid)), dataStart + paddedDataBytes))
    3 =>
      let Just nx3 = lookupInt "NAXIS3" cards
            | Nothing => pure (Left ("Missing NAXIS3 in 3D IMAGE extension " ++ extName))
      in if nx1 <= 0 || nx2 <= 0 || nx3 <= 0
           then pure (Left ("Invalid 3D IMAGE dimensions in " ++ extName))
           else do
             let Just (MkSomeBitPix fmt) = resolveBitPix bp
                   | Nothing => pure (Left ("Unsupported BITPIX in " ++ extName ++ ": " ++ show bp))
                 rawDataBytes    = (nx1 * nx2 * nx3 + pcount) * gcount * bytesPerPixel fmt
                 paddedDataBytes = paddedSize rawDataBytes
             ok <- verifyHduChecksums buf hduStart dataStart paddedDataBytes
             if not ok
               then pure (Left ("CHECKSUM mismatch in 3D IMAGE extension " ++ extName))
               else do
                 let w : Nat = cast nx1
                     h : Nat = cast nx2
                     d : Nat = cast nx3
                 cubeGrid <- readCubeBE buf dataStart w h d fmt
                 let obj      = fromMaybe "" (lookupStr "OBJECT" cards)
                     unit     = lookupStr "BUNIT" cards
                     wcsMeta  = parseWcs cards
                     specMeta = parseSpectralAxis cards
                 pure (Right (LoadedCubeExt extName extVer (MkAnyFitsCube (MkFitsCube fmt obj unit wcsMeta specMeta cubeGrid)), dataStart + paddedDataBytes))
    _ => pure (Left ("Unsupported NAXIS=" ++ show nx ++ " in IMAGE extension " ++ extName))

parseBinTableExt : Buffer -> Int -> Int -> List (String, String) -> String -> Int
                -> IO (Either String (LoadedExtension, Int))
parseBinTableExt buf hduStart dataStart cards extName extVer = do
  let Just naxis1  = lookupInt "NAXIS1" cards
        | Nothing => pure (Left ("Missing NAXIS1 in BINTABLE " ++ extName))
      Just naxis2  = lookupInt "NAXIS2" cards
        | Nothing => pure (Left ("Missing NAXIS2 in BINTABLE " ++ extName))
      Just tfields = lookupInt "TFIELDS" cards
        | Nothing => pure (Left ("Missing TFIELDS in BINTABLE " ++ extName))
      pcount = fromMaybe 0 (lookupInt "PCOUNT" cards)
      theap  = fromMaybe (naxis1 * naxis2) (lookupInt "THEAP" cards)
  if naxis1 < 0 || naxis2 < 0 || tfields < 0 || pcount < 0
    then pure (Left ("Negative table dimensions in BINTABLE " ++ extName))
    else do
      let rawDataBytes    = (naxis1 * naxis2) + pcount
          paddedDataBytes = paddedSize rawDataBytes
      ok <- verifyHduChecksums buf hduStart dataStart paddedDataBytes
      if not ok
        then pure (Left ("CHECKSUM mismatch in BINTABLE extension " ++ extName))
        else case parseSchema (cast tfields) cards of
          Left err   => pure (Left err)
          Right cols =>
            if rowByteWidth cols /= naxis1
              then pure (Left ("Schema width mismatch in BINTABLE " ++ extName))
              else do
                let heapBase = dataStart + theap
                rows <- readAllRowsVlaBE buf heapBase dataStart (cast naxis2) cols
                pure (Right (LoadedBinTableExt extName extVer (MkBinTable cols rows), dataStart + paddedDataBytes))

public export
readFitsMef : String -> IO (Either String LoadedMef)
readFitsMef filename = do
  Right buf <- createBufferFromFile filename
    | Left err => pure (Left ("Failed to read file: " ++ show err))
  fileBytes <- rawSize buf

  Right (primCards, primDataStart) <- extractHduHeader buf 0 fileBytes
    | Left err => pure (Left err)
  let primObj = fromMaybe "" (lookupStr "OBJECT" primCards)
      primNaxis = fromMaybe 0 (lookupInt "NAXIS" primCards)
  if primNaxis /= 0
    then pure (Left "Expected dataless Primary HDU (NAXIS = 0)")
    else do
      ok <- verifyHduChecksums buf 0 primDataStart 0
      if not ok
        then pure (Left "Primary HDU CHECKSUM verification failed!")
        else do
          Right exts <- readExtensions buf primDataStart fileBytes []
            | Left err => pure (Left err)
          pure (Right (MkLoadedMef primObj exts))
  where
    readExtensions : Buffer -> Int -> Int -> List LoadedExtension -> IO (Either String (List LoadedExtension))
    readExtensions buf off totalBytes acc =
      if off >= totalBytes
        then pure (Right (reverse acc))
        else do
          Right (cards, dataStart) <- extractHduHeader buf off totalBytes
            | Left err => pure (Left err)
          let Just xtension = lookupStr "XTENSION" cards
                | Nothing => pure (Left "Extension HDU missing XTENSION keyword")
              extName = fromMaybe "UNNAMED" (lookupStr "EXTNAME" cards)
              extVer  = fromMaybe 1 (lookupInt "EXTVER" cards)
          case trim xtension of
            "IMAGE" => do
              Right (ext, nextOff) <- parseImageExt buf off dataStart cards extName extVer
                | Left err => pure (Left err)
              readExtensions buf nextOff totalBytes (ext :: acc)
            "BINTABLE" => do
              Right (ext, nextOff) <- parseBinTableExt buf off dataStart cards extName extVer
                | Left err => pure (Left err)
              readExtensions buf nextOff totalBytes (ext :: acc)
            "TABLE" => do
              Right (ext, nextOff) <- readAsciiTableExtension buf off dataStart cards extName extVer
                | Left err => pure (Left err)
              readExtensions buf nextOff totalBytes (ext :: acc)
            other => pure (Left ("Unsupported XTENSION type: " ++ other))
