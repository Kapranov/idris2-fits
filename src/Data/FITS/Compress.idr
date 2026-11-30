module Data.FITS.Compress

import Data.Bits
import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import Data.Vect
import System
import System.File
import System.File.Buffer
import Data.FITS.Types
import Data.FITS.Binary
import Data.FITS.Checksum
import Data.FITS.Header

------------------------------------------------------------------------
-- 1. CFITSIO RICE_1 Codec Types & Bit Manipulation
------------------------------------------------------------------------

public export
data RiceBytePix : Type where
  BytePix1 : RiceBytePix  -- ZVAL2 = 1 (8-bit pixels,  fsbits = 3, fsmax = 6)
  BytePix2 : RiceBytePix  -- ZVAL2 = 2 (16-bit pixels, fsbits = 4, fsmax = 14)
  BytePix4 : RiceBytePix  -- ZVAL2 = 4 (32-bit pixels, fsbits = 5, fsmax = 25)

public export
record RiceConfig where
  constructor MkRiceConfig
  blockSize : Nat          -- ZVAL1 (standard CFITSIO default = 32)
  bytePix   : RiceBytePix  -- ZVAL2 (1, 2, or 4 bytes per pixel)

public export
defaultRiceConfig : RiceBytePix -> RiceConfig
defaultRiceConfig bp = MkRiceConfig 32 bp

riceBitWidth : RiceBytePix -> Nat
riceBitWidth BytePix1 = 8
riceBitWidth BytePix2 = 16
riceBitWidth BytePix4 = 32

riceFsBits : RiceBytePix -> Nat
riceFsBits BytePix1 = 3
riceFsBits BytePix2 = 4
riceFsBits BytePix4 = 5

riceFsMax : RiceBytePix -> Nat
riceFsMax BytePix1 = 6
riceFsMax BytePix2 = 14
riceFsMax BytePix4 = 25

riceUncompCode : RiceBytePix -> Bits64
riceUncompCode BytePix1 = 7
riceUncompCode BytePix2 = 15
riceUncompCode BytePix4 = 31

shl64 : Bits64 -> Nat -> Bits64
shl64 x n =
  case natToFin n 64 of
    Just idx => shiftL x idx
    Nothing  => 0

shr64 : Bits64 -> Nat -> Bits64
shr64 x n =
  case natToFin n 64 of
    Just idx => shiftR x idx
    Nothing  => 0

signedToRice : Int64 -> Bits64
signedToRice diff =
  if diff < 0
    then cast (negate (diff * 2) - 1)
    else cast (diff * 2)

riceToSigned : Bits64 -> Int64
riceToSigned u =
  if (u .&. 1) == 1
    then negate (cast (shiftR u 1) + 1)
    else cast (shiftR u 1)

lowBitsMask : Nat -> Bits64
lowBitsMask Z     = 0
lowBitsMask (S k) = (shl64 1 (S k)) - 1

------------------------------------------------------------------------
-- 2. MSB-First BitWriter & BitReader
------------------------------------------------------------------------

record BitWriter where
  constructor MkBitWriter
  bitBuf   : Bits64
  bitCount : Nat
  revBytes : List Bits8

emptyBitWriter : BitWriter
emptyBitWriter = MkBitWriter 0 0 []

flushFullBytes : BitWriter -> BitWriter
flushFullBytes bw =
  if bw.bitCount < 8
    then bw
    else
      let remBits  : Nat    = minus bw.bitCount 8
          topByte  : Bits8  = cast (shr64 bw.bitBuf remBits .&. 0xFF)
          remMask  : Bits64 = lowBitsMask remBits
          nextBuf  : Bits64 = bw.bitBuf .&. remMask
      in flushFullBytes (MkBitWriter nextBuf remBits (topByte :: bw.revBytes))

writeBits : Nat -> Bits64 -> BitWriter -> BitWriter
writeBits Z _ bw = bw
writeBits nBits val bw =
  let masked   : Bits64 = val .&. lowBitsMask nBits
      shifted  : Bits64 = shl64 bw.bitBuf nBits .|. masked
      newCount : Nat    = bw.bitCount + nBits
  in flushFullBytes (MkBitWriter shifted newCount bw.revBytes)

writeUnary : Nat -> BitWriter -> BitWriter
writeUnary Z bw     = writeBits 1 1 bw
writeUnary (S k) bw = writeUnary k (writeBits 1 0 bw)

finishBitWriter : BitWriter -> List Bits8
finishBitWriter bw =
  if bw.bitCount == 0
    then reverse bw.revBytes
    else
      let padBits  : Nat    = minus 8 bw.bitCount
          lastByte : Bits8  = cast (shl64 bw.bitBuf padBits .&. 0xFF)
      in reverse (lastByte :: bw.revBytes)

record BitReader where
  constructor MkBitReader
  bitBuf   : Bits64
  bitCount : Nat
  remBytes : List Bits8

initBitReader : List Bits8 -> BitReader
initBitReader bs = MkBitReader 0 0 bs

refillBits : Nat -> BitReader -> Either String BitReader
refillBits needed br =
  if br.bitCount >= needed
    then Right br
    else case br.remBytes of
      [] => Left "RICE_1 stream truncated: unexpected end of compressed bits"
      (b :: bs) =>
        let nextBuf   : Bits64 = shiftL br.bitBuf 8 .|. cast b
            nextCount : Nat    = br.bitCount + 8
        in refillBits needed (MkBitReader nextBuf nextCount bs)

readBits : Nat -> BitReader -> Either String (Bits64, BitReader)
readBits Z br = Right (0, br)
readBits nBits br = do
  br' <- refillBits nBits br
  let remBits : Nat    = minus br'.bitCount nBits
      val     : Bits64 = shr64 br'.bitBuf remBits .&. lowBitsMask nBits
      nextBuf : Bits64 = br'.bitBuf .&. lowBitsMask remBits
  Right (val, MkBitReader nextBuf remBits br'.remBytes)

readUnary : Nat -> BitReader -> Either String (Nat, BitReader)
readUnary acc br = do
  (bitVal, br') <- readBits 1 br
  if bitVal == 1
    then Right (acc, br')
    else readUnary (S acc) br'

------------------------------------------------------------------------
-- 3. RICE_1 Block & Tile Compressor / Decompressor
------------------------------------------------------------------------

toRiceDiffs : Int64 -> List Int64 -> List Bits64
toRiceDiffs _ [] = []
toRiceDiffs lastPix (p :: ps) =
  let d = signedToRice (p - lastPix)
  in d :: toRiceDiffs p ps

splitBlocks : Nat -> List a -> List (List a)
splitBlocks _ [] = []
splitBlocks Z xs = [xs]
splitBlocks bSize xs =
  let (blk, rest) = splitAt bSize xs
  in blk :: splitBlocks bSize rest

chooseSplitK : (nBlock : Nat) -> (pixelSum : Bits64) -> (fsMax : Nat) -> Maybe Nat
chooseSplitK nBlock pixelSum fsMax = go 0
  where
    go : Nat -> Maybe Nat
    go k =
      if k > fsMax
        then Nothing
        else
          let threshold : Bits64 = shl64 (cast nBlock) k
          in if pixelSum <= threshold
               then Just k
               else go (S k)

encodeRiceBlock : RiceBytePix -> List Bits64 -> BitWriter -> BitWriter
encodeRiceBlock _ [] bw = bw
encodeRiceBlock bp blockVals bw =
  let fsBits   = riceFsBits bp
      fsMax    = riceFsMax bp
      bbits    = riceBitWidth bp
      nBlock   = length blockVals
      pixelSum = foldl (+) 0 blockVals
  in if pixelSum == 0
       then writeBits fsBits 0 bw
       else case chooseSplitK nBlock pixelSum fsMax of
         Nothing =>
           let bwHdr = writeBits fsBits (riceUncompCode bp) bw
           in foldl (\accBw, d => writeBits bbits d accBw) bwHdr blockVals
         Just k =>
           let code  : Bits64 = cast (k + 1)
               bwHdr : BitWriter = writeBits fsBits code bw
               writeElem : BitWriter -> Bits64 -> BitWriter
               writeElem accBw d =
                 let q : Nat    = cast (shr64 d k)
                     r : Bits64 = d .&. lowBitsMask k
                     bwQ = writeUnary q accBw
                 in writeBits k r bwQ
           in foldl writeElem bwHdr blockVals

public export
compressRiceTile : RiceConfig -> List Int64 -> List Bits8
compressRiceTile _ [] = []
compressRiceTile cfg (p0 :: ps) =
  let bbits   = riceBitWidth cfg.bytePix
      seedBw  = writeBits bbits (cast p0) emptyBitWriter
      diffs   = toRiceDiffs p0 (p0 :: ps)
      blocks  = splitBlocks cfg.blockSize diffs
      finalBw = foldl (\accBw, blk => encodeRiceBlock cfg.bytePix blk accBw) seedBw blocks
  in finishBitWriter finalBw

signExtendSeed : RiceBytePix -> Bits64 -> Int64
signExtendSeed BytePix1 raw =
  let u8 : Bits8 = cast (raw .&. 0xFF)
      i8 : Int8  = cast u8
  in cast i8
signExtendSeed BytePix2 raw =
  let u16 : Bits16 = cast (raw .&. 0xFFFF)
      i16 : Int16  = cast u16
  in cast i16
signExtendSeed BytePix4 raw =
  let u32 : Bits32 = cast (raw .&. 0xFFFFFFFF)
      i32 : Int32  = cast u32
  in cast i32

decodeUncompBlock : Nat -> Nat -> BitReader -> Either String (List Bits64, BitReader)
decodeUncompBlock Z _ br = Right ([], br)
decodeUncompBlock (S rem) bbits br = do
  (d, br1) <- readBits bbits br
  (ds, br2) <- decodeUncompBlock rem bbits br1
  Right (d :: ds, br2)

decodeRiceSplitBlock : Nat -> Nat -> BitReader -> Either String (List Bits64, BitReader)
decodeRiceSplitBlock Z _ br = Right ([], br)
decodeRiceSplitBlock (S rem) k br = do
  (q, br1) <- readUnary 0 br
  (r, br2) <- readBits k br1
  let d : Bits64 = shl64 (cast q) k .|. r
  (ds, br3) <- decodeRiceSplitBlock rem k br2
  Right (d :: ds, br3)

decodeRiceBlock : RiceBytePix -> (nBlock : Nat) -> BitReader -> Either String (List Bits64, BitReader)
decodeRiceBlock bp nBlock br = do
  let fsBits = riceFsBits bp
      bbits  = riceBitWidth bp
      uncomp = riceUncompCode bp
  (code, br1) <- readBits fsBits br
  if code == 0
    then Right (replicate nBlock 0, br1)
    else if code == uncomp
      then decodeUncompBlock nBlock bbits br1
      else
        let k : Nat = minus (cast code) 1
        in decodeRiceSplitBlock nBlock k br1

fromRiceDiffs : Int64 -> List Bits64 -> List Int64
fromRiceDiffs _ [] = []
fromRiceDiffs lastPix (d :: ds) =
  let curPix = lastPix + riceToSigned d
  in curPix :: fromRiceDiffs curPix ds

public export
decompressRiceTile : RiceConfig -> (numPixels : Nat) -> List Bits8 -> Either String (List Int64)
decompressRiceTile _ Z _ = Right []
decompressRiceTile cfg numPixels bytes = do
  let bbits = riceBitWidth cfg.bytePix
      br0   = initBitReader bytes
  (rawSeed, br1) <- readBits bbits br0
  let p0 = signExtendSeed cfg.bytePix rawSeed
  diffs <- decodeAllBlocks numPixels br1 []
  Right (fromRiceDiffs p0 diffs)
  where
    decodeAllBlocks : Nat -> BitReader -> List Bits64 -> Either String (List Bits64)
    decodeAllBlocks Z _ acc = Right acc
    decodeAllBlocks remPx br acc = do
      let nBlock = min cfg.blockSize remPx
      (blkVals, brNext) <- decodeRiceBlock cfg.bytePix nBlock br
      decodeAllBlocks (minus remPx nBlock) brNext (acc ++ blkVals)

------------------------------------------------------------------------
-- 4. GZIP_1 Tile Compressor & Decompressor (Big-Endian + RFC 1952 gzip)
------------------------------------------------------------------------

encodeTileBytesBE : BitPix a -> List a -> IO (Either String (Buffer, Int))
encodeTileBytesBE fmt pixels = do
  let nPix     : Int = cast (length pixels)
      rawBytes : Int = nPix * bytesPerPixel fmt
  Just buf <- newBuffer rawBytes
    | Nothing => pure (Left "Failed to allocate tile byte buffer")
  writeLoop 0 pixels buf
  pure (Right (buf, rawBytes))
  where
    writeLoop : Int -> List a -> Buffer -> IO ()
    writeLoop _ [] _ = pure ()
    writeLoop idx (p :: ps) buf = do
      writePixelBE buf idx fmt p
      writeLoop (idx + 1) ps buf

decodeTileBytesBE : Buffer -> Int -> BitPix a -> IO (Either String (List a))
decodeTileBytesBE buf rawBytes fmt = do
  let stride = bytesPerPixel fmt
      nPix   = div rawBytes stride
  vals <- readLoop 0 nPix stride []
  pure (Right vals)
  where
    readLoop : Int -> Int -> Int -> List a -> IO (List a)
    readLoop idx count stride acc =
      if idx >= count
        then pure (reverse acc)
        else do
          px <- readPixelBE buf (idx * stride) fmt
          readLoop (idx + 1) count stride (px :: acc)

readBufferBytes : Buffer -> Int -> IO (List Bits8)
readBufferBytes buf byteLen = go 0 []
  where
    go : Int -> List Bits8 -> IO (List Bits8)
    go off acc =
      if off >= byteLen
        then pure (reverse acc)
        else do
          b <- getBits8 buf off
          go (off + 1) (b :: acc)

writeByteListToBuffer : List Bits8 -> IO (Maybe (Buffer, Int))
writeByteListToBuffer bs = do
  let len : Int = cast (length bs)
  Just buf <- newBuffer len
    | Nothing => pure Nothing
  writeLoop 0 bs buf
  pure (Just (buf, len))
  where
    writeLoop : Int -> List Bits8 -> Buffer -> IO ()
    writeLoop _ [] _ = pure ()
    writeLoop off (b :: rest) buf = do
      setBits8 buf off b
      writeLoop (off + 1) rest buf

public export
compressGzipTile : BitPix a -> List a -> IO (Either String (List Bits8))
compressGzipTile fmt pixels = do
  Right (rawBuf, rawLen) <- encodeTileBytesBE fmt pixels
    | Left err => pure (Left err)
  let tmpRaw = "/tmp/idris_fits_tile.raw"
      tmpGz  = "/tmp/idris_fits_tile.raw.gz"
  Right () <- writeBufferToFile tmpRaw rawBuf rawLen
    | Left err => pure (Left ("Failed writing temp raw tile: " ++ show err))
  exitCode <- system ("gzip -f -9 " ++ tmpRaw)
  if exitCode /= 0
    then pure (Left ("gzip compression failed with exit code " ++ show exitCode))
    else do
      Right gzBuf <- createBufferFromFile tmpGz
        | Left err => pure (Left ("Failed reading gzipped tile: " ++ show err))
      gzLen <- rawSize gzBuf
      gzBytes <- readBufferBytes gzBuf gzLen
      _ <- system ("rm -f " ++ tmpGz)
      pure (Right gzBytes)

public export
decompressGzipTile : BitPix a -> List Bits8 -> IO (Either String (List a))
decompressGzipTile fmt gzBytes = do
  Just (gzBuf, gzLen) <- writeByteListToBuffer gzBytes
    | Nothing => pure (Left "Failed to allocate gzip input buffer")
  let tmpGz  = "/tmp/idris_fits_decomp.raw.gz"
      tmpRaw = "/tmp/idris_fits_decomp.raw"
  Right () <- writeBufferToFile tmpGz gzBuf gzLen
    | Left err => pure (Left ("Failed writing temp gzip tile: " ++ show err))
  exitCode <- system ("gzip -d -f " ++ tmpGz)
  if exitCode /= 0
    then pure (Left ("gzip decompression failed with exit code " ++ show exitCode))
    else do
      Right rawBuf <- createBufferFromFile tmpRaw
        | Left err => pure (Left ("Failed reading decompressed tile: " ++ show err))
      rawLen <- rawSize rawBuf
      res <- decodeTileBytesBE rawBuf rawLen fmt
      _ <- system ("rm -f " ++ tmpRaw)
      pure res

------------------------------------------------------------------------
-- 5. ZIMAGE = T Compressed BINTABLE HDU Writer & Reader
------------------------------------------------------------------------

sliceTiles : {w, h : Nat} -> (tileW : Nat) -> (tileH : Nat)
          -> Vect h (Vect w a) -> List (Nat, Nat, List a)
sliceTiles {w} {h} tw th grid =
  let effW : Nat = if tw == 0 then w else tw
      effH : Nat = if th == 0 then 1 else th
      rowBands = chunkList effH (map toList (toList grid))
  in concatMap (sliceBand effW) rowBands
  where
    chunkList : Nat -> List b -> List (List b)
    chunkList _ [] = []
    chunkList Z xs = [xs]
    chunkList n xs =
      let (grp, rest) = splitAt n xs
      in grp :: chunkList n rest

    sliceBand : Nat -> List (List a) -> List (Nat, Nat, List a)
    sliceBand _ [] = []
    sliceBand stepW bandRows =
      let actualH : Nat = length bandRows
          firstRowLen : Nat = case bandRows of
            (r :: _) => length r
            []       => 0
      in if firstRowLen == 0
           then []
           else
             let splitCols : List (List a, List a) = map (splitAt stepW) bandRows
                 tileRows  : List (List a)         = map fst splitCols
                 remRows   : List (List a)         = map snd splitCols
                 actualW : Nat = case tileRows of
                   (tr :: _) => length tr
                   []        => 0
                 flatTile : List a = concat tileRows
             in (actualW, actualH, flatTile) :: sliceBand stepW remRows

pixelsToInt64 : BitPix a -> List a -> Either String (List Int64)
pixelsToInt64 UInt8   xs = Right (map cast xs)
pixelsToInt64 UInt16  xs = Right (map cast xs)
pixelsToInt64 UInt32  xs = Right (map cast xs)
pixelsToInt64 Float32 _  = Left "RICE_1 requires integer BITPIX (8, 16, or 32); use GZIP_1 for floating-point images"
pixelsToInt64 Float64 _  = Left "RICE_1 requires integer BITPIX (8, 16, or 32); use GZIP_1 for floating-point images"

riceBytePixFor : BitPix a -> Either String RiceBytePix
riceBytePixFor UInt8   = Right BytePix1
riceBytePixFor UInt16  = Right BytePix2
riceBytePixFor UInt32  = Right BytePix4
riceBytePixFor Float32 = Left "RICE_1 does not support Float32 without quantization"
riceBytePixFor Float64 = Left "RICE_1 does not support Float64 without quantization"

compressOneTile : CompressionType -> BitPix a -> List a -> IO (Either String (List Bits8))
compressOneTile (Rice1 blkSize) fmt pixels =
  case (riceBytePixFor fmt, pixelsToInt64 fmt pixels) of
    (Left err, _) => pure (Left err)
    (_, Left err) => pure (Left err)
    (Right bp, Right i64s) =>
      let cfg = MkRiceConfig (if blkSize == 0 then 32 else blkSize) bp
      in pure (Right (compressRiceTile cfg i64s))
compressOneTile Gzip1 fmt pixels =
  compressGzipTile fmt pixels

compressAllTiles : CompressionType -> BitPix a -> List (Nat, Nat, List a) -> IO (Either String (List (List Bits8)))
compressAllTiles _ _ [] = pure (Right [])
compressAllTiles cmp fmt ((_, _, pix) :: rest) = do
  Right cBytes <- compressOneTile cmp fmt pix
    | Left err => pure (Left err)
  Right tailBytes <- compressAllTiles cmp fmt rest
    | Left err => pure (Left err)
  pure (Right (cBytes :: tailBytes))

createCompressedHduBuffer : List (List Bits8) -> IO (Maybe (Buffer, Int, Int, Nat))
createCompressedHduBuffer tiles = do
  let nTiles : Int      = cast (length tiles)
      mainTableBytes    = nTiles * 8
      pcountBytes : Int = cast (sum (map length tiles))
      maxTileLen : Nat  = foldl max 0 (map length tiles)
      rawTotalBytes     = mainTableBytes + pcountBytes
      paddedTotal       = paddedSize rawTotalBytes
  Just buf <- newBuffer paddedTotal
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 0) [0 .. paddedTotal - 1]
  writeTiles 0 0 mainTableBytes tiles buf
  pure (Just (buf, paddedTotal, pcountBytes, maxTileLen))
  where
    writeHeapBytes : Int -> List Bits8 -> Buffer -> IO Int
    writeHeapBytes off [] _ = pure off
    writeHeapBytes off (b :: bs) buf = do
      setBits8 buf off b
      writeHeapBytes (off + 1) bs buf

    writeTiles : Int -> Int -> Int -> List (List Bits8) -> Buffer -> IO ()
    writeTiles _ _ _ [] _ = pure ()
    writeTiles rowOff heapOff heapBase (t :: ts) buf = do
      let nelem : Bits32 = cast (length t)
          hOff  : Bits32 = cast heapOff
      writeBits32BE buf rowOff nelem
      writeBits32BE buf (rowOff + 4) hOff
      endAbsOff <- writeHeapBytes (heapBase + heapOff) t buf
      writeTiles (rowOff + 8) (endAbsOff - heapBase) heapBase ts buf

compressionHeaderCards : CompressionType -> BitPix a -> List String
compressionHeaderCards (Rice1 blkSize) fmt =
  let bSize : Nat = if blkSize == 0 then 32 else blkSize
      bPix  = bytesPerPixel fmt
  in [ makeStringCard "ZCMPTYPE" "RICE_1" "Rice lossless integer compression"
     , makeStringCard "ZNAME1"   "BLOCKSIZE" "Compression block size in pixels"
     , makeCard       "ZVAL1"    (show bSize) "Pixels per Rice block"
     , makeStringCard "ZNAME2"   "BYTEPIX" "Bytes per pixel"
     , makeCard       "ZVAL2"    (show bPix) "Bytes per pixel (1, 2, or 4)"
     ]
compressionHeaderCards Gzip1 _ =
  [ makeStringCard "ZCMPTYPE" "GZIP_1" "Gzip RFC 1952 tile compression" ]

public export
writeCompressedImage : {w, h : Nat}
                    -> String
                    -> CompressionType
                    -> (tileW : Nat)
                    -> (tileH : Nat)
                    -> FitsImage w h a
                    -> IO (Either String (Int, Int))
writeCompressedImage filename cmp tileW tileH img = do
  let effTileW : Nat = if tileW == 0 then w else tileW
      effTileH : Nat = if tileH == 0 then 1 else tileH
      tiles        = sliceTiles effTileW effTileH img.pixels

  Right compTiles <- compressAllTiles cmp img.format tiles
    | Left err => pure (Left err)

  Just (extBuf, paddedExtBytes, pcountBytes, maxTileLen) <- createCompressedHduBuffer compTiles
    | Nothing => pure (Left "Failed to allocate compressed tile buffer")

  Right file <- openFile filename WriteTruncate
    | Left err => pure (Left ("Error opening file: " ++ show err))

  let mkPrimary = \ds, cs =>
        [ makeCard "SIMPLE" "T" "Conforms to FITS standard"
        , makeCard "BITPIX" "8" "Array data type"
        , makeCard "NAXIS"  "0" "No primary data array"
        , makeCard "EXTEND" "T" "FITS dataset may contain extensions"
        , makeStringCard "OBJECT" img.object "Dataset name"
        , makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
        , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
        , fitCard "END"
        ]
  Right () <- writeHduBlocks file mkPrimary Nothing
    | Left err => do closeFile file; pure (Left err)

  let nTiles   = length compTiles
      scaleCards = case img.format of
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
      tformDesc = "1PB(" ++ show maxTileLen ++ ")"
      mkExt = \ds, cs =>
        [ makeStringCard "XTENSION" "BINTABLE" "Binary table extension"
        , makeCard "BITPIX"  "8" "8-bit bytes"
        , makeCard "NAXIS"   "2" "2D binary table"
        , makeCard "NAXIS1"  "8" "8-byte VLA descriptor per tile"
        , makeCard "NAXIS2"  (show nTiles) "Number of compressed tiles"
        , makeCard "PCOUNT"  (show pcountBytes) "Size of compressed tile heap in bytes"
        , makeCard "GCOUNT"  "1" "One data group"
        , makeCard "TFIELDS" "1" "One column: COMPRESSED_DATA"
        , makeStringCard "TTYPE1" "COMPRESSED_DATA" "Compressed tile byte stream"
        , makeStringCard "TFORM1" tformDesc "Variable-length byte array"
        , makeStringCard "EXTNAME" "COMPRESSED_IMAGE" "Tile-compressed image extension"
        , makeCard "ZIMAGE"  "T" "Extension contains compressed image"
        , makeCard "ZBITPIX" (bitpixCode img.format) "Original image BITPIX"
        , makeCard "ZNAXIS"  "2" "Original image dimensionality"
        , makeCard "ZNAXIS1" (show w) "Original image width in pixels"
        , makeCard "ZNAXIS2" (show h) "Original image height in pixels"
        , makeCard "ZTILE1"  (show effTileW) "Tile width in pixels"
        , makeCard "ZTILE2"  (show effTileH) "Tile height in pixels"
        ]
        ++ compressionHeaderCards cmp img.format
        ++ scaleCards
        ++ unitCards
        ++ wcsCards
        ++ [ makeStringCard "OBJECT" img.object "Dataset name"
           , makeStringCard "DATASUM" ds "Data unit 32-bit checksum"
           , makeStringCard "CHECKSUM" cs "HDU 32-bit checksum"
           , fitCard "END"
           ]
  Right () <- writeHduBlocks file mkExt (Just (extBuf, paddedExtBytes))
    | Left err => do closeFile file; pure (Left err)

  closeFile file
  let rawUncompBytes : Int = cast (w * h) * bytesPerPixel img.format
  pure (Right (rawUncompBytes, pcountBytes))

expectedTileDims : (imgW, imgH, tileW, tileH : Nat) -> List (Nat, Nat)
expectedTileDims imgW imgH tw th =
  let effW : Nat = if tw == 0 then imgW else tw
      effH : Nat = if th == 0 then 1 else th
      rowHeights = bandSizes imgH effH
      colWidths  = bandSizes imgW effW
  in [ (cw, rh) | rh <- rowHeights, cw <- colWidths ]
  where
    bandSizes : Nat -> Nat -> List Nat
    bandSizes Z _ = []
    bandSizes rem Z = [rem]
    bandSizes rem step =
      let cur = min rem step
      in cur :: bandSizes (minus rem cur) step

reassembleTiles : (imgW : Nat) -> (imgH : Nat)
               -> (tileW : Nat) -> (tileH : Nat)
               -> List (List a)
               -> Maybe (Vect imgH (Vect imgW a))
reassembleTiles imgW imgH tw th flatTiles =
  let effW : Nat = if tw == 0 then imgW else tw
      effH : Nat = if th == 0 then 1 else th
      tilesPerRow : Nat = if effW == 0 then 1 else div (imgW + minus effW 1) effW
      tileBands = chunkList tilesPerRow flatTiles
      allRows   = concatMap (stitchBand effW) tileBands
  in chunkRows imgW imgH allRows
  where
    chunkList : Nat -> List b -> List (List b)
    chunkList _ [] = []
    chunkList Z xs = [xs]
    chunkList n xs =
      let (grp, rest) = splitAt n xs
      in grp :: chunkList n rest

    chunkRows : (w : Nat) -> (h : Nat) -> List (List a) -> Maybe (Vect h (Vect w a))
    chunkRows _ Z [] = Just []
    chunkRows _ Z (_ :: _) = Nothing
    chunkRows _ (S _) [] = Nothing
    chunkRows w (S k) (r :: rs) = do
      rowVect  <- toVect w r
      tailRows <- chunkRows w k rs
      pure (rowVect :: tailRows)

    stitchBand : Nat -> List (List a) -> List (List a)
    stitchBand _ [] = []
    stitchBand stepW bandTiles =
      let tileGrids : List (List (List a)) = map (chunkList stepW) bandTiles
      in transposeAndConcat tileGrids
      where
        transposeAndConcat : List (List (List a)) -> List (List a)
        transposeAndConcat grids =
          case grids of
            [] => []
            ([] :: _) => []
            _ =>
              let heads = mapMaybe head' grids
                  tails = map (drop 1) grids
              in if length heads /= length grids
                   then []
                   else concat heads :: transposeAndConcat tails

int64ToPixels : BitPix a -> List Int64 -> Either String (List a)
int64ToPixels UInt8 xs  = Right (map cast xs)
int64ToPixels UInt16 xs = Right (map cast xs)
int64ToPixels UInt32 xs = Right (map cast xs)
int64ToPixels Float32 _ = Left "Cannot decode integer RICE_1 stream into Float32"
int64ToPixels Float64 _ = Left "Cannot decode integer RICE_1 stream into Float64"

decompressOneTile : String -> RiceConfig -> BitPix a -> Nat -> List Bits8 -> IO (Either String (List a))
decompressOneTile cmptype riceCfg fmt nPix compBytes =
  case trim cmptype of
    "RICE_1" =>
      case decompressRiceTile riceCfg nPix compBytes of
        Left err   => pure (Left err)
        Right i64s => pure (int64ToPixels fmt i64s)
    "GZIP_1" =>
      decompressGzipTile fmt compBytes
    other =>
      pure (Left ("Unsupported ZCMPTYPE: " ++ other))

readTileHeapBytes : Buffer -> Int -> Nat -> IO (List Bits8)
readTileHeapBytes buf startOff count = go startOff count []
  where
    go : Int -> Nat -> List Bits8 -> IO (List Bits8)
    go _ Z acc = pure (reverse acc)
    go off (S rem) acc = do
      b <- getBits8 buf off
      go (off + 1) rem (b :: acc)

readAndDecompressTiles : Buffer
                      -> (descOff : Int)
                      -> (heapBase : Int)
                      -> (is64BitDesc : Bool)
                      -> (cmptype : String)
                      -> RiceConfig
                      -> BitPix a
                      -> List (Nat, Nat)
                      -> IO (Either String (List (List a)))
readAndDecompressTiles _ _ _ _ _ _ _ [] = pure (Right [])
readAndDecompressTiles buf descOff heapBase is64 cmptype riceCfg fmt ((tw, th) :: restDims) = do
  (nelem, relOff, nextDescOff) <- the (IO (Int, Int, Int)) $
    if is64
      then do
        n64 <- readBits64BE buf descOff
        o64 <- readBits64BE buf (descOff + 8)
        pure (cast n64, cast o64, descOff + 16)
      else do
        n32 <- readBits32BE buf descOff
        o32 <- readBits32BE buf (descOff + 4)
        pure (cast n32, cast o32, descOff + 8)

  if nelem < 0 || relOff < 0
    then pure (Left "Negative tile descriptor offset or length in COMPRESSED_DATA")
    else do
      compBytes <- readTileHeapBytes buf (heapBase + relOff) (cast nelem)
      Right tilePix <- decompressOneTile cmptype riceCfg fmt (tw * th) compBytes
        | Left err => pure (Left err)
      Right tailTiles <- readAndDecompressTiles buf nextDescOff heapBase is64 cmptype riceCfg fmt restDims
        | Left err => pure (Left err)
      pure (Right (tilePix :: tailTiles))

data SomeBitPix : Type where
  MkSomeBitPix : {a : Type} -> BitPix a -> SomeBitPix

resolveBitPix : Int -> Maybe SomeBitPix
resolveBitPix 8 = Just (MkSomeBitPix UInt8)
resolveBitPix 16 = Just (MkSomeBitPix UInt16)
resolveBitPix 32 = Just (MkSomeBitPix UInt32)
resolveBitPix (-32) = Just (MkSomeBitPix Float32)
resolveBitPix (-64) = Just (MkSomeBitPix Float64)
resolveBitPix _ = Nothing

parseRiceConfig : Int -> List (String, String) -> RiceConfig
parseRiceConfig zbitpix cards =
  let defaultBp = case zbitpix of
        8  => BytePix1
        16 => BytePix2
        _  => BytePix4
      zval1 = fromMaybe 32 (lookupInt "ZVAL1" cards)
      zval2 = fromMaybe (if zbitpix == 8 then 1 else if zbitpix == 16 then 2 else 4) (lookupInt "ZVAL2" cards)
      bp = case zval2 of
        1 => BytePix1
        2 => BytePix2
        _ => defaultBp
      bSize : Nat = if zval1 > 0 then cast zval1 else 32
  in MkRiceConfig bSize bp

public export
readCompressedImage : String -> IO (Either String (AnyFitsImage, String, Int))
readCompressedImage filename = do
  Right buf <- createBufferFromFile filename
    | Left err => pure (Left ("Failed to read file: " ++ show err))
  fileBytes <- rawSize buf

  Right (_, extStart) <- extractHduHeader buf 0 fileBytes
    | Left err => pure (Left err)

  Right (cards, dataStart) <- extractHduHeader buf extStart fileBytes
    | Left err => pure (Left err)

  let Just zimageFlag = lookup "ZIMAGE" cards
        | Nothing => pure (Left "Not a tile-compressed image: missing ZIMAGE = T")
  if trim zimageFlag /= "T"
    then pure (Left ("Expected ZIMAGE = T, got: " ++ zimageFlag))
    else do
      let Just zbitpix = lookupInt "ZBITPIX" cards
            | Nothing => pure (Left "Missing ZBITPIX")
          Just znaxis1 = lookupInt "ZNAXIS1" cards
            | Nothing => pure (Left "Missing ZNAXIS1")
          Just znaxis2 = lookupInt "ZNAXIS2" cards
            | Nothing => pure (Left "Missing ZNAXIS2")
          Just naxis1  = lookupInt "NAXIS1" cards
            | Nothing => pure (Left "Missing NAXIS1")
          Just naxis2  = lookupInt "NAXIS2" cards
            | Nothing => pure (Left "Missing NAXIS2")
          Just cmptype = lookupStr "ZCMPTYPE" cards
            | Nothing => pure (Left "Missing ZCMPTYPE")
          pcount = fromMaybe 0 (lookupInt "PCOUNT" cards)
          theap  = fromMaybe (naxis1 * naxis2) (lookupInt "THEAP" cards)
          ztile1 = fromMaybe znaxis1 (lookupInt "ZTILE1" cards)
          ztile2 = fromMaybe 1 (lookupInt "ZTILE2" cards)
          tform1 = fromMaybe "1PB" (lookupStr "TFORM1" cards)
          is64   = isInfixOf "1Q" tform1 || isPrefixOf "Q" tform1

      if znaxis1 <= 0 || znaxis2 <= 0
        then pure (Left "Invalid ZNAXIS1 / ZNAXIS2 dimensions")
        else do
          let Just (MkSomeBitPix fmt) = resolveBitPix zbitpix
                | Nothing => pure (Left ("Unsupported ZBITPIX: " ++ show zbitpix))
              rawDataBytes    = (naxis1 * naxis2) + pcount
              paddedDataBytes = paddedSize rawDataBytes
          ok <- verifyHduChecksums buf extStart dataStart paddedDataBytes
          if not ok
            then pure (Left "Compressed HDU CHECKSUM verification failed!")
            else do
              let w : Nat = cast znaxis1
                  h : Nat = cast znaxis2
                  tw : Nat = if ztile1 > 0 then cast ztile1 else w
                  th : Nat = if ztile2 > 0 then cast ztile2 else 1
                  dims     = expectedTileDims w h tw th
                  riceCfg  = parseRiceConfig zbitpix cards
                  heapBase = dataStart + theap
              Right tileLists <- readAndDecompressTiles buf dataStart heapBase is64 cmptype riceCfg fmt dims
                | Left err => pure (Left err)
              Just grid <- pure (reassembleTiles w h tw th tileLists)
                | Nothing => pure (Left "Failed to reassemble decompressed tiles into 2D Vect")
              let obj     = fromMaybe "" (lookupStr "OBJECT" cards)
                  unit    = lookupStr "BUNIT" cards
                  wcsMeta = parseWcs cards
              pure (Right (MkAnyFitsImage (MkFitsImage fmt obj unit wcsMeta grid), cmptype, pcount))
