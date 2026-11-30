module Data.FITS.Checksum

import Data.Bits
import Data.Buffer
import Data.List
import Data.String
import System.File
import System.File.Buffer
import Data.FITS.Binary

public export
foldOnesComp : Bits64 -> Bits32
foldOnesComp acc =
  let hi = shiftR acc 32
      lo = acc .&. 0xFFFFFFFF
      s  = hi + lo
  in if s > 0xFFFFFFFF
       then foldOnesComp s
       else cast s

public export
checksumRange : Buffer -> Int -> Int -> IO Bits32
checksumRange buf startOff byteLen = go startOff 0
  where
    endOff : Int
    endOff = startOff + byteLen

    go : Int -> Bits64 -> IO Bits32
    go off acc =
      if off >= endOff
        then pure (foldOnesComp acc)
        else do
          w <- readBits32BE buf off
          go (off + 4) (acc + cast w)

isAlphaNumByte : Int -> Bool
isAlphaNumByte c =
  (c >= 48 && c <= 57) || (c >= 65 && c <= 90) || (c >= 97 && c <= 122)

adjustPair : Int -> Int -> (Int, Int)
adjustPair x y =
  if isAlphaNumByte x && isAlphaNumByte y
    then (x, y)
    else adjustPair (x + 1) (y - 1)

encodeByte : Int -> (Int, Int, Int, Int)
encodeByte byteVal =
  let q = div byteVal 4
      r = mod byteVal 4
      (c0, c1) = adjustPair (q + r + 48) (q + 48)
      (c2, c3) = adjustPair (q + 48) (q + 48)
  in (c0, c1, c2, c3)

public export
encodeChecksum : Bits32 -> String
encodeChecksum comp =
  let b0 : Int = cast (shiftR comp 24 .&. 0xFF)
      b1 : Int = cast (shiftR comp 16 .&. 0xFF)
      b2 : Int = cast (shiftR comp 8  .&. 0xFF)
      b3 : Int = cast (comp .&. 0xFF)
      (a0, a4, a8,  a12) = encodeByte b0
      (a1, a5, a9,  a13) = encodeByte b1
      (a2, a6, a10, a14) = encodeByte b2
      (a3, a7, a11, a15) = encodeByte b3
      rotated = [ a15, a0, a1, a2, a3, a4, a5, a6
                , a7, a8, a9, a10, a11, a12, a13, a14 ]
  in pack (map chr rotated)

public export
createHeaderBuffer : String -> IO (Maybe Buffer)
createHeaderBuffer headerStr = do
  let rawLen = cast (length headerStr)
  let totalLen = paddedSize rawLen
  Just buf <- newBuffer totalLen
    | Nothing => pure Nothing
  traverse_ (\i => setBits8 buf i 32) [0 .. totalLen - 1]
  setString buf 0 headerStr
  pure (Just buf)

public export
writeHduBlocks : File -> (String -> String -> List String) -> Maybe (Buffer, Int) -> IO (Either String ())
writeHduBlocks file mkHeaderCards maybeData = do
  (dataSum, dataPart) <- the (IO (Bits32, Maybe (Buffer, Int))) $ case maybeData of
    Nothing => pure (0, Nothing)
    Just (dBuf, dBytes) => do
      ds <- checksumRange dBuf 0 dBytes
      pure (ds, Just (dBuf, dBytes))

  let dsStr       = show (the Bits64 (cast dataSum))
      initHdrStr  = concat (mkHeaderCards dsStr "0000000000000000")
      hdrBytes    = paddedSize (cast (length initHdrStr))

  Just initHdrBuf <- createHeaderBuffer initHdrStr
    | Nothing => pure (Left "Failed to allocate initial HDU header buffer")

  hdrSum <- checksumRange initHdrBuf 0 hdrBytes
  let totalSum    = foldOnesComp (cast hdrSum + cast dataSum)
      comp : Bits32 = 0xFFFFFFFF - totalSum
      csStr       = encodeChecksum comp
      finalHdrStr = concat (mkHeaderCards dsStr csStr)

  Just finalHdrBuf <- createHeaderBuffer finalHdrStr
    | Nothing => pure (Left "Failed to allocate final HDU header buffer")

  Right () <- writeBufferData file finalHdrBuf 0 hdrBytes
    | Left (err, _) => pure (Left ("Header write error: " ++ show err))

  case dataPart of
    Nothing => pure (Right ())
    Just (dBuf, dBytes) => do
      Right () <- writeBufferData file dBuf 0 dBytes
        | Left (err, _) => pure (Left ("Data write error: " ++ show err))
      pure (Right ())

public export
verifyHduChecksums : Buffer -> (hdrStart : Int) -> (dataStart : Int) -> (paddedDataBytes : Int) -> IO Bool
verifyHduChecksums buf hdrStart dataStart paddedDataBytes = do
  hdrSum  <- checksumRange buf hdrStart (dataStart - hdrStart)
  dataSum <- checksumRange buf dataStart paddedDataBytes
  pure (foldOnesComp (cast hdrSum + cast dataSum) == 0xFFFFFFFF)
